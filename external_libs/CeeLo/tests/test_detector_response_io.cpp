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

#define BOOST_TEST_MODULE DetectorResponseIoTests
#include <boost/test/unit_test.hpp>

// Storage/evaluation/XML tests for the parameterized detector response --
// all MC-free (fabricated tables on real geometries), so they run fast.

#include "cross_sections/CrossSectionData.h"
#include "geometry/Geometry.h"
#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"
#include "efficiency/EfficiencyCalculator.h"
#include "io/Pchip.h"
#include "io/ResponseKernel.h"
#include "materials/Material.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <cmath>
#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <limits>
#include <memory>
#include <vector>
#include <algorithm>
#include <stdexcept>

using namespace ceelo;

namespace {

constexpr double kPi = 3.14159265358979323846;

// Build a minimal-but-complete response for a 3"x3" NaI + 0.5 mm Al can with
// a CONSTANT eta (so eps_fep == eta0 * K exactly and kernel effects separate
// from table effects in the checks below).
std::shared_ptr<DetectorResponse> make_synthetic_nai(double eta0 = 0.5,
                                                     bool with_grounding = false) {
    auto r = std::make_shared<DetectorResponse>();

    MaterialSpec nai = MaterialSpec::from(make_NaI());
    MaterialSpec al = MaterialSpec::from(make_Aluminum());
    r->descriptor.set_dimensions(CylinderDims{3.81, 7.62});
    r->descriptor.crystal_material_index = 0;
    r->descriptor.materials = {nai, al};
    LayerSpec can;
    can.material_index = 1;
    can.front_thickness_cm = 0.05;
    can.side_thickness_cm = 0.05;
    can.z_start_cm = 0.0;
    can.z_end_cm = 7.62;
    r->descriptor.layers.push_back(can);

    r->mu_tables.push_back(MuTable::sample(make_NaI(), 0));
    r->mu_tables.push_back(MuTable::sample(make_Aluminum(), 1));

    EtaTable& t = r->eta_fep;
    t.energies_keV = {35.0, 33.17 * 0.999, 33.17 * 1.001, 60.0, 150.0, 400.0,
                      1000.0, 3000.0};
    std::sort(t.energies_keV.begin(), t.energies_keV.end());
    t.cos_thetas = {0.02, 0.3, 0.6, 0.85, 1.0};
    t.edges_keV = {33.17};
    const size_t n = t.energies_keV.size() * t.cos_thetas.size();
    t.ln_eta.assign(n, std::log(eta0));
    t.frac_sigma.assign(n, 0.003);

    r->tot_eff.tier = TotEffTier::BCurve;
    r->tot_eff.b_energies_keV = {30.0, 100.0, 300.0, 1000.0, 3000.0};
    r->tot_eff.ln_b.assign(5, std::log(1.02));

    r->provenance.profile = ResponseProfile::General;
    r->provenance.valid_e_min_keV = 33.0;
    r->provenance.valid_e_max_keV = 3000.0;
    r->provenance.kernel_n_rays = 4096;
    r->provenance.detector_name = "synthetic NaI 3x3";

    if (with_grounding) {
        GroundingBlock& g = r->grounding;
        g.knot_ln_energies = {std::log(60.0), std::log(400.0), std::log(2000.0)};
        g.ln_k = {std::log(1.05), std::log(1.02), std::log(0.99)};
        g.cov = {4e-4, 1e-4, 0.0,
                 1e-4, 2.5e-4, 5e-5,
                 0.0, 5e-5, 9e-4};
        GroundingPoint p;
        p.energy_keV = 661.7;
        p.measured_eff = 1.1e-3;
        p.model_eff = 1.08e-3;
        p.frac_stat_sigma = 0.01;
        p.frac_cert_sigma = 0.03;
        p.source_key = "Cs137/cert1";
        p.distance_cm = 50.0;
        g.points.push_back(p);
    }

    r->finalize();
    return r;
}

// Z8-style W collimator around the 3"x3" NaI; a steep side view is shadow-dominated.
std::shared_ptr<DetectorResponse> make_collimated_nai() {
    auto r = std::make_shared<DetectorResponse>();
    r->descriptor.set_dimensions(CylinderDims{3.81, 7.62});
    r->descriptor.crystal_material_index = 0;
    r->descriptor.materials = {MaterialSpec::from(make_NaI()),
                               MaterialSpec::from(make_Aluminum()),
                               MaterialSpec::from(make_Tungsten())};
    LayerSpec can;
    can.material_index = 1;
    can.front_thickness_cm = 0.05;
    can.side_thickness_cm = 0.05;
    can.z_end_cm = 7.62;
    r->descriptor.layers.push_back(can);
    CollimatorSpec col;
    col.material_index = 2;
    col.side_thickness_cm = 1.5;
    col.z_start_cm = -5.0;
    col.z_end_cm = 7.62;
    r->descriptor.collimator = col;
    r->mu_tables.push_back(MuTable::sample(make_NaI(), 0));
    r->mu_tables.push_back(MuTable::sample(make_Aluminum(), 1));
    r->mu_tables.push_back(MuTable::sample(make_Tungsten(), 2));
    r->eta_fep.energies_keV = {40.0, 200.0, 662.0, 3000.0};
    r->eta_fep.cos_thetas = {0.02, 0.5, 1.0};
    r->eta_fep.ln_eta.assign(12, std::log(0.5));
    r->eta_fep.frac_sigma.assign(12, 0.003);
    r->provenance.kernel_n_rays = 4096;
    r->finalize();
    return r;
}

// A small 2 x 3 x 4 near-field table (breakpoints 5-8 cm) on an already finalized response.
void add_near_field_table(DetectorResponse& r) {
    NearFieldModel& nf = r.near_field;
    nf.energies_keV = {60.0, 662.0};
    nf.cos_thetas = {0.02, 0.5, 1.0};
    nf.dists_cm = {2.0, 5.0, 12.0, 20.0};
    nf.ln_n.assign(2 * 3 * 4, 0.0);
    for (size_t i = 0; i < nf.ln_n.size(); ++i)
        nf.ln_n[i] = 0.12 - 0.01 * double(i);   // arbitrary smooth values
    nf.frac_sigma.assign(nf.ln_n.size(), 0.005);
    nf.break_cos_thetas = {0.02, 1.0};
    nf.break_d_cm = {8.0, 6.0, 7.0, 5.0};
    nf.finalize();
}

}  // namespace

// --- Pchip vs scipy ---------------------------------------------------------

BOOST_AUTO_TEST_CASE(pchip_matches_scipy) {
    // Reference values from scipy.interpolate.PchipInterpolator (see the
    // generation snippet in the git history / CP-A2 notes).
    const std::vector<double> x{0.5, 1.0, 1.7, 2.1, 3.0, 4.6};
    const std::vector<double> y{1.2, 0.8, 0.95, 1.4, 1.38, 0.2};
    const Pchip f(x, y);
    const std::vector<double> q{0.5, 0.6, 0.9, 1.05, 1.3, 1.69, 1.9, 2.0,
                                2.5, 2.9, 3.5, 4.0, 4.59};
    const std::vector<double> ref{
        1.2, 1.080152380952381, 0.82203809523809523, 0.80091404502000141,
        0.8308461590616314, 0.94618068004610467, 1.1941860465116274,
        1.3368822674418601, 1.3955767878981793, 1.3838194550099014,
        1.2253447025903179, 0.84792549796007877, 0.21193907681715418};
    for (size_t i = 0; i < q.size(); ++i)
        BOOST_CHECK_CLOSE(f(q[i]), ref[i], 1e-9);

    // Log-log monotone-decreasing curve (the response's usual shape).
    const std::vector<double> x2{std::log(30.0), std::log(60.0), std::log(150.0),
                                 std::log(400.0), std::log(1000.0), std::log(3000.0)};
    const std::vector<double> y2{std::log(0.9), std::log(0.7), std::log(0.4),
                                 std::log(0.2), std::log(0.09), std::log(0.03)};
    const Pchip f2(x2, y2);
    const std::vector<double> q2{std::log(45.0), std::log(100.0),
                                 std::log(662.0), std::log(2614.0)};
    const std::vector<double> ref2{-0.23632633615678272, -0.6470127793176178,
                                   -2.0320600197215275, -3.3603763239033047};
    for (size_t i = 0; i < q2.size(); ++i)
        BOOST_CHECK_CLOSE(f2(q2[i]), ref2[i], 1e-9);

    // Clamping (no extrapolation).
    BOOST_CHECK_EQUAL(f(0.0), y.front());
    BOOST_CHECK_EQUAL(f(9.9), y.back());
}

BOOST_AUTO_TEST_CASE(pchip_monotone_no_overshoot) {
    // Monotone data must stay monotone (the PCHIP guarantee).
    const std::vector<double> x{1, 2, 3, 4, 5, 6};
    const std::vector<double> y{0.0, 0.1, 0.11, 3.0, 3.05, 3.1};
    const Pchip f(x, y);
    double prev = -1e9;
    for (double q = 1.0; q <= 6.0; q += 0.01) {
        const double v = f(q);
        BOOST_REQUIRE_GE(v + 1e-12, prev);
        prev = v;
    }
    BOOST_CHECK_LE(f(4.5), 3.1);  // no overshoot past the data range
}

// NaN is neither below the first node nor above the last, so it reaches the interval search,
// which finds no node above it.
BOOST_AUTO_TEST_CASE(nan_query_stays_in_bounds) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> x{4.0, 5.0, 6.0, 7.0};
    BOOST_CHECK(std::isnan(Pchip(x, {0.0, 0.1, 0.11, 3.0})(nan)));

    const std::vector<double> b = hat_basis(nan, x);
    BOOST_REQUIRE_EQUAL(b.size(), x.size());
    BOOST_CHECK(std::isnan(b[2]));   // the last interval, x[2] to x[3]
    BOOST_CHECK(std::isnan(b[3]));

    const auto r = make_synthetic_nai();
    r->grounding.knot_ln_energies = x;
    r->grounding.ln_k = {0.01, 0.02, 0.03, 0.04};
    r->finalize();
    bool clamped = false;
    BOOST_CHECK(std::isnan(r->grounding.eval_ln_k(nan, clamped)));
    BOOST_CHECK(std::isnan(r->mu_tables.at(0).eval(nan).mu_cs));
}

// --- K-edge segmentation ----------------------------------------------------

BOOST_AUTO_TEST_CASE(eta_table_never_bridges_edge) {
    // eta drops 10% across the 33.17 keV NaI K-edge; the interpolant must
    // reproduce the discontinuity, not smooth it.
    auto r = make_synthetic_nai();
    EtaTable t = r->eta_fep;  // copy structure, then install the jump
    const double edge = 33.17;
    for (size_t e = 0; e < t.energies_keV.size(); ++e)
        for (size_t c = 0; c < t.cos_thetas.size(); ++c)
            t.ln_eta[t.index(e, c, 0)] =
                std::log(t.energies_keV[e] < edge ? 0.5 : 0.45);
    t.finalize();

    bool clamped = false;
    const double below = std::exp(t.eval_ln(edge * 0.9995, 1.0, 0.0, clamped));
    const double above = std::exp(t.eval_ln(edge * 1.0005, 1.0, 0.0, clamped));
    BOOST_CHECK_CLOSE(below, 0.5, 0.2);
    BOOST_CHECK_CLOSE(above, 0.45, 0.2);
}

// --- synthetic response consistency ----------------------------------------

BOOST_AUTO_TEST_CASE(eps_fep_equals_eta_times_kernel) {
    auto r = make_synthetic_nai(0.5);
    const Eigen::Vector3d pos = source_position(20.0, 1.0);
    const ApertureQuadrature q = r->make_quadrature(pos);
    const double K = r->kernel_K(662.0, q, MuChoice::Total);
    const EffResult res = r->eps_fep_at(662.0, pos, q);
    BOOST_CHECK_EQUAL(static_cast<int>(res.flag), static_cast<int>(ResponseFlag::Ok));
    BOOST_CHECK_CLOSE(res.value, 0.5 * K, 1e-6);
    BOOST_CHECK_GT(res.sigma, 0.0);

    // eps_total (BCurve tier) = b(E) * K_noRS.
    const double K_nors = r->kernel_K(662.0, q, MuChoice::NoRayleigh);
    const EffResult tot = r->eps_total_at(662.0, pos, q);
    BOOST_CHECK_CLOSE(tot.value, 1.02 * K_nors, 1e-6);
    BOOST_CHECK_GT(tot.value, res.value);
}

BOOST_AUTO_TEST_CASE(stored_mu_tables_match_live_xs) {
    // The stored-mu kernel path must reproduce the live-XS kernel to well
    // under the node precision (log-log interpolation on ~100 pts/decade).
    auto r = make_synthetic_nai();
    const Eigen::Vector3d pos = source_position(10.0, std::cos(30.0 * kPi / 180.0));
    const ApertureQuadrature q = r->make_quadrature(pos);
    for (const double E : {40.0, 60.0, 150.0, 662.0, 1332.0, 2614.0}) {
        const double stored = r->kernel_K(E, q, MuChoice::Total);
        const double live = q.interaction_omega(E, MuChoice::Total);
        BOOST_CHECK_CLOSE(stored, live, 0.1);
    }
    // Transmitted envelope too (collimator gate path).
    BOOST_CHECK_CLOSE(r->kernel_transmitted(120.0, q),
                      q.transmitted_omega(120.0), 0.1);
}

BOOST_AUTO_TEST_CASE(tsrc_folds_into_kernel) {
    auto r = make_synthetic_nai(0.5);
    const Eigen::Vector3d pos = source_position(5.0, 1.0);
    const ApertureQuadrature q = r->make_quadrature(pos);
    const std::function<double(const Eigen::Vector3d&)> half =
        [](const Eigen::Vector3d&) { return 0.5; };
    const EffResult full = r->eps_fep_at(662.0, pos, q);
    const EffResult attn = r->eps_fep_element(662.0, pos, q, half);
    BOOST_CHECK_CLOSE(attn.value, 0.5 * full.value, 1e-9);
}

// Build-up seam (stage E3 A1): with a stub model returning 1.3 and a supplied
// ShieldContext, eps_total scales by exactly 1.3 and its sigma inflates; with
// no ShieldContext (or no model) the value/sigma are byte-identical to the
// pre-seam path.  The FEP path never sees the seam.
BOOST_AUTO_TEST_CASE(buildup_seam_stub) {
    auto r = make_synthetic_nai(0.5);
    const Eigen::Vector3d pos = source_position(20.0, 1.0);
    const ApertureQuadrature q = r->make_quadrature(pos);

    const EffResult base = r->eps_total_at(662.0, pos, q);          // sc = null
    // Null-ShieldContext path is byte-identical even after a model is installed.
    r->buildup_model = [](double, const ShieldContext&) { return 1.3; };
    const EffResult still_base = r->eps_total_at(662.0, pos, q);    // sc = null
    BOOST_CHECK_EQUAL(still_base.value, base.value);
    BOOST_CHECK_EQUAL(still_base.sigma, base.sigma);

    // With a ShieldContext, eps_total scales by exactly 1.3; sigma inflates.
    ShieldContext sc;
    sc.areal_density_g_cm2 = 5.0;
    sc.eff_atomic_number = 26.0;
    const EffResult boosted = r->eps_total_at(662.0, pos, q, &sc);
    BOOST_CHECK_CLOSE(boosted.value, 1.3 * base.value, 1e-9);
    BOOST_CHECK_GT(boosted.sigma / boosted.value, base.sigma / base.value);
    // Build-up is ratio-only (>= 1): a model returning < 1 is clamped to 1.
    r->buildup_model = [](double, const ShieldContext&) { return 0.4; };
    const EffResult clamped = r->eps_total_at(662.0, pos, q, &sc);
    BOOST_CHECK_CLOSE(clamped.value, base.value, 1e-9);
    // FEP is never touched by the seam.
    const EffResult fep = r->eps_fep_at(662.0, pos, q);
    BOOST_CHECK_GT(fep.value, 0.0);
}

// --- flags ------------------------------------------------------------------

BOOST_AUTO_TEST_CASE(flag_out_of_range_clamped) {
    auto r = make_synthetic_nai();
    const EffResult lo = r->eps_fep(10.0, 0.0, 0.0, 25.0);
    BOOST_CHECK(lo.flag == ResponseFlag::OutOfRangeClamped);
    const EffResult hi = r->eps_fep(8000.0, 0.0, 0.0, 25.0);
    BOOST_CHECK(hi.flag == ResponseFlag::OutOfRangeClamped);
    const EffResult ok = r->eps_fep(662.0, 0.0, 0.0, 25.0);
    BOOST_CHECK(ok.flag == ResponseFlag::Ok);
}

// Past the measured points but inside the modeled range, the response is the modeled shape with
// k(E) held at its edge knot - flagged GroundingExtrapolated, not OutOfRangeClamped.  Past the
// modeled range, the (more severe) clamp flag still wins.
BOOST_AUTO_TEST_CASE(flag_grounding_extrapolated) {
    auto plain = make_synthetic_nai();
    auto grounded = make_synthetic_nai();
    // Different ratios per point, so holding k at its top knot differs from extrapolating it.
    std::vector<GroundingPoint> pts;
    for (const std::pair<double, double> e_ratio : {std::make_pair(60.0, 1.0),
                                                   std::make_pair(400.0, 1.1),
                                                   std::make_pair(1000.0, 1.25)}) {
        const double e = e_ratio.first;
        GroundingPoint p;
        p.energy_keV = e;
        p.distance_cm = 25.0;
        p.cos_theta = 1.0;
        p.measured_eff = e_ratio.second * plain->eps_fep(e, 0.0, 0.0, 25.0).value;
        p.frac_stat_sigma = 0.01;
        p.source_key = "src";
        pts.push_back(p);
    }
    ResponseGenerator::ground_to_points(*grounded, pts, /*curve_derived=*/false);
    BOOST_REQUIRE(!grounded->grounding.empty());

    BOOST_CHECK(grounded->eps_fep(662.0, 0.0, 0.0, 25.0).flag == ResponseFlag::Ok);

    const EffResult past = grounded->eps_fep(2000.0, 0.0, 0.0, 25.0);
    BOOST_CHECK(past.flag == ResponseFlag::GroundingExtrapolated);
    // The modeled shape, times k at the top knot.
    bool clamped = false;
    const double k_top = std::exp(grounded->grounding.eval_ln_k(1000.0, clamped));
    BOOST_CHECK_CLOSE(past.value, k_top * plain->eps_fep(2000.0, 0.0, 0.0, 25.0).value, 1e-6);

    BOOST_CHECK(grounded->eps_fep(8000.0, 0.0, 0.0, 25.0).flag == ResponseFlag::OutOfRangeClamped);
}

BOOST_AUTO_TEST_CASE(flag_near_field_unmodeled_for_farfield_profile) {
    auto r = make_synthetic_nai();
    // Far-field profile: no near model, validity floor at 2a.
    r->provenance.profile = ResponseProfile::FarField;
    r->provenance.min_distance_cm = 2.0 * r->transverse_half_extent();
    const EffResult close = r->eps_fep(662.0, 0.0, 0.0, 2.0);
    BOOST_CHECK(close.flag == ResponseFlag::NearFieldUnmodeled);
    const EffResult far = r->eps_fep(662.0, 0.0, 0.0, 100.0);
    BOOST_CHECK(far.flag == ResponseFlag::Ok);
    // The unmodeled-near sigma must be inflated relative to the far query.
    BOOST_CHECK_GT(close.sigma / close.value, far.sigma / far.value);
}

BOOST_AUTO_TEST_CASE(flag_behind_plane_needs_mc) {
    auto r = make_synthetic_nai();
    const EffResult behind = r->eps_fep(662.0, 2.5 /*~143 deg*/, 0.0, 30.0);
    BOOST_CHECK(behind.flag == ResponseFlag::NeedsMc);
}

BOOST_AUTO_TEST_CASE(flag_collimator_shadow) {
    auto r = make_collimated_nai();

    const EffResult open = r->eps_fep(662.0, 0.0, 0.0, 30.0);
    BOOST_CHECK(open.flag == ResponseFlag::Ok);
    const EffResult deep = r->eps_fep(200.0, 75.0 * kPi / 180.0, 0.0, 30.0);
    BOOST_CHECK(deep.flag == ResponseFlag::Shadowed ||
                deep.flag == ResponseFlag::NeedsMc);
    BOOST_CHECK_GT(deep.sigma / std::max(deep.value, 1e-300),
                   open.sigma / open.value);
}

// --- grounding --------------------------------------------------------------

BOOST_AUTO_TEST_CASE(grounding_k_and_covariance) {
    auto r = make_synthetic_nai(0.5, /*with_grounding=*/true);
    auto plain = make_synthetic_nai(0.5, /*with_grounding=*/false);

    // k at a knot is exact; between knots piecewise-linear in ln E.
    const EffResult at_knot = r->eps_fep(400.0, 0.0, 0.0, 50.0);
    const EffResult base = plain->eps_fep(400.0, 0.0, 0.0, 50.0);
    BOOST_CHECK_CLOSE(at_knot.value / base.value, 1.02, 1e-6);

    // Covariance: exact at knots, symmetric, strongly correlated nearby.
    BOOST_CHECK_CLOSE(r->grounding.var_ln_k(400.0), 2.5e-4, 1e-6);
    BOOST_CHECK_CLOSE(r->grounding.cov_ln_k(60.0, 400.0), 1e-4, 1e-6);
    BOOST_CHECK_CLOSE(r->grounding.cov_ln_k(60.0, 400.0),
                      r->grounding.cov_ln_k(400.0, 60.0), 1e-9);

    // Outside the calibrated range (but inside the modeled one): k held + flagged.
    const EffResult outside = r->eps_fep(2900.0, 0.0, 0.0, 50.0);
    BOOST_CHECK(outside.flag == ResponseFlag::GroundingExtrapolated);

    // Multi-energy covariance: PSD-ish sanity + near-energy correlation.
    const std::vector<double> Es{121.8, 344.3, 661.7, 1408.0};
    const std::vector<double> C = r->frac_covariance(Es, 0.0, 0.0, 50.0);
    const size_t n = Es.size();
    for (size_t i = 0; i < n; ++i) {
        BOOST_CHECK_GT(C[i * n + i], 0.0);
        for (size_t j = 0; j < n; ++j) {
            BOOST_CHECK_CLOSE(C[i * n + j], C[j * n + i], 1e-9);
            const double rho = C[i * n + j] /
                std::sqrt(C[i * n + i] * C[j * n + j]);
            BOOST_CHECK_LE(std::fabs(rho), 1.0 + 1e-9);
            // Correlated, because the model envelopes are common modes across energy
            // while the node statistics are independent.  The threshold tracks the
            // envelope size: a smaller shared envelope means a smaller shared FRACTION
            // of the variance.  What this guards is that the common mode is still there.
            if (i != j) BOOST_CHECK_GT(rho, 0.15);
        }
    }
}

BOOST_AUTO_TEST_CASE(sigma_transfer_shape) {
    const SigmaTransferModel m;
    // Far on-axis small; off-axis grows; low-E grazing large; near grows.
    const double far_on = m.eval(20.0, 1.0, 662.0);
    const double far_off = m.eval(20.0, std::cos(75.0 * kPi / 180.0), 662.0);
    const double low_graze = m.eval(20.0, 0.05, 45.0);
    const double contact = m.eval(1.0, 1.0, 662.0);
    BOOST_CHECK_LT(far_on, 0.01);
    BOOST_CHECK_GT(far_off, far_on);
    // Low-energy grazing is the largest far-field case, but only moderately so: the
    // measured off-axis amplitude rises by a factor ~1.4 below mid_e_ref_keV.
    BOOST_CHECK_GT(low_graze, 0.03);
    BOOST_CHECK_GT(low_graze, far_off);
    // At contact the envelope is sqrt(far_onaxis^2 + near^2), so this bound tracks
    // transfer_near_contact directly.  What it guards is that the near term is still
    // materially present at contact, not its exact size.
    BOOST_CHECK_GT(contact, 0.02);
}

// eval() is the quadrature sum of the three mechanisms components() reports.
BOOST_AUTO_TEST_CASE(sigma_transfer_components_sum_to_eval) {
    const SigmaTransferModel m;
    for (const double d_over_a : {1.0, 3.0, 20.0}) {
        for (const double ct : {1.0, 0.5, 0.05}) {
            for (const double E : {45.0, 100.0, 662.0}) {
                const SigmaTransferModel::Components c = m.components(d_over_a, ct, E);
                const double sum = std::sqrt(c.far_onaxis * c.far_onaxis + c.offaxis * c.offaxis +
                                             c.near_field * c.near_field);
                BOOST_CHECK_CLOSE(m.eval(d_over_a, ct, E), sum, 1e-12);
                BOOST_CHECK_EQUAL(c.far_onaxis, m.far_onaxis);
                if (ct == 1.0) BOOST_CHECK_EQUAL(c.offaxis, 0.0);
                if (d_over_a >= m.near_gate_a) BOOST_CHECK_EQUAL(c.near_field, 0.0);
            }
        }
    }
}

// The one home for the ad hoc envelopes.  Two things are pinned: the struct defaults (which is
// what gets SERIALIZED, so a drift would silently change stored responses and their content hash)
// cannot diverge from the model_sigma constants, and the constants themselves still hold the
// values the response campaign set.  Changing a number here is a deliberate act with a test to
// update, not a tidy-up.
BOOST_AUTO_TEST_CASE(model_sigma_constants_are_the_defaults) {
    // Measured over the detector corpus, far field, calibrated to RMS pull 1.
    BOOST_CHECK_EQUAL(model_sigma::fep_far_floor, 0.005);
    // MEASURED: no near excess for FEP (ratio 0.38x), so set equal to fep_far_floor.
    // Measured: no near excess for the peak efficiency (0.48x), so equal to fep_far_floor.
    BOOST_CHECK_EQUAL(model_sigma::fep_near_floor, 0.005);
    // Measured over the corpus EXCLUDING CdTe-class crystals, which need their own value.
    BOOST_CHECK_EQUAL(model_sigma::tot_far_floor, 0.006);
    // CdTe/CZT solves 3.2x higher.  Empirical split over a modelling gap that is not
    // understood - delete it once the model is fixed, do not extend it.
    BOOST_CHECK_EQUAL(model_sigma::tot_far_floor_cdte, 0.020);
    // MEASURED: the total DOES degrade close in (2.01x), unlike the peak.
    BOOST_CHECK_EQUAL(model_sigma::tot_near_floor, 0.020);
    BOOST_CHECK_EQUAL(model_sigma::near_regime_a, 4.0);
    BOOST_CHECK_EQUAL(model_sigma::transfer_far_onaxis, 0.005);
    // MEASURED 2026-09: the saturating form's amplitude, not a per-sin^2 slope.
    BOOST_CHECK_EQUAL(model_sigma::transfer_offaxis_mid, 0.037);
    // MEASURED: amplitude rises x1.42 below mid_e_ref, not the x9 the old 0.25 implied.
    BOOST_CHECK_EQUAL(model_sigma::transfer_offaxis_low_e, 0.016);
    // MEASURED: sin^2(23 deg).  <= 0 would select the legacy unbounded sin^2 form.
    BOOST_CHECK_EQUAL(model_sigma::transfer_offaxis_s2_half, 0.153);
    BOOST_CHECK_EQUAL(model_sigma::transfer_low_e_ref_keV, 45.0);
    BOOST_CHECK_EQUAL(model_sigma::transfer_mid_e_ref_keV, 150.0);
    // MEASURED against near-field MC; 0.10 over-covered by 2.5-5x inside 3.5a.
    // Measured as the RMS over the full angular range at the worst distance; an
    // on-axis-only statistic under-covers grazing by about two.
    BOOST_CHECK_EQUAL(model_sigma::transfer_near_contact, 0.06);
    BOOST_CHECK_EQUAL(model_sigma::transfer_near_gate_a, 5.0);
    BOOST_CHECK_EQUAL(model_sigma::behind_plane, 0.30);
    // MEASURED, and no longer double-counted against the transfer's near ramp.
    // The same quantity as transfer_near_contact, kept equal to it on purpose.
    BOOST_CHECK_EQUAL(model_sigma::near_unmodeled, 0.06);
    BOOST_CHECK_EQUAL(model_sigma::buildup_floor, 0.10);

    const SigmaFloors f;
    BOOST_CHECK_EQUAL(f.fep_far, model_sigma::fep_far_floor);
    BOOST_CHECK_EQUAL(f.fep_near, model_sigma::fep_near_floor);
    BOOST_CHECK_EQUAL(f.tot_far, model_sigma::tot_far_floor);
    BOOST_CHECK_EQUAL(f.tot_near, model_sigma::tot_near_floor);
    BOOST_CHECK_EQUAL(f.near_regime_a, model_sigma::near_regime_a);
    const SigmaTransferModel m;
    BOOST_CHECK_EQUAL(m.far_onaxis, model_sigma::transfer_far_onaxis);
    BOOST_CHECK_EQUAL(m.offaxis_mid, model_sigma::transfer_offaxis_mid);
    BOOST_CHECK_EQUAL(m.offaxis_low_e, model_sigma::transfer_offaxis_low_e);
    BOOST_CHECK_EQUAL(m.low_e_ref_keV, model_sigma::transfer_low_e_ref_keV);
    BOOST_CHECK_EQUAL(m.mid_e_ref_keV, model_sigma::transfer_mid_e_ref_keV);
    BOOST_CHECK_EQUAL(m.near_contact, model_sigma::transfer_near_contact);
    BOOST_CHECK_EQUAL(m.near_gate_a, model_sigma::transfer_near_gate_a);
}

// The transfer envelope FORMULA, against values worked out by hand from the documented definition
// - so a change to eval()/components() shows up here rather than only in the (necessarily
// circular) check that eval() equals the quadrature sum of its own components.
BOOST_AUTO_TEST_CASE(sigma_transfer_absolute_values) {
    const SigmaTransferModel m;
    const double ct60 = 0.5;      // 60 degrees: sin^2 = 0.75
    // far field, on axis, mid energy: the on-axis floor alone
    BOOST_CHECK_CLOSE(m.eval(20.0, 1.0, 662.0), 0.005, 1e-9);
    // at contact (d = a), on axis: sqrt(0.005^2 + 0.10^2)
    // at contact (d = a), on axis: sqrt(0.005^2 + 0.04^2)
    // at contact (d = a), on axis: sqrt(0.005^2 + 0.06^2)
    BOOST_CHECK_CLOSE(m.eval(1.0, 1.0, 662.0), 0.0602079729, 1e-5);
    // halfway through the near ramp (d = 3a): near term 0.05
    // halfway through the near ramp (d = 3a): near term 0.02
    // halfway through the near ramp (d = 3a): near term 0.03
    BOOST_CHECK_CLOSE(m.eval(3.0, 1.0, 662.0), 0.0304138127, 1e-5);
    // far field, 60 deg, above the low-E ramp: off = 0.037 * 0.75/(0.75 + 0.153)
    BOOST_CHECK_CLOSE(m.eval(20.0, ct60, 662.0), 0.0311349968, 1e-5);
    // far field, grazing, at/below the low-E reference:
    //   off = (0.037 + 0.016) * 1.0/(1.0 + 0.153)
    BOOST_CHECK_CLOSE(m.eval(20.0, 0.0, 45.0), 0.0462381767, 1e-5);
    // the low-E boost is fully off at/above the mid reference
    BOOST_CHECK_CLOSE(m.eval(20.0, 0.0, 150.0), 0.0324773906, 1e-5);

    // The off-axis term SATURATES: doubling sin^2 past the half-saturation point
    // must gain much less than a factor two, which is the whole reason the form
    // changed.  (Under the old sin^2 law these would differ by exactly 2x.)
    const SigmaTransferModel::Components c45 = m.components(20.0, std::sqrt(0.5), 662.0);
    const SigmaTransferModel::Components c90 = m.components(20.0, 0.0, 662.0);
    BOOST_CHECK_LT(c90.offaxis / c45.offaxis, 1.35);

    // A stored response written before offaxis_s2_half existed must keep the legacy
    // unbounded form, which <= 0 selects.
    SigmaTransferModel legacy = m;
    legacy.offaxis_s2_half = 0.0;
    BOOST_CHECK_CLOSE(legacy.components(20.0, ct60, 662.0).offaxis, 0.75 * 0.037, 1e-9);
}

// --- multi-energy covariance ------------------------------------------------

namespace {

// Every fixture the sigma budget has a branch for.
struct CovFixture {
    const char* name;
    std::shared_ptr<DetectorResponse> r;
};

std::vector<CovFixture> covariance_fixtures() {
    std::vector<CovFixture> out;
    out.push_back({"grounded NaI", make_synthetic_nai(0.5, true)});
    {
        auto r = make_synthetic_nai(0.5, true);
        r->provenance.profile = ResponseProfile::FarField;
        r->provenance.min_distance_cm = 2.0 * r->transverse_half_extent();
        out.push_back({"far-field profile (near unmodeled)", r});
    }
    {
        auto r = make_synthetic_nai(0.5, true);
        add_near_field_table(*r);
        r->finalize();
        out.push_back({"near-field table", r});
    }
    {
        auto r = make_synthetic_nai(0.5, false);
        r->model_transfer = SigmaTransferModel{};
        out.push_back({"model_transfer", r});
    }
    out.push_back({"collimated", make_collimated_nai()});
    return out;
}

struct CovGeom { double theta_deg, dist_cm; };

void check_psd(const std::vector<double>& C, size_t n, const char* what) {
    Eigen::MatrixXd M(n, n);
    double max_diag = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            M(i, j) = C[i * n + j];
            if (i == j) max_diag = std::max(max_diag, C[i * n + j]);
        }
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(M, Eigen::EigenvaluesOnly);
    BOOST_REQUIRE(es.info() == Eigen::Success);
    BOOST_CHECK_MESSAGE(es.eigenvalues().minCoeff() >= -1e-12 * max_diag,
                        what << ": min eigenvalue " << es.eigenvalues().minCoeff());
}

}  // namespace

// THE invariant: the covariance diagonal is the per-query sigma budget, through every branch of
// it (near-field table and unmodeled, grounding transfer, model_transfer, behind-plane, collimator
// shadow, both floor regimes) - and the position and distance forms agree.
BOOST_AUTO_TEST_CASE(frac_covariance_diagonal_matches_eps_fep) {
    const std::vector<double> Es{45.0, 60.0, 121.8, 344.3, 661.7, 1408.0};
    const size_t n = Es.size();
    for (const CovFixture& f : covariance_fixtures()) {
        std::vector<CovGeom> geoms{{0.0, 50.0}, {0.0, 2.0}, {60.0, 30.0}, {143.0, 30.0}};
        if (f.r->descriptor.collimator) geoms.push_back({75.0, 30.0});
        for (const CovGeom& g : geoms) {
            const double theta = g.theta_deg * kPi / 180.0;
            std::vector<double> model_part;
            const std::vector<double> C = f.r->frac_covariance(Es, theta, 0.0, g.dist_cm, &model_part);
            BOOST_REQUIRE_EQUAL(C.size(), n * n);
            BOOST_REQUIRE_EQUAL(model_part.size(), n * n);
            for (size_t i = 0; i < n; ++i) {
                const EffResult e = f.r->eps_fep(Es[i], theta, 0.0, g.dist_cm);
                BOOST_REQUIRE_GT(e.value, 0.0);
                const double frac2 = (e.sigma / e.value) * (e.sigma / e.value);
                const double frac2_model = (e.sigma_model / e.value) * (e.sigma_model / e.value);
                BOOST_CHECK_MESSAGE(std::fabs(C[i * n + i] - frac2) <= 1e-9 * frac2,
                    f.name << " at " << g.theta_deg << " deg, " << g.dist_cm << " cm, " << Es[i]
                           << " keV: C_ii " << C[i * n + i] << " vs sigma^2 " << frac2);
                BOOST_CHECK_MESSAGE(std::fabs(model_part[i * n + i] - frac2_model) <= 1e-9 * frac2,
                    f.name << ": model part " << model_part[i * n + i] << " vs " << frac2_model);
                BOOST_CHECK_LE(e.sigma_model, e.sigma * (1.0 + 1e-12));
                for (size_t j = 0; j < n; ++j) {
                    BOOST_CHECK_CLOSE(C[i * n + j], C[j * n + i], 1e-9);
                    BOOST_CHECK_LE(std::fabs(C[i * n + j]),
                                   std::sqrt(C[i * n + i] * C[j * n + j]) * (1.0 + 1e-9));
                }
            }
            check_psd(C, n, f.name);

            // Same thing through the position-taking form eps_fep_at uses.
            const Eigen::Vector3d pos = f.r->query_position(theta, 0.0, g.dist_cm);
            const ApertureQuadrature q = f.r->make_quadrature(pos);
            const std::vector<double> C2 = f.r->frac_covariance(Es, pos, q);
            const std::vector<double> C3 = f.r->frac_covariance(Es, pos);
            for (size_t k = 0; k < n * n; ++k) {
                BOOST_CHECK_CLOSE(C2[k], C[k], 1e-12);
                BOOST_CHECK_CLOSE(C3[k], C[k], 1e-12);
            }
        }
    }
}

// Each model envelope is a rank-one block: with the data terms zeroed, two energies whose
// envelopes are equal are perfectly correlated, and when they differ (the low-E off-axis ramp)
// the off-diagonal is the product of the components, mechanism by mechanism.
BOOST_AUTO_TEST_CASE(frac_covariance_common_modes_are_rank_one) {
    auto r = make_synthetic_nai(0.5, false);
    r->eta_fep.frac_sigma.assign(r->eta_fep.frac_sigma.size(), 0.0);
    r->model_transfer = SigmaTransferModel{};
    const double theta = 143.0 * kPi / 180.0, d = 30.0;   // behind the face plane, far regime

    {
        const std::vector<double> Es{300.0, 1000.0};   // both above mid_e_ref: same envelopes
        const std::vector<double> C = r->frac_covariance(Es, theta, 0.0, d);
        BOOST_CHECK_CLOSE(C[1], C[0], 1e-9);
        BOOST_CHECK_CLOSE(C[3], C[0], 1e-9);
    }
    {
        const std::vector<double> Es{45.0, 1000.0};   // the low-E ramp makes the off-axis term differ
        const std::vector<double> C = r->frac_covariance(Es, theta, 0.0, d);
        const Eigen::Vector3d pos = r->query_position(theta, 0.0, d);
        const double d_over_a = pos.norm() / r->transverse_half_extent();
        const double ct = -pos.z() / pos.norm();
        const SigmaTransferModel::Components c0 = r->model_transfer->components(d_over_a, ct, Es[0]);
        const SigmaTransferModel::Components c1 = r->model_transfer->components(d_over_a, ct, Es[1]);
        BOOST_REQUIRE_GT(c1.offaxis, 0.0);
        BOOST_REQUIRE_GT(c0.offaxis, c1.offaxis);
        const double floor = r->floors.fep_far;
        const double expected = floor * floor + model_sigma::behind_plane * model_sigma::behind_plane +
                                c0.far_onaxis * c1.far_onaxis + c0.offaxis * c1.offaxis +
                                c0.near_field * c1.near_field;
        BOOST_CHECK_CLOSE(C[1], expected, 1e-9);
        BOOST_CHECK_LT(C[1], std::sqrt(C[0] * C[3]));   // not one combined block
    }
}

// eps_total gets the same shared budget: the geometry-only envelopes (behind-plane, the transfer
// model, collimator shadow) must reach it exactly as they reach eps_fep, and it must report its
// model part too.  Otherwise a host that trusts sigma_model on a total-efficiency query is misled.
BOOST_AUTO_TEST_CASE(total_sigma_budget_carries_model_envelopes) {
    auto r = make_synthetic_nai(0.5, false);
    r->eta_fep.frac_sigma.assign(r->eta_fep.frac_sigma.size(), 0.0);
    r->model_transfer = SigmaTransferModel{};

    // Far field on axis: total floor + the transfer's on-axis floor, and nothing else.
    const EffResult far = r->eps_total(662.0, 0.0, 0.0, 50.0);
    BOOST_REQUIRE_GT(far.value, 0.0);
    const double far_frac2 = (far.sigma / far.value) * (far.sigma / far.value);
    const double expect_far = model_sigma::tot_far_floor * model_sigma::tot_far_floor +
                              model_sigma::transfer_far_onaxis * model_sigma::transfer_far_onaxis;
    BOOST_CHECK_CLOSE(far_frac2, expect_far, 1e-6);
    // The b(E) total tier carries no node sigma, so ALL of this is model envelope.
    BOOST_CHECK_CLOSE(far.sigma_model, far.sigma, 1e-9);

    // Behind the face plane: the 30% guess must reach the total path as well.
    const EffResult behind = r->eps_total(662.0, 2.5 /*~143 deg*/, 0.0, 30.0);
    BOOST_REQUIRE_GT(behind.value, 0.0);
    const double behind_frac2 = (behind.sigma / behind.value) * (behind.sigma / behind.value);
    BOOST_CHECK_GT(behind_frac2, model_sigma::behind_plane * model_sigma::behind_plane);
    BOOST_CHECK(behind.flag == ResponseFlag::NeedsMc);
    BOOST_CHECK_LE(behind.sigma_model, behind.sigma * (1.0 + 1e-12));

    // Off axis, the transfer envelope inflates the total the same way it inflates the peak.
    const EffResult off = r->eps_total(662.0, 60.0 * kPi / 180.0, 0.0, 50.0);
    BOOST_CHECK_GT(off.sigma / off.value, far.sigma / far.value);
}

// Grounding a response that already carries a transfer envelope must not give it a SECOND copy:
// `resp.grounding = GroundingBlock()` restores the default (non-zero) grounding transfer, and the
// covariance would then carry the same envelope as two correlated modes.
BOOST_AUTO_TEST_CASE(grounding_does_not_duplicate_the_transfer_envelope) {
    auto plain = make_synthetic_nai(0.5, false);
    auto grounded = make_synthetic_nai(0.5, false);
    grounded->model_transfer = SigmaTransferModel{};

    std::vector<GroundingPoint> pts;
    for (const double e : {60.0, 400.0, 1000.0}) {
        GroundingPoint p;
        p.energy_keV = e;
        p.distance_cm = 50.0;
        p.cos_theta = 1.0;
        p.measured_eff = plain->eps_fep(e, 0.0, 0.0, 50.0).value;  // k(E) == 1, so only sigma moves
        p.frac_stat_sigma = 0.01;
        p.source_key = "src";
        pts.push_back(p);
    }
    ResponseGenerator::ground_to_points(*grounded, pts, /*curve_derived=*/false);

    BOOST_REQUIRE(!grounded->grounding.empty());
    BOOST_CHECK_EQUAL(grounded->grounding.transfer.far_onaxis, 0.0);
    BOOST_CHECK_EQUAL(grounded->grounding.transfer.offaxis_mid, 0.0);
    BOOST_CHECK_EQUAL(grounded->grounding.transfer.near_contact, 0.0);

    // Off axis and close in - where a doubled envelope would show most - the grounded response's
    // sigma may exceed the ungrounded one only by the grounding FIT variance, never by a second
    // copy of the envelope.
    for (const double theta_deg : {0.0, 60.0}) {
        const double theta = theta_deg * kPi / 180.0;
        auto ungrounded = make_synthetic_nai(0.5, false);
        ungrounded->model_transfer = SigmaTransferModel{};
        const EffResult a = ungrounded->eps_fep(400.0, theta, 0.0, 3.0);
        const EffResult b = grounded->eps_fep(400.0, theta, 0.0, 3.0);
        const double fa = (a.sigma / a.value) * (a.sigma / a.value);
        const double fb = (b.sigma / b.value) * (b.sigma / b.value);
        const double fit_var = grounded->grounding.var_ln_k(400.0);
        BOOST_CHECK_MESSAGE(std::fabs(fb - (fa + fit_var)) < 1e-9 * std::max(fb, 1e-12),
                            theta_deg << " deg: grounded frac2 " << fb << " vs ungrounded " << fa
                                      << " + fit variance " << fit_var);
    }
}

// The EtaTotTable total is k(E) times its table, like the FEP: grounding must add the same sigma
// to both - its fit variance, its transfer envelope and, past the points, its extrapolation growth.
BOOST_AUTO_TEST_CASE(total_carries_the_grounding_sigma) {
    const auto with_eta_tot = [](std::shared_ptr<DetectorResponse> r) {
        r->tot_eff.tier = TotEffTier::EtaTotTable;
        r->tot_eff.eta_tot = r->eta_fep;
        r->finalize();
        return r;
    };
    const std::shared_ptr<DetectorResponse> plain = with_eta_tot(make_synthetic_nai());
    const std::shared_ptr<DetectorResponse> grounded = with_eta_tot(make_synthetic_nai());

    std::vector<GroundingPoint> pts;
    for (const std::pair<double, double> e_ratio : {std::make_pair(60.0, 1.0),
                                                   std::make_pair(400.0, 1.1),
                                                   std::make_pair(1000.0, 1.25)}) {
        GroundingPoint p;
        p.energy_keV = e_ratio.first;
        p.distance_cm = 25.0;
        p.cos_theta = 1.0;
        p.measured_eff = e_ratio.second * plain->eps_fep(e_ratio.first, 0.0, 0.0, 25.0).value;
        p.frac_stat_sigma = 0.01;
        p.source_key = "src";
        pts.push_back(p);
    }
    ResponseGenerator::ground_to_points(*grounded, pts, /*curve_derived=*/false);
    BOOST_REQUIRE(!grounded->grounding.empty());
    BOOST_REQUIRE(grounded->tot_eff.tier == TotEffTier::EtaTotTable);

    const auto frac2 = [](const EffResult& r) { return (r.sigma / r.value) * (r.sigma / r.value); };
    for (const double e : {662.0, 2000.0}) {   // between the points, and past the highest
        for (const double theta_deg : {0.0, 60.0}) {
            const double theta = theta_deg * kPi / 180.0;
            const EffResult fep0 = plain->eps_fep(e, theta, 0.0, 25.0);
            const EffResult fep1 = grounded->eps_fep(e, theta, 0.0, 25.0);
            const EffResult tot0 = plain->eps_total(e, theta, 0.0, 25.0);
            const EffResult tot1 = grounded->eps_total(e, theta, 0.0, 25.0);
            BOOST_REQUIRE((fep0.value > 0.0) && (tot0.value > 0.0));
            BOOST_CHECK(tot1.flag == fep1.flag);
            const double d_fep = frac2(fep1) - frac2(fep0);
            const double d_tot = frac2(tot1) - frac2(tot0);
            BOOST_CHECK_GT(d_fep, 0.0);
            BOOST_CHECK_MESSAGE(std::fabs(d_tot - d_fep) < 1e-9 * d_fep,
                                e << " keV, " << theta_deg << " deg: grounding adds " << d_tot
                                  << " to the total's frac2 but " << d_fep << " to the FEP's");
        }
    }

    // Past the points: flagged, and growing with the distance from the highest one.
    const EffResult past = grounded->eps_total(2000.0, 0.0, 0.0, 25.0);
    BOOST_CHECK(past.flag == ResponseFlag::GroundingExtrapolated);
    const double growth = model_sigma::grounding_extrapolation_high * std::log(2000.0 / 1000.0);
    BOOST_CHECK_GT(past.sigma / past.value, growth);
}

// The distance form goes through query_position, so an EndcapFront descriptor's offset moves the
// near-field gate exactly as it does for eps_fep - and NOT as a raw crystal-frame distance would.
BOOST_AUTO_TEST_CASE(frac_covariance_distance_form_applies_reference_point) {
    auto r = make_synthetic_nai(0.5, false);
    r->descriptor.reference_point = ReferencePoint::EndcapFront;
    r->provenance.profile = ResponseProfile::FarField;
    const double a = r->transverse_half_extent();
    r->provenance.min_distance_cm = 2.0 * a;
    const double offset = r->descriptor.endcap_front_offset_cm();
    BOOST_REQUIRE_GT(offset, 0.0);
    // Just inside the gate from the crystal face, just outside it from the endcap front.
    // Derive the distance FROM the gate rather than hard-coding 2a: with no near-field
    // table the gate is max(provenance.min_distance_cm, near_regime_a * a), and it moved
    // to 4a in 2026-09 when near_unmodeled was widened to cover 2a-4a (the boost is still
    // 1.75-2.07% out there).  What this case tests is the REFERENCE-POINT conversion, so
    // it must straddle whatever the gate currently is.
    const double gate = std::max(r->provenance.min_distance_cm,
                                 model_sigma::near_regime_a * a);
    const double d = gate - 0.5 * offset;
    const std::vector<double> Es{661.7};

    const std::vector<double> C = r->frac_covariance(Es, 0.0, 0.0, d);
    const EffResult e = r->eps_fep(661.7, 0.0, 0.0, d);
    BOOST_CHECK(e.flag == ResponseFlag::Ok);
    BOOST_CHECK_CLOSE(C[0], (e.sigma / e.value) * (e.sigma / e.value), 1e-9);

    const std::vector<double> C_raw = r->frac_covariance(Es, Eigen::Vector3d(0.0, 0.0, -d));
    const EffResult e_raw = r->eps_fep_at(661.7, Eigen::Vector3d(0.0, 0.0, -d));
    BOOST_CHECK(e_raw.flag == ResponseFlag::NearFieldUnmodeled);
    BOOST_CHECK_CLOSE(C_raw[0], (e_raw.sigma / e_raw.value) * (e_raw.sigma / e_raw.value), 1e-9);
    BOOST_CHECK_GT(C_raw[0], C[0] + 0.5 * model_sigma::near_unmodeled * model_sigma::near_unmodeled);
}

// --- XML round trip ---------------------------------------------------------

BOOST_AUTO_TEST_CASE(xml_round_trip_bit_stable) {
    auto r = make_synthetic_nai(0.5, /*with_grounding=*/true);
    // Give the crystal a filleted front edge and a round-tipped bore so the
    // equality/hash checks below actually cover those two attributes.
    r->descriptor.bullet_radius_cm = 0.8;
    r->descriptor.bore = BoreHoleConfig{0.495, 5.54, /*rounded_tip=*/true};
    // Exercise the optional blocks too: a small 2 x 3 x 4 near-field table.
    add_near_field_table(*r);   // r was finalized before these fields were set
    r->finalize();   // ...and so was the geometry, before the bore/fillet above

    const std::string xml1 = r->to_xml_string();
    std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml1);
    const std::string xml2 = r2->to_xml_string();
    BOOST_REQUIRE_EQUAL(xml1, xml2);
    BOOST_CHECK_EQUAL(r->content_hash(), r2->content_hash());

    // And the reloaded object evaluates identically.
    for (const double E : {40.0, 121.8, 662.0, 2614.0}) {
        const EffResult a = r->eps_fep(E, 0.3, 0.1, 12.0);
        const EffResult b = r2->eps_fep(E, 0.3, 0.1, 12.0);
        BOOST_CHECK_CLOSE(a.value, b.value, 1e-12);
        BOOST_CHECK_CLOSE(a.sigma, b.sigma, 1e-12);
        BOOST_CHECK(a.flag == b.flag);
    }
}

// A near-field table with a crystal K-edge between two of its shape energies: the energy blend stays
// on the query's side of the edge (holding that side's shape energy), the edges round-trip through
// XML, and a table without edges is written as before any were recorded.
BOOST_AUTO_TEST_CASE(near_field_edges_segment_and_round_trip) {
    auto r = make_synthetic_nai(0.5, /*with_grounding=*/false);
    NearFieldModel& nf = r->near_field;
    nf.energies_keV = {30.0, 34.0, 60.0};
    nf.cos_thetas = {0.02, 1.0};
    nf.dists_cm = {2.0, 12.0};
    const double ln_n_at[3] = {0.30, 0.10, 0.05};   // flat in angle and distance, per energy
    nf.ln_n.assign(3 * 2 * 2, 0.0);
    for (size_t e = 0; e < 3; ++e)
        for (size_t c = 0; c < 2; ++c)
            for (size_t d = 0; d < 2; ++d) nf.ln_n[nf.index(e, c, d)] = ln_n_at[e];
    nf.frac_sigma.assign(nf.ln_n.size(), 0.005);
    nf.break_cos_thetas = {0.02, 1.0};
    nf.break_d_cm = {8.0, 6.0, 8.0, 6.0, 8.0, 6.0};
    nf.finalize();

    // No edges (every file written before they were recorded): 32 keV blends 30 and 34 keV.
    const double blended = nf.ln_boost(32.0, 0.5, 5.0);
    BOOST_CHECK(blended < 0.29 && blended > 0.11);
    r->finalize();
    const std::string xml_no_edges = r->to_xml_string();
    const std::string::size_type nf_start = xml_no_edges.find("<NearField>");
    const std::string::size_type nf_end = xml_no_edges.find("</NearField>");
    BOOST_REQUIRE(nf_start != std::string::npos && nf_end != std::string::npos);
    BOOST_CHECK(xml_no_edges.substr(nf_start, nf_end - nf_start).find("Edges") == std::string::npos);
    const uint64_t hash_no_edges = r->content_hash();

    // The NaI K-edge at 33.17 keV: below it only 30 keV, so that is held; above, 34 and 60 blend.
    nf.edges_keV = {33.17};
    nf.finalize();
    BOOST_CHECK_CLOSE(nf.ln_boost(32.0, 0.5, 5.0), 0.30, 1e-9);
    BOOST_CHECK_CLOSE(nf.ln_boost(25.0, 0.5, 5.0), 0.30, 1e-9);
    BOOST_CHECK_CLOSE(nf.ln_boost(33.5, 0.5, 5.0), 0.10, 1e-9);   // above the edge, below 34 keV
    const double above = nf.ln_boost(45.0, 0.5, 5.0);
    BOOST_CHECK(above < 0.10 && above > 0.05);

    r->finalize();
    BOOST_CHECK(r->content_hash() != hash_no_edges);
    const std::string xml = r->to_xml_string();
    std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml);
    BOOST_REQUIRE_EQUAL(r2->near_field.edges_keV.size(), 1u);
    BOOST_CHECK_EQUAL(r2->near_field.edges_keV[0], 33.17);
    BOOST_CHECK_EQUAL(r2->to_xml_string(), xml);
    BOOST_CHECK_EQUAL(r2->content_hash(), r->content_hash());
    BOOST_CHECK_CLOSE(r2->near_field.ln_boost(32.0, 0.5, 5.0), 0.30, 1e-9);
}

// --- GeometryDescriptor::problems() -----------------------------------------
//
// These live here rather than in test_geometry.cpp because GeometryDescriptor
// is part of the io layer, which test_geometry does not link.

namespace {

/// The ANGLE GEM35-70: R = 2.915, L = 6.89, 8 mm fillet, 4.95 mm rounded bore
/// 55.4 mm deep, 0.7 mm dead layer.  A real, legal crystal.
GeometryDescriptor gem35_descriptor() {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{2.915, 6.89});
    gd.bullet_radius_cm = 0.8;
    gd.bore = BoreHoleConfig{0.495, 5.54, /*rounded_tip=*/true};
    gd.dead_layer = DeadLayerConfig{0.07, 0.07003, 0.0};
    gd.crystal_material_index = 0;
    gd.materials = {MaterialSpec::from(make_HPGe())};
    return gd;
}

bool has_problem(const GeometryDescriptor& gd, GeometryProblem p) {
    const std::vector<GeometryProblem> probs = gd.problems();
    return std::find(probs.begin(), probs.end(), p) != probs.end();
}

} // namespace

BOOST_AUTO_TEST_CASE(problems_accepts_real_gem35) {
    const GeometryDescriptor gd = gem35_descriptor();
    BOOST_CHECK(gd.problems().empty());
    // ...and it really does build, asserts and all.
    std::vector<std::unique_ptr<Material>> owned;
    BOOST_CHECK_NO_THROW(gd.build_geometry(owned));
}

BOOST_AUTO_TEST_CASE(problems_flags_bad_materials) {
    // Everything Material's constructor refuses, and NaN; one next to nothing is the vacuum spacer.
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (const double density : {0.0, -5.3, nan, std::numeric_limits<double>::infinity(), 1e-25}) {
        GeometryDescriptor gd = gem35_descriptor();
        gd.materials[0].density_g_per_cm3 = density;
        BOOST_CHECK_EQUAL(has_problem(gd, GeometryProblem::MaterialInvalid), density != 1e-25);
    }
    const std::vector<std::vector<MaterialComponent>> bad = {
        {}, {{0, 1.0}}, {{kMaxZ + 1, 1.0}}, {{32, 0.5}}, {{32, nan}}, {{32, 1.5}, {8, -0.5}}};
    for (const std::vector<MaterialComponent>& composition : bad) {
        GeometryDescriptor gd = gem35_descriptor();
        gd.materials.push_back(MaterialSpec{"unused", 1.0, composition});
        BOOST_CHECK(has_problem(gd, GeometryProblem::MaterialInvalid));
    }
}

BOOST_AUTO_TEST_CASE(problems_flags_bad_fillet) {
    {   // A fillet is a cylinder feature.
        GeometryDescriptor gd = gem35_descriptor();
        gd.set_dimensions(BoxDims{2.0, 2.0, 6.89});
        gd.bore.reset();
        BOOST_CHECK(has_problem(gd, GeometryProblem::BulletOnNonCylinder));
    }
    {   // NaN must be caught rather than compared its way past every test.
        GeometryDescriptor gd = gem35_descriptor();
        gd.bullet_radius_cm = std::numeric_limits<double>::quiet_NaN();
        BOOST_CHECK(has_problem(gd, GeometryProblem::BulletNotFinite));
    }
    {   // rho_c = R - r_b must stay positive.
        GeometryDescriptor gd = gem35_descriptor();
        gd.bullet_radius_cm = 3.0;
        BOOST_CHECK(has_problem(gd, GeometryProblem::BulletTooWide));
    }
    {   // A squat crystal: the fillet is admissible radially but not axially.
        GeometryDescriptor gd = gem35_descriptor();
        gd.set_dimensions(CylinderDims{5.0, 1.0});
        gd.bullet_radius_cm = 2.0;
        gd.bore.reset();
        gd.dead_layer.reset();
        BOOST_CHECK(has_problem(gd, GeometryProblem::BulletTooLong));
    }
    {   // The dead layer offsets the fillet inward until it no longer fits.
        GeometryDescriptor gd = gem35_descriptor();
        gd.set_dimensions(CylinderDims{2.915, 0.5});
        gd.bullet_radius_cm = 0.4;
        gd.bore.reset();
        gd.dead_layer = DeadLayerConfig{0.2, 0.05, 0.2};
        BOOST_CHECK(has_problem(gd, GeometryProblem::BulletNoDeadLayerRoom));
    }
}

BOOST_AUTO_TEST_CASE(problems_flags_bad_bore) {
    {
        GeometryDescriptor gd = gem35_descriptor();
        gd.set_dimensions(BoxDims{2.0, 2.0, 6.89});
        gd.bullet_radius_cm = 0.0;
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreOnNonCylinder));
    }
    {
        GeometryDescriptor gd = gem35_descriptor();
        gd.bore = BoreHoleConfig{0.0, 5.54};
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreNotFinite));
    }
    {
        GeometryDescriptor gd = gem35_descriptor();
        gd.bore = BoreHoleConfig{3.0, 5.54};
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreTooWide));
    }
    {
        GeometryDescriptor gd = gem35_descriptor();
        gd.bore = BoreHoleConfig{0.495, 7.0};
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreTooDeep));
    }
    {   // The tip hemisphere has to fit inside the bore it caps.
        GeometryDescriptor gd = gem35_descriptor();
        gd.bore = BoreHoleConfig{0.6, 0.5, /*rounded_tip=*/true};
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreTipTooBlunt));
    }
    {   // Deep enough that the bore ends inside the fillet, where the crystal
        // has narrowed to less than the bore radius.  Admissible against the
        // full radius, which is exactly why bore_fits() exists.
        GeometryDescriptor gd = gem35_descriptor();
        gd.bore = BoreHoleConfig{2.85, 6.5};
        gd.dead_layer.reset();
        BOOST_REQUIRE_LT(gd.bore->radius, gd.dimensions_cm[0]);
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreOutsideFillet));
    }
    {   // RayTrace cuts the bore out of the ACTIVE cylinder, so the side dead
        // layer -- not the full radius -- is what the bore has to fit inside.
        GeometryDescriptor gd = gem35_descriptor();
        gd.bullet_radius_cm = 0.0;
        gd.bore = BoreHoleConfig{2.5, 5.54};
        gd.dead_layer = DeadLayerConfig{0.07, 0.5, 0.0};
        BOOST_REQUIRE_LT(gd.bore->radius, gd.dimensions_cm[0]);
        BOOST_CHECK(has_problem(gd, GeometryProblem::BoreInsideDeadLayer));
    }
}

// build_geometry()/configure_calculator() must fail loudly in a release build,
// where the Geometry asserts these mirror are compiled out.
BOOST_AUTO_TEST_CASE(build_geometry_rejects_illegal_descriptor) {
    GeometryDescriptor gd = gem35_descriptor();
    gd.bullet_radius_cm = 3.0;   // >= crystal radius
    std::vector<std::unique_ptr<Material>> owned;
    BOOST_CHECK_THROW(gd.build_geometry(owned), std::runtime_error);
}

// Values only a damaged or hand-edited file can have.  Geometry's setters do not look at them.
BOOST_AUTO_TEST_CASE(problems_flags_bad_dead_layer_layers_and_materials) {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    GeometryDescriptor good = gem35_descriptor();
    good.materials.push_back(MaterialSpec::from(make_Aluminum()));
    good.layers.push_back(LayerSpec{1, 0.15, 0.1, 0.0, 6.89});
    good.collimator = CollimatorSpec{1, 2.0, -3.0, 6.89};
    BOOST_CHECK(good.problems().empty());

    // Sets one value to something it can not be, and checks that it is the reported problem
    const auto check = [&good](GeometryProblem expected, auto set) {
        GeometryDescriptor gd = good;
        set(gd);
        const std::vector<GeometryProblem> probs = gd.problems();
        BOOST_REQUIRE(!probs.empty());
        BOOST_CHECK(probs.front() == expected);
        std::vector<std::unique_ptr<Material>> owned;
        BOOST_CHECK_THROW(gd.build_geometry(owned), std::runtime_error);
    };

    using GP = GeometryProblem;
    using GD = GeometryDescriptor;
    for (const double v : {nan, inf, -0.01}) {
        check(GP::DeadLayerNotFinite, [v](GD& gd) { gd.dead_layer->front = v; });
        check(GP::DeadLayerNotFinite, [v](GD& gd) { gd.dead_layer->side = v; });
        check(GP::DeadLayerNotFinite, [v](GD& gd) { gd.dead_layer->back = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.layers[0].front_thickness_cm = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.layers[0].side_thickness_cm = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.collimator->side_thickness_cm = v; });
    }
    for (const double v : {nan, inf, -inf}) {
        check(GP::LayerInvalid, [v](GD& gd) { gd.layers[0].z_start_cm = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.layers[0].z_end_cm = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.collimator->z_start_cm = v; });
        check(GP::LayerInvalid, [v](GD& gd) { gd.collimator->z_end_cm = v; });
    }
    for (const int i : {-1, 2}) {
        check(GP::CrystalMaterialMissing, [i](GD& gd) { gd.crystal_material_index = i; });
        check(GP::LayerInvalid, [i](GD& gd) { gd.layers[0].material_index = i; });
        check(GP::LayerInvalid, [i](GD& gd) { gd.collimator->material_index = i; });
    }
}

// The named accessors must produce exactly the `dimensions_cm` layout that is
// already in every stored response file -- see CRYSTAL DIMENSION CONVENTION in
// geometry/Geometry.h. Geometry-side coverage is in test_dimension_convention.
BOOST_AUTO_TEST_CASE(geometry_descriptor_names_match_the_serialized_vector) {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{3.81, 7.62});
    BOOST_CHECK(gd.shape == DetectorShape::Cylinder);
    BOOST_REQUIRE_EQUAL(gd.dimensions_cm.size(), 2u);
    // Byte-for-byte what every already-written response file holds.
    BOOST_CHECK_EQUAL(gd.dimensions_cm[0], 3.81);
    BOOST_CHECK_EQUAL(gd.dimensions_cm[1], 7.62);

    const CylinderDims back = gd.cylinder_dims();
    BOOST_CHECK_CLOSE(back.radius_cm, 3.81, 1e-12);
    BOOST_CHECK_CLOSE(back.full_length_cm, 7.62, 1e-12);

    GeometryDescriptor bd;
    bd.set_dimensions(BoxDims{0.5, 0.5, 0.5});
    BOOST_CHECK(bd.shape == DetectorShape::Box);
    BOOST_REQUIRE_EQUAL(bd.dimensions_cm.size(), 3u);
    BOOST_CHECK_CLOSE(bd.box_dims().full_length_cm, 0.5, 1e-12);
}

// set_detector_from_dimensions_vector() indexes dimensions_cm behind nothing
// but an assert, so a
// truncated <Dimensions> would read past the end of the vector in a release
// build. Catching it is the whole reason problems() exists.
BOOST_AUTO_TEST_CASE(problems_flags_short_dimensions) {
    GeometryDescriptor gd = gem35_descriptor();
    gd.bore.reset();
    gd.bullet_radius_cm = 0.0;
    gd.dead_layer.reset();
    for (const size_t n : {size_t(0), size_t(1)}) {
        gd.dimensions_cm.assign(n, 2.915);
        BOOST_CHECK_MESSAGE(has_problem(gd, GeometryProblem::DimensionsMissing),
                            "dimensions_cm of size " << n << " must be reported");
        std::vector<std::unique_ptr<Material>> owned;
        BOOST_CHECK_THROW(gd.build_geometry(owned), std::runtime_error);
    }
    // A box needs three.  Assigned raw on purpose: set_dimensions() cannot
    // express this, which is exactly the point of the check.
    gd.shape = DetectorShape::Box;
    gd.dimensions_cm = {2.0, 2.0};
    BOOST_CHECK(has_problem(gd, GeometryProblem::DimensionsMissing));
}

// --- distance / reference-point conventions ---------------------------------
//
// These pin the rules documented in Geometry.h and DESIGN.md. The failure they
// guard against is silent: nothing crashes, every internal self-consistency
// check still passes, and only a comparison against external truth shows the
// few-percent bias. So they are asserted here explicitly.
BOOST_AUTO_TEST_CASE(endcap_offset_excludes_the_dead_layer) {
    GeometryDescriptor gd = gem35_descriptor();
    gd.reference_point = ReferencePoint::EndcapFront;
    gd.dead_layer.reset();
    gd.layers.clear();

    LayerSpec endcap;                 // one 1 mm shell in front of the crystal
    endcap.material_index = 0;
    endcap.front_thickness_cm = 0.1;
    endcap.side_thickness_cm = 0.1;
    endcap.z_start_cm = 0.0;
    endcap.z_end_cm = gd.dimensions_cm[1];
    gd.layers.push_back(endcap);

    const double without_dl = gd.endcap_front_offset_cm();
    BOOST_CHECK_CLOSE(without_dl, 0.1, 1e-9);

    // Adding a dead layer must NOT move the crystal face: it is carved out of
    // the inside of the crystal, so it changes where the ACTIVE volume starts,
    // never how far the crystal is from the endcap.
    gd.dead_layer = DeadLayerConfig{0.07, 0.07, 0.0};
    BOOST_CHECK_MESSAGE(gd.endcap_front_offset_cm() == without_dl,
                        "a dead layer must not change endcap_front_offset_cm: "
                        << gd.endcap_front_offset_cm() << " vs " << without_dl);
}

// The same rule, one level up: a source at a given endcap-referenced distance
// must land at the same place in the crystal frame with or without a dead
// layer. This is the assertion that would have caught the original bug.
BOOST_AUTO_TEST_CASE(query_position_is_unmoved_by_a_dead_layer) {
    auto r = make_synthetic_nai();
    r->descriptor.reference_point = ReferencePoint::EndcapFront;
    r->finalize();
    const Eigen::Vector3d sharp = r->query_position(0.0, 0.0, 5.0);

    r->descriptor.dead_layer = DeadLayerConfig{0.07, 0.07, 0.0};
    r->finalize();
    const Eigen::Vector3d dead = r->query_position(0.0, 0.0, 5.0);

    BOOST_CHECK_MESSAGE(std::fabs(sharp.z() - dead.z()) < 1e-12,
                        "dead layer moved an endcap-referenced source by "
                        << 10.0*std::fabs(sharp.z() - dead.z()) << " mm");

    // And the sign convention: a source in front of the detector is at -z, and
    // further away means more negative.
    BOOST_CHECK_LT(dead.z(), 0.0);
    BOOST_CHECK_LT(r->query_position(0.0, 0.0, 25.0).z(), dead.z());
}

// A box has no radius; problems() must not read one. This guards the whole
// class of "new check rejects a geometry CeeLo has always accepted".
BOOST_AUTO_TEST_CASE(problems_accepts_a_plain_box) {
    GeometryDescriptor gd;
    gd.set_dimensions(BoxDims{0.5, 0.5, 0.5});
    gd.crystal_material_index = 0;
    gd.materials = {MaterialSpec::from(make_CZT())};
    BOOST_CHECK_MESSAGE(gd.problems().empty(),
                        "a plain box must be accepted; first problem: "
                        << (gd.problems().empty() ? "none"
                                                  : to_string(gd.problems().front())));
    gd.dead_layer = DeadLayerConfig{0.01, 0.01, 0.0};
    BOOST_CHECK(gd.problems().empty());
}

BOOST_AUTO_TEST_CASE(problems_flags_crystal_eating_dead_layer) {
    GeometryDescriptor gd = gem35_descriptor();
    gd.bore.reset();
    gd.bullet_radius_cm = 0.0;
    gd.dead_layer = DeadLayerConfig{0.07, 3.0, 0.0};   // side >= crystal radius
    BOOST_CHECK(has_problem(gd, GeometryProblem::DeadLayerTooThick));
}

// A bore wider than the crystal is the bore's problem, not the fillet's --
// otherwise relaxGeometryFeatures() throws away a good fillet for a defect it
// cannot repair.
BOOST_AUTO_TEST_CASE(overwide_bore_is_not_blamed_on_the_fillet) {
    GeometryDescriptor gd = gem35_descriptor();
    gd.bore = BoreHoleConfig{3.0, 5.54};   // >= crystal radius 2.915
    BOOST_CHECK(has_problem(gd, GeometryProblem::BoreTooWide));
    BOOST_CHECK_MESSAGE(!has_problem(gd, GeometryProblem::BoreOutsideFillet),
                        "an over-wide bore must not be reported as a fillet clash");
}

// A failed re-finalize() must not leave the response pointing at freed
// materials: build_geometry() has to validate before it rebuilds `owned`.
BOOST_AUTO_TEST_CASE(failed_refinalize_leaves_response_usable) {
    auto r = make_synthetic_nai();
    const EffResult before = r->eps_fep(662.0, 0.0, 0.0, 12.0);

    r->descriptor.bullet_radius_cm = 99.0;      // illegal: >= crystal radius
    BOOST_CHECK_THROW(r->finalize(), std::runtime_error);

    // The old geometry and material table must still be intact and queryable.
    const EffResult after = r->eps_fep(662.0, 0.0, 0.0, 12.0);
    BOOST_CHECK_CLOSE(before.value, after.value, 1e-9);
}

// An aperture plate (a pinhole collimator in front of the detector) round-trips through the
// geometry XML and moves the content hash; without one the bytes are as before the feature.
BOOST_AUTO_TEST_CASE(aperture_plate_xml_round_trip) {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{3.46, 2.58});
    gd.materials.push_back(MaterialSpec::from(make_HPGe()));
    gd.materials.push_back(MaterialSpec::from(make_Aluminum()));
    gd.materials.push_back(MaterialSpec::from(make_Lead()));
    gd.crystal_material_index = 0;
    gd.layers.push_back({1, 0.15, 0.15, 0.0, 2.58});
    const std::string without = gd.to_xml_string();
    BOOST_CHECK(without.find("AperturePlate") == std::string::npos);

    gd.aperture_plates.push_back({2, 0.73345, 5.0, -2.2, -0.15});
    gd.aperture_plates.push_back({1, 0.0, 5.0, -2.3, -2.2});
    const GeometryDescriptor back = GeometryDescriptor::from_xml_string(gd.to_xml_string());
    BOOST_REQUIRE_EQUAL(back.aperture_plates.size(), 2u);
    BOOST_CHECK_EQUAL(back.aperture_plates[0].material_index, 2);
    BOOST_CHECK_CLOSE(back.aperture_plates[0].hole_radius_cm, 0.73345, 1e-12);
    BOOST_CHECK_CLOSE(back.aperture_plates[0].outer_radius_cm, 5.0, 1e-12);
    BOOST_CHECK_CLOSE(back.aperture_plates[1].z_start_cm, -2.3, 1e-12);
    BOOST_CHECK_EQUAL(back.to_xml_string(), gd.to_xml_string());
    BOOST_CHECK(back.problems().empty());

    // A response with a plate is stamped v6, so a reader that would skip the plate refuses it.
    const std::shared_ptr<DetectorResponse> r = make_synthetic_nai();
    r->descriptor.aperture_plates.push_back({1, 0.5, 5.0, -2.0, -1.0});
    BOOST_CHECK(r->to_xml_string().find("version=\"6\"") != std::string::npos);
    BOOST_CHECK_EQUAL(DetectorResponse::from_xml_string(r->to_xml_string())->to_xml_string(),
                      r->to_xml_string());
}

BOOST_AUTO_TEST_CASE(every_problem_has_a_description) {
    for (int i = 0; i <= static_cast<int>(GeometryProblem::MaterialInvalid); ++i) {
        const char* d = to_string(static_cast<GeometryProblem>(i));
        BOOST_REQUIRE(d != nullptr);
        BOOST_CHECK_GT(std::string(d).size(), 0u);
    }
}

// A sharp-edged, flat-bored crystal must serialize exactly as it did before
// the fillet/rounded-tip feature existed -- otherwise every golden fixture's
// bytes and content_hash move, for a geometry that did not change.
BOOST_AUTO_TEST_CASE(xml_defaults_are_omitted) {
    auto r = make_synthetic_nai();
    r->descriptor.bore = BoreHoleConfig{0.495, 5.54};   // flat bottom
    const std::string xml = r->to_xml_string();
    BOOST_CHECK(xml.find("bulletRadius") == std::string::npos);
    BOOST_CHECK(xml.find("roundedTip") == std::string::npos);
}

// The mirror of the above, and why sm_xmlSerializationVersion is not bumped
// for these attributes: a file written before they existed describes a crystal
// that really was sharp-edged and flat-bottomed, so the defaults are correct.
BOOST_AUTO_TEST_CASE(xml_old_file_defaults_to_sharp) {
    auto r = make_synthetic_nai();
    r->descriptor.bullet_radius_cm = 0.8;
    r->descriptor.bore = BoreHoleConfig{0.495, 5.54, /*rounded_tip=*/true};

    std::string xml = r->to_xml_string();
    BOOST_REQUIRE(xml.find("bulletRadius") != std::string::npos);
    BOOST_REQUIRE(xml.find("roundedTip") != std::string::npos);

    // Strip both attributes, as a pre-feature writer would have left them.
    for (const char* attrib : {"bulletRadius", "roundedTip"}) {
        const size_t pos = xml.find(attrib);
        BOOST_REQUIRE(pos != std::string::npos);
        const size_t end = xml.find('"', xml.find('"', pos) + 1);
        BOOST_REQUIRE(end != std::string::npos);
        xml.erase(pos, end + 1 - pos);
    }

    std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml);
    BOOST_CHECK_EQUAL(r2->descriptor.bullet_radius_cm, 0.0);
    BOOST_REQUIRE(r2->descriptor.bore.has_value());
    BOOST_CHECK(!r2->descriptor.bore->rounded_tip);
}

BOOST_AUTO_TEST_CASE(near_field_table_eval) {
    // ln N = f(ct, ln d) linear in both coords and equal across energies, so
    // PCHIP is exact at nodes AND midpoints (monotone cubic reproduces linear
    // data), and the energy blend is a no-op.
    auto f = [](double ct, double d) { return 0.3 * ct + 0.1 * std::log(d); };

    NearFieldModel nf;
    nf.energies_keV = {60.0, 600.0};
    nf.cos_thetas = {0.1, 0.4, 0.7, 1.0};
    nf.dists_cm = {1.0, 3.0, 9.0};
    const size_t nc = nf.cos_thetas.size();
    const size_t nd = nf.dists_cm.size();
    nf.ln_n.assign(nf.energies_keV.size() * nc * nd, 0.0);
    nf.frac_sigma.assign(nf.ln_n.size(), 0.0);
    for (size_t e = 0; e < nf.energies_keV.size(); ++e)
        for (size_t c = 0; c < nc; ++c)
            for (size_t d = 0; d < nd; ++d) {
                nf.ln_n[nf.index(e, c, d)] = f(nf.cos_thetas[c], nf.dists_cm[d]);
                nf.frac_sigma[nf.index(e, c, d)] =
                    0.001 * double(c + 1) * double(d + 1);
            }

    // (e) ln_boost before finalize() throws.
    BOOST_CHECK_THROW(nf.ln_boost(100.0, 0.5, 5.0), std::exception);

    nf.finalize();

    // (a) exact at nodes.
    for (size_t c = 0; c < nc; ++c)
        for (size_t d = 0; d < nd; ++d)
            BOOST_CHECK_CLOSE(nf.ln_boost(300.0, nf.cos_thetas[c], nf.dists_cm[d]),
                              f(nf.cos_thetas[c], nf.dists_cm[d]), 1e-9);

    // (b) exact at an interior midpoint (linear data).
    BOOST_CHECK_CLOSE(nf.ln_boost(300.0, 0.55, 2.0), f(0.55, 2.0), 1e-6);

    // (c) clamping outside the grid.
    BOOST_CHECK_CLOSE(nf.ln_boost(300.0, 0.5, 0.2),      // d below front -> front
                      f(0.5, nf.dists_cm.front()), 1e-6);
    BOOST_CHECK_CLOSE(nf.ln_boost(300.0, 0.5, 100.0),    // d above back  -> back
                      f(0.5, nf.dists_cm.back()), 1e-6);
    BOOST_CHECK_CLOSE(nf.ln_boost(300.0, 0.01, 3.0),     // ct below front -> front
                      f(nf.cos_thetas.front(), 3.0), 1e-6);

    // (d) node_frac_sigma exact at a node.
    BOOST_CHECK_CLOSE(nf.node_frac_sigma(60.0, nf.cos_thetas[2], nf.dists_cm[1]),
                      0.001 * 3.0 * 2.0, 1e-9);
}

BOOST_AUTO_TEST_CASE(near_field_total_applies_and_round_trips) {
    // Without a near-field total the XML has no such block, and the total is the far-field tier
    //  carried by the kernel - what every pre-existing response serves.
    auto r = make_synthetic_nai(0.5);
    add_near_field_table(*r);   // the FEP's own table, to share a layout with
    const std::string xml_without = r->to_xml_string();
    BOOST_CHECK_EQUAL(xml_without.find("<NearField", xml_without.find("<TotalEfficiency")),
                      std::string::npos);

    const double ct_node = 0.5, d_node = 5.0;
    const Eigen::Vector3d src = source_position(d_node, ct_node);
    const EffResult far = r->eps_total_at(662.0, src);
    const EffResult far_beyond = r->eps_total_at(662.0, source_position(30.0, ct_node));

    NearFieldModel& tn = r->tot_eff.near_field;
    tn = r->near_field;   // same lattice and breakpoints (2 x 3 x 4, breaking at 5-8 cm)
    for (size_t i = 0; i < tn.ln_n.size(); ++i)
        tn.ln_n[i] = -0.04 + 0.005 * double(i);
    tn.frac_sigma.assign(tn.ln_n.size(), 0.01);
    r->tot_eff.finalize();

    // At a node it is the far-field total times exp(ln N_tot), with the node sigma added ...
    const size_t idx = tn.index(1, 1, 1);   // 662 keV, cos 0.5, 5 cm
    const EffResult near = r->eps_total_at(662.0, src);
    BOOST_CHECK_CLOSE(near.value, far.value * std::exp(tn.ln_n[idx]), 1e-9);
    BOOST_CHECK_GT(near.sigma / near.value, far.sigma / far.value);
    // ... and past its breakpoint it does nothing.
    BOOST_CHECK_CLOSE(r->eps_total_at(662.0, source_position(30.0, ct_node)).value,
                      far_beyond.value, 1e-12);
    // The FEP is untouched.
    BOOST_CHECK_EQUAL(r->eps_fep_at(662.0, src).value,
                      DetectorResponse::from_xml_string(xml_without)->eps_fep_at(662.0, src).value);

    // It round trips, and the reloaded response answers the same.
    const std::string xml1 = r->to_xml_string();
    BOOST_CHECK_NE(xml1.find("<NearField", xml1.find("<TotalEfficiency")), std::string::npos);
    const std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml1);
    BOOST_CHECK_EQUAL(xml1, r2->to_xml_string());
    BOOST_CHECK_EQUAL(r->content_hash(), r2->content_hash());
    BOOST_CHECK_CLOSE(r2->eps_total_at(662.0, src).value, near.value, 1e-12);
    BOOST_CHECK_NE(r->content_hash(), DetectorResponse::from_xml_string(xml_without)->content_hash());
}

BOOST_AUTO_TEST_CASE(xml_rejects_future_version) {
    auto r = make_synthetic_nai();
    std::string xml = r->to_xml_string();
    const size_t pos = xml.find("version=\"1\"");
    BOOST_REQUIRE(pos != std::string::npos);
    xml.replace(pos, 11, "version=\"99\"");
    BOOST_CHECK_THROW(DetectorResponse::from_xml_string(xml), std::exception);
}

// --- Accuracy certificate (additive metadata) -------------------------------

namespace {
AccuracyCertificate make_synthetic_certificate() {
    AccuracyCertificate c;
    c.converged = true;
    c.iterations = 0;
    c.cpu_seconds = 12.3456789;
    c.probe_seed_base = 1;
    c.fep_median = 0.0071;
    c.fep_p95 = 0.0138;
    c.fep_max = 0.0301;
    c.tot_median = 0.0092;
    c.tot_p95 = 0.0164;
    for (int i = 0; i < 5; ++i) {
        AccuracyCertificate::Row r;
        r.E_keV = 60.0 + 500.0 * i;
        r.d_cm = 0.5 + 3.0 * i;
        r.cos_theta = 0.2 + 0.15 * i;
        r.phi_deg = 0.0;
        r.mc = 1.0e-3 * (i + 1);
        r.mc_sig = 3.0e-6 * (i + 1);
        r.model = 1.01e-3 * (i + 1);
        r.model_sig = 1.4e-5 * (i + 1);
        r.tag = 0;
        r.pass = (i != 2);
        c.rows.push_back(r);
    }
    return c;
}
}  // namespace

BOOST_AUTO_TEST_CASE(certificate_round_trip) {
    auto r = make_synthetic_nai();
    r->certificate = make_synthetic_certificate();

    const std::string xml1 = r->to_xml_string();
    BOOST_CHECK(xml1.find("<Certificate") != std::string::npos);

    std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml1);
    const AccuracyCertificate& c2 = r2->certificate;
    BOOST_REQUIRE(!c2.empty());
    BOOST_CHECK_EQUAL(c2.converged, true);
    BOOST_CHECK_EQUAL(c2.iterations, 0);
    BOOST_CHECK_CLOSE(c2.cpu_seconds, 12.3456789, 1e-12);
    BOOST_CHECK_EQUAL(c2.probe_seed_base, 1u);
    BOOST_CHECK_CLOSE(c2.fep_p95, 0.0138, 1e-12);
    BOOST_CHECK_CLOSE(c2.tot_p95, 0.0164, 1e-12);
    BOOST_REQUIRE_EQUAL(c2.rows.size(), 5u);
    for (size_t i = 0; i < c2.rows.size(); ++i) {
        const AccuracyCertificate::Row& a = r->certificate.rows[i];
        const AccuracyCertificate::Row& b = c2.rows[i];
        BOOST_CHECK_CLOSE(a.E_keV, b.E_keV, 1e-12);
        BOOST_CHECK_CLOSE(a.d_cm, b.d_cm, 1e-12);
        BOOST_CHECK_CLOSE(a.cos_theta, b.cos_theta, 1e-12);
        BOOST_CHECK_CLOSE(a.mc, b.mc, 1e-12);
        BOOST_CHECK_CLOSE(a.model, b.model, 1e-12);
        BOOST_CHECK_CLOSE(a.model_sig, b.model_sig, 1e-12);
        BOOST_CHECK_EQUAL(a.tag, b.tag);
        BOOST_CHECK_EQUAL(a.pass, b.pass);
    }

    // save/load/save is string-identical.
    const std::string xml2 = r2->to_xml_string();
    BOOST_CHECK_EQUAL(xml1, xml2);
}

BOOST_AUTO_TEST_CASE(certificate_absence_tolerated) {
    // A response WITHOUT a certificate has no <Certificate> element and loads
    // to an empty certificate (back-compat with pre-D-a XML).
    auto r = make_synthetic_nai();
    const std::string xml = r->to_xml_string();
    BOOST_CHECK(xml.find("<Certificate") == std::string::npos);
    std::shared_ptr<DetectorResponse> r2 = DetectorResponse::from_xml_string(xml);
    BOOST_CHECK(r2->certificate.empty());
}

BOOST_AUTO_TEST_CASE(certificate_invariant_content_hash) {
    // The certificate is metadata: adding one must NOT change content_hash,
    // and a with/without pair must hash identically.
    auto bare = make_synthetic_nai();
    const uint64_t h_bare = bare->content_hash();

    auto certd = make_synthetic_nai();
    certd->certificate = make_synthetic_certificate();
    const uint64_t h_certd = certd->content_hash();
    BOOST_CHECK_EQUAL(h_bare, h_certd);

    // And a reload of the certificate-bearing XML still hashes the same.
    std::shared_ptr<DetectorResponse> reload =
        DetectorResponse::from_xml_string(certd->to_xml_string());
    BOOST_CHECK(!reload->certificate.empty());
    BOOST_CHECK_EQUAL(reload->content_hash(), h_bare);
}

namespace {

// Side & back coverage on a response's eta_fep: back columns (cos theta -1 and -0.5) prepended.
void add_back_eta_columns(EtaTable& t) {
    const size_t nc = t.cos_thetas.size();
    std::vector<double> ln_eta, frac_sigma;
    for (size_t e = 0; e < t.energies_keV.size(); ++e) {
        for (const double v : {-0.4, -0.2}) {
            ln_eta.push_back(t.ln_eta[e * nc] + v);
            frac_sigma.push_back(0.02);
        }
        for (size_t c = 0; c < nc; ++c) {
            ln_eta.push_back(t.ln_eta[e * nc + c]);
            frac_sigma.push_back(t.frac_sigma[e * nc + c]);
        }
    }
    t.cos_thetas.insert(t.cos_thetas.begin(), {-1.0, -0.5});
    t.ln_eta = ln_eta;
    t.frac_sigma = frac_sigma;
}

// A small 2 x 2 x 3 side & back near-field table (anchor row at 30 cm) on a covered response.
void add_back_near_field_table(DetectorResponse& r) {
    NearFieldModel& bn = r.back_near_field;
    bn.energies_keV = {60.0, 662.0};
    bn.cos_thetas = {-1.0, -0.5};
    bn.dists_cm = {4.0, 6.0, 30.0};
    bn.ln_n.assign(2 * 2 * 3, 0.0);
    for (size_t i = 0; i < bn.ln_n.size(); ++i)
        if ((i % 3) != 2)
            bn.ln_n[i] = 0.05 - 0.004 * double(i);   // arbitrary; the anchor row stays 0
    bn.frac_sigma.assign(bn.ln_n.size(), 0.01);
    bn.break_cos_thetas = {-1.0, -0.5};
    bn.break_d_cm.assign(4, 30.0);
    r.provenance.back_body_depth_cm = 15.0;
    bn.finalize();
}

// Every optional part of the stored response populated at once (bullet, rounded bore, dead
// layer, endcap reference, eta_tot table + its near field, scatter-in recapture, model transfer,
// grounding with points, near field, side & back columns and near field), so
// content_hash_tracks_every_serialized_field sees them all.
std::shared_ptr<DetectorResponse> make_kitchen_sink_response() {
    auto r = make_synthetic_nai(0.5, /*with_grounding=*/true);
    add_back_eta_columns(r->eta_fep);
    GeometryDescriptor& gd = r->descriptor;
    gd.bullet_radius_cm = 0.4;
    gd.bore = BoreHoleConfig{0.5, 4.0, true};
    gd.dead_layer = DeadLayerConfig{0.07, 0.05, 0.03};
    gd.reference_point = ReferencePoint::EndcapFront;

    r->tot_eff.tier = TotEffTier::EtaTotTable;
    r->tot_eff.eta_tot = r->eta_fep;
    r->scatter_in_recapture = 0.8;
    r->efficiency_scale = 4.0;
    r->model_transfer = SigmaTransferModel{};
    r->floors.fep_far = 0.012;
    r->grounding.curve_derived = true;
    r->grounding.line_frac_sigma = 0.012;
    r->grounding.points.front().scatter_outlier = true;

    ResponseProvenance& p = r->provenance;
    p.ceelo_version = "test-version";
    p.created_utc = "2026-11-01T00:00:00Z";
    p.min_distance_cm = 2.5;
    p.method = ProductionMethod::CurveTransfer;
    p.generation_seed = 1234;
    p.precision_profile = PrecisionProfile::RelaxMild;
    p.back_coverage = BackCoverage::Fine;
    p.n_anchor_angles = 3;

    r->finalize();
    add_near_field_table(*r);
    r->tot_eff.near_field = r->near_field;
    add_back_near_field_table(*r);
    r->tot_eff.back_near_field = r->back_near_field;
    r->tot_eff.finalize();
    return r;
}

// A box crystal with quadrant symmetry: the only layout whose eta table has a phi axis, and the
// "not characterized" total tier.
std::shared_ptr<DetectorResponse> make_quadrant_box_response() {
    auto r = std::make_shared<DetectorResponse>();
    r->descriptor.set_dimensions(BoxDims{1.0, 1.0, 1.5});
    r->descriptor.symmetry = ResponseSymmetry::Quadrant;
    r->descriptor.crystal_material_index = 0;
    r->descriptor.materials = {MaterialSpec::from(make_CZT())};
    r->mu_tables.push_back(MuTable::sample(make_CZT(), 0));

    EtaTable& t = r->eta_fep;
    t.energies_keV = {40.0, 662.0, 3000.0};
    t.cos_thetas = {0.02, 0.5, 1.0};
    t.phis_deg = {0.0, 45.0};
    t.ln_eta.assign(3 * 3 * 2, std::log(0.6));
    t.frac_sigma.assign(3 * 3 * 2, 0.004);
    r->tot_eff.tier = TotEffTier::NotCharacterized;
    r->provenance.kernel_n_rays = 1024;
    r->finalize();
    return r;
}

struct XmlEdit {
    std::string what;
    std::string xml;
};

// Every single edit of `xml` that content_hash_tracks_every_serialized_field makes: each attribute
// value and each element's text changed - the first, middle and last token of a list, a number
// scaled by (1 + 1e-6) and, separately, incremented by one (which is what moves an integer field),
// a string with a character appended - and each element removed whole.
std::vector<XmlEdit> single_edit_variants(const std::string& xml) {
    std::vector<XmlEdit> out;

    const auto edit_span = [&](const size_t begin, const size_t end, const std::string& context) {
        const std::string text = xml.substr(begin, end - begin);
        std::vector<std::pair<size_t, size_t>> toks;  // [start, end) within `text`
        for (size_t i = 0; i < text.size();) {
            while (i < text.size() && std::isspace(static_cast<unsigned char>(text[i]))) ++i;
            const size_t s = i;
            while (i < text.size() && !std::isspace(static_cast<unsigned char>(text[i]))) ++i;
            if (i > s) toks.emplace_back(s, i);
        }

        if (toks.empty()) {  // an empty attribute value
            std::string x = xml;
            x.insert(begin, "x");
            out.push_back({context + " '' -> 'x'", std::move(x)});
            return;
        }

        std::vector<size_t> picks{0, toks.size() / 2, toks.size() - 1};
        picks.erase(std::unique(picks.begin(), picks.end()), picks.end());
        for (const size_t k : picks) {
            const std::string tok = text.substr(toks[k].first, toks[k].second - toks[k].first);
            char* parse_end = nullptr;
            const double v = std::strtod(tok.c_str(), &parse_end);
            std::vector<std::string> replacements;
            if (parse_end && (*parse_end == '\0')) {
                char buf[64];
                std::snprintf(buf, sizeof(buf), "%.17g", (v != 0.0) ? v * (1.0 + 1e-6) : 1e-6);
                replacements.push_back(buf);
                std::snprintf(buf, sizeof(buf), "%.17g", v + 1.0);
                replacements.push_back(buf);
            } else {
                replacements.push_back(tok + "x");
            }

            for (const std::string& rep : replacements) {
                std::string x = xml;
                x.replace(begin + toks[k].first, toks[k].second - toks[k].first, rep);
                out.push_back({context + " token " + std::to_string(k) + " '" + tok + "' -> '"
                                   + rep + "'", std::move(x)});
            }
        }
    };

    // Attribute values.
    for (size_t pos = xml.find("=\""); pos != std::string::npos; pos = xml.find("=\"", pos + 2)) {
        const size_t name_begin = xml.find_last_of(" \t\n<", pos) + 1;
        const size_t value_end = xml.find('"', pos + 2);
        edit_span(pos + 2, value_end, "attribute " + xml.substr(name_begin, pos - name_begin));
    }

    // Element text (and, for each element, its removal).
    for (size_t lt = xml.find('<'); lt != std::string::npos; lt = xml.find('<', lt + 1)) {
        if ((xml[lt + 1] == '/') || (xml[lt + 1] == '?') || (xml[lt + 1] == '!')) continue;
        const size_t name_end = xml.find_first_of(" \t\n/>", lt + 1);
        const std::string name = xml.substr(lt + 1, name_end - lt - 1);
        const size_t gt = xml.find('>', lt);

        const size_t text_end = xml.find('<', gt);
        if ((xml[gt - 1] != '/') && (text_end != std::string::npos)
            && (xml.find_first_not_of(" \t\n", gt + 1) < text_end))
            edit_span(gt + 1, text_end, "text of <" + name + ">");

        // This schema never nests an element inside one of the same name, so the first closing tag
        // is the matching one.
        size_t elem_end = gt + 1;
        if (xml[gt - 1] != '/') {
            const size_t close = xml.find("</" + name + ">", gt);
            if (close == std::string::npos) continue;
            elem_end = close + name.size() + 3;
        }
        std::string x = xml;
        x.erase(lt, elem_end - lt);
        out.push_back({"remove <" + name + "> at " + std::to_string(lt), std::move(x)});
    }

    return out;
}

}  // namespace

BOOST_AUTO_TEST_CASE(content_hash_tracks_every_serialized_field) {
    // content_hash identifies a response by its stored content: two responses must hash alike
    // exactly when they serialize alike.  Checked by editing each value (its first, middle and last
    // token) and removing each element of the XML, one at a time, re-loading it, and asking both
    // questions - so a field added to the XML but left out of the hash (or hashed but not stored,
    // which breaks the save/load identity) fails here without this test having to list the fields,
    // as long as one of the responses below populates it.
    const std::vector<std::pair<std::string, std::shared_ptr<DetectorResponse>>> responses{
        {"synthetic NaI", make_synthetic_nai(0.5, true)},
        {"collimated NaI", make_collimated_nai()},
        {"kitchen sink", make_kitchen_sink_response()},
        {"quadrant box", make_quadrant_box_response()}};

    for (const auto& named : responses) {
        const std::string& name = named.first;
        const DetectorResponse& base = *named.second;
        BOOST_REQUIRE(base.certificate.empty());  // so to_xml_string() is exactly the hashed content

        const std::string base_xml = base.to_xml_string();
        const uint64_t base_hash = base.content_hash();
        BOOST_CHECK_EQUAL(DetectorResponse::from_xml_string(base_xml)->content_hash(), base_hash);

        size_t num_loaded = 0, num_changed = 0;
        for (const XmlEdit& edit : single_edit_variants(base_xml)) {
            std::shared_ptr<DetectorResponse> edited;
            try {
                edited = DetectorResponse::from_xml_string(edit.xml);
            } catch (const std::exception&) {
                continue;  // an edit the reader rejects says nothing about the hash
            }
            ++num_loaded;

            const bool content_changed = (edited->to_xml_string() != base_xml);
            const bool hash_changed = (edited->content_hash() != base_hash);
            num_changed += content_changed;
            BOOST_CHECK_MESSAGE(hash_changed == content_changed,
                                name + ": " + edit.what + (content_changed
                                    ? " changes the content but not content_hash"
                                    : " changes content_hash but not the content"));
        }

        BOOST_TEST_MESSAGE(name + ": " + std::to_string(num_loaded) + " edits loaded, "
                           + std::to_string(num_changed) + " changed the content");
        BOOST_CHECK_MESSAGE(num_changed > 50, name + ": too few edits changed anything ("
                                                  + std::to_string(num_changed) + ")");
    }
}

BOOST_AUTO_TEST_CASE(provenance_generation_choices_optional) {
    // The recorded generation choices round-trip.  A response saved before they were recorded has
    // none of the attributes: it loads with them empty, and hashes as it always did.
    const auto r = make_synthetic_nai(0.5, true);
    const std::string bare_xml = r->to_xml_string();
    BOOST_CHECK(bare_xml.find("precisionProfile") == std::string::npos);
    BOOST_CHECK(bare_xml.find("backCoverage") == std::string::npos);
    BOOST_CHECK(bare_xml.find("anchorAngles") == std::string::npos);
    const auto bare = DetectorResponse::from_xml_string(bare_xml);
    BOOST_CHECK(!bare->provenance.precision_profile);
    BOOST_CHECK(!bare->provenance.back_coverage);
    BOOST_CHECK(!bare->provenance.n_anchor_angles);
    BOOST_CHECK_EQUAL(bare->content_hash(), r->content_hash());

    r->provenance.precision_profile = PrecisionProfile::RelaxMild;
    r->provenance.back_coverage = BackCoverage::None;  // recorded None differs from not recorded
    r->provenance.n_anchor_angles = 3;
    const auto rt = DetectorResponse::from_xml_string(r->to_xml_string());
    BOOST_REQUIRE(rt->provenance.precision_profile && rt->provenance.back_coverage
                  && rt->provenance.n_anchor_angles);
    BOOST_CHECK(*rt->provenance.precision_profile == PrecisionProfile::RelaxMild);
    BOOST_CHECK(*rt->provenance.back_coverage == BackCoverage::None);
    BOOST_CHECK_EQUAL(*rt->provenance.n_anchor_angles, 3);
    BOOST_CHECK_EQUAL(rt->content_hash(), r->content_hash());
    BOOST_CHECK_NE(rt->content_hash(), bare->content_hash());
}

// --- GeometryDescriptor standalone XML --------------------------------------
//
// A host can store a detector's shape before (or without) any response having
// been generated for it, so the geometry has its own <CeeLoGeometry> codec.
// It shares write_detector_node/read_detector_node with DetectorResponse's
// codec, and these tests are what pins that sharing down.

BOOST_AUTO_TEST_CASE(geometry_xml_round_trip_preserves_every_field) {
    const GeometryDescriptor gd = gem35_descriptor();
    const GeometryDescriptor back =
        GeometryDescriptor::from_xml_string(gd.to_xml_string());

    BOOST_CHECK(back.shape == gd.shape);
    BOOST_CHECK(back.reference_point == gd.reference_point);
    BOOST_CHECK(back.symmetry == gd.symmetry);
    BOOST_CHECK_EQUAL(back.crystal_material_index, gd.crystal_material_index);
    BOOST_REQUIRE_EQUAL(back.dimensions_cm.size(), gd.dimensions_cm.size());
    for (size_t i = 0; i < gd.dimensions_cm.size(); ++i)
        BOOST_CHECK_CLOSE(back.dimensions_cm[i], gd.dimensions_cm[i], 1e-9);
    BOOST_CHECK_CLOSE(back.bullet_radius_cm, gd.bullet_radius_cm, 1e-9);

    BOOST_REQUIRE(back.bore.has_value());
    BOOST_CHECK_CLOSE(back.bore->radius, gd.bore->radius, 1e-9);
    BOOST_CHECK_CLOSE(back.bore->depth, gd.bore->depth, 1e-9);
    BOOST_CHECK(back.bore->rounded_tip == gd.bore->rounded_tip);

    BOOST_REQUIRE(back.dead_layer.has_value());
    BOOST_CHECK_CLOSE(back.dead_layer->front, gd.dead_layer->front, 1e-9);
    BOOST_CHECK_CLOSE(back.dead_layer->side, gd.dead_layer->side, 1e-9);
    BOOST_CHECK_CLOSE(back.dead_layer->back, gd.dead_layer->back, 1e-9);

    BOOST_REQUIRE_EQUAL(back.materials.size(), gd.materials.size());
    BOOST_CHECK_EQUAL(back.materials[0].name, gd.materials[0].name);
    BOOST_CHECK_CLOSE(back.materials[0].density_g_per_cm3,
                      gd.materials[0].density_g_per_cm3, 1e-9);
    BOOST_REQUIRE_EQUAL(back.materials[0].composition.size(),
                        gd.materials[0].composition.size());
    for (size_t i = 0; i < gd.materials[0].composition.size(); ++i) {
        BOOST_CHECK_EQUAL(int(back.materials[0].composition[i].Z),
                          int(gd.materials[0].composition[i].Z));
        BOOST_CHECK_CLOSE(back.materials[0].composition[i].mass_fraction,
                          gd.materials[0].composition[i].mass_fraction, 1e-9);
    }

    // Serializing the reloaded descriptor must reproduce the same bytes --
    // that, not field-by-field equality, is what keeps a stored geometry stable.
    BOOST_CHECK_EQUAL(back.to_xml_string(), gd.to_xml_string());
    // And it still builds.
    std::vector<std::unique_ptr<Material>> owned;
    BOOST_CHECK_NO_THROW(back.build_geometry(owned));
}

BOOST_AUTO_TEST_CASE(geometry_xml_round_trips_layers_and_collimator) {
    // The optional blocks the GEM35 descriptor does not exercise.
    GeometryDescriptor gd = gem35_descriptor();
    gd.materials.push_back(MaterialSpec::from(make_Aluminum()));
    gd.layers = {LayerSpec{1, 0.1, 0.15, -0.2, 7.0},
                 LayerSpec{1, 0.05, 0.05, -0.3, 7.1}};
    gd.collimator = CollimatorSpec{1, 0.4, -1.0, 0.0};
    gd.reference_point = ReferencePoint::EndcapFront;
    gd.symmetry = ResponseSymmetry::Quadrant;

    const GeometryDescriptor back =
        GeometryDescriptor::from_xml_string(gd.to_xml_string());
    BOOST_CHECK(back.reference_point == ReferencePoint::EndcapFront);
    BOOST_CHECK(back.symmetry == ResponseSymmetry::Quadrant);
    BOOST_REQUIRE_EQUAL(back.layers.size(), 2u);
    BOOST_CHECK_CLOSE(back.layers[1].front_thickness_cm, 0.05, 1e-9);
    BOOST_CHECK_CLOSE(back.layers[1].z_end_cm, 7.1, 1e-9);
    BOOST_REQUIRE(back.collimator.has_value());
    BOOST_CHECK_CLOSE(back.collimator->side_thickness_cm, 0.4, 1e-9);
    BOOST_CHECK_EQUAL(back.to_xml_string(), gd.to_xml_string());
}

BOOST_AUTO_TEST_CASE(geometry_xml_rejects_wrong_root) {
    // A DetectorResponse payload is NOT a <CeeLoGeometry> document; failing
    // loudly beats silently returning a default-constructed descriptor.
    auto r = make_synthetic_nai();
    BOOST_CHECK_THROW(GeometryDescriptor::from_xml_string(r->to_xml_string()),
                      std::runtime_error);
    BOOST_CHECK_THROW(GeometryDescriptor::from_xml_string("<CeeLoGeometry/>"),
                      std::runtime_error);
}

BOOST_AUTO_TEST_CASE(geometry_xml_matches_response_embedded_detector) {
    // Both codecs write the same <Detector> element; a geometry stored on its
    // own must be byte-identical to the one inside a stored response.
    auto r = make_synthetic_nai(0.5, /*with_grounding=*/true);
    const std::string gxml = r->descriptor.to_xml_string();
    const std::string rxml = r->to_xml_string();

    const size_t b = gxml.find("<Detector");
    BOOST_REQUIRE(b != std::string::npos);
    const size_t e = gxml.rfind("</Detector>");
    BOOST_REQUIRE(e != std::string::npos);
    const std::string detector_block = gxml.substr(b, e + 11 - b);
    BOOST_CHECK(rxml.find(detector_block) != std::string::npos);
}

// --- ProductionMethod -------------------------------------------------------

BOOST_AUTO_TEST_CASE(production_method_round_trips) {
    // Recorded, not inferred: a curve transfer and a quick-MC transfer leave
    // indistinguishable payloads, so the value has to survive the file.
    for (const ProductionMethod m : {ProductionMethod::FullMc,
                                     ProductionMethod::QuickMcTransfer,
                                     ProductionMethod::CurveTransfer}) {
        auto r = make_synthetic_nai();
        r->provenance.method = m;
        std::shared_ptr<DetectorResponse> back =
            DetectorResponse::from_xml_string(r->to_xml_string());
        BOOST_CHECK(back->provenance.method == m);
    }
}

BOOST_AUTO_TEST_CASE(production_method_absent_reads_as_full_mc) {
    // Files written before the attribute existed are full-MC responses.
    auto r = make_synthetic_nai();
    std::string xml = r->to_xml_string();
    const size_t at = xml.find(" method=\"full_mc\"");
    BOOST_REQUIRE(at != std::string::npos);
    xml.erase(at, std::string(" method=\"full_mc\"").size());
    std::shared_ptr<DetectorResponse> back =
        DetectorResponse::from_xml_string(xml);
    BOOST_CHECK(back->provenance.method == ProductionMethod::FullMc);
}

// --- TotEffTier::NotCharacterized -------------------------------------------

// An FEP-only response must REFUSE every eps_total query rather than fall back
// on the bare-crystal kernel: KernelExact is a claim the generator only makes
// after checking that kernel against MC, and a producer with no total data at
// all (an imported FEP characterization, a curve transfer with no total anchor)
// has not earned it.  For a real HPGe the bare kernel omits the housing and all
// peak-to-total structure, and at low energy it lands BELOW the response's own
// eps_fep - impossible - so a host gating cascade summing on "is there a total?"
// would get a confident yes and a wrong correction.
BOOST_AUTO_TEST_CASE(uncharacterized_total_refuses_instead_of_guessing) {
    auto r = make_synthetic_nai();
    r->tot_eff = TotEffPayload();
    r->tot_eff.tier = TotEffTier::NotCharacterized;
    r->tot_eff.finalize();
    BOOST_CHECK(!r->tot_eff.characterized());

    const Eigen::Vector3d pos = r->query_position(0.0, 0.0, 25.0);
    const ApertureQuadrature q = r->make_quadrature(pos);

    // FEP is unaffected - the response still carries a real eta_fep table.
    const EffResult fep = r->eps_fep_at(662.0, pos, q);
    BOOST_CHECK_GT(fep.value, 0.0);
    BOOST_CHECK(fep.flag == ResponseFlag::Ok);

    // Every total path refuses, and says so with NeedsMc rather than a zero a
    // caller could mistake for "the detector cannot see this".
    for (const double E : {60.0, 662.0, 1500.0}) {
        const EffResult tot = r->eps_total_at(E, pos, q);
        BOOST_CHECK_EQUAL(tot.value, 0.0);
        BOOST_CHECK(tot.flag == ResponseFlag::NeedsMc);

        const EffResult pre = r->total_prefactor(E, pos, q);
        BOOST_CHECK_EQUAL(pre.value, 0.0);
        BOOST_CHECK(pre.flag == ResponseFlag::NeedsMc);

        // Empty weights, so a host assembling the kernel itself gets K == 0
        // instead of a bare-crystal kernel it would scale and trust.
        std::vector<double> w{1.0, 2.0};
        std::vector<Eigen::Vector3d> dirs{Eigen::Vector3d::UnitZ()};
        r->total_ray_weights(E, q, w, dirs);
        BOOST_CHECK(w.empty());
        BOOST_CHECK(dirs.empty());
    }
}

// The tier must survive the file, and a file that uses it must be unreadable by
// a build that predates it: a pre-v3 reader maps an unknown tier string onto
// KernelExact, which is exactly the misread the tier exists to prevent.
BOOST_AUTO_TEST_CASE(uncharacterized_total_round_trips_and_stamps_v3) {
    auto r = make_synthetic_nai();
    r->tot_eff = TotEffPayload();
    r->tot_eff.tier = TotEffTier::NotCharacterized;
    r->tot_eff.finalize();

    const std::string xml = r->to_xml_string();
    BOOST_CHECK(xml.find("version=\"3\"") != std::string::npos);
    BOOST_CHECK(xml.find("tier=\"none\"") != std::string::npos);

    std::shared_ptr<DetectorResponse> back =
        DetectorResponse::from_xml_string(xml);
    BOOST_CHECK(back->tot_eff.tier == TotEffTier::NotCharacterized);
    BOOST_CHECK(!back->tot_eff.characterized());

    // A characterized response keeps its old stamp, so no existing file's bytes
    // (or content_hash) move for a feature it does not use.
    BOOST_CHECK(make_synthetic_nai()->to_xml_string().find("version=\"1\"")
                != std::string::npos);
}

BOOST_AUTO_TEST_CASE(fep_window_round_trips_and_defaults) {
    auto r = make_synthetic_nai();
    r->provenance.fep_window_keV = 1.5;
    std::shared_ptr<DetectorResponse> back =
        DetectorResponse::from_xml_string(r->to_xml_string());
    BOOST_CHECK_CLOSE(back->provenance.fep_window_keV, 1.5, 1e-9);

    // Absent (pre-attribute files): fall back to the library default rather
    // than 0, which would make every stored FEP look like a delta function.
    std::string xml = r->to_xml_string();
    const size_t at = xml.find(" fepWindowKeV=");
    BOOST_REQUIRE(at != std::string::npos);
    const size_t end = xml.find('"', xml.find('"', at) + 1);
    xml.erase(at, end + 1 - at);
    std::shared_ptr<DetectorResponse> back2 =
        DetectorResponse::from_xml_string(xml);
    BOOST_CHECK_CLOSE(back2->provenance.fep_window_keV,
                      kDefaultFepWindowKeV, 1e-9);
}

// The detector side of a descriptor is declared onto three different sinks - the query-time
// kernel's Geometry (via GeometryDescriptor::build_geometry), the generator's per-node
// EfficiencyCalculator, and the public configure_calculator.  They must agree: eta is
// measured through a calculator while K traces a Geometry, so a feature one honours and
// another drops makes the response internally inconsistent, and the generator's own probe
// banks cannot see it because they route through the same path it does.
//
// This pins that agreement DIRECTLY - by tracing both sinks and comparing chords - rather
// than by trusting that both happen to call apply_detector_side.  That matters: a test that
// only exercises configure_calculator would still pass if someone re-inlined the mapping
// into the generator and dropped a feature from the copy.
BOOST_AUTO_TEST_CASE(descriptor_declares_the_same_solid_to_every_sink) {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{3.0, 6.0});
    gd.crystal_material_index = 0;
    gd.materials = {MaterialSpec::from(make_NaI())};
    gd.bullet_radius_cm = 0.8;
    gd.bore = BoreHoleConfig{0.5, 4.0, /*rounded_tip=*/true};
    gd.dead_layer = DeadLayerConfig{0.07, 0.07, 0.0};
    BOOST_REQUIRE(gd.problems().empty());

    std::vector<std::unique_ptr<Material>> owned;
    EfficiencyCalculator calc;
    ResponseGenerator::configure_calculator(calc, gd, owned);

    const Geometry& g = calc.geometry();
    BOOST_CHECK_CLOSE(g.bullet_radius(), 0.8, 1e-9);
    BOOST_REQUIRE(g.has_bore_hole());
    BOOST_CHECK(g.bore_hole()->rounded_tip);
    BOOST_REQUIRE(g.has_dead_layer());
    BOOST_CHECK_CLOSE(g.dead_layer()->front, 0.07, 1e-9);

    // And the fillet is not merely recorded, it is traced: a ray clipping the
    // front CORNER must see less active crystal than the same ray would on a
    // sharp cylinder, while a ray down the axis is untouched by the fillet.
    GeometryDescriptor sharp = gd;
    sharp.bullet_radius_cm = 0.0;
    sharp.bore->rounded_tip = false;
    std::vector<std::unique_ptr<Material>> owned_sharp;
    EfficiencyCalculator calc_sharp;
    ResponseGenerator::configure_calculator(calc_sharp, sharp, owned_sharp);

    auto active_len = [](const Geometry& geom, const Eigen::Vector3d& from,
                         const Eigen::Vector3d& dir) {
        double len = 0.0;
        for (const PathSegment& s : geom.trace_ray(from, dir.normalized()))
            if (s.is_scoring) len += s.length();
        return len;
    };

    // Corner-clipping ray: aimed just inside the outer radius at the front face.
    const Eigen::Vector3d src(0.0, 0.0, -20.0);
    const Eigen::Vector3d corner(2.9, 0.0, 0.0);
    BOOST_CHECK_LT(active_len(g, src, corner - src),
                   active_len(calc_sharp.geometry(), src, corner - src));

    // On-axis ray: the fillet is a front-EDGE feature, so it must not change it.
    const Eigen::Vector3d axis(0.0, 0.0, 1.0);
    BOOST_CHECK_CLOSE(active_len(g, src, axis),
                      active_len(calc_sharp.geometry(), src, axis), 1e-6);

    // THE INVARIANT.  Build the same descriptor through the OTHER sink - the query-time
    // kernel's Geometry - and require both to trace identical chords.  This is the pair
    // that actually disagreed: eta was measured on a sharp crystal while K traced the
    // filleted one.  Rays chosen to touch every feature: the corner (fillet), the axis
    // (bore and front dead layer) and a steep side entry (side dead layer, can).
    std::vector<std::unique_ptr<Material>> owned_geom;
    const Geometry kernel_solid = gd.build_geometry(owned_geom);
    const Eigen::Vector3d side(4.5, 0.0, 3.0);
    for (const Eigen::Vector3d& target : {corner, Eigen::Vector3d(0.0, 0.0, 1.0), side}) {
        const Eigen::Vector3d dir =
            (target - src).norm() > 0.0 ? (target - src) : Eigen::Vector3d(0.0, 0.0, 1.0);
        BOOST_CHECK_CLOSE(active_len(kernel_solid, src, dir),
                          active_len(g, src, dir), 1e-9);
    }
}


// ---------------------------------------------------------------------------
// Back structure: a layer whose z_end reaches past the envelope inside it has a back plate, and
// the descriptor's helpers agree with what the ray tracer actually builds.
// ---------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(back_structure_helpers_match_the_trace) {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{3.0, 6.0});
    gd.materials = {MaterialSpec::from(make_HPGe()), MaterialSpec::from(make_Aluminum())};
    MaterialSpec vac;
    vac.name = "Vacuum";
    vac.density_g_per_cm3 = 1.0e-25;
    vac.composition.push_back(MaterialComponent{1, 1.0});
    gd.materials.push_back(vac);
    gd.crystal_material_index = 0;

    LayerSpec gap;                       // 0.4 cm front gap, 0.3 cm side gap
    gap.material_index = 2;
    gap.front_thickness_cm = 0.4;
    gap.side_thickness_cm = 0.3;
    gap.z_end_cm = 6.0;
    LayerSpec can;                       // 0.1 cm Al endcap
    can.material_index = 1;
    can.front_thickness_cm = 0.1;
    can.side_thickness_cm = 0.1;
    can.z_end_cm = 6.0;
    gd.layers = {gap, can};

    // Nothing behind the crystal yet.
    BOOST_CHECK_EQUAL(gd.layer_back_thickness_cm(0), 0.0);
    BOOST_CHECK_EQUAL(gd.layer_back_thickness_cm(1), 0.0);
    BOOST_CHECK_EQUAL(gd.back_structure_extent_cm(), 0.0);

    // A 1.5 cm vacuum gap behind the crystal, then a 0.2 cm Al back plate.
    gd.set_layer_back_thickness_cm(0, 1.5);
    gd.set_layer_back_thickness_cm(1, 0.2);
    BOOST_CHECK_CLOSE(gd.layer_back_thickness_cm(0), 1.5, 1e-9);
    BOOST_CHECK_CLOSE(gd.layer_back_thickness_cm(1), 0.2, 1e-9);
    BOOST_CHECK_CLOSE(gd.back_structure_extent_cm(), 1.7, 1e-9);

    // Re-sizing the inner gap keeps the outer plate's own thickness.
    gd.set_layer_back_thickness_cm(0, 1.0);
    BOOST_CHECK_CLOSE(gd.layer_back_thickness_cm(1), 0.2, 1e-9);
    BOOST_CHECK_CLOSE(gd.back_structure_extent_cm(), 1.2, 1e-9);

    // The front-side quantities do not move.
    BOOST_CHECK_CLOSE(gd.endcap_front_offset_cm(), 0.5, 1e-9);

    const GeometryDescriptor::Envelope env = gd.outer_envelope();
    BOOST_CHECK_CLOSE(env.radius_cm, 3.4, 1e-9);
    BOOST_CHECK_CLOSE(env.z_min_cm, -0.5, 1e-9);
    BOOST_CHECK_CLOSE(env.z_max_cm, 7.2, 1e-9);

    // Clearance coordinates: straight back exits at z_max, straight sideways at the radius, and
    //  straight forward at the endcap front.
    BOOST_CHECK_CLOSE(env.exit_distance_cm(Eigen::Vector3d(0.0, 0.0, 1.0)), 7.2, 1e-9);
    BOOST_CHECK_CLOSE(env.exit_distance_cm(Eigen::Vector3d(1.0, 0.0, 0.0)), 3.4, 1e-9);
    BOOST_CHECK_CLOSE(env.exit_distance_cm(Eigen::Vector3d(0.0, 0.0, -1.0)), 0.5, 1e-9);
    BOOST_CHECK_CLOSE(env.exit_distance_cm(Eigen::Vector3d(0.6, 0.0, 0.8)), 3.4/0.6, 1e-9);

    // A ray along the axis from behind: Al back plate, vacuum gap, then the crystal.
    std::vector<std::unique_ptr<Material>> owned;
    const Geometry geom = gd.build_geometry(owned);
    const std::vector<PathSegment> segs = geom.trace_ray(Eigen::Vector3d(0.0, 0.0, 20.0),
                                                         Eigen::Vector3d(0.0, 0.0, -1.0));
    double al_back = 0.0, crystal = 0.0;
    for (const PathSegment& s : segs) {
        if (s.is_scoring)
            crystal += s.length();
        else if ((s.material == owned.at(1).get()) && (s.t_start < 15.0))
            al_back += s.length();   // the back plate; the front window is further along
    }
    BOOST_CHECK_CLOSE(al_back, 0.2, 1e-6);
    BOOST_CHECK_CLOSE(crystal, 6.0, 1e-6);

    // Hash and XML round trip carry it (z_end is already serialized and hashed).
    const GeometryDescriptor back = GeometryDescriptor::from_xml_string(gd.to_xml_string());
    BOOST_CHECK_CLOSE(back.back_structure_extent_cm(), 1.2, 1e-9);
}


BOOST_AUTO_TEST_CASE(back_plates_cleared_in_place_leave_no_back) {
    // Setting and clearing back plates in place shifts every outer layer's z_end; the rounding that
    //  leaves (about 2e-16 cm) must not read as a back structure - a source behind a detector with
    //  nothing described there is NeedsMc, not "approximate back".
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{3.0, 6.0});
    gd.materials = {MaterialSpec::from(make_HPGe()), MaterialSpec::from(make_Aluminum())};
    gd.crystal_material_index = 0;
    for (int i = 0; i < 4; ++i) {
        LayerSpec l;
        l.material_index = 1;
        l.front_thickness_cm = 0.1;
        l.side_thickness_cm = 0.1;
        l.z_end_cm = 6.0;
        gd.layers.push_back(l);
    }

    uint64_t state = 12345;
    const auto next = [&state]() {   // a small LCG: reproducible, and enough to hit the residue
        state = state * 6364136223846793005ULL + 1442695040888963407ULL;
        return static_cast<double>(state >> 11) / 9007199254740992.0;
    };
    for (int trial = 0; trial < 2000; ++trial) {
        for (int j = 0; j < 6; ++j)
            gd.set_layer_back_thickness_cm(static_cast<size_t>(4 * next()) % 4, 2.0 * next());
        for (size_t k = gd.layers.size(); k-- > 0;)
            gd.set_layer_back_thickness_cm(k, 0.0);
        for (size_t k = 0; k < gd.layers.size(); ++k)
            BOOST_REQUIRE_EQUAL(gd.layer_back_thickness_cm(k), 0.0);
        BOOST_REQUIRE_EQUAL(gd.back_structure_extent_cm(), 0.0);
    }
}


// ---------------------------------------------------------------------------
// Behind the face plane: the response answers beside the detector, and behind a described back;
// only behind an undescribed back is the answer refuse-grade.
// ---------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE(behind_face_plane_policy) {
    const double deg = kPi / 180.0;

    // Angle-flat tables (the synthetic NaI's eta is constant): beside the detector is a plain
    //  answer, and nothing jumps across the face plane.
    auto flat = make_synthetic_nai();
    BOOST_REQUIRE(flat->eta_fep.is_angle_flat());
    const EffResult beside = flat->eps_fep(662.0, 100.0 * deg, 0.0, 20.0);   // z = +3.5 < L
    BOOST_CHECK(beside.flag == ResponseFlag::Ok);
    BOOST_CHECK_GT(beside.value, 0.0);
    const EffResult just_front = flat->eps_fep(662.0, 89.9 * deg, 0.0, 20.0);
    const EffResult just_behind = flat->eps_fep(662.0, 90.1 * deg, 0.0, 20.0);
    BOOST_CHECK_CLOSE(just_front.value, just_behind.value, 1.0);
    BOOST_CHECK_CLOSE(just_front.sigma / just_front.value, just_behind.sigma / just_behind.value, 1.0);

    // Behind the crystal's back plane with nothing described there: refuse-grade, as before.
    const EffResult behind_bare = flat->eps_fep(662.0, 170.0 * deg, 0.0, 30.0);
    BOOST_CHECK(behind_bare.flag == ResponseFlag::NeedsMc);

    // Tables that vary with angle but stop at the grazing node: extrapolated, with an envelope.
    auto tilted = make_synthetic_nai();
    {
        EtaTable& t = tilted->eta_fep;
        for (size_t e = 0; e < t.energies_keV.size(); ++e)
            for (size_t c = 0; c < t.cos_thetas.size(); ++c)
                t.ln_eta[t.index(e, c, 0)] = std::log(0.5) + 0.1 * (1.0 - t.cos_thetas[c]);
        tilted->finalize();
    }
    BOOST_REQUIRE(!tilted->eta_fep.is_angle_flat());
    const EffResult extrap = tilted->eps_fep(662.0, 100.0 * deg, 0.0, 20.0);
    BOOST_CHECK(extrap.flag == ResponseFlag::OutOfRangeClamped);
    BOOST_CHECK_GE(extrap.sigma_model / extrap.value, model_sigma::behind_extrapolation - 1e-12);

    // A described back: behind it is answered, carrying what approximating the back costs.
    auto backed = make_synthetic_nai();
    {
        LayerSpec back;
        back.material_index = 1;   // Al
        back.z_end_cm = 7.62;
        backed->descriptor.layers.push_back(back);
        backed->descriptor.set_layer_back_thickness_cm(1, 0.5);
        backed->finalize();
    }
    BOOST_REQUIRE_GT(backed->descriptor.back_structure_extent_cm(), 0.0);
    const EffResult behind_backed = backed->eps_fep(662.0, 170.0 * deg, 0.0, 30.0);
    BOOST_CHECK(behind_backed.flag != ResponseFlag::NeedsMc);
    BOOST_CHECK_GE(behind_backed.sigma_model / behind_backed.value,
                   model_sigma::back_structure_approx - 1e-12);
    // ...and the back plate attenuates: less than the bare back at 60 keV.
    BOOST_CHECK_LT(backed->eps_fep(60.0, 170.0 * deg, 0.0, 30.0).value,
                   flat->eps_fep(60.0, 170.0 * deg, 0.0, 30.0).value);

    // Behind the face plane a response without side & back nodes is shadow-gated on whatever the
    //  direct path crosses: beside a collimated detector that is the collimator's wall, which
    //  leaves the scatter the removal-only kernel does not count to dominate...
    auto col = make_collimated_nai();
    const EffResult col_beside = col->eps_fep(200.0, 100.0 * deg, 0.0, 30.0);
    BOOST_CHECK((col_beside.flag == ResponseFlag::Shadowed) || (col_beside.flag == ResponseFlag::NeedsMc));
    // ...while beside a bare can the direct path is clear.
    const EffResult flat_beside = flat->eps_fep(200.0, 100.0 * deg, 0.0, 30.0);
    BOOST_CHECK(flat_beside.flag != ResponseFlag::Shadowed);
    BOOST_CHECK(flat_beside.flag != ResponseFlag::NeedsMc);

    // The transfer envelope saturates past 90 degrees rather than falling back toward on-axis.
    const SigmaTransferModel m;
    BOOST_CHECK_CLOSE(m.components(20.0, -0.5, 662.0).offaxis, m.components(20.0, 0.0, 662.0).offaxis, 1e-9);
    BOOST_CHECK_CLOSE(m.components(20.0, -1.0, 662.0).offaxis, m.components(20.0, 0.0, 662.0).offaxis, 1e-9);
}


// Side & back near-field tables: stored only when present (with the body depth they assume), read
//  back identically, applied behind the face plane outside the body and within their anchor row, and
//  refused where they cannot be meant.
BOOST_AUTO_TEST_CASE(back_near_field_round_trip_and_policy) {
    const std::shared_ptr<DetectorResponse> r = make_kitchen_sink_response();
    const std::string xml = r->to_xml_string();
    BOOST_CHECK(xml.find("backBodyDepthCm=") != std::string::npos);
    const size_t first = xml.find("<BackNearField");
    BOOST_REQUIRE(first != std::string::npos);
    BOOST_CHECK(xml.find("<BackNearField", first + 1) > xml.find("<TotalEfficiency"));

    const std::shared_ptr<DetectorResponse> copy = DetectorResponse::from_xml_string(xml);
    BOOST_CHECK_EQUAL(copy->to_xml_string(), xml);
    BOOST_CHECK_EQUAL(copy->content_hash(), r->content_hash());
    BOOST_CHECK_EQUAL(copy->provenance.back_body_depth_cm, 15.0);
    BOOST_CHECK(copy->back_near_field.ln_n == r->back_near_field.ln_n);
    BOOST_CHECK(copy->tot_eff.back_near_field.ln_n == r->tot_eff.back_near_field.ln_n);

    // Without the tables: no trace in the XML, and the hash of a response that never had them.
    const std::shared_ptr<DetectorResponse> bare = DetectorResponse::from_xml_string(xml);
    bare->back_near_field = NearFieldModel{};
    bare->tot_eff.back_near_field = NearFieldModel{};
    bare->provenance.back_body_depth_cm = 0.0;
    bare->finalize();
    const std::string bare_xml = bare->to_xml_string();
    BOOST_CHECK(bare_xml.find("BackNearField") == std::string::npos);
    BOOST_CHECK(bare_xml.find("backBodyDepthCm") == std::string::npos);
    BOOST_CHECK_EQUAL(DetectorResponse::from_xml_string(bare_xml)->content_hash(), bare->content_hash());
    BOOST_CHECK_NE(bare->content_hash(), r->content_hash());

    // Directly behind, past the 15 cm body and inside the 30 cm anchor: the table applies (no
    //  unmodeled flag, a different value); inside the body it does not (what `bare` gives).
    const Eigen::Vector3d behind_body(0.0, 0.0, 15.0 + 2.5);   // d_back = a + 2.5 = 6.31 cm
    const EffResult with = r->eps_fep_at(662.0, behind_body), without = bare->eps_fep_at(662.0, behind_body);
    BOOST_CHECK(with.flag != ResponseFlag::NearFieldUnmodeled);
    BOOST_CHECK_NE(with.value, without.value);
    BOOST_CHECK_NE(r->eps_total_at(662.0, behind_body).value, bare->eps_total_at(662.0, behind_body).value);
    const Eigen::Vector3d in_body(0.0, 0.0, 10.0);
    BOOST_CHECK_EQUAL(r->eps_fep_at(662.0, in_body).value, bare->eps_fep_at(662.0, in_body).value);
    BOOST_CHECK_EQUAL(r->eps_fep_at(662.0, in_body).sigma, bare->eps_fep_at(662.0, in_body).sigma);
    BOOST_CHECK_EQUAL(r->eps_total_at(662.0, in_body).value, bare->eps_total_at(662.0, in_body).value);
    // Past the anchor row, and in front of the face plane, nothing changes either.
    for (const Eigen::Vector3d& p : {Eigen::Vector3d(0.0, 0.0, 60.0), Eigen::Vector3d(0.0, 3.0, -8.0)}) {
        BOOST_CHECK_EQUAL(r->eps_fep_at(662.0, p).value, bare->eps_fep_at(662.0, p).value);
        BOOST_CHECK_EQUAL(r->eps_total_at(662.0, p).value, bare->eps_total_at(662.0, p).value);
    }

    // A back table needs side & back eta columns, and lives behind the face plane.
    {
        const std::shared_ptr<DetectorResponse> uncovered = make_synthetic_nai();
        uncovered->back_near_field = r->back_near_field;
        BOOST_CHECK_THROW(uncovered->finalize(), std::runtime_error);
    }
    {
        const std::shared_ptr<DetectorResponse> front = DetectorResponse::from_xml_string(xml);
        front->back_near_field.cos_thetas = {-0.5, 0.5};
        BOOST_CHECK_THROW(front->finalize(), std::runtime_error);
    }
}


// --- efficiency scale ---------------------------------------------------------

BOOST_AUTO_TEST_CASE(efficiency_scale_multiplies_every_efficiency) {
    // One factor on every efficiency - FEP, total in each tier, and the prefactors a host builds its
    //  own kernel sum with - and on nothing fractional: sigmas scale with the value, flags and the
    //  covariance do not move.
    for (const std::shared_ptr<DetectorResponse>& unit :
         {make_synthetic_nai(0.5, true), make_kitchen_sink_response()}) {
        unit->efficiency_scale = 1.0;
        const std::shared_ptr<DetectorResponse> scaled = DetectorResponse::from_xml_string(unit->to_xml_string());
        scaled->efficiency_scale = 4.0;

        for (const Eigen::Vector3d& pos : {source_position(20.0, 1.0), source_position(3.0, 0.5),
                                           Eigen::Vector3d(0.0, 3.0, -1.0)}) {
            const ApertureQuadrature q1 = unit->make_quadrature(pos), q4 = scaled->make_quadrature(pos);
            for (const double E : {60.0, 662.0, 2000.0}) {
                const EffResult f1 = unit->eps_fep_at(E, pos, q1), f4 = scaled->eps_fep_at(E, pos, q4);
                BOOST_CHECK_CLOSE(f4.value, 4.0 * f1.value, 1e-9);
                BOOST_CHECK_CLOSE(f4.sigma, 4.0 * f1.sigma, 1e-9);
                BOOST_CHECK_CLOSE(f4.sigma_model, 4.0 * f1.sigma_model, 1e-9);
                BOOST_CHECK_EQUAL(static_cast<int>(f4.flag), static_cast<int>(f1.flag));

                const EffResult t1 = unit->eps_total_at(E, pos, q1), t4 = scaled->eps_total_at(E, pos, q4);
                BOOST_CHECK_CLOSE(t4.value, 4.0 * t1.value, 1e-9);
                BOOST_CHECK_CLOSE(t4.sigma, 4.0 * t1.sigma, 1e-9);

                BOOST_CHECK_CLOSE(scaled->fep_prefactor(E, pos, q4).value,
                                  4.0 * unit->fep_prefactor(E, pos, q1).value, 1e-9);
                BOOST_CHECK_CLOSE(scaled->total_prefactor(E, pos, q4).value,
                                  4.0 * unit->total_prefactor(E, pos, q1).value, 1e-9);
            }

            const std::vector<double> es{100.0, 662.0};
            const std::vector<double> c1 = unit->frac_covariance(es, pos, q1);
            const std::vector<double> c4 = scaled->frac_covariance(es, pos, q4);
            BOOST_REQUIRE_EQUAL(c1.size(), c4.size());
            for (size_t i = 0; i < c1.size(); ++i)
                BOOST_CHECK_CLOSE(c4[i], c1[i], 1e-9);
        }
    }
}

BOOST_AUTO_TEST_CASE(efficiency_scale_serialization) {
    const std::shared_ptr<DetectorResponse> unit = make_synthetic_nai(0.5, true);
    const std::string unit_xml = unit->to_xml_string();
    BOOST_CHECK(unit_xml.find("EfficiencyScale") == std::string::npos);  // 1 is not written

    const std::shared_ptr<DetectorResponse> scaled = DetectorResponse::from_xml_string(unit_xml);
    scaled->efficiency_scale = 4.0;
    const std::string xml = scaled->to_xml_string();
    BOOST_CHECK(xml.find("<EfficiencyScale>") != std::string::npos);
    // Stamped v5, so a reader that would skip the element refuses the file instead.
    BOOST_CHECK(xml.find("version=\"5\"") != std::string::npos);
    BOOST_CHECK_NE(scaled->content_hash(), unit->content_hash());

    const std::shared_ptr<DetectorResponse> back = DetectorResponse::from_xml_string(xml);
    BOOST_CHECK_EQUAL(back->efficiency_scale, 4.0);
    BOOST_CHECK_EQUAL(back->to_xml_string(), xml);
    BOOST_CHECK_EQUAL(back->content_hash(), scaled->content_hash());

    // Back at 1: the bytes and hash of a response that was never scaled.
    back->efficiency_scale = 1.0;
    BOOST_CHECK_EQUAL(back->to_xml_string(), unit_xml);
    BOOST_CHECK_EQUAL(back->content_hash(), unit->content_hash());

    for (const double bad : {0.0, -4.0, std::numeric_limits<double>::quiet_NaN(),
                             std::numeric_limits<double>::infinity()}) {
        const std::shared_ptr<DetectorResponse> r = DetectorResponse::from_xml_string(unit_xml);
        r->efficiency_scale = bad;
        BOOST_CHECK_THROW(r->finalize(), std::runtime_error);
    }

    std::string bad_xml = xml;
    const size_t pos = bad_xml.find("<EfficiencyScale>");
    bad_xml.insert(pos + std::string("<EfficiencyScale>").size(), "-");
    BOOST_CHECK_THROW(DetectorResponse::from_xml_string(bad_xml), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(efficiency_scale_grounds_against_the_whole_detector) {
    // Points that are the whole detector's efficiency - four elements' worth - need no correction
    //  once the response carries the scale: k(E) stays the correction to the one element.
    const std::shared_ptr<DetectorResponse> element = make_synthetic_nai(0.5, false);
    const std::shared_ptr<DetectorResponse> resp = DetectorResponse::from_xml_string(element->to_xml_string());
    resp->efficiency_scale = 4.0;

    std::vector<GroundingPoint> points;
    for (const double E : {100.0, 300.0, 662.0, 1332.0}) {
        GroundingPoint gp;
        gp.energy_keV = E;
        gp.distance_cm = 25.0;
        gp.cos_theta = 1.0;
        gp.frac_stat_sigma = 0.01;
        gp.measured_eff = 4.0 * element->eps_fep(E, 0.0, 0.0, 25.0).value;
        points.push_back(gp);
    }
    ResponseGenerator::ground_to_points(*resp, points, false);

    for (const double E : {100.0, 662.0, 1332.0}) {
        bool clamped = false;
        BOOST_CHECK_SMALL(resp->grounding.eval_ln_k(E, clamped), 1e-6);
        BOOST_CHECK_CLOSE(resp->eps_fep(E, 0.0, 0.0, 25.0).value,
                          4.0 * element->eps_fep(E, 0.0, 0.0, 25.0).value, 1e-4);
    }
}

// One source with many lines (an Eu-152 calibration, say) supplies most of the points; knots at
// quantiles of the points then all fall in its range, and one interval spans the whole low-energy
// end, where the model's shape error is largest.  Knots spread in ln-E keep the low end resolved.
BOOST_AUTO_TEST_CASE(grounding_knots_follow_ln_energy_not_point_count) {
    const std::shared_ptr<DetectorResponse> resp = make_synthetic_nai(0.5, false);

    // True correction: a 6% bump at ~80 keV on a slow trend.
    const auto true_ln_k = [](double E) {
        const double u = (std::log(E) - std::log(80.0)) / 0.35;
        return 0.06 * std::exp(-u * u) + 0.01 * std::log(E / 300.0);
    };

    std::vector<GroundingPoint> points;
    const auto add = [&](double E, const std::string& source) {
        GroundingPoint gp;
        gp.energy_keV = E;
        gp.distance_cm = 25.0;
        gp.cos_theta = 1.0;
        gp.frac_stat_sigma = 0.003;
        gp.frac_cert_sigma = 0.005;
        gp.source_key = source;
        gp.measured_eff = resp->eps_fep(E, 0.0, 0.0, 25.0).value * std::exp(true_ln_k(E));
        points.push_back(gp);
    };
    for (const double E : {40.0, 60.0, 81.0, 122.0})
        add(E, "low");
    for (int i = 0; i < 40; ++i)
        add(240.0 * std::pow(1400.0 / 240.0, i / 39.0), "many-line");
    ResponseGenerator::ground_to_points(*resp, points, /*curve_derived=*/false);

    const std::vector<double>& knots = resp->grounding.knot_ln_energies;
    BOOST_REQUIRE_EQUAL(knots.size(), 6u);
    // Quantiles would put the second knot at the 9th point - inside the many-line range.
    BOOST_CHECK_LT(std::exp(knots[1]), 130.0);
    for (size_t i = 0; i + 1 < knots.size(); ++i)
        BOOST_CHECK_LT(knots[i + 1] - knots[i], std::log(3.0));

    // Every knot sits on a measured energy.
    for (const double k : knots) {
        bool on_point = false;
        for (const GroundingPoint& gp : points)
            on_point = on_point || (std::fabs(std::log(gp.energy_keV) - k) < 1e-9);
        BOOST_CHECK(on_point);
    }

    // The bump is recovered at the low-energy points, and the many-line range is not disturbed.
    for (const GroundingPoint& gp : points) {
        bool clamped = false;
        const double err = resp->grounding.eval_ln_k(gp.energy_keV, clamped) - true_ln_k(gp.energy_keV);
        BOOST_CHECK_MESSAGE(std::fabs(err) < 0.015, gp.energy_keV << " keV: ln k off by " << err);
    }
}

// The points' extra scatter, estimated by REML from the fit itself: a known scatter is recovered,
// gross outliers do not set it (they are flagged, and still fit to), and it stays within its bounds.
namespace {
std::vector<GroundingPoint> scattered_points(const DetectorResponse& resp, double scatter, unsigned seed,
                                             const std::vector<std::pair<double, double>>& outliers = {}) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> unit(0.0, 1.0);
    std::vector<GroundingPoint> points;
    for (int i = 0; i < 80; ++i) {
        GroundingPoint gp;
        gp.energy_keV = 50.0 * std::pow(1500.0 / 50.0, i / 79.0);
        gp.distance_cm = 25.0;
        gp.cos_theta = 1.0;
        gp.frac_stat_sigma = 0.003;
        gp.frac_cert_sigma = 0.005;
        gp.source_key = (i % 2) ? "a" : "b";
        gp.measured_eff = resp.eps_fep(gp.energy_keV, 0.0, 0.0, 25.0).value * 1.03
                          * std::exp(gp.frac_stat_sigma * unit(rng) + scatter * unit(rng));
        points.push_back(gp);
    }
    for (const auto& eo : outliers) {  // (index, factor)
        points[static_cast<size_t>(eo.first)].measured_eff *= eo.second;
    }
    return points;
}
GroundingOptions estimating(double lo = 0.0025, double hi = 0.025) {
    GroundingOptions o;
    o.estimate_line_scatter = true;
    o.min_line_frac_sigma = lo;
    o.max_line_frac_sigma = hi;
    return o;
}
}  // namespace

BOOST_AUTO_TEST_CASE(grounding_estimates_line_scatter) {
    const std::shared_ptr<DetectorResponse> resp = make_synthetic_nai(0.5, false);

    // Each true scatter, over a few noise draws: the estimate's median is close to it.
    for (const double scatter : {0.005, 0.01, 0.02}) {
        std::vector<double> estimates;
        for (unsigned seed = 1; seed <= 9; ++seed) {
            ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, scatter, seed), false, estimating());
            estimates.push_back(resp->grounding.line_frac_sigma);
        }
        std::sort(estimates.begin(), estimates.end());
        BOOST_CHECK_MESSAGE(std::fabs(estimates[4] / scatter - 1.0) < 0.25,
                            "true scatter " << scatter << ": median estimate " << estimates[4]);
    }

    // Consistent points: the estimate goes to its lower bound, and is recorded.
    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.0, 3), false, estimating());
    BOOST_CHECK_CLOSE(resp->grounding.line_frac_sigma, 0.0025, 1e-6);

    // Far too scattered for the upper bound: held at it.
    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.08, 3), false, estimating());
    BOOST_CHECK_CLOSE(resp->grounding.line_frac_sigma, 0.025, 1e-6);
}

BOOST_AUTO_TEST_CASE(grounding_line_scatter_ignores_gross_outliers) {
    const std::shared_ptr<DetectorResponse> resp = make_synthetic_nai(0.5, false);
    const std::vector<std::pair<double, double>> outliers{{10, 0.75}, {40, 1.20}, {65, 0.85}};

    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.005, 5), false, estimating());
    const double clean = resp->grounding.line_frac_sigma;

    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.005, 5, outliers), false,
                                        estimating());
    const GroundingBlock& g = resp->grounding;
    BOOST_CHECK_CLOSE(g.line_frac_sigma, clean, 15.0 /*percent*/);
    for (size_t i = 0; i < g.points.size(); ++i) {
        const bool is_outlier = (i == 10) || (i == 40) || (i == 65);
        if (is_outlier) BOOST_CHECK_MESSAGE(g.points[i].scatter_outlier, "point " << i << " not flagged");
    }
    // Still fit to: all 80 points are in the block.
    BOOST_CHECK_EQUAL(g.points.size(), 80u);

    // The flags and the scatter survive a save and load, and are part of the content.
    const std::string xml = resp->to_xml_string();
    const std::shared_ptr<DetectorResponse> back = DetectorResponse::from_xml_string(xml);
    BOOST_CHECK_CLOSE(back->grounding.line_frac_sigma, g.line_frac_sigma, 1e-9);
    for (size_t i = 0; i < g.points.size(); ++i)
        BOOST_CHECK_EQUAL(back->grounding.points[i].scatter_outlier, g.points[i].scatter_outlier);
    BOOST_CHECK_EQUAL(back->content_hash(), resp->content_hash());
}

BOOST_AUTO_TEST_CASE(grounding_without_scatter_is_unchanged) {
    // Not asked for, nothing is added or flagged, and nothing new is written - an existing
    // response keeps its bytes.  A fixed scatter (no estimate) is just the lower bound.
    const std::shared_ptr<DetectorResponse> resp = make_synthetic_nai(0.5, false);
    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.01, 7, {{10, 0.7}}), false);
    BOOST_CHECK_EQUAL(resp->grounding.line_frac_sigma, 0.0);
    for (const GroundingPoint& p : resp->grounding.points) BOOST_CHECK(!p.scatter_outlier);
    const std::string xml = resp->to_xml_string();
    BOOST_CHECK(xml.find("lineSigma") == std::string::npos);
    BOOST_CHECK(xml.find("scatterOutlier") == std::string::npos);

    GroundingOptions fixed;
    fixed.min_line_frac_sigma = 0.004;
    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.01, 7), false, fixed);
    BOOST_CHECK_CLOSE(resp->grounding.line_frac_sigma, 0.004, 1e-9);

    // Curve-derived points take no scatter.
    ResponseGenerator::ground_to_points(*resp, scattered_points(*resp, 0.01, 7), true, estimating());
    BOOST_CHECK_EQUAL(resp->grounding.line_frac_sigma, 0.0);
}

// Few, sparse points: a knot target that lands on an energy already taken is made up by splitting
// the widest interval that has a point inside it, so the knot count is kept.
BOOST_AUTO_TEST_CASE(grounding_knots_made_up_when_targets_coincide) {
    const std::shared_ptr<DetectorResponse> resp = make_synthetic_nai(0.5, false);
    std::vector<GroundingPoint> points;
    for (const double E : {50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0}) {
        GroundingPoint gp;
        gp.energy_keV = E;
        gp.distance_cm = 25.0;
        gp.cos_theta = 1.0;
        gp.frac_stat_sigma = 0.01;
        gp.measured_eff = 1.02 * resp->eps_fep(E, 0.0, 0.0, 25.0).value;
        points.push_back(gp);
    }
    ResponseGenerator::ground_to_points(*resp, points, /*curve_derived=*/false);

    const std::vector<double>& knots = resp->grounding.knot_ln_energies;
    BOOST_CHECK_EQUAL(knots.size(), 6u);
    for (size_t i = 0; i + 1 < knots.size(); ++i)
        BOOST_CHECK_GT(knots[i + 1] - knots[i], 0.01);
    for (const GroundingPoint& gp : points) {
        bool clamped = false;
        BOOST_CHECK_CLOSE(std::exp(resp->grounding.eval_ln_k(gp.energy_keV, clamped)), 1.02, 0.05);
    }
}
