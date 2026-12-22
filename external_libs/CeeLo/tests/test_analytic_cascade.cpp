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

// Deterministic unit tests for the fully-analytic cascade-summing path
// (compute_cascade_analytic) and the shared LevelDag combinatorics. A mock
// EfficiencyProvider returns fixed efficiencies per energy so every summing
// factor is checkable by hand (exact arithmetic, NO Monte Carlo). Analytic-vs-
// FullRealization MC agreement is covered in test_analytic_cascade_nuclides
// (against a frozen eps + FR reference), so it is not duplicated here.

#define BOOST_TEST_MODULE AnalyticCascade
#include <boost/test/unit_test.hpp>

#include "cascade/AnalyticCascade.h"
#include "cascade/CascadeSummingProgram.h"
#include "cascade/CascadeTypes.h"
#include "cascade/LevelDag.h"
#include "efficiency/EfficiencyCalculator.h"
#include "test_fep_window.h"

#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <random>
#include <vector>

using namespace ceelo;

namespace {

// Provider returning a fixed FEP/total efficiency per energy (nearest match
// within tol), so the DP arithmetic is exact and independent of any MC.
class MockProvider : public EfficiencyProvider {
public:
    void set(double E, double fep, double total) { m_[E] = {fep, total}; }
    double fep(double E) const override { return get(E).first; }
    double total(double E) const override { return get(E).second; }
    bool has(double E) const override { return find(E) != nullptr; }
private:
    const std::pair<double, double>* find(double E) const {
        const std::pair<double, double>* best = nullptr;
        double bd = 0.2;
        for (const auto& kv : m_) {
            const double d = std::abs(kv.first - E);
            if (d <= bd) { bd = d; best = &kv.second; }
        }
        return best;
    }
    std::pair<double, double> get(double E) const {
        const auto* p = find(E);
        return p ? *p : std::pair<double, double>{0.0, 0.0};
    }
    std::map<double, std::pair<double, double>> m_;
};

// Co-57-like scheme: member 0 = 136.47 (direct-to-ground, primary), member 1 =
// 122.06 (via 14.41 level), member 2 = 14.41. EC-K feed on the top level.
DecayCascade make_co57_like(double feed_ecK) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    dc.members.resize(3);
    dc.members[0].energy_keV = 136.47;
    dc.members[1].energy_keV = 122.06;
    dc.members[2].energy_keV = 14.41;
    for (auto& m : dc.members) m.type = CascadeParticleType::Gamma;
    LevelScheme& ls = dc.level_scheme;
    ls.daughter_Z = 26;
    ls.levels.resize(3);
    ls.levels[2].feeding = 1.0;
    ls.levels[2].feed_ecK = feed_ecK;
    ls.levels[2].out.push_back({0, 0, 136.47, 0.115, 0.91, 0, 0, 0, 0});
    ls.levels[2].out.push_back({1, 1, 122.06, 0.885, 0.91, 0, 0, 0, 0});
    ls.levels[1].out.push_back({0, 2, 14.41, 1.000, 0.10, 0, 0, 0, 0});
    ls.valid = true;
    return dc;
}

// Co-60-like sequential scheme: level2 --(1173,gm0)--> level1 --(1332,gm1)--> gnd.
DecayCascade make_co60_like(double pg = 0.9998) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 28;
    dc.members.resize(2);
    dc.members[0].energy_keV = 1173.2;
    dc.members[1].energy_keV = 1332.5;
    for (auto& m : dc.members) m.type = CascadeParticleType::Gamma;
    LevelScheme& ls = dc.level_scheme;
    ls.daughter_Z = 28;
    ls.levels.resize(3);
    ls.levels[2].feeding = 1.0;
    ls.levels[2].out.push_back({1, 0, 1173.2, 1.0, pg, 0, 0, 0, 0});
    ls.levels[1].out.push_back({0, 1, 1332.5, 1.0, pg, 0, 0, 0, 0});
    ls.valid = true;
    return dc;
}

// Sequential 3-gamma scheme: level3 --(60,gm0)--> level2 --(40,gm1)--> level1
// --(100,gm2)--> gnd, per-transition p_gamma configurable.
DecayCascade make_seq3(double p0, double p1, double p2) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 0;
    dc.members.resize(3);
    dc.members[0].energy_keV = 60.0;
    dc.members[1].energy_keV = 40.0;
    dc.members[2].energy_keV = 100.0;
    for (auto& m : dc.members) m.type = CascadeParticleType::Gamma;
    LevelScheme& ls = dc.level_scheme;
    ls.levels.resize(4);
    ls.levels[3].feeding = 1.0;
    ls.levels[3].out.push_back({2, 0, 60.0, 1.0, p0, 0, 0, 0, 0});
    ls.levels[2].out.push_back({1, 1, 40.0, 1.0, p1, 0, 0, 0, 0});
    ls.levels[1].out.push_back({0, 2, 100.0, 1.0, p2, 0, 0, 0, 0});
    ls.valid = true;
    return dc;
}

DecayCascade make_residual_like() {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members = {
        {100.0, CascadeParticleType::Gamma, 0.75},
        {50.0, CascadeParticleType::Gamma, 0.20},
        {150.0, CascadeParticleType::Gamma, 0.10}
    };
    dc.level_scheme.levels.resize(2);
    dc.level_scheme.levels[1].feeding = 1.0;
    dc.level_scheme.levels[1].out.push_back(
        {0, 0, 100.0, 1.0, 0.75, 0.25, 0, 0, 0});
    dc.level_scheme.valid = true;
    dc.residual_transitions.push_back(
        {1, 50.0, 0.40, 0.20, 0.30, 0.10, 0.0, 0.0, 0.0, 0.0, 0.0});
    dc.residual_transitions.push_back(
        {2, 150.0, 0.90, 0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    return dc;
}

DecayCascade make_single_gamma_branch(double energy, bool valid,
                                      double branch_weight = 1.0) {
    DecayCascade dc;
    dc.branch_weight = branch_weight;
    dc.members = {{energy, CascadeParticleType::Gamma, 1.0}};
    if (valid) {
        dc.level_scheme.levels.resize(2);
        dc.level_scheme.levels[1].feeding = 1.0;
        dc.level_scheme.levels[1].out.push_back(
            {0, 0, energy, 1.0, 1.0, 0, 0, 0, 0});
        dc.level_scheme.valid = true;
    }
    return dc;
}

}  // namespace

BOOST_AUTO_TEST_CASE(invalid_branch_completeness_is_peak_specific) {
    DecayCascade primary100 = make_single_gamma_branch(100.0, true);
    DecayCascade primary120 = make_single_gamma_branch(120.0, true);
    DecayCascade invalid_feeder;
    invalid_feeder.branch_weight = 0.5;
    invalid_feeder.members = {
        {40.0, CascadeParticleType::Gamma, 0.40},
        {60.0, CascadeParticleType::Gamma, 0.30}
    };
    invalid_feeder.members[0].coincident.push_back({1, 0.75});
    invalid_feeder.members[1].coincident.push_back({0, 1.00});
    DecayCascade invalid_primary = make_single_gamma_branch(200.0, false, 0.8);

    MockProvider eff;
    for (double e : {40.0, 60.0, 100.0, 120.0, 200.0})
        eff.set(e, 0.1, 0.2);
    const std::vector<DecayCascade> cascades = {
        primary100, primary120, invalid_feeder, invalid_primary};
    const auto result = compute_cascade_analytic(
        cascades, {{100.0, 0.1}, {120.0, 0.1}, {200.0, 0.1}}, eff);
    BOOST_REQUIRE_EQUAL(result.size(), 3u);
    BOOST_REQUIRE(result[0].found && result[1].found && result[2].found);
    BOOST_CHECK(!result[0].summing_model_complete);  // the invalid 40+60 pair, from its links
    BOOST_CHECK_CLOSE(result[0].c_in, 0.5 * std::min(0.40 * 0.75, 0.30 * 1.00) * 0.1 * 0.1 / 0.1, 1e-9);
    BOOST_CHECK(result[1].summing_model_complete);   // rejected branch cannot feed 120
    BOOST_CHECK(!result[2].summing_model_complete);  // primary itself is rejected
}

BOOST_AUTO_TEST_CASE(malformed_gamma_member_references_fail_closed) {
    MockProvider eff;
    eff.set(100.0, 0.1, 0.2);

    auto malformed = [](int gamma_member, CascadeParticleType member_type) {
        DecayCascade dc;
        dc.branch_weight = 1.0;
        dc.members = {{100.0, member_type, 1.0}};
        dc.level_scheme.levels.resize(2);
        dc.level_scheme.levels[1].feeding = 1.0;
        LevelOutTransition tr;
        tr.to_level = 0;
        tr.gamma_member = gamma_member;
        tr.gamma_keV = 100.0;
        tr.weight = 1.0;
        tr.p_gamma = 0.5;
        dc.level_scheme.levels[1].out.push_back(tr);
        dc.level_scheme.valid = true;
        return dc;
    };

    const std::vector<DecayCascade> bad = {
        malformed(-1, CascadeParticleType::Gamma),
        malformed(1, CascadeParticleType::Gamma),
        malformed(0, CascadeParticleType::Xray)
    };
    for (const DecayCascade& dc : bad) {
        BOOST_CHECK_THROW(
            compute_cascade_analytic({dc}, {{100.0, 0.1}}, eff),
            std::invalid_argument);
        BOOST_CHECK_THROW(
            EfficiencyCalculator::cascade_sum_pair_channels(
                {dc}, 0, 0, 100.0, 0.1),
            std::invalid_argument);

        EfficiencyCalculator calc;
        calc.set_fep_window_keV(kTestFepWindowKeV);
        CascadeConfig cfg;
        cfg.cascades = {dc};
        cfg.peaks = {{100.0, 0.1}};
        cfg.num_events = 1;
        cfg.num_threads = 1;
        for (CascadeMethod method : {CascadeMethod::Conditional,
                                     CascadeMethod::FullRealization}) {
            cfg.method = method;
            BOOST_CHECK_THROW(calc.compute_cascade(cfg), std::invalid_argument);
        }
    }
}

BOOST_AUTO_TEST_CASE(invalid_pair_diagnostic_uses_positron_outcome_mass) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members = {
        {489.0, CascadeParticleType::Gamma, 1.0},
        {510.998950, CascadeParticleType::Annih511, 0.9}
    };
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::Other, -1, 0.8, 0.8, 0.0, 0.0, 0.0},
        {WeakOutcomeKind::Positron, -1, 0.2, 0.0, 0.0, 0.0, 1000.0}
    };
    BOOST_CHECK(!cascade_invalid_branch_can_feed_peak(dc, 999.998950, 1e-6));
    BOOST_CHECK(!cascade_invalid_branch_can_feed_peak(dc, 1021.997900, 1e-6));
    dc.weak_outcome_law.outcomes[1].selected_mass = 0.2;
    BOOST_CHECK(cascade_invalid_branch_can_feed_peak(dc, 999.998950, 1e-6));
    BOOST_CHECK(cascade_invalid_branch_can_feed_peak(dc, 1021.997900, 1e-6));
}

BOOST_AUTO_TEST_CASE(fallback_forest_projects_links_and_preserves_marginals) {
    DecayCascade dc;
    dc.members = {
        {100.0, CascadeParticleType::Gamma, 0.8},
        {200.0, CascadeParticleType::Gamma, 0.4},
        {300.0, CascadeParticleType::Gamma,
         std::numeric_limits<double>::quiet_NaN()}
    };
    // Directional implications disagree: 0->1 gives raw J=.76 -> .40,
    // 1->0 gives raw J=.04 -> Frechet lower bound .20. The latter has the
    // stronger departure from independence (.12), so it deterministically wins.
    dc.members[0].coincident.push_back({1, 0.95});
    dc.members[1].coincident.push_back({0, 0.10});
    dc.members[0].coincident.push_back(
        {2, std::numeric_limits<double>::quiet_NaN()});
    const auto forest = build_cascade_fallback_forest(dc);
    BOOST_REQUIRE_EQUAL(forest.size(), 3u);
    BOOST_CHECK_EQUAL(forest[0].member, 0u);
    BOOST_CHECK_EQUAL(forest[1].member, 1u);
    BOOST_CHECK_EQUAL(forest[1].parent_member, 0);
    BOOST_CHECK_CLOSE(forest[1].p_if_parent_emitted, 0.25, 1e-10);
    BOOST_CHECK_CLOSE(forest[1].p_if_parent_absent, 1.0, 1e-10);
    BOOST_CHECK_EQUAL(forest[2].member, 2u);
    BOOST_CHECK_SMALL(forest[2].marginal, 1e-15);

    std::mt19937_64 rng(0x51a7eULL);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    constexpr int n = 400000;
    int c0 = 0, c1 = 0, c01 = 0;
    std::vector<char> emitted;
    for (int k = 0; k < n; ++k) {
        sample_cascade_fallback_forest(
            forest, -1, [&]() { return u(rng); }, emitted);
        c0 += emitted[0]; c1 += emitted[1];
        c01 += emitted[0] && emitted[1];
        BOOST_CHECK(!emitted[2]);
    }
    auto z = [&](int count, double p) {
        return (count / static_cast<double>(n) - p)
             / std::sqrt(p * (1.0 - p) / n);
    };
    BOOST_CHECK_LT(std::abs(z(c0, 0.8)), 5.0);
    BOOST_CHECK_LT(std::abs(z(c1, 0.4)), 5.0);
    BOOST_CHECK_LT(std::abs(z(c01, 0.2)), 5.0);
}

BOOST_AUTO_TEST_CASE(fallback_forest_parent_precedes_lower_index_child) {
    DecayCascade dc;
    dc.members = {
        {100.0, CascadeParticleType::Gamma, 0.4},  // child has lower member index
        {200.0, CascadeParticleType::Gamma, 0.9}
    };
    dc.members[1].coincident.push_back({0, 0.4 / 0.9});
    const auto forest = build_cascade_fallback_forest(dc);
    BOOST_REQUIRE_EQUAL(forest.size(), 2u);
    BOOST_CHECK_EQUAL(forest[0].member, 1u);
    BOOST_CHECK_EQUAL(forest[1].member, 0u);
    BOOST_CHECK_EQUAL(forest[1].parent_member, 1);
}

BOOST_AUTO_TEST_CASE(fallback_forest_weak_annihilation_forces_before_descendants) {
    DecayCascade dc;
    dc.members = {
        {510.998950, CascadeParticleType::Annih511, 0.1},
        {100.0, CascadeParticleType::Gamma, 0.4},
        {200.0, CascadeParticleType::Gamma, 0.9}
    };
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::Other, -1, 0.2, 0.2, 0, 0, 0},
        {WeakOutcomeKind::Positron, -1, 0.8, 0.8, 0, 0, 1000.0}
    };
    // The 200-keV member is earlier than annihilation, but forced Annih511 must
    // not select it as a parent. Annihilation may in turn parent the later
    // 100-keV member, with J=.8*.5=.4.
    dc.members[2].coincident.push_back({0, 1.0});
    dc.members[0].coincident.push_back({1, 0.5});
    const auto forest = build_cascade_fallback_forest(dc);
    BOOST_REQUIRE_EQUAL(forest.size(), 3u);
    BOOST_CHECK_EQUAL(forest[0].member, 2u);
    BOOST_CHECK_EQUAL(forest[1].member, 0u);
    BOOST_CHECK(forest[1].forced_annihilation);
    BOOST_CHECK_EQUAL(forest[1].parent_member, -1);
    BOOST_CHECK_EQUAL(forest[2].member, 1u);
    BOOST_CHECK_EQUAL(forest[2].parent_member, 0);

    std::mt19937_64 rng(0xface511ULL);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    constexpr int n = 400000;
    int ca = 0, c1 = 0, c2 = 0, ca1 = 0;
    std::uint64_t draws = 0;
    std::vector<char> emitted;
    for (int k = 0; k < n; ++k) {
        const bool positron = u(rng) < 0.8;
        sample_cascade_fallback_forest(forest, positron ? 1 : 0, [&]() {
            ++draws;
            return u(rng);
        }, emitted);
        ca += emitted[0]; c1 += emitted[1]; c2 += emitted[2];
        ca1 += emitted[0] && emitted[1];
    }
    BOOST_CHECK_EQUAL(draws, static_cast<std::uint64_t>(n) * forest.size());
    auto z = [&](int count, double p) {
        return (count / static_cast<double>(n) - p)
             / std::sqrt(p * (1.0 - p) / n);
    };
    BOOST_CHECK_LT(std::abs(z(ca, 0.8)), 5.0);
    BOOST_CHECK_LT(std::abs(z(c1, 0.4)), 5.0);
    BOOST_CHECK_LT(std::abs(z(c2, 0.9)), 5.0);
    BOOST_CHECK_LT(std::abs(z(ca1, 0.4)), 5.0);
}

BOOST_AUTO_TEST_CASE(residual_transition_conditionals_are_exclusive) {
    const DecayCascade dc = make_residual_like();
    const auto matched_pmate = EfficiencyCalculator::cascade_level_pmate(dc, 0);
    BOOST_REQUIRE_EQUAL(matched_pmate.size(), dc.members.size());
    BOOST_CHECK_CLOSE(matched_pmate[1], 0.20, 1e-9);
    BOOST_CHECK_CLOSE(matched_pmate[2], 0.10, 1e-9);

    const auto residual_pmate = EfficiencyCalculator::cascade_level_pmate(dc, 1);
    BOOST_REQUIRE_EQUAL(residual_pmate.size(), dc.members.size());
    BOOST_CHECK_CLOSE(residual_pmate[0], 0.75, 1e-9);
    BOOST_CHECK_CLOSE(residual_pmate[2], 0.10, 1e-9);

    const auto matched_vac = EfficiencyCalculator::cascade_level_vacancies(dc, 0);
    int residual_group = -1;
    double pK = 0.0, pL = 0.0;
    for (const auto& v : matched_vac) {
        if (v.gamma_member != 1) continue;
        if (residual_group < 0) residual_group = v.exclusive_group;
        BOOST_CHECK_EQUAL(v.exclusive_group, residual_group);
        if (v.is_L) pL += v.prob;
        else if (v.produces_vacancy) pK += v.prob;
    }
    BOOST_CHECK_CLOSE(pK, 0.30, 1e-9);
    BOOST_CHECK_CLOSE(pL, 0.10, 1e-9);

    const auto own_vac = EfficiencyCalculator::cascade_level_vacancies(dc, 1);
    for (const auto& v : own_vac)
        BOOST_CHECK_NE(v.gamma_member, 1);
}

BOOST_AUTO_TEST_CASE(residual_transition_analytic_cout_and_sumin) {
    const DecayCascade dc = make_residual_like();
    MockProvider eff;
    eff.set(50.0, 0.20, 0.40);
    eff.set(100.0, 0.20, 0.30);
    // Keep the 150-keV primary from removing the 100+50 sum-fed event; the
    // analytic path deliberately counts the full pair joint before survival.
    eff.set(150.0, 0.20, 0.0);

    const auto matched = compute_cascade_analytic({dc}, {{100.0, 0.1}}, eff);
    BOOST_REQUIRE(matched[0].found);
    BOOST_CHECK_CLOSE(matched[0].c_out, 1.0 - 0.20 * 0.40, 1e-8);

    const auto residual = compute_cascade_analytic({dc}, {{50.0, 0.1}}, eff);
    BOOST_REQUIRE(residual[0].found);
    BOOST_CHECK_CLOSE(residual[0].c_out,
        (1.0 - 0.75 * 0.30) * (1.0 - 0.10 * 0.0), 1e-8);

    const auto sum = compute_cascade_analytic({dc}, {{150.0, 0.1}}, eff);
    BOOST_REQUIRE(sum[0].found);
    const double gain = 0.10 * sum[0].c_in * sum[0].eff_no_summing;
    BOOST_CHECK_CLOSE(gain, 0.75 * 0.20 * 0.20 * 0.20, 1e-8);

    const auto channels = EfficiencyCalculator::cascade_sum_pair_channels(
        {dc}, 0, 2, 150.0, 0.1);
    bool saw_residual_pair = false;
    for (const auto& ch : channels)
        if ((ch.member_a == 0 && ch.member_b == 1)
            || (ch.member_a == 1 && ch.member_b == 0)) {
            saw_residual_pair = true;
            // Conditional subtracts the direct primary overlap: residual 150
            // independently fires in 10% of otherwise sum-fed histories.
            BOOST_CHECK_CLOSE(ch.weight,
                0.75 * 0.20 * (1.0 - 0.10) / 0.10, 1e-8);
        }
    BOOST_CHECK(saw_residual_pair);
}

BOOST_AUTO_TEST_CASE(legacy_ec_ground_mass_is_absolute_in_residual_sumin) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(26);
    BOOST_REQUIRE(!kl.empty());
    const double k_energy = kl.front().energy;
    double k_weight = 0.0;
    for (const detail::XrayLine& line : kl)
        if (std::abs(line.energy - k_energy) < 1e-9)
            k_weight += line.weight;

    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    const double residual_energy = 50.0;
    const double peak_energy = residual_energy + k_energy;
    dc.members = {
        {residual_energy, CascadeParticleType::Gamma, 1.0},
        {peak_energy, CascadeParticleType::Gamma, 0.10}
    };
    dc.level_scheme.daughter_Z = 26;
    dc.level_scheme.levels.resize(2);
    dc.level_scheme.levels[1].feeding = 1.0;
    dc.level_scheme.levels[0].feed_ecK = 1.0;
    dc.level_scheme.entry_probability = 0.20;
    dc.level_scheme.valid = true;
    dc.residual_transitions.push_back(
        {0, residual_energy, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    dc.residual_transitions.push_back(
        {1, peak_energy, 0.90, 0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

    MockProvider eff;
    eff.set(residual_energy, 0.20, 0.0);
    eff.set(k_energy, 0.30, 0.0);
    eff.set(peak_energy, 0.10, 0.0);
    const auto result = compute_cascade_analytic(
        {dc}, {{peak_energy, 1e-6}}, eff);
    BOOST_REQUIRE(result[0].found);
    const double gain = 0.10 * result[0].c_in * result[0].eff_no_summing;
    // 80% of decays bypass the normalized DAG and land on ground. Their
    // ground-only K vacancy remains coincident with the independent residual.
    const double expected = 0.80 * k_weight * 0.20 * 0.30;
    BOOST_CHECK_CLOSE(gain, expected, 1e-8);
}

BOOST_AUTO_TEST_CASE(legacy_ec_pair_survival_is_shell_start_conditioned) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(26);
    BOOST_REQUIRE(!kl.empty());
    const double k_energy = kl.front().energy;
    double k_weight = 0.0;
    for (const detail::XrayLine& line : kl)
        if (std::abs(line.energy - k_energy) < 1e-9)
            k_weight += line.weight;

    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    const double residual_energy = 50.0;
    const double peak_energy = residual_energy + k_energy;
    dc.members = {
        {residual_energy, CascadeParticleType::Gamma, 1.0},
        {peak_energy, CascadeParticleType::Gamma, 0.10},
        {20.0, CascadeParticleType::Gamma, 1.0}
    };
    dc.level_scheme.daughter_Z = 26;
    dc.level_scheme.levels.resize(3);
    dc.level_scheme.levels[1].feeding = 0.50;
    dc.level_scheme.levels[2].feeding = 0.50;
    dc.level_scheme.levels[2].feed_ecK = 1.0;
    dc.level_scheme.levels[2].out.push_back(
        {1, 2, 20.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0});
    dc.level_scheme.entry_probability = 1.0;
    dc.level_scheme.valid = true;
    dc.residual_transitions.push_back(
        {0, residual_energy, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});
    dc.residual_transitions.push_back(
        {1, peak_energy, 0.90, 0.10, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0});

    MockProvider eff;
    eff.set(residual_energy, 0.20, 0.0);
    eff.set(k_energy, 0.30, 0.0);
    eff.set(peak_energy, 0.10, 0.0);
    eff.set(20.0, 0.0, 0.40);
    const auto result = compute_cascade_analytic(
        {dc}, {{peak_energy, 1e-6}}, eff);
    BOOST_REQUIRE(result[0].found);
    const double gain = 0.10 * result[0].c_in * result[0].eff_no_summing;
    // Only the level-2 half of the starts carries a K vacancy. Conditioning on
    // observing that K x-ray therefore forces the 20-keV transition, whose 40%
    // total efficiency leaves a 0.60 pair-survival factor. Averaging the level-1
    // non-K starts would incorrectly give 0.80.
    const double expected = 0.50 * k_weight * 0.20 * 0.30 * 0.60;
    BOOST_CHECK_CLOSE(gain, expected, 1e-8);
}

// ============================= C_out (summing-out) =========================

// T1: Co-57 136 keV primary -> C_out = 1 exactly (122 and 14 are mutually
// exclusive with the direct 136 de-excitation, so nothing sums out).
BOOST_AUTO_TEST_CASE(t1_co57_exclusive_cout_is_unity) {
    MockProvider eff;
    eff.set(136.47, 0.05, 0.15);
    eff.set(122.06, 0.05, 0.10);
    eff.set(14.41, 0.05, 0.10);
    const auto r = compute_cascade_analytic({make_co57_like(0.0)},
                                            {{136.47, 1.5}}, eff);
    BOOST_REQUIRE_EQUAL(r.size(), 1u);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0, 1e-9);
    // The 122.06 + 14.41 pair sums into the 136.47 window (sum-fed summing-IN),
    // so c_in > 0: w_in = pair_joint(122,14)*pg*pg / (pass(136)*pg136)
    //   = 0.885*0.91*0.10 / (0.115*0.91) = 0.76957; gain = w_in*eps_fep(122)*eps_fep(14).
    const double w_in = 0.885 * 0.91 * 0.10 / (0.115 * 0.91);
    const double gain = w_in * 0.05 * 0.05;
    BOOST_CHECK_CLOSE(r[0].c_in * r[0].eff_no_summing, gain, 1e-4);
}

// T1 variant: Co-57 122 keV primary -> only the coincident 14.41 sums out,
// C_out = 1 - P(14.41 gamma|122)*eps_tot(14.41) = 1 - 0.10*0.10 = 0.99.
BOOST_AUTO_TEST_CASE(t1b_co57_122_cout) {
    MockProvider eff;
    eff.set(136.47, 0.05, 0.15);
    eff.set(122.06, 0.05, 0.10);
    eff.set(14.41, 0.05, 0.10);
    const auto r = compute_cascade_analytic({make_co57_like(0.0)},
                                            {{122.06, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 0.99, 1e-6);
}

// T2: Co-60 1173 primary, sequential -> C_out = 1 - 0.9998*eps_tot(1332).
BOOST_AUTO_TEST_CASE(t2_co60_sequential_cout) {
    MockProvider eff;
    const double tau = 0.30;
    eff.set(1173.2, 0.04, 0.12);
    eff.set(1332.5, 0.04, tau);
    const auto r = compute_cascade_analytic({make_co60_like()}, {{1173.2, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0 - 0.9998 * tau, 1e-6);
}

// T3: 3-gamma sequential, primary = 60 (gm0). The two coincident gammas 40,100
// are independent given the single path, so C_out = (1-t40)(1-t100) EXACTLY
// (no spurious +t40*t100 cross term). p_gamma = 1 throughout.
BOOST_AUTO_TEST_CASE(t3_three_gamma_product_is_exact) {
    MockProvider eff;
    const double t40 = 0.20, t100 = 0.30;
    eff.set(60.0, 0.05, 0.10);
    eff.set(40.0, 0.05, t40);
    eff.set(100.0, 0.05, t100);
    const auto r = compute_cascade_analytic({make_seq3(1.0, 1.0, 1.0)},
                                            {{60.0, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, (1.0 - t40) * (1.0 - t100), 1e-9);
}

// ============================= C_in (summing-in) ===========================

// T4: the sum-fed pair (60,40) -> 100 window. The ANALYTIC weight does NOT
// subtract the triple overlap the MC direct stream removes: w_in =
// pair_joint*pg60*pg40 / (pass(100)*pg100) = 1*0.9*0.9/(1*0.5) = 1.62 (the MC
// channel weight for the same scheme is the SUBTRACTED 0.81). So the summing-in
// gain = 1.62 * eps_fep(60) * eps_fep(40).
BOOST_AUTO_TEST_CASE(t4_suminc_no_triple_subtraction) {
    MockProvider eff;
    const double f60 = 0.10, f40 = 0.12, f100 = 0.20;
    eff.set(60.0, f60, 0.3);
    eff.set(40.0, f40, 0.3);
    eff.set(100.0, f100, 0.0);  // eps_tot(100)=0 -> coincident-survival = 1 (isolate w_in)
    const auto r = compute_cascade_analytic({make_seq3(0.9, 0.9, 0.5)},
                                            {{100.0, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    const double expected_gain = 1.62 * f60 * f40;
    const double gain = r[0].c_in * r[0].eff_no_summing;  // c_in = gain/eff_no
    BOOST_CHECK_CLOSE(gain, expected_gain, 1e-6);
}

// T4c: coincident-survival factor on a sum-fed channel. In the sequential 60->40
// ->100 scheme, whenever 60+40 sum into the 100 window the 100 gamma is ALSO
// emitted (p_gamma=0.5) and if it deposits (eps_tot=0.4) the event is knocked out.
// So gain = 1.62*f60*f40 * (1 - 0.5*0.4). This is the near-field summing-out of
// the summing-in channel (Co-57 122+14->136 + coincident Fe Kalpha in real data).
BOOST_AUTO_TEST_CASE(t4c_suminc_coincident_survival) {
    MockProvider eff;
    const double f60 = 0.10, f40 = 0.12;
    eff.set(60.0, f60, 0.3);
    eff.set(40.0, f40, 0.3);
    eff.set(100.0, 0.20, 0.4);  // the coincident 100 gamma: p_gamma=0.5, eps_tot=0.4
    const auto r = compute_cascade_analytic({make_seq3(0.9, 0.9, 0.5)},
                                            {{100.0, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    const double expected_gain = 1.62 * f60 * f40 * (1.0 - 0.5 * 0.4);
    const double gain = r[0].c_in * r[0].eff_no_summing;
    BOOST_CHECK_CLOSE(gain, expected_gain, 1e-6);
}

// T4b: same-vacancy exclusivity. A single transition that converts in K produces
// TWO K x-ray occurrences (Kalpha, Kbeta); they come from the SAME vacancy and
// are mutually exclusive, so a pair of them must NEVER contribute to summing-in.
// Build a scheme with one converting transition whose two K lines could sum into
// a window; assert no gain from the same-vacancy pair.
BOOST_AUTO_TEST_CASE(t4b_same_vacancy_pair_excluded) {
    // Fe (Z=26): Kalpha ~6.40, Kbeta ~7.06 -> sum ~13.46 keV. One transition
    // converting in K (p_icK=1) is the only emission besides its (suppressed)
    // gamma. Peak at the Kalpha+Kbeta sum must get zero sum-in (same vacancy).
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    dc.members.resize(1);
    dc.members[0].energy_keV = 500.0;  // a gamma, mostly converted
    dc.members[0].type = CascadeParticleType::Gamma;
    LevelScheme& ls = dc.level_scheme;
    ls.daughter_Z = 26;
    ls.levels.resize(2);
    ls.levels[1].feeding = 1.0;
    ls.levels[1].out.push_back({0, 0, 500.0, 1.0, /*pg*/0.0, /*icK*/1.0, 0, 0, 0});
    ls.valid = true;

    MockProvider eff;
    eff.set(6.40, 0.5, 0.5);
    eff.set(7.06, 0.5, 0.5);
    eff.set(13.46, 0.3, 0.3);  // the (spurious) sum peak
    const auto r = compute_cascade_analytic({dc}, {{13.46, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found == false || r[0].c_in == 0.0);
    if (r[0].found) BOOST_CHECK_SMALL(r[0].c_in, 1e-12);
}

// ============================= T6 first-order ==============================

// T6: master cross-check. As eps -> 0, (1 - C_out)/eps must equal the sum of the
// per-coincident-member deposit coefficients that the exact MC combinatorics
// produce. On Co-60 that is P(1332|1173) = 0.9998 (cascade_level_pmate).
BOOST_AUTO_TEST_CASE(t6_first_order_matches_pmate) {
    const double eps = 1e-5;
    MockProvider eff;
    eff.set(1173.2, 0.04, eps);
    eff.set(1332.5, 0.04, eps);
    const auto r = compute_cascade_analytic({make_co60_like()}, {{1173.2, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    const double coeff = (1.0 - r[0].c_out) / eps;
    // exact pmate from the shared DP
    const auto pmate = EfficiencyCalculator::cascade_level_pmate(make_co60_like(), 0);
    BOOST_REQUIRE_GE(pmate.size(), 2u);
    BOOST_CHECK_CLOSE(coeff, pmate[1], 1e-3);
    BOOST_CHECK_CLOSE(coeff, 0.9998, 1e-3);
}

// ============================= T5 LevelDag golden ==========================

// T5: the shared LevelDag joints reproduce hand values, and n_subset_joint
// subsumes pair_joint / triple_joint.
BOOST_AUTO_TEST_CASE(t5_leveldag_joints_golden) {
    const DecayCascade co57 = make_co57_like(0.88);
    LevelDag dag(co57.level_scheme);
    BOOST_REQUIRE(dag.valid);
    const int t136 = dag.transition_of(0);
    const int t122 = dag.transition_of(1);
    const int t14 = dag.transition_of(2);
    // 136 is exclusive with 122 and 14 (same top level path split): pair_joint=0.
    BOOST_CHECK_SMALL(dag.pair_joint(t136, t122), 1e-12);
    BOOST_CHECK_SMALL(dag.pair_joint(t136, t14), 1e-12);
    // 122 and 14 are sequential: joint = pass(122)=0.885.
    BOOST_CHECK_CLOSE(dag.pair_joint(t122, t14), 0.885, 1e-6);
    // n_subset_joint subsumes pair / triple.
    BOOST_CHECK_CLOSE(dag.n_subset_joint({t122, t14}), dag.pair_joint(t122, t14), 1e-9);
    BOOST_CHECK_CLOSE(dag.n_subset_joint({t136, t122, t14}),
                      dag.triple_joint(t136, t122, t14), 1e-9);
    // triple with the exclusive 136 is 0.
    BOOST_CHECK_SMALL(dag.n_subset_joint({t136, t122, t14}), 1e-12);

    // Co-60 sequential: n_subset_joint({1173,1332}) = pass(1173) = 1.0.
    const DecayCascade co60 = make_co60_like();
    LevelDag d2(co60.level_scheme);
    BOOST_CHECK_CLOSE(d2.n_subset_joint({d2.transition_of(0), d2.transition_of(1)}),
                      1.0, 1e-9);
}

// T8: coincident annihilation-511 pair summing-out. A gamma primary coincident
// with a 511 PAIR (one Annih511 member = two back-to-back photons). For a single-
// sided detector at most ONE 511 can deposit, so P(>=1 deposits) = 2*eps_tot(511)
// (not the independent 2eps-eps^2). C_out = 1 - intensity * 2*eps_tot(511).
BOOST_AUTO_TEST_CASE(t8_annih511_backtoback_survival) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 10;
    dc.members.resize(2);
    dc.members[0].energy_keV = 1274.5;  // the gamma (primary)
    dc.members[0].type = CascadeParticleType::Gamma;
    dc.members[1].energy_keV = 511.0;   // annihilation pair member
    dc.members[1].type = CascadeParticleType::Annih511;
    dc.members[1].intensity = 1.0;      // always coincident
    LevelScheme& ls = dc.level_scheme;
    ls.levels.resize(2);
    ls.levels[1].feeding = 1.0;
    ls.levels[1].out.push_back({0, 0, 1274.5, 1.0, 1.0, 0, 0, 0, 0});
    ls.valid = true;

    MockProvider eff;
    const double et511 = 0.20;
    eff.set(1274.5, 0.03, 0.10);
    eff.set(511.0, 0.05, et511);
    const auto r = compute_cascade_analytic({dc}, {{1274.5, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0 - 1.0 * (2.0 * et511), 1e-6);  // = 0.60
}

// T9: overlapped window (fitted-peak-area SF). Two emitted lines 80.5 and 81.0
// fall in one 1.5 keV window; the no-summing efficiency is the emission-weighted
// mean FEP efficiency, eff_no = (A0·ε0 + A1·ε1)/(A0+A1). Here two levels feed
// ground directly (mutually exclusive per decay), no coincidences -> SF = 1.
BOOST_AUTO_TEST_CASE(t9_overlapped_window_area_weighted) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members.resize(2);
    dc.members[0].energy_keV = 80.5;
    dc.members[1].energy_keV = 81.0;
    for (auto& m : dc.members) m.type = CascadeParticleType::Gamma;
    LevelScheme& ls = dc.level_scheme;
    ls.levels.resize(3);                       // 0 = ground
    ls.levels[1].feeding = 1.0;                // 80.5 level
    ls.levels[1].out.push_back({0, 0, 80.5, 1.0, 1.0, 0, 0, 0, 0});
    ls.levels[2].feeding = 0.5;                // 81.0 level
    ls.levels[2].out.push_back({0, 1, 81.0, 1.0, 1.0, 0, 0, 0, 0});
    ls.valid = true;

    MockProvider eff;
    eff.set(80.5, 0.10, 0.20);
    eff.set(81.0, 0.20, 0.30);
    const auto r = compute_cascade_analytic({dc}, {{81.0, 1.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    // A(80.5) = 1.0/1.5, A(81.0) = 0.5/1.5 (per-decay feeding fractions).
    const double A0 = 1.0 / 1.5, A1 = 0.5 / 1.5;
    const double eff_no = (A0 * 0.10 + A1 * 0.20) / (A0 + A1);
    BOOST_CHECK_CLOSE(r[0].eff_no_summing, eff_no, 1e-6);
    BOOST_CHECK_CLOSE(r[0].summing_factor, 1.0, 1e-9);  // no coincidences
}

// ===================== T7: angular correlation (deterministic) =============

// With a provider that knows no geometry the W(theta) correction multiplies a
// correlated SUMMING-IN pair by the collinear limit g = W(0) = 1 + a2 + a4. On
// the Co-57 122+14->136 sum-fed channel with a correlated 122-14 link,
// c_in(on) = c_in(off) * (1 + a2 + a4); c_out is unaffected (136 is exclusive
// with 122/14, so it has no correlated summing-out partner).
BOOST_AUTO_TEST_CASE(t7_angular_w0_suminc) {
    DecayCascade dc = make_co57_like(/*feed_ecK=*/0.0);
    const double a2 = 0.10, a4 = 0.02;
    dc.members[1].coincident.push_back({2, 1.0, a2, a4, true});  // 122 <-> 14
    dc.members[2].coincident.push_back({1, 1.0, a2, a4, true});

    MockProvider eff;
    eff.set(136.47, 0.05, 0.15);
    eff.set(122.06, 0.05, 0.10);
    eff.set(14.41, 0.05, 0.10);

    AnalyticCascadeOptions off; off.apply_angular_correlation = false;
    AnalyticCascadeOptions on;  on.apply_angular_correlation = true;
    const auto r_off = compute_cascade_analytic({dc}, {{136.47, 1.5}}, eff, off);
    const auto r_on  = compute_cascade_analytic({dc}, {{136.47, 1.5}}, eff, on);

    BOOST_CHECK_GT(r_off[0].c_in, 0.0);
    BOOST_CHECK_CLOSE(r_on[0].c_in, r_off[0].c_in * (1.0 + a2 + a4), 1e-6);
    BOOST_CHECK_CLOSE(r_on[0].c_out, r_off[0].c_out, 1e-9);
}

// A MockProvider that also states each energy's direction moments - axisymmetric
// about z with Legendre moments (q2, q4), separately for FEP and any deposit.
class MomentsProvider : public MockProvider {
public:
    void set_q(double E, bool fep, double q2, double q4) { q_[{E, fep}] = {q2, q4}; }
    bool direction_moments(double E, bool fep, DirectionMoments& out) const override {
        for (const auto& kv : q_)
            if (kv.first.second == fep && std::abs(kv.first.first - E) <= 0.2) {
                out = DirectionMoments::axisymmetric(kv.second.first, kv.second.second);
                return true;
            }
        return false;
    }
private:
    std::map<std::pair<double, bool>, std::pair<double, double>> q_;
};

// With geometry known, a summing-in pair gets g = 1 + a2 Q2a Q2b + a4 Q4a Q4b
// (FEP moments of both photons): the classic finite-solid-angle form.
BOOST_AUTO_TEST_CASE(t7b_angular_qk_suminc) {
    DecayCascade dc = make_co57_like(/*feed_ecK=*/0.0);
    const double a2 = 0.10, a4 = 0.02;
    dc.members[1].coincident.push_back({2, 1.0, a2, a4, true});
    dc.members[2].coincident.push_back({1, 1.0, a2, a4, true});

    MomentsProvider eff;
    eff.set(136.47, 0.05, 0.15);
    eff.set(122.06, 0.05, 0.10);
    eff.set(14.41, 0.05, 0.10);
    eff.set_q(122.06, true, 0.80, 0.50);
    eff.set_q(14.41, true, 0.70, 0.30);
    eff.set_q(122.06, false, 0.60, 0.20);   // any-deposit: must not be used for summing-in
    eff.set_q(14.41, false, 0.50, 0.10);

    AnalyticCascadeOptions off; off.apply_angular_correlation = false;
    const auto r_off = compute_cascade_analytic({dc}, {{136.47, 1.5}}, eff, off);
    const auto r_on  = compute_cascade_analytic({dc}, {{136.47, 1.5}}, eff);
    BOOST_CHECK_CLOSE(r_on[0].c_in, r_off[0].c_in * (1.0 + a2 * 0.80 * 0.70 + a4 * 0.50 * 0.30), 1e-6);
}

// Summing-out of a correlated partner: Co-60 1173 keV is removed by 1332 keV depositing
// anything with probability p_g * eps_tot(1332) * g, g over (1173 FEP, 1332 any-deposit).
// Without geometry (collinear) that is W(0); off, 1.
BOOST_AUTO_TEST_CASE(t7c_angular_summing_out) {
    DecayCascade dc = make_co60_like();
    const double a2 = 0.1005, a4 = 0.0094;
    dc.members[0].coincident.push_back({1, 0.9998, a2, a4, true});

    MomentsProvider eff;
    const double tau = 0.30;
    eff.set(1173.2, 0.04, 0.12);
    eff.set(1332.5, 0.04, tau);
    AnalyticCascadeOptions off; off.apply_angular_correlation = false;
    BOOST_CHECK_CLOSE(compute_cascade_analytic({dc}, {{1173.2, 1.5}}, eff, off)[0].c_out,
                      1.0 - 0.9998 * tau, 1e-6);
    BOOST_CHECK_CLOSE(compute_cascade_analytic({dc}, {{1173.2, 1.5}}, eff)[0].c_out,
                      1.0 - 0.9998 * tau * (1.0 + a2 + a4), 1e-6);

    eff.set_q(1173.2, true, 0.6, 0.2);
    eff.set_q(1332.5, false, 0.5, 0.1);
    eff.set_q(1332.5, true, 0.9, 0.9);   // FEP moments of the partner: not used for summing-out
    const auto r = compute_cascade_analytic({dc}, {{1173.2, 1.5}, {1332.5, 1.5}}, eff);
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0 - 0.9998 * tau * (1.0 + a2 * 0.6 * 0.5 + a4 * 0.2 * 0.1), 1e-6);
    // ... and the 1332 primary is removed by 1173 with its own (FEP 1332, any-deposit 1173)
    //  moments; 1173 any-deposit moments are unknown, so collinear (Q_k = 1).
    BOOST_CHECK_CLOSE(r[1].c_out, 1.0 - 0.9998 * 0.12 * (1.0 + a2 * 0.9 + a4 * 0.9), 1e-6);
}

// The moment contraction is the exact pair average: for two arbitrary weighted direction
// sets, legendre_overlap equals the brute-force double sum of P_k(u.v).
BOOST_AUTO_TEST_CASE(t7d_direction_moments_exact) {
    std::mt19937_64 rng(12345);
    std::uniform_real_distribution<double> u(-1.0, 1.0), uw(0.1, 1.0);
    auto make_set = [&](double bias) {
        std::vector<std::array<double, 4>> s;
        for (int i = 0; i < 40; ++i) {
            const double x = u(rng), y = u(rng), z = u(rng) + bias;
            const double n = std::sqrt(x * x + y * y + z * z);
            s.push_back({uw(rng), x / n, y / n, z / n});
        }
        return s;
    };
    const auto sa = make_set(1.5), sb = make_set(-0.3);
    DirectionMomentAccumulator acc_a, acc_b;
    for (const auto& d : sa) acc_a.add(d[0], d[1], d[2], d[3]);
    for (const auto& d : sb) acc_b.add(d[0], d[1], d[2], d[3]);
    double p2 = 0.0, p4 = 0.0, w = 0.0;
    for (const auto& da : sa)
        for (const auto& db : sb) {
            const double c = da[1] * db[1] + da[2] * db[2] + da[3] * db[3];
            p2 += da[0] * db[0] * 0.5 * (3.0 * c * c - 1.0);
            p4 += da[0] * db[0] * 0.125 * (35.0 * c * c * c * c - 30.0 * c * c + 3.0);
            w += da[0] * db[0];
        }
    const std::array<double, 2> p = legendre_overlap(acc_a.result(), acc_b.result());
    BOOST_CHECK_SMALL(p[0] - p2 / w, 1e-12);
    BOOST_CHECK_SMALL(p[1] - p4 / w, 1e-12);

    // Collinear: P_k(1) = 1; and the overlap is rotation invariant (axis-free).
    const std::array<double, 2> pc = legendre_overlap(DirectionMoments::collinear(),
                                                      DirectionMoments::collinear());
    BOOST_CHECK_CLOSE(pc[0], 1.0, 1e-12);
    BOOST_CHECK_CLOSE(pc[1], 1.0, 1e-12);
    DirectionMomentAccumulator rot_a, rot_b;   // both sets rotated 90 deg about x: (x,y,z)->(x,-z,y)
    for (const auto& d : sa) rot_a.add(d[0], d[1], -d[3], d[2]);
    for (const auto& d : sb) rot_b.add(d[0], d[1], -d[3], d[2]);
    const std::array<double, 2> pr = legendre_overlap(rot_a.result(), rot_b.result());
    BOOST_CHECK_SMALL(pr[0] - p[0], 1e-12);
    BOOST_CHECK_SMALL(pr[1] - p[1], 1e-12);
}

// flat_disk is the uniform cone: its Q_k match a fine numerical average over the cone,
// axisymmetric() round-trips (q2, q4), and Q_k -> 1 far away.
BOOST_AUTO_TEST_CASE(t7e_flat_disk_moments) {
    const double R = 3.0, d = 2.0;
    const double c0 = d / std::sqrt(d * d + R * R);
    double q2 = 0.0, q4 = 0.0;
    const int n = 200000;
    for (int i = 0; i < n; ++i) {   // uniform in cos(beta) on [c0, 1] = uniform in solid angle
        const double c = c0 + (1.0 - c0) * (i + 0.5) / n;
        q2 += 0.5 * (3.0 * c * c - 1.0);
        q4 += 0.125 * (35.0 * c * c * c * c - 30.0 * c * c + 3.0);
    }
    const DirectionMoments m = DirectionMoments::flat_disk(R, d);
    BOOST_CHECK_SMALL(m.q2_about_z() - q2 / n, 1e-9);
    BOOST_CHECK_SMALL(m.q4_about_z() - q4 / n, 1e-9);
    const DirectionMoments a = DirectionMoments::axisymmetric(0.37, -0.12);
    BOOST_CHECK_CLOSE(a.q2_about_z(), 0.37, 1e-9);
    BOOST_CHECK_CLOSE(a.q4_about_z(), -0.12, 1e-9);
    const std::array<double, 2> p = legendre_overlap(a, DirectionMoments::axisymmetric(0.5, 0.25));
    BOOST_CHECK_CLOSE(p[0], 0.37 * 0.5, 1e-9);
    BOOST_CHECK_CLOSE(p[1], -0.12 * 0.25, 1e-9);
    BOOST_CHECK_GT(DirectionMoments::flat_disk(3.0, 1000.0).q4_about_z(), 0.9999);
}

// anchor_pure_sums_to_line_intensities: a pure sum's rate is scaled by its first-emitted gamma's
// tabulated intensity over the scheme's rate for it (here 10% above), and only pure-sum windows
// move.  Co-60-like: 1173 (upper, from level 2) + 1332 -> 2505.7 keV, where no line is emitted.
BOOST_AUTO_TEST_CASE(t7g_pure_sum_anchored_to_tabulated_intensity) {
    DecayCascade dc = make_co60_like();
    dc.members[0].intensity = 1.1 * 0.9998;
    dc.members[1].intensity = 0.9998;

    MockProvider eff;
    eff.set(1173.2, 0.04, 0.10);
    eff.set(1332.5, 0.04, 0.10);
    AnalyticCascadeOptions plain;
    plain.report_pure_sums = true;
    AnalyticCascadeOptions anchored = plain;
    anchored.anchor_pure_sums_to_line_intensities = true;
    const std::vector<PeakWindow> wins{{2505.7, 1.0}, {1173.2, 1.5}, {1332.5, 1.5}};
    const auto r0 = compute_cascade_analytic({dc}, wins, eff, plain);
    const auto r1 = compute_cascade_analytic({dc}, wins, eff, anchored);
    BOOST_REQUIRE(!r0[0].found && (r0[0].pure_sum_rate > 0.0));
    BOOST_CHECK_CLOSE(r0[0].pure_sum_rate, 0.9998 * 0.9998 * 0.04 * 0.04, 1e-6);
    BOOST_CHECK_CLOSE(r1[0].pure_sum_rate, 1.1 * r0[0].pure_sum_rate, 1e-9);
    for (size_t i = 1; i < wins.size(); ++i)
        BOOST_CHECK_EQUAL(r1[i].c_net, r0[i].c_net);
}

// The rejection sampler's envelope is the exact maximum of W over [-1, 1] - including an
// interior maximum (a4 < 0), where a scanned maximum can fall short.
BOOST_AUTO_TEST_CASE(t7f_angular_envelope_exact) {
    for (const auto& a : {std::pair<double, double>{0.1005, 0.0094}, {-0.495, -0.045},
                          {0.2, -0.6}, {-0.3, 0.5}, {0.0, -1.0}}) {
        double scan = 0.0;
        for (int i = 0; i <= 2000000; ++i) {
            const double c = -1.0 + 2.0 * i / 2000000.0, c2 = c * c;
            scan = std::max(scan, 1.0 + a.first * 0.5 * (3.0 * c2 - 1.0)
                                      + a.second * 0.125 * (35.0 * c2 * c2 - 30.0 * c2 + 3.0));
        }
        const double exact = angular_correlation_max(a.first, a.second);
        BOOST_CHECK_GE(exact, scan - 1e-12);
        BOOST_CHECK_SMALL(exact - scan, 1e-9);
    }
}

// Exact weak modes are selected before the daughter walk.  Here only EC feeds
// the gamma-emitting level; beta+ feeds ground.  Conditioning on the gamma must
// therefore make P(annihilation | gamma)=0, not the 80% unconditional beta+
// marginal used by the former independent-member model.
BOOST_AUTO_TEST_CASE(t10_weak_mode_posterior_removes_impossible_annihilation) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members.resize(2);
    dc.members[0] = {100.0, CascadeParticleType::Gamma, 0.2};
    dc.members[1] = {511.0, CascadeParticleType::Annih511, 0.8};
    dc.level_scheme.levels.resize(2);
    dc.level_scheme.levels[1].feeding = 0.2;
    dc.level_scheme.levels[1].out.push_back(
        {0, 0, 100.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.entry_probability = 0.2;
    dc.level_scheme.valid = true;
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::ElectronCapture, 1, 0.2, 0.2, 1.0, 0.0, 0.0},
        {WeakOutcomeKind::Positron,        0, 0.8, 0.8, 0.0, 0.0, 500.0}
    };
    dc.weak_outcome_law.raw_sum = 1.0;

    MockProvider eff;
    eff.set(100.0, 0.1, 0.2);
    eff.set(511.0, 0.1, 0.25);
    const auto r = compute_cascade_analytic({dc}, {{100.0, 0.2}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0, 1e-9);

    const auto pm = EfficiencyCalculator::cascade_level_pmate(dc, 0);
    BOOST_REQUIRE_EQUAL(pm.size(), 2u);
    BOOST_CHECK_SMALL(pm[1], 1e-12);
    const auto vac = EfficiencyCalculator::cascade_level_vacancies(dc, 0);
    BOOST_REQUIRE_EQUAL(vac.size(), 1u);
    BOOST_CHECK_CLOSE(vac[0].prob, 1.0, 1e-9);
    BOOST_CHECK_EQUAL(vac[0].exclusive_group, 0);
}

// Conversely, when only beta+ reaches the gamma, conditioning must make the
// annihilation pair certain.  For a single-sided detector C_out=1-2 eps_tot511.
BOOST_AUTO_TEST_CASE(t11_weak_mode_posterior_makes_annihilation_certain) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members.resize(2);
    dc.members[0] = {100.0, CascadeParticleType::Gamma, 0.8};
    dc.members[1] = {511.0, CascadeParticleType::Annih511, 0.8};
    dc.level_scheme.levels.resize(2);
    dc.level_scheme.levels[1].feeding = 0.8;
    dc.level_scheme.levels[1].out.push_back(
        {0, 0, 100.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.entry_probability = 0.8;
    dc.level_scheme.valid = true;
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::ElectronCapture, 0, 0.2, 0.2, 1.0, 0.0, 0.0},
        {WeakOutcomeKind::Positron,        1, 0.8, 0.8, 0.0, 0.0, 500.0}
    };
    dc.weak_outcome_law.raw_sum = 1.0;

    MockProvider eff;
    eff.set(100.0, 0.1, 0.2);
    eff.set(511.0, 0.1, 0.25);
    const auto r = compute_cascade_analytic({dc}, {{100.0, 0.2}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_CLOSE(r[0].c_out, 0.5, 1e-9);
    const auto pm = EfficiencyCalculator::cascade_level_pmate(dc, 0);
    BOOST_REQUIRE_EQUAL(pm.size(), 2u);
    BOOST_CHECK_CLOSE(pm[1], 1.0, 1e-9);
    BOOST_CHECK(EfficiencyCalculator::cascade_level_vacancies(dc, 0).empty());
}

// A selected weak outcome must condition every upstream nuclear partner and IC
// vacancy, not merely the annihilation member.  EC starts at the primary level;
// beta+ starts one level higher and must traverse a fully-converted transition.
BOOST_AUTO_TEST_CASE(t12_outcome_specific_upstream_conversion) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members = {{100.0, CascadeParticleType::Gamma, 1.0}};
    dc.level_scheme.levels.resize(3);
    dc.level_scheme.levels[1].feeding = 0.5;
    dc.level_scheme.levels[2].feeding = 0.5;
    dc.level_scheme.levels[1].out.push_back(
        {0, 0, 100.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.levels[2].out.push_back(
        {1, -1, 40.0, 1.0, 0.0, 1.0, 0, 0, 0});
    dc.level_scheme.entry_probability = 1.0;
    dc.level_scheme.valid = true;
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::ElectronCapture, 1, 0.5, 0.5, 0.8, 0.0, 0.0},
        {WeakOutcomeKind::Positron,        2, 0.5, 0.5, 0.0, 0.0, 500.0}
    };
    dc.weak_outcome_law.raw_sum = 1.0;

    const auto vac = EfficiencyCalculator::cascade_level_vacancies(dc, 0);
    bool found_ic = false;
    for (const auto& v : vac) {
        if (v.exclusive_group <= 0) continue;
        found_ic = true;
        BOOST_CHECK_CLOSE(v.prob, 0.5, 1e-9);
        BOOST_REQUIRE_EQUAL(v.weak_outcome_prob.size(), 2u);
        BOOST_CHECK_SMALL(v.weak_outcome_prob[0], 1e-12);
        BOOST_CHECK_CLOSE(v.weak_outcome_prob[1], 1.0, 1e-9);
    }
    BOOST_CHECK(found_ic);
}

// The supplemental pair stream represents pair gammas AND NOT the primary
// gamma.  Here the pair is certain, while the downstream primary transition is
// 50% gamma / 50% K conversion.  Its channel must never refire the excluded
// primary; instead the primary transition's K vacancy is certain in that stream.
BOOST_AUTO_TEST_CASE(t13_sum_pair_conditions_on_primary_not_emitted) {
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.members = {
        {40.0,  CascadeParticleType::Gamma, 1.0},
        {60.0,  CascadeParticleType::Gamma, 1.0},
        {100.0, CascadeParticleType::Gamma, 0.5}
    };
    dc.level_scheme.levels.resize(4);
    dc.level_scheme.levels[3].feeding = 1.0;
    dc.level_scheme.levels[3].out.push_back(
        {2, 0, 40.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.levels[2].out.push_back(
        {1, 1, 60.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.levels[1].out.push_back(
        {0, 2, 100.0, 1.0, 0.5, 0.5, 0, 0, 0});
    dc.level_scheme.entry_probability = 1.0;
    dc.level_scheme.valid = true;
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::Other, 3, 1.0, 1.0, 0, 0, 0}
    };
    dc.weak_outcome_law.raw_sum = 0.0;

    const auto channels = EfficiencyCalculator::cascade_sum_pair_channels(
        {dc}, 0, 2, 100.0, 0.1);
    BOOST_REQUIRE_EQUAL(channels.size(), 1u);
    const auto& ch = channels[0];
    BOOST_CHECK_CLOSE(ch.weight, 1.0, 1e-9);
    BOOST_REQUIRE_EQUAL(ch.partner_prob.size(), 3u);
    BOOST_CHECK_SMALL(ch.partner_prob[2], 1e-12);
    BOOST_REQUIRE_EQUAL(ch.weak_outcome_partner_prob.size(), 1u);
    BOOST_CHECK_SMALL(ch.weak_outcome_partner_prob[0][2], 1e-12);
    bool found_primary_ic = false;
    for (const auto& v : ch.vacancies) {
        if (std::abs(v.trans_keV - 100.0) > 1e-9 || v.is_L) continue;
        found_primary_ic = true;
        BOOST_CHECK_CLOSE(v.prob, 1.0, 1e-9);
        BOOST_REQUIRE_EQUAL(v.weak_outcome_prob.size(), 1u);
        BOOST_CHECK_CLOSE(v.weak_outcome_prob[0], 1.0, 1e-9);
    }
    BOOST_CHECK(found_primary_ic);
}

// An unknown fed level means unknown topology, not a missing weak decay.  The
// EC vacancy exists even when the residual outcome lands directly in a terminal
// state and never enters the level graph; only transition-containing joints use
// the residual graph weights.
BOOST_AUTO_TEST_CASE(t14_unknown_terminal_ec_vacancy_is_not_entry_gated) {
    DecayCascade dc;
    dc.level_scheme.levels.resize(2);
    dc.level_scheme.levels[1].feeding = 0.2;
    dc.level_scheme.levels[1].out.push_back(
        {0, 0, 100.0, 1.0, 1.0, 0, 0, 0, 0});
    dc.level_scheme.entry_probability = 0.2;
    dc.level_scheme.valid = true;
    dc.members = {{100.0, CascadeParticleType::Gamma, 0.2}};
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::ElectronCapture, -1, 1.0, 1.0, 0.8, 0.1, 0.0}
    };
    const LevelDag dag(dc.level_scheme);
    const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
    BOOST_CHECK_CLOSE(detail::weak_subset_probability(dc, dag, {}, &ec, 1),
                      0.8, 1e-9);
    BOOST_CHECK_CLOSE(detail::weak_subset_probability(dc, dag, {}, &ec, 2),
                      0.1, 1e-9);
    BOOST_CHECK_CLOSE(detail::weak_subset_probability(dc, dag, {0}, &ec),
                      0.2, 1e-9);
}

// A sum-fed pair followed by one of two mutually exclusive, certainly
// depositing branches has zero survival. Multiplying the two conditional
// marginals would invent (1-0.5)^2 = 0.25; the constrained-path DP must sum the
// alternatives and return exactly zero.
BOOST_AUTO_TEST_CASE(t15_pair_survival_preserves_path_exclusivity) {
    DecayCascade primary;
    primary.branch_weight = 1.0;
    primary.members = {{100.0, CascadeParticleType::Gamma, 1.0}};

    DecayCascade feeder;
    feeder.branch_weight = 1.0;
    feeder.members = {
        {40.0, CascadeParticleType::Gamma, 1.0},
        {60.0, CascadeParticleType::Gamma, 1.0},
        {10.0, CascadeParticleType::Gamma, 0.5},
        {20.0, CascadeParticleType::Gamma, 0.5}
    };
    feeder.level_scheme.levels.resize(4);
    feeder.level_scheme.levels[3].feeding = 1.0;
    feeder.level_scheme.levels[3].out.push_back(
        {2, 0, 40.0, 1.0, 1.0, 0, 0, 0, 0});
    feeder.level_scheme.levels[2].out.push_back(
        {1, 1, 60.0, 1.0, 1.0, 0, 0, 0, 0});
    feeder.level_scheme.levels[1].out.push_back(
        {0, 2, 10.0, 0.5, 1.0, 0, 0, 0, 0});
    feeder.level_scheme.levels[1].out.push_back(
        {0, 3, 20.0, 0.5, 1.0, 0, 0, 0, 0});
    feeder.level_scheme.entry_probability = 1.0;
    feeder.level_scheme.valid = true;

    MockProvider eff;
    eff.set(100.0, 0.1, 0.1);
    eff.set(40.0, 0.2, 0.2);
    eff.set(60.0, 0.2, 0.2);
    eff.set(10.0, 1.0, 1.0);
    eff.set(20.0, 1.0, 1.0);
    const auto r = compute_cascade_analytic(
        {primary, feeder}, {{100.0, 0.1}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK_SMALL(r[0].c_in, 1e-12);
}

// ======================= Vacancy x-ray primaries ===========================

// A window on a K x-ray line finds the line's vacancy sources - here the EC
// capture feeding level 2 and the K conversion of the 2->1 transition - and
// sums each out against everything else its decay emits:
//   EC vacancy:  the 2->1 transition (gamma or K x-ray) and the 50 keV gamma;
//   IC vacancy:  the EC K x-ray and the 50 keV gamma (not its own transition).
// The window's c_out is their emission-weighted mean (the line weight
// cancels).  Checked with the level scheme's legacy EC fields and with the
// categorical weak-outcome law, which must agree.  (A 150 keV crossover makes
// level 2 reach the converting transition half the time: the IC source's
// emission carries that reach.)
BOOST_AUTO_TEST_CASE(t16_vacancy_xray_primary_cout) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(26);
    BOOST_REQUIRE(kl.size() >= 2);
    double W = 0.0;  // omega_K: the K x-ray lines per K vacancy
    for (const detail::XrayLine& line : kl) W += line.weight;

    const double a = 0.3, b = 0.2, d = 0.25, k = 0.4;  // eps_tot(100), (50), (150), (K lines)
    MockProvider eff;
    eff.set(100.0, 0.05, a);
    eff.set(50.0, 0.05, b);
    eff.set(150.0, 0.05, d);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, k);

    // EC vacancy: level 2 then exits by 2->1->0 or by the crossover, half each.
    const double c_ec = 0.5 * (1.0 - 0.5 * a - 0.5 * W * k) * (1.0 - b) + 0.5 * (1.0 - d);
    const double c_ic = (1.0 - 0.8 * W * k) * (1.0 - b);
    const double expected = (0.8 * c_ec + 0.5 * 0.5 * c_ic) / (0.8 + 0.25);

    for (const bool weak_law : {false, true}) {
        DecayCascade dc;
        dc.branch_weight = 1.0;
        dc.daughter_Z = 26;
        dc.members = {{100.0, CascadeParticleType::Gamma, 0.25},
                      {50.0, CascadeParticleType::Gamma, 0.5},
                      {150.0, CascadeParticleType::Gamma, 0.5}};
        LevelScheme& ls = dc.level_scheme;
        ls.daughter_Z = 26;
        ls.levels.resize(3);
        ls.levels[2].feeding = 1.0;
        ls.levels[2].out.push_back({1, 0, 100.0, 1.0, /*pg*/0.5, /*icK*/0.5, 0, 0, 0});
        ls.levels[2].out.push_back({0, 2, 150.0, 1.0, /*pg*/1.0, 0, 0, 0, 0});
        ls.levels[1].out.push_back({0, 1, 50.0, 1.0, /*pg*/1.0, 0, 0, 0, 0});
        ls.entry_probability = 1.0;
        ls.valid = true;
        if (weak_law)
            dc.weak_outcome_law.outcomes = {
                {WeakOutcomeKind::ElectronCapture, 2, 1.0, 1.0, 0.8, 0.0, 0.0}};
        else
            ls.levels[2].feed_ecK = 0.8;

        // Two different K lines: they share their sources, so their factor.
        const auto r = compute_cascade_analytic(
            {dc}, {{kl[0].energy, 1e-6}, {kl[1].energy, 1e-6}}, eff);
        for (const auto& res : r) {
            BOOST_REQUIRE(res.found);
            BOOST_CHECK_CLOSE(res.c_out, expected, 1e-9);
            BOOST_CHECK_SMALL(res.c_in, 1e-15);
            BOOST_CHECK_CLOSE(res.c_net, expected, 1e-9);
            BOOST_CHECK_CLOSE(res.eff_no_summing, 0.1, 1e-9);
        }
    }
}

// The x-ray primary's survival reads the branch's x-ray deposit sums, which
// summing-in prepares; a window on an x-ray evaluated before a gamma window in
// the same call must leave the gamma window's result bit-identical (the sum-fed
// 150 keV window's survival includes the converting 30 keV transition above).
BOOST_AUTO_TEST_CASE(t17_xray_window_does_not_perturb_later_windows) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(26);
    BOOST_REQUIRE(!kl.empty());
    DecayCascade dc;
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    dc.members = {{30.0, CascadeParticleType::Gamma, 0.5},
                  {100.0, CascadeParticleType::Gamma, 0.5},
                  {50.0, CascadeParticleType::Gamma, 0.5},
                  {150.0, CascadeParticleType::Gamma, 0.5}};
    LevelScheme& ls = dc.level_scheme;
    ls.daughter_Z = 26;
    ls.levels.resize(4);
    ls.levels[3].feeding = 1.0;
    ls.levels[3].feed_ecK = 0.8;
    ls.levels[3].out.push_back({2, 0, 30.0, 1.0, /*pg*/0.5, /*icK*/0.5, 0, 0, 0});
    ls.levels[2].out.push_back({1, 1, 100.0, 0.5, 1.0, 0, 0, 0, 0});
    ls.levels[2].out.push_back({0, 3, 150.0, 0.5, 1.0, 0, 0, 0, 0});
    ls.levels[1].out.push_back({0, 2, 50.0, 1.0, 1.0, 0, 0, 0, 0});
    ls.entry_probability = 1.0;
    ls.valid = true;

    MockProvider eff;
    eff.set(30.0, 0.2, 0.3);
    eff.set(100.0, 0.2, 0.3);
    eff.set(50.0, 0.2, 0.3);
    eff.set(150.0, 0.2, 0.3);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.4);

    const auto alone = compute_cascade_analytic({dc}, {{150.0, 0.1}}, eff);
    const auto after = compute_cascade_analytic({dc}, {{kl[0].energy, 1e-6}, {150.0, 0.1}}, eff);
    BOOST_REQUIRE(alone[0].found && after[0].found && after[1].found);
    BOOST_REQUIRE_GT(alone[0].c_in, 0.0);
    BOOST_CHECK_EQUAL(after[1].c_out, alone[0].c_out);
    BOOST_CHECK_EQUAL(after[1].c_in, alone[0].c_in);
}

// A transition's conversion x-ray and its gamma are the same occurrence of the
// transition, so with the angular correlation off (x-rays have none) a window
// on a K line, or an L1 line, that only this transition converts into gets
// exactly the gamma's summing-out - in the legacy and the weak-law forms.
BOOST_AUTO_TEST_CASE(t18_conversion_xray_cout_equals_its_gamma) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(82);
    const std::vector<detail::XrayLine> l1 = detail::l_lines(82, 0);
    BOOST_REQUIRE(!kl.empty() && !l1.empty());

    MockProvider eff;
    for (const double e : {30.0, 100.0, 50.0, 150.0}) eff.set(e, 0.05, 0.2 + e / 1000.0);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.3);
    for (int s = 0; s < 3; ++s)
        for (const detail::XrayLine& line : detail::l_lines(82, s)) eff.set(line.energy, 0.1, 0.15);

    AnalyticCascadeOptions opts;
    opts.apply_angular_correlation = false;
    for (const bool weak_law : {false, true}) {
        DecayCascade dc;
        dc.branch_weight = 1.0;
        dc.daughter_Z = 82;
        dc.members = {{30.0, CascadeParticleType::Gamma, 0.7},
                      {100.0, CascadeParticleType::Gamma, 0.35},
                      {50.0, CascadeParticleType::Gamma, 0.5},
                      {150.0, CascadeParticleType::Gamma, 0.5}};
        LevelScheme& ls = dc.level_scheme;
        ls.daughter_Z = 82;
        ls.levels.resize(4);
        ls.levels[3].feeding = 1.0;
        ls.levels[3].out.push_back({2, 0, 30.0, 1.0, /*pg*/0.7, 0, 0, 0, 0});
        ls.levels[2].out.push_back({1, 1, 100.0, 1.0, /*pg*/0.7, /*icK*/0.2, /*L1*/0.1, 0, 0});
        ls.levels[2].out.push_back({0, 3, 150.0, 1.0, /*pg*/1.0, 0, 0, 0, 0});
        ls.levels[1].out.push_back({0, 2, 50.0, 1.0, /*pg*/1.0, 0, 0, 0, 0});
        ls.entry_probability = 1.0;
        ls.valid = true;
        if (weak_law)
            dc.weak_outcome_law.outcomes = {
                {WeakOutcomeKind::ElectronCapture, 3, 1.0, 1.0, 0.0, 0.0, 0.0}};

        const auto r = compute_cascade_analytic(
            {dc}, {{100.0, 1e-6}, {kl[0].energy, 1e-6}, {l1[0].energy, 1e-6}}, eff, opts);
        BOOST_REQUIRE(r[0].found && r[1].found && r[2].found);
        BOOST_REQUIRE_LT(r[0].c_out, 0.9);
        BOOST_CHECK_CLOSE(r[1].c_out, r[0].c_out, 1e-10);
        BOOST_CHECK_CLOSE(r[2].c_out, r[0].c_out, 1e-10);
    }
}

// A rejected branch (no valid level scheme) has no x-ray occurrences, but its
// capture and conversion vacancies still emit the line: they count toward the
// window's emission, so summing-in is not divided by a sliver of it, and sum
// out pairwise against the branch's other emissions (its gammas, its other
// vacancy), as its gamma primaries do.  A capture with nothing else emitted
// sums out with nothing.
BOOST_AUTO_TEST_CASE(t19_rejected_branch_vacancy_lines) {
    const std::vector<detail::XrayLine> kl = detail::k_lines(26);
    BOOST_REQUIRE(!kl.empty());
    double W = 0.0;
    for (const detail::XrayLine& line : kl) W += line.weight;
    const double a = 0.3, k = 0.4;  // eps_tot(100), eps_tot(K lines)
    MockProvider eff;
    eff.set(100.0, 0.05, a);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, k);

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    dc.members = {{100.0, CascadeParticleType::Gamma, 0.6}};
    dc.weak_outcome_law.outcomes = {
        {WeakOutcomeKind::ElectronCapture, -1, 1.0, 1.0, 0.8, 0.0, 0.0}};
    VacancyGroup ic;
    ic.kind = VacancyGroupKind::InternalConversion;
    ic.gamma_member = 0;
    ic.transition_energy_keV = 100.0;
    ic.p_K = 0.5;  // given the gamma is not emitted: 0.5 * (1 - 0.6) = 0.2 per firing
    ic.p_none = 0.5;
    dc.vacancy_groups.push_back(ic);

    const auto r = compute_cascade_analytic({dc}, {{kl[0].energy, 1e-6}}, eff);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK(!r[0].summing_model_complete);
    const double c_ec = (1.0 - 0.6 * a) * (1.0 - 0.2 * W * k);
    const double c_ic = 1.0 - 0.8 * W * k;  // its own gamma did not happen
    BOOST_CHECK_CLOSE(r[0].c_out, (0.8 * c_ec + 0.2 * c_ic) / 1.0, 1e-9);
    BOOST_CHECK_SMALL(r[0].c_in, 1e-15);

    // Capture straight to the ground state (no gammas, no other vacancy).
    DecayCascade ec_only;
    ec_only.branch_weight = 1.0;
    ec_only.daughter_Z = 26;
    ec_only.weak_outcome_law.outcomes = dc.weak_outcome_law.outcomes;
    const auto r0 = compute_cascade_analytic({ec_only}, {{kl[0].energy, 1e-6}}, eff);
    BOOST_REQUIRE(r0[0].found);
    BOOST_CHECK_EQUAL(r0[0].c_out, 1.0);
}

// A window whose only line is emitted less than min_line_emission per decay is
// not a line window: dividing a strong pair's summing-in by that emission
// would give an absurd factor (a 1e-17 progeny branch under a sum peak).  It
// comes back not found, or as a pure sum.
BOOST_AUTO_TEST_CASE(t20_negligible_line_is_not_found) {
    DecayCascade cascade;  // 60 -> 40 -> ground: their sum lands on 100
    cascade.branch_weight = 1.0;
    cascade.members = {{60.0, CascadeParticleType::Gamma, 1.0},
                       {40.0, CascadeParticleType::Gamma, 1.0}};
    cascade.level_scheme.levels.resize(3);
    cascade.level_scheme.levels[2].feeding = 1.0;
    cascade.level_scheme.levels[2].out.push_back({1, 0, 60.0, 1.0, 1.0, 0, 0, 0, 0});
    cascade.level_scheme.levels[1].out.push_back({0, 1, 40.0, 1.0, 1.0, 0, 0, 0, 0});
    cascade.level_scheme.valid = true;

    DecayCascade rare;  // a 100 keV line from a branch fired 1e-17 times per decay
    rare.branch_weight = 1e-17;
    rare.members = {{100.0, CascadeParticleType::Gamma, 1.0}};

    MockProvider eff;
    eff.set(60.0, 0.1, 0.2);
    eff.set(40.0, 0.1, 0.2);
    eff.set(100.0, 0.1, 0.2);
    const auto r = compute_cascade_analytic({cascade, rare}, {{100.0, 0.5}}, eff);
    BOOST_CHECK(!r[0].found);
    BOOST_CHECK_EQUAL(r[0].c_net, 1.0);

    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    const auto rp = compute_cascade_analytic({cascade, rare}, {{100.0, 0.5}}, eff, opts);
    BOOST_CHECK(!rp[0].found);
    BOOST_CHECK_CLOSE(rp[0].pure_sum_rate, 0.1 * 0.1, 1e-9);
}

// A branch whose level scheme is rejected sums in from its pairwise links (detail::fallback_pair_joint): a
// crossover gets the cascade that bypasses it, a pure sum its linked pair, and gammas neither links -
// alternative de-excitations - nothing.  A pair's partner accompanies it with the smaller of its
// probabilities given either photon.  Here 150 -> (600 -> 400 | 1000 crossover), with 300 keV from elsewhere.
BOOST_AUTO_TEST_CASE(t21_rejected_branch_sums_in_from_links) {
    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.members = {{600.0, CascadeParticleType::Gamma, 0.5}, {400.0, CascadeParticleType::Gamma, 0.8},
                  {1000.0, CascadeParticleType::Gamma, 0.2}, {300.0, CascadeParticleType::Gamma, 0.1},
                  {150.0, CascadeParticleType::Gamma, 0.4}};
    dc.members[0].coincident.push_back({1, 1.0});        // 600 is always followed by 400
    dc.members[4].coincident.push_back({0, 5.0 / 7.0});  // 150 feeds the level 600 and 1000 leave
    dc.members[4].coincident.push_back({2, 2.0 / 7.0});
    dc.members[4].coincident.push_back({1, 5.0 / 7.0});

    MockProvider eff;
    eff.set(150.0, 0.15, 0.4);
    eff.set(300.0, 0.11, 0.3);
    eff.set(400.0, 0.12, 0.25);
    eff.set(600.0, 0.10, 0.2);
    eff.set(1000.0, 0.08, 0.15);

    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    const auto r = compute_cascade_analytic({dc}, {{1000.0, 0.5}, {1150.0, 0.5}, {900.0, 0.5}, {700.0, 0.5}},
                                            eff, opts);
    BOOST_REQUIRE_EQUAL(r.size(), 4u);
    BOOST_REQUIRE(r[0].found);
    BOOST_CHECK(!r[0].summing_model_complete);
    // The crossover's summing-out: only 150 keV accompanies it, P = (2/7)(0.4)/0.2 = 4/7.
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0 - (4.0 / 7.0) * 0.4, 1e-9);
    // Its summing-in: 600 + 400, joint 0.5; 150 keV accompanies the pair with min(4/7, 5/14).
    const double surv = 1.0 - (5.0 / 14.0) * 0.4;
    BOOST_CHECK_CLOSE(r[0].c_in, 0.5 * 0.10 * 0.12 * surv / (0.2 * 0.08), 1e-9);
    BOOST_CHECK_CLOSE(r[0].c_net, r[0].c_out + r[0].c_in, 1e-12);
    // A pure sum, 150 + 1000 (joint 0.4 x 2/7): 600 and 400 never come with the crossover.
    BOOST_REQUIRE(!r[1].found);
    BOOST_CHECK_CLOSE(r[1].pure_sum_rate, 0.4 * (2.0 / 7.0) * 0.15 * 0.08, 1e-9);
    BOOST_CHECK_CLOSE(r[1].pure_sum_energy_keV, 1150.0, 1e-9);
    // 600 + 300 and 400 + 300: neither linked.
    BOOST_CHECK_EQUAL(r[2].pure_sum_rate, 0.0);
    BOOST_CHECK_EQUAL(r[3].pure_sum_rate, 0.0);

    // The candidate sum energies are the linked pairs only.
    const AnalyticCascadeModel model(std::vector<DecayCascade>{dc});
    const std::vector<double> sums = coincidence_sum_energies(model, 500.0, 1200.0);
    const std::vector<double> expected = {550.0, 750.0, 1000.0, 1150.0};
    BOOST_REQUIRE_EQUAL(sums.size(), expected.size());
    for (std::size_t i = 0; i < sums.size(); ++i) BOOST_CHECK_CLOSE(sums[i], expected[i], 1e-9);
}

// A rejected beta+ branch: its decay is a positron (whose 511 pair sums out its gamma), a capture (whose
// x-rays do), or neither - never two of them.  The 511 primary is the positron, and its partner points
// away; the 1274.5 + 511 sum is summed in, and a capture x-ray never sums with a 511.
BOOST_AUTO_TEST_CASE(t22_rejected_positron_branch_sums_out_511) {
    const int Z = 26;
    const std::vector<detail::XrayLine> kl = detail::k_lines(Z);
    BOOST_REQUIRE(!kl.empty());
    double W = 0.0;
    for (const detail::XrayLine& line : kl) W += line.weight;
    MockProvider eff;
    eff.set(1274.5, 0.05, 0.25);
    eff.set(detail::kAnnih511, 0.08, 0.2);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.4);
    for (int s = 0; s < 3; ++s)
        for (const detail::XrayLine& line : detail::l_lines(Z, s)) eff.set(line.energy, 0.0, 0.0);

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = Z;
    dc.members = {{1274.5, CascadeParticleType::Gamma, 1.0},
                  {detail::kAnnih511, CascadeParticleType::Annih511, 0.9}};
    dc.members[1].coincident.push_back({0, 1.0});  // as the SandiaDecay adapter links a positron's 511
    dc.weak_outcome_law.outcomes = {{WeakOutcomeKind::Positron, -1, 0.9, 0.9, 0.0, 0.0, 546.0},
                                    {WeakOutcomeKind::ElectronCapture, -1, 0.1, 0.1, 0.8, 0.0, 0.0}};

    const double e_sum = 1274.5 + detail::kAnnih511;
    const double e_kx = kl[0].energy;
    double W_win = 0.0;  // the K lines in the gamma + K x-ray window
    for (const detail::XrayLine& line : kl)
        if (std::abs(1274.5 + line.energy - (1274.5 + e_kx)) <= 0.05) W_win += line.weight;
    bool kx_near_511_sum = false;  // (a 511 + K x-ray sum would also land there)
    for (const detail::XrayLine& line : kl)
        kx_near_511_sum = kx_near_511_sum || (std::abs(detail::kAnnih511 + line.energy - (1274.5 + e_kx)) <= 0.05);
    BOOST_REQUIRE(!kx_near_511_sum);

    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    const auto r = compute_cascade_analytic(
        {dc}, {{1274.5, 0.5}, {detail::kAnnih511, 0.5}, {e_sum, 0.5}, {detail::kAnnih511 + e_kx, 0.05},
               {1274.5 + e_kx, 0.05}}, eff, opts);
    BOOST_REQUIRE_EQUAL(r.size(), 5u);
    BOOST_REQUIRE(r[0].found && r[1].found);
    BOOST_CHECK(r[0].unmatched_energies.empty());
    BOOST_CHECK_CLOSE(r[0].c_out, 1.0 - 0.1 * 0.8 * W * 0.4 - 0.9 * 2.0 * 0.2, 1e-9);
    BOOST_CHECK_SMALL(r[0].c_in, 1e-15);
    BOOST_CHECK_CLOSE(r[1].c_out, 1.0 - 1.0 * 0.25, 1e-9);
    BOOST_REQUIRE(!r[2].found);
    BOOST_CHECK_CLOSE(r[2].pure_sum_rate, 2.0 * 0.9 * 0.05 * 0.08, 1e-9);  // either photon of the pair
    BOOST_CHECK_EQUAL(r[3].pure_sum_rate, 0.0);
    BOOST_CHECK_CLOSE(r[4].pure_sum_rate, 0.1 * 0.8 * W_win * 0.05 * 0.1, 1e-9);
}

// A rejected branch's gamma is summed out by the conversion x-rays of the gammas it is linked with: that
// transition goes with the primary as often as its gamma does, and converts at its usual rate per gamma,
// P(K | primary) = P(g | primary) alpha_K.  Never by its own conversion, nor by that of a gamma neither links
// (an alternative de-excitation).
BOOST_AUTO_TEST_CASE(t23_rejected_gamma_sums_out_conversion_xrays) {
    const int Z = 26;
    const std::vector<detail::XrayLine> kl = detail::k_lines(Z);
    BOOST_REQUIRE(!kl.empty());
    double W = 0.0;
    for (const detail::XrayLine& line : kl) W += line.weight;
    MockProvider eff;
    eff.set(300.0, 0.05, 0.3);
    eff.set(150.0, 0.06, 0.2);
    eff.set(200.0, 0.07, 0.25);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.4);

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = Z;
    dc.members = {{300.0, CascadeParticleType::Gamma, 0.6}, {150.0, CascadeParticleType::Gamma, 0.4},
                  {200.0, CascadeParticleType::Gamma, 0.3}};
    dc.members[0].coincident.push_back({1, 0.5});
    const double p_K[3] = {0.2, 0.5, 0.4};  // each given its gamma is not emitted
    for (int m = 0; m < 3; ++m) {
        VacancyGroup ic;
        ic.kind = VacancyGroupKind::InternalConversion;
        ic.gamma_member = m;
        ic.transition_energy_keV = dc.members[static_cast<std::size_t>(m)].energy_keV;
        ic.p_K = p_K[m];
        ic.p_none = 1.0 - p_K[m];
        dc.vacancy_groups.push_back(ic);
    }
    // P(K vacancy) per decay: 300 keV 0.4 x 0.2 = 0.08, 150 keV 0.6 x 0.5 = 0.3; alpha_K = 0.08 / 0.6 and 0.3 / 0.4.

    const auto r = compute_cascade_analytic({dc}, {{300.0, 0.5}, {150.0, 0.5}, {200.0, 0.5}}, eff);
    BOOST_REQUIRE(r[0].found && r[1].found && r[2].found);
    // 300 keV: the 150 keV transition goes with it as often as its gamma does (0.5), and K-converts at
    //  alpha_K = 0.75 per gamma: P(K | 300) = 0.5 x 0.75 = 0.375.
    BOOST_CHECK_CLOSE(r[0].c_out, (1.0 - 0.5 * 0.2) * (1.0 - 0.375 * W * 0.4), 1e-9);
    // 150 keV: P(300 | 150) = 0.5 x 0.6 / 0.4 = 0.75, so P(300's K | 150) = 0.75 x 0.08 / 0.6 = 0.1.
    BOOST_CHECK_CLOSE(r[1].c_out, (1.0 - 0.75 * 0.3) * (1.0 - 0.1 * W * 0.4), 1e-9);
    // 200 keV is linked to neither.
    BOOST_CHECK_CLOSE(r[2].c_out, 1.0, 1e-12);
}

// Links that overstate a weak, highly converted gamma's coincidence cannot have its transition occur more
//  than once with a decay: P(its gamma | c) + P(its vacancy | c) is capped at 1.
BOOST_AUTO_TEST_CASE(t24_rejected_conversion_capped_by_inconsistent_links) {
    const int Z = 26;
    const std::vector<detail::XrayLine> kl = detail::k_lines(Z);
    BOOST_REQUIRE(!kl.empty());
    double W = 0.0;
    for (const detail::XrayLine& line : kl) W += line.weight;
    MockProvider eff;
    eff.set(300.0, 0.05, 0.3);
    eff.set(100.0, 0.06, 0.3);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.4);

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = Z;
    dc.members = {{300.0, CascadeParticleType::Gamma, 0.6}, {100.0, CascadeParticleType::Gamma, 0.05}};
    dc.members[0].coincident.push_back({1, 0.9});  // above I(100) / I(300): inconsistent
    VacancyGroup ic;
    ic.kind = VacancyGroupKind::InternalConversion;
    ic.gamma_member = 1;
    ic.transition_energy_keV = 100.0;
    ic.p_K = 0.9;  // P(K vacancy) = 0.95 x 0.9 = 0.855 per decay
    ic.p_none = 0.1;
    dc.vacancy_groups.push_back(ic);

    const auto r = compute_cascade_analytic({dc}, {{300.0, 0.5}}, eff);
    BOOST_REQUIRE(r[0].found);
    // 0.9 / 0.05 x 0.855 = 15.4 vacancies per 300 keV gamma; capped, P(vac | 300) = 0.855 / (0.05 + 0.855).
    BOOST_CHECK_CLOSE(r[0].c_out, (1.0 - 0.9 * 0.3) * (1.0 - 0.855 / 0.905 * W * 0.4), 1e-9);
}

// The conversion x-rays a rejected branch's links give a gamma are the level scheme's: here the 600 keV
//  gamma always feeds the converting 100 keV level, which is also fed directly, so P(K | 600) = 0.6, not
//  the 0.15-per-decay marginal - and each 600 keV + K x-ray sum peak is the level scheme's.
BOOST_AUTO_TEST_CASE(t25_rejected_conversion_given_gamma_matches_level_scheme) {
    const int Z = 56;
    struct Flat final : EfficiencyProvider {
        double fep(double e) const override { return 0.6 * total(e); }
        double total(double e) const override { return (e < 60.0) ? 0.30 : 0.25; }
    } eff;
    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    opts.apply_angular_correlation = false;

    // 700 -(600)-> 100 -(100: 0.3 gamma, 0.6 K, 0.1 L1)-> 0, and 400 -(400)-> 0.
    DecayCascade v;
    v.branch_weight = 1.0;
    v.daughter_Z = Z;
    v.members = {{600.0, CascadeParticleType::Gamma, 0.3}, {100.0, CascadeParticleType::Gamma, 0.15},
                 {400.0, CascadeParticleType::Gamma, 0.5}};
    LevelScheme& ls = v.level_scheme;
    ls.daughter_Z = Z;
    ls.levels.resize(4);
    ls.levels[3].feeding = 0.3;
    ls.levels[3].out.push_back({1, 0, 600.0, 1.0, 1.0, 0, 0, 0, 0});
    ls.levels[2].feeding = 0.5;
    ls.levels[2].out.push_back({0, 2, 400.0, 1.0, 1.0, 0, 0, 0, 0});
    ls.levels[1].feeding = 0.2;
    ls.levels[1].out.push_back({0, 1, 100.0, 1.0, 0.3, 0.6, 0.1, 0, 0});
    ls.valid = true;

    // The same data as a rejected branch carries them: the link, and the conversion given no gamma.
    DecayCascade r = v;
    r.level_scheme = LevelScheme();
    r.members[0].coincident.push_back({1, 0.3});
    VacancyGroup ic;
    ic.kind = VacancyGroupKind::InternalConversion;
    ic.gamma_member = 1;
    ic.transition_energy_keV = 100.0;
    ic.p_K = 0.5 * 0.6 / 0.85;
    ic.p_L1 = 0.5 * 0.1 / 0.85;
    ic.p_none = 1.0 - ic.p_K - ic.p_L1;
    r.vacancy_groups.push_back(ic);

    std::vector<PeakWindow> w = {{700.0, 0.5}};
    for (const detail::XrayLine& ln : detail::k_lines(Z))
        if (ln.weight > 0.05) w.push_back({600.0 + ln.energy, 0.05});
    BOOST_REQUIRE_GT(w.size(), 2u);
    const auto exact = compute_cascade_analytic({v}, w, eff, opts);
    const auto pairwise = compute_cascade_analytic({r}, w, eff, opts);
    for (std::size_t i = 0; i < w.size(); ++i) {
        BOOST_TEST_CONTEXT(w[i].energy_keV) {
            BOOST_REQUIRE_GT(exact[i].pure_sum_rate, 0.0);
            BOOST_CHECK_CLOSE(pairwise[i].pure_sum_rate, exact[i].pure_sum_rate, 1e-9);
            BOOST_CHECK(!pairwise[i].summing_model_complete);
        }
    }
}

// A rejected branch's pairs of two vacancy lines are summed a shell pair at a time (PreparedBranch::fallback_vv),
//  its others a pair at a time: together, every pair of its occurrences, as fallback_pair_joint joins them - in
//  the engine's pure-sum rates and in coincidence_sum_pairs.  No total efficiency, so no survival factor.
BOOST_AUTO_TEST_CASE(t26_rejected_branch_pairs_by_shell_equal_pairs_one_at_a_time) {
    const int Z = 91;  // K and L1-L3 lines
    struct Sloped final : EfficiencyProvider {
        double fep(double e) const override { return 0.05 + 0.3 * std::exp(-e / 150.0); }
        double total(double) const override { return 0.0; }
    } eff;

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 0.7;
    dc.daughter_Z = Z;
    dc.members = {{300.0, CascadeParticleType::Gamma, 0.6}, {150.0, CascadeParticleType::Gamma, 0.4},
                  {200.0, CascadeParticleType::Gamma, 0.3}, {detail::kAnnih511, CascadeParticleType::Annih511, 0.2}};
    dc.members[0].coincident.push_back({1, 0.5});
    dc.members[2].coincident.push_back({1, 0.25});  // 300 and 200: exclusive
    dc.weak_outcome_law.outcomes = {{WeakOutcomeKind::Positron, -1, 0.2, 0.2, 0.0, 0.0, 546.0},
                                    {WeakOutcomeKind::ElectronCapture, -1, 0.8, 0.8, 0.7, 0.25, 0.0}};
    const double p_K[3] = {0.2, 0.5, 0.0}, p_L1[3] = {0.05, 0.1, 0.2}, p_L3[3] = {0.1, 0.2, 0.3};
    for (int m = 0; m < 3; ++m) {
        VacancyGroup ic;
        ic.kind = VacancyGroupKind::InternalConversion;
        ic.gamma_member = m;
        ic.transition_energy_keV = dc.members[static_cast<std::size_t>(m)].energy_keV;
        ic.p_K = p_K[m];
        ic.p_L1 = p_L1[m];
        ic.p_L3 = p_L3[m];
        ic.p_none = 1.0 - p_K[m] - p_L1[m] - p_L3[m];
        dc.vacancy_groups.push_back(ic);
    }

    const AnalyticCascadeModel model({dc});
    const detail::PreparedBranch& pb = model.branches()[0];
    BOOST_REQUIRE(!pb.dag.valid);
    BOOST_REQUIRE_EQUAL(pb.fallback_vac.size(), 4u);  // the capture and three conversions
    BOOST_REQUIRE(!pb.fallback_vv_pairs.empty());

    // Windows with no line in them: L + L, K + L, K + K, a gamma + K, a gamma + L, gamma pairs, 511 + gamma.
    const std::vector<PeakWindow> windows = {{30.0, 4.0}, {120.0, 3.0}, {192.0, 4.0}, {246.0, 4.0},
                                             {165.0, 4.0}, {450.0, 1.0}, {500.0, 1.0}, {661.0, 1.0}};
    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    opts.apply_angular_correlation = false;
    const auto r = compute_cascade_analytic(model, windows, eff, opts);
    for (std::size_t w = 0; w < windows.size(); ++w) {
        const double lo = windows[w].energy_keV - windows[w].tolerance_keV;
        const double hi = windows[w].energy_keV + windows[w].tolerance_keV;
        double rate = 0.0, joint = 0.0;
        for (std::size_t i = 0; i < pb.occ.size(); ++i)
            for (std::size_t k = i + 1; k < pb.occ.size(); ++k) {
                const detail::Occ& x = pb.occ[i];
                const detail::Occ& y = pb.occ[k];
                const double sum = x.energy + y.energy;
                if (sum < lo || sum > hi) continue;
                const double J = dc.branch_weight * detail::fallback_pair_joint(pb, x, y);
                rate += J * eff.fep(x.energy) * eff.fep(y.energy);
                joint += J;
            }
        double table = 0.0;
        for (const CoincidenceSumPair& p : coincidence_sum_pairs(model, lo, hi)) {
            BOOST_CHECK_LE(p.energy_a, p.energy_b);
            table += p.joint;
        }
        BOOST_TEST_CONTEXT(windows[w].energy_keV) {
            BOOST_REQUIRE(!r[w].found);
            if (windows[w].energy_keV == 500.0) {
                BOOST_CHECK_EQUAL(rate, 0.0);  // 300 + 200: exclusive
            } else {
                BOOST_REQUIRE_GT(rate, 0.0);
            }
            BOOST_CHECK_CLOSE(r[w].pure_sum_rate, rate, 1e-9);
            BOOST_CHECK_CLOSE(table, joint, 1e-9);
        }
    }
}

// A rejected branch's vacancy x-ray is summed out as its gammas are (fallback_member_given and
//  fallback_vacancy_given): a conversion's linked transitions convert with it at the link's rate, an unlinked
//  one's never, and the capture and the positron are alternatives; a capture's line has every gamma and
//  conversion at its marginal, and neither alternative.  Engine and program alike.
BOOST_AUTO_TEST_CASE(t27_rejected_vacancy_xray_sums_out_as_its_gammas) {
    const int Z = 26;
    const std::vector<detail::XrayLine> kl = detail::k_lines(Z);
    BOOST_REQUIRE(!kl.empty());
    double W = 0.0;
    for (const detail::XrayLine& line : kl) W += line.weight;
    MockProvider eff;
    eff.set(300.0, 0.05, 0.3);
    eff.set(150.0, 0.06, 0.2);
    eff.set(200.0, 0.07, 0.25);
    eff.set(detail::kAnnih511, 0.08, 0.2);
    for (const detail::XrayLine& line : kl) eff.set(line.energy, 0.1, 0.4);
    for (int s = 0; s < 3; ++s)
        for (const detail::XrayLine& line : detail::l_lines(Z, s)) eff.set(line.energy, 0.0, 0.0);

    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = Z;
    dc.members = {{300.0, CascadeParticleType::Gamma, 0.6}, {150.0, CascadeParticleType::Gamma, 0.4},
                  {200.0, CascadeParticleType::Gamma, 0.3}, {detail::kAnnih511, CascadeParticleType::Annih511, 0.3}};
    dc.members[0].coincident.push_back({1, 0.5});
    dc.weak_outcome_law.outcomes = {{WeakOutcomeKind::Positron, -1, 0.3, 0.3, 0.0, 0.0, 546.0},
                                    {WeakOutcomeKind::ElectronCapture, -1, 0.7, 0.7, 0.8, 0.0, 0.0}};
    const double p_K[3] = {0.2, 0.5, 0.4};  // each given its gamma is not emitted
    for (int m = 0; m < 3; ++m) {
        VacancyGroup ic;
        ic.kind = VacancyGroupKind::InternalConversion;
        ic.gamma_member = m;
        ic.transition_energy_keV = dc.members[static_cast<std::size_t>(m)].energy_keV;
        ic.p_K = p_K[m];
        ic.p_none = 1.0 - p_K[m];
        dc.vacancy_groups.push_back(ic);
    }
    // P(K vacancy) per decay: capture 0.7 x 0.8 = 0.56; conversions 0.08, 0.3 and 0.28 (as t23).

    const double wk = W * 0.4;                 // a K vacancy's deposit
    const double w = 1.0 - 0.56 * wk - 0.3 * 2.0 * 0.2;  // capture or positron, given neither is the line's
    const double c_cap = (1.0 - 0.6 * 0.3) * (1.0 - 0.4 * 0.2) * (1.0 - 0.3 * 0.25)
                       * (1.0 - 0.08 * wk) * (1.0 - 0.3 * wk) * (1.0 - 0.28 * wk);
    // 300 keV's conversion: 150 keV with it at the link (0.5), and its conversion at 0.5 / 0.4 x 0.3 = 0.375.
    const double c_300 = (1.0 - 0.5 * 0.2) * (1.0 - 0.375 * wk) * w;
    // 150 keV's: 300 keV at 0.5 x 0.6 / 0.4 = 0.75, and its conversion at 0.75 / 0.6 x 0.08 = 0.1.
    const double c_150 = (1.0 - 0.75 * 0.3) * (1.0 - 0.1 * wk) * w;
    const double c_200 = w;  // linked to neither
    const double expected = (0.56 * c_cap + 0.08 * c_300 + 0.3 * c_150 + 0.28 * c_200) / 1.22;

    const double e_kx = kl[0].energy;
    const auto check = [&](const DecayCascade& branch, const double want) {  // engine and program
        const auto model = std::make_shared<const AnalyticCascadeModel>(std::vector<DecayCascade>{branch});
        BOOST_REQUIRE(!model->branches()[0].dag.valid);
        const auto r = compute_cascade_analytic(*model, {{e_kx, 1e-6}}, eff);
        BOOST_REQUIRE(r[0].found);
        BOOST_CHECK_CLOSE(r[0].c_out, want, 1e-9);
        const SummingOutProgram program(model, {{e_kx, 1e-6}});
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), out(1);
        for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = eff.total(program.energies()[k]);
        program.evaluate(tot.data(), out.data(), ws);
        BOOST_CHECK_CLOSE(out[0], want, 1e-9);
    };
    check(dc, expected);

    // Without a weak law there is no capture, and each line sums out with the 511 member's pair (0.3 per
    //  decay), as a gamma does.  A memberless E0's vacancy (K 0.1 per decay) goes with every source at its
    //  marginal, and its own line has every member and vacancy at theirs.
    DecayCascade no_law = dc;
    no_law.weak_outcome_law.outcomes.clear();
    VacancyGroup e0;
    e0.kind = VacancyGroupKind::ElectricMonopole;
    e0.transition_energy_keV = 250.0;
    e0.p_K = 0.1;
    e0.p_none = 0.9;
    no_law.vacancy_groups.push_back(e0);
    const double w511 = 1.0 - 0.3 * 2.0 * 0.2;
    const double e0k = 1.0 - 0.1 * wk;
    const double c_e0 = (1.0 - 0.6 * 0.3) * (1.0 - 0.4 * 0.2) * (1.0 - 0.3 * 0.25)
                      * (1.0 - 0.08 * wk) * (1.0 - 0.3 * wk) * (1.0 - 0.28 * wk) * w511;
    const double c_300_no_law = (1.0 - 0.5 * 0.2) * (1.0 - 0.375 * wk) * e0k * w511;
    const double c_150_no_law = (1.0 - 0.75 * 0.3) * (1.0 - 0.1 * wk) * e0k * w511;
    check(no_law, (0.08 * c_300_no_law + 0.3 * c_150_no_law + 0.28 * e0k * w511 + 0.1 * c_e0) / 0.76);
}

// Inconsistent links can bound a converting transition's partner, but by the two transitions alone
//  (PreparedBranch::fallback_trans_prob): the factor on a vacancy given a gamma is the factor given that
//  gamma's own vacancy, so a gamma and its x-rays sum out alike.
BOOST_AUTO_TEST_CASE(t28_rejected_gamma_and_its_vacancy_condition_alike) {
    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = 26;
    dc.members = {{48.0, CascadeParticleType::Gamma, 0.01}, {300.0, CascadeParticleType::Gamma, 0.5}};
    dc.members[0].coincident.push_back({1, 0.9});  // P(T_300 | 48 keV gamma) 0.9 x 0.6 / 0.5 > 1: inconsistent
    const double p_K[2] = {0.8, 0.2};  // given the gamma is not emitted: 0.792 and 0.1 per decay
    for (int m = 0; m < 2; ++m) {
        VacancyGroup ic;
        ic.gamma_member = m;
        ic.transition_energy_keV = dc.members[static_cast<std::size_t>(m)].energy_keV;
        ic.p_K = p_K[m];
        ic.p_none = 1.0 - p_K[m];
        dc.vacancy_groups.push_back(ic);
    }
    const AnalyticCascadeModel model({dc});
    const detail::PreparedBranch& pb = model.branches()[0];
    BOOST_REQUIRE(!pb.dag.valid);
    BOOST_REQUIRE_EQUAL(pb.fallback_vac.size(), 2u);
    BOOST_REQUIRE_EQUAL(pb.fallback_vac[0].gamma_member, 0);
    BOOST_REQUIRE_EQUAL(pb.fallback_vac[1].gamma_member, 1);
    BOOST_CHECK_CLOSE(pb.fallback_trans_prob[0], 0.01 + 0.792, 1e-9);
    BOOST_CHECK_CLOSE(pb.fallback_trans_prob[1], 0.5 + 0.1, 1e-9);

    // Given the 48 keV transition, the link would have the 300 keV one at 0.9 / 0.5 = 1.8 times its marginal:
    //  more than once per decay (above 1 / 0.6), and more often than P(T_300) / P(T_48) allows (1 / 0.802).
    const double k = detail::fallback_vacancy_given(pb, {0, -1}, 1);
    BOOST_CHECK_CLOSE(k, 1.0 / 0.802, 1e-9);
    BOOST_CHECK_EQUAL(detail::fallback_vacancy_given(pb, {-1, 0}, 1), k);
    // The other way: 0.9 x 0.01 / 0.5 / 0.01 = 1.8 per 48 keV gamma, capped as above.
    BOOST_CHECK_CLOSE(detail::fallback_vacancy_given(pb, {1, -1}, 0), 1.0 / 0.802, 1e-9);
    BOOST_CHECK_EQUAL(detail::fallback_vacancy_given(pb, {-1, 1}, 0), detail::fallback_vacancy_given(pb, {1, -1}, 0));
}
