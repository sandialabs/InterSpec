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

// SummingOutProgram and coincidence_sum_pairs (cascade/CascadeSummingProgram.h) against the engine they
// repackage, compute_cascade_analytic, on real nuclides: every weak-decay kind (alpha, beta-, EC, beta+), aged
// chains, branches with and without an accepted level graph.  No Monte Carlo; both sides are deterministic.

#define BOOST_TEST_MODULE CascadeSummingProgram
#include <boost/test/unit_test.hpp>

#include "cascade/AnalyticCascade.h"
#include "cascade/SandiaDecayCascade.h"
#include "cascade/CascadeSummingProgram.h"
#include "SandiaDecay.h"

#include <map>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>

using namespace ceelo;

namespace {

const SandiaDecay::SandiaDecayDataBase& db() {
    static SandiaDecay::SandiaDecayDataBase database(SANDIA_DECAY_XML_PATH);
    return database;
}

const double kYear = 365.25 * 24.0 * 3600.0;

struct Case { const char* nuclide; double age_years; };

// Long-lived chain parents at 20 y, as an isotopics fit ages them; calibration nuclides at 1 y.
const Case kCases[] = {
    {"U235", 20.0}, {"U238", 20.0}, {"U234", 20.0}, {"U232", 20.0}, {"Th232", 20.0}, {"Ra226", 20.0},
    {"Am241", 20.0}, {"Pu239", 20.0}, {"Eu152", 1.0}, {"Ba133", 1.0}, {"Co60", 1.0}, {"Na22", 1.0},
    {"Co57", 0.5}, {"Cs134", 1.0}, {"Y88", 0.3}, {"Eu154", 1.0}
};

std::shared_ptr<const AnalyticCascadeModel> make_model(
        const Case& c, const double max_branch_feed = cascade_adapter::CascadeOptions().max_branch_feed) {
    const SandiaDecay::Nuclide* const nuc = db().nuclide(c.nuclide);
    BOOST_REQUIRE(nuc);
    cascade_adapter::CascadeOptions opts;
    opts.age_seconds = c.age_years * kYear;
    opts.prompt_equilibrium = false;
    opts.max_branch_feed = max_branch_feed;
    return std::make_shared<const AnalyticCascadeModel>(cascade_adapter::build_cascades(nuc, opts));
}

// A smooth, made-up detector: total efficiency up to ~0.3 (a close geometry), full-energy efficiency flat, so
// that a window's lines are weighted by emission alone - what SummingOutProgram does.
double total_eff(const double energy) {
    return 0.30 * std::exp(-energy / 700.0) * (1.0 - std::exp(-energy / 25.0)) + 0.02;
}

struct Provider final : EfficiencyProvider {
    double tot_scale = 1.0;
    double fep_value = 0.05;
    double fep(double) const override { return fep_value; }
    double total(double e) const override { return tot_scale * total_eff(e); }
};

// The distinct gamma (and annihilation) member energies emitted above `min_emission` per parent decay.
std::vector<double> line_energies(const AnalyticCascadeModel& model, const double min_emission) {
    std::map<double, double> emission;
    for (const DecayCascade& dc : model.cascades())
        for (const CascadeMember& m : dc.members)
            emission[m.energy_keV] += dc.branch_weight * m.intensity;
    std::vector<double> energies;
    for (const auto& e : emission)
        if (e.second >= min_emission && e.first >= 20.0) energies.push_back(e.first);
    return energies;
}

}  // namespace


BOOST_AUTO_TEST_CASE(summing_out_matches_engine) {
    for (const Case& c : kCases) {
        const std::shared_ptr<const AnalyticCascadeModel> model = make_model(c);
        const std::vector<double> energies = line_energies(*model, 1.0e-7);
        BOOST_REQUIRE_MESSAGE(!energies.empty(), c.nuclide);

        const double tol = 1.0e-4;  // each window holds one line energy
        std::vector<PeakWindow> windows;
        std::vector<SummingOutProgram::Line> lines;
        for (const double e : energies) {
            PeakWindow w;
            w.energy_keV = e;
            w.tolerance_keV = tol;
            windows.push_back(w);
            lines.push_back({e, tol});
        }

        const SummingOutProgram program(model, lines);
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), out(lines.size());

        for (const double scale : {0.0, 0.1, 1.0}) {
            Provider prov;
            prov.tot_scale = scale;
            const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);

            for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
            program.evaluate(tot.data(), out.data(), ws);

            double worst = 0.0;
            std::size_t nfound = 0, nincomplete = 0;
            for (std::size_t i = 0; i < lines.size(); ++i) {
                if (!ref[i].found) {
                    BOOST_CHECK_EQUAL(program.line_emission(i), 0.0);
                    BOOST_CHECK_EQUAL(out[i], 1.0);
                    continue;
                }
                ++nfound;
                nincomplete += program.line_complete(i) ? 0 : 1;
                BOOST_CHECK_GT(program.line_emission(i), 0.0);
                const double diff = std::abs(out[i] - ref[i].c_out);
                worst = std::max(worst, diff);
                BOOST_CHECK_MESSAGE(diff < 1.0e-12, c.nuclide << " " << energies[i] << " keV, scale " << scale
                                    << ": program " << out[i] << " engine " << ref[i].c_out);
                if (scale == 0.0) BOOST_CHECK_SMALL(out[i] - 1.0, 1.0e-15);
            }
            BOOST_TEST_MESSAGE(c.nuclide << " scale " << scale << ": " << nfound << " lines (" << nincomplete
                               << " without a level graph), worst |diff| " << worst);
            BOOST_CHECK_GT(nfound, 0u);
        }
    }
}


// Vacancy x-ray lines (the K and L lines of electron captures and internal conversions): not cascade members,
// so a line at one is found among the summing-in occurrences, by the program as by the engine.
BOOST_AUTO_TEST_CASE(xray_summing_out_matches_engine) {
    for (const Case& c : kCases) {
        const std::shared_ptr<const AnalyticCascadeModel> model = make_model(c);

        // The distinct x-ray line energies emitted above 1e-6 per parent decay: the vacancy occurrences of
        // branches with a level graph, and the capture / conversion vacancies of those without one.
        std::map<double, double> emission;
        for (int b = 0; b < static_cast<int>(model->branches().size()); ++b) {
            const detail::PreparedBranch& pb = model->branches()[static_cast<std::size_t>(b)];
            if (!pb.dag.valid) {
                for (const detail::PreparedBranch::FallbackVacancy& v : pb.fallback_vac) {
                    for (const detail::XrayLine& ln : pb.kl) emission[ln.energy] += pb.dc->branch_weight * v.pK * ln.weight;
                    for (int x = 0; x < 3; ++x)
                        for (const detail::XrayLine& ln : pb.ll[x])
                            emission[ln.energy] += pb.dc->branch_weight * v.pL[x] * ln.weight;
                }
                continue;
            }
            for (const detail::Occ& o : pb.occ)
                if (o.member < 0 && !o.is_annih)
                    emission[o.energy] += pb.dc->branch_weight * detail::occurrence_marginal(*model, b, o);
        }
        const double tol = 1.0e-4;
        std::vector<PeakWindow> windows;
        std::vector<SummingOutProgram::Line> lines;
        for (const auto& e : emission) {
            if (e.second < 1.0e-6 || e.first < 5.0) continue;
            PeakWindow w;
            w.energy_keV = e.first;
            w.tolerance_keV = tol;
            windows.push_back(w);
            lines.push_back({e.first, tol});
        }
        if (lines.empty()) {
            BOOST_TEST_MESSAGE(c.nuclide << ": no x-ray lines");
            continue;
        }

        const SummingOutProgram program(model, lines);
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), out(lines.size());
        for (const double scale : {0.0, 0.1, 1.0}) {
            Provider prov;
            prov.tot_scale = scale;
            const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
            for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
            program.evaluate(tot.data(), out.data(), ws);

            double worst = 0.0, largest_loss = 0.0;
            std::size_t nincomplete = 0;
            for (std::size_t i = 0; i < lines.size(); ++i) {
                BOOST_REQUIRE_MESSAGE(ref[i].found, c.nuclide << " " << lines[i].energy_keV << " keV");
                nincomplete += program.line_complete(i) ? 0 : 1;
                BOOST_CHECK_GT(program.line_xray_emission(i), 0.0);
                BOOST_CHECK_LE(program.line_xray_emission(i), program.line_emission(i));
                // The program does not look for summing-in from a rejected branch, so it can only be more
                //  complete than the engine says.
                if (!program.line_complete(i)) BOOST_CHECK(!ref[i].summing_model_complete);
                const double diff = std::abs(out[i] - ref[i].c_out);
                worst = std::max(worst, diff);
                largest_loss = std::max(largest_loss, 1.0 - out[i]);
                BOOST_CHECK_MESSAGE(diff < 1.0e-12, c.nuclide << " " << lines[i].energy_keV << " keV, scale " << scale
                                    << ": program " << out[i] << " engine " << ref[i].c_out);
                // (A line can have hundreds of sources, whose shares sum to one only to round-off.)
                if (scale == 0.0) BOOST_CHECK_SMALL(out[i] - 1.0, 1.0e-14);
            }
            BOOST_TEST_MESSAGE(c.nuclide << " scale " << scale << ": " << lines.size() << " x-ray lines ("
                               << nincomplete << " with a branch without a level graph), largest loss "
                               << largest_loss << ", worst |diff| " << worst);
            if (scale == 1.0) BOOST_CHECK_GT(largest_loss, 1.0e-3);
        }
    }
}


// The same on a hand-made scheme that takes every x-ray path: capture vacancies at three levels (one the ground
// state, fed outside the level scheme), conversions in K and L shells, a residual conversion, an annihilation
// member - with the level scheme's legacy capture fields, where a conversion x-ray takes the capture vacancy
// above its transition as a separate mean factor (the engine's pair survival), and with a weak-outcome law.
BOOST_AUTO_TEST_CASE(xray_summing_out_matches_engine_legacy_and_weak) {
    const int Z = 82;  // lead: K lines, and L lines above the 10 keV cut
    std::vector<double> xray_energies;
    for (const detail::XrayLine& ln : detail::k_lines(Z)) xray_energies.push_back(ln.energy);
    for (int s = 0; s < 3; ++s)
        for (const detail::XrayLine& ln : detail::l_lines(Z, s)) xray_energies.push_back(ln.energy);
    std::sort(xray_energies.begin(), xray_energies.end());
    xray_energies.erase(std::unique(xray_energies.begin(), xray_energies.end()), xray_energies.end());
    BOOST_REQUIRE_GT(xray_energies.size(), 4u);

    for (const bool weak_law : {false, true}) {
        DecayCascade dc;
        dc.branch_weight = 0.9;
        dc.daughter_Z = Z;
        dc.members = {{200.0, CascadeParticleType::Gamma, 0.42}, {100.0, CascadeParticleType::Gamma, 0.3},
                      {150.0, CascadeParticleType::Gamma, 0.1}, {50.0, CascadeParticleType::Gamma, 0.5},
                      {400.0, CascadeParticleType::Gamma, 0.3}};
        if (!weak_law) dc.members.push_back({detail::kAnnih511, CascadeParticleType::Annih511, 0.2});
        LevelScheme& ls = dc.level_scheme;
        ls.daughter_Z = Z;
        ls.levels.resize(4);
        ls.levels[3].feeding = 0.6;
        ls.levels[2].feeding = 0.4;
        ls.levels[3].out.push_back({2, 0, 200.0, 1.0, /*pg*/0.7, /*icK*/0.3, 0, 0, 0});
        ls.levels[2].out.push_back({1, 1, 100.0, 0.8, /*pg*/0.5, /*icK*/0.3, /*icL1*/0.1, /*icL2*/0.05, /*icL3*/0.05});
        ls.levels[2].out.push_back({0, 2, 150.0, 0.2, /*pg*/1.0, 0, 0, 0, 0});
        ls.levels[1].out.push_back({0, 3, 50.0, 1.0, /*pg*/0.9, /*icK*/0.0, 0, 0, /*icL3*/0.1});
        ls.entry_probability = 0.9;
        ls.valid = true;
        ResidualTransition res;
        res.gamma_member = 4;
        res.transition_energy_keV = 400.0;
        res.p_gamma = 0.3;
        res.p_icK = 0.2;
        res.p_none = 0.5;
        dc.residual_transitions.push_back(res);
        if (weak_law) {
            dc.weak_outcome_law.outcomes = {
                {WeakOutcomeKind::ElectronCapture, 3, 0.5, 0.5, 0.9, 0.05, 0.0},
                {WeakOutcomeKind::ElectronCapture, 2, 0.3, 0.3, 0.2, 0.1, 0.0},
                {WeakOutcomeKind::Positron, 2, 0.15, 0.15, 0.0, 0.0, 500.0},
                {WeakOutcomeKind::ElectronCapture, -1, 0.05, 0.05, 0.7, 0.2, 0.0}};
        } else {
            ls.levels[3].feed_ecK = 0.9;
            ls.levels[3].feed_ecL = 0.05;
            ls.levels[2].feed_ecK = 0.2;
            ls.levels[0].feed_ecK = 0.5;  // the ground-state-fed decays, outside the level scheme
        }

        const auto model = std::make_shared<const AnalyticCascadeModel>(std::vector<DecayCascade>{dc});
        BOOST_REQUIRE(model->branches()[0].dag.valid);

        std::vector<PeakWindow> windows;
        std::vector<SummingOutProgram::Line> lines;
        for (const double e : xray_energies) {
            windows.push_back({e, 1.0e-4});
            lines.push_back({e, 1.0e-4});
        }
        for (const double e : {200.0, 100.0, 150.0, 50.0, 400.0}) {
            windows.push_back({e, 1.0e-4});
            lines.push_back({e, 1.0e-4});
        }
        // Lines that overlap each share the emissions in them, as windows do: a repeated line, a gamma.
        windows.push_back({xray_energies[0] + 5.0e-5, 1.0e-4});
        lines.push_back({xray_energies[0] + 5.0e-5, 1.0e-4});
        windows.push_back({100.0 - 5.0e-5, 1.0e-4});
        lines.push_back({100.0 - 5.0e-5, 1.0e-4});

        const SummingOutProgram program(model, lines);
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), out(lines.size());
        for (const double scale : {0.3, 1.0}) {
            Provider prov;
            prov.tot_scale = scale;
            const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
            for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
            program.evaluate(tot.data(), out.data(), ws);
            std::size_t nfound = 0;
            for (std::size_t i = 0; i < lines.size(); ++i) {
                if (!ref[i].found) {
                    BOOST_CHECK_EQUAL(program.line_emission(i), 0.0);
                    continue;
                }
                ++nfound;
                BOOST_CHECK_LT(out[i], 1.0);
                BOOST_CHECK_MESSAGE(std::abs(out[i] - ref[i].c_out) < 1.0e-12,
                                    (weak_law ? "weak law " : "legacy ") << lines[i].energy_keV << " keV, scale "
                                    << scale << ": program " << out[i] << " engine " << ref[i].c_out);
            }
            BOOST_CHECK_GE(nfound, xray_energies.size());
            BOOST_CHECK_EQUAL(out[lines.size() - 2], out[0]);
            BOOST_CHECK_EQUAL(program.line_emission(lines.size() - 2), program.line_emission(0));
            BOOST_CHECK_EQUAL(out[lines.size() - 1], out[xray_energies.size() + 1]);
        }
    }
}


// A branch whose level scheme is rejected has no x-ray occurrences, but its capture and conversion vacancies
// (PreparedBranch::fallback_vac: the weak law's capture, a conversion group, host k_vacancies) emit the line
// all the same, and sum out pairwise with its members and other vacancies; here alongside an accepted branch
// converting into the same element, so a window mixes both kinds of source.
BOOST_AUTO_TEST_CASE(xray_summing_out_matches_engine_rejected_branch) {
    const int Z = 82;
    std::vector<double> xray_energies;
    for (const detail::XrayLine& ln : detail::k_lines(Z)) xray_energies.push_back(ln.energy);
    for (int s = 0; s < 3; ++s)
        for (const detail::XrayLine& ln : detail::l_lines(Z, s)) xray_energies.push_back(ln.energy);
    std::sort(xray_energies.begin(), xray_energies.end());
    xray_energies.erase(std::unique(xray_energies.begin(), xray_energies.end()), xray_energies.end());

    DecayCascade rejected;
    rejected.branch_weight = 0.4;
    rejected.daughter_Z = Z;
    rejected.members = {{300.0, CascadeParticleType::Gamma, 0.6}, {150.0, CascadeParticleType::Gamma, 0.5},
                        {detail::kAnnih511, CascadeParticleType::Annih511, 0.3}};
    CoincidenceLink link;
    link.partner = 1;
    link.prob = 0.45;
    rejected.members[0].coincident.push_back(link);
    rejected.weak_outcome_law.outcomes = {{WeakOutcomeKind::ElectronCapture, -1, 0.7, 0.7, 0.8, 0.15, 0.0},
                                          {WeakOutcomeKind::Positron, -1, 0.3, 0.3, 0.0, 0.0, 800.0}};
    VacancyGroup ic;
    ic.gamma_member = 0;
    ic.transition_energy_keV = 300.0;
    ic.p_K = 0.05;
    ic.p_L1 = 0.01;
    ic.p_L2 = 0.005;
    ic.p_L3 = 0.005;
    rejected.vacancy_groups.push_back(ic);
    KVacancySource kv;
    kv.prob = 0.02;
    kv.gamma_member = 1;
    rejected.k_vacancies.push_back(kv);
    KVacancySource lv;
    lv.prob = 0.01;
    lv.is_L = true;
    rejected.k_vacancies.push_back(lv);
    rejected.level_scheme.valid = false;

    DecayCascade accepted;
    accepted.branch_weight = 0.6;
    accepted.daughter_Z = Z;
    accepted.members = {{100.0, CascadeParticleType::Gamma, 0.7}};
    accepted.level_scheme.daughter_Z = Z;
    accepted.level_scheme.levels.resize(2);
    accepted.level_scheme.levels[1].feeding = 1.0;
    accepted.level_scheme.levels[1].out.push_back({0, 0, 100.0, 1.0, /*pg*/0.7, /*icK*/0.25, 0.05, 0, 0});
    accepted.level_scheme.entry_probability = 1.0;
    accepted.level_scheme.valid = true;

    const auto model = std::make_shared<const AnalyticCascadeModel>(std::vector<DecayCascade>{rejected, accepted});
    BOOST_REQUIRE(!model->branches()[0].dag.valid);
    BOOST_REQUIRE(model->branches()[1].dag.valid);
    BOOST_REQUIRE_EQUAL(model->branches()[0].fallback_vac.size(), 4u);

    std::vector<PeakWindow> windows;
    std::vector<SummingOutProgram::Line> lines;
    for (const double e : xray_energies) {
        windows.push_back({e, 1.0e-4});
        lines.push_back({e, 1.0e-4});
    }
    for (const double e : {300.0, 150.0, 100.0}) {
        windows.push_back({e, 1.0e-4});
        lines.push_back({e, 1.0e-4});
    }

    const SummingOutProgram program(model, lines);
    SummingOutProgram::Workspace<double> ws;
    std::vector<double> tot(program.energies().size()), out(lines.size());
    for (const double scale : {0.3, 1.0}) {
        Provider prov;
        prov.tot_scale = scale;
        const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
        for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
        program.evaluate(tot.data(), out.data(), ws);
        for (std::size_t i = 0; i < lines.size(); ++i) {
            BOOST_REQUIRE_MESSAGE(ref[i].found, lines[i].energy_keV << " keV");
            BOOST_CHECK_GT(program.line_emission(i), 0.0);
            // (The accepted branch's 100 keV gamma is alone in its branch, so has a factor of exactly one.)
            if (lines[i].energy_keV != 100.0) BOOST_CHECK_LT(out[i], 1.0);
            if (i < xray_energies.size()) {
                BOOST_CHECK(!program.line_complete(i));  // every Pb line has a source in the rejected branch
                BOOST_CHECK_GT(program.line_xray_emission(i), 0.0);
            }
            BOOST_CHECK_MESSAGE(std::abs(out[i] - ref[i].c_out) < 1.0e-12, lines[i].energy_keV << " keV, scale " << scale
                                << ": program " << out[i] << " engine " << ref[i].c_out);
        }
    }

    // A line emitted less than min_line_emission per decay is no line, for the program as for the engine.
    DecayCascade faint = accepted;
    faint.branch_weight = 1.0e-12;
    const auto faint_model = std::make_shared<const AnalyticCascadeModel>(std::vector<DecayCascade>{faint});
    const SummingOutProgram faint_program(faint_model, {{100.0, 1.0e-4}});
    BOOST_CHECK_EQUAL(faint_program.line_emission(0), 0.0);
    Provider prov;
    const std::vector<AnalyticPeakResult> faint_ref = compute_cascade_analytic(*faint_model, {{100.0, 1.0e-4}}, prov);
    BOOST_CHECK(!faint_ref[0].found);
}


// A rejected branch sums a gamma only with the gammas the pairwise links connect it to: its own link, or
// the partner's link to it inverted by Bayes (SandiaDecay lists only the gammas that follow).  A gamma
// neither lists is an alternative de-excitation, not a coincidence: Te-125's 463 and 636 keV lines, summed
// at their marginals as if independent, over-corrected Sb-125 by 12% at contact.  Engine and program alike.
BOOST_AUTO_TEST_CASE(rejected_branch_sums_only_linked_gammas) {
    struct Fixed final : EfficiencyProvider {
        double fep(double) const override { return 0.05; }
        double total(double e) const override { return (e < 200.0) ? 0.1 : ((e < 500.0) ? 0.2 : 0.3); }
    };
    DecayCascade dc;  // level scheme left invalid
    dc.branch_weight = 1.0;
    dc.daughter_Z = 52;
    dc.members = {{172.7, CascadeParticleType::Gamma, 0.2},   // feeds the 463 keV line's level
                  {463.4, CascadeParticleType::Gamma, 0.6},
                  {636.0, CascadeParticleType::Gamma, 0.4}};  // from a level fed directly: linked to neither
    CoincidenceLink link;
    link.partner = 1;
    link.prob = 0.5;
    dc.members[0].coincident.push_back(link);

    BOOST_CHECK_CLOSE(cascade_linked_partner_prob(dc, 0, 1), 0.5, 1e-12);
    BOOST_CHECK_CLOSE(cascade_linked_partner_prob(dc, 1, 0), 0.5 * 0.2 / 0.6, 1e-12);
    BOOST_CHECK_EQUAL(cascade_linked_partner_prob(dc, 1, 2), 0.0);
    BOOST_CHECK_EQUAL(cascade_linked_partner_prob(dc, 2, 0), 0.0);

    const auto model = std::make_shared<const AnalyticCascadeModel>(std::vector<DecayCascade>{dc});
    BOOST_REQUIRE(!model->branches()[0].dag.valid);
    const std::vector<double> energies = {172.7, 463.4, 636.0};
    const std::vector<double> expected = {1.0 - 0.5 * 0.2, 1.0 - (0.5 * 0.2 / 0.6) * 0.1, 1.0};
    std::vector<PeakWindow> windows;
    std::vector<SummingOutProgram::Line> lines;
    for (const double e : energies) {
        windows.push_back({e, 1.0e-4});
        lines.push_back({e, 1.0e-4});
    }
    const Fixed prov;
    const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
    const SummingOutProgram program(model, lines);
    SummingOutProgram::Workspace<double> ws;
    std::vector<double> tot(program.energies().size()), out(lines.size());
    for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
    program.evaluate(tot.data(), out.data(), ws);
    for (std::size_t i = 0; i < energies.size(); ++i) {
        BOOST_TEST_CONTEXT(energies[i] << " keV") {
            BOOST_REQUIRE(ref[i].found);
            BOOST_CHECK(!ref[i].summing_model_complete);
            BOOST_CHECK_CLOSE(ref[i].c_out, expected[i], 1e-9);
            BOOST_CHECK_CLOSE(out[i], expected[i], 1e-9);
        }
    }
}


BOOST_AUTO_TEST_CASE(first_order_coefficients_are_the_derivative) {
    const std::shared_ptr<const AnalyticCascadeModel> model = make_model({"Co60", 1.0});
    // Each Co-60 line's partner is the other one, emitted in (nearly) every decay that emits it: a coefficient of
    // one, times the pair's angular factor - collinear, W(0) = 1 + a2 + a4, when no geometry is given.
    double w0 = 1.0;
    for (const DecayCascade& dc : model->cascades())
        for (int m = 0; m < static_cast<int>(dc.members.size()); ++m)
            for (int mm = 0; mm < static_cast<int>(dc.members.size()); ++mm) {
                const std::pair<double, double> a = detail::member_link_a2a4(dc, m, mm);
                if ((a.first != 0.0 || a.second != 0.0)
                    && std::abs(dc.members[static_cast<std::size_t>(m)].energy_keV - 1173.228) < 0.01
                    && std::abs(dc.members[static_cast<std::size_t>(mm)].energy_keV - 1332.492) < 0.01)
                    w0 = angular_correlation_factor_w0(a.first, a.second);
            }
    BOOST_TEST_MESSAGE("Co-60 1173/1332 keV W(0) = " << w0);
    BOOST_CHECK_GT(w0, 1.05);

    for (const bool angular : {false, true}) {
        const SummingOutProgram program(model, {{1173.228, 0.01}, {1332.492, 0.01}}, {}, angular);
        // Emission is per decay of the parent at age zero: after a year, 0.877 of Co-60's initial activity is left.
        BOOST_CHECK_CLOSE(program.line_emission(0), 0.9985 * std::exp(-std::log(2.0) / 5.2711), 0.1);
        BOOST_CHECK_CLOSE(program.line_emission(1), 0.9998 * std::exp(-std::log(2.0) / 5.2711), 0.1);
        const std::vector<std::vector<double>> coef = program.first_order_coefficients();
        const std::vector<double>& energies = program.energies();
        const double expected = angular ? w0 : 1.0;
        for (std::size_t k = 0; k < energies.size(); ++k) {
            if (std::abs(energies[k] - 1332.492) < 0.01) BOOST_CHECK_CLOSE(coef[0][k], expected, 0.5);
            if (std::abs(energies[k] - 1173.228) < 0.01) BOOST_CHECK_CLOSE(coef[1][k], expected, 0.5);
        }
    }
}


// With direction moments - the uniform cone a source sees a flat detector face in, from far away (collinear,
// W(0)) to touching it (a hemisphere, where the correlation averages out) - the program, given the cone's
// Legendre moments, matches the engine given the same cone's DirectionMoments.
BOOST_AUTO_TEST_CASE(angular_factor_with_a_cone_matches_engine) {
    struct ConeProvider final : EfficiencyProvider {
        double tot_scale = 1.0, cos_half_angle = 1.0;
        double fep(double) const override { return 0.05; }
        double total(double e) const override { return tot_scale * total_eff(e); }
        bool direction_moments(double, bool, DirectionMoments& m) const override {
            m = DirectionMoments::cone(cos_half_angle);
            return true;
        }
    };
    for (const Case& c : {Case{"Co60", 1.0}, Case{"Eu152", 1.0}, Case{"U232", 20.0}, Case{"Th232", 20.0},
                          Case{"Ba133", 1.0}, Case{"U238", 20.0}}) {
        const std::shared_ptr<const AnalyticCascadeModel> model = make_model(c);
        const std::vector<double> energies = line_energies(*model, 1.0e-7);
        std::vector<PeakWindow> windows;
        std::vector<SummingOutProgram::Line> lines;
        for (const double e : energies) {
            windows.push_back({e, 1.0e-4});
            lines.push_back({e, 1.0e-4});
        }
        const SummingOutProgram program(model, lines);
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), out(lines.size());
        double largest_angular_effect = 0.0;
        for (const double solid_angle : {0.0, 0.01, 0.1, 0.3, 0.5}) {
            ConeProvider prov;
            prov.cos_half_angle = 1.0 - 2.0 * solid_angle;
            const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
            for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
            const double cq = prov.cos_half_angle;
            const std::vector<double> q2(tot.size(), 0.5 * cq * (1.0 + cq));
            const std::vector<double> q4(tot.size(), 0.125 * cq * (1.0 + cq) * (7.0 * cq * cq - 3.0));
            AxialMoments<double> moments;
            moments.fep_q2 = moments.tot_q2 = q2.data();
            moments.fep_q4 = moments.tot_q4 = q4.data();
            program.evaluate<double>(tot.data(), out.data(), ws, nullptr, &moments);

            std::vector<double> collinear(lines.size());
            program.evaluate(tot.data(), collinear.data(), ws);

            double worst = 0.0;
            for (std::size_t i = 0; i < lines.size(); ++i) {
                if (!ref[i].found) continue;
                worst = std::max(worst, std::abs(out[i] - ref[i].c_out));
                largest_angular_effect = std::max(largest_angular_effect, std::abs(out[i] - collinear[i]));
                BOOST_CHECK_MESSAGE(std::abs(out[i] - ref[i].c_out) < 1.0e-12, c.nuclide << " " << lines[i].energy_keV
                                    << " keV, solid angle " << solid_angle << ": program " << out[i] << " engine "
                                    << ref[i].c_out);
                if (solid_angle == 0.0) BOOST_CHECK_SMALL(out[i] - collinear[i], 1.0e-15);
            }
            BOOST_TEST_MESSAGE(c.nuclide << " solid angle " << solid_angle << ": worst |diff| " << worst);
        }
        BOOST_TEST_MESSAGE(c.nuclide << ": largest change from the collinear factor " << largest_angular_effect);
    }
}


BOOST_AUTO_TEST_CASE(sum_pairs_match_engine_pure_sum_rate) {
    // With unit full-energy efficiency and zero total efficiency, the engine's pure-sum rate of a window is the
    // sum of the weights of the pairs (and, with triples off, nothing else) adding into it.
    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    opts.enumerate_triples = false;
    Provider prov;
    prov.tot_scale = 0.0;
    prov.fep_value = 1.0;

    for (const Case& c : kCases) {
        const std::shared_ptr<const AnalyticCascadeModel> model = make_model(c);
        const double lo = 30.0, hi = 3000.0, half_window = 0.4;
        const std::vector<CoincidenceSumPair> pairs = coincidence_sum_pairs(*model, lo, hi);
        BOOST_REQUIRE_MESSAGE(!pairs.empty(), c.nuclide);

        // Windows at the sums of the strongest pairs.
        std::vector<CoincidenceSumPair> strongest = pairs;
        std::sort(strongest.begin(), strongest.end(),
                  [](const CoincidenceSumPair& a, const CoincidenceSumPair& b) { return a.weight > b.weight; });
        std::vector<PeakWindow> windows;
        for (const CoincidenceSumPair& p : strongest) {
            if (windows.size() >= 60) break;
            PeakWindow w;
            w.energy_keV = p.energy_a + p.energy_b;
            w.tolerance_keV = half_window;
            // The whole window must lie inside the range the pairs were listed for.
            if (w.energy_keV - half_window < lo || w.energy_keV + half_window > hi) continue;
            windows.push_back(w);
        }
        const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov, opts);

        std::size_t nchecked = 0;
        for (std::size_t i = 0; i < windows.size(); ++i) {
            if (ref[i].found) continue;  // holds an emitted line: not a pure-sum window
            double expected = 0.0;
            for (const CoincidenceSumPair& p : pairs) {
                const double sum = p.energy_a + p.energy_b;
                if (std::abs(sum - windows[i].energy_keV) <= windows[i].tolerance_keV) expected += p.weight;
            }
            ++nchecked;
            BOOST_CHECK_MESSAGE(std::abs(expected - ref[i].pure_sum_rate) <= 1.0e-12 * std::max(expected, 1.0e-30)
                                + 1.0e-300,
                                c.nuclide << " sum " << windows[i].energy_keV << " keV: pairs " << expected
                                << " engine " << ref[i].pure_sum_rate);
        }
        BOOST_TEST_MESSAGE(c.nuclide << ": " << pairs.size() << " pairs, " << nchecked << " pure-sum windows checked");
        BOOST_CHECK_GT(nchecked, 0u);
    }
}


BOOST_AUTO_TEST_CASE(pair_emissions_are_consistent) {
    // weight / emission is a conditional probability times W(0): bounded, and symmetric in which member is given.
    const std::shared_ptr<const AnalyticCascadeModel> model = make_model({"Ba133", 1.0});
    const std::vector<CoincidenceSumPair> pairs = coincidence_sum_pairs(*model, 100.0, 500.0, false);
    BOOST_REQUIRE(!pairs.empty());
    for (const CoincidenceSumPair& p : pairs) {
        BOOST_CHECK_LE(p.energy_a, p.energy_b);
        BOOST_CHECK_GT(p.emission_a, 0.0);
        BOOST_CHECK_GT(p.emission_b, 0.0);
        BOOST_CHECK_EQUAL(p.weight, p.joint);  // no angular factor asked for
        BOOST_CHECK_LE(p.joint, p.emission_a * (1.0 + 1.0e-9));
        BOOST_CHECK_LE(p.joint, p.emission_b * (1.0 + 1.0e-9));
    }
}


BOOST_AUTO_TEST_CASE(pair_survival_matches_engine) {
    // With real efficiencies the engine's pure-sum rate of a window is the sum over its pairs of
    // weight * eps_fep(a) * eps_fep(b) * (the pair's coincident survival); SummingOutProgram gives that survival
    // for pairs of level-scheme transitions.
    struct RealProvider final : EfficiencyProvider {
        double fep(double e) const override { return 0.25 * std::exp(-e / 500.0) + 0.005; }
        double total(double e) const override { return total_eff(e); }
    };
    const RealProvider prov;
    AnalyticCascadeOptions opts;
    opts.report_pure_sums = true;
    opts.enumerate_triples = false;

    for (const Case& c : kCases)
      for (const double max_feed : {kLevelSchemeFeedTolerance, cascade_adapter::CascadeOptions().max_branch_feed})
      BOOST_TEST_CONTEXT(c.nuclide << ", max_branch_feed " << max_feed) {
        // Above the routine-tolerance feed ceiling some chains keep schemes (Pa-231 -> Ac-227 in U-235's,
        // Pu-239 -> U-235) whose conversion x-ray pairs fall in every window, leaving no window of only
        // transition pairs to compare - for U-235 none of its 2.5 million candidates; hence the early outs below.
        const std::shared_ptr<const AnalyticCascadeModel> model = make_model(c, max_feed);
        const double lo = 60.0, hi = 3000.0, half_window = 0.4;
        const std::vector<CoincidenceSumPair> pairs = coincidence_sum_pairs(*model, lo, hi);

        std::vector<std::size_t> order(pairs.size());
        for (std::size_t i = 0; i < order.size(); ++i) order[i] = i;
        auto rate0 = [&](const CoincidenceSumPair& p) { return p.weight * prov.fep(p.energy_a) * prov.fep(p.energy_b); };
        std::sort(order.begin(), order.end(),
                  [&](std::size_t a, std::size_t b) { return rate0(pairs[a]) > rate0(pairs[b]); });

        // The pairs by their sum, so each candidate window finds its pairs by bisection: a chain has millions
        // of pairs, and scanning them all for each of the thousands of candidates took most of an hour.
        std::vector<std::size_t> by_sum(pairs.size());
        for (std::size_t i = 0; i < by_sum.size(); ++i) by_sum[i] = i;
        auto pair_sum = [&](std::size_t i) { return pairs[i].energy_a + pairs[i].energy_b; };
        std::sort(by_sum.begin(), by_sum.end(), [&](std::size_t a, std::size_t b) { return pair_sum(a) < pair_sum(b); });
        std::vector<double> sums(by_sum.size());
        for (std::size_t k = 0; k < sums.size(); ++k) sums[k] = pair_sum(by_sum[k]);

        // Windows at the strongest pairs' sums, kept when every pair in them is transition x transition.
        std::vector<PeakWindow> windows;
        std::vector<std::vector<std::size_t>> window_pairs;
        std::vector<SummingOutProgram::Pair> requests;
        std::vector<int> request_of(pairs.size(), -1);
        std::size_t nscanned = 0;
        for (const std::size_t i : order) {
            if (windows.size() >= 40 || ++nscanned > 200000) break;
            const double sum = pairs[i].energy_a + pairs[i].energy_b;
            if (sum - half_window < lo || sum + half_window > hi) continue;
            std::vector<std::size_t> in_window;
            bool all_transitions = true;
            const std::size_t first = static_cast<std::size_t>(
                std::lower_bound(sums.begin(), sums.end(), sum - half_window - 1.0e-9) - sums.begin());
            for (std::size_t k = first; (k < sums.size()) && (sums[k] <= sum + half_window + 1.0e-9); ++k) {
                const std::size_t j = by_sum[k];
                if (std::abs(pairs[j].energy_a + pairs[j].energy_b - sum) > half_window) continue;
                all_transitions = (pairs[j].transition_a >= 0) && (pairs[j].transition_b >= 0);
                if (!all_transitions) break;  // not a window to compare
                in_window.push_back(j);
            }
            if (!all_transitions) continue;
            for (const std::size_t j : in_window) {
                if (request_of[j] >= 0) continue;
                request_of[j] = static_cast<int>(requests.size());
                requests.push_back({pairs[j].branch, pairs[j].transition_a, pairs[j].transition_b});
            }
            PeakWindow w;
            w.energy_keV = sum;
            w.tolerance_keV = half_window;
            windows.push_back(w);
            window_pairs.push_back(std::move(in_window));
        }
        if (windows.empty()) {
            BOOST_TEST_MESSAGE(c.nuclide << " (max_branch_feed " << max_feed << "): no window of only transition pairs");
            continue;
        }

        const SummingOutProgram program(model, {}, requests);
        BOOST_REQUIRE_EQUAL(program.num_pairs(), requests.size());
        SummingOutProgram::Workspace<double> ws;
        std::vector<double> tot(program.energies().size()), survival(requests.size(), -1.0);
        for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
        program.evaluate<double>(tot.data(), nullptr, ws, survival.data());

        const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov, opts);
        double worst = 0.0, lowest = 1.0;
        std::size_t nchecked = 0;
        for (std::size_t w = 0; w < windows.size(); ++w) {
            if (ref[w].found) continue;
            double expected = 0.0;
            for (const std::size_t j : window_pairs[w]) {
                const double surv = survival[static_cast<std::size_t>(request_of[j])];
                BOOST_CHECK(surv > 0.0 && surv <= 1.0 + 1.0e-12);
                lowest = std::min(lowest, surv);
                expected += rate0(pairs[j]) * surv;
            }
            ++nchecked;
            const double rel = std::abs(expected - ref[w].pure_sum_rate) / std::max(ref[w].pure_sum_rate, 1.0e-300);
            worst = std::max(worst, rel);
            BOOST_CHECK_MESSAGE(rel < 1.0e-10, c.nuclide << " sum " << windows[w].energy_keV << " keV: program "
                                << expected << " engine " << ref[w].pure_sum_rate);
        }
        BOOST_TEST_MESSAGE(c.nuclide << " (max_branch_feed " << max_feed << "): " << nchecked
                           << " windows, lowest pair survival " << lowest << ", worst relative difference " << worst);
      }
}


// Real decay data with every level scheme rejected afterwards (as a branch whose data CeeLo can not assemble
// into one is): the pairwise model.  Engine and program agree on every line's summing-out, now including a
// rejected beta+ branch's 511 pair and capture x-rays (Na-22), and the pair table carries the summing-in of the
// linked gammas (Co-60's 1173 + 1332 into its 2505.7 keV crossover), with the engine's joint.
BOOST_AUTO_TEST_CASE(rejected_real_branches_pairwise_model) {
    for (const Case& c : {Case{"Co60", 1.0}, Case{"Na22", 1.0}, Case{"Eu152", 1.0}, Case{"Ba133", 1.0}}) {
        BOOST_TEST_CONTEXT(c.nuclide) {
            std::vector<DecayCascade> cascades = make_model(c)->cascades();
            for (DecayCascade& dc : cascades) {
                dc.level_scheme.valid = false;
                dc.residual_transitions.clear();  // a rejected branch has none
            }
            const auto model = std::make_shared<const AnalyticCascadeModel>(std::move(cascades));
            for (const detail::PreparedBranch& pb : model->branches()) BOOST_REQUIRE(!pb.dag.valid);

            const std::vector<double> energies = line_energies(*model, 1.0e-7);
            std::vector<PeakWindow> windows;
            std::vector<SummingOutProgram::Line> lines;
            for (const double e : energies) {
                windows.push_back({e, 1.0e-4});
                lines.push_back({e, 1.0e-4});
            }
            const SummingOutProgram program(model, lines);
            SummingOutProgram::Workspace<double> ws;
            std::vector<double> tot(program.energies().size()), out(lines.size());
            Provider prov;
            const std::vector<AnalyticPeakResult> ref = compute_cascade_analytic(*model, windows, prov);
            for (std::size_t k = 0; k < tot.size(); ++k) tot[k] = prov.total(program.energies()[k]);
            program.evaluate(tot.data(), out.data(), ws);
            for (std::size_t i = 0; i < lines.size(); ++i) {
                if (!ref[i].found) continue;
                BOOST_CHECK(!program.line_complete(i));
                BOOST_CHECK_MESSAGE(std::abs(out[i] - ref[i].c_out) < 1.0e-12, energies[i] << " keV: program "
                                    << out[i] << " engine " << ref[i].c_out);
            }

            if (std::string(c.nuclide) == "Na22") {
                // The 1274.5 keV gamma is summed out by the 511 pair of the ~90% of decays that are a positron.
                const auto pos = std::find_if(energies.begin(), energies.end(),
                                              [](double e) { return std::abs(e - 1274.5) < 0.5; });
                BOOST_REQUIRE(pos != energies.end());
                const std::size_t i = static_cast<std::size_t>(pos - energies.begin());
                BOOST_CHECK_LT(out[i], 1.0 - 0.85 * 2.0 * total_eff(detail::kAnnih511));
            }

            if (std::string(c.nuclide) == "Co60") {
                const std::vector<CoincidenceSumPair> pairs = coincidence_sum_pairs(*model, 2504.0, 2507.0);
                const auto pair = std::find_if(pairs.begin(), pairs.end(), [](const CoincidenceSumPair& p) {
                    return (std::abs(p.energy_a - 1173.2) < 0.5) && (std::abs(p.energy_b - 1332.5) < 0.5);
                });
                BOOST_REQUIRE(pair != pairs.end());
                BOOST_CHECK(pair->a_is_gamma && pair->b_is_gamma);
                BOOST_CHECK_EQUAL(pair->transition_a, -1);
                BOOST_CHECK_GT(pair->joint / pair->emission_a, 0.99);  // 1332 follows (nearly) every 1173
                BOOST_CHECK_LE(pair->joint, std::min(pair->emission_a, pair->emission_b) * (1.0 + 1.0e-12));

                // The crossover's summing-in, from that pair.
                AnalyticCascadeOptions opts;
                opts.report_pure_sums = true;
                const std::vector<AnalyticPeakResult> sum =
                    compute_cascade_analytic(*model, {{2505.7, 0.5}}, prov, opts);
                BOOST_CHECK(sum[0].found ? (sum[0].c_in > 1.0) : (sum[0].pure_sum_rate > 0.0));
                BOOST_TEST_MESSAGE("Co60 2505.7 keV: found " << sum[0].found << ", c_in " << sum[0].c_in
                                   << ", pure-sum rate " << sum[0].pure_sum_rate);
            }
        }
    }
}
