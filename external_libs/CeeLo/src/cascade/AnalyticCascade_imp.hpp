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

// Template implementation of compute_cascade_analytic (see AnalyticCascade.h for
// the API contract and the generic-scalar-type requirements on T). Included at
// the bottom of AnalyticCascade.h — do not include directly.
//
// Everything probability-shaped (branching, joints, emission fractions, x-ray
// line weights, angular g) is double; everything efficiency-shaped is T so a
// dual-number T carries d(eps)/d(param) through to the summing factors. The
// non-template x-ray line tables (detail::k_lines / detail::l_lines) are defined
// in AnalyticCascade.cpp so this header stays free of the cross-section data
// dependency.
//
// Cost structure.  Almost everything the per-window loop needs depends only on
// the branch (AnalyticCascadeModel, built once per cascade set) or on the branch
// and the efficiencies (BranchEval, built once per call and shared by every
// window): the per-transition survival factors and their level-scheme DPs, the
// summing-out factor of each primary, and the coincident survival of each
// summing-in pair key (the ~25 vacancy x-ray LINES of one transition share one
// key).  Each of those is computed with exactly the operations, in exactly the
// order, the per-window form used, so results are bit-identical to it - only
// the redundant recomputation is gone.

#include "cascade/CascadeTypes.h"
#include "cascade/LevelDag.h"

#include <set>
#include <cmath>
#include <cassert>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <type_traits>
#include <unordered_map>
#include <initializer_list>

namespace ceelo {

namespace detail {

/// The plain value of a double or a ceres::Jet (for weights needing no
/// derivatives).
template <class T>
inline double scalar_part(const T& v) {
    if constexpr (std::is_arithmetic_v<T>) return static_cast<double>(v);
    else return v.a;
}

// EC leaves one vacancy; when the L-subshell is unresolved FullRealization
// samples it by occupancy (L1:L2:L3 = 2:2:4). Match that mixture.
inline constexpr double kLOcc[3] = {0.25, 0.25, 0.5};
inline constexpr double kAnnih511 = 510.998950;  // annihilation photon energy (keV)

/// Memoized efficiency lookups for one compute_cascade_analytic call.
/// Providers are pure in the energy, so a repeated query returns exactly what
/// the provider would.  A miss (has()==false) returns 0 and is appended to
/// `sink`: the miss log of whichever unit of work (a branch's survival factors,
/// one primary's summing-out factor, a window's own lookups, ...) is running.
/// Each window merges the logs of the units it uses, so it reports exactly the
/// energies the per-window engine queried for it.
template <class T>
struct EffCache {
    explicit EffCache(const EfficiencyProviderT<T>& prov) : p(prov) {}

    const EfficiencyProviderT<T>& p;
    std::vector<double>* sink = nullptr;

    struct Entry {
        signed char has = -1;
        bool have_tot = false;
        bool have_fep = false;
        T tot = T(0.0);
        T fep = T(0.0);
    };
    std::unordered_map<double, Entry> memo;

    /// Direction moments by energy, [0] any-deposit and [1] FEP; collinear where the
    /// provider knows no geometry.  Separate from `memo`: they are asked for only
    /// for correlated pairs, and never count as an efficiency miss.
    struct MomentsEntry {
        bool have[2] = {false, false};
        DirectionMoments m[2];
    };
    std::unordered_map<double, MomentsEntry> moments_memo;

    Entry& entry(double E) {
        Entry& e = memo[E];
        if (e.has < 0) e.has = p.has(E) ? 1 : 0;
        return e;
    }
    const DirectionMoments& moments(double E, bool fep_moments) {
        MomentsEntry& e = moments_memo[E];
        const int i = fep_moments ? 1 : 0;
        if (!e.have[i]) {
            if (!p.direction_moments(E, fep_moments, e.m[i]))
                e.m[i] = DirectionMoments::collinear();
            e.have[i] = true;
        }
        return e.m[i];
    }
    T tot(double E) {
        Entry& e = entry(E);
        if (!e.has) {
            if (sink) sink->push_back(E);
            return T(0.0);
        }
        if (!e.have_tot) { e.tot = p.total(E); e.have_tot = true; }
        return e.tot;
    }
    T fep(double E) {
        Entry& e = entry(E);
        if (!e.has) {
            if (sink) sink->push_back(E);
            return T(0.0);
        }
        if (!e.have_fep) { e.fep = p.fep(E); e.have_fep = true; }
        return e.fep;
    }
};

/// Points an EffCache's miss log at `log` for the life of this object.
template <class T>
struct MissScope {
    EffCache<T>& c;
    std::vector<double>* prev;
    MissScope(EffCache<T>& cache, std::vector<double>* log) : c(cache), prev(cache.sink) {
        c.sink = log;
    }
    ~MissScope() { c.sink = prev; }
    MissScope(const MissScope&) = delete;
    MissScope& operator=(const MissScope&) = delete;
};

inline void append_misses(std::vector<double>& to, const std::vector<double>& from) {
    to.insert(to.end(), from.begin(), from.end());
}

// ---- Weak-outcome probabilities ---------------------------------------------

inline std::vector<double> weak_unknown_start_weights(const DecayCascade& dc,
                                                      const LevelDag& dag) {
    std::vector<double> w(dag.n, 0.0), known(dag.n, 0.0);
    double unknown_mass = 0.0;
    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
        if (o.fed_level >= 0 && o.fed_level < dag.n)
            known[o.fed_level] += o.selected_mass;
        else
            unknown_mass += o.selected_mass;
    }
    if (!(unknown_mass > 0.0)) return w;
    double residual = 0.0;
    for (int l = 0; l < dag.n; ++l) {
        w[l] = std::max(0.0, dc.level_scheme.levels[l].feeding - known[l]);
        residual += w[l];
    }
    const double scale = residual > unknown_mass ? unknown_mass / residual : 1.0;
    for (double& x : w) x *= scale / unknown_mass;
    return w;
}

/// P(every transition in `subset` passes | weak outcome `o`), with the branch's
/// weak_unknown_start_weights() given for an outcome whose fed level is unknown.
inline double weak_outcome_reach_sw(const LevelDag& dag, const WeakOutcome& o,
                                    const std::vector<int>& subset,
                                    const std::vector<double>& w) {
    if (subset.empty()) return 1.0;
    if (o.fed_level >= 0 && o.fed_level < dag.n)
        return dag.subset_from_level(o.fed_level, subset);
    // dag.subset_from_level(l, subset) for each l, sorting the subset once.
    std::vector<int> sorted = subset;
    const bool ok = dag.sort_subset(sorted);
    double p = 0.0;
    for (int l = 0; l < dag.n; ++l)
        if (w[l] > 0.0) p += w[l] * (ok ? dag.sorted_subset_from_level(l, sorted) : 0.0);
    return p;
}

/// weak_subset_probability() with the branch's weak_unknown_start_weights() given.
inline double weak_subset_probability_sw(const DecayCascade& dc,
                                         const LevelDag& dag,
                                         const std::vector<int>& subset,
                                         const std::vector<double>& start_w,
                                         const WeakOutcomeKind* only_kind = nullptr,
                                         int ec_shell = 0) {
    if (!dag.valid) return 0.0;
    if (!dc.weak_outcome_law.usable())
        return dc.level_scheme.entry_probability * dag.n_subset_joint(subset);
    double p = 0.0;
    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
        if (only_kind && o.kind != *only_kind) continue;
        double shell = 1.0;
        if (ec_shell == 1) shell = o.ec_K;
        else if (ec_shell == 2) shell = o.ec_L;
        const double reach = weak_outcome_reach_sw(dag, o, subset, start_w);
        p += o.selected_mass * shell * reach;
    }
    return std::clamp(p, 0.0, 1.0);
}

inline double weak_subset_probability(const DecayCascade& dc,
                                      const LevelDag& dag,
                                      const std::vector<int>& subset,
                                      const WeakOutcomeKind* only_kind = nullptr,
                                      int ec_shell = 0) {
    if (!dag.valid) return 0.0;
    if (!dc.weak_outcome_law.usable())
        return dc.level_scheme.entry_probability * dag.n_subset_joint(subset);
    return weak_subset_probability_sw(dc, dag, subset,
                                      weak_unknown_start_weights(dc, dag),
                                      only_kind, ec_shell);
}

inline double weak_kind_mass(const DecayCascade& dc, WeakOutcomeKind kind) {
    double p = 0.0;
    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes)
        if (o.kind == kind) p += o.selected_mass;
    return std::clamp(p, 0.0, 1.0);
}

inline LegacyEcShellStarts legacy_ec_shell_starts(const DecayCascade& dc,
                                                   const LevelDag& dag) {
    LegacyEcShellStarts result;
    if (!dag.valid) return result;
    result.k.assign(static_cast<std::size_t>(dag.n), 0.0);
    result.l.assign(static_cast<std::size_t>(dag.n), 0.0);
    const double ep = std::clamp(dc.level_scheme.entry_probability, 0.0, 1.0);
    for (int level = 0; level < dag.n; ++level) {
        double start = ep * dag.feed[static_cast<std::size_t>(level)];
        if (level == 0) start += 1.0 - ep;
        const CascadeLevel& lv = dc.level_scheme.levels[
            static_cast<std::size_t>(level)];
        result.k[static_cast<std::size_t>(level)] = start * lv.feed_ecK;
        result.l[static_cast<std::size_t>(level)] = start * lv.feed_ecL;
        result.total_k += result.k[static_cast<std::size_t>(level)];
        result.total_l += result.l[static_cast<std::size_t>(level)];
    }
    return result;
}

inline int residual_transition_of(const DecayCascade& dc, int member) {
    for (int r = 0; r < static_cast<int>(dc.residual_transitions.size()); ++r)
        if (dc.residual_transitions[static_cast<std::size_t>(r)].gamma_member == member)
            return r;
    return -1;
}

/// Deposit probability of transition t's summed x-ray channels into ANY window
/// (the sum used inside the survival factor and EC factor). `is_ic` selects the
/// per-transition IC yields; caller supplies the K/L line tables.
template <class T>
T xray_deposit_sum(double vac_prob, const std::vector<XrayLine>& lines,
                   EffCache<T>& eff) {
    if (vac_prob <= 0.0) return T(0.0);
    T s(0.0);
    for (const XrayLine& ln : lines) s += ln.weight * eff.tot(ln.energy);
    return vac_prob * s;
}

// ---- The pairwise model of a branch with no accepted level scheme ----------
//
// A rejected branch knows only its coincidence links, its members' intensities and its vacancy
// sources (PreparedBranch::fallback_vac).  Each emission's summing-out, a summing-in pair's joint and
// that pair's coincident survival all derive from one conditional: P(e | c), the probability that
// emission e accompanies source c - a member (gamma, flat x-ray, 511) or a vacancy source.  A pair
// takes the smaller of its two directions (fallback_pair_joint), and a pair's partner the smaller of
// its two conditionals, so neither exceeds what either photon's own summing-out implies.

/// A rejected branch's source: a member (DecayCascade::members), or a vacancy (PreparedBranch::fallback_vac).
struct FallbackSrc {
    int member = -1;
    int fvac = -1;
};

inline FallbackSrc fallback_src_of(const Occ& o) { return {o.member, o.fvac}; }

/// cascade_linked_partner_prob(a, b) of rejected branch `pb`, from its resolved links: the listed value, else
/// 0 for two gammas (an unlinked gamma is an alternative de-excitation), else b's marginal.
inline double fallback_link(const PreparedBranch& pb, const int a, const int b) {
    const std::vector<std::pair<int, double>>& row = pb.fallback_links[static_cast<std::size_t>(a)];
    const auto it = std::lower_bound(row.begin(), row.end(), std::make_pair(b, -1.0));
    if (it != row.end() && it->first == b) return it->second;
    const DecayCascade& dc = *pb.dc;
    const CascadeMember& mb = dc.members[static_cast<std::size_t>(b)];
    if (dc.members[static_cast<std::size_t>(a)].type == CascadeParticleType::Gamma
        && mb.type == CascadeParticleType::Gamma)
        return 0.0;
    return std::clamp(mb.intensity, 0.0, 1.0);
}

/// The gamma whose transition source `c` of a rejected branch rides on: the gamma itself, or the gamma a
/// vacancy converts; -1 for any other source (a flat x-ray, a 511, a capture, an E0).
inline int fallback_anchor(const PreparedBranch& pb, const FallbackSrc& c) {
    const DecayCascade& dc = *pb.dc;
    const int n = static_cast<int>(dc.members.size());
    int g = -1;
    if (c.member >= 0) g = c.member;
    else if (c.fvac >= 0 && c.fvac < static_cast<int>(pb.fallback_vac.size()))
        g = pb.fallback_vac[static_cast<std::size_t>(c.fvac)].gamma_member;
    if (g < 0 || g >= n || dc.members[static_cast<std::size_t>(g)].type != CascadeParticleType::Gamma) return -1;
    return g;
}

/// P(member `m` emitted | source `c`) in a rejected branch: a member's own link to it, else m's link back
/// (cascade_linked_partner_prob); for a conversion vacancy, its gamma's (0 for that gamma, which converted
/// instead); for a source with no gamma (a capture, an E0), m's marginal.
inline double fallback_member_given(const PreparedBranch& pb, const FallbackSrc& c, const int m) {
    const DecayCascade& dc = *pb.dc;
    const int n = static_cast<int>(dc.members.size());
    if (m < 0 || m >= n || m == c.member) return 0.0;
    if (c.member >= 0) return (c.member < n) ? fallback_link(pb, c.member, m) : 0.0;
    if (c.fvac < 0 || c.fvac >= static_cast<int>(pb.fallback_vac.size())) return 0.0;
    const int g = pb.fallback_vac[static_cast<std::size_t>(c.fvac)].gamma_member;
    if (g == m) return 0.0;
    if (g >= 0 && g < n) return fallback_link(pb, g, m);
    return std::clamp(dc.members[static_cast<std::size_t>(m)].intensity, 0.0, 1.0);
}

/// The factor on vacancy source `s`'s shell probabilities (its marginals) given source `c` in a rejected
/// branch.  0 for c's own vacancy, a second capture, or a capture with a positron.  When both ride on gamma
/// transitions (fallback_anchor), s's transition occurs with c as often as its gamma does, and converts at
/// its usual rate - a transition's gamma-or-conversion outcome is its own - so P(s | c) = P(g_s | c) P(s) /
/// I(g_s): the factor is the link over g_s's intensity, 0 for the same transition or an unlinked one, and
/// capped where inconsistent data would have s's transition T_s occur more than once with c's T_c, or more
/// often than P(T_s) / P(T_c) allows (PreparedBranch::fallback_trans_prob).  The factor depends only on the two
/// transitions, so a gamma and its own vacancies condition alike.  Otherwise 1 - the vacancy at its marginal.
/// A capture also rules out the positron; callers take the two together (PreparedBranch::fallback_capture).
inline double fallback_vacancy_given(const PreparedBranch& pb, const FallbackSrc& c, const int s) {
    const DecayCascade& dc = *pb.dc;
    const int n = static_cast<int>(dc.members.size());
    const int nvac = static_cast<int>(pb.fallback_vac.size());
    if (s < 0 || s >= nvac || s == c.fvac) return 0.0;
    const PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<std::size_t>(s)];
    const bool c_member = (c.member >= 0) && (c.member < n);
    const PreparedBranch::FallbackVacancy* cv = (!c_member && c.fvac >= 0 && c.fvac < nvac)
        ? &pb.fallback_vac[static_cast<std::size_t>(c.fvac)] : nullptr;
    if (!c_member && !cv) return 0.0;
    if (v.is_ec) {
        if (cv && cv->is_ec) return 0.0;  // one capture, one vacancy
        if (c_member && dc.members[static_cast<std::size_t>(c.member)].type == CascadeParticleType::Annih511
            && dc.weak_outcome_law.usable())
            return 0.0;  // capture and positron emission are alternatives
    }
    const int gc = fallback_anchor(pb, c);
    const int gs = fallback_anchor(pb, {-1, s});
    if (gc < 0 || gs < 0) return 1.0;
    if (gc == gs) return 0.0;  // one transition converts at most once
    const double link = fallback_link(pb, gc, gs);
    if (!(link > 0.0)) return 0.0;
    const double i_gs = std::clamp(dc.members[static_cast<std::size_t>(gs)].intensity, 0.0, 1.0);
    double k = (i_gs > 0.0) ? (link / i_gs) : 1.0;
    // P(T_s | c) = k P(T_s) <= 1, and P(T_s and T_c) <= P(T_s).
    const double t_s = pb.fallback_trans_prob[static_cast<std::size_t>(gs)];
    const double t_c = pb.fallback_trans_prob[static_cast<std::size_t>(gc)];
    if (t_s > 0.0) k = std::min(k, 1.0 / t_s);
    if (t_c > 0.0) k = std::min(k, 1.0 / t_c);
    return k;
}

/// P(occurrence `o` of rejected branch `pb`) per firing: a member's intensity or a vacancy line's probability
/// (its factor), and for a 511 its photon count times P(positron) (without a weak law, all in its factor).
inline double fallback_marginal(const PreparedBranch& pb, const Occ& o) {
    if (o.is_annih && pb.dc->weak_outcome_law.usable()) return pb.fallback_positron * o.factor;
    return o.factor;
}

/// P(occurrence `y` | the source of occurrence `x`) in a rejected branch, on the scale of
/// fallback_marginal(y): the positron is independent of everything but a capture (no topology to say
/// otherwise), and is one per decay.
inline double fallback_occ_given(const PreparedBranch& pb, const Occ& x, const Occ& y) {
    const bool x_capture = (x.fvac >= 0) && pb.fallback_vac[static_cast<std::size_t>(x.fvac)].is_ec;
    if (y.is_annih)
        return (x.is_annih || (x_capture && pb.dc->weak_outcome_law.usable())) ? 0.0 : fallback_marginal(pb, y);
    if (y.fvac >= 0) return fallback_vacancy_given(pb, fallback_src_of(x), y.fvac) * y.factor;
    return fallback_member_given(pb, fallback_src_of(x), y.member);
}

/// Joint P(x and y) of two occurrences of rejected branch `pb`, per firing: the smaller of
/// P(x) P(y | x) and P(y) P(x | y).  Where the links run one way the two agree; where they disagree the
/// smaller keeps the pair within what either photon's summing-out implies (and within min(P(x), P(y))).
/// A gamma pair neither member links is 0: an alternative de-excitation, not a coincidence.
inline double fallback_pair_joint(const PreparedBranch& pb, const Occ& x, const Occ& y) {
    if (x.src == y.src || (x.is_annih && y.is_annih)) return 0.0;
    const double xy = fallback_marginal(pb, x) * fallback_occ_given(pb, x, y);
    const double yx = fallback_marginal(pb, y) * fallback_occ_given(pb, y, x);
    return std::max(0.0, std::min(xy, yx));
}

/// Shell `a` (0 = K, 1-3 = L1-L3) of a rejected branch's vacancies: its lines, and a vacancy's probability of it.
inline const std::vector<XrayLine>& fallback_shell_lines(const PreparedBranch& pb, const int a) {
    return (a > 0) ? pb.ll[a - 1] : pb.kl;
}
inline double fallback_shell_prob(const PreparedBranch::FallbackVacancy& v, const int a) {
    return (a > 0) ? v.pL[a - 1] : v.pK;
}

/// Visits the members (`member(m)`, never a 511) and non-capture vacancies (`vacancy(s)`) of rejected branch
/// `pb` that may accompany a source.  Given `row`, the links of a gamma the source rides on (fallback_anchor),
/// only the gammas it lists and their conversions - any other gamma's conditional is 0 - and the members and
/// vacancies on no gamma; without, all of them.  The capture is the caller's, with the positron.
template <class Member, class Vacancy>
inline void fallback_visit_partners(const PreparedBranch& pb, const std::vector<std::pair<int, double>>* row,
                                    Member&& member, Vacancy&& vacancy) {
    const DecayCascade& dc = *pb.dc;
    if (row) {
        for (const std::pair<int, double>& e : *row) {
            if (dc.members[static_cast<std::size_t>(e.first)].type != CascadeParticleType::Gamma) continue;
            member(e.first);
            for (const int s : pb.fallback_vac_of[static_cast<std::size_t>(e.first)]) vacancy(s);
        }
        for (const int m : pb.fallback_free_members) member(m);
        for (const int s : pb.fallback_free_vacs) vacancy(s);
    } else {
        for (int m = 0; m < static_cast<int>(dc.members.size()); ++m)
            if (dc.members[static_cast<std::size_t>(m)].type != CascadeParticleType::Annih511) member(m);
        for (int s = 0; s < static_cast<int>(pb.fallback_vac.size()); ++s)
            if (!pb.fallback_vac[static_cast<std::size_t>(s)].is_ec) vacancy(s);
    }
}

/// The links of the gamma rejected-branch source `c` rides on (fallback_anchor), or null if none.
inline const std::vector<std::pair<int, double>>* fallback_anchor_row(const PreparedBranch& pb,
                                                                      const FallbackSrc& c) {
    const int g = fallback_anchor(pb, c);
    return (g >= 0) ? &pb.fallback_links[static_cast<std::size_t>(g)] : nullptr;
}

// ---- Per-branch preparation (efficiency independent) -----------------------

inline PreparedBranch::PreparedBranch(const DecayCascade& c)
    : dc(&c), dag(c.level_scheme),
      Z(c.daughter_Z ? c.daughter_Z : c.level_scheme.daughter_Z) {
    kl = k_lines(Z);
    for (int s = 0; s < 3; ++s) ll[s] = l_lines(Z, s);
    start_w = weak_unknown_start_weights(c, dag);
    if (!c.weak_outcome_law.usable()) legacy_ec = legacy_ec_shell_starts(c, dag);

    member_residual.resize(c.members.size());
    for (int m = 0; m < static_cast<int>(c.members.size()); ++m)
        member_residual[static_cast<std::size_t>(m)] = residual_transition_of(c, m);

    // Unified emission-occurrence list for summing-in.
    const int nts = dag.valid ? (int)dag.ts.size() : 0;
    const int ec_src = nts;  // shared EC exclusivity key (one capture/decay)
    if (dag.valid) {
        for (int i = 0; i < nts; ++i) {
            const LevelDag::Tr& tr = dag.ts[i];
            if (tr.p_gamma > 0.0 && tr.gamma_member >= 0
                && static_cast<std::size_t>(tr.gamma_member) < c.members.size())
                occ.push_back({i, c.members[tr.gamma_member].energy_keV,
                               tr.p_gamma, i, false, false, false,
                               tr.gamma_member});
            if (tr.p_icK > 0.0)
                for (const XrayLine& ln : kl)
                    occ.push_back({i, ln.energy, tr.p_icK * ln.weight, i,
                                   false, false, false, -1});
            for (int s = 0; s < 3; ++s)
                if (tr.p_icL[s] > 0.0)
                    for (const XrayLine& ln : ll[s])
                        occ.push_back({i, ln.energy, tr.p_icL[s] * ln.weight,
                                       i, false, false, false, -1});
        }
        // EC-feed vacancies (upstream of the whole cascade). Represented
        // once per branch; the joint uses up_reach_ec against the partner.
        double ecK_tot = 0.0, ecL_tot = 0.0;
        if (c.weak_outcome_law.usable()) {
            const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
            ecK_tot = weak_subset_probability_sw(c, dag, {}, start_w, &ec, 1);
            ecL_tot = weak_subset_probability_sw(c, dag, {}, start_w, &ec, 2);
        } else {
            ecK_tot = legacy_ec.total_k;
            ecL_tot = legacy_ec.total_l;
        }
        if (ecK_tot > 0.0)
            for (const XrayLine& ln : kl)
                occ.push_back({-1, ln.energy, ln.weight, ec_src, true, false,
                               false, -1});
        if (ecL_tot > 0.0)
            for (int s = 0; s < 3; ++s)
                for (const XrayLine& ln : ll[s])
                    occ.push_back({-1, ln.energy, kLOcc[s] * ln.weight, ec_src,
                                   true, true, false, -1});
    }
    // Categorical unmatched transitions coexist independently with the
    // matched graph. Their occurrence factors are already absolute per
    // branch firing (including the transition occurrence probability).
    // (A rejected branch's members are its occurrences, below.)
    for (int rix = 0;
         dag.valid && rix < static_cast<int>(c.residual_transitions.size()); ++rix) {
        const ResidualTransition& r = c.residual_transitions[
            static_cast<std::size_t>(rix)];
        const int src = nts + 1 + rix;
        if (r.p_gamma > 0.0 && r.gamma_member >= 0
            && static_cast<std::size_t>(r.gamma_member) < c.members.size())
            occ.push_back({-1,
                c.members[static_cast<std::size_t>(r.gamma_member)].energy_keV,
                r.p_gamma, src, false, false, false, r.gamma_member, rix});
        if (r.p_icK > 0.0)
            for (const XrayLine& ln : kl)
                occ.push_back({-1, ln.energy, r.p_icK * ln.weight, src,
                               false, false, false, -1, rix});
        const double pL[3] = {r.p_icL1, r.p_icL2, r.p_icL3};
        for (int s = 0; s < 3; ++s)
            if (pL[s] > 0.0)
                for (const XrayLine& ln : ll[s])
                    occ.push_back({-1, ln.energy, pL[s] * ln.weight, src,
                                   false, false, false, -1, rix});
    }
    // Annihilation 511 members (independent of the gamma path).
    for (int m = 0; m < (int)c.members.size(); ++m) {
        if (c.members[m].type != CascadeParticleType::Annih511) continue;
        occ.push_back({-1, c.members[m].energy_keV,
                       2.0 * (c.weak_outcome_law.usable() ? 1.0
                              : c.members[m].intensity),
                       nts + 1 + static_cast<int>(c.residual_transitions.size()) + m,
                       false, false, true, m});
    }

    // A rejected branch's vacancies: the capture (its shell masses from the weak-outcome law) and
    // each conversion source, absolute per branch firing.  A conversion group's shell
    // probabilities are conditional on its gamma not being emitted (a memberless E0's are not).
    if (!dag.valid) {
        auto gate = [&c](int member) -> double {
            if (member < 0 || static_cast<std::size_t>(member) >= c.members.size()) return 1.0;
            return std::max(0.0, 1.0 - std::clamp(c.members[static_cast<std::size_t>(member)].intensity, 0.0, 1.0));
        };
        FallbackVacancy ec;
        ec.is_ec = true;
        for (const WeakOutcome& o : c.weak_outcome_law.outcomes) {
            if (o.kind != WeakOutcomeKind::ElectronCapture) continue;
            ec.pK += o.selected_mass * o.ec_K;
            for (int s = 0; s < 3; ++s) ec.pL[s] += o.selected_mass * o.ec_L * kLOcc[s];
        }
        if (ec.pK > 0.0 || ec.pL[0] > 0.0) {
            fallback_capture = static_cast<int>(fallback_vac.size());
            fallback_vac.push_back(ec);
        }
        for (const VacancyGroup& g : c.vacancy_groups) {
            const bool ic = (g.kind == VacancyGroupKind::InternalConversion);
            const double w = ic ? gate(g.gamma_member) : 1.0;
            FallbackVacancy v;
            v.gamma_member = ic ? g.gamma_member : -1;
            v.pK = w * g.p_K;
            v.pL[0] = w * g.p_L1;
            v.pL[1] = w * g.p_L2;
            v.pL[2] = w * g.p_L3;
            if (v.pK > 0.0 || v.pL[0] > 0.0 || v.pL[1] > 0.0 || v.pL[2] > 0.0) fallback_vac.push_back(v);
        }
        for (const KVacancySource& k : c.k_vacancies) {
            FallbackVacancy v;
            v.gamma_member = k.gamma_member;
            const double p = k.prob * gate(k.gamma_member);
            if (!k.is_L) v.pK = p;
            else if (k.l_subshell >= 0 && k.l_subshell < 3) v.pL[k.l_subshell] = p;
            else for (int s = 0; s < 3; ++s) v.pL[s] = p * kLOcc[s];
            if (p > 0.0) fallback_vac.push_back(v);
        }

        const bool has_511 = std::any_of(c.members.begin(), c.members.end(), [](const CascadeMember& m) {
            return m.type == CascadeParticleType::Annih511;
        });
        if (has_511 && c.weak_outcome_law.usable())
            fallback_positron = weak_kind_mass(c, WeakOutcomeKind::Positron);

        // The links, resolved per member (each listed on one or both of its two members), and which
        // emissions a gamma's conditional can leave nonzero (fallback_pair_survival's candidates).
        const std::size_t nmem = c.members.size();
        fallback_links.resize(nmem);
        for (std::size_t a = 0; a < nmem; ++a)
            for (const CoincidenceLink& lk : c.members[a].coincident)
                if (lk.partner < nmem && lk.partner != a) {
                    fallback_links[a].push_back({static_cast<int>(lk.partner), 0.0});
                    fallback_links[lk.partner].push_back({static_cast<int>(a), 0.0});
                }
        for (std::size_t a = 0; a < nmem; ++a) {
            std::vector<std::pair<int, double>>& row = fallback_links[a];
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
            for (std::pair<int, double>& e : row)
                e.second = cascade_linked_partner_prob(c, a, static_cast<std::size_t>(e.first));
        }
        fallback_vac_of.resize(nmem);
        for (int s = 0; s < static_cast<int>(fallback_vac.size()); ++s) {
            const FallbackVacancy& v = fallback_vac[static_cast<std::size_t>(s)];
            const bool of_gamma = (v.gamma_member >= 0) && (static_cast<std::size_t>(v.gamma_member) < nmem)
                && (c.members[static_cast<std::size_t>(v.gamma_member)].type == CascadeParticleType::Gamma);
            if (of_gamma) fallback_vac_of[static_cast<std::size_t>(v.gamma_member)].push_back(s);
            else if (!v.is_ec) fallback_free_vacs.push_back(s);
        }
        fallback_trans_prob.assign(nmem, 0.0);
        for (std::size_t m = 0; m < nmem; ++m) {
            if (c.members[m].type != CascadeParticleType::Gamma) continue;
            double t = std::clamp(c.members[m].intensity, 0.0, 1.0);
            for (const int s : fallback_vac_of[m]) {
                const FallbackVacancy& v = fallback_vac[static_cast<std::size_t>(s)];
                t += v.pK + v.pL[0] + v.pL[1] + v.pL[2];
            }
            fallback_trans_prob[m] = t;
        }
        for (int m = 0; m < static_cast<int>(nmem); ++m) {
            const CascadeParticleType t = c.members[static_cast<std::size_t>(m)].type;
            if (t != CascadeParticleType::Gamma && t != CascadeParticleType::Annih511)
                fallback_free_members.push_back(m);
        }

        // Summing-in occurrences of the pairwise model (fallback_pair_joint): each gamma or flat x-ray
        // member at its intensity, and each vacancy source's lines at their absolute probability, one
        // exclusivity key per source.  The 511s are already in, as for every branch.
        const int base = nts + 1 + static_cast<int>(c.residual_transitions.size());
        for (int m = 0; m < static_cast<int>(c.members.size()); ++m) {
            const CascadeMember& mem = c.members[static_cast<std::size_t>(m)];
            const double p = std::clamp(mem.intensity, 0.0, 1.0);
            if (mem.type != CascadeParticleType::Annih511 && p > 0.0)
                occ.push_back({-1, mem.energy_keV, p, base + m, false, false, false, m});
        }
        for (int s = 0; s < static_cast<int>(fallback_vac.size()); ++s) {
            const FallbackVacancy& v = fallback_vac[static_cast<std::size_t>(s)];
            const int src = base + static_cast<int>(c.members.size()) + s;
            auto add_lines = [&](const std::vector<XrayLine>& lines, double p_vac, bool isL) {
                if (!(p_vac > 0.0)) return;
                for (const XrayLine& ln : lines)
                    occ.push_back({-1, ln.energy, p_vac * ln.weight, src, v.is_ec, isL, false, -1, -1, s});
            };
            add_lines(kl, v.pK, false);
            for (int x = 0; x < 3; ++x) add_lines(ll[x], v.pL[x], true);
        }

        // The vacancy pairs that can coincide: a source on a gamma's transition with those of the gammas
        // linked to it and with each source not on a gamma's; such a source with every other.
        fallback_vac_src = base + static_cast<int>(nmem);
        const int nvac = static_cast<int>(fallback_vac.size());
        std::vector<int> unanchored;
        for (int s = 0; s < nvac; ++s)
            if (fallback_anchor(*this, {-1, s}) < 0) unanchored.push_back(s);
        auto add_vv = [&](const int sx, const int sy) {
            if (sy <= sx) return;
            const double cxy = std::min(fallback_vacancy_given(*this, {-1, sx}, sy),
                                        fallback_vacancy_given(*this, {-1, sy}, sx));
            if (cxy > 0.0) fallback_vv_pairs.push_back({sx, sy, cxy});
        };
        for (int sx = 0; sx < nvac; ++sx) {
            const int g = fallback_anchor(*this, {-1, sx});
            if (g < 0) {
                for (int sy = sx + 1; sy < nvac; ++sy) add_vv(sx, sy);
                continue;
            }
            for (const std::pair<int, double>& e : fallback_links[static_cast<std::size_t>(g)])
                for (const int sy : fallback_vac_of[static_cast<std::size_t>(e.first)]) add_vv(sx, sy);
            for (const int sy : unanchored) add_vv(sx, sy);
        }
        for (const FallbackVacancyPair& q : fallback_vv_pairs) {
            const FallbackVacancy& vx = fallback_vac[static_cast<std::size_t>(q.sx)];
            const FallbackVacancy& vy = fallback_vac[static_cast<std::size_t>(q.sy)];
            for (int a = 0; a < 4; ++a)
                for (int b = 0; b < 4; ++b)
                    fallback_vv[a][b] += q.c * (fallback_shell_prob(vx, a) * fallback_shell_prob(vy, b)
                                                + fallback_shell_prob(vy, a) * fallback_shell_prob(vx, b));
        }
    }//if (!dag.valid)

    // Sorted by energy, so each window can sweep its partner range.
    ord.resize(occ.size());
    for (int i = 0; i < (int)occ.size(); ++i) ord[i] = i;
    std::sort(ord.begin(), ord.end(),
              [this](int p, int q) { return occ[p].energy < occ[q].energy; });
    es.resize(ord.size());
    for (int k = 0; k < (int)ord.size(); ++k) es[k] = occ[ord[k]].energy;
    if (!dag.valid)
        for (std::size_t k = 0; k < ord.size(); ++k) {
            const bool vac = (occ[static_cast<std::size_t>(ord[k])].fvac >= 0);
            (vac ? fallback_ord_v : fallback_ord_nv).push_back(ord[k]);
            (vac ? fallback_es_v : fallback_es_nv).push_back(es[k]);
        }
}

// ---- Per-call, per-branch efficiency-dependent state -----------------------

template <class T>
struct BranchEval {
    // Summing-OUT state (see cout_state in compute_cascade_analytic).
    bool cout_ready = false;
    std::vector<T> f_t, f_EC, Dw, Uw;
    bool uw_ready = false;
    T depK = T(0.0), depLmix = T(0.0);
    std::vector<double> cout_miss;
    std::vector<T> res_cout;                       ///< per residual: 1 - deposit
    std::vector<std::vector<double>> res_cout_miss;

    // Summing-out factor per primary member (memo).
    std::vector<signed char> cout_done;
    std::vector<T> cout_val;
    std::vector<std::vector<double>> cout_val_miss;

    // Summing-IN state.
    bool in_ready = false;
    T sumK = T(0.0), sumL[3] = {T(0.0), T(0.0), T(0.0)}, sumLmix = T(0.0), et511 = T(0.0);
    std::vector<double> in_miss;
    bool pair_ft_ready = false;
    std::vector<T> pair_f_t;
    std::vector<double> pair_f_t_miss;
    std::vector<T> res_pair;                       ///< per residual: 1 - deposit
    std::vector<std::vector<double>> res_pair_miss;
    bool pair_down_ready = false;
    std::vector<T> pair_down;

    struct Surv { T value; std::vector<double> miss; };
    std::unordered_map<std::uint64_t, Surv> surv_memo;      ///< pair survival by key
    std::unordered_map<std::uint64_t, double> wsp_memo;     ///< weak_subset_probability

    // Summing-out of each PreparedBranch::fallback_vac source (memo).
    std::vector<signed char> fvac_done;
    std::vector<T> fvac_cout;
    std::vector<std::vector<double>> fvac_miss;

    // PreparedBranch::fallback_vv with each source pair's coincident survival (memo), and its lookups' misses.
    bool fvv_done = false;
    T fvv[4][4];
    std::vector<double> fvv_miss;
};

/// Memo key for a summing-in pair's coincident survival: everything
/// pair_coincident_survival reads from the two occurrences.  Returns false if a
/// field does not fit (the caller then computes without the memo).
inline bool pair_survival_key(const Occ& x, const Occ& y, std::uint64_t& key) {
    const std::uint64_t tx = static_cast<std::uint64_t>(x.trans + 1);
    const std::uint64_t ty = static_cast<std::uint64_t>(y.trans + 1);
    const std::uint64_t rx = static_cast<std::uint64_t>(x.residual + 1);
    const std::uint64_t ry = static_cast<std::uint64_t>(y.residual + 1);
    if (x.trans < -1 || y.trans < -1 || x.residual < -1 || y.residual < -1
        || tx >= (1u << 16) || ty >= (1u << 16) || rx >= (1u << 12) || ry >= (1u << 12))
        return false;
    const std::uint64_t flags = (x.is_ec ? 1u : 0u) | (x.ec_isL ? 2u : 0u)
                              | (x.is_annih ? 4u : 0u) | (y.is_ec ? 8u : 0u)
                              | (y.ec_isL ? 16u : 0u) | (y.is_annih ? 32u : 0u);
    key = tx | (ty << 16) | (rx << 32) | (ry << 44) | (flags << 56);
    return true;
}

/// The same for a pair of a rejected branch, whose occurrences carry no transition or residual: its
/// survival depends only on the pair's two sources, each named by its exclusivity key (order free).
inline bool fallback_pair_survival_key(const Occ& x, const Occ& y, std::uint64_t& key) {
    if (x.src < 0 || y.src < 0 || x.src >= (1 << 28) || y.src >= (1 << 28)) return false;
    const std::uint64_t lo = static_cast<std::uint64_t>(std::min(x.src, y.src));
    const std::uint64_t hi = static_cast<std::uint64_t>(std::max(x.src, y.src));
    key = lo | (hi << 28);
    return true;
}

/// Memo key for weak_subset_probability(subset (<= 3 entries), kind, shell).
inline bool wsp_key(std::initializer_list<int> subset, const WeakOutcomeKind* kind,
                    int shell, std::uint64_t& key) {
    if (subset.size() > 3 || shell < 0 || shell > 2) return false;
    key = 0;
    std::size_t i = 0;
    for (const int t : subset) {
        if (t < 0 || t >= 0xFFFF) return false;
        key |= static_cast<std::uint64_t>(t + 1) << (16 * i++);
    }
    const std::uint64_t k = kind ? static_cast<std::uint64_t>(*kind) + 1 : 0;
    if (k >= 16) return false;
    key |= (k << 48) | (static_cast<std::uint64_t>(shell) << 52);
    return true;
}

/// Unnormalised joint P_B(x ∧ y) that occurrences `x` and `y` of branch `pb` are
/// both emitted in one decay of the branch: 0 when they are mutually exclusive
/// (same transition or vacancy, one positron's two 511s, one capture's vacancy).
/// Conditional on the branch firing; multiply by DecayCascade::branch_weight for
/// a per-parent-decay probability.  `wsp(subset, kind = nullptr, shell = 0)` is
/// the branch's weak_subset_probability (AnalyticCascadeModel's, or a caller's
/// memo of it).  The summing-in pair enumeration of compute_cascade_analytic and
/// coincidence_sum_pairs() both use this, so they cannot drift apart.
template <class Wsp>
double occurrence_pair_joint(const PreparedBranch& pb, const Occ& x, const Occ& y,
                             Wsp&& wsp) {
    const DecayCascade& dc = *pb.dc;
    const LevelDag& dag = pb.dag;
    const LegacyEcShellStarts& legacy_ec = pb.legacy_ec;
    if (x.src == y.src) return 0.0;  // same transition / same vacancy
    if (!dag.valid) return fallback_pair_joint(pb, x, y);
    // annih vs annih: two 511s of one positron are one physical event
    // (handled specially below); different-member 511s are rare -> skip.
    if (x.is_annih && y.is_annih) return 0.0;
    if (x.is_ec && y.is_ec) return 0.0;  // one capture => one vacancy
    auto ecmarg = [&](bool isL) {
        if (dc.weak_outcome_law.usable()) {
            const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
            return wsp({}, &ec, isL ? 2 : 1);
        }
        return isL ? legacy_ec.total_l : legacy_ec.total_k;
    };
    // Residual transition outcomes are independent of the matched
    // topology and weak mode. Their factors are absolute, whereas
    // DAG gamma/IC factors remain conditional on reaching `trans`.
    if (x.residual >= 0 || y.residual >= 0) {
        const Occ& r = x.residual >= 0 ? x : y;
        const Occ& o = x.residual >= 0 ? y : x;
        if (o.residual >= 0)
            return r.factor * o.factor;
        if (o.trans >= 0)
            return wsp({o.trans})
                 * r.factor * o.factor;
        if (o.is_ec)
            return ecmarg(o.ec_isL) * r.factor * o.factor;
        if (o.is_annih) {
            const double pm = dc.weak_outcome_law.usable()
                ? detail::weak_kind_mass(dc, WeakOutcomeKind::Positron)
                : 1.0;  // legacy annihilation intensity is in factor
            return pm * r.factor * o.factor;
        }
        return 0.0;
    }
    // Order so `a` is the transition-attached one when possible.
    const Occ& t = (x.trans >= 0) ? x : y;
    const Occ& o = (x.trans >= 0) ? y : x;
    if (t.trans < 0) {
        // neither is a real transition: (ec/annih) x (ec/annih)
        if ((x.is_ec && y.is_annih) || (x.is_annih && y.is_ec)) {
            if (dc.weak_outcome_law.usable()) return 0.0;
            return ecmarg(x.is_ec ? x.ec_isL : y.ec_isL) * x.factor * y.factor;
        }
        return 0.0;
    }
    if (o.trans >= 0)            // gamma/IC × gamma/IC
        return wsp({t.trans, o.trans}) * t.factor * o.factor;
    if (o.is_ec) {               // gamma/IC × EC-feed vacancy
        if (dc.weak_outcome_law.usable()) {
            const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
            return wsp({t.trans}, &ec, o.ec_isL ? 2 : 1) *
                   t.factor * o.factor;
        }
        return dc.level_scheme.entry_probability *
               dag.up_reach_ec(t.trans, dc.level_scheme, o.ec_isL) *
               t.factor * o.factor;
    }
    // gamma/IC × annih-511: exact beta+ mode joint when available.
    if (dc.weak_outcome_law.usable()) {
        const WeakOutcomeKind pos = WeakOutcomeKind::Positron;
        return wsp({t.trans}, &pos) * t.factor * o.factor;
    }
    return dc.level_scheme.entry_probability * dag.pass(t.trans) *
           t.factor * o.factor;
}

/// Angular a2/a4 of the coincidence link between members `ma` and `mb` of `dc`
/// (searched in both directions); {0,0} if there is no correlated link.
inline std::pair<double, double> member_link_a2a4(const DecayCascade& dc, int ma, int mb) {
    auto scan = [&](int from, int to) -> std::pair<double, double> {
        if (from < 0 || from >= static_cast<int>(dc.members.size()))
            return {0.0, 0.0};
        for (const CoincidenceLink& lk : dc.members[static_cast<std::size_t>(from)].coincident)
            if (lk.partner == to && lk.has_correlation) return {lk.a2, lk.a4};
        return {0.0, 0.0};
    };
    std::pair<double, double> r = scan(ma, mb);
    if (r.first == 0.0 && r.second == 0.0) r = scan(mb, ma);
    return r;
}

}  // namespace detail

// ===================== AnalyticCascadeModel ================================

inline AnalyticCascadeModel::AnalyticCascadeModel(
    const std::vector<DecayCascade>& cascades)
    : cascades_(&cascades) {
    prepare();
}

inline AnalyticCascadeModel::AnalyticCascadeModel(std::vector<DecayCascade>&& cascades)
    : owned_(std::make_shared<const std::vector<DecayCascade>>(std::move(cascades))) {
    cascades_ = owned_.get();
    prepare();
}

inline AnalyticCascadeModel::AnalyticCascadeModel(
    std::shared_ptr<const std::vector<DecayCascade>> cascades)
    : owned_(std::move(cascades)) {
    if (!owned_) throw std::invalid_argument("AnalyticCascadeModel: null cascades");
    cascades_ = owned_.get();
    prepare();
}

inline void AnalyticCascadeModel::prepare() {
    validate_cascade_member_references(*cascades_, "compute_cascade_analytic");
    branches_.reserve(cascades_->size());
    for (const DecayCascade& dc : *cascades_) branches_.emplace_back(dc);
    memo_ = std::make_shared<SharedMemo>(branches_.size());
}

inline double AnalyticCascadeModel::weak_subset_probability(
    int b, std::initializer_list<int> subset, const WeakOutcomeKind* kind,
    int shell) const {
    assert(b >= 0 && static_cast<std::size_t>(b) < branches_.size());
    const detail::PreparedBranch& pb = branches_[static_cast<std::size_t>(b)];
    std::uint64_t key = 0;
    if (!detail::wsp_key(subset, kind, shell, key))
        return detail::weak_subset_probability_sw(*pb.dc, pb.dag, std::vector<int>(subset),
                                                  pb.start_w, kind, shell);
    std::unordered_map<std::uint64_t, double>& memo = memo_->wsp[static_cast<std::size_t>(b)];
    std::mutex& mutex = memo_->mutex[static_cast<std::size_t>(b)];
    {
        std::lock_guard<std::mutex> lock(mutex);
        const auto pos = memo.find(key);
        if (pos != memo.end()) return pos->second;
    }
    const double v = detail::weak_subset_probability_sw(*pb.dc, pb.dag, std::vector<int>(subset),
                                                        pb.start_w, kind, shell);
    std::lock_guard<std::mutex> lock(mutex);
    memo.emplace(key, v);
    return v;
}

// ===================== compute_cascade_analytic ==========================

template <class T>
std::vector<AnalyticPeakResultT<T>> compute_cascade_analytic(
    const std::vector<DecayCascade>& cascades,
    const std::vector<PeakWindow>& peaks,
    const EfficiencyProviderT<T>& provider,
    const AnalyticCascadeOptions& options) {
    const AnalyticCascadeModel model(cascades);
    return compute_cascade_analytic(model, peaks, provider, options);
}


template <class T>
std::vector<AnalyticPeakResultT<T>> compute_cascade_analytic(
    const AnalyticCascadeModel& model,
    const std::vector<PeakWindow>& peaks,
    const EfficiencyProviderT<T>& provider,
    const AnalyticCascadeOptions& options) {

    using detail::XrayLine;
    using detail::Occ;
    using detail::kLOcc;
    using detail::kAnnih511;
    using detail::append_misses;
    using MissScope = detail::MissScope<T>;

    const std::vector<detail::PreparedBranch>& branches = model.branches();

    const bool angular = options.apply_angular_correlation;

    detail::EffCache<T> eff(provider);
    std::vector<detail::BranchEval<T>> bev(branches.size());

    // The current window's miss log (merged into its unmatched_energies).
    std::vector<double> window_miss;

    // Angular a2/a4 for the coincidence link member_a -> member_b within branch b
    // (searched both directions); {0,0} if no correlated link.
    auto link_a2a4 = [&](int b, int ma, int mb) -> std::pair<double, double> {
        return detail::member_link_a2a4(*branches[b].dc, ma, mb);
    };

    // The finite-solid-angle angular-correlation factor of members ma (energy ea) and mb (eb)
    // of branch b, each photon's direction weighted by FEP detection (fep_x true) or by any
    // deposit; 1 for an uncorrelated pair or with the option off.  See AngularCorrelation.h.
    auto pair_angular_g = [&](int b, int ma, double ea, bool fep_a,
                              int mb, double eb, bool fep_b) -> double {
        if (!angular || ma < 0 || mb < 0) return 1.0;
        const std::pair<double, double> a = link_a2a4(b, ma, mb);
        if (a.first == 0.0 && a.second == 0.0) return 1.0;
        return angular_correlation_factor(a.first, a.second, eff.moments(ea, fep_a),
                                          eff.moments(eb, fep_b));
    };

    // Memoized weak_subset_probability for branch b: a lock-free memo for this call, backed by
    //  the model's own (shared, cross-evaluation) memo.
    auto wsp = [&](int b, std::initializer_list<int> subset,
                   const WeakOutcomeKind* kind = nullptr, int shell = 0) -> double {
        std::uint64_t key = 0;
        if (!detail::wsp_key(subset, kind, shell, key))
            return model.weak_subset_probability(b, subset, kind, shell);
        std::unordered_map<std::uint64_t, double>& memo = bev[b].wsp_memo;
        const auto pos = memo.find(key);
        if (pos != memo.end()) return pos->second;
        const double v = model.weak_subset_probability(b, subset, kind, shell);
        memo.emplace(key, v);
        return v;
    };

    // P(the electron capture leaves a K - or, with isL, an L - vacancy) per firing of branch b.
    auto ec_shell_marginal = [&](int b, bool isL) -> double {
        if (branches[b].dc->weak_outcome_law.usable()) {
            const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
            return wsp(b, {}, &ec, isL ? 2 : 1);
        }
        return isL ? branches[b].legacy_ec.total_l : branches[b].legacy_ec.total_k;
    };

    // ---------------- Summing-OUT building blocks ----------------
    // Per-transition survival factors f_t[i] = P(transition i contributes no
    // deposit), per-level EC survival f_EC[l], and their DPs: depend only on
    // the branch and the efficiencies.
    auto cout_state = [&](int b) {
        detail::BranchEval<T>& be = bev[b];
        if (be.cout_ready) return;
        be.cout_ready = true;
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const LevelDag& dag = pb.dag;
        if (!dag.valid) return;
        const std::vector<XrayLine>& kl = pb.kl;
        const std::vector<XrayLine>* ll = pb.ll;

        MissScope scope(eff, &be.cout_miss);
        const int nts = (int)dag.ts.size();
        be.f_t.assign(nts, T(1.0));
        for (int i = 0; i < nts; ++i) {
            const LevelDag::Tr& tr = dag.ts[i];
            // gamma_member is -1 for an E0 transition, which has no photon
            // member; only its conversion x-rays can deposit. Skip the
            // efficiency lookup entirely rather than calling it at 0 keV --
            // a provider records every miss, so a 0.0 would show up in
            // AnalyticPeakResult::unmatched_energies and read as an
            // incomplete provider.
            const bool has_photon = tr.gamma_member >= 0
                && static_cast<std::size_t>(tr.gamma_member)
                       < dc.members.size();
            // Summing-OUT: the coincident gamma only needs ANY deposit.  Its
            // angular correlation with the primary depends on the primary, so
            // these factors are isotropic and compute_cout scales the
            // correlated partners' gamma deposits per primary.
            T dep = has_photon
                ? tr.p_gamma * eff.tot(dc.members[tr.gamma_member].energy_keV)
                : T(0.0);
            dep += detail::xray_deposit_sum(tr.p_icK, kl, eff);
            for (int s = 0; s < 3; ++s)
                dep += detail::xray_deposit_sum(tr.p_icL[s], ll[s], eff);
            be.f_t[i] = 1.0 - dep;
        }
        be.f_EC.assign(dag.n, T(1.0));
        T depK(0.0), depLmix(0.0);
        for (const XrayLine& ln : kl) depK += ln.weight * eff.tot(ln.energy);
        for (int s = 0; s < 3; ++s) {
            T sL(0.0);
            for (const XrayLine& ln : ll[s])
                sL += ln.weight * eff.tot(ln.energy);
            depLmix += kLOcc[s] * sL;
        }
        for (int l = 0; l < dag.n; ++l) {
            const CascadeLevel& lv = dc.level_scheme.levels[l];
            T dep = detail::xray_deposit_sum(lv.feed_ecK, kl, eff);
            for (int s = 0; s < 3; ++s) {
                T sL(0.0);
                for (const XrayLine& ln : ll[s]) sL += ln.weight * eff.tot(ln.energy);
                dep += lv.feed_ecL * kLOcc[s] * sL;
            }
            be.f_EC[l] = 1.0 - dep;
        }
        be.depK = depK;
        be.depLmix = depLmix;
        be.Dw = dag.survival_down(be.f_t);

        // Unmatched transitions are independent categorical residuals; each
        // contributes its absolute gamma/x-ray deposit survival.
        const std::size_t nres = dc.residual_transitions.size();
        be.res_cout.assign(nres, T(1.0));
        be.res_cout_miss.assign(nres, {});
        for (std::size_t rix = 0; rix < nres; ++rix) {
            MissScope rscope(eff, &be.res_cout_miss[rix]);
            const ResidualTransition& r = dc.residual_transitions[rix];
            T dep = (r.gamma_member >= 0
                     && static_cast<std::size_t>(r.gamma_member)
                            < dc.members.size())
                ? r.p_gamma * eff.tot(
                      dc.members[static_cast<std::size_t>(r.gamma_member)].energy_keV)
                : T(0.0);
            dep += detail::xray_deposit_sum(r.p_icK, kl, eff);
            dep += detail::xray_deposit_sum(r.p_icL1, ll[0], eff);
            dep += detail::xray_deposit_sum(r.p_icL2, ll[1], eff);
            dep += detail::xray_deposit_sum(r.p_icL3, ll[2], eff);
            be.res_cout[rix] = T(1.0) - dep;
        }
    };

    // C_out for one primary (member m, transition t) in branch b: the exact
    // level-scheme survival DP (or whole-scheme survival S_full for a
    // non-scheme primary) times the coincident annihilation-511 pair survival
    // times any flat coincident members.  Averaged over branches by the caller.
    auto compute_cout = [&](int b, int m, int t, std::vector<double>& miss) -> T {
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const LevelDag& dag = pb.dag;
        detail::BranchEval<T>& be = bev[b];
        T c(1.0);
        if (dag.valid) {
            cout_state(b);

            // A coincident gamma angularly correlated with this primary removes it with
            // probability eps_tot * g, g over (primary FEP, partner any-deposit) directions.
            // The branch's isotropic factors are shared by every primary, so a primary with
            // correlated partners gets its own copies of f_t and the DPs built on them.
            std::vector<T> f_t_corr, Dw_corr, Uw_corr;
            bool corr = false;
            if (angular && t >= 0) {
                const double e_prim = dc.members[static_cast<std::size_t>(m)].energy_keV;
                for (int i = 0; i < static_cast<int>(dag.ts.size()); ++i) {
                    const LevelDag::Tr& tr = dag.ts[static_cast<std::size_t>(i)];
                    if (i == t || tr.gamma_member < 0
                        || static_cast<std::size_t>(tr.gamma_member) >= dc.members.size()
                        || !(tr.p_gamma > 0.0))
                        continue;
                    const double e_part = dc.members[static_cast<std::size_t>(tr.gamma_member)].energy_keV;
                    const double g = pair_angular_g(b, m, e_prim, true, tr.gamma_member, e_part, false);
                    if (g == 1.0) continue;
                    if (!corr) { f_t_corr = be.f_t; corr = true; }
                    T& f = f_t_corr[static_cast<std::size_t>(i)];
                    f = f - tr.p_gamma * eff.tot(e_part) * (g - 1.0);
                    if (f < 0.0) f = T(0.0);
                }
                if (corr) Dw_corr = dag.survival_down(f_t_corr);
            }
            const std::vector<T>& f_t = corr ? f_t_corr : be.f_t;
            const std::vector<T>& f_EC = be.f_EC;
            const std::vector<T>& Dw = corr ? Dw_corr : be.Dw;
            const T& depK = be.depK;
            const T& depLmix = be.depLmix;
            if (t >= 0) {
                if (dc.weak_outcome_law.usable()) {
                    const double den = wsp(b, {t});
                    T num(0.0);
                    T pos_pair_survival = 1.0 - 2.0 * eff.tot(kAnnih511);
                    if (pos_pair_survival < 0.0) pos_pair_survival = T(0.0);
                    // survival_out_from_level's DP does not depend on the start
                    // level: build it once for this primary.
                    std::vector<T> q;
                    bool have_q = false;
                    auto qtab = [&]() -> const std::vector<T>& {
                        if (!have_q) { q = dag.survival_out_table(t, f_t, Dw); have_q = true; }
                        return q;
                    };
                    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                        if (o.fed_level >= 0 && o.fed_level < dag.n) {
                            const double reach = dag.pass_from_level(t, o.fed_level);
                            if (reach <= 0.0) continue;
                            T fs(1.0);
                            if (o.kind == WeakOutcomeKind::ElectronCapture)
                                fs = fs - o.ec_K * depK - o.ec_L * depLmix;
                            else if (o.kind == WeakOutcomeKind::Positron)
                                fs = fs * pos_pair_survival;
                            num += o.selected_mass * reach *
                                dag.survival_out_from_table(t, o.fed_level,
                                                            qtab(), fs);
                        } else {
                            T fs(1.0);
                            if (o.kind == WeakOutcomeKind::ElectronCapture)
                                fs = fs - o.ec_K * depK - o.ec_L * depLmix;
                            else if (o.kind == WeakOutcomeKind::Positron)
                                fs = fs * pos_pair_survival;
                            const std::vector<double>& sw = pb.start_w;
                            for (int l = 0; l < dag.n; ++l) {
                                const double reach = dag.pass_from_level(t, l);
                                if (sw[l] <= 0.0 || reach <= 0.0) continue;
                                num += o.selected_mass * sw[l] * reach *
                                    dag.survival_out_from_table(t, l, qtab(), fs);
                            }
                        }
                    }
                    c *= (den > 0.0) ? T(num / den) : T(1.0);
                } else if (corr) {
                    Uw_corr = dag.survival_up(f_t, f_EC);
                    c *= dag.survival_out(t, Dw, Uw_corr);
                } else {
                    if (!be.uw_ready) {
                        be.Uw = dag.survival_up(f_t, f_EC);
                        be.uw_ready = true;
                    }
                    c *= dag.survival_out(t, Dw, be.Uw);
                }
            } else {
                T s_full(0.0);  // whole-scheme survival (non-scheme primary)
                for (int l = 0; l < dag.n; ++l)
                    s_full += dag.feed[l] * f_EC[l] * Dw[l];
                if (dc.weak_outcome_law.usable()) {
                    T num(0.0);
                    double den = 0.0;
                    const bool primary_ann =
                        dc.members[m].type == CascadeParticleType::Annih511;
                    T pos_pair_survival = primary_ann
                        ? T(1.0)  // conditioned photon points at detector;
                                  // its back-to-back partner points away
                        : T(1.0) - 2.0 * eff.tot(kAnnih511);
                    if (pos_pair_survival < 0.0) pos_pair_survival = T(0.0);
                    const std::vector<double>& sw = pb.start_w;
                    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                        if (primary_ann && o.kind != WeakOutcomeKind::Positron)
                            continue;
                        den += o.selected_mass;
                        T so(0.0);
                        if (o.fed_level >= 0 && o.fed_level < dag.n) {
                            so = Dw[o.fed_level];
                        } else {
                            double assigned = 0.0;
                            for (int l = 0; l < dag.n; ++l) {
                                so += sw[l] * Dw[l];
                                assigned += sw[l];
                            }
                            so += std::max(0.0, 1.0 - assigned);
                        }
                        T fs(1.0);
                        if (o.kind == WeakOutcomeKind::ElectronCapture)
                            fs = fs - o.ec_K * depK - o.ec_L * depLmix;
                        else if (o.kind == WeakOutcomeKind::Positron)
                            fs = fs * pos_pair_survival;
                        num += o.selected_mass * so * fs;
                    }
                    c *= den > 0.0 ? T(num / den) : T(1.0);
                } else {
                // dag.feed is normalized, so s_full is the survival CONDITIONAL
                // on the decay having entered the level scheme. A primary that
                // is not itself a scheme transition (a 511, an x-ray, or a gamma
                // with no level topology) is also emitted by decays that fed the
                // daughter's ground state directly, and those have no scheme
                // partner to sum with at all -- hence the (1 - ep) term. Without
                // it this over-predicts summing-out by up to 1/ep and disagrees
                // with the FullRealization walk, which does condition on entry.
                //
                // They are not partner-free, though: an electron capture makes
                // its vacancy wherever it lands, so a ground-state-fed decay
                // still carries the level-0 EC x-ray, and the walk fires it.
                // f_EC[0] is that survival. dag.feed[0] is identically 0 (the
                // ground state has no net out-flow), so s_full cannot carry it.
                // Omitting it over-predicts C_out by up to (1-ep)*dep_EC0 --
                // measured +6.7% (z = 9.2) on a synthetic Fe-daughter branch,
                // and 614 of the database's schemes have (1-ep)*ec0 > 0.05.
                const double ep = dc.level_scheme.entry_probability;
                c *= (ep * s_full + (1.0 - ep) * f_EC[0]);
                }
            }

            // Unmatched transitions are independent categorical residuals.
            // A residual primary is conditioned on its gamma alternative, so
            // its own conversion alternatives are impossible; every other
            // residual contributes its absolute gamma/x-ray deposit survival.
            const int primary_residual = pb.member_residual[static_cast<std::size_t>(m)];
            for (int rix = 0;
                 rix < static_cast<int>(dc.residual_transitions.size()); ++rix) {
                if (rix == primary_residual) continue;
                c *= be.res_cout[static_cast<std::size_t>(rix)];
                append_misses(miss, be.res_cout_miss[static_cast<std::size_t>(rix)]);
            }
        }
        // Coincident annihilation 511 pairs (each fired member = TWO photons).
        // The two photons are BACK-TO-BACK, so for a single-sided detector at
        // most one can deposit: P(>=1 of the pair deposits) = eps_a + eps_b -
        // P(both) = 2*eps_tot(511), since P(both) = 0 (the partner points ~180
        // deg away from any convex detector subtending < 2pi). The independent
        // form 1-(1-eps)^2 = 2eps-eps^2 under-counts the removal by eps^2 (the
        // Na-22 1274 residual). For a 4pi/well detector both can deposit; that
        // regime would need the independent form, but the DRF is single-sided.
        const T et511 = eff.tot(kAnnih511);
        T surv_pair = 2.0 * et511;
        if (surv_pair > 1.0) surv_pair = T(1.0);
        for (int mm = 0; mm < (int)dc.members.size(); ++mm) {
            if (dc.members[mm].type != CascadeParticleType::Annih511) continue;
            if (dc.weak_outcome_law.usable())
                continue;  // folded into the outcome mixture: above, or below for a rejected branch
            if (mm == m)
                c *= T(1.0);  // detected primary's partner points away
            else {
                const double pm = std::min(1.0, dc.members[mm].intensity);
                c *= (1.0 - pm * surv_pair);
            }
        }
        // Flat coincident members when there is no level scheme (pairwise model).
        if (!dag.valid) {
            for (int mm = 0; mm < (int)dc.members.size(); ++mm) {
                if (mm == m ||
                    dc.members[mm].type == CascadeParticleType::Annih511)
                    continue;
                const double pmate = cascade_linked_partner_prob(
                    dc, static_cast<std::size_t>(m), static_cast<std::size_t>(mm));
                const double e_mm = dc.members[mm].energy_keV;
                const double g = pair_angular_g(b, m, dc.members[m].energy_keV, true, mm, e_mm, false);
                c *= (1.0 - pmate * eff.tot(e_mm) * g);
            }
            // A second photon of the primary's own line (two K vacancies both
            // filled by it): 2 * P(a,a) / I_a of them per emitted photon.
            const CascadeMember& pm = dc.members[m];
            if (pm.self_pair_prob > 0.0 && pm.intensity > 0.0) {
                const double pself =
                    std::min(1.0, 2.0 * pm.self_pair_prob / pm.intensity);
                c *= (1.0 - pself * eff.tot(pm.energy_keV));
            }
            // The branch's conversion vacancies, as the primary's coincident x-rays
            // (fallback_vacancy_given: a linked gamma's at the link's rate, none of an unlinked one).
            const detail::FallbackSrc self{m, -1};
            for (int s = 0; s < static_cast<int>(pb.fallback_vac.size()); ++s) {
                const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<std::size_t>(s)];
                if (v.is_ec) continue;  // with the positron, below
                const double k = detail::fallback_vacancy_given(pb, self, s);
                if (!(k > 0.0)) continue;
                T dep = detail::xray_deposit_sum(k * v.pK, pb.kl, eff);
                for (int x = 0; x < 3; ++x) dep += detail::xray_deposit_sum(k * v.pL[x], pb.ll[x], eff);
                c *= (1.0 - dep);
            }
            // Its decay is a capture, a positron, or neither (the weak-outcome law): the capture's
            // x-rays and the 511 pair never both.  A 511 primary is the positron; its partner points away.
            if (dc.weak_outcome_law.usable() && pm.type != CascadeParticleType::Annih511) {
                T dep(0.0);
                if (pb.fallback_capture >= 0) {
                    const detail::PreparedBranch::FallbackVacancy& v =
                        pb.fallback_vac[static_cast<std::size_t>(pb.fallback_capture)];
                    dep = detail::xray_deposit_sum(v.pK, pb.kl, eff);
                    for (int x = 0; x < 3; ++x) dep += detail::xray_deposit_sum(v.pL[x], pb.ll[x], eff);
                }
                if (pb.fallback_positron > 0.0) {
                    T pair = 2.0 * eff.tot(kAnnih511);
                    if (pair > 1.0) pair = T(1.0);
                    dep += pb.fallback_positron * pair;
                }
                T w = 1.0 - dep;
                if (w < 0.0) w = T(0.0);
                c *= w;
            }
        }
        return c;
    };

    // Memoized C_out per (branch, primary member); merges the queries it made
    // into the current window's miss log.
    auto cout_for_primary = [&](int b, int m, int t) -> T {
        detail::BranchEval<T>& be = bev[b];
        const detail::PreparedBranch& pb = branches[b];
        const std::size_t nm = pb.dc->members.size();
        if (be.cout_done.empty()) {
            be.cout_done.assign(nm, 0);
            be.cout_val.assign(nm, T(1.0));
            be.cout_val_miss.assign(nm, {});
        }
        const std::size_t um = static_cast<std::size_t>(m);
        if (!be.cout_done[um]) {
            std::vector<double>& miss = be.cout_val_miss[um];
            {
                MissScope scope(eff, &miss);
                be.cout_val[um] = compute_cout(b, m, t, miss);
            }
            be.cout_done[um] = 1;
        }
        append_misses(window_miss, be.cout_val_miss[um]);
        if (pb.dag.valid) append_misses(window_miss, be.cout_miss);
        return be.cout_val[um];
    };

    // ---------------- Summing-IN building blocks ----------------
    // Per-shell "any-deposit" sums for the coincident-survival factor:
    // Σ_lines (omega·branch)·eps_tot(line), constant per branch.
    auto in_state = [&](int b) {
        detail::BranchEval<T>& be = bev[b];
        if (!be.in_ready) {
            const detail::PreparedBranch& pb = branches[b];
            MissScope scope(eff, &be.in_miss);
            T sumK(0.0);
            for (const XrayLine& ln : pb.kl) sumK += ln.weight * eff.tot(ln.energy);
            T sumL[3] = {T(0.0), T(0.0), T(0.0)};
            T sumLmix(0.0);
            for (int s = 0; s < 3; ++s) {
                for (const XrayLine& ln : pb.ll[s]) sumL[s] += ln.weight * eff.tot(ln.energy);
                sumLmix += kLOcc[s] * sumL[s];
            }
            be.sumK = sumK;
            for (int s = 0; s < 3; ++s) be.sumL[s] = sumL[s];
            be.sumLmix = sumLmix;
            be.et511 = eff.tot(kAnnih511);
            be.in_ready = true;
        }
        append_misses(window_miss, be.in_miss);
    };

    // Per-transition and per-residual deposit survivals used by the pair
    // survival (after in_state, whose x-ray sums they use).
    auto pair_ft_state = [&](int b) {
        detail::BranchEval<T>& be = bev[b];
        if (be.pair_ft_ready) return;
        in_state(b);  // its x-ray sums - this memoizes what it builds from them
        be.pair_ft_ready = true;
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const LevelDag& dag = pb.dag;
        const int nts = dag.valid ? (int)dag.ts.size() : 0;

        const std::size_t nres = dc.residual_transitions.size();
        be.res_pair.assign(nres, T(1.0));
        be.res_pair_miss.assign(nres, {});
        for (std::size_t rix = 0; rix < nres; ++rix) {
            MissScope scope(eff, &be.res_pair_miss[rix]);
            const ResidualTransition& r = dc.residual_transitions[rix];
            T dep = (r.gamma_member >= 0
                     && static_cast<std::size_t>(r.gamma_member)
                            < dc.members.size())
                ? r.p_gamma * eff.tot(dc.members[
                      static_cast<std::size_t>(r.gamma_member)].energy_keV)
                : T(0.0);
            dep += r.p_icK * be.sumK;
            dep += r.p_icL1 * be.sumL[0] + r.p_icL2 * be.sumL[1]
                 + r.p_icL3 * be.sumL[2];
            be.res_pair[rix] = T(1.0) - dep;
        }

        MissScope scope(eff, &be.pair_f_t_miss);
        be.pair_f_t.assign(static_cast<std::size_t>(nts), T(1.0));
        for (int m = 0; m < nts; ++m) {
            const LevelDag::Tr& tr = dag.ts[m];
            T dep = (tr.gamma_member >= 0
                     && static_cast<std::size_t>(tr.gamma_member)
                            < dc.members.size())
                ? tr.p_gamma * eff.tot(
                      dc.members[tr.gamma_member].energy_keV)
                : T(0.0);
            dep += tr.p_icK * be.sumK;
            for (int s = 0; s < 3; ++s)
                dep += tr.p_icL[s] * be.sumL[s];
            be.pair_f_t[static_cast<std::size_t>(m)] = T(1.0) - dep;
        }
    };

    // compute_pair_survival (below) for a pair of a rejected branch, in its pairwise model: each other
    // member or (non-capture) vacancy accompanies the pair with the smaller of its probabilities given
    // either photon, and the decay's capture-or-positron alternative is taken as for a primary - unless
    // the pair is itself the capture's or the positron's.  No angular factor, as for every pair survival.
    auto fallback_pair_survival = [&](int b, const Occ& x, const Occ& y) -> T {
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const detail::BranchEval<T>& be = bev[b];
        const detail::FallbackSrc cx = detail::fallback_src_of(x), cy = detail::fallback_src_of(y);
        T c(1.0);
        auto take_member = [&](const int m) {
            if (m == x.member || m == y.member) return;
            const double p = std::min(detail::fallback_member_given(pb, cx, m),
                                      detail::fallback_member_given(pb, cy, m));
            if (p > 0.0) c *= (1.0 - p * eff.tot(dc.members[static_cast<std::size_t>(m)].energy_keV));
        };
        auto take_vacancy = [&](const int s) {
            const double k = std::min(detail::fallback_vacancy_given(pb, cx, s),
                                      detail::fallback_vacancy_given(pb, cy, s));
            if (!(k > 0.0)) return;
            const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<std::size_t>(s)];
            T dep = k * v.pK * be.sumK;
            for (int l = 0; l < 3; ++l) dep += k * v.pL[l] * be.sumL[l];
            c *= (1.0 - dep);
        };
        // Either photon on a gamma's transition leaves the gammas that gamma does not list at 0; the shorter
        // list (of the two, when both are) is enough.  The capture is taken with the positron, below.
        const std::vector<std::pair<int, double>>* row = detail::fallback_anchor_row(pb, cx);
        const std::vector<std::pair<int, double>>* row_y = detail::fallback_anchor_row(pb, cy);
        if (row_y && (!row || row_y->size() < row->size())) row = row_y;
        detail::fallback_visit_partners(pb, row, take_member, take_vacancy);
        T pair = 2.0 * be.et511;
        if (pair > 1.0) pair = T(1.0);
        if (dc.weak_outcome_law.usable()) {
            const auto is_capture = [&pb](const Occ& o) {
                return (o.fvac >= 0) && pb.fallback_vac[static_cast<std::size_t>(o.fvac)].is_ec;
            };
            if (!(x.is_annih || y.is_annih || is_capture(x) || is_capture(y))) {
                T dep(0.0);
                if (pb.fallback_capture >= 0) {
                    const detail::PreparedBranch::FallbackVacancy& v =
                        pb.fallback_vac[static_cast<std::size_t>(pb.fallback_capture)];
                    dep = v.pK * be.sumK;
                    for (int l = 0; l < 3; ++l) dep += v.pL[l] * be.sumL[l];
                }
                dep += pb.fallback_positron * pair;
                T w = 1.0 - dep;
                if (w < 0.0) w = T(0.0);
                c *= w;
            }
        } else {
            for (int m = 0; m < static_cast<int>(dc.members.size()); ++m)
                if (dc.members[static_cast<std::size_t>(m)].type == CascadeParticleType::Annih511
                    && m != x.member && m != y.member)
                    c *= (1.0 - std::min(1.0, dc.members[static_cast<std::size_t>(m)].intensity) * pair);
        }
        return c;
    };

    // Coincident-survival factor for a summing-in pair (x,y): the pair
    // already deposits E_x+E_y ≈ peak, so ANY OTHER coincident emission
    // depositing shifts the sum out of the window (summing-out applied to
    // the sum-fed channel). Product over the members co-emitted with the
    // pair, each conditioned on the pair via the level-scheme joint. This
    // is the near-field term the bare eps_FEP(x)·eps_FEP(y) misses (e.g.
    // Co-57 122+14→136 co-emits an EC Fe Kα that knocks the event out).
    auto compute_pair_survival = [&](int b, const Occ& x, const Occ& y,
                                     std::vector<double>& miss) -> T {
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const LevelDag& dag = pb.dag;
        detail::BranchEval<T>& be = bev[b];
        pair_ft_state(b);
        if (!dag.valid) return fallback_pair_survival(b, x, y);

        std::vector<int> defs;
        if (x.trans >= 0) defs.push_back(x.trans);
        if (y.trans >= 0) defs.push_back(y.trans);

        T residual_survival(1.0);
        for (int rix = 0;
             rix < static_cast<int>(dc.residual_transitions.size()); ++rix) {
            if (rix == x.residual || rix == y.residual) continue;
            residual_survival *= be.res_pair[static_cast<std::size_t>(rix)];
            append_misses(miss, be.res_pair_miss[static_cast<std::size_t>(rix)]);
        }
        const std::vector<T>& pair_f_t = be.pair_f_t;
        const T& sumK = be.sumK;
        const T* sumL = be.sumL;
        const T& sumLmix = be.sumLmix;
        const T& et511 = be.et511;
        const std::vector<double>& sw = pb.start_w;
        const std::vector<XrayLine>& kl = pb.kl;
        const detail::LegacyEcShellStarts& legacy_ec = pb.legacy_ec;

        if (defs.empty()) {
            if (!be.pair_down_ready) {
                be.pair_down = dag.survival_down(pair_f_t);
                be.pair_down_ready = true;
            }
            const std::vector<T>& down = be.pair_down;
            T depK(0.0), depL(0.0);
            for (const XrayLine& ln : kl)
                depK += ln.weight * eff.tot(ln.energy);
            for (int s = 0; s < 3; ++s)
                depL += kLOcc[s] * sumL[s];
            T graph_survival(0.0);
            const bool constrained_ec = x.is_ec || y.is_ec;
            const bool constrained_pos = x.is_annih || y.is_annih;
            const bool constrained_ecL = x.is_ec ? x.ec_isL : y.ec_isL;
            if (dc.weak_outcome_law.usable()) {
                double den = 0.0;
                for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                    if (constrained_ec
                        && o.kind != WeakOutcomeKind::ElectronCapture)
                        continue;
                    if (constrained_pos
                        && o.kind != WeakOutcomeKind::Positron)
                        continue;
                    const double mode_weight = constrained_ec
                        ? (constrained_ecL ? o.ec_L : o.ec_K) : 1.0;
                    const double outcome_weight =
                        o.selected_mass * mode_weight;
                    if (!(outcome_weight > 0.0)) continue;
                    T so(0.0);
                    if (o.fed_level >= 0 && o.fed_level < dag.n) {
                        so = down[o.fed_level];
                    } else {
                        double assigned = 0.0;
                        for (int l = 0; l < dag.n; ++l) {
                            so += sw[l] * down[l];
                            assigned += sw[l];
                        }
                        so += std::max(0.0, 1.0 - assigned);
                    }
                    if (!constrained_ec
                        && o.kind == WeakOutcomeKind::ElectronCapture)
                        so *= T(1.0) - o.ec_K * depK - o.ec_L * depL;
                    else if (!constrained_pos
                             && o.kind == WeakOutcomeKind::Positron) {
                        T pair_dep = 2.0 * et511;
                        if (pair_dep > 1.0) pair_dep = T(1.0);
                        so *= T(1.0) - pair_dep;
                    }
                    graph_survival += outcome_weight * so;
                    den += outcome_weight;
                }
                if (den > 0.0) graph_survival *= 1.0 / den;
            } else {
                const double ep = dc.level_scheme.entry_probability;
                if (constrained_ec) {
                    const std::vector<double>& starts = constrained_ecL
                        ? legacy_ec.l : legacy_ec.k;
                    const double den = constrained_ecL
                        ? legacy_ec.total_l : legacy_ec.total_k;
                    if (den > 0.0) {
                        for (int l = 0; l < dag.n; ++l)
                            graph_survival += starts[
                                static_cast<std::size_t>(l)] * down[l];
                        graph_survival *= 1.0 / den;
                    } else {
                        graph_survival = T(1.0);
                    }
                } else {
                    for (int l = 0; l < dag.n; ++l) {
                        const CascadeLevel& lv = dc.level_scheme.levels[l];
                        const T fec = T(1.0) - lv.feed_ecK * depK
                            - lv.feed_ecL * depL;
                        graph_survival += ep * dag.feed[l] * fec * down[l];
                    }
                    if (dag.n > 0) {
                        const CascadeLevel& g = dc.level_scheme.levels[0];
                        const T fec0 = T(1.0) - g.feed_ecK * depK
                            - g.feed_ecL * depL;
                        graph_survival += (1.0 - ep) * fec0;
                    }
                }
            }
            return residual_survival * graph_survival;
        }

        // The constrained-survival DP does not depend on the start level:
        // build its table once for this pair and read each level from it.
        std::vector<T> q0;
        bool q_built = false, q_ok = false;
        auto qat = [&](int level) -> T {
            if (!q_built) {
                q_ok = dag.constrained_survival_table(defs, pair_f_t, q0);
                q_built = true;
            }
            if (!q_ok || level < 0 || level >= dag.n) return T(0.0);
            return q0[static_cast<std::size_t>(level)];
        };

        auto transition_survival = [&](const WeakOutcome* outcome,
                                       double base) -> T {
            if (!(base > 0.0)) return T(1.0);
            T joint_survival(0.0);
            if (outcome && outcome->fed_level >= 0 &&
                outcome->fed_level < dag.n) {
                joint_survival = qat(outcome->fed_level);
            } else if (outcome) {
                for (int l = 0; l < dag.n; ++l)
                    if (sw[l] > 0.0)
                        joint_survival += sw[l] * qat(l);
            } else {
                for (int l = 0; l < dag.n; ++l)
                    if (dag.feed[l] > 0.0)
                        joint_survival += dag.feed[l] * qat(l);
            }
            return joint_survival / base;
        };

        if (dc.weak_outcome_law.usable()) {
            T num(0.0);
            double den = 0.0;
            const bool constrained_ec = x.is_ec || y.is_ec;
            const bool constrained_pos = x.is_annih || y.is_annih;
            const bool ecL = x.is_ec ? x.ec_isL : y.ec_isL;
            for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                if (constrained_ec && o.kind != WeakOutcomeKind::ElectronCapture)
                    continue;
                if (constrained_pos && o.kind != WeakOutcomeKind::Positron)
                    continue;
                const double base =
                    detail::weak_outcome_reach_sw(dag, o, defs, sw);
                double mode_weight = 1.0;
                if (constrained_ec) mode_weight = ecL ? o.ec_L : o.ec_K;
                const double w = o.selected_mass * base * mode_weight;
                if (!(w > 0.0)) continue;
                T so = transition_survival(&o, base);
                if (!constrained_ec && !constrained_pos) {
                    if (o.kind == WeakOutcomeKind::ElectronCapture)
                        so *= 1.0 - o.ec_K * sumK - o.ec_L * sumLmix;
                    else if (o.kind == WeakOutcomeKind::Positron) {
                        T pair_dep = 2.0 * et511;
                        if (pair_dep > 1.0) pair_dep = T(1.0);
                        so *= 1.0 - pair_dep;
                    }
                }
                num += w * so;
                den += w;
            }
            return residual_survival
                 * (den > 0.0 ? T(num / den) : T(1.0));
        }

        const double base = dag.n_subset_joint(defs);
        if (!(base > 0.0)) return T(1.0);
        const bool constrained_ec = x.is_ec || y.is_ec;
        const bool constrained_ecL = x.is_ec ? x.ec_isL : y.ec_isL;
        T surv(1.0);
        if (constrained_ec) {
            const std::vector<double>& starts = constrained_ecL
                ? legacy_ec.l : legacy_ec.k;
            T num(0.0);
            double den = 0.0;
            for (int l = 0; l < dag.n; ++l) {
                const double w = starts[static_cast<std::size_t>(l)];
                if (!(w > 0.0)) continue;
                const double reach = dag.subset_from_level(l, defs);
                den += w * reach;
                num += w * qat(l);
            }
            if (den > 0.0) surv = num / den;
        } else {
            surv = transition_survival(nullptr, base);
        }
        // For a detected annihilation photon the back-to-back partner
        // points away in the single-sided geometry assumed here.
        if (!(x.is_ec || y.is_ec || x.is_annih || y.is_annih)) {
            int a_hi = defs[0];
            for (int t : defs)
                if (dag.ts[t].from > dag.ts[a_hi].from) a_hi = t;
            const double pass_hi = dag.pass(a_hi);
            if (pass_hi > 0.0) {
                const double pecK = dag.up_reach_ec(
                    a_hi, dc.level_scheme, false) / pass_hi;
                const double pecL = dag.up_reach_ec(
                    a_hi, dc.level_scheme, true) / pass_hi;
                surv *= (1.0 - pecK * sumK - pecL * sumLmix);
            }
        }
        return residual_survival * surv;
    };

    // Memoized pair survival; merges its queries into the window's miss log.
    auto pair_coincident_survival = [&](int b, const Occ& x, const Occ& y) -> T {
        detail::BranchEval<T>& be = bev[b];
        std::uint64_t key = 0;
        const bool have_key = branches[b].dag.valid ? detail::pair_survival_key(x, y, key)
                                                    : detail::fallback_pair_survival_key(x, y, key);
        if (!have_key) {
            std::vector<double> miss;
            T v(1.0);
            {
                MissScope scope(eff, &miss);
                v = compute_pair_survival(b, x, y, miss);
            }
            append_misses(window_miss, miss);
            append_misses(window_miss, be.pair_f_t_miss);
            return v;
        }
        auto pos = be.surv_memo.find(key);
        if (pos == be.surv_memo.end()) {
            typename detail::BranchEval<T>::Surv entry{T(1.0), {}};
            {
                MissScope scope(eff, &entry.miss);
                entry.value = compute_pair_survival(b, x, y, entry.miss);
            }
            pos = be.surv_memo.emplace(key, std::move(entry)).first;
        }
        append_misses(window_miss, pos->second.miss);
        append_misses(window_miss, be.pair_f_t_miss);
        return pos->second.value;
    };

    // C_out of a vacancy x-ray primary: occurrence `oi` of branch b, one line of an EC, internal-
    // conversion or residual vacancy.  The event leaves the peak when any OTHER emission of the
    // decay deposits, which is the coincident survival a summing-in pair gets, here for a single
    // occurrence: its transition (or EC shell, or residual) is the constraint, and its other
    // lines are the same vacancy, so never coincident.  X-rays carry no angular correlation.
    // Memoized with the pair survivals - a lone occurrence cannot share a pair's key, since every
    // real occurrence sets one of trans / residual / is_ec / is_annih.
    auto vacancy_cout = [&](int b, int oi) -> T {
        const detail::PreparedBranch& pb = branches[b];
        const DecayCascade& dc = *pb.dc;
        const Occ& x = pb.occ[static_cast<std::size_t>(oi)];
        const Occ none{-1, 0.0, 0.0, -1, false, false, false, -1, -1};
        in_state(b);  // the x-ray sums the survival uses (and their lookups, for the window's log)
        T c = pair_coincident_survival(b, x, none);
        // Annihilation pairs without a weak-outcome law (where they are folded into the outcome
        // mixture above) are independent members, as for a gamma primary (compute_cout) - except
        // that a capture vacancy rules out the positron.
        if (!dc.weak_outcome_law.usable() && !x.is_ec) {
            T surv_pair = 2.0 * eff.tot(kAnnih511);
            if (surv_pair > 1.0) surv_pair = T(1.0);
            for (const CascadeMember& mm : dc.members)
                if (mm.type == CascadeParticleType::Annih511)
                    c *= (1.0 - std::min(1.0, mm.intensity) * surv_pair);
        }
        return c;
    };

    // C_out of an x-ray line of a rejected branch's vacancy source `s` (PreparedBranch::fallback_vac), in the
    // pairwise model its gamma primaries get (compute_cout): each member at fallback_member_given, each other
    // non-capture vacancy at fallback_vacancy_given (a conversion's linked transitions at the link's rate, an
    // unlinked one's never; a capture's at their marginals), and the decay's capture-or-positron alternative -
    // unless the source is the capture, which rules out both (without a weak law, each 511 member's pair, as
    // for a gamma).  No angular factor.  Memoized per source; merges its queries into the window's log.
    auto fallback_vacancy_cout = [&](int b, int s) -> T {
        detail::BranchEval<T>& be = bev[b];
        const detail::PreparedBranch& pb = branches[b];
        if (be.fvac_done.empty()) {
            be.fvac_done.assign(pb.fallback_vac.size(), 0);
            be.fvac_cout.assign(pb.fallback_vac.size(), T(1.0));
            be.fvac_miss.assign(pb.fallback_vac.size(), {});
        }
        const std::size_t us = static_cast<std::size_t>(s);
        in_state(b);  // the branch's x-ray deposit sums
        if (!be.fvac_done[us]) {
            MissScope scope(eff, &be.fvac_miss[us]);
            const DecayCascade& dc = *pb.dc;
            const detail::FallbackSrc self{-1, s};
            T c(1.0);
            auto take_member = [&](const int m) {
                const double p = detail::fallback_member_given(pb, self, m);
                if (p > 0.0) c *= (1.0 - p * eff.tot(dc.members[static_cast<std::size_t>(m)].energy_keV));
            };
            auto take_vacancy = [&](const int o) {
                const double k = detail::fallback_vacancy_given(pb, self, o);
                if (!(k > 0.0)) return;
                const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<std::size_t>(o)];
                T dep = k * v.pK * be.sumK;
                for (int x = 0; x < 3; ++x) dep += k * v.pL[x] * be.sumL[x];
                c *= (1.0 - dep);
            };
            detail::fallback_visit_partners(pb, detail::fallback_anchor_row(pb, self), take_member, take_vacancy);
            if (!pb.fallback_vac[us].is_ec) {
                auto pair511 = [&eff]() -> T {  // back-to-back: one can deposit
                    const T p = 2.0 * eff.tot(kAnnih511);
                    return (p > 1.0) ? T(1.0) : p;
                };
                if (dc.weak_outcome_law.usable()) {
                    T dep(0.0);
                    if (pb.fallback_capture >= 0) {
                        const detail::PreparedBranch::FallbackVacancy& v =
                            pb.fallback_vac[static_cast<std::size_t>(pb.fallback_capture)];
                        dep = v.pK * be.sumK;
                        for (int x = 0; x < 3; ++x) dep += v.pL[x] * be.sumL[x];
                    }
                    if (pb.fallback_positron > 0.0) dep += pb.fallback_positron * pair511();
                    T w = 1.0 - dep;
                    if (w < 0.0) w = T(0.0);
                    c *= w;
                } else {
                    for (const CascadeMember& mem : dc.members)
                        if (mem.type == CascadeParticleType::Annih511)
                            c *= (1.0 - std::min(1.0, mem.intensity) * pair511());
                }
            }
            be.fvac_cout[us] = c;
            be.fvac_done[us] = 1;
        }
        append_misses(window_miss, be.fvac_miss[us]);
        return be.fvac_cout[us];
    };

    std::vector<AnalyticPeakResultT<T>> results;
    results.reserve(peaks.size());

    for (const PeakWindow& pk : peaks) {
        AnalyticPeakResultT<T> res;
        res.energy_keV = pk.energy_keV;
        const double win = pk.tolerance_keV > 0.0 ? pk.tolerance_keV
                                                  : options.window_tol_keV;
        window_miss.clear();
        MissScope window_scope(eff, &window_miss);

        // --- Locate the window's emitted LINES (fitted-peak-area SF) ---
        // A window may contain more than one emitted line (e.g. Ba-133 79.6+81);
        // the SF is then defined on the summed peak AREA. Collect every emitted
        // line within the window, grouped by energy into "components". Each
        // component is branch-AVERAGED (the same gamma fed by e.g. a beta+ and an
        // EC branch has different coincident sets — only the beta+ carries the 511
        // pair). Per-decay window rates: R_no (no summing), R_out (after summing-
        // out), R_in (summing-in); SF = (R_out + R_in) / R_no.
        // `occ` >= 0 marks a vacancy x-ray primary (an index into PreparedBranch::occ; m = -1), and
        // `fvac` >= 0 one of a rejected branch (an index into PreparedBranch::fallback_vac).
        struct Prim { int b, m, t; double p_emit; int occ = -1; int fvac = -1; };
        struct Component { double energy; std::vector<Prim> prims; double A = 0.0; };
        std::vector<Component> comps;
        auto add_prim = [&](double E, const Prim& p) {
            Component* c = nullptr;
            for (auto& cc : comps)
                if (std::abs(cc.energy - E) <= options.match_tol_keV) { c = &cc; break; }
            if (!c) { comps.push_back({E, {}, 0.0}); c = &comps.back(); }
            c->prims.push_back(p);
            c->A += p.p_emit;
        };
        for (int b = 0; b < (int)branches.size(); ++b) {
            const DecayCascade& dc = *branches[b].dc;
            const LevelDag& dag = branches[b].dag;
            for (int m = 0; m < (int)dc.members.size(); ++m) {
                const double E = dc.members[m].energy_keV;
                if (std::abs(E - pk.energy_keV) > win) continue;
                const int t = dag.valid ? dag.transition_of(m) : -1;
                // dag.pass() is conditional on the decay having entered the level
                // scheme (LevelDag normalizes feeding by its own sum), so an
                // absolute per-decay rate needs the scheme's entry probability.
                // This corrects the ABSOLUTE emission rate (Th-234's was 3.5x
                // high); it mostly cancels out of a reported summing FACTOR, where
                // it divides out between R_no and R_out/R_in, and survives only
                // where branches with different entry probabilities share a window
                // (measured: 0.000% on 16 nuclides except Ag-108 511 keV, -1.19%).
                double member_prob = dc.members[m].intensity;
                const int residual = t < 0
                    ? branches[b].member_residual[static_cast<std::size_t>(m)] : -1;
                if (residual >= 0)
                    member_prob = dc.residual_transitions[
                        static_cast<std::size_t>(residual)].p_gamma;
                else if (t < 0 && dc.members[m].type == CascadeParticleType::Annih511 &&
                    dc.weak_outcome_law.usable())
                    member_prob = 2.0 * detail::weak_kind_mass(
                        dc, WeakOutcomeKind::Positron);  // two photons / positron
                else if (t < 0 &&
                         dc.members[m].type == CascadeParticleType::Annih511)
                    member_prob *= 2.0;
                const double p_emit =
                    (t >= 0) ? dc.branch_weight *
                                   wsp(b, {t}) *
                                   dag.ts[t].p_gamma
                             : dc.branch_weight * member_prob;
                if (p_emit <= 0.0) continue;
                add_prim(E, {b, m, t, p_emit});
            }

            // Vacancy x-ray lines are not members - the engine expands them from the daughter's
            // relaxation data into the summing-in occurrences - so a window on a K or L x-ray
            // finds them here: each EC, internal-conversion and residual-conversion source of
            // the line.  An occurrence's factor is its line probability given its source.
            const detail::PreparedBranch& pb = branches[b];
            if (!pb.dag.valid) {
                // A rejected branch's vacancy lines (pairwise summing-out; see fallback_vacancy_cout).
                for (int sv = 0; sv < static_cast<int>(pb.fallback_vac.size()); ++sv) {
                    const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<std::size_t>(sv)];
                    auto add_lines = [&](const std::vector<XrayLine>& lines, double p_vac) {
                        if (!(p_vac > 0.0)) return;
                        for (const XrayLine& ln : lines) {
                            const double p_emit = dc.branch_weight * p_vac * ln.weight;
                            if (std::abs(ln.energy - pk.energy_keV) <= win && p_emit > 0.0)
                                add_prim(ln.energy, {b, -1, -1, p_emit, -1, sv});
                        }
                    };
                    add_lines(pb.kl, v.pK);
                    for (int x = 0; x < 3; ++x) add_lines(pb.ll[x], v.pL[x]);
                }
                continue;
            }
            const auto first = std::lower_bound(pb.es.begin(), pb.es.end(), pk.energy_keV - win);
            for (auto it = first; (it != pb.es.end()) && (*it <= pk.energy_keV + win); ++it) {
                const int oi = pb.ord[static_cast<std::size_t>(it - pb.es.begin())];
                const Occ& o = pb.occ[static_cast<std::size_t>(oi)];
                if (o.member >= 0 || o.is_annih) continue;  //gammas and 511s are members, above
                double p_source = 0.0;
                if (o.residual >= 0) p_source = 1.0;  //residual factors are already absolute
                else if (o.trans >= 0) p_source = wsp(b, {o.trans});
                else if (o.is_ec) p_source = ec_shell_marginal(b, o.ec_isL);
                const double p_emit = dc.branch_weight * p_source * o.factor;
                if (p_emit <= 0.0) continue;
                add_prim(o.energy, {b, -1, o.trans, p_emit, oi});
            }
        }
        // Lines too rare to be a peak do not make a window a line window.
        double window_emission = 0.0;
        for (const Component& c : comps) window_emission += c.A;
        if (window_emission < options.min_line_emission) comps.clear();
        // A window with no emitted line has nothing to correct; with
        // report_pure_sums it still gets its pure coincidence-sum rate (below),
        // from the same summing-in enumeration a line's window uses.
        const bool pure_sum = comps.empty();
        if (pure_sum && !options.report_pure_sums) { res.found = false; results.push_back(res); continue; }
        res.found = !pure_sum;
        // Rejected branches use the pairwise model (fallback_pair_joint): summing-out
        // and summing-in from what their coincidence links give.  Those links are
        // not a coherent joint law database-wide (they do not say which gammas
        // exclude each other), so the affected peak is marked rather than silently
        // presented as complete.
        for (const Component& c : comps)
            for (const Prim& p : c.prims)
                if (!branches[p.b].dag.valid)
                    res.summing_model_complete = false;
        for (int b = 0; b < static_cast<int>(branches.size()); ++b) {
            const int excluded = !branches[b].dag.valid
                ? [&]() {
                    for (const Component& c : comps)
                        for (const Prim& p : c.prims)
                            if (p.b == b) return p.m;
                    return -1;
                  }()
                : -1;
            if (cascade_invalid_branch_can_feed_peak(
                    *branches[b].dc, pk.energy_keV, win, excluded))
                res.summing_model_complete = false;
        }

        // kappa of gamma member m on transition t of branch b: its tabulated intensity over
        //  the level scheme's rate (see anchor_pure_sums_to_line_intensities); 1 when not
        //  anchoring this window.
        const bool anchor = pure_sum && options.anchor_pure_sums_to_line_intensities;
        auto member_kappa = [&](int b, int m, int t) -> double {
            if (!anchor || m < 0 || t < 0) return 1.0;
            const DecayCascade& dc = *branches[b].dc;
            const double scheme = wsp(b, {t}) * branches[b].dag.ts[static_cast<std::size_t>(t)].p_gamma;
            if (!(scheme > 0.0)) return 1.0;
            const double k = dc.members[static_cast<std::size_t>(m)].intensity / scheme;
            return (k >= 0.5 && k <= 2.0) ? k : 1.0;
        };
        // kappa of the first-emitted gamma of a pair: the transition from the higher level,
        //  else the one gamma of a gamma + x-ray/EC/annihilation pair.
        auto pair_kappa = [&](int b, const Occ& x, const Occ& y) -> double {
            if (!anchor) return 1.0;
            const bool xg = (x.trans >= 0 && x.member >= 0), yg = (y.trans >= 0 && y.member >= 0);
            if (xg && yg) {
                const LevelDag& dag = branches[b].dag;
                const Occ& u = (dag.ts[static_cast<std::size_t>(x.trans)].from
                                >= dag.ts[static_cast<std::size_t>(y.trans)].from) ? x : y;
                return member_kappa(b, u.member, u.trans);
            }
            if (xg) return member_kappa(b, x.member, x.trans);
            if (yg) return member_kappa(b, y.member, y.trans);
            return 1.0;
        };
        // ... and of a triple of gammas (all on transitions): its highest transition's.
        auto triple_kappa = [&](int b, const Occ& x, const Occ& y, const Occ& z) -> double {
            if (!anchor) return 1.0;
            const LevelDag& dag = branches[b].dag;
            const Occ* u = &x;
            for (const Occ* o : {&y, &z})
                if (dag.ts[static_cast<std::size_t>(o->trans)].from
                    > dag.ts[static_cast<std::size_t>(u->trans)].from)
                    u = o;
            return member_kappa(b, u->member, u->trans);
        };

        // ---------------- Summing-IN (C_in) ----------------
        // Absolute per-decay summing-in rate into the window
        //   R_in = Σ_pairs branch_weight_B · P_B(a ∧ b) · eps_FEP(a)·eps_FEP(b)·surv
        // (NO triple subtraction:
        // unlike the MC direct stream, the analytic estimator has none, so the
        // full joint P(a∧b) is used). Pairs are within one branch B (two members
        // from different branches are different decays and never coincide); B
        // ranges over all branches. Same-source (same transition / same vacancy)
        // pairs are mutually exclusive and skipped.
        // A lambda so a pure-sum window (no line) can use it too; e_num/e_den,
        // when given, accumulate the rate-weighted sum energy.
        auto summing_in_gain = [&](double* e_num, double* e_den) -> T {
            T gain(0.0);

            for (int b = 0; b < (int)branches.size(); ++b) {
                const detail::PreparedBranch& pb = branches[b];
                const DecayCascade& dc = *pb.dc;
                const std::vector<Occ>& occ = pb.occ;

                // A sum-in partner cannot be the primary line itself (an occurrence at
                // any component line is a peak line itself, already in R_no).
                auto is_peak_line = [&](const Occ& o) {
                    for (const auto& c : comps)
                        if (std::abs(o.energy - c.energy) <= options.match_tol_keV) return true;
                    return false;
                };

                // Unnormalised joint P_B(x ∧ y) for two occurrences of this branch.
                auto joint = [&](const Occ& x, const Occ& y) -> double {
                    return detail::occurrence_pair_joint(pb, x, y,
                        [&](std::initializer_list<int> subset,
                            const WeakOutcomeKind* kind = nullptr, int shell = 0) -> double {
                            return wsp(b, subset, kind, shell);
                        });
                };

                in_state(b);

                // A rejected branch, by its pairwise model: a member or 511 with another or with a vacancy
                //  line one pair at a time, and two vacancy lines a shell pair at a time - every vacancy of the
                //  branch has the same lines, so a pair's joint is their factors times its two sources'
                //  coefficient (PreparedBranch::fallback_vv).  No triples: the links give no triple joint.  Each
                //  such pair is approximate (cascade_invalid_branch_can_feed_peak above sees member pairs only).
                if (!pb.dag.valid) {
                    const double lo = pk.energy_keV - win, hi = pk.energy_keV + win;
                    auto add_pair = [&](const Occ& x, const Occ& y) {
                        if (is_peak_line(y)) return;
                        const double J = detail::fallback_pair_joint(pb, x, y);
                        if (J <= 0.0) return;
                        if (dc.branch_weight * J > 1e-9) res.summing_model_complete = false;
                        const double g = (x.is_annih || y.is_annih) ? 1.0
                            : pair_angular_g(b, x.member, x.energy, true, y.member, y.energy, true);
                        const T w = dc.branch_weight * J * eff.fep(x.energy) * eff.fep(y.energy) * g
                                    * pair_coincident_survival(b, x, y);
                        gain += w;
                        if (e_num) {
                            const double ws = detail::scalar_part(w);
                            *e_num += ws * (x.energy + y.energy);
                            *e_den += ws;
                        }
                    };
                    const std::vector<int>& onv = pb.fallback_ord_nv;
                    const std::vector<int>& ov = pb.fallback_ord_v;
                    const std::vector<double>& env = pb.fallback_es_nv;
                    const std::vector<double>& ev = pb.fallback_es_v;
                    for (std::size_t i = 0; i < onv.size(); ++i) {
                        const Occ& x = occ[static_cast<std::size_t>(onv[i])];
                        if (is_peak_line(x)) continue;
                        const auto later = env.begin() + static_cast<std::ptrdiff_t>(i) + 1;
                        for (auto it = std::lower_bound(later, env.end(), lo - x.energy);
                             (it != env.end()) && (*it <= hi - x.energy); ++it)
                            add_pair(x, occ[static_cast<std::size_t>(onv[static_cast<std::size_t>(it - env.begin())])]);
                        for (auto it = std::lower_bound(ev.begin(), ev.end(), lo - x.energy);
                             (it != ev.end()) && (*it <= hi - x.energy); ++it)
                            add_pair(x, occ[static_cast<std::size_t>(ov[static_cast<std::size_t>(it - ev.begin())])]);
                    }

                    if (pb.fallback_vv_pairs.empty()) continue;
                    // S[a][c]: the window's line pairs of shells a and c, by weight and efficiency.
                    auto is_peak_energy = [&](const double e) {
                        for (const auto& comp : comps)
                            if (std::abs(e - comp.energy) <= options.match_tol_keV) return true;
                        return false;
                    };
                    T S[4][4];
                    double W[4][4] = {}, S0[4][4] = {}, SE[4][4] = {};
                    bool any = false;
                    for (int a = 0; a < 4; ++a)
                        for (int c = 0; c < 4; ++c) {
                            S[a][c] = T(0.0);
                            for (const detail::XrayLine& li : detail::fallback_shell_lines(pb, a))
                                for (const detail::XrayLine& lj : detail::fallback_shell_lines(pb, c)) {
                                    const double sum = li.energy + lj.energy;
                                    if (sum < lo || sum > hi || is_peak_energy(li.energy) || is_peak_energy(lj.energy))
                                        continue;
                                    const T f = li.weight * lj.weight * eff.fep(li.energy) * eff.fep(lj.energy);
                                    S[a][c] += f;
                                    W[a][c] += li.weight * lj.weight;
                                    any = true;
                                    if (e_num) {
                                        S0[a][c] += detail::scalar_part(f);
                                        SE[a][c] += detail::scalar_part(f) * sum;
                                    }
                                }
                        }
                    if (!any) continue;
                    // The source pairs' coefficients times their coincident survivals (once per call).
                    detail::BranchEval<T>& be = bev[b];
                    if (!be.fvv_done) {
                        const std::size_t first_miss = window_miss.size();
                        for (int a = 0; a < 4; ++a)
                            for (int c = 0; c < 4; ++c) be.fvv[a][c] = T(0.0);
                        using FallbackVacancy = detail::PreparedBranch::FallbackVacancy;
                        auto vac = [&pb](const int s) -> const FallbackVacancy& {
                            return pb.fallback_vac[static_cast<std::size_t>(s)];
                        };
                        auto rep = [&](const int s) {  // a line of source s, for its survival memo key
                            return Occ{-1, 0.0, 0.0, pb.fallback_vac_src + s, vac(s).is_ec, false, false, -1, -1, s};
                        };
                        for (const detail::PreparedBranch::FallbackVacancyPair& q : pb.fallback_vv_pairs) {
                            const T cs = q.c * pair_coincident_survival(b, rep(q.sx), rep(q.sy));
                            const FallbackVacancy& vx = vac(q.sx);
                            const FallbackVacancy& vy = vac(q.sy);
                            for (int a = 0; a < 4; ++a)
                                for (int c = 0; c < 4; ++c) {
                                    using detail::fallback_shell_prob;
                                    be.fvv[a][c] += cs * (fallback_shell_prob(vx, a) * fallback_shell_prob(vy, c)
                                                          + fallback_shell_prob(vy, a) * fallback_shell_prob(vx, c));
                                }
                        }
                        be.fvv_miss.assign(window_miss.begin() + static_cast<std::ptrdiff_t>(first_miss),
                                           window_miss.end());
                        be.fvv_done = true;
                    } else {
                        append_misses(window_miss, be.fvv_miss);
                    }
                    T vv(0.0);
                    double joint = 0.0;
                    for (int a = 0; a < 4; ++a)
                        for (int c = 0; c < 4; ++c) {
                            vv += be.fvv[a][c] * S[a][c];
                            joint += pb.fallback_vv[a][c] * W[a][c];
                        }
                    gain += 0.5 * dc.branch_weight * vv;  // ordered source pairs: each line pair twice
                    if (0.5 * dc.branch_weight * joint > 1e-9) res.summing_model_complete = false;
                    if (e_num)
                        for (int a = 0; a < 4; ++a)
                            for (int c = 0; c < 4; ++c) {
                                const double q = 0.5 * dc.branch_weight * detail::scalar_part(be.fvv[a][c]);
                                *e_num += q * SE[a][c];
                                *e_den += q * S0[a][c];
                            }
                    continue;
                }

                // Pairs. Occurrences are sorted by energy; for each x, the partners are
                // those after x whose energy lies in [peak-win - E_x, peak+win - E_x],
                // so only pairs that actually sum into the window are visited. Matters
                // for dense schemes (Eu-152/Am-241) whose occurrence lists include the
                // ~25 expanded vacancy x-ray lines per transition. As E_x increases both
                // bounds decrease, so the unrestricted lower/upper bounds are tracked by
                // two pointers that only move down (the restriction to indices after x
                // is a max with ia+1); and once E_x > peak+win - E_x no later x can have
                // a partner.
                const std::vector<int>& ord = pb.ord;
                const std::vector<double>& es = pb.es;
                const double plo = pk.energy_keV - win, phi = pk.energy_keV + win;
                const int nocc = static_cast<int>(ord.size());
                int lo_ptr = nocc, hi_ptr = nocc;
                for (int ia = 0; ia < nocc; ++ia) {
                    const Occ& x = occ[ord[ia]];
                    const double lo_val = plo - x.energy, hi_val = phi - x.energy;
                    if (es[static_cast<std::size_t>(ia)] > hi_val) break;
                    while (hi_ptr > 0 && es[static_cast<std::size_t>(hi_ptr - 1)] > hi_val) --hi_ptr;
                    while (lo_ptr > 0 && !(es[static_cast<std::size_t>(lo_ptr - 1)] < lo_val)) --lo_ptr;
                    int jb = std::max(lo_ptr, ia + 1);
                    const int je = std::max(hi_ptr, ia + 1);
                    if (jb >= je || is_peak_line(x)) continue;
                    for (; jb < je; ++jb) {
                        const Occ& y = occ[ord[jb]];
                        if (is_peak_line(y)) continue;
                        const double J = joint(x, y);
                        if (J <= 0.0) continue;
                        // Both photons full-energy detected: FEP direction moments.  The
                        //  pure-sum anchoring (1 unless asked for) rides on the same factor.
                        const double g = ((x.is_annih || y.is_annih) ? 1.0
                            : pair_angular_g(b, x.member, x.energy, true,
                                             y.member, y.energy, true))
                            * pair_kappa(b, x, y);
                        const T surv = pair_coincident_survival(b, x, y);
                        // One expression: the compiler may fuse its last
                        // multiply-add, and existing results depend on that.
                        gain += dc.branch_weight *
                                J * eff.fep(x.energy) *
                                eff.fep(y.energy) * g * surv;
                        if (e_num) {
                            const double w = detail::scalar_part(
                                dc.branch_weight * J * eff.fep(x.energy) *
                                eff.fep(y.energy) * g * surv);
                            *e_num += w * (x.energy + y.energy);
                            *e_den += w;
                        }
                    }
                }

                // No 511+511 -> 1022 term: this analytic path explicitly assumes a
                // convex, single-sided detector subtending <2pi.  The photons are
                // back-to-back, so if one enters that detector the other points away.
                // A well/4pi geometry requires an angular-response provider and is
                // outside this scalar-efficiency model's contract.

                // Triples (optional): three GAMMA lines on distinct transitions whose
                // energies sum into the window. Restricted to gammas (member >= 0):
                // triples involving expanded vacancy x-ray LINES (or EC/annih) are
                // eps^3-and-branch-small AND would make this O(n^3) over the ~25
                // x-ray lines per converting transition — seconds on dense schemes
                // (Eu-152, Am-241). Sorted + early-pruned on the running partial sum
                // so the inner loops collapse once the sum passes the window.
                if (options.enumerate_triples) {
                    std::vector<int> real;
                    for (int i = 0; i < (int)occ.size(); ++i)
                        if (occ[i].trans >= 0 && occ[i].member >= 0 && !is_peak_line(occ[i]))
                            real.push_back(i);
                    std::sort(real.begin(), real.end(),
                              [&](int p, int q) { return occ[p].energy < occ[q].energy; });
                    const double thi = pk.energy_keV + win, tlo = pk.energy_keV - win;
                    for (int a = 0; a < (int)real.size(); ++a) {
                        const Occ& X = occ[real[a]];
                        if (X.energy >= thi) break;                    // sorted: rest larger
                        for (int b2 = a + 1; b2 < (int)real.size(); ++b2) {
                            const Occ& Y = occ[real[b2]];
                            const double xy = X.energy + Y.energy;
                            if (xy >= thi) break;                      // Z2 > 0 -> can't return
                            for (int c = b2 + 1; c < (int)real.size(); ++c) {
                                const Occ& Z2 = occ[real[c]];
                                const double s = xy + Z2.energy;
                                if (s > thi) break;                    // sorted in c: rest larger
                                if (s < tlo) continue;
                                if (X.src == Y.src || X.src == Z2.src || Y.src == Z2.src)
                                    continue;
                                const double J = wsp(b,
                                    {X.trans, Y.trans, Z2.trans}) *
                                    X.factor * Y.factor * Z2.factor;
                                if (J <= 0.0) continue;
                                // Angular correlation to first order in the a_k: the
                                // three pair terms add (the genuine three-photon terms
                                // are products of them, and the data have adjacent
                                // pairs only).
                                const double g3 = std::max(0.0, 1.0
                                    + (pair_angular_g(b, X.member, X.energy, true, Y.member, Y.energy, true) - 1.0)
                                    + (pair_angular_g(b, X.member, X.energy, true, Z2.member, Z2.energy, true) - 1.0)
                                    + (pair_angular_g(b, Y.member, Y.energy, true, Z2.member, Z2.energy, true) - 1.0))
                                    * triple_kappa(b, X, Y, Z2);
                                gain += dc.branch_weight * J *
                                        eff.fep(X.energy) *
                                        eff.fep(Y.energy) * eff.fep(Z2.energy) * g3;
                                if (e_num) {
                                    const double w = detail::scalar_part(
                                        dc.branch_weight * J * eff.fep(X.energy) *
                                        eff.fep(Y.energy) * eff.fep(Z2.energy) * g3);
                                    *e_num += w * s;
                                    *e_den += w;
                                }
                            }
                        }
                    }
                }
            }
            return gain;
        };

        if (pure_sum) {
            double e_num = 0.0, e_den = 0.0;
            res.pure_sum_rate = summing_in_gain(&e_num, &e_den);
            res.pure_sum_energy_keV = (e_den > 0.0) ? (e_num / e_den) : 0.0;
            const std::set<double> unmatched(window_miss.begin(), window_miss.end());
            res.unmatched_energies.assign(unmatched.begin(), unmatched.end());
            results.push_back(std::move(res));
            continue;
        }

        // No-summing window rate and its emission-weighted mean FEP efficiency
        // (reduces to eps_FEP(peak) for a single line).
        T R_no(0.0);
        double A_total = 0.0;
        for (const auto& c : comps) { R_no += c.A * eff.fep(c.energy); A_total += c.A; }
        const T eff_no = (A_total > 0.0) ? T(R_no / A_total) : T(0.0);
        res.eff_no_summing = eff_no;
        res.eff_no_summing_unc = provider.fep_unc(pk.energy_keV);

        // ---------------- Summing-OUT (C_out) ----------------
        // Per-component summing-out, branch-averaged, then area-weighted into the
        // window rate R_out = Σ_comp A·eps_FEP(E_comp)·C_out_comp.
        T R_out(0.0);
        for (const auto& c : comps) {
            T num(0.0);
            for (const Prim& p : c.prims)
                num += p.p_emit * ((p.occ >= 0) ? vacancy_cout(p.b, p.occ)
                                   : (p.fvac >= 0) ? fallback_vacancy_cout(p.b, p.fvac)
                                                   : cout_for_primary(p.b, p.m, p.t));
            const T c_out_c = (c.A > 0.0) ? T(num / c.A) : T(1.0);
            R_out += c.A * eff.fep(c.energy) * c_out_c;
        }

        // Fitted-peak-area summing factor: SF = (R_out + R_in) / R_no. c_out /
        // c_in are the window-rate-normalised summing-out / summing-in fractions
        // (for a single line these reduce to the per-line C_out and C_in).
        const T R_in = summing_in_gain(nullptr, nullptr);  // absolute per-decay summing-in rate into window
        const bool has_rate = (R_no > 1e-30);
        const T sf = has_rate ? T((R_out + R_in) / R_no) : T(1.0);
        res.c_out = has_rate ? T(R_out / R_no) : T(1.0);
        res.c_in = has_rate ? T(R_in / R_no) : T(0.0);
        res.c_net = sf;
        res.summing_factor = sf;
        res.eff_with_summing = eff_no * sf;

        // First-order uncertainty: mean FEP uncertainty scaled by the summing-out
        // fraction (the summing-in gain's own uncertainty is second order here).
        const T var_fep = res.eff_no_summing_unc * res.eff_no_summing_unc;
        const T cc_var = res.c_out * res.c_out * var_fep;
        using std::sqrt;
        res.eff_with_summing_unc = (cc_var > 0.0) ? T(sqrt(cc_var)) : T(0.0);
        res.summing_factor_unc =
            (eff_no > 1e-15) ? T(res.eff_with_summing_unc / eff_no) : T(0.0);

        const std::set<double> unmatched(window_miss.begin(), window_miss.end());
        res.unmatched_energies.assign(unmatched.begin(), unmatched.end());
        results.push_back(std::move(res));
    }

    return results;
}

inline std::vector<double> coincidence_sum_energies(
    const AnalyticCascadeModel& model, const double lo_keV, const double hi_keV,
    const double merge_keV) {
    std::vector<double> sums;
    for (const detail::PreparedBranch& pb : model.branches()) {
        const std::vector<detail::Occ>& occ = pb.occ;
        const std::vector<int>& ord = pb.ord;
        const std::vector<double>& es = pb.es;
        const std::size_t nocc = ord.size();
        if (!pb.dag.valid) {
            // As compute_cascade_analytic sums a rejected branch's pairs in: a member or 511 with another or
            //  with a vacancy line, if the pairwise model joins them (not e.g. a gamma pair neither links),
            //  and the line pairs of two shells any two of its vacancies can give together.
            const std::vector<double>& env = pb.fallback_es_nv;
            const std::vector<double>& ev = pb.fallback_es_v;
            for (std::size_t i = 0; i < env.size(); ++i) {
                const detail::Occ& x = occ[static_cast<std::size_t>(pb.fallback_ord_nv[i])];
                const auto later = env.begin() + static_cast<std::ptrdiff_t>(i) + 1;
                for (auto it = std::lower_bound(later, env.end(), lo_keV - x.energy);
                     (it != env.end()) && (*it <= hi_keV - x.energy); ++it)
                    if (detail::fallback_pair_joint(pb, x, occ[static_cast<std::size_t>(
                            pb.fallback_ord_nv[static_cast<std::size_t>(it - env.begin())])]) > 0.0)
                        sums.push_back(x.energy + *it);
                for (auto it = std::lower_bound(ev.begin(), ev.end(), lo_keV - x.energy);
                     (it != ev.end()) && (*it <= hi_keV - x.energy); ++it)
                    if (detail::fallback_pair_joint(pb, x, occ[static_cast<std::size_t>(
                            pb.fallback_ord_v[static_cast<std::size_t>(it - ev.begin())])]) > 0.0)
                        sums.push_back(x.energy + *it);
            }
            for (int sa = 0; sa < 4; ++sa)
                for (int sb = sa; sb < 4; ++sb) {
                    if (!(pb.fallback_vv[sa][sb] > 0.0)) continue;
                    const std::vector<detail::XrayLine>& la = detail::fallback_shell_lines(pb, sa);
                    const std::vector<detail::XrayLine>& lb = detail::fallback_shell_lines(pb, sb);
                    for (std::size_t i = 0; i < la.size(); ++i)
                        for (std::size_t j = (sa == sb) ? i : 0; j < lb.size(); ++j) {
                            const double sum = la[i].energy + lb[j].energy;
                            if ((sum >= lo_keV) && (sum <= hi_keV) && (la[i].weight * lb[j].weight > 0.0))
                                sums.push_back(sum);
                        }
                }
            continue;
        }
        for (std::size_t ia = 0; ia < nocc; ++ia) {
            const detail::Occ& x = occ[static_cast<std::size_t>(ord[ia])];
            if (2.0 * es[ia] > hi_keV) break;  // sorted: every later pair is above
            const auto jb = std::lower_bound(es.begin() + static_cast<std::ptrdiff_t>(ia) + 1,
                                             es.end(), lo_keV - x.energy);
            for (auto it = jb; (it != es.end()) && (*it <= hi_keV - x.energy); ++it) {
                const detail::Occ& y =
                    occ[static_cast<std::size_t>(ord[static_cast<std::size_t>(it - es.begin())])];
                if (x.src == y.src) continue;              // mutually exclusive
                if (x.is_annih && y.is_annih) continue;    // one positron's pair
                if (x.is_ec && y.is_ec) continue;          // one capture, one vacancy
                sums.push_back(x.energy + y.energy);
            }
        }
    }
    std::sort(sums.begin(), sums.end());
    std::vector<double> merged;
    for (std::size_t i = 0; i < sums.size();) {
        std::size_t j = i;
        double total = 0.0;
        while ((j < sums.size()) && (sums[j] - sums[i] <= merge_keV)) total += sums[j++];
        merged.push_back(total / static_cast<double>(j - i));
        i = j;
    }
    return merged;
}

}  // namespace ceelo
