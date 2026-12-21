// CascadeSummingProgram.h - coincidence-summing pieces of the analytic cascade engine, repackaged for a caller
// that evaluates them many thousands of times (inside a fit's cost function).
//
// compute_cascade_analytic (AnalyticCascade.h) is the reference: it takes an efficiency provider, looks every
// energy up through a hash memo, locates each window's lines, and enumerates the summing-in pairs with their
// coincident survival.  That is right for a one-off evaluation, and too slow per fit iteration.  Here:
//
//  - SummingOutProgram evaluates the SAME summing-out factor (the exact level-scheme survival expectation) for
//    a fixed list of lines, as a function of the total efficiency at a fixed list of energies.  Every lookup is
//    resolved at construction, the per-branch x-ray line sums are formed once, and one upward pass per branch
//    serves all of its primaries, so an evaluation is a few passes over the transitions.  It also evaluates
//    the engine's coincident survival of chosen photon pairs (the summing-out of a sum peak).
//  - coincidence_sum_pairs lists the photon pairs of one decay whose energies add into an energy range, with the
//    probability the summing-in enumeration gives them - the input a caller needs to model coincidence-sum
//    peaks, or summing-in to a line, itself.
//
// Both are templated on the efficiency scalar (double, or an automatic-differentiation dual number), like the
// engine.

#ifndef CEELO_CASCADE_SUMMING_PROGRAM_H
#define CEELO_CASCADE_SUMMING_PROGRAM_H

#include "cascade/AnalyticCascade.h"

#include <cmath>
#include <memory>
#include <vector>
#include <utility>
#include <algorithm>
#include <stdexcept>

namespace ceelo {

/// A photon pair of one decay branch whose energies add into a requested range.
struct CoincidenceSumPair {
    int branch = -1;           ///< index into AnalyticCascadeModel::branches()
    double energy_a = 0.0;     ///< keV; energy_a <= energy_b
    double energy_b = 0.0;
    /// Pairs emitted per parent decay: branch_weight x P_branch(a and b) x the collinear angular factor W(0) (if
    /// asked for) - the factor for a distant detector; a caller that knows its geometry uses `joint`, `a2` and `a4`.
    double weight = 0.0;
    /// `weight` without the angular factor: the probability, per parent decay, that both are emitted.
    double joint = 0.0;
    /// Emission probability per parent decay of each member's line alone, within its branch (branch_weight x
    /// P_branch(occurrence)); joint / emission_a is P(b | a).
    double emission_a = 0.0;
    double emission_b = 0.0;
    /// Whether each member is a nuclear gamma (or annihilation photon), rather than a relaxation x-ray.
    bool a_is_gamma = false;
    bool b_is_gamma = false;
    /// The members' level-scheme transitions (LevelDag::ts index), or -1.
    int transition_a = -1;
    int transition_b = -1;
    /// The pair's angular-correlation coefficients (two gammas linked in the decay data), else zero: its factor is
    /// g = 1 + a2 <P2(u.v)> + a4 <P4(u.v)> over the two photons' detected directions u, v (AngularCorrelation.h).
    double a2 = 0.0, a4 = 0.0;
};

namespace detail {

/// P_branch(occurrence `o` of branch `b` is emitted), conditional on the branch firing: the single-occurrence
/// analogue of occurrence_pair_joint, and what compute_cascade_analytic weights a window's vacancy x-ray
/// primaries by.  Multiply by DecayCascade::branch_weight for a per-parent-decay probability.
inline double occurrence_marginal(const AnalyticCascadeModel& model, const int b, const Occ& o) {
    const PreparedBranch& pb = model.branches()[static_cast<std::size_t>(b)];
    const DecayCascade& dc = *pb.dc;
    if (!pb.dag.valid) return fallback_marginal(pb, o);  // the pairwise model's
    if (o.residual >= 0) return o.factor;  // residual factors are already absolute
    if (o.trans >= 0) return model.weak_subset_probability(b, {o.trans}) * o.factor;
    if (o.is_ec) {
        if (dc.weak_outcome_law.usable()) {
            const WeakOutcomeKind ec = WeakOutcomeKind::ElectronCapture;
            return model.weak_subset_probability(b, {}, &ec, o.ec_isL ? 2 : 1) * o.factor;
        }
        return (o.ec_isL ? pb.legacy_ec.total_l : pb.legacy_ec.total_k) * o.factor;
    }
    if (o.is_annih) {
        const double pm = dc.weak_outcome_law.usable() ? weak_kind_mass(dc, WeakOutcomeKind::Positron) : 1.0;
        return pm * o.factor;
    }
    return 0.0;
}

}  // namespace detail

/// Every pair of summing-in occurrences (gammas, the K/L x-ray lines of converting transitions and of
/// electron-capture vacancies, 511; for a branch without an accepted level scheme, its members and the lines of
/// its vacancies, joined by its pairwise model - fallback_pair_joint) of one decay branch with
/// lo_keV <= E_a + E_b <= hi_keV and weight > 0 (a rejected branch's pairs of two vacancy lines as one pair per
/// pair of lines, summed over its pairs of vacancies, which share its lines), with
/// exactly the joint probability and (if `apply_angular_correlation`) the collinear angular factor W(0) that
/// compute_cascade_analytic gives the pair when its efficiency provider has no direction moments (no detector
/// geometry; with them, the engine uses the finite-solid-angle factor, AngularCorrelation.h).  Pairs are not otherwise
/// merged.  The engine's coincident-survival factor (no third emission deposits) is efficiency dependent, and so
/// is not part of `weight`.
inline std::vector<CoincidenceSumPair> coincidence_sum_pairs(const AnalyticCascadeModel& model,
                                                             const double lo_keV, const double hi_keV,
                                                             const bool apply_angular_correlation = true) {
    std::vector<CoincidenceSumPair> pairs;
    const std::vector<detail::PreparedBranch>& branches = model.branches();
    for (int b = 0; b < static_cast<int>(branches.size()); ++b) {
        const detail::PreparedBranch& pb = branches[static_cast<std::size_t>(b)];
        const DecayCascade& dc = *pb.dc;
        const std::vector<detail::Occ>& occ = pb.occ;
        const std::vector<int>& ord = pb.ord;
        const std::vector<double>& es = pb.es;
        const std::size_t nocc = ord.size();

        auto wsp = [&](std::initializer_list<int> subset, const WeakOutcomeKind* kind = nullptr,
                       int shell = 0) -> double {
            return model.weak_subset_probability(b, subset, kind, shell);
        };

        // P_branch(occurrence alone): the joint's single-occurrence analogue.
        auto marginal = [&](const detail::Occ& o) -> double { return detail::occurrence_marginal(model, b, o); };

        auto push = [&](const detail::Occ& x0, const detail::Occ& y0, const double J) {
            const bool swap = (y0.energy < x0.energy);  // energy_a <= energy_b
            const detail::Occ& x = swap ? y0 : x0;
            const detail::Occ& y = swap ? x0 : y0;
            double g = 1.0;
            std::pair<double, double> a(0.0, 0.0);
            if (x.member >= 0 && y.member >= 0 && !x.is_annih && !y.is_annih) {
                a = detail::member_link_a2a4(dc, x.member, y.member);
                if (apply_angular_correlation && (a.first != 0.0 || a.second != 0.0))
                    g = angular_correlation_factor_w0(a.first, a.second);
            }
            CoincidenceSumPair p;
            p.branch = b;
            p.energy_a = x.energy;
            p.energy_b = y.energy;
            p.weight = dc.branch_weight * J * g;
            p.joint = dc.branch_weight * J;
            p.emission_a = dc.branch_weight * marginal(x);
            p.emission_b = dc.branch_weight * marginal(y);
            // (a rejected branch's flat x-ray members are members, but not gammas)
            auto is_gamma = [&dc](const detail::Occ& o) {
                return (o.member >= 0)
                       && (dc.members[static_cast<std::size_t>(o.member)].type != CascadeParticleType::Xray);
            };
            p.a_is_gamma = is_gamma(x);
            p.b_is_gamma = is_gamma(y);
            p.transition_a = x.trans;
            p.transition_b = y.trans;
            p.a2 = a.first;
            p.a4 = a.second;
            pairs.push_back(p);
        };

        if (!pb.dag.valid) {
            // A rejected branch, as compute_cascade_analytic takes it: a member or 511 with another or with a
            //  vacancy line one pair at a time; two vacancy lines one line pair at a time, over all the branch's
            //  pairs of vacancies (PreparedBranch::fallback_vv) - not one per pair of vacancies.
            const std::vector<double>& env = pb.fallback_es_nv;
            const std::vector<double>& ev = pb.fallback_es_v;
            for (std::size_t i = 0; i < env.size(); ++i) {
                const detail::Occ& x = occ[static_cast<std::size_t>(pb.fallback_ord_nv[i])];
                const auto later = env.begin() + static_cast<std::ptrdiff_t>(i) + 1;
                for (auto it = std::lower_bound(later, env.end(), lo_keV - x.energy);
                     (it != env.end()) && (*it <= hi_keV - x.energy); ++it) {
                    const detail::Occ& y = occ[static_cast<std::size_t>(
                        pb.fallback_ord_nv[static_cast<std::size_t>(it - env.begin())])];
                    const double J = detail::fallback_pair_joint(pb, x, y);
                    if (J > 0.0) push(x, y, J);
                }
                for (auto it = std::lower_bound(ev.begin(), ev.end(), lo_keV - x.energy);
                     (it != ev.end()) && (*it <= hi_keV - x.energy); ++it) {
                    const detail::Occ& y = occ[static_cast<std::size_t>(
                        pb.fallback_ord_v[static_cast<std::size_t>(it - ev.begin())])];
                    const double J = detail::fallback_pair_joint(pb, x, y);
                    if (J > 0.0) push(x, y, J);
                }
            }
            double emission[4] = {};  // per firing, of each shell
            for (const detail::PreparedBranch::FallbackVacancy& v : pb.fallback_vac)
                for (int sh = 0; sh < 4; ++sh) emission[sh] += detail::fallback_shell_prob(v, sh);
            for (int sa = 0; sa < 4; ++sa)
                for (int sb = sa; sb < 4; ++sb) {
                    const double P = pb.fallback_vv[sa][sb];
                    if (!(P > 0.0)) continue;
                    const std::vector<detail::XrayLine>& la = detail::fallback_shell_lines(pb, sa);
                    const std::vector<detail::XrayLine>& lb = detail::fallback_shell_lines(pb, sb);
                    for (std::size_t i = 0; i < la.size(); ++i)
                        for (std::size_t j = (sa == sb) ? i : 0; j < lb.size(); ++j) {
                            const double sum = la[i].energy + lb[j].energy;
                            if (sum < lo_keV || sum > hi_keV) continue;
                            const double J = la[i].weight * lb[j].weight * P * (((sa == sb) && (i == j)) ? 0.5 : 1.0);
                            if (!(J > 0.0)) continue;
                            CoincidenceSumPair p;
                            p.branch = b;
                            p.energy_a = la[i].energy;
                            p.energy_b = lb[j].energy;
                            p.weight = p.joint = dc.branch_weight * J;
                            p.emission_a = dc.branch_weight * emission[sa] * la[i].weight;
                            p.emission_b = dc.branch_weight * emission[sb] * lb[j].weight;
                            if (p.energy_b < p.energy_a) {
                                std::swap(p.energy_a, p.energy_b);
                                std::swap(p.emission_a, p.emission_b);
                            }
                            pairs.push_back(p);
                        }
                }
            continue;
        }

        for (std::size_t ia = 0; ia < nocc; ++ia) {
            const detail::Occ& x = occ[static_cast<std::size_t>(ord[ia])];
            if (2.0 * es[ia] > hi_keV) break;  // sorted: every later pair is above the range
            const auto jb = std::lower_bound(es.begin() + static_cast<std::ptrdiff_t>(ia) + 1, es.end(),
                                             lo_keV - x.energy);
            for (auto it = jb; (it != es.end()) && (*it <= hi_keV - x.energy); ++it) {
                const detail::Occ& y = occ[static_cast<std::size_t>(ord[static_cast<std::size_t>(it - es.begin())])];
                const double J = detail::occurrence_pair_joint(pb, x, y, wsp);
                if (J > 0.0) push(x, y, J);
            }
        }
    }
    return pairs;
}


/// Where the photons a detector records from the source come from, for the gamma-gamma angular correlation: the
/// Legendre moments q2 = <P2(cos b)>, q4 = <P4(cos b)> of their directions' angle b to the detector axis, at each
/// of SummingOutProgram::energies(), weighted by full-energy detection (fep_*) or by any deposit (tot_*).  For
/// directions axially symmetric about one axis, a correlated pair's factor is
/// g = 1 + a2 q2(a) q2(b) + a4 q4(a) q4(b) - the engine's AngularCorrelation.h with DirectionMoments::axisymmetric
/// (a uniform cone of fractional solid angle f: q2 = c(1+c)/2, q4 = c(1+c)(7c^2-3)/8, c = 1 - 2f).  A null
/// array is the collinear limit, q = 1: the engine's factor when its provider has no direction moments.
template <class T>
struct AxialMoments {
    const T* fep_q2 = nullptr;
    const T* fep_q4 = nullptr;
    const T* tot_q2 = nullptr;
    const T* tot_q4 = nullptr;
};


/// The summing-out factors of a fixed list of lines, as a function of the total (any-deposit) efficiency at a
/// fixed list of energies - compute_cascade_analytic's summing-out, with nothing left to look up.
///
/// A "line" is every emitted gamma (or 511) member within `tolerance_keV` of `energy_keV`, over all branches,
/// and every vacancy x-ray line there - an occurrence of the K or L lines (PreparedBranch::kl / ll, CeeLo's
/// relaxation data, not the decay data's x-ray list) of an electron capture, or of the internal conversion of a
/// level-scheme or residual transition, in a branch with an accepted level scheme - or of a capture or conversion
/// vacancy of a branch without one (PreparedBranch::fallback_vac).  Its factor is the emission-weighted mean of
/// its sources' factors; a line emitted less than AnalyticCascadeOptions::min_line_emission per decay is no
/// line (factor one, emission zero), as for the engine.  (The engine weights the lines of a window by their
/// full-energy efficiencies as well; the two agree for a window of one line energy.)  An x-ray source sums out
/// against everything else its decay emits - compute_cascade_analytic's coincident survival of the lone
/// occurrence: a conversion x-ray is constrained to its transition, as that transition's gamma is; a capture
/// x-ray to the capture (so no positron), and its vacancy's other lines are never coincident; a rejected branch's
/// vacancy sums out pairwise with the branch's members and other vacancies, and its gamma with the partners its
/// links give, its conversion vacancies, and its capture-or-positron alternative (the engine's pairwise model).
///
/// Immutable after construction, so one program may be evaluated from several threads, each with its own
/// Workspace.
class SummingOutProgram {
public:
    struct Line {
        double energy_keV = 0.0;
        double tolerance_keV = 0.0;
    };

    /// Two level-scheme transitions of one branch, whose photons (the transitions' gammas, or the x-rays of
    /// their internal conversion) sum: CoincidenceSumPair::branch / transition_a / transition_b, both >= 0.
    struct Pair {
        int branch = -1;
        int transition_a = -1;
        int transition_b = -1;
    };

    template <class T>
    struct Workspace {
        std::vector<T> f_t, f_ec, down, up, start, residual, transfer, up_no_ec, start_no_ec, f_corr, down_corr, up_corr;
    };

    /// `apply_angular_correlation`: as AnalyticCascadeOptions::apply_angular_correlation - a gamma primary's
    /// summing-out by a gamma linked to it in the decay data is scaled by their angular factor (see evaluate()).
    SummingOutProgram(std::shared_ptr<const AnalyticCascadeModel> model, const std::vector<Line>& lines,
                      const std::vector<Pair>& pairs = {}, const bool apply_angular_correlation = true)
        : model_(std::move(model)), lines_(lines), pairs_(pairs), angular_(apply_angular_correlation) {
        if (!model_) throw std::invalid_argument("SummingOutProgram: null model");
        build();
    }

    /// Sorted, distinct energies (keV) whose total efficiency evaluate() reads.
    const std::vector<double>& energies() const { return energies_; }
    std::size_t num_lines() const { return lines_.size(); }
    std::size_t num_pairs() const { return pairs_.size(); }
    const Line& line(std::size_t i) const { return lines_[i]; }
    /// Emission probability of line `i` per parent decay (0 if nothing emitted matched it; its factor is then 1).
    double line_emission(std::size_t i) const { return line_emission_[i]; }
    /// The part of line_emission(i) that is vacancy x-rays, rather than gamma or 511 members.
    double line_xray_emission(std::size_t i) const { return line_xray_emission_[i]; }
    /// False when a branch emitting line `i` (a gamma, or the x-rays of its vacancies) has no accepted level
    /// graph, so that share of the factor is the engine's flat pairwise form.
    bool line_complete(std::size_t i) const { return line_complete_[i] != 0; }

    /// out[i] = summing-out factor of line i, with tot_eff[k] the total efficiency at energies()[k].  If
    /// `pair_survival` is given, pair_survival[j] = the coincident survival of pair j: the probability that
    /// nothing else emitted with the pair deposits energy (the engine's pair_coincident_survival).
    ///
    /// A gamma primary is removed by a gamma angularly correlated with it with probability eps_tot x g, g over
    /// (primary full-energy, partner any-deposit) directions, from `moments` (null: the collinear limit, as the
    /// engine without direction moments) - per primary, so such a primary gets its own survival passes, as in
    /// the engine's compute_cout.  Pair survivals and x-ray sources have no angular factor.
    template <class T>
    void evaluate(const T* tot_eff, T* out, Workspace<T>& ws, T* pair_survival = nullptr,
                  const AxialMoments<T>* moments = nullptr) const {
        using std::size_t;
        const size_t nlines = lines_.size();
        for (size_t i = 0; i < nlines; ++i) out[i] = T(0.0);

        // The angular factor of a primary (full-energy, energy index ka) and a partner (any deposit, kb).
        auto moment = [](const T* q, const int k) -> T { return q ? q[k] : T(1.0); };
        auto angular_g = [&](const int ka, const int kb, const double a2, const double a4) -> T {
            const T* fq2 = moments ? moments->fep_q2 : nullptr;
            const T* fq4 = moments ? moments->fep_q4 : nullptr;
            const T* tq2 = moments ? moments->tot_q2 : nullptr;
            const T* tq4 = moments ? moments->tot_q4 : nullptr;
            T g = 1.0 + a2 * moment(fq2, ka) * moment(tq2, kb) + a4 * moment(fq4, ka) * moment(tq4, kb);
            if (g < 0.0) g = T(0.0);
            return g;
        };

        if (pair_survival)
            for (size_t j = 0; j < pairs_.size(); ++j) pair_survival[j] = T(1.0);

        for (const Branch& br : branches_) {
            const detail::PreparedBranch& pb = model_->branches()[static_cast<size_t>(br.model_branch)];
            const DecayCascade& dc = *pb.dc;
            const LevelDag& dag = pb.dag;

            T sumK(0.0), sumL[3] = {T(0.0), T(0.0), T(0.0)}, dep_lmix(0.0);
            for (const std::pair<int, double>& ln : br.k_lines) sumK += ln.second * tot_eff[ln.first];
            for (int s = 0; s < 3; ++s) {
                for (const std::pair<int, double>& ln : br.l_lines[s]) sumL[s] += ln.second * tot_eff[ln.first];
                dep_lmix += detail::kLOcc[s] * sumL[s];
            }
            const T et511 = tot_eff[idx511_];

            if (br.valid) {
                const int nts = static_cast<int>(dag.ts.size());
                ws.f_t.assign(static_cast<size_t>(nts), T(1.0));
                for (int i = 0; i < nts; ++i) {
                    const LevelDag::Tr& tr = dag.ts[static_cast<size_t>(i)];
                    const int e = br.trans_energy[static_cast<size_t>(i)];
                    T dep = (e >= 0) ? T(tr.p_gamma * tot_eff[e]) : T(0.0);
                    if (tr.p_icK > 0.0) dep += tr.p_icK * sumK;
                    for (int s = 0; s < 3; ++s)
                        if (tr.p_icL[s] > 0.0) dep += tr.p_icL[s] * sumL[s];
                    ws.f_t[static_cast<size_t>(i)] = 1.0 - dep;
                }
                down_pass(dag, ws.f_t, ws.down);

                const size_t nres = dc.residual_transitions.size();
                ws.residual.assign(nres, T(1.0));
                for (size_t rix = 0; rix < nres; ++rix) {
                    const ResidualTransition& r = dc.residual_transitions[rix];
                    const int e = br.residual_energy[rix];
                    T dep = (e >= 0) ? T(r.p_gamma * tot_eff[e]) : T(0.0);
                    if (r.p_icK > 0.0) dep += r.p_icK * sumK;
                    if (r.p_icL1 > 0.0) dep += r.p_icL1 * sumL[0];
                    if (r.p_icL2 > 0.0) dep += r.p_icL2 * sumL[1];
                    if (r.p_icL3 > 0.0) dep += r.p_icL3 * sumL[2];
                    ws.residual[rix] = T(1.0) - dep;
                }

                if (br.weak) {
                    // Survival of everything above each level, started from the weak-outcome law: each
                    // outcome's own atomic-vacancy (or positron-pair) survival times its mass, at its fed level.
                    if (br.any_scheme_primary) {
                        T pos_survival = 1.0 - 2.0 * et511;
                        if (pos_survival < 0.0) pos_survival = T(0.0);
                        ws.start.assign(static_cast<size_t>(dag.n), T(0.0));
                        for (int l = 0; l < dag.n; ++l) {
                            const StartCoef& c = br.start[static_cast<size_t>(l)];
                            ws.start[static_cast<size_t>(l)] = c.plain - c.ec_k * sumK - c.ec_l * dep_lmix
                                                             + c.positron * pos_survival;
                        }
                        up_pass(dag, ws.f_t, ws.start, ws.up);
                    }
                } else {
                    ws.f_ec.assign(static_cast<size_t>(dag.n), T(1.0));
                    for (int l = 0; l < dag.n; ++l) {
                        const CascadeLevel& lv = dc.level_scheme.levels[static_cast<size_t>(l)];
                        T dep = (lv.feed_ecK > 0.0) ? T(lv.feed_ecK * sumK) : T(0.0);
                        for (int s = 0; s < 3; ++s) dep += lv.feed_ecL * detail::kLOcc[s] * sumL[s];
                        ws.f_ec[static_cast<size_t>(l)] = 1.0 - dep;
                    }
                    if (br.any_scheme_primary) {
                        // LevelDag::survival_up, into the reused vectors.
                        ws.start.assign(static_cast<size_t>(dag.n), T(0.0));
                        for (int l = 0; l < dag.n; ++l)
                            ws.start[static_cast<size_t>(l)] = dag.feed[static_cast<size_t>(l)] * ws.f_ec[static_cast<size_t>(l)];
                        up_pass(dag, ws.f_t, ws.start, ws.up);
                    }
                    if (br.need_up_no_ec) {
                        // The same with no capture vacancy, which a conversion x-ray primary takes as a
                        // separate factor (as the engine's pair survival does).
                        ws.start_no_ec.assign(static_cast<size_t>(dag.n), T(0.0));
                        for (int l = 0; l < dag.n; ++l)
                            ws.start_no_ec[static_cast<size_t>(l)] = T(dag.feed[static_cast<size_t>(l)]);
                        up_pass(dag, ws.f_t, ws.start_no_ec, ws.up_no_ec);
                    }
                }
            }

            T pair511 = 2.0 * et511;  // P(one photon of a back-to-back pair deposits)
            if (pair511 > 1.0) pair511 = T(1.0);

            // The whole-scheme survival seen by a primary that is not a level-scheme transition (an unplaced
            // gamma, a 511): the same for every such primary of the branch, bar whether it is a 511 itself.
            T off_scheme(1.0), off_scheme_annih(1.0);
            if (br.valid && br.any_off_scheme_primary) {
                if (br.weak) {
                    // Survival below a start level drawn from the unknown-start weights.
                    T unknown_start(0.0);
                    double assigned = 0.0;
                    for (int l = 0; l < dag.n; ++l) {
                        const double w = pb.start_w[static_cast<size_t>(l)];
                        if (w == 0.0) continue;
                        unknown_start += w * ws.down[static_cast<size_t>(l)];
                        assigned += w;
                    }
                    unknown_start += std::max(0.0, 1.0 - assigned);

                    T pos_survival = T(1.0 - 2.0 * et511);
                    if (pos_survival < 0.0) pos_survival = T(0.0);
                    T num(0.0), num_annih(0.0);
                    double den = 0.0, den_annih = 0.0;
                    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                        const T so = (o.fed_level >= 0 && o.fed_level < dag.n)
                            ? ws.down[static_cast<size_t>(o.fed_level)] : unknown_start;
                        if (o.kind == WeakOutcomeKind::Positron) {
                            num += o.selected_mass * so * pos_survival;
                            // The detected 511's back-to-back partner points away.
                            num_annih += o.selected_mass * so;
                            den_annih += o.selected_mass;
                        } else if (o.kind == WeakOutcomeKind::ElectronCapture) {
                            num += o.selected_mass * so * (T(1.0) - o.ec_K * sumK - o.ec_L * dep_lmix);
                        } else {
                            num += o.selected_mass * so;
                        }
                        den += o.selected_mass;
                    }
                    if (den > 0.0) off_scheme = num / den;
                    if (den_annih > 0.0) off_scheme_annih = num_annih / den_annih;
                } else {
                    T s_full(0.0);
                    for (int l = 0; l < dag.n; ++l)
                        s_full += dag.feed[static_cast<size_t>(l)] * ws.f_ec[static_cast<size_t>(l)]
                                * ws.down[static_cast<size_t>(l)];
                    const double ep = dc.level_scheme.entry_probability;
                    off_scheme = ep * s_full + (1.0 - ep) * ws.f_ec[0];
                    off_scheme_annih = off_scheme;
                }
            }

            // The survival seen by a capture x-ray primary - the whole scheme below the level the capture fed,
            // with no positron, and the vacancy's own other lines never coincident - per shell (K, then L).
            T capture_survival[2] = {T(1.0), T(1.0)};
            if (br.valid && br.any_capture_primary) {
                if (br.weak) {
                    T unknown_start(0.0);
                    double assigned = 0.0;
                    for (int l = 0; l < dag.n; ++l) {
                        const double w = pb.start_w[static_cast<size_t>(l)];
                        if (w == 0.0) continue;
                        unknown_start += w * ws.down[static_cast<size_t>(l)];
                        assigned += w;
                    }
                    unknown_start += std::max(0.0, 1.0 - assigned);

                    for (int shell = 0; shell < 2; ++shell) {
                        T num(0.0);
                        double den = 0.0;
                        for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                            if (o.kind != WeakOutcomeKind::ElectronCapture) continue;
                            const double w = o.selected_mass * (shell ? o.ec_L : o.ec_K);
                            if (!(w > 0.0)) continue;
                            const T so = (o.fed_level >= 0 && o.fed_level < dag.n)
                                ? ws.down[static_cast<size_t>(o.fed_level)] : unknown_start;
                            num += w * so;
                            den += w;
                        }
                        if (den > 0.0) capture_survival[shell] = num * (1.0 / den);
                    }
                } else {
                    for (int shell = 0; shell < 2; ++shell) {
                        const std::vector<double>& starts = shell ? pb.legacy_ec.l : pb.legacy_ec.k;
                        const double den = shell ? pb.legacy_ec.total_l : pb.legacy_ec.total_k;
                        if (!(den > 0.0)) continue;
                        T s(0.0);
                        for (int l = 0; l < dag.n; ++l)
                            s += starts[static_cast<size_t>(l)] * ws.down[static_cast<size_t>(l)];
                        capture_survival[shell] = s * (1.0 / den);
                    }
                }
            }

            // Every residual transition's survival; a primary that is one divides its own back out.
            T all_residual(1.0);
            if (br.valid)
                for (const T& r : ws.residual) all_residual *= r;

            if (pair_survival && br.valid && !br.pairs.empty()) {
                const T& residual_survival = all_residual;

                // transfer[k*n + l]: probability of going from level l to the k'th target level (a level one
                // of the pairs' transitions leaves) with every transition on the way undetected.  One pass
                // per target level serves every pair that uses it.
                const size_t nl = static_cast<size_t>(dag.n);
                ws.transfer.resize(br.pair_targets.size() * nl);
                for (size_t k = 0; k < br.pair_targets.size(); ++k) {
                    const int target = br.pair_targets[k];
                    T* const to_target = &ws.transfer[k * nl];
                    for (int l = 0; l < dag.n; ++l) {
                        if (l <= target) {
                            to_target[l] = T((l == target) ? 1.0 : 0.0);
                            continue;
                        }
                        T s(0.0);
                        for (int j = dag.out_begin[static_cast<size_t>(l)];
                             j < dag.out_begin[static_cast<size_t>(l) + 1]; ++j) {
                            const LevelDag::Tr& tr = dag.ts[static_cast<size_t>(j)];
                            s += tr.b * ws.f_t[static_cast<size_t>(j)] * to_target[tr.to];
                        }
                        to_target[l] = s;
                    }
                }

                for (const PairProg& pp : br.pairs) {
                    // Survival of every transition but the pair's two, for paths through both, from each
                    // level: down to the upper transition's level, that transition, down to the lower one's
                    // level, it, and on to the bottom (LevelDag::constrained_survival_table, factored so the
                    // passes over the level scheme are shared between pairs).
                    const bool ok = (pp.hi >= 0);
                    const T* const to_hi = ok ? &ws.transfer[static_cast<size_t>(pp.hi_target) * nl] : nullptr;
                    T tail(0.0);
                    if (ok) {
                        const LevelDag::Tr& hi = dag.ts[static_cast<size_t>(pp.hi)];
                        const LevelDag::Tr& lo = dag.ts[static_cast<size_t>(pp.lo)];
                        tail = hi.b * ws.transfer[static_cast<size_t>(pp.lo_target) * nl + static_cast<size_t>(hi.to)]
                               * lo.b * ws.down[static_cast<size_t>(lo.to)];
                    }
                    auto qat = [&](const int level) -> T {
                        return (ok && level >= 0 && level < dag.n) ? T(to_hi[level] * tail) : T(0.0);
                    };

                    T surv(1.0);
                    if (br.weak) {
                        T num(0.0), unknown_start_q(0.0);
                        bool have_unknown_start = false;
                        double den = 0.0;
                        for (const PairOutcome& po : pp.outcomes) {
                            const WeakOutcome& o = dc.weak_outcome_law.outcomes[static_cast<size_t>(po.outcome)];
                            T joint_survival(0.0);
                            if (o.fed_level >= 0 && o.fed_level < dag.n) {
                                joint_survival = qat(o.fed_level);
                            } else {
                                if (!have_unknown_start) {  // the same for every outcome of unknown start
                                    for (int l = 0; l < dag.n; ++l)
                                        if (pb.start_w[static_cast<size_t>(l)] > 0.0)
                                            unknown_start_q += pb.start_w[static_cast<size_t>(l)] * qat(l);
                                    have_unknown_start = true;
                                }
                                joint_survival = unknown_start_q;
                            }
                            T so = joint_survival / po.base;
                            if (o.kind == WeakOutcomeKind::ElectronCapture)
                                so *= 1.0 - o.ec_K * sumK - o.ec_L * dep_lmix;
                            else if (o.kind == WeakOutcomeKind::Positron)
                                so *= 1.0 - pair511;
                            num += po.weight * so;
                            den += po.weight;
                        }
                        surv = residual_survival * ((den > 0.0) ? T(num / den) : T(1.0));
                    } else if (pp.base > 0.0) {
                        T joint_survival(0.0);
                        for (int l = 0; l < dag.n; ++l)
                            if (dag.feed[static_cast<size_t>(l)] > 0.0)
                                joint_survival += dag.feed[static_cast<size_t>(l)] * qat(l);
                        surv = joint_survival / pp.base;
                        if (pp.has_ec) surv *= (1.0 - pp.pec_k * sumK - pp.pec_l * dep_lmix);
                        surv = residual_survival * surv;
                    }
                    pair_survival[static_cast<size_t>(pp.index)] = surv;
                }
            }

            for (const Prim& p : br.prims) {
                T c(1.0);
                if (br.valid) {
                    if (p.xray == XrayKind::Capture) {
                        c = capture_survival[p.ec_isL ? 1 : 0];
                    } else if (p.t >= 0) {
                        const LevelDag::Tr& tr = dag.ts[static_cast<size_t>(p.t)];

                        // Gammas angularly correlated with this (gamma) primary: their survival terms, and the
                        // passes built on them, are its own (the engine's per-primary f_t copy).
                        const std::vector<T>* down = &ws.down;
                        const std::vector<T>* up = &ws.up;
                        if (!p.ang.empty()) {
                            bool corr = false;
                            for (const AngPartner& ap : p.ang) {
                                const T g = angular_g(p.energy, ap.energy, ap.a2, ap.a4);
                                if (g == 1.0) continue;
                                if (!corr) { ws.f_corr = ws.f_t; corr = true; }
                                T& f = ws.f_corr[static_cast<size_t>(ap.t)];
                                f = f - ap.p_gamma * tot_eff[ap.energy] * (g - 1.0);
                                if (f < 0.0) f = T(0.0);
                            }
                            if (corr) {
                                down_pass(dag, ws.f_corr, ws.down_corr);
                                up_pass(dag, ws.f_corr, ws.start, ws.up_corr);
                                down = &ws.down_corr;
                                up = &ws.up_corr;
                            }
                        }

                        if (br.weak) {
                            // (up x b) is the survival-weighted probability of arriving through the primary;
                            // p.reach is the same with every survival set to 1.  A conversion x-ray of the
                            // transition is constrained as its gamma is.
                            c = (p.reach > 0.0)
                                ? T((*up)[static_cast<size_t>(tr.from)] * tr.b * (*down)[static_cast<size_t>(tr.to)]
                                    / p.reach)
                                : T(1.0);
                        } else if (p.xray == XrayKind::Conversion && p.separate_ec) {
                            // The engine's pair survival for the lone transition: the paths through it, with the
                            // capture vacancy above as a mean factor rather than per fed level.
                            c = ws.up_no_ec[static_cast<size_t>(tr.from)] * tr.b * ws.down[static_cast<size_t>(tr.to)]
                                / p.base;
                            c *= (1.0 - p.pec_k * sumK - p.pec_l * dep_lmix);
                        } else {
                            c = dag.survival_out(p.t, *down, *up);
                        }
                    } else {
                        c = p.is_annih ? off_scheme_annih : off_scheme;
                    }
                    if (p.residual < 0) {
                        c *= all_residual;
                    } else {
                        for (size_t rix = 0; rix < ws.residual.size(); ++rix)
                            if (static_cast<int>(rix) != p.residual) c *= ws.residual[rix];
                    }
                }

                // A capture rules out the positron, whose pair a capture x-ray therefore never sums with (a capture
                // vacancy of a rejected branch comes of a weak law, so is under fallback_weak instead).
                if (!br.weak && (p.xray != XrayKind::Capture)) {
                    for (const std::pair<int, double>& ann : br.annih) {
                        if (ann.first == p.m) continue;  // the detected photon's partner points away
                        c *= (1.0 - ann.second * pair511);
                    }
                }

                if (!br.valid) {
                    // A primary of a branch without a level graph: its partners (the engine's compute_cout, or
                    // fallback_vacancy_cout for a vacancy's line).
                    for (const FlatMate& mate : p.flat_mates) {
                        if (mate.a2 != 0.0 || mate.a4 != 0.0)
                            c *= (1.0 - mate.prob * tot_eff[mate.energy] * angular_g(p.energy, mate.energy, mate.a2, mate.a4));
                        else
                            c *= (1.0 - mate.prob * tot_eff[mate.energy]);
                    }
                    // Its coincident vacancies of the branch (detail::fallback_vacancy_given).
                    for (const VacancyProbs& v : p.other_vacancies) {
                        T dep = v.pK * sumK;
                        for (int x = 0; x < 3; ++x) dep += v.pL[x] * sumL[x];
                        c *= (1.0 - dep);
                    }
                    // Its capture-or-positron alternative (weak-outcome law).
                    if (p.fallback_weak) {
                        T dep = br.fb_cap_k * sumK;
                        for (int x = 0; x < 3; ++x) dep += br.fb_cap_l[x] * sumL[x];
                        dep += br.fb_pos * pair511;
                        T w = 1.0 - dep;
                        if (w < 0.0) w = T(0.0);
                        c *= w;
                    }
                }

                out[static_cast<size_t>(p.line)] += p.share * c;
            }
        }

        for (size_t i = 0; i < nlines; ++i)
            if (!(line_emission_[i] > 0.0)) out[i] = T(1.0);
    }

    /// For each line, the first-order loss per unit total efficiency at each energy: with every total efficiency
    /// zero except eps at energies()[k], the line's factor is 1 - coef[line][k] * eps + O(eps^2).  A measure of
    /// which partners matter (and which energies a caller may drop).
    std::vector<std::vector<double>> first_order_coefficients() const {
        const std::size_t nE = energies_.size(), nL = lines_.size();
        std::vector<std::vector<double>> coef(nL, std::vector<double>(nE, 0.0));
        std::vector<double> tot(nE, 0.0), out(nL, 1.0);
        Workspace<double> ws;
        const double eps = 1.0e-6;
        for (std::size_t k = 0; k < nE; ++k) {
            tot[k] = eps;
            evaluate(tot.data(), out.data(), ws);
            tot[k] = 0.0;
            for (std::size_t i = 0; i < nL; ++i) coef[i][k] = (1.0 - out[i]) / eps;
        }
        return coef;
    }

private:
    /// Coefficients of a level's start weight in (1, sumK, dep_lmix, positron survival).
    struct StartCoef { double plain = 0.0, ec_k = 0.0, ec_l = 0.0, positron = 0.0; };

    /// What a vacancy x-ray primary's vacancy came from (None: a gamma or 511 member; Fallback: a vacancy of a
    /// branch without an accepted level scheme, PreparedBranch::fallback_vac).
    enum class XrayKind { None, Conversion, Residual, Capture, Fallback };

    /// A gamma partner angularly correlated with a gamma primary: its transition, energy index, gamma probability
    /// given the transition, and the pair's a2/a4.
    struct AngPartner { int t = -1; int energy = -1; double p_gamma = 0.0, a2 = 0.0, a4 = 0.0; };
    /// A partner of a primary of a branch without a level graph: energy index, P(mate | primary), and the pair's
    /// angular coefficients (zero if uncorrelated).
    struct FlatMate { int energy = -1; double prob = 0.0, a2 = 0.0, a4 = 0.0; };

    /// K and L1-L3 vacancy probabilities of a rejected branch's other vacancy source.
    struct VacancyProbs { double pK = 0.0, pL[3] = {0.0, 0.0, 0.0}; };

    struct Prim {
        int line = -1;
        int m = -1, t = -1;        ///< m = -1 for an x-ray; t its converting transition, if any
        double share = 0.0;        ///< p_emit / (the line's total emission)
        double reach = 0.0;        ///< weak law, t >= 0: P_branch(the primary's transition is passed)
        int residual = -1;         ///< the primary's own residual transition, or -1
        bool is_annih = false;
        XrayKind xray = XrayKind::None;
        bool ec_isL = false;       ///< capture x-ray: of an L (rather than K) vacancy
        /// No weak law, conversion x-ray with a capture vacancy above its transition: the engine's pair
        /// survival takes the vacancy as the factor (1 - pec_k sumK - pec_l dep_lmix), with base the
        /// probability the transition is passed.
        bool separate_ec = false;
        double base = 0.0, pec_k = 0.0, pec_l = 0.0;
        int energy = -1;                               ///< a gamma primary: its energy index (for its moments)
        std::vector<AngPartner> ang;                   ///< a gamma primary on a transition: correlated partners
        std::vector<FlatMate> flat_mates;              ///< no level graph: its partners
        std::vector<VacancyProbs> other_vacancies;     ///< no level graph: the branch's vacancies coincident with it
        bool fallback_weak = false;                    ///< no level graph: under Branch::fb_* (no 511, no capture)
    };

    /// A weak outcome that can produce both transitions of a pair.
    struct PairOutcome {
        int outcome = -1;
        double base = 0.0;    ///< P(both transitions passed | the outcome)
        double weight = 0.0;  ///< the outcome's mass x base
    };

    struct PairProg {
        int index = -1;       ///< position in the caller's pair list
        int ta = -1, tb = -1;
        int hi = -1, lo = -1;               ///< ta and tb, the one leaving the higher level first; -1 if invalid
        int hi_target = -1, lo_target = -1; ///< positions in Branch::pair_targets of the levels they leave
        std::vector<PairOutcome> outcomes;  ///< weak law
        double base = 0.0;                  ///< no weak law: P(both transitions passed)
        bool has_ec = false;                ///< no weak law: the EC-feed vacancy above the pair
        double pec_k = 0.0, pec_l = 0.0;
    };

    struct Branch {
        int model_branch = -1;
        bool valid = false, weak = false, any_scheme_primary = false, any_off_scheme_primary = false;
        bool any_capture_primary = false, need_up_no_ec = false;
        std::vector<PairProg> pairs;
        std::vector<int> pair_targets;      ///< the distinct levels the pairs' transitions leave
        std::vector<std::pair<int, double>> k_lines, l_lines[3];  ///< (energy index, weight)
        std::vector<int> trans_energy;      ///< per transition: energy index of its gamma, or -1
        std::vector<int> residual_energy;   ///< per residual transition, likewise
        std::vector<StartCoef> start;       ///< per level (weak law)
        std::vector<std::pair<int, double>> annih;  ///< legacy 511 members: (member, min(1, intensity))
        /// No level graph, but a weak-outcome law: the capture's K and L1-L3 vacancy probabilities and P(positron),
        /// alternatives a member primary sums out with (PreparedBranch::fallback_capture / fallback_positron).
        double fb_cap_k = 0.0, fb_cap_l[3] = {0.0, 0.0, 0.0}, fb_pos = 0.0;
        std::vector<Prim> prims;
    };

    /// LevelDag::survival_down, into a vector that is reused.
    template <class T>
    static void down_pass(const LevelDag& dag, const std::vector<T>& f_t, std::vector<T>& down) {
        down.assign(static_cast<std::size_t>(dag.n), T(1.0));
        for (int l = 1; l < dag.n; ++l) {  // low -> high: children first
            const int begin = dag.out_begin[static_cast<std::size_t>(l)];
            const int end = dag.out_begin[static_cast<std::size_t>(l) + 1];
            if (begin == end) continue;  // terminal: stays 1
            T s(0.0);
            for (int i = begin; i < end; ++i) {
                const LevelDag::Tr& tr = dag.ts[static_cast<std::size_t>(i)];
                s += tr.b * f_t[static_cast<std::size_t>(i)] * down[static_cast<std::size_t>(tr.to)];
            }
            down[static_cast<std::size_t>(l)] = s;
        }
    }

    /// up[l] = start[l] + sum over transitions i arriving at l of up[from_i] * b_i * f_t[i]: LevelDag::survival_up
    /// with an arbitrary start vector.
    template <class T>
    static void up_pass(const LevelDag& dag, const std::vector<T>& f_t, const std::vector<T>& start,
                        std::vector<T>& up) {
        up.assign(static_cast<std::size_t>(dag.n), T(0.0));
        for (int l = dag.n - 1; l >= 0; --l) {
            T s = start[static_cast<std::size_t>(l)];
            for (int k = dag.in_begin[static_cast<std::size_t>(l)]; k < dag.in_begin[static_cast<std::size_t>(l) + 1]; ++k) {
                const int i = dag.in_tr[static_cast<std::size_t>(k)];
                const LevelDag::Tr& tr = dag.ts[static_cast<std::size_t>(i)];
                s += up[static_cast<std::size_t>(tr.from)] * tr.b * f_t[static_cast<std::size_t>(i)];
            }
            up[static_cast<std::size_t>(l)] = s;
        }
    }

    int energy_index(const double energy) const {
        const auto pos = std::lower_bound(energies_.begin(), energies_.end(), energy);
        if (pos == energies_.end() || *pos != energy)
            throw std::logic_error("SummingOutProgram: energy not indexed");
        return static_cast<int>(pos - energies_.begin());
    }

    void build() {
        using std::size_t;
        const std::vector<detail::PreparedBranch>& all = model_->branches();
        line_emission_.assign(lines_.size(), 0.0);
        line_xray_emission_.assign(lines_.size(), 0.0);
        line_complete_.assign(lines_.size(), 1);

        // The lines an emission at `energy` belongs to: each line is its own window, as each of the engine's
        // windows is, so lines closer than their tolerances share the emissions between them.
        std::vector<int> in_lines;
        auto lines_of = [this, &in_lines](const double energy) -> const std::vector<int>& {
            in_lines.clear();
            for (size_t i = 0; i < lines_.size(); ++i)
                if (std::abs(energy - lines_[i].energy_keV) <= lines_[i].tolerance_keV)
                    in_lines.push_back(static_cast<int>(i));
            return in_lines;
        };

        // Pass 1: the primaries of each branch (as compute_cascade_analytic locates a window's lines).
        struct Found { int b, m, t, line; double p_emit; int occ; int fvac = -1; };
        std::vector<Found> found;
        for (int b = 0; b < static_cast<int>(all.size()); ++b) {
            const detail::PreparedBranch& pb = all[static_cast<size_t>(b)];
            const DecayCascade& dc = *pb.dc;
            const LevelDag& dag = pb.dag;
            for (int m = 0; m < static_cast<int>(dc.members.size()); ++m) {
                const CascadeMember& mem = dc.members[static_cast<size_t>(m)];
                if (lines_of(mem.energy_keV).empty()) continue;
                const int t = dag.valid ? dag.transition_of(m) : -1;
                double member_prob = mem.intensity;
                const int residual = (t < 0) ? pb.member_residual[static_cast<size_t>(m)] : -1;
                if (residual >= 0)
                    member_prob = dc.residual_transitions[static_cast<size_t>(residual)].p_gamma;
                else if (t < 0 && mem.type == CascadeParticleType::Annih511 && dc.weak_outcome_law.usable())
                    member_prob = 2.0 * detail::weak_kind_mass(dc, WeakOutcomeKind::Positron);
                else if (t < 0 && mem.type == CascadeParticleType::Annih511)
                    member_prob *= 2.0;
                const double p_emit = (t >= 0)
                    ? dc.branch_weight * model_->weak_subset_probability(b, {t}) * dag.ts[static_cast<size_t>(t)].p_gamma
                    : dc.branch_weight * member_prob;
                if (p_emit <= 0.0) continue;
                for (const int line : in_lines) {
                    found.push_back({b, m, t, line, p_emit, -1});
                    line_emission_[static_cast<size_t>(line)] += p_emit;
                    if (!dag.valid) line_complete_[static_cast<size_t>(line)] = 0;
                }
            }

            // Vacancy x-ray lines are not members - the engine expands them from the daughter's relaxation
            // data into the summing-in occurrences - so a line at one is found among those: each capture,
            // conversion and residual-conversion source of it.  A rejected level scheme has no occurrences;
            // its capture and conversion vacancies (PreparedBranch::fallback_vac) emit the line all the same,
            // and sum out pairwise, as its gammas do.
            if (!dag.valid) {
                for (int sv = 0; sv < static_cast<int>(pb.fallback_vac.size()); ++sv) {
                    const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<size_t>(sv)];
                    auto add_lines = [&](const std::vector<detail::XrayLine>& xlines, const double p_vac) {
                        if (!(p_vac > 0.0)) return;
                        for (const detail::XrayLine& ln : xlines) {
                            const double p_emit = dc.branch_weight * p_vac * ln.weight;
                            if (!(p_emit > 0.0)) continue;
                            for (const int line : lines_of(ln.energy)) {
                                found.push_back({b, -1, -1, line, p_emit, -1, sv});
                                line_emission_[static_cast<size_t>(line)] += p_emit;
                                line_xray_emission_[static_cast<size_t>(line)] += p_emit;
                                line_complete_[static_cast<size_t>(line)] = 0;
                            }
                        }
                    };
                    add_lines(pb.kl, v.pK);
                    for (int x = 0; x < 3; ++x) add_lines(pb.ll[x], v.pL[x]);
                }
                continue;
            }
            for (const int oi : pb.ord) {
                const detail::Occ& o = pb.occ[static_cast<size_t>(oi)];
                if (o.member >= 0 || o.is_annih) continue;  // gammas and 511s are members, above
                if (lines_of(o.energy).empty()) continue;
                const double p_emit = dc.branch_weight * detail::occurrence_marginal(*model_, b, o);
                if (!(p_emit > 0.0)) continue;
                for (const int line : in_lines) {
                    found.push_back({b, -1, o.trans, line, p_emit, oi});
                    line_emission_[static_cast<size_t>(line)] += p_emit;
                    line_xray_emission_[static_cast<size_t>(line)] += p_emit;
                }
            }
        }

        // A line emitted less than the engine's AnalyticCascadeOptions::min_line_emission per decay is no line
        // (the engine's window comes back not found): its factor is one.
        {
            const double min_emission = AnalyticCascadeOptions().min_line_emission;
            std::vector<char> dropped(lines_.size(), 0);
            for (size_t i = 0; i < lines_.size(); ++i) {
                if (line_emission_[i] > 0.0 && line_emission_[i] < min_emission) {
                    dropped[i] = 1;
                    line_emission_[i] = line_xray_emission_[i] = 0.0;
                    line_complete_[i] = 1;
                }
            }
            found.erase(std::remove_if(found.begin(), found.end(),
                                       [&dropped](const Found& f) { return dropped[static_cast<size_t>(f.line)] != 0; }),
                        found.end());
        }

        // Pass 2: every energy the branches with a primary (or a pair) can deposit at.
        std::vector<char> used(all.size(), 0);
        for (const Found& f : found) used[static_cast<size_t>(f.b)] = 1;
        for (const Pair& pr : pairs_) {
            if (pr.branch < 0 || static_cast<size_t>(pr.branch) >= all.size())
                throw std::invalid_argument("SummingOutProgram: pair branch out of range");
            const LevelDag& dag = all[static_cast<size_t>(pr.branch)].dag;
            const int nts = dag.valid ? static_cast<int>(dag.ts.size()) : 0;
            if (pr.transition_a < 0 || pr.transition_a >= nts || pr.transition_b < 0 || pr.transition_b >= nts)
                throw std::invalid_argument("SummingOutProgram: pair transition out of range");
            used[static_cast<size_t>(pr.branch)] = 1;
        }
        std::vector<double> energies;
        energies.push_back(detail::kAnnih511);
        for (size_t b = 0; b < all.size(); ++b) {
            if (!used[b]) continue;
            const detail::PreparedBranch& pb = all[b];
            for (const CascadeMember& mem : pb.dc->members) energies.push_back(mem.energy_keV);
            for (const detail::XrayLine& ln : pb.kl) energies.push_back(ln.energy);
            for (int s = 0; s < 3; ++s)
                for (const detail::XrayLine& ln : pb.ll[s]) energies.push_back(ln.energy);
        }
        std::sort(energies.begin(), energies.end());
        energies.erase(std::unique(energies.begin(), energies.end()), energies.end());
        energies_ = std::move(energies);
        idx511_ = energy_index(detail::kAnnih511);

        // Pass 3: the per-branch tables.
        for (int b = 0; b < static_cast<int>(all.size()); ++b) {
            if (!used[static_cast<size_t>(b)]) continue;
            const detail::PreparedBranch& pb = all[static_cast<size_t>(b)];
            const DecayCascade& dc = *pb.dc;
            const LevelDag& dag = pb.dag;
            const size_t nmem = dc.members.size();

            Branch br;
            br.model_branch = b;
            br.valid = dag.valid;
            br.weak = dc.weak_outcome_law.usable();
            for (const detail::XrayLine& ln : pb.kl) br.k_lines.emplace_back(energy_index(ln.energy), ln.weight);
            for (int s = 0; s < 3; ++s)
                for (const detail::XrayLine& ln : pb.ll[s])
                    br.l_lines[s].emplace_back(energy_index(ln.energy), ln.weight);

            auto member_energy_index = [&](const int member) -> int {
                if (member < 0 || static_cast<size_t>(member) >= nmem) return -1;
                return energy_index(dc.members[static_cast<size_t>(member)].energy_keV);
            };

            if (dag.valid) {
                br.trans_energy.reserve(dag.ts.size());
                for (const LevelDag::Tr& tr : dag.ts) br.trans_energy.push_back(member_energy_index(tr.gamma_member));
                for (const ResidualTransition& r : dc.residual_transitions)
                    br.residual_energy.push_back(member_energy_index(r.gamma_member));

                if (br.weak) {
                    br.start.assign(static_cast<size_t>(dag.n), StartCoef());
                    auto add = [&](const WeakOutcome& o, const int level, const double mass) {
                        StartCoef& c = br.start[static_cast<size_t>(level)];
                        if (o.kind == WeakOutcomeKind::ElectronCapture) {
                            c.plain += mass;
                            c.ec_k += mass * o.ec_K;
                            c.ec_l += mass * o.ec_L;
                        } else if (o.kind == WeakOutcomeKind::Positron) {
                            c.positron += mass;
                        } else {
                            c.plain += mass;
                        }
                    };
                    for (const WeakOutcome& o : dc.weak_outcome_law.outcomes) {
                        if (o.fed_level >= 0 && o.fed_level < dag.n) {
                            add(o, o.fed_level, o.selected_mass);
                        } else {
                            for (int l = 0; l < dag.n; ++l)
                                if (pb.start_w[static_cast<size_t>(l)] > 0.0)
                                    add(o, l, o.selected_mass * pb.start_w[static_cast<size_t>(l)]);
                        }
                    }
                }
            }

            if (!br.weak) {
                for (int mm = 0; mm < static_cast<int>(nmem); ++mm)
                    if (dc.members[static_cast<size_t>(mm)].type == CascadeParticleType::Annih511)
                        br.annih.emplace_back(mm, std::min(1.0, dc.members[static_cast<size_t>(mm)].intensity));
            } else if (!dag.valid) {
                if (pb.fallback_capture >= 0) {
                    const detail::PreparedBranch::FallbackVacancy& v =
                        pb.fallback_vac[static_cast<size_t>(pb.fallback_capture)];
                    br.fb_cap_k = v.pK;
                    for (int x = 0; x < 3; ++x) br.fb_cap_l[x] = v.pL[x];
                }
                br.fb_pos = pb.fallback_positron;
            }

            for (const Found& f : found) {
                if (f.b != b) continue;
                Prim p;
                p.line = f.line;
                p.m = f.m;
                p.t = f.t;
                p.share = f.p_emit / line_emission_[static_cast<size_t>(f.line)];

                if (f.fvac >= 0) {
                    // A vacancy x-ray of a branch without an accepted level scheme, as fallback_vacancy_cout: the
                    // members and other vacancies at their probabilities given the vacancy, and - unless it is the
                    // capture's - the capture-or-positron alternative (without a weak law, the 511s: Branch::annih).
                    const detail::FallbackSrc self{-1, f.fvac};
                    p.xray = XrayKind::Fallback;
                    const auto mate = [&](const int mm) {
                        const double pm = detail::fallback_member_given(pb, self, mm);
                        if (pm > 0.0)
                            p.flat_mates.push_back({energy_index(dc.members[static_cast<size_t>(mm)].energy_keV), pm});
                    };
                    const auto vacancy = [&](const int s) {
                        const double k = detail::fallback_vacancy_given(pb, self, s);
                        const detail::PreparedBranch::FallbackVacancy& o = pb.fallback_vac[static_cast<size_t>(s)];
                        if (k > 0.0)
                            p.other_vacancies.push_back({k * o.pK, {k * o.pL[0], k * o.pL[1], k * o.pL[2]}});
                    };
                    detail::fallback_visit_partners(pb, detail::fallback_anchor_row(pb, self), mate, vacancy);
                    p.fallback_weak = br.weak && !pb.fallback_vac[static_cast<size_t>(f.fvac)].is_ec;
                    br.prims.push_back(std::move(p));
                    continue;
                }//if( a rejected branch's vacancy x-ray )

                if (f.occ >= 0) {
                    // A vacancy x-ray (only found in a branch with an accepted level scheme).
                    const detail::Occ& o = pb.occ[static_cast<size_t>(f.occ)];
                    p.residual = o.residual;
                    if (o.is_ec) {
                        p.xray = XrayKind::Capture;
                        p.ec_isL = o.ec_isL;
                        p.t = -1;
                        br.any_capture_primary = true;
                    } else if (o.trans >= 0) {
                        p.xray = XrayKind::Conversion;
                        br.any_scheme_primary = true;
                        if (br.weak) {
                            p.reach = model_->weak_subset_probability(b, {o.trans});
                        } else {
                            p.base = dag.pass(o.trans);
                            if (p.base > 0.0) {
                                p.pec_k = dag.up_reach_ec(o.trans, dc.level_scheme, false) / p.base;
                                p.pec_l = dag.up_reach_ec(o.trans, dc.level_scheme, true) / p.base;
                            }
                            // Without a capture vacancy above the transition, this is the gamma's own form.
                            p.separate_ec = (p.base > 0.0) && ((p.pec_k != 0.0) || (p.pec_l != 0.0));
                            br.need_up_no_ec = (br.need_up_no_ec || p.separate_ec);
                        }
                    } else {
                        p.xray = XrayKind::Residual;
                        br.any_off_scheme_primary = true;
                    }
                    br.prims.push_back(std::move(p));
                    continue;
                }//if( a vacancy x-ray )

                p.residual = pb.member_residual[static_cast<size_t>(f.m)];
                p.is_annih = (dc.members[static_cast<size_t>(f.m)].type == CascadeParticleType::Annih511);
                p.energy = energy_index(dc.members[static_cast<size_t>(f.m)].energy_keV);
                if (dag.valid && f.t >= 0) {
                    br.any_scheme_primary = true;
                    if (br.weak) p.reach = model_->weak_subset_probability(b, {f.t});
                    // The gammas of other transitions that the decay data correlate with this one (as the
                    // engine's compute_cout scans them).
                    if (angular_ && !p.is_annih) {
                        for (int i = 0; i < static_cast<int>(dag.ts.size()); ++i) {
                            const LevelDag::Tr& tr = dag.ts[static_cast<size_t>(i)];
                            if (i == f.t || tr.gamma_member < 0 || static_cast<size_t>(tr.gamma_member) >= nmem
                                || !(tr.p_gamma > 0.0))
                                continue;
                            const std::pair<double, double> a = detail::member_link_a2a4(dc, f.m, tr.gamma_member);
                            if (a.first == 0.0 && a.second == 0.0) continue;
                            p.ang.push_back({i, energy_index(dc.members[static_cast<size_t>(tr.gamma_member)].energy_keV),
                                             tr.p_gamma, a.first, a.second});
                        }
                    }
                } else if (dag.valid) {
                    br.any_off_scheme_primary = true;
                }
                if (!dag.valid) {
                    const CascadeMember& primary = dc.members[static_cast<size_t>(f.m)];
                    for (int mm = 0; mm < static_cast<int>(nmem); ++mm) {
                        const CascadeMember& mate = dc.members[static_cast<size_t>(mm)];
                        if (mm == f.m || mate.type == CascadeParticleType::Annih511) continue;
                        const double pmate = cascade_linked_partner_prob(dc, static_cast<size_t>(f.m), static_cast<size_t>(mm));
                        const std::pair<double, double> a = (angular_ && !p.is_annih)
                            ? detail::member_link_a2a4(dc, f.m, mm) : std::pair<double, double>(0.0, 0.0);
                        p.flat_mates.push_back({energy_index(mate.energy_keV), pmate, a.first, a.second});
                    }
                    if (primary.self_pair_prob > 0.0 && primary.intensity > 0.0)
                        p.flat_mates.push_back({energy_index(primary.energy_keV),
                                                std::min(1.0, 2.0 * primary.self_pair_prob / primary.intensity),
                                                0.0, 0.0});
                    // The branch's conversion vacancies, and its capture-or-positron alternative, as the engine.
                    const detail::FallbackSrc self{f.m, -1};
                    for (int s = 0; s < static_cast<int>(pb.fallback_vac.size()); ++s) {
                        const detail::PreparedBranch::FallbackVacancy& v = pb.fallback_vac[static_cast<size_t>(s)];
                        if (v.is_ec) continue;
                        const double k = detail::fallback_vacancy_given(pb, self, s);
                        if (k > 0.0)
                            p.other_vacancies.push_back({k * v.pK, {k * v.pL[0], k * v.pL[1], k * v.pL[2]}});
                    }
                    p.fallback_weak = br.weak && !p.is_annih;
                }
                br.prims.push_back(std::move(p));
            }

            for (size_t j = 0; j < pairs_.size(); ++j) {
                const Pair& pr = pairs_[j];
                if (pr.branch != b) continue;
                PairProg pp;
                pp.index = static_cast<int>(j);
                pp.ta = pr.transition_a;
                pp.tb = pr.transition_b;
                const int num_trans = static_cast<int>(dag.ts.size());
                if (pp.ta >= 0 && pp.ta < num_trans && pp.tb >= 0 && pp.tb < num_trans) {
                    const bool b_first = dag.ts[static_cast<size_t>(pp.tb)].from > dag.ts[static_cast<size_t>(pp.ta)].from;
                    pp.hi = b_first ? pp.tb : pp.ta;
                    pp.lo = b_first ? pp.ta : pp.tb;
                    auto target_of = [&br](const int level) -> int {
                        for (size_t k = 0; k < br.pair_targets.size(); ++k)
                            if (br.pair_targets[k] == level) return static_cast<int>(k);
                        br.pair_targets.push_back(level);
                        return static_cast<int>(br.pair_targets.size()) - 1;
                    };
                    pp.hi_target = target_of(dag.ts[static_cast<size_t>(pp.hi)].from);
                    pp.lo_target = target_of(dag.ts[static_cast<size_t>(pp.lo)].from);
                }
                const std::vector<int> defs{pp.ta, pp.tb};
                if (br.weak) {
                    const std::vector<WeakOutcome>& outcomes = dc.weak_outcome_law.outcomes;
                    for (int o = 0; o < static_cast<int>(outcomes.size()); ++o) {
                        const double base = detail::weak_outcome_reach_sw(dag, outcomes[static_cast<size_t>(o)],
                                                                          defs, pb.start_w);
                        const double weight = outcomes[static_cast<size_t>(o)].selected_mass * base;
                        if (weight > 0.0) pp.outcomes.push_back({o, base, weight});
                    }
                } else {
                    pp.base = dag.n_subset_joint(defs);
                    const int a_hi = (dag.ts[static_cast<size_t>(pp.tb)].from > dag.ts[static_cast<size_t>(pp.ta)].from)
                                         ? pp.tb : pp.ta;
                    const double pass_hi = dag.pass(a_hi);
                    if (pass_hi > 0.0) {
                        pp.has_ec = true;
                        pp.pec_k = dag.up_reach_ec(a_hi, dc.level_scheme, false) / pass_hi;
                        pp.pec_l = dag.up_reach_ec(a_hi, dc.level_scheme, true) / pass_hi;
                    }
                }
                br.pairs.push_back(std::move(pp));
            }
            branches_.push_back(std::move(br));
        }
    }

    std::shared_ptr<const AnalyticCascadeModel> model_;
    std::vector<Line> lines_;
    std::vector<Pair> pairs_;
    bool angular_ = true;
    std::vector<double> energies_;
    int idx511_ = 0;
    std::vector<double> line_emission_, line_xray_emission_;
    std::vector<char> line_complete_;
    std::vector<Branch> branches_;
};

}  // namespace ceelo

#endif  // CEELO_CASCADE_SUMMING_PROGRAM_H
