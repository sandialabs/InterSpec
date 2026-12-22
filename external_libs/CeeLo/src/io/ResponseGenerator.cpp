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

/// @file ResponseGenerator.cpp
/// @brief MC generation driver for DetectorResponse (see ResponseGenerator.h).

#include "io/ResponseGenerator.h"

#include "cross_sections/CrossSectionData.h"
#include "efficiency/EfficiencyCalculator.h"
#include "io/LowDiscrepancy.h"
#include "io/EfficiencyTransfer.h"  // kTotalScatterInRecapture

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <thread>

namespace ceelo {

namespace {

constexpr double kPi = 3.14159265358979323846;

// Deterministic per-node seed (never 0); stage separates scan families.
uint64_t node_seed(uint64_t base, uint32_t stage, uint32_t node) {
    uint64_t s = base * 0x9E3779B97F4A7C15ULL;
    s ^= (uint64_t)stage << 40;
    s ^= (uint64_t)node;
    s ^= s >> 30;
    s *= 0xBF58476D1CE4E5B9ULL;
    s ^= s >> 27;
    return s | 1ULL;
}

// Per-node termination budget + batch sizing from the generation options.
// The CPU cap is the real, load-invariant budget; the wall cap is only a
// stuck-run backstop. The first merged wave is threads * batch_size events,
// so tie the batch size to min_events -- cheap low-E nodes previously
// overshot min_events ~5x through first-wave granularity.
void apply_node_budget(SimulationConfig& cfg, const GenerationOptions& opts,
                       double target_prec) {
    cfg.termination.target_fep_rel_precision = target_prec;
    cfg.termination.max_events = opts.max_events_per_node;
    cfg.termination.max_cpu_seconds = opts.max_cpu_seconds_per_node;
    const unsigned threads = opts.num_threads
        ? opts.num_threads
        : std::max(1u, std::thread::hardware_concurrency());
    if (opts.max_cpu_seconds_per_node > 0.0)
        cfg.termination.max_wall_seconds =
            10.0 * opts.max_cpu_seconds_per_node / threads;
    cfg.termination.min_events = opts.min_events_per_node;
    cfg.num_threads = opts.num_threads;
    cfg.batch_size = std::max<uint64_t>(
        2000, opts.min_events_per_node / std::max(1u, threads));
}

/// A back node whose MC relative uncertainty exceeds this is treated as unmeasured (held from a
/// neighbour, 100% sigma) - see the side & back stage of generate().
constexpr double kMaxBackNodeRelSigma = 0.5;

/// Stage id of the back-incidence scan (see GenerationOptions::back_coverage).
constexpr uint32_t kBackStage = 4;

/// The back-incidence angles (degrees past the axis, so > 90) of a coverage level.
std::vector<double> back_coverage_thetas(const GenerationOptions::BackCoverage level) {
    switch (level) {
        case GenerationOptions::BackCoverage::None:
            return {};
        case GenerationOptions::BackCoverage::Coarse:
            return {93.0, 100.0, 115.0, 135.0, 155.0, 180.0};
        case GenerationOptions::BackCoverage::Fine:
            return {92.0, 96.0, 100.0, 107.0, 115.0, 125.0, 135.0, 145.0, 155.0, 167.0, 180.0};
    }
    return {};
}

/// Stage id of the side & back near-field scan (GenerationOptions::back_near_field).
constexpr uint32_t kBackNearStage = 5;

/// The angles of the side & back near-field table: those of the far-field back scan, plus the
/// direction of the crystal's back rim when no angle lies within 4 degrees of it.  Close beside the
/// detector the near field changes sharply as a source passes the crystal's back end (measured +8%
/// at the rim of a 6.5 x 5 cm HPGe, 2026-11); interpolating across it from 135 and 155 degrees
/// missed it, while detectors whose rim fell within 2 degrees of a node were within ~2.5%.
std::vector<double> back_near_thetas(const GeometryDescriptor& gd,
                                     const GenerationOptions::BackCoverage level) {
    std::vector<double> thetas = back_coverage_thetas(level);
    if (thetas.empty() || gd.dimensions_cm.empty())
        return thetas;
    const double rim_deg = 180.0 - std::atan2(gd.dimensions_cm.front(), gd.dimensions_cm.back())
                                   * 180.0 / kPi;   // the radius (or x half-width) over the length
    bool near_node = false;
    for (const double th : thetas)
        near_node = near_node || (std::fabs(th - rim_deg) < 4.0);
    if (!near_node && (rim_deg > 90.0) && (rim_deg < 180.0)) {
        thetas.push_back(rim_deg);
        std::sort(thetas.begin(), thetas.end());
    }
    return thetas;
}

/// The side & back near-field lattice of a run - empty when it measures none.  Shared by
/// plan_nodes() and generate(), so the plan is what runs.
struct BackNearLattice {
    std::vector<double> thetas_deg;     ///< past the axis (> 90), as back_coverage_thetas
    std::vector<double> clearances_cm;  ///< MC rows: clearance past the body, ascending
    double body_depth_cm = 0.0;         ///< the assumed body (0: the housing as described)
    double anchor_d_cm = 0.0;           ///< the ln N = 0 row, on the table's a + clearance axis
    int n_positions() const { return static_cast<int>(thetas_deg.size() * clearances_cm.size()); }
};

BackNearLattice back_near_lattice(const GeometryDescriptor& gd, const GenerationOptions& o) {
    const std::vector<double> far_thetas = back_coverage_thetas(o.back_coverage);
    if (far_thetas.empty() || !o.back_near_field || o.transfer_mode || o.closed_loop
        || (o.profile == ResponseProfile::FarField))
        return BackNearLattice{};

    const double a = gd.transverse_half_extent();
    const double d_far = std::max(o.far_distance_a * a, 10.0);
    const GeometryDescriptor::Envelope described = gd.outer_envelope();

    // The far-field back nodes (phi = 0), placed as generate()'s side & back scan places them.
    std::vector<Eigen::Vector3d> far_nodes;
    for (const double th : far_thetas) {
        const Eigen::Vector3d u = source_position(1.0, std::cos(th * kPi / 180.0));
        far_nodes.push_back(std::max(d_far, described.exit_distance_cm(u) + a) * u);
    }

    // The assumed body, unless it would swallow one of those nodes (a detector too small for it).
    BackNearLattice lat;
    lat.body_depth_cm = std::max(0.0, o.back_body_depth_cm);
    GeometryDescriptor::Envelope body = described;
    body.z_max_cm = std::max(body.z_max_cm, lat.body_depth_cm);
    ConvexSolid outside = body.solid();
    const auto clearance = [&outside](const Eigen::Vector3d& p) {
        return (p - outside.project(p)).norm();
    };
    for (const Eigen::Vector3d& p : far_nodes) {
        if (!(clearance(p) > 0.0)) {
            lat.body_depth_cm = 0.0;
            outside = described.solid();
            break;
        }
    }

    // ln N is 0 where the back eta table was measured - the far nodes - so the anchor row sits at
    //  the nearest of them; the MC rows stay well inside it (a long detector loses its outer ones).
    double c_far = std::numeric_limits<double>::infinity();
    for (const Eigen::Vector3d& p : far_nodes)
        c_far = std::min(c_far, clearance(p));
    lat.anchor_d_cm = a + c_far;
    const std::vector<double> c_over_a = (o.profile == ResponseProfile::Contact)
        ? std::vector<double>{0.05, 0.12, 0.3, 0.6, 1.0, 1.5, 2.2, 3.3}
        : std::vector<double>{0.05, 0.3, 1.0, 2.0};
    for (const double c : c_over_a)
        if (1.3 * a * (1.0 + c) <= lat.anchor_d_cm)
            lat.clearances_cm.push_back(c * a);
    if (lat.clearances_cm.empty())
        return BackNearLattice{};
    lat.thetas_deg = back_near_thetas(gd, o.back_coverage);
    return lat;
}

// Per-node target FEP precision: the graded map when set, else the scalar.
// Null map => exactly the historical scalar path (bit-identical goldens).
double resolve_node_precision(const GenerationOptions& opts, uint32_t stage,
                              double E_keV) {
    const double p = opts.node_precision ? opts.node_precision(stage, E_keV)
                                         : opts.node_fep_precision;
    if ((opts.coarse_above_keV > 0.0) && (E_keV > opts.coarse_above_keV))
        return std::max(p, opts.coarse_precision);
    return p;
}

/// Stamp the measured per-quantity floors onto a freshly generated response.
///
/// Called from every generate() return path. The defaults in SigmaFloors already carry
/// the corpus-measured values; the only thing that varies with the detector is the
/// total-efficiency floor for CdTe-class crystals, which the 2026-09 corpus measured
/// 3.2x higher than everything else.
void apply_measured_floors(DetectorResponse& resp, const GeometryDescriptor& gd) {
    if (crystal_is_cdte_class(gd))
        resp.floors.tot_far = model_sigma::tot_far_floor_cdte;
}

// Shared per-run state: configured calculator + progress/cancel bookkeeping.
struct Runner {
    const GeometryDescriptor& gd;
    const GenerationOptions& opts;
    std::vector<std::unique_ptr<Material>> owned;
    int nodes_done = 0;
    int nodes_total = 1;
    NodeStat last;  ///< the most recent run_node, for the per-node progress callback

    Runner(const GeometryDescriptor& g, const GenerationOptions& o)
        : gd(g), opts(o) {
        owned.reserve(gd.materials.size());
        for (const MaterialSpec& spec : gd.materials)
            owned.push_back(std::make_unique<Material>(spec.to_material()));
    }

    const Material* mat(int idx) const {
        if (idx < 0 || idx >= static_cast<int>(owned.size()))
            throw std::runtime_error("ResponseGenerator: bad material index");
        return owned[static_cast<size_t>(idx)].get();
    }

    void configure(EfficiencyCalculator& calc) const {
        // Every calculator the generator builds routes through here, so setting
        //  the FEP window once here is what makes ResponseProvenance's recorded
        //  value true of every node that went into the response.
        calc.set_fep_window_keV(opts.fep_window_keV);
        // The detector-side mapping itself is shared with the public
        //  configure_calculator() -- see apply_detector_side().
        apply_detector_side(calc, gd,
                            [this](int i) { return this->mat(i); });
    }

    void tick(const std::string& stage) {
        ++nodes_done;
        if (opts.cancel && opts.cancel->load())
            throw GenerationCancelled();
        if (opts.progress)
            opts.progress(std::min(1.0, double(nodes_done) / nodes_total), stage);
        if (opts.node_progress) {
            NodeProgress p;
            p.nodes_done = nodes_done;
            p.nodes_total = nodes_total;
            p.stage = last.stage;
            p.energy_keV = last.energy_keV;
            p.events = last.events;
            p.cpu_s = last.cpu_s;
            p.wall_s = last.wall_s;
            opts.node_progress(p);
        }
    }

    // fep_only: FEP-only transport (skips the eps_tot tally) for nodes whose
    // total efficiency is never consumed. Currently unused: every node's total
    // is consumed (see the stage-3 call site).
    EfficiencyResult run_node(double energy_keV, const Eigen::Vector3d& src,
                              uint32_t stage, uint32_t node,
                              bool fep_only = false) {
        EfficiencyCalculator calc;
        configure(calc);
        calc.set_point_source(src);
        calc.enable_fep_only_mode(fep_only);
        // Back-incidence nodes (stages 4 and 5) sit beside or behind the detector, where only the
        //  general cone avoids sampling the full sphere; they are allowed a looser precision.
        const bool back_stage = (stage == kBackStage) || (stage == kBackNearStage);
        if (back_stage)
            calc.enable_general_cone_sampling(true);
        SimulationConfig cfg;
        cfg.energy_keV = energy_keV;
        apply_node_budget(cfg, opts,
                          resolve_node_precision(opts, stage, energy_keV)
                              * (back_stage ? opts.back_precision_scale : 1.0));
        if (opts.scans_stop_on_total && (stage == 2 || stage == 3 || back_stage)) {
            cfg.termination.target_total_rel_precision =
                cfg.termination.target_fep_rel_precision;
            cfg.termination.target_fep_rel_precision = 0.0;
        }
        cfg.seed = node_seed(opts.base_seed, stage, node);
        EfficiencyResult r = calc.compute(cfg);
        NodeStat ns;
        ns.stage = stage;
        ns.energy_keV = energy_keV;
        const double d = src.norm();
        ns.d_cm = d;
        ns.cos_theta = (d > 0.0) ? (-src.z() / d) : 1.0;
        ns.events = r.num_events_simulated;
        ns.cpu_s = r.cpu_time_seconds;
        ns.wall_s = r.wall_time_seconds;
        ns.stop = static_cast<uint8_t>(r.stop_reason);
        ns.fep_rel_prec = (r.full_energy_peak_efficiency > 0.0)
            ? r.fep_uncertainty / r.full_energy_peak_efficiency
            : 0.0;
        ns.tot_rel_prec = (r.total_efficiency > 0.0)
            ? r.total_uncertainty / r.total_efficiency
            : 0.0;
        ns.eps_fep = r.full_energy_peak_efficiency;
        ns.eps_tot = r.total_efficiency;
        last = ns;  // what tick() reports
        if (opts.stats_out)
            opts.stats_out->add(ns);
        return r;
    }
};

// One MC-scored probe point at (E, d, ct, phi) at the given precision + seed.
// Shared by every probe/validation bank (plain, adversarial, structured). Fills
// stats_out (as a stage-`stage` node) when the caller supplies one.
ProbePoint run_probe_point(Runner& run, const GenerationOptions& opts, double E,
                           double d, double ct, double phi_deg, double precision,
                           uint64_t seed, uint8_t tag, uint32_t stage) {
    const Eigen::Vector3d src = source_position(d, ct, phi_deg * kPi / 180.0);
    ProbePoint row;
    row.energy_keV = E;
    row.d_cm = d;
    row.cos_theta = ct;
    row.phi_deg = phi_deg;
    row.seed = seed;
    row.tag = tag;
    EfficiencyCalculator calc;
    run.configure(calc);
    calc.set_point_source(src);
    SimulationConfig cfg;
    cfg.energy_keV = E;
    apply_node_budget(cfg, opts, precision);
    cfg.seed = seed;
    const EfficiencyResult r = calc.compute(cfg);
    row.eps_fep = r.full_energy_peak_efficiency;
    row.fep_unc = r.fep_uncertainty;
    row.eps_tot = r.total_efficiency;
    row.tot_unc = r.total_uncertainty;
    if (opts.stats_out) {
        NodeStat ns;
        ns.stage = stage;
        ns.energy_keV = E;
        ns.d_cm = d;
        ns.cos_theta = ct;
        ns.events = r.num_events_simulated;
        ns.cpu_s = r.cpu_time_seconds;
        ns.wall_s = r.wall_time_seconds;
        ns.stop = static_cast<uint8_t>(r.stop_reason);
        ns.fep_rel_prec = (r.full_energy_peak_efficiency > 0.0)
            ? r.fep_uncertainty / r.full_energy_peak_efficiency : 0.0;
        ns.tot_rel_prec = (r.total_efficiency > 0.0)
            ? r.total_uncertainty / r.total_efficiency : 0.0;
        ns.eps_fep = r.full_energy_peak_efficiency;
        ns.eps_tot = r.total_efficiency;
        opts.stats_out->add(ns);
    }
    return row;
}

// Crystal K-edges within the energy range (the mandatory segment breaks).
std::vector<double> crystal_edges(const GeometryDescriptor& gd, double e_min,
                                  double e_max) {
    std::vector<double> edges;
    if (gd.crystal_material_index < 0) return edges;
    const CrossSectionData& db = CrossSectionData::instance();
    const MaterialSpec& crystal =
        gd.materials[static_cast<size_t>(gd.crystal_material_index)];
    for (const MaterialComponent& c : crystal.composition) {
        if (const FluorescenceData* f = db.fluorescence(c.Z)) {
            const double e = f->k_edge_keV;
            if (e > e_min * 1.02 && e < e_max * 0.98) edges.push_back(e);
        }
    }
    std::sort(edges.begin(), edges.end());
    edges.erase(std::unique(edges.begin(), edges.end(),
                            [](double a, double b) { return b - a < 0.01; }),
                edges.end());
    return edges;
}

size_t segment_of(double e, const std::vector<double>& edges) {
    size_t s = 0;
    for (const double x : edges)
        if (e > x) ++s;
    return s;
}

// Greedy 1-D node selection on (x = lnE, curves of ln eta), segment-aware:
// segment endpoints forced, then repeatedly add the worst-interpolated point.
// Noise-aware + tolerance-driven: `max_nodes` is a CAP, not a target - a point
// is only added when its interpolation error genuinely exceeds both `interp_tol`
// and `noise_k` times its local MC sigma. Resolving structure below the MC noise
// floor would just fit scatter, so the greedy stops early there; the cap can be
// set generously and the accuracy target decides how many nodes are actually used.
std::vector<size_t> greedy_energy_nodes(const std::vector<double>& E,
                                        const std::vector<double>& ln_eta,
                                        const std::vector<double>& sigma,
                                        const std::vector<double>& edges,
                                        size_t max_nodes,
                                        double interp_tol, double noise_k) {
    const size_t n = E.size();
    std::set<size_t> sel;
    sel.insert(0);
    sel.insert(n - 1);
    // Segment endpoints (edge flanks) forced.
    for (size_t i = 0; i + 1 < n; ++i)
        if (segment_of(E[i], edges) != segment_of(E[i + 1], edges)) {
            sel.insert(i);
            sel.insert(i + 1);
        }

    auto interp_err = [&](const std::set<size_t>& nodes, size_t q) -> double {
        // Piecewise eval with per-segment PCHIP over the selected nodes.
        const size_t seg_q = segment_of(E[q], edges);
        std::vector<double> xs, ys;
        for (const size_t i : nodes)
            if (segment_of(E[i], edges) == seg_q) {
                xs.push_back(std::log(E[i]));
                ys.push_back(ln_eta[i]);
            }
        if (xs.size() < 2) return 0.0;
        const Pchip f(xs, ys);
        return std::fabs(f(std::log(E[q])) - ln_eta[q]);
    };

    while (sel.size() < std::min(max_nodes, n)) {
        double worst = -1.0;
        size_t worst_i = SIZE_MAX;
        for (size_t q = 0; q < n; ++q) {
            if (sel.count(q)) continue;
            const double e = interp_err(sel, q);
            const double floor = std::max(interp_tol, noise_k * sigma[q]);
            if (e > floor && e > worst) { worst = e; worst_i = q; }
        }
        if (worst_i == SIZE_MAX) break;   // nothing left above tol + MC noise
        sel.insert(worst_i);
    }
    return std::vector<size_t>(sel.begin(), sel.end());
}

// Greedy shared cos-theta node selection across several ln-eta curves.
// Noise-aware + tolerance-driven like greedy_energy_nodes: `max_nodes` is a cap;
// a scan angle is added only when its worst interpolation error (over the shape-
// energy curves) exceeds both `interp_tol` and `noise_k` times that curve's local
// MC sigma. `sigma_curves` parallels `curves`; pass empty to disable the noise gate.
std::vector<size_t> greedy_ct_nodes(const std::vector<double>& cts,
                                    const std::vector<std::vector<double>>& curves,
                                    const std::vector<std::vector<double>>& sigma_curves,
                                    size_t max_nodes,
                                    double interp_tol, double noise_k) {
    const size_t n = cts.size();
    std::set<size_t> sel{0, n - 1, n / 2};
    while (sel.size() < std::min(max_nodes, n)) {
        std::vector<size_t> ns(sel.begin(), sel.end());
        std::vector<double> xs(ns.size());
        for (size_t k = 0; k < ns.size(); ++k) xs[k] = cts[ns[k]];
        double worst = -1.0;
        size_t worst_i = SIZE_MAX;
        for (size_t ci = 0; ci < curves.size(); ++ci) {
            const std::vector<double>& y = curves[ci];
            std::vector<double> yn(ns.size());
            for (size_t k = 0; k < ns.size(); ++k) yn[k] = y[ns[k]];
            const Pchip f(xs, yn);
            for (size_t q = 0; q < n; ++q) {
                if (sel.count(q)) continue;
                const double e = std::fabs(f(cts[q]) - y[q]);
                const double sig = sigma_curves.empty() ? 0.0 : sigma_curves[ci][q];
                const double floor = std::max(interp_tol, noise_k * sig);
                if (e > floor && e > worst) { worst = e; worst_i = q; }
            }
        }
        if (worst_i == SIZE_MAX) break;   // nothing left above tol + MC noise
        sel.insert(worst_i);
    }
    return std::vector<size_t>(sel.begin(), sel.end());
}

// Locally-smoothed node value: weighted linear fit of ln eta vs lnE through
// the dense scan within the node's segment (tri-cube window to the nearest
// selected neighbors) -- "fit through slightly denser data rather than
// interpolating raw noisy nodes" (campaign-measured win).
double smoothed_node_value(size_t node_idx, const std::vector<size_t>& nodes,
                           const std::vector<double>& E,
                           const std::vector<double>& ln_eta,
                           const std::vector<double>& frac_sig,
                           const std::vector<double>& edges) {
    const double x0 = std::log(E[node_idx]);
    const size_t seg0 = segment_of(E[node_idx], edges);
    // Window: distance to the nearest selected neighbor on each side (in ln E).
    double w_lo = 1e300, w_hi = 1e300;
    for (const size_t j : nodes) {
        if (j == node_idx) continue;
        const double dx = std::log(E[j]) - x0;
        if (dx < 0.0) w_lo = std::min(w_lo, -dx);
        else w_hi = std::min(w_hi, dx);
    }
    const double w = std::max(1e-6, 0.9 * std::min(w_lo, w_hi));

    double s_w = 0.0, s_wx = 0.0, s_wy = 0.0, s_wxx = 0.0, s_wxy = 0.0;
    int n_used = 0;
    for (size_t i = 0; i < E.size(); ++i) {
        if (segment_of(E[i], edges) != seg0) continue;
        const double dx = std::log(E[i]) - x0;
        const double u = std::fabs(dx) / w;
        if (u >= 1.0) continue;
        const double tri = std::pow(1.0 - u * u * u, 3);
        const double sg = std::max(frac_sig[i], 1e-4);
        const double wt = tri / (sg * sg);
        s_w += wt;
        s_wx += wt * dx;
        s_wy += wt * ln_eta[i];
        s_wxx += wt * dx * dx;
        s_wxy += wt * dx * ln_eta[i];
        ++n_used;
    }
    if (n_used < 3) return ln_eta[node_idx];
    const double det = s_w * s_wxx - s_wx * s_wx;
    if (std::fabs(det) < 1e-30) return s_wy / s_w;
    return (s_wxx * s_wy - s_wx * s_wxy) / det;  // intercept at dx = 0
}

// ln-E linear interpolation between shape-scan energies - only among those on the query's side of
// every edge in `edges` (none: across them all), holding the nearest shape energy when its side has
// none.
struct ShapeInterp {
    std::vector<double> ln_es;
    std::vector<double> edges;
    std::vector<size_t> seg;   // each shape energy's segment
    void set(const std::vector<double>& energies, const std::vector<double>& seg_edges = {}) {
        ln_es.resize(energies.size());
        seg.resize(energies.size());
        edges = seg_edges;
        for (size_t i = 0; i < energies.size(); ++i) {
            ln_es[i] = std::log(energies[i]);
            seg[i] = segment_of(energies[i], edges);
        }
    }
    // returns (i0, i1, weight)
    void bracket(double energy_keV, size_t& i0, size_t& i1, double& w) const {
        const double x = std::log(energy_keV);
        size_t lo = 0, hi = ln_es.size();
        if (!edges.empty()) {
            const size_t s_q = segment_of(energy_keV, edges);
            while ((lo < hi) && (seg[lo] < s_q)) ++lo;
            size_t h = lo;
            while ((h < hi) && (seg[h] == s_q)) ++h;
            if (h == lo) {
                size_t best = 0;
                for (size_t i = 1; i < ln_es.size(); ++i)
                    if (std::fabs(ln_es[i] - x) < std::fabs(ln_es[best] - x)) best = i;
                i0 = i1 = best;
                w = 0;
                return;
            }
            hi = h;
        }
        if (hi - lo < 2 || x <= ln_es[lo]) { i0 = i1 = lo; w = 0; return; }
        if (x >= ln_es[hi - 1]) { i0 = i1 = hi - 1; w = 0; return; }
        i1 = static_cast<size_t>(
            std::upper_bound(ln_es.begin() + static_cast<std::ptrdiff_t>(lo),
                             ln_es.begin() + static_cast<std::ptrdiff_t>(hi), x) - ln_es.begin());
        i0 = i1 - 1;
        w = (x - ln_es[i0]) / (ln_es[i1] - ln_es[i0]);
    }
};

// frac_sigma of a node held from a neighbour rather than measured (the MC scored
// no counts there); the near-field tables use the same value, and InterSpec's
// .par grid comparison skips nodes at or above it.
constexpr double kHeldFracSigma = 0.75;

// Extend an eta table's energy axis out to [e_lo, e_hi] by repeating its end
// rows at `held_sigma` -- for backbone energies dropped for a zero FEP. The
// attenuation that zeroed the MC is in the kernel K, so the held eta still
// evaluates to eps ~ 0 there, inside the declared valid range rather than as an
// out-of-range clamp. A no-op when the table already spans the range.
// Keep the row an EXACT copy: it can land across a K-edge from its source, where
// EtaTable::finalize() merges a lone node into the next segment, and only equal
// values make that merged interpolant flat (both PCHIP end slopes 0) rather than
// fabricating structure across the edge.
void hold_eta_table_ends(EtaTable& t, double e_lo, double e_hi,
                         double held_sigma) {
    if (t.empty()) return;
    const size_t stride =
        t.cos_thetas.size() * (t.phis_deg.empty() ? 1 : t.phis_deg.size());
    if (e_lo < t.energies_keV.front()) {
        const std::vector<double> row(t.ln_eta.begin(), t.ln_eta.begin() + stride);
        t.ln_eta.insert(t.ln_eta.begin(), row.begin(), row.end());
        t.frac_sigma.insert(t.frac_sigma.begin(), stride, held_sigma);
        t.energies_keV.insert(t.energies_keV.begin(), e_lo);
    }
    if (e_hi > t.energies_keV.back()) {
        const std::vector<double> row(t.ln_eta.end() - stride, t.ln_eta.end());
        t.ln_eta.insert(t.ln_eta.end(), row.begin(), row.end());
        t.frac_sigma.insert(t.frac_sigma.end(), stride, held_sigma);
        t.energies_keV.push_back(e_hi);
    }
}

// How many of the ascending backbone energies, from the lowest up, see an on-axis far-field direct
// transmission into the crystal below GenerationOptions::skip_transmission_below (ray traced through
// `resp`'s mu tables - no MC).  At least one energy is always left.
size_t n_low_transmission(const DetectorResponse& resp, const GenerationOptions& opts,
                          const std::vector<double>& energies) {
    if (!(opts.skip_transmission_below > 0.0) || energies.empty()) return 0;
    const double a = resp.descriptor.transverse_half_extent();
    const double d_far = std::max(opts.far_distance_a * a, 10.0);
    const ApertureQuadrature q = resp.make_quadrature(Eigen::Vector3d(0.0, 0.0, -d_far));
    if (!(q.omega_frac_active > 0.0)) return 0;
    size_t n = 0;
    while ((n + 1 < energies.size())
           && (resp.kernel_transmitted(energies[n], q) / q.omega_frac_active
               < opts.skip_transmission_below))
        ++n;
    return n;
}

// The stage-2/3 shape-energy targets: the explicit ones inside the range, else log-spaced by count.
std::vector<double> shape_energy_targets(const GenerationOptions& o) {
    std::vector<double> t;
    for (const double e : o.shape_energy_targets_keV)
        if ((e >= o.e_min_keV) && (e <= o.e_max_keV)) t.push_back(e);
    if (!o.shape_energy_targets_keV.empty()) {
        if (t.empty())
            throw std::runtime_error("ResponseGenerator: no shape_energy_targets_keV in range");
        std::sort(t.begin(), t.end());
        // Merged as the backbone's are, so plan_nodes counts each once, as generate() runs it
        t.erase(std::unique(t.begin(), t.end(), [](double x, double y) { return y - x < x * 1e-6; }),
                t.end());
        return t;
    }
    const int n_shape = std::max(0, o.n_shape_energies);
    for (int i = 0; i < n_shape; ++i)
        t.push_back(o.e_min_keV * std::pow(o.e_max_keV / o.e_min_keV,
                                           double(i) / std::max(1, n_shape - 1)));
    return t;
}

// One eps_tot sample at a FEP node: (E, eps_tot, frac_sigma, K_noRayleigh, K).
struct TotPoint { double E, tot, tot_sig, k_nors, k_tot; };

enum class TotDecision { Kernel, BCurve, NeedTable };

// eps_tot tier auto-choice (spec Eq. 4): eps_tot is free at every FEP node, so
// score the compact tiers held-out and ship the most compact whose 95th-pct
// error <= 1%. Sets the tier + b(E) fields for KernelExact/BCurve; returns
// NeedTable when the eta_tot table is required (the caller supplies angular
// data). b(E) is filled whenever a table is NOT chosen, so a caller without
// angular data (transfer-flat) can force BCurve as the best angle-flat total.
TotDecision decide_tot_tier(DetectorResponse& resp,
                            const std::vector<TotPoint>& tot_points,
                            const GenerationOptions& opts) {
    auto pct95 = [](std::vector<double> v) {
        if (v.empty()) return 1e300;
        std::sort(v.begin(), v.end());
        return v[static_cast<size_t>(0.95 * (v.size() - 1))];
    };
    std::vector<double> err_kernel;
    for (const TotPoint& p : tot_points)
        if (p.tot > 0.0 && p.tot_sig < 0.05)
            err_kernel.push_back(std::fabs(p.k_nors / p.tot - 1.0));

    // b(E): log-spaced hat knots (8 by default) fit to ln(tot / K_nors) (linear LSQ).
    std::vector<double> b_knots;
    const int nb = std::max(2, opts.n_tot_b_knots);
    for (int i = 0; i < nb; ++i)
        b_knots.push_back(std::log(opts.e_min_keV) +
                          (std::log(opts.e_max_keV) - std::log(opts.e_min_keV)) *
                              double(i) / (nb - 1));
    Eigen::MatrixXd AtA = Eigen::MatrixXd::Zero(nb, nb);
    Eigen::VectorXd Atb = Eigen::VectorXd::Zero(nb);
    for (const TotPoint& p : tot_points) {
        if (p.tot <= 0.0 || p.k_nors <= 0.0 || p.tot_sig > 0.05) continue;
        const std::vector<double> B = hat_basis(std::log(p.E), b_knots);
        const double y = std::log(p.tot / p.k_nors);
        const double wt = 1.0 / std::max(p.tot_sig, 1e-3);
        for (int i = 0; i < nb; ++i) {
            if (B[i] == 0.0) continue;
            Atb(i) += wt * wt * B[i] * y;
            for (int j = 0; j < nb; ++j)
                AtA(i, j) += wt * wt * B[i] * B[j];
        }
    }
    for (int i = 0; i < nb; ++i) AtA(i, i) += 1e-9;  // regularize empty knots
    const Eigen::VectorXd bc = AtA.ldlt().solve(Atb);

    std::vector<double> err_b;
    for (const TotPoint& p : tot_points) {
        if (p.tot <= 0.0 || p.k_nors <= 0.0 || p.tot_sig > 0.05) continue;
        const std::vector<double> B = hat_basis(std::log(p.E), b_knots);
        double lnb = 0.0;
        for (int i = 0; i < nb; ++i) lnb += B[i] * bc(i);
        err_b.push_back(std::fabs(std::exp(lnb) * p.k_nors / p.tot - 1.0));
    }

    if (pct95(err_kernel) <= 0.01) {
        resp.tot_eff.tier = TotEffTier::KernelExact;
        return TotDecision::Kernel;
    }
    resp.tot_eff.b_energies_keV.clear();
    resp.tot_eff.ln_b.clear();
    for (int i = 0; i < nb; ++i) {
        resp.tot_eff.b_energies_keV.push_back(std::exp(b_knots[i]));
        resp.tot_eff.ln_b.push_back(bc(i));
    }
    if (pct95(err_b) <= 0.01) {
        resp.tot_eff.tier = TotEffTier::BCurve;
        return TotDecision::BCurve;
    }
    return TotDecision::NeedTable;
}

// ===========================================================================
// Closed-loop refinement (D-b): incremental table edits + re-certify.
//
// Assembly-reuse approach: rather than re-running the whole stage-1/2/3
// assembly, the loop performs INCREMENTAL, deterministic table edits on the
// already-built response (spec option 2 -- lower risk):
//   * insert an energy row into eta_fep (reusing the failing probe's own
//     node-precision MC, keeping the interpolated angular shape);
//   * insert a cos-theta column into eta_fep (fresh MC across the E-nodes);
//   * insert a distance plane into the near-field table (fresh MC across
//     (E, ct)).
// Each edit re-finalizes only the affected table. Determinism: same options
// -> same probe/refine sequence and seeds; bit-exact with num_threads = 1
// (the standard library caveat -- refinement pass/fail thresholds can flip on
// reproducible-in-distribution multithreaded MC values, exactly as the greedy
// node selector already does).
// ===========================================================================

// Insert a backbone energy node at E_star with on-axis level `ln_eta_onaxis`
// (from the reused probe MC) and fractional sigma `frac_sig`, keeping the
// currently-modeled angular shape. Pure (no MC). Returns false if capped or too
// close to an existing node.
bool insert_eta_energy_node(DetectorResponse& resp, double E_star,
                            double ln_eta_onaxis, double frac_sig,
                            int max_energy_nodes) {
    EtaTable& t = resp.eta_fep;
    if (static_cast<int>(t.energies_keV.size()) >= max_energy_nodes) return false;
    if (E_star <= t.energies_keV.front() || E_star >= t.energies_keV.back())
        return false;
    for (const double e : t.energies_keV)
        if (std::fabs(std::log(E_star / e)) < 0.02) return false;

    const size_t nc = t.cos_thetas.size();
    const size_t np = t.phis_deg.empty() ? 1 : t.phis_deg.size();
    const size_t stride = nc * np;
    // Angular shape at E_star from the CURRENT finalized table (relative to the
    // on-axis node = max cos-theta), added onto the freshly-measured level.
    std::vector<double> new_ln(stride), new_sig(stride);
    bool clamped = false;
    const double onaxis_ref = t.eval_ln(E_star, t.cos_thetas.back(), 0.0, clamped);
    for (size_t c = 0; c < nc; ++c) {
        const double ctc = t.cos_thetas[c];
        for (size_t p = 0; p < np; ++p) {
            const double phip = (np > 1) ? t.phis_deg[p] : 0.0;
            const double sh = t.eval_ln(E_star, ctc, phip, clamped) - onaxis_ref;
            new_ln[c * np + p] = ln_eta_onaxis + sh;
            const double nsig = t.node_frac_sigma(E_star, ctc, phip);
            new_sig[c * np + p] = std::sqrt(frac_sig * frac_sig + nsig * nsig);
        }
    }
    const size_t pos = static_cast<size_t>(
        std::lower_bound(t.energies_keV.begin(), t.energies_keV.end(), E_star) -
        t.energies_keV.begin());
    t.ln_eta.insert(t.ln_eta.begin() + pos * stride, new_ln.begin(), new_ln.end());
    t.frac_sigma.insert(t.frac_sigma.begin() + pos * stride, new_sig.begin(),
                        new_sig.end());
    t.energies_keV.insert(t.energies_keV.begin() + pos, E_star);
    t.finalize();
    return true;
}

// Insert a cos-theta column at ct_star: fresh MC at (each E-node, ct_star) at
// d_far. Returns false if capped / too close to an existing node. Accumulates
// MC CPU into `cpu_used`; node_id advances the deterministic refine seed.
bool insert_eta_ct_node(DetectorResponse& resp, Runner& run,
                        const GenerationOptions& ref_opts, double ct_star,
                        double d_far, uint32_t seed_stage, uint32_t& node_id,
                        double& cpu_used, int max_ct_nodes) {
    EtaTable& t = resp.eta_fep;
    const size_t nc = t.cos_thetas.size();
    if (static_cast<int>(nc) >= max_ct_nodes) return false;
    if (ct_star <= t.cos_thetas.front() || ct_star >= t.cos_thetas.back())
        return false;
    for (const double c : t.cos_thetas)
        if (std::fabs(c - ct_star) < 0.01) return false;

    const size_t nE = t.energies_keV.size();
    const size_t np = t.phis_deg.empty() ? 1 : t.phis_deg.size();
    std::vector<double> col_ln(nE * np), col_sig(nE * np);
    for (size_t e = 0; e < nE; ++e) {
        const double E = t.energies_keV[e];
        for (size_t p = 0; p < np; ++p) {
            const double phip = (np > 1) ? t.phis_deg[p] : 0.0;
            const Eigen::Vector3d src =
                source_position(d_far, ct_star, phip * kPi / 180.0);
            EfficiencyCalculator calc;
            run.configure(calc);
            calc.set_point_source(src);
            SimulationConfig cfg;
            cfg.energy_keV = E;
            apply_node_budget(cfg, ref_opts, ref_opts.node_fep_precision);
            cfg.seed = node_seed(ref_opts.base_seed, seed_stage, node_id++);
            const EfficiencyResult r = calc.compute(cfg);
            cpu_used += r.cpu_time_seconds;
            const ApertureQuadrature q = resp.make_quadrature(src);
            const double K = resp.kernel_K(E, q, MuChoice::Total);
            // No count (e.g. a held low-energy row behind a thick dead layer):
            // nothing new to insert, so keep the current model's value rather
            // than a ln(1e-300) that would wreck the column.
            const bool measured = (r.full_energy_peak_efficiency > 0.0 && K > 0.0);
            bool clamped = false;
            col_ln[e * np + p] = measured
                ? std::log(r.full_energy_peak_efficiency / K)
                : t.eval_ln(E, ct_star, phip, clamped);
            col_sig[e * np + p] = measured
                ? r.fep_uncertainty / r.full_energy_peak_efficiency : 0.5;
        }
    }
    const size_t pos = static_cast<size_t>(
        std::lower_bound(t.cos_thetas.begin(), t.cos_thetas.end(), ct_star) -
        t.cos_thetas.begin());
    const size_t new_nc = nc + 1;
    std::vector<double> nl(nE * new_nc * np), nsg(nE * new_nc * np);
    for (size_t e = 0; e < nE; ++e)
        for (size_t c = 0; c < new_nc; ++c)
            for (size_t p = 0; p < np; ++p) {
                double lv, sv;
                if (c < pos) {
                    lv = t.ln_eta[(e * nc + c) * np + p];
                    sv = t.frac_sigma[(e * nc + c) * np + p];
                } else if (c == pos) {
                    lv = col_ln[e * np + p];
                    sv = col_sig[e * np + p];
                } else {
                    lv = t.ln_eta[(e * nc + (c - 1)) * np + p];
                    sv = t.frac_sigma[(e * nc + (c - 1)) * np + p];
                }
                nl[(e * new_nc + c) * np + p] = lv;
                nsg[(e * new_nc + c) * np + p] = sv;
            }
    t.cos_thetas.insert(t.cos_thetas.begin() + pos, ct_star);
    t.ln_eta = std::move(nl);
    t.frac_sigma = std::move(nsg);
    t.finalize();
    return true;
}

// Insert a near-field distance plane at d_star: fresh MC at (each E, each ct)
// -> ln N. Returns false if no near table / too close to an existing plane.
bool insert_near_d_plane(DetectorResponse& resp, Runner& run,
                         const GenerationOptions& ref_opts, double d_star,
                         uint32_t seed_stage, uint32_t& node_id,
                         double& cpu_used) {
    NearFieldModel& nf = resp.near_field;
    if (nf.empty()) return false;
    if (d_star <= nf.dists_cm.front() || d_star >= nf.dists_cm.back())
        return false;
    for (const double d : nf.dists_cm)
        if (std::fabs(std::log(d_star / std::max(d, 1e-9))) < 0.03) return false;

    const size_t nE = nf.energies_keV.size();
    const size_t nc = nf.cos_thetas.size();
    const size_t nd = nf.dists_cm.size();
    std::vector<double> plane_ln(nE * nc), plane_sig(nE * nc);
    for (size_t ie = 0; ie < nE; ++ie) {
        const double E = nf.energies_keV[ie];
        for (size_t ic = 0; ic < nc; ++ic) {
            const double ct = nf.cos_thetas[ic];
            const Eigen::Vector3d src = source_position(d_star, ct);
            EfficiencyCalculator calc;
            run.configure(calc);
            calc.set_point_source(src);
            SimulationConfig cfg;
            cfg.energy_keV = E;
            apply_node_budget(cfg, ref_opts, ref_opts.node_fep_precision);
            cfg.seed = node_seed(ref_opts.base_seed, seed_stage, node_id++);
            const EfficiencyResult r = calc.compute(cfg);
            cpu_used += r.cpu_time_seconds;
            const ApertureQuadrature q = resp.make_quadrature(src);
            const double K = resp.kernel_K(E, q, MuChoice::Total);
            const size_t idx = ie * nc + ic;
            if (r.full_energy_peak_efficiency <= 0.0 || K <= 0.0) {
                plane_ln[idx] = 0.0;
                plane_sig[idx] = 0.5;
                continue;
            }
            bool clamped = false;
            const double ln_eta_far = resp.eta_fep.eval_ln(E, ct, 0.0, clamped);
            plane_ln[idx] =
                std::log(r.full_energy_peak_efficiency / K) - ln_eta_far;
            plane_sig[idx] = r.fep_uncertainty / r.full_energy_peak_efficiency;
        }
    }
    const size_t pos = static_cast<size_t>(
        std::lower_bound(nf.dists_cm.begin(), nf.dists_cm.end(), d_star) -
        nf.dists_cm.begin());
    const size_t new_nd = nd + 1;
    std::vector<double> nl(nE * nc * new_nd), nsg(nE * nc * new_nd);
    for (size_t ie = 0; ie < nE; ++ie)
        for (size_t ic = 0; ic < nc; ++ic)
            for (size_t id = 0; id < new_nd; ++id) {
                double lv, sv;
                if (id < pos) {
                    lv = nf.ln_n[(ie * nc + ic) * nd + id];
                    sv = nf.frac_sigma[(ie * nc + ic) * nd + id];
                } else if (id == pos) {
                    lv = plane_ln[ie * nc + ic];
                    sv = plane_sig[ie * nc + ic];
                } else {
                    lv = nf.ln_n[(ie * nc + ic) * nd + (id - 1)];
                    sv = nf.frac_sigma[(ie * nc + ic) * nd + (id - 1)];
                }
                nl[(ie * nc + ic) * new_nd + id] = lv;
                nsg[(ie * nc + ic) * new_nd + id] = sv;
            }
    nf.dists_cm.insert(nf.dists_cm.begin() + pos, d_star);
    nf.ln_n = std::move(nl);
    nf.frac_sigma = std::move(nsg);
    nf.finalize();
    return true;
}

// The closed-loop driver (dispatched from generate() when opts.closed_loop).
std::shared_ptr<DetectorResponse> generate_closed_loop(
    const GeometryDescriptor& gd, const GenerationOptions& opts_in) {
    auto scaled_progress = [&opts_in](double lo, double hi) {
        return [lo, hi, &opts_in](double f, const std::string& s) {
            if (opts_in.progress)
                opts_in.progress(lo + (hi - lo) * std::min(1.0, std::max(0.0, f)),
                                 s);
        };
    };

    // ---- 1. INITIAL GRID via the ordinary (non-closed-loop) generate() -------
    GenerationOptions init = opts_in;
    init.closed_loop = false;
    if (opts_in.initial_grid == InitialGrid::Coarse) {
        // Memo naive 5 shape-E x 6 ct start: thin the SCAN resolution so the
        // initial grid is sparse (higher initial p95), but LEAVE the node caps
        // (n_energy_nodes / n_cos_theta_nodes) generous -- the refinement loop
        // needs headroom to add nodes back. (The near-field d grid is left at
        // the generator default; coarsening it would touch the untouched
        // fixed-grid generate() path.)
        init.n_shape_energies = std::min(init.n_shape_energies, 5);
        init.n_cos_theta_scan = std::min(init.n_cos_theta_scan, 6);
        init.n_energy_scan = std::min(init.n_energy_scan, 16);
    }
    GenerationStats init_stats;
    init.stats_out = &init_stats;
    init.progress = scaled_progress(0.0, 0.60);
    std::shared_ptr<DetectorResponse> resp = ResponseGenerator::generate(gd, init);
    const double init_cpu = init_stats.total_cpu_s;
    const double refine_budget =
        opts_in.refine_cpu_budget_frac * std::max(init_cpu, 1.0);

    // Probe passes: uniform, structured precision 0.008 (EnergyGap planner drops
    // to node precision internally for reuse).
    GenerationOptions probe_opts = opts_in;
    probe_opts.closed_loop = false;
    probe_opts.node_precision = nullptr;
    probe_opts.precision_profile = PrecisionProfile::Uniform;
    probe_opts.node_fep_precision = 0.008;
    probe_opts.progress = nullptr;
    probe_opts.stats_out = nullptr;
    probe_opts.cancel = opts_in.cancel;

    // Refine MC: uniform at (tight) node precision so inserted nodes are solid.
    GenerationOptions ref_opts = opts_in;
    ref_opts.closed_loop = false;
    ref_opts.node_precision = nullptr;
    ref_opts.precision_profile = PrecisionProfile::Uniform;
    ref_opts.node_fep_precision = std::min(opts_in.node_fep_precision, 0.003);
    ref_opts.progress = nullptr;
    ref_opts.stats_out = nullptr;
    ref_opts.cancel = opts_in.cancel;
    Runner ref_run(gd, ref_opts);

    const double a = gd.transverse_half_extent();
    const double d_far = std::max(opts_in.far_distance_a * a, 10.0);
    const Eigen::Vector3d far_pos(0.0, 0.0, -d_far);

    double refine_cpu = 0.0;
    uint32_t refine_node_id = 0;
    int iters_run = 0;
    bool converged = false;
    bool aborted = false;
    const int n_per_family = 8;

    for (int k = 0; k < std::max(0, opts_in.max_refine_iters); ++k) {
        if (opts_in.cancel && opts_in.cancel->load())
            throw GenerationCancelled();
        iters_run = k + 1;
        if (opts_in.progress)
            opts_in.progress(0.60 + 0.28 * double(k) /
                                        std::max(1, opts_in.max_refine_iters),
                             "Refining");

        // (a) structured probe pass -- disjoint per-iteration seed offset.
        const int start = 20000 + k * 1000;
        const std::vector<ProbePoint> probes =
            ResponseGenerator::structured_probe_bank(
                gd, probe_opts, *resp, kAllProbeFamilies, n_per_family, start);

        // (b) noise-aware fail rule.
        struct Fail { ProbeFamily fam; double E, d, ct, rel, eps_fep, fep_unc; };
        std::vector<Fail> fails;
        int n_random = 0, n_random_fail = 0;
        for (const ProbePoint& p : probes) {
            if (p.eps_fep <= 0.0 || p.fep_unc / p.eps_fep > 0.10) continue;
            const Eigen::Vector3d src =
                source_position(p.d_cm, p.cos_theta, p.phi_deg * kPi / 180.0);
            const EffResult m = resp->eps_fep_at(p.energy_keV, src);
            const double rel = std::fabs(m.value / p.eps_fep - 1.0);
            const double mc_sig = p.fep_unc / p.eps_fep;
            const double node_sig = (m.value > 0.0) ? m.sigma / m.value : 0.0;
            const double thr = std::max(
                opts_in.cert_tol,
                2.0 * std::sqrt(mc_sig * mc_sig + node_sig * node_sig));
            const ProbeFamily fam = static_cast<ProbeFamily>(p.tag);
            if (fam == ProbeFamily::Random) {
                ++n_random;
                if (rel > thr) ++n_random_fail;
                continue;
            }
            if (rel > thr) fails.push_back({fam, p.energy_keV, p.d_cm,
                                            p.cos_theta, rel, p.eps_fep,
                                            p.fep_unc});
        }

        // (c) Random failures only implicate the MODEL FORM when the structured
        // grid is CLEAN (else they are grid-coverage gaps the structured
        // families are already refining). So the canary is evaluated only when
        // there are no structured failures.
        if (fails.empty()) {
            // >10% random fail with a clean structured grid => model-form
            // breakage: LOUD fallback to the fixed full grid. Require >=2
            // failures so a single unlucky probe in a small bank can't abort.
            if (n_random_fail >= 2 && n_random_fail * 10 > n_random) {
                std::fprintf(stderr,
                    "[CeeLo closed-loop] MODEL-FORM CANARY: %d/%d random probes "
                    "fail (>10%%) with a clean structured grid; aborting closed "
                    "loop, falling back to the fixed full-grid path "
                    "(certificate.converged=false).\n",
                    n_random_fail, n_random);
                aborted = true;
                break;
            }
            // A few random fails but structured clean => minor model-form:
            // inflate the fep floors, record, and treat the grid as converged.
            if (n_random_fail > 0) {
                resp->floors.fep_far *= model_sigma::generator_floor_inflation;
                resp->floors.fep_near *= model_sigma::generator_floor_inflation;
            }
            converged = true;
            break;
        }

        // (d) attribution + refine. Energy inserts are free (reuse probe MC);
        // ct / near inserts cost MC and respect the refine budget.
        bool did_refine = false;
        int energy_inserts = 0;
        const ApertureQuadrature q_far = resp->make_quadrature(far_pos);

        // Count ShapeE fails for the expensive-refinement gate.
        int shapeE_fails = 0;
        double shapeE_worst = 0.0;
        for (const Fail& f : fails)
            if (f.fam == ProbeFamily::ShapeEGap) {
                ++shapeE_fails;
                shapeE_worst = std::max(shapeE_worst, f.rel);
            }
        const bool shapeE_gate =
            (shapeE_fails >= 2) || (shapeE_worst > 2.0 * opts_in.cert_tol);

        // EnergyGap fails -> insert backbone nodes REUSING the probe's own
        // node-precision MC (the probe was on-axis @ d_far, so its eps_fep IS
        // the backbone level -- zero extra MC).
        for (const Fail& f : fails) {
            if (f.fam != ProbeFamily::EnergyGap) continue;
            if (energy_inserts >= 4) break;  // per-iteration cap
            if (f.eps_fep <= 0.0) continue;
            const double K = resp->kernel_K(f.E, q_far, MuChoice::Total);
            if (K <= 0.0) continue;
            const double ln_eta = std::log(f.eps_fep / K);
            const double fsig = f.fep_unc / f.eps_fep;
            if (insert_eta_energy_node(*resp, f.E, ln_eta, fsig,
                                       opts_in.n_energy_nodes)) {
                did_refine = true;
                ++energy_inserts;
            }
        }

        // ShapeEGap (far) fails, gated -> one on-axis energy insert at the gap.
        if (shapeE_gate && refine_cpu < refine_budget) {
            for (const Fail& f : fails) {
                if (f.fam != ProbeFamily::ShapeEGap) continue;
                if (std::fabs(f.d - d_far) > 1e-6) continue;  // far only
                if (energy_inserts >= 4) break;
                const double K = resp->kernel_K(f.E, q_far, MuChoice::Total);
                if (K <= 0.0) continue;
                EfficiencyCalculator calc;
                ref_run.configure(calc);
                calc.set_point_source(source_position(d_far, 1.0));
                SimulationConfig cfg;
                cfg.energy_keV = f.E;
                apply_node_budget(cfg, ref_opts, ref_opts.node_fep_precision);
                cfg.seed = node_seed(ref_opts.base_seed, /*stage=*/32,
                                     refine_node_id++);
                const EfficiencyResult r = calc.compute(cfg);
                refine_cpu += r.cpu_time_seconds;
                if (r.full_energy_peak_efficiency <= 0.0) continue;
                const double ln_eta =
                    std::log(r.full_energy_peak_efficiency / K);
                const double fsig =
                    r.fep_uncertainty / r.full_energy_peak_efficiency;
                if (insert_eta_energy_node(*resp, f.E, ln_eta, fsig,
                                           opts_in.n_energy_nodes)) {
                    did_refine = true;
                    ++energy_inserts;
                }
            }
        }

        // CtGap fails -> one ct insert (widest failing gap) per iteration.
        if (refine_cpu < refine_budget) {
            double worst_ct = -1.0, worst_ct_rel = -1.0;
            for (const Fail& f : fails)
                if (f.fam == ProbeFamily::CtGap && f.rel > worst_ct_rel) {
                    worst_ct_rel = f.rel;
                    worst_ct = f.ct;
                }
            if (worst_ct > 0.0 &&
                insert_eta_ct_node(*resp, ref_run, ref_opts, worst_ct, d_far,
                                   /*seed_stage=*/33, refine_node_id, refine_cpu,
                                   opts_in.n_cos_theta_nodes))
                did_refine = true;
        }

        // NearCell fails -> one near d-plane (widest failing d) per iteration.
        if (refine_cpu < refine_budget) {
            double worst_d = -1.0, worst_d_rel = -1.0;
            for (const Fail& f : fails)
                if (f.fam == ProbeFamily::NearCell && f.rel > worst_d_rel) {
                    worst_d_rel = f.rel;
                    worst_d = f.d;
                }
            if (worst_d > 0.0 &&
                insert_near_d_plane(*resp, ref_run, ref_opts, worst_d,
                                    /*seed_stage=*/34, refine_node_id,
                                    refine_cpu))
                did_refine = true;
        }

        if (!did_refine) break;              // nothing actionable
        if (refine_cpu >= refine_budget) break;  // budget exhausted
    }

    // ---- 2. Model-form canary fallback: fixed full-grid path -----------------
    if (aborted) {
        GenerationOptions full = opts_in;
        full.closed_loop = false;
        full.initial_grid = InitialGrid::Full;
        full.stats_out = nullptr;
        full.progress = scaled_progress(0.60, 0.90);
        resp = ResponseGenerator::generate(gd, full);
    }

    // ---- 3. CERTIFICATE PASS (full structured family + random @0.005) --------
    if (opts_in.progress) opts_in.progress(0.90, "Certifying");
    GenerationOptions cert_opts = opts_in;
    cert_opts.closed_loop = false;
    cert_opts.progress = nullptr;
    cert_opts.stats_out = nullptr;
    ResponseGenerator::certify(*resp, gd, cert_opts, opts_in.n_cert_probes,
                               /*seed_offset=*/7000, kAllStructuredFamilies);
    resp->certificate.iterations = iters_run;
    // Convergence is HONEST: the refinement loop must have found nothing more to
    // fix (per the noise-aware rule) AND the independent certificate must
    // actually meet the accuracy gate. When the node precision is relaxed enough
    // that the noise-aware tolerance floor sits above cert_tol, the loop stops
    // refining but the certificate p95 stays above cert_tol -- that is a
    // precision-limited response, honestly reported as NOT converged (the
    // stored fep_p95 tells the user to tighten precision, not add nodes).
    resp->certificate.converged =
        converged && !aborted &&
        (resp->certificate.fep_p95 <= opts_in.cert_tol);
    resp->certificate.cpu_seconds += refine_cpu;
    if (opts_in.progress) opts_in.progress(1.0, "Done");
    return resp;
}

/// A log-spaced energy grid needs a positive, ordered range.
///   e_min_keV <= 0 is the dangerous one: e_max/e_min is inf (or negative), so every point past
///     the first is 0 * inf = NaN. A NaN then violates the strict weak ordering std::sort needs
///     (undefined behaviour, not just a wrong order), and MC at a NaN energy never terminates --
///     the rejection sampler loops forever.
///   e_max_keV <= e_min_keV produces no NaN; it is rejected as degenerate. Equal ends collapse
///     the grid to one point, and an inverted range yields the same grid as the ordered one while
///     recording an inverted provenance.valid_e_min/max_keV on the result.
/// The !(x > y) forms reject NaN as well as the out-of-range values. Every entry point that
/// builds energies from these two fields calls this: backbone_scan_energies (and so plan_nodes,
/// estimated_node_count and generate) plus the probe banks, which roll their own grid.
void require_valid_energy_range(const GenerationOptions& opts) {
    if (!(opts.e_min_keV > 0.0))
        throw std::runtime_error("ResponseGenerator: e_min_keV must be > 0");
    if (!(opts.e_max_keV > opts.e_min_keV))
        throw std::runtime_error("ResponseGenerator: e_max_keV must exceed e_min_keV");
}

}  // namespace

// ---------------------------------------------------------------------------

std::function<double(uint32_t, double)> relax_mild_precision_map(double base) {
    // D0 policy memo `relax_mild`: backbone + low-E rows stay tight; angular
    // (stage 2) and near (stage 3) rows relax by energy toward 3 MeV, where the
    // cap-limited nodes dominate CPU. Cost falls ~(base/p)^2 on precision-
    // limited nodes; hpge's two lowest-E near rows are <=150 keV so they stay
    // at `base` automatically.
    return [base](uint32_t stage, double E_keV) -> double {
        if (stage <= 1) return base;          // backbone: cheap + load-bearing
        if (E_keV <= 150.0) return base;      // low-E rows kept tight
        if (E_keV <= 500.0) return 0.0045;
        if (E_keV <= 1500.0) return 0.006;
        return 0.008;
    };
}

// ---------------------------------------------------------------------------

int ResponseGenerator::estimated_node_count(const GeometryDescriptor& gd,
                                            const GenerationOptions& o) {
    // D-b: nodes_total is not known upfront (refinement is data-driven), so the
    // estimate is initial-grid + an expected-refine + certificate allowance.
    if (o.closed_loop) {
        GenerationOptions init = o;
        init.closed_loop = false;
        if (o.initial_grid == InitialGrid::Coarse) {
            init.n_shape_energies = std::min(init.n_shape_energies, 5);
            init.n_cos_theta_scan = std::min(init.n_cos_theta_scan, 6);
            init.n_energy_scan = std::min(init.n_energy_scan, 16);
        }
        const int initial = estimated_node_count(gd, init);
        // Rough per-iteration refine: ~one ct column (n_energy_nodes MC) + one
        // near d-plane (n_shape x 9) + a few energy inserts; plus the final
        // certificate probes (random + ~4 structured families x 8).
        const int per_iter = o.n_energy_nodes + o.n_shape_energies * 9 + 4;
        const int cert = o.n_cert_probes + 4 * 8;
        return initial + std::max(0, o.max_refine_iters) * per_iter + cert;
    }
    return plan_nodes(gd, o).total();
}

std::vector<double> ResponseGenerator::backbone_scan_energies(
    const GeometryDescriptor& gd, const GenerationOptions& opts) {
    require_valid_energy_range(opts);
    std::vector<double> scan_E;
    if (!opts.backbone_energies_keV.empty()) {
        for (const double e : opts.backbone_energies_keV)
            if ((e >= opts.e_min_keV) && (e <= opts.e_max_keV)) scan_E.push_back(e);
        if (scan_E.empty())
            throw std::runtime_error("ResponseGenerator: no backbone_energies_keV in range");
    } else {
        // At least one scan point: a non-positive count leaves the backbone with only the K-edge
        // flanks (none at all, for a crystal with no edge in range), and the greedy node selection
        // downstream then underflows `n - 1` on an empty vector.
        if (opts.n_energy_scan < 1)
            throw std::runtime_error("ResponseGenerator: n_energy_scan must be >= 1");
        // The max(1, ...) matters: n_energy_scan == 1 would divide by zero and put a NaN in the
        // grid (and hence into std::sort). A single scan point is just the low end of the range.
        for (int i = 0; i < opts.n_energy_scan; ++i)
            scan_E.push_back(opts.e_min_keV *
                             std::pow(opts.e_max_keV / opts.e_min_keV,
                                      double(i) / std::max(1, opts.n_energy_scan - 1)));
    }
    for (const double e : crystal_edges(gd, opts.e_min_keV, opts.e_max_keV)) {
        scan_E.push_back(e * (1.0 - 1e-3));
        scan_E.push_back(e * (1.0 + 1e-3));
    }
    std::sort(scan_E.begin(), scan_E.end());
    scan_E.erase(std::unique(scan_E.begin(), scan_E.end(),
                             [](double x, double y) { return y - x < x * 1e-6; }),
                 scan_E.end());
    return scan_E;
}

ResponseGenerator::NodePlan ResponseGenerator::plan_nodes(
    const GeometryDescriptor& gd, const GenerationOptions& o) {
    NodePlan plan;
    plan.backbone_energies_keV = backbone_scan_energies(gd, o);
    if (o.skip_transmission_below > 0.0) {
        // The same transmission test generate() makes, on the same mu tables.
        DetectorResponse r;
        r.descriptor = gd;
        for (size_t i = 0; i < gd.materials.size(); ++i)
            r.mu_tables.push_back(MuTable::sample(gd.materials[i].to_material(), static_cast<int>(i),
                                                  10.0, 10000.0, 45, o.mu_edge_flank_rel));
        r.finalize();
        const size_t n_skip = n_low_transmission(r, o, plan.backbone_energies_keV);
        plan.backbone_energies_keV.erase(plan.backbone_energies_keV.begin(),
                                         plan.backbone_energies_keV.begin()
                                             + static_cast<std::ptrdiff_t>(n_skip));
    }

    const bool box = gd.shape == DetectorShape::Box;
    plan.n_phi = box ? std::max(1, o.n_phi_nodes) : 1;

    // The stage-2/3 target energies; generate() snaps each to the nearest
    // greedy backbone node (in log energy) and merges duplicates.
    plan.shape_energies_keV = shape_energy_targets(o);

    // EFFTRAN transfer mode: only the on-axis backbone (+ a few forced angle
    // anchors when n_anchor_angles > 1); never a near-field tensor.
    if (o.transfer_mode) {
        plan.transfer_anchors = true;
        plan.n_cos_theta =
            (o.n_anchor_angles > 1) ? std::max(3, o.n_anchor_angles) : 0;
        plan.n_near_positions = 0;
        return plan;
    }

    // max(0, ...) mirrors n_shape above: the scan loop in generate() executes zero times for a
    // non-positive count, so an unclamped copy here reported a negative n_angular() (and a short
    // total()) against a run that did no angular nodes at all. Exact for n <= 0 and n >= 2; n == 1
    // is planned as one angle but refused by generate(), which wants >= 2.
    plan.n_cos_theta = std::max(0, o.n_cos_theta_scan);
    if (o.profile != ResponseProfile::FarField) {
        // 9 cos_theta nodes x (8 or 9) MC distance nodes per shape energy
        // (the outermost distance node is a no-MC ln N = 0 anchor).
        const int nd = (o.profile == ResponseProfile::Contact) ? 9 : 8;
        plan.n_near_positions = 9 * nd;
    }
    plan.n_back_cos_theta = static_cast<int>(back_coverage_thetas(o.back_coverage).size());
    const BackNearLattice back_near = back_near_lattice(gd, o);
    plan.n_back_near_positions = back_near.n_positions();
    plan.back_body_depth_cm = back_near.body_depth_cm;
    return plan;
}

std::shared_ptr<DetectorResponse> ResponseGenerator::generate(
    const GeometryDescriptor& gd, const GenerationOptions& opts_in) {
    if (!(opts_in.efficiency_scale > 0.0) || !std::isfinite(opts_in.efficiency_scale))
        throw std::runtime_error("ResponseGenerator: efficiency_scale must be finite and > 0");

    // Generate (and certify) the one element, then scale the finished response; see
    //  GenerationOptions::efficiency_scale.
    if (opts_in.efficiency_scale != 1.0) {
        GenerationOptions element_opts = opts_in;
        element_opts.efficiency_scale = 1.0;
        const std::shared_ptr<DetectorResponse> resp = generate(gd, element_opts);
        resp->efficiency_scale = opts_in.efficiency_scale;
        return resp;
    }

    if (opts_in.scans_stop_on_total && (opts_in.transfer_mode || opts_in.closed_loop))
        throw std::runtime_error("ResponseGenerator: scans_stop_on_total needs the fixed-grid"
                                 " full characterization (not transfer_mode or closed_loop)");

    // D-b: opt-in closed-loop refinement. FALSE (default) falls through to the
    // fixed-grid path below VERBATIM (goldens bit-identical); the loop only runs
    // when explicitly enabled.
    if ((opts_in.closed_loop || opts_in.transfer_mode)
        && (opts_in.back_coverage != GenerationOptions::BackCoverage::None))
        throw std::runtime_error("ResponseGenerator: side & back coverage needs the fixed-grid"
                                 " full characterization (not closed_loop or transfer_mode)");
    if (opts_in.closed_loop)
        return generate_closed_loop(gd, opts_in);

    GenerationOptions opts = opts_in;
    // Graded precision: an explicit node_precision wins; otherwise a RelaxMild
    // profile installs the D0 map. Uniform + null leaves node_precision null =>
    // the exact historical scalar path (goldens bit-identical).
    if (!opts.node_precision &&
        opts.precision_profile == PrecisionProfile::RelaxMild)
        opts.node_precision = relax_mild_precision_map(opts.node_fep_precision);
    // EFFTRAN transfer mode: a far-field product (no near-field MC tensor). The
    // few-anchor variant runs a small forced cos-theta scan; the flat variant
    // (n_anchor_angles <= 1) skips the angular scan entirely (handled below).
    if (opts.transfer_mode) {
        opts.profile = ResponseProfile::FarField;
        if (opts.n_anchor_angles > 1) {
            opts.n_cos_theta_scan = std::max(3, opts.n_anchor_angles);
            opts.n_cos_theta_nodes = opts.n_anchor_angles;
        }
    }
    if (opts.stats_out)
        *opts.stats_out = GenerationStats{};

    // Degenerate grid options, rejected here so nothing is spent on MC first.
    //
    // A real angular scan needs at least two angles. The scan's LAST point is the on-axis (ct = 1)
    // reference shape_at() normalizes every angular shape against, so a single point leaves that
    // reference at the grazing cutoff -- the shape collapses to 0 and the response comes back
    // angle-flat at the on-axis backbone value, with the whole grazing scan discarded. A count of
    // 0 or less is worse: scan_ct stays empty and greedy_ct_nodes' `n - 1` underflows to SIZE_MAX,
    // which is then used to index it. The angle-flat transfer variant returns before the scan, and
    // the anchored one has already forced n_cos_theta_scan >= 3 just above, so neither is caught.
    if (!(opts.transfer_mode && opts.n_anchor_angles <= 1) && opts.n_cos_theta_scan < 2)
        throw std::runtime_error("ResponseGenerator: n_cos_theta_scan must be >= 2");
    // Stages 2/3 hang the angular and near-field scans off the shape energies; with none of them
    // shape_E comes out empty and the tensor assembly below indexes it anyway.
    if (opts.shape_energy_targets_keV.empty() && (opts.n_shape_energies < 1))
        throw std::runtime_error("ResponseGenerator: n_shape_energies must be >= 1");
    // cos_theta_min is the grazing END of a scan that always reaches 1.0, so at 1.0 or above the
    // scan stops ascending and the cos-theta table has duplicate nodes. Pchip does catch this,
    // but only as "x must be strictly ascending", which never names the option at fault.
    // > 0 as well: the front grid must stay in front of the face plane - the eta tables tell a back
    //  node (side & back coverage) from a front one by its sign.
    if (!(opts.cos_theta_min > 0.0) || !(opts.cos_theta_min < 1.0))
        throw std::runtime_error("ResponseGenerator: cos_theta_min must be in (0, 1)");
    // Boxes scan azimuth too. plan_nodes() already reports max(1, n_phi_nodes), so clamp rather
    // than reject and the plan and the run agree; left alone, phi_nodes is empty and np == 0
    // makes every stage-2/3 tensor row zero-length.
    opts.n_phi_nodes = std::max(1, opts.n_phi_nodes);

    Runner run(gd, opts);
    run.nodes_total = estimated_node_count(gd, opts);

    auto resp = std::make_shared<DetectorResponse>();
    resp->descriptor = gd;
    for (size_t i = 0; i < gd.materials.size(); ++i)
        resp->mu_tables.push_back(
            MuTable::sample(*run.mat(static_cast<int>(i)), static_cast<int>(i),
                            10.0, 10000.0, 45, opts.mu_edge_flank_rel));
    resp->provenance.method = opts.transfer_mode ? ProductionMethod::QuickMcTransfer
                                                 : ProductionMethod::FullMc;
    resp->provenance.profile = opts.profile;
    resp->provenance.node_fep_precision = opts.node_fep_precision;
    if (!opts_in.node_precision)  // a caller's own precision map is neither profile
        resp->provenance.precision_profile = opts.precision_profile;
    if (opts.transfer_mode)
        resp->provenance.n_anchor_angles = std::max(1, opts.n_anchor_angles);
    else
        resp->provenance.back_coverage = opts.back_coverage;
    resp->provenance.generation_seed = opts.base_seed;
    resp->provenance.kernel_n_rays = opts.kernel_n_rays;
    // Record the window the FEP tallies were actually scored with, so a consumer
    //  crediting in-window Compton can match it rather than assume it.
    resp->provenance.fep_window_keV = opts.fep_window_keV;
    resp->provenance.detector_name = opts.detector_name;
    resp->provenance.valid_e_min_keV = opts.e_min_keV;
    resp->provenance.valid_e_max_keV = opts.e_max_keV;
    resp->finalize();  // geometry + mu lookups; tables still empty

    const double a = gd.transverse_half_extent();
    const double d_far = std::max(opts.far_distance_a * a, 10.0);
    const bool box = gd.shape == DetectorShape::Box;
    const double phi_span =
        box ? ((gd.dimensions_cm.size() > 1 &&
                std::fabs(gd.dimensions_cm[0] - gd.dimensions_cm[1]) < 1e-9)
                   ? 45.0 : 90.0)
            : 0.0;

    const std::vector<double> edges =
        crystal_edges(gd, opts.e_min_keV, opts.e_max_keV);
    resp->eta_fep.edges_keV = edges;

    // ---- 1. energy backbone (on-axis, far field) ---------------------------
    // The grid is shared with plan_nodes(), so a host's per-stage plan is what runs.
    std::vector<double> scan_E = backbone_scan_energies(gd, opts);
    const double scan_e_lo = scan_E.front(), scan_e_hi = scan_E.back();

    const Eigen::Vector3d far_pos(0.0, 0.0, -d_far);
    const ApertureQuadrature q_far = resp->make_quadrature(far_pos);

    std::vector<double> bb_ln_eta(scan_E.size()), bb_sig(scan_E.size());
    std::vector<double> bb_tot(scan_E.size()), bb_tot_sig(scan_E.size());
    std::vector<bool> bb_measured(scan_E.size(), false);
    // The lowest energies, where hardly anything reaches the crystal, run no MC (see
    //  GenerationOptions::skip_transmission_below): unmeasured, they are held as zero-FEP ones are.
    const size_t n_skip = n_low_transmission(*resp, opts, scan_E);
    for (size_t i = n_skip; i < scan_E.size(); ++i) {
        const EfficiencyResult r =
            run.run_node(scan_E[i], far_pos, /*stage=*/1, static_cast<uint32_t>(i));
        const double K = resp->kernel_K(scan_E[i], q_far, MuChoice::Total);
        bb_measured[i] = (r.full_energy_peak_efficiency > 0.0 && K > 0.0);
        if (bb_measured[i]) {
            bb_ln_eta[i] = std::log(r.full_energy_peak_efficiency / K);
            bb_sig[i] = r.fep_uncertainty / r.full_energy_peak_efficiency;
        }
        bb_tot[i] = r.total_efficiency;
        bb_tot_sig[i] = r.total_uncertainty / std::max(r.total_efficiency, 1e-300);
        run.tick("Energy backbone");
    }

    // Backbone eps_tot points -- needed by the tier auto-choice in BOTH the
    // transfer-flat path (which returns before the angular scan) and the full
    // path (whose angular loop appends more below). Over the whole scan, before
    // zero-FEP energies are dropped: a total can register where no FEP does.
    std::vector<TotPoint> tot_points;
    for (size_t i = n_skip; i < scan_E.size(); ++i) {
        const double K_nors =
            resp->kernel_K(scan_E[i], q_far, MuChoice::NoRayleigh);
        const double K_tot = resp->kernel_K(scan_E[i], q_far, MuChoice::Total);
        tot_points.push_back({scan_E[i], bb_tot[i], bb_tot_sig[i], K_nors, K_tot});
    }

    // A zero FEP is a real answer where the endcap and dead layer pass ~1e-10 of
    // the photons (10-20 keV behind ~1.5 mm Al + 0.6 mm Ge), but it has no ln eta.
    // Drop those energies from the backbone: the attenuation that zeroed the MC is
    // in K, so the nearest measured eta -- held out to the range ends by
    // hold_eta_table_ends() -- still gives eps ~ 0 there.
    bool bb_dropped = false;
    {
        size_t n = 0;
        for (size_t i = 0; i < scan_E.size(); ++i) {
            if (!bb_measured[i]) continue;
            scan_E[n] = scan_E[i];
            bb_ln_eta[n] = bb_ln_eta[i];
            bb_sig[n] = bb_sig[i];
            bb_tot[n] = bb_tot[i];
            bb_tot_sig[n] = bb_tot_sig[i];
            ++n;
        }
        if (n == 0)
            throw std::runtime_error("ResponseGenerator: zero full-energy-peak efficiency"
                                     " at every backbone energy");
        bb_dropped = (n < scan_E.size());
        for (std::vector<double>* v : {&scan_E, &bb_ln_eta, &bb_sig, &bb_tot, &bb_tot_sig})
            v->resize(n);
    }

    std::vector<size_t> e_nodes = greedy_energy_nodes(
        scan_E, bb_ln_eta, bb_sig, edges, static_cast<size_t>(opts.n_energy_nodes),
        opts.node_interp_tol, opts.node_noise_k);
    // Where the coarse part of the grid starts (GenerationOptions::coarse_above_keV) is a node, as
    //  the scan's ends are: the shape energy aimed there then lands on it, rather than in the coarse
    //  part, whose shapes are held.
    if (opts.coarse_above_keV > 0.0) {
        for (size_t i = 0; i < scan_E.size(); ++i) {
            if (std::fabs(scan_E[i] / opts.coarse_above_keV - 1.0) < 1e-9) {
                const std::vector<size_t>::iterator pos =
                    std::lower_bound(e_nodes.begin(), e_nodes.end(), i);
                if ((pos == e_nodes.end()) || (*pos != i)) e_nodes.insert(pos, i);
            }
        }
    }

    // ---- EFFTRAN transfer, angle-flat variant ------------------------------
    // MC only the on-axis backbone; two identical sentinel cos-theta nodes make
    // eta angle-flat, and the query-time kernel K carries all angular/distance
    // transfer. Skips the angular + near-field MC entirely.
    if (opts.transfer_mode && opts.n_anchor_angles <= 1) {
        EtaTable& t = resp->eta_fep;
        for (const size_t n : e_nodes) t.energies_keV.push_back(scan_E[n]);
        t.cos_thetas = {opts.cos_theta_min, 1.0};
        t.ln_eta.assign(t.energies_keV.size() * 2, 0.0);
        t.frac_sigma.assign(t.ln_eta.size(), 0.0);
        for (size_t e = 0; e < t.energies_keV.size(); ++e) {
            const double bb = smoothed_node_value(e_nodes[e], e_nodes, scan_E,
                                                  bb_ln_eta, bb_sig, edges);
            const double bs = bb_sig[e_nodes[e]];
            for (size_t c = 0; c < 2; ++c) {
                t.ln_eta[t.index(e, c, 0)] = bb;
                t.frac_sigma[t.index(e, c, 0)] = bs;
            }
        }
        hold_eta_table_ends(t, scan_e_lo, scan_e_hi, kHeldFracSigma);
        if (decide_tot_tier(*resp, tot_points, opts) == TotDecision::NeedTable)
            resp->tot_eff.tier = TotEffTier::BCurve;  // no angular data -> b(E)
        resp->provenance.min_distance_cm = 2.0 * a;  // far-field validity floor
        resp->model_transfer = SigmaTransferModel{};  // honest off-axis/near sigma
        resp->scatter_in_recapture = kTotalScatterInRecapture;  // total near-field
        apply_measured_floors(*resp, gd);
        resp->finalize();
        if (opts.progress) opts.progress(1.0, "Done");
        return resp;
    }

    // ---- 2. angular shape scans --------------------------------------------
    // Shape energies: log-spaced across the range, snapped to selected nodes --
    // when zero-FEP energies were dropped, to well-measured ones (backbone sigma
    // <= 10%) where there are any. Behind a thick window the first energy with
    // counts at all is barely measured, and scans there would be noise
    // (interpolated up to the next shape energy), each node run to the per-node
    // cap. Gated so a run with nothing dropped is unchanged.
    std::vector<double> shape_E;
    {
        std::vector<size_t> shape_cands;
        for (const size_t n : e_nodes)
            if (!bb_dropped || bb_sig[n] <= 0.10) shape_cands.push_back(n);
        if (shape_cands.empty()) shape_cands = e_nodes;

        std::set<double> uniq;
        for (const double target : shape_energy_targets(opts)) {
            double best = scan_E[shape_cands[0]];
            for (const size_t n : shape_cands)
                if (std::fabs(std::log(scan_E[n] / target)) <
                    std::fabs(std::log(best / target)))
                    best = scan_E[n];
            uniq.insert(best);
        }
        shape_E.assign(uniq.begin(), uniq.end());
    }

    // The max(1, ...) below is unreachable as written -- the >= 2 check in generate() above
    // already guarantees it -- but it is kept so this loop cannot reintroduce 0/0 on its own if
    // that check is ever moved or relaxed. Matches the sibling loops above and below.
    std::vector<double> scan_ct;
    for (int i = 0; i < opts.n_cos_theta_scan; ++i)
        scan_ct.push_back(opts.cos_theta_min +
                          (1.0 - opts.cos_theta_min) * double(i) /
                              std::max(1, opts.n_cos_theta_scan - 1));

    std::vector<double> phi_nodes;
    if (box)
        for (int i = 0; i < opts.n_phi_nodes; ++i)
            phi_nodes.push_back(phi_span * double(i) /
                                std::max(1, opts.n_phi_nodes - 1));
    const size_t np = box ? phi_nodes.size() : 1;

    // ang_ln_eta[iE][ict][ip], ang_sig same; the eps_tot `tot_points` seeded
    // from the backbone above gets the angular samples appended in the loop.
    const size_t nE_s = shape_E.size();
    std::vector<std::vector<double>> ang_ln_eta(nE_s), ang_sig(nE_s);
    // The eps_tot residual (eta_tot = eps_tot / K) measured on the same scan;
    // used when the tier auto-choice lands on the eta_tot table (HPGe-class -
    // its ANGULAR shape differs from the FEP one via dead-layer scatter-in).
    std::vector<std::vector<double>> ang_ln_tot(nE_s), ang_tot_sig(nE_s);

    // A scan node with no MC count (a grazing path through a thick dead layer, at
    // the lowest shape energy) has no ln eta: hold the nearest measured node's --
    // nearest cos-theta, ties toward on-axis, then nearest phi -- since K carries
    // the attenuation that zeroed it. A scan with nothing measured is angle-flat.
    // Held nodes carry kHeldFracSigma, so greedy_ct_nodes' noise gate skips them.
    auto hold_unmeasured = [np](std::vector<double>& ln, std::vector<double>& sig,
                                const std::vector<bool>& ok) {
        for (size_t k = 0; k < ln.size(); ++k) {
            if (ok[k]) continue;
            const size_t ic = k / np, ip = k % np;
            size_t best = SIZE_MAX, best_key = SIZE_MAX;
            for (size_t j = 0; j < ln.size(); ++j) {
                if (!ok[j]) continue;
                const size_t jc = j / np, jp = j % np;
                const size_t dc = (jc > ic) ? (jc - ic) : (ic - jc);
                const size_t dp = (jp > ip) ? (jp - ip) : (ip - jp);
                const size_t key = (2 * dc + ((jc < ic) ? 1 : 0)) * np + dp;
                if (key < best_key) { best = j; best_key = key; }
            }
            ln[k] = (best == SIZE_MAX) ? 0.0 : ln[best];
            sig[k] = kHeldFracSigma;
        }
    };

    uint32_t ang_node_id = 0;
    for (size_t ie = 0; ie < nE_s; ++ie) {
        ang_ln_eta[ie].resize(scan_ct.size() * np);
        ang_sig[ie].resize(scan_ct.size() * np);
        ang_ln_tot[ie].resize(scan_ct.size() * np);
        ang_tot_sig[ie].resize(scan_ct.size() * np);
        std::vector<bool> fep_ok(scan_ct.size() * np, false);
        std::vector<bool> tot_ok(scan_ct.size() * np, false);
        for (size_t ic = 0; ic < scan_ct.size(); ++ic) {
            for (size_t ip = 0; ip < np; ++ip) {
                const double phi_rad =
                    box ? phi_nodes[ip] * kPi / 180.0 : 0.0;
                const Eigen::Vector3d src =
                    source_position(d_far, scan_ct[ic], phi_rad);
                const EfficiencyResult r =
                    run.run_node(shape_E[ie], src, /*stage=*/2, ang_node_id++);
                const ApertureQuadrature q = resp->make_quadrature(src);
                const double K =
                    resp->kernel_K(shape_E[ie], q, MuChoice::Total);
                const size_t k = ic * np + ip;
                fep_ok[k] = (r.full_energy_peak_efficiency > 0.0 && K > 0.0);
                if (fep_ok[k]) {
                    ang_ln_eta[ie][k] = std::log(r.full_energy_peak_efficiency / K);
                    ang_sig[ie][k] = r.fep_uncertainty / r.full_energy_peak_efficiency;
                }
                tot_ok[k] = (r.total_efficiency > 0.0 && K > 0.0);
                if (tot_ok[k]) {
                    ang_ln_tot[ie][k] = std::log(r.total_efficiency / K);
                    ang_tot_sig[ie][k] = r.total_uncertainty / r.total_efficiency;
                }
                if (r.total_efficiency > 0.0) {
                    const double K_nors =
                        resp->kernel_K(shape_E[ie], q, MuChoice::NoRayleigh);
                    tot_points.push_back(
                        {shape_E[ie], r.total_efficiency,
                         r.total_uncertainty / r.total_efficiency, K_nors, K});
                }
                run.tick("Angular response");
            }
        }
        hold_unmeasured(ang_ln_eta[ie], ang_sig[ie], fep_ok);
        hold_unmeasured(ang_ln_tot[ie], ang_tot_sig[ie], tot_ok);
    }

    // GenerationOptions::guarded_shape_blend: between shape energies where a shape is more than a
    //  factor e from on-axis, the tables' ln-E interpolation between energy nodes would be eta's -
    //  which there swings with the kernel by orders of magnitude while the efficiency does not
    //  (a planar HPGe at cos-theta 0.1 and 20-30 keV: K 1e-25 to 1e-10, FEP 2e-7 to 2e-6).  So
    //  every measured backbone energy in such an interval becomes a node, for the guarded blend
    //  below to set; the backbone was run at all of them, so this costs no Monte Carlo.
    if (opts.guarded_shape_blend && (nE_s > 1)) {
        ShapeInterp si;
        si.set(shape_E, edges);
        const size_t axis = (scan_ct.size() - 1) * np;
        std::vector<double> max_shape(nE_s, 0.0);
        for (size_t ie = 0; ie < nE_s; ++ie) {
            for (size_t k = 0; k < ang_ln_eta[ie].size(); ++k) {
                max_shape[ie] = std::max({max_shape[ie],
                                          std::fabs(ang_ln_eta[ie][k] - ang_ln_eta[ie][axis]),
                                          std::fabs(ang_ln_tot[ie][k] - ang_ln_tot[ie][axis])});
            }
        }
        for (size_t n = 0; n < scan_E.size(); ++n) {
            size_t i0, i1;
            double w;
            si.bracket(scan_E[n], i0, i1, w);
            if ((i0 == i1) || (std::max(max_shape[i0], max_shape[i1]) <= 1.0)) continue;
            const std::vector<size_t>::iterator pos =
                std::lower_bound(e_nodes.begin(), e_nodes.end(), n);
            if ((pos == e_nodes.end()) || (*pos != n)) e_nodes.insert(pos, n);
        }
    }

    // Greedy shared cos-theta nodes (phi = 0 curves).
    std::vector<std::vector<double>> ct_curves, ct_sig_curves;
    for (size_t ie = 0; ie < nE_s; ++ie) {
        std::vector<double> c(scan_ct.size()), s(scan_ct.size());
        for (size_t ic = 0; ic < scan_ct.size(); ++ic) {
            c[ic] = ang_ln_eta[ie][ic * np + 0];
            s[ic] = ang_sig[ie][ic * np + 0];
        }
        ct_curves.push_back(std::move(c));
        ct_sig_curves.push_back(std::move(s));
    }
    // Scans stopped on total precision make the total the product: resolve its angular shape too,
    //  not only the (now noisier) FEP's.
    if (opts.scans_stop_on_total) {
        for (size_t ie = 0; ie < nE_s; ++ie) {
            std::vector<double> c(scan_ct.size()), s(scan_ct.size());
            for (size_t ic = 0; ic < scan_ct.size(); ++ic) {
                c[ic] = ang_ln_tot[ie][ic * np + 0];
                s[ic] = ang_tot_sig[ie][ic * np + 0];
            }
            ct_curves.push_back(std::move(c));
            ct_sig_curves.push_back(std::move(s));
        }
    }
    const std::vector<size_t> ct_nodes = greedy_ct_nodes(
        scan_ct, ct_curves, ct_sig_curves, static_cast<size_t>(opts.n_cos_theta_nodes),
        opts.node_interp_tol, opts.node_noise_k);

    // ---- assemble the eta_fep tensor ---------------------------------------
    ShapeInterp shape_interp;
    shape_interp.set(shape_E, opts.guarded_shape_blend ? edges : std::vector<double>{});

    // GenerationOptions::guarded_shape_blend: the shape at backbone energy E from the bracketing
    //  shape energies i0, i1 (weight w), `shape_of(j)` giving shape energy j's shape for a source at
    //  `src`.  Returns the blended shape, adding the blend's own uncertainty to `var`:
    //   - where either shape is more than a factor e from on-axis, the kernel misses the physics
    //     (counts arrive by scattering along paths K sees as nearly closed) and the shape moves -
    //     fully by a factor e^2 - to the blend in the kernel's angular contrast, ln K(src) -
    //     ln K(on axis): ln-E linear is exact only where eta follows K, and this one also where
    //     the efficiency no longer depends on K; the two blends' difference is its sigma;
    //   - beyond the shape energies on its side of every edge the shape is held, its sigma grown
    //     with the ln-E distance at the rate the shape changes toward it from its neighbour.
    std::map<std::array<double, 3>, ApertureQuadrature> guard_quadratures;
    const auto kernel_contrast = [&](double E, const Eigen::Vector3d& src) -> double {
        const std::array<double, 3> key{src.x(), src.y(), src.z()};
        auto it = guard_quadratures.find(key);
        if (it == guard_quadratures.end())
            it = guard_quadratures.emplace(key, resp->make_quadrature(src)).first;
        const double k = resp->kernel_K(E, it->second, MuChoice::Total);
        const double k_axis = resp->kernel_K(E, q_far, MuChoice::Total);
        return std::log(std::max(k, 1e-300)) - std::log(std::max(k_axis, 1e-300));
    };
    const auto blend_shape = [&](double E, size_t i0, size_t i1, double w,
                                 const std::function<double(size_t)>& shape_of,
                                 const Eigen::Vector3d& src, double& var) -> double {
        const double s0 = shape_of(i0), s1 = shape_of(i1);
        const double plain = (1.0 - w) * s0 + w * s1;
        if (i0 == i1) {
            const double x = std::log(E), x0 = shape_interp.ln_es[i0];
            const size_t j = (x > x0) ? ((i0 > 0) ? (i0 - 1) : i0)
                                      : ((i0 + 1 < shape_E.size()) ? (i0 + 1) : i0);
            if ((j != i0) && (shape_interp.seg[j] == shape_interp.seg[i0]) && (x != x0)) {
                const double rate =
                    std::fabs(s0 - shape_of(j)) / std::fabs(x0 - shape_interp.ln_es[j]);
                const double h = rate * std::fabs(x - x0);
                var += h * h;
            }
            return plain;
        }
        const double beta =
            std::min(1.0, std::max(0.0, std::max(std::fabs(s0), std::fabs(s1)) - 1.0));
        if (!(beta > 0.0)) return plain;
        const double u = kernel_contrast(E, src);
        const double u0 = kernel_contrast(shape_E[i0], src), u1 = kernel_contrast(shape_E[i1], src);
        const double lam = (std::fabs(u1 - u0) > 1e-3)
                               ? std::min(1.0, std::max(0.0, (u - u0) / (u1 - u0)))
                               : w;
        const double d = beta * (((1.0 - lam) * s0 + lam * s1) - plain);
        var += d * d;
        return plain + d;
    };
    const auto front_src = [&](size_t ic_scan, size_t p) -> Eigen::Vector3d {
        return source_position(d_far, scan_ct[ic_scan], box ? phi_nodes[p] * kPi / 180.0 : 0.0);
    };

    EtaTable& t = resp->eta_fep;
    for (const size_t n : e_nodes) t.energies_keV.push_back(scan_E[n]);
    for (const size_t c : ct_nodes) t.cos_thetas.push_back(scan_ct[c]);
    if (box) t.phis_deg = phi_nodes;
    const size_t tnc = t.cos_thetas.size();
    const size_t tnp = box ? phi_nodes.size() : 1;
    t.ln_eta.assign(t.energies_keV.size() * tnc * tnp, 0.0);
    t.frac_sigma.assign(t.ln_eta.size(), 0.0);

    // Angular shape relative to (ct = 1, phi = 0), per shape energy.
    auto shape_at = [&](size_t ie, size_t ic_scan, size_t ip) {
        return ang_ln_eta[ie][ic_scan * np + ip] -
               ang_ln_eta[ie][(scan_ct.size() - 1) * np + 0];
    };

    for (size_t e = 0; e < t.energies_keV.size(); ++e) {
        const double E = t.energies_keV[e];
        const double bb = smoothed_node_value(e_nodes[e], e_nodes, scan_E,
                                              bb_ln_eta, bb_sig, edges);
        const double bb_s = bb_sig[e_nodes[e]];
        size_t i0, i1;
        double w;
        shape_interp.bracket(E, i0, i1, w);
        for (size_t c = 0; c < tnc; ++c) {
            const size_t ic_scan = ct_nodes[c];
            for (size_t p = 0; p < tnp; ++p) {
                double sh = (1.0 - w) * shape_at(i0, ic_scan, p) +
                            w * shape_at(i1, ic_scan, p);
                double guard_var = 0.0;
                if (opts.guarded_shape_blend)
                    sh = blend_shape(E, i0, i1, w,
                                     [&](size_t j) { return shape_at(j, ic_scan, p); },
                                     front_src(ic_scan, p), guard_var);
                const double sh_s =
                    std::max(ang_sig[i0][ic_scan * np + p],
                             ang_sig[i1][ic_scan * np + p]);
                t.ln_eta[t.index(e, c, p)] = bb + sh;
                t.frac_sigma[t.index(e, c, p)] =
                    std::sqrt(bb_s * bb_s + sh_s * sh_s + guard_var);
            }
        }
    }

    // ---- 3. near-field model ------------------------------------------------
    // Each node's MC total, for the near-field TOTAL table built once the total's far-field tier
    // exists (step 5): the same nodes, the same histories - no extra MC.
    std::vector<double> near_tot, near_tot_sig;
    if (opts.profile != ResponseProfile::FarField) {
        // Tabulated ln N on a direct (cos_theta x distance) tensor grid per
        // shape energy (PCHIP-interpolated at eval). The prior (z_over_a,theta)
        // scan never sampled grazing-at-small-d -- z = d*cos(theta) collapses,
        // so at contact only near-grazing angles were reached -- which is
        // exactly where the worst probes lived (35-60 keV, 70-89 deg, d<10cm).
        // Angular nodes are dense toward grazing and reach the same edge as the
        // eta grid (cos_theta 0.02 ~ 88.85 deg); distance nodes are geometric
        // (suits PCHIP in ln d) with an outer ln N = 0 anchor row (no MC) so N
        // fades smoothly to 1 above the breakpoint.
        const std::vector<double> near_cts{0.02, 0.06, 0.105, 0.208, 0.342,
                                           0.53, 0.766, 0.94, 1.0};
        std::vector<double> d_over_a{0.12, 0.3, 0.6, 1.0, 1.4, 1.8, 2.4, 3.0};
        if (opts.profile == ResponseProfile::Contact)
            d_over_a.insert(d_over_a.begin(), 0.06);
        const double d_anchor_over_a = 4.0;  // ln N = 0 anchor row, no MC

        // Re-finalize the (now full) eta table so the far prediction works.
        resp->eta_fep.finalize();

        NearFieldModel& nf = resp->near_field;
        nf.energies_keV = shape_E;
        if (opts.guarded_shape_blend)
            nf.edges_keV = edges;
        nf.cos_thetas = near_cts;
        for (const double dr : d_over_a) nf.dists_cm.push_back(dr * a);
        nf.dists_cm.push_back(d_anchor_over_a * a);
        const size_t nnc = nf.cos_thetas.size();
        const size_t nnd = nf.dists_cm.size();
        nf.ln_n.assign(nE_s * nnc * nnd, 0.0);      // anchor row stays 0
        nf.frac_sigma.assign(nf.ln_n.size(), 0.002);  // anchor sigma
        near_tot.assign(nf.ln_n.size(), 0.0);         // 0 = no usable MC total
        near_tot_sig.assign(nf.ln_n.size(), 0.0);

        uint32_t near_id = 0;
        for (size_t ie = 0; ie < nE_s; ++ie) {
            const double E = shape_E[ie];
            for (size_t ic = 0; ic < nnc; ++ic) {
                const double ct = nf.cos_thetas[ic];
                for (size_t id = 0; id + 1 < nnd; ++id) {  // skip anchor row
                    const double d = nf.dists_cm[id];
                    const Eigen::Vector3d src = source_position(d, ct);
                    // fep_only transport would skip the eps_tot tally this node's total
                    // feeds (the near-field total table, step 5), so it stays off here.
                    // (Its eps_fep now agrees with full transport on bore-hole
                    // detectors too - DESIGN.md "Simulation Modes" - so that is the
                    // only reason.)
                    const EfficiencyResult r =
                        run.run_node(E, src, /*stage=*/3, near_id++,
                                     /*fep_only=*/false);
                    const ApertureQuadrature q = resp->make_quadrature(src);
                    const double K = resp->kernel_K(E, q, MuChoice::Total);
                    const size_t idx = nf.index(ie, ic, id);
                    near_tot[idx] = r.total_efficiency;
                    near_tot_sig[idx] = r.total_uncertainty;
                    if (r.full_energy_peak_efficiency <= 0.0 || K <= 0.0) {
                        // A table cannot skip a node: hold the previous
                        // (smaller-d) value so PCHIP is not kinked; inflate its
                        // sigma honestly.
                        nf.ln_n[idx] =
                            (id > 0) ? nf.ln_n[nf.index(ie, ic, id - 1)] : 0.0;
                        nf.frac_sigma[idx] = 0.75;
                        run.tick("Near field");
                        continue;
                    }
                    bool clamped = false;
                    const double ln_eta_far =
                        resp->eta_fep.eval_ln(E, ct, 0.0, clamped);
                    nf.ln_n[idx] =
                        std::log(r.full_energy_peak_efficiency / K) - ln_eta_far;
                    nf.frac_sigma[idx] =
                        r.fep_uncertainty / r.full_energy_peak_efficiency;
                    run.tick("Near field");
                }
            }
        }
        nf.finalize();

        // Gate: apply N for all d < the anchor distance (the outermost distance
        // node, where ln N is pinned to 0). The table is measured -- not
        // extrapolated -- everywhere inside and fades smoothly to 1 at the
        // anchor, so a single distance gate suffices. (A per-(E,ct) MEASURED
        // 1%-breakpoint scan was tried and reverted: it only sampled ct in
        // {0.5,1.0}, so extreme grazing clamped to the ct=0.5 breakpoint and
        // switched N off far too early -- an ~9% over-prediction where the
        // grazing near-field correction was still large -- and the |lnN|>1%
        // crossing was bimodal/noisy across energy.) break_cos_thetas is kept
        // as a 2-node grid so breakpoint_d_cm's bilinear lookup returns the
        // constant anchor distance for any cos_theta.
        nf.break_cos_thetas = {0.02, 1.0};
        nf.break_d_cm.assign(nf.energies_keV.size() * 2, nf.dists_cm.back());
    } else {
        // Far-field profile: validity floor at the S1-measured kernel
        // breakpoint envelope (1.1-1.8 a) -- conservative 2 a.
        resp->provenance.min_distance_cm = 2.0 * a;
    }

    // ---- 4. eps_tot tier auto-choice ----------------------------------------
    if (decide_tot_tier(*resp, tot_points, opts) == TotDecision::NeedTable) {
        // eta_tot table: same assembly as eta_fep but for eps_tot / K.
        resp->tot_eff.tier = TotEffTier::EtaTotTable;
        {
            EtaTable& tt = resp->tot_eff.eta_tot;
            tt.energies_keV = t.energies_keV;
            tt.cos_thetas = t.cos_thetas;
            tt.phis_deg = t.phis_deg;
            tt.edges_keV = t.edges_keV;
            tt.ln_eta.assign(t.ln_eta.size(), 0.0);
            tt.frac_sigma.assign(t.ln_eta.size(), 0.0);

            // Backbone eta_tot (on-axis, from the dense energy scan) +
            // MEASURED eps_tot angular shape from the same scans as the FEP
            // shape (the eps_tot shape differs - dead-layer scatter-in is
            // angle-dependent for HPGe-class detectors).
            std::vector<double> bb_ln_tot(scan_E.size());
            for (size_t i = 0; i < scan_E.size(); ++i) {
                const double K =
                    resp->kernel_K(scan_E[i], q_far, MuChoice::Total);
                bb_ln_tot[i] = std::log(std::max(bb_tot[i], 1e-300) /
                                        std::max(K, 1e-300));
            }

            auto tot_shape_at = [&](size_t ie, size_t ic_scan, size_t ip) {
                return ang_ln_tot[ie][ic_scan * np + ip] -
                       ang_ln_tot[ie][(scan_ct.size() - 1) * np + 0];
            };

            for (size_t e = 0; e < tt.energies_keV.size(); ++e) {
                size_t i0, i1;
                double w;
                shape_interp.bracket(tt.energies_keV[e], i0, i1, w);
                for (size_t c = 0; c < tnc; ++c) {
                    const size_t ic_scan = ct_nodes[c];
                    for (size_t p = 0; p < tnp; ++p) {
                        double sh = (1.0 - w) * tot_shape_at(i0, ic_scan, p) +
                                    w * tot_shape_at(i1, ic_scan, p);
                        double guard_var = 0.0;
                        if (opts.guarded_shape_blend)
                            sh = blend_shape(tt.energies_keV[e], i0, i1, w,
                                             [&](size_t j) { return tot_shape_at(j, ic_scan, p); },
                                             front_src(ic_scan, p), guard_var);
                        const double sh_s =
                            std::max(ang_tot_sig[i0][ic_scan * np + p],
                                     ang_tot_sig[i1][ic_scan * np + p]);
                        tt.ln_eta[tt.index(e, c, p)] =
                            bb_ln_tot[e_nodes[e]] + sh;
                        tt.frac_sigma[tt.index(e, c, p)] = std::sqrt(
                            bb_tot_sig[e_nodes[e]] * bb_tot_sig[e_nodes[e]] +
                            sh_s * sh_s + guard_var);
                    }
                }
            }
        }
    }

    // EFFTRAN few-anchor transfer: the coarse eta(E,theta) still under-resolves
    // the angular residual, so attach the honest off-axis/near sigma envelope.
    if (opts.transfer_mode) {
        resp->model_transfer = SigmaTransferModel{};
        resp->scatter_in_recapture = kTotalScatterInRecapture;
    }

    // ---- 5. near-field total -------------------------------------------------
    // The kernel alone carries the far-field total inward only to 1-4% at grazing angles (HPGe,
    // vs direct MC), while the near-field nodes above measured the total at every position.  Keep
    // that: ln N_tot = ln(MC total / the far-field model) on the FEP table's own lattice and
    // breakpoints, the far-field model being eps_total_at with no table yet - exactly what would
    // otherwise be served there.  Built last, so the tier and everything it reads are final.
    if (!near_tot.empty() && resp->tot_eff.characterized()) {
        NearFieldModel tn = resp->near_field;   // axes + breakpoints; values replaced below
        resp->tot_eff.near_field = NearFieldModel{};
        resp->tot_eff.finalize();

        const size_t nnc = tn.cos_thetas.size();
        const size_t nnd = tn.dists_cm.size();
        for (size_t ic = 0; ic < nnc; ++ic) {
            for (size_t id = 0; id + 1 < nnd; ++id) {  // the anchor row stays ln N = 0
                const Eigen::Vector3d src = source_position(tn.dists_cm[id], tn.cos_thetas[ic]);
                const ApertureQuadrature q = resp->make_quadrature(src);
                for (size_t ie = 0; ie < tn.energies_keV.size(); ++ie) {
                    const size_t idx = tn.index(ie, ic, id);
                    const double mc = near_tot[idx];
                    const double far = resp->eps_total_at(tn.energies_keV[ie], src, q).value;
                    if (mc > 0.0 && far > 0.0) {
                        tn.ln_n[idx] = std::log(mc / far);
                        tn.frac_sigma[idx] = near_tot_sig[idx] / mc;
                    } else {
                        // As for the FEP table: hold the smaller-d value rather than kink the
                        // PCHIP, with an honestly inflated sigma.
                        tn.ln_n[idx] = (id > 0) ? tn.ln_n[tn.index(ie, ic, id - 1)] : 0.0;
                        tn.frac_sigma[idx] = 0.75;
                    }
                }
            }
        }

        resp->tot_eff.near_field = std::move(tn);
    }//if( a near-field scan ran )

    // ---- 6. side & back incidence ------------------------------------------
    // A far-field scan behind the face plane, normalised exactly as the front angular shape is (to
    //  the on-axis scan point) and added to the eta tables below the grazing node.  EtaTable
    //  interpolates the front and back node sets separately (see EtaTable::eval_ln), so every front
    //  value is what a response without coverage gives.
    const std::vector<double> back_thetas = back_coverage_thetas(opts.back_coverage);
    if (!back_thetas.empty() && !opts.transfer_mode) {
        std::vector<double> back_ct;
        for (auto it = back_thetas.rbegin(); it != back_thetas.rend(); ++it)
            back_ct.push_back(std::cos(*it * kPi / 180.0));   // ascending (most negative first)
        const size_t nb = back_ct.size();

        std::vector<std::vector<double>> b_ln_eta(nE_s), b_sig(nE_s), b_ln_tot(nE_s), b_tot_sig(nE_s);
        std::vector<std::vector<bool>> b_fep_ok(nE_s), b_tot_ok(nE_s);   // the MC measured it
        // A long detector can reach d_far behind its face: keep each node at least `a` clear of the
        //  detector's outside (no ordinary detector comes near this).
        const GeometryDescriptor::Envelope back_env = gd.outer_envelope();
        std::vector<Eigen::Vector3d> back_src(nb * np, Eigen::Vector3d::Zero());
        for (size_t ib = 0; ib < nb; ++ib) {
            for (size_t ip = 0; ip < np; ++ip) {
                const double phi_rad = box ? phi_nodes[ip] * kPi / 180.0 : 0.0;
                const Eigen::Vector3d u = source_position(1.0, back_ct[ib], phi_rad);
                const double d_node = std::max(d_far, back_env.exit_distance_cm(u) + a);
                back_src[ib * np + ip] = source_position(d_node, back_ct[ib], phi_rad);
            }
        }
        uint32_t back_id = 0;
        for (size_t ie = 0; ie < nE_s; ++ie) {
            b_ln_eta[ie].resize(nb * np);
            b_sig[ie].resize(nb * np);
            b_ln_tot[ie].resize(nb * np);
            b_tot_sig[ie].resize(nb * np);
            b_fep_ok[ie].assign(nb * np, false);
            b_tot_ok[ie].assign(nb * np, false);
            for (size_t ib = 0; ib < nb; ++ib) {
                for (size_t ip = 0; ip < np; ++ip) {
                    const Eigen::Vector3d& src = back_src[ib * np + ip];
                    const EfficiencyResult r =
                        run.run_node(shape_E[ie], src, kBackStage, back_id++);
                    const ApertureQuadrature q = resp->make_quadrature(src);
                    const double K = resp->kernel_K(shape_E[ie], q, MuChoice::Total);
                    const double eps = std::max(r.full_energy_peak_efficiency, 1e-300);
                    b_ln_eta[ie][ib * np + ip] = std::log(eps / std::max(K, 1e-300));
                    b_sig[ie][ib * np + ip] = r.fep_uncertainty / eps;
                    const double tot = std::max(r.total_efficiency, 1e-300);
                    b_ln_tot[ie][ib * np + ip] = std::log(tot / std::max(K, 1e-300));
                    b_tot_sig[ie][ib * np + ip] = r.total_uncertainty / tot;
                    b_fep_ok[ie][ib * np + ip] = (r.full_energy_peak_efficiency > 0.0)
                        && (b_sig[ie][ib * np + ip] < kMaxBackNodeRelSigma);
                    b_tot_ok[ie][ib * np + ip] = (r.total_efficiency > 0.0)
                        && (b_tot_sig[ie][ib * np + ip] < kMaxBackNodeRelSigma);
                    run.tick("Side & back response");
                }
            }
        }

        // A node the MC could not measure - no full-energy counts behind a thick back at low
        //  energy, or too few to mean anything - is not data: it takes the nearest measured node's
        //  value at the same energy and azimuth (toward the face plane on a tie), or with none the
        //  on-axis value, with a 100% sigma, rather than ln(1e-300) poisoning the interpolation.
        const auto hold_unmeasured_back = [&](std::vector<std::vector<double>>& b_ln,
                                              std::vector<std::vector<double>>& b_s,
                                              const std::vector<std::vector<bool>>& ok,
                                              const std::vector<std::vector<double>>& front_ln) {
            for (size_t ie = 0; ie < nE_s; ++ie)
                for (size_t ip = 0; ip < np; ++ip)
                    for (size_t ib = 0; ib < nb; ++ib) {
                        if (ok[ie][ib * np + ip]) continue;
                        double held = front_ln[ie][(scan_ct.size() - 1) * np + 0];   // on axis
                        for (size_t k = 1; k < nb; ++k) {
                            if ((ib + k < nb) && ok[ie][(ib + k) * np + ip]) { held = b_ln[ie][(ib + k) * np + ip]; break; }
                            if ((ib >= k) && ok[ie][(ib - k) * np + ip]) { held = b_ln[ie][(ib - k) * np + ip]; break; }
                        }
                        b_ln[ie][ib * np + ip] = held;
                        b_s[ie][ib * np + ip] = 1.0;
                    }
        };
        hold_unmeasured_back(b_ln_eta, b_sig, b_fep_ok, ang_ln_eta);
        hold_unmeasured_back(b_ln_tot, b_tot_sig, b_tot_ok, ang_ln_tot);

        // Prepends the back columns to `tab`, whose existing columns stay as they are; `front_ref`
        //  is the on-axis scan value each shape is relative to, `backbone` the table's own on-axis
        //  value at each of its energies.
        const auto add_back_columns = [&](EtaTable& tab,
                                          const std::vector<std::vector<double>>& b_ln,
                                          const std::vector<std::vector<double>>& b_s,
                                          const std::vector<std::vector<double>>& front_ln) {
            const size_t ne = tab.energies_keV.size();
            const size_t nc_old = tab.cos_thetas.size();
            const size_t tnp_ = tab.phis_deg.empty() ? 1 : tab.phis_deg.size();
            EtaTable out = tab;
            out.cos_thetas = back_ct;
            out.cos_thetas.insert(out.cos_thetas.end(), tab.cos_thetas.begin(), tab.cos_thetas.end());
            out.ln_eta.assign(ne * out.cos_thetas.size() * tnp_, 0.0);
            out.frac_sigma.assign(out.ln_eta.size(), 0.0);
            // The front columns are copied verbatim.
            for (size_t e = 0; e < ne; ++e)
                for (size_t c = 0; c < nc_old; ++c)
                    for (size_t p = 0; p < tnp_; ++p) {
                        out.ln_eta[out.index(e, nb + c, p)] = tab.ln_eta[tab.index(e, c, p)];
                        out.frac_sigma[out.index(e, nb + c, p)] = tab.frac_sigma[tab.index(e, c, p)];
                    }
            // The back columns: the table's own on-axis value (its last front column, phi 0) plus
            //  the measured shape relative to the on-axis scan point, interpolated across shape
            //  energies exactly as the front's.
            for (size_t e = 0; e < ne; ++e) {
                size_t i0, i1;
                double w;
                shape_interp.bracket(tab.energies_keV[e], i0, i1, w);
                const double onaxis = tab.ln_eta[tab.index(e, nc_old - 1, 0)];
                const double onaxis_s = tab.frac_sigma[tab.index(e, nc_old - 1, 0)];
                for (size_t ib = 0; ib < nb; ++ib)
                    for (size_t p = 0; p < tnp_; ++p) {
                        const double ref0 = front_ln[i0][(scan_ct.size() - 1) * np + 0];
                        const double ref1 = front_ln[i1][(scan_ct.size() - 1) * np + 0];
                        double sh = (1.0 - w) * (b_ln[i0][ib * np + p] - ref0)
                                    + w * (b_ln[i1][ib * np + p] - ref1);
                        double guard_var = 0.0;
                        if (opts.guarded_shape_blend)
                            sh = blend_shape(tab.energies_keV[e], i0, i1, w,
                                             [&](size_t j) {
                                                 return b_ln[j][ib * np + p]
                                                        - front_ln[j][(scan_ct.size() - 1) * np + 0];
                                             },
                                             back_src[ib * np + p], guard_var);
                        const double sh_s = std::max(b_s[i0][ib * np + p], b_s[i1][ib * np + p]);
                        out.ln_eta[out.index(e, ib, p)] = onaxis + sh;
                        out.frac_sigma[out.index(e, ib, p)] =
                            std::sqrt(onaxis_s * onaxis_s + sh_s * sh_s + guard_var);
                    }
            }
            tab = std::move(out);
            tab.finalize();
        };

        add_back_columns(resp->eta_fep, b_ln_eta, b_sig, ang_ln_eta);
        if (resp->tot_eff.tier == TotEffTier::EtaTotTable)
            add_back_columns(resp->tot_eff.eta_tot, b_ln_tot, b_tot_sig, ang_ln_tot);
    }//if( side & back coverage )

    // ---- 7. side & back near field -------------------------------------------
    // The far-field back nodes above are carried inward by the kernel alone, which reads 2-9% high
    //  within a crystal radius of the housing beside and behind the detector (FEP per interaction
    //  changes with how the photons enter; InterSpec test_BackIncidence, 2026-11).  Measure ln N
    //  there as the front near-field table is measured - ln(MC / (eta K)) on (shape energy x angle
    //  x distance), with an ln N = 0 anchor row where the far back nodes sit - but on the distance
    //  a + clearance past the detector's outside (its back extended over the assumed body), so no
    //  node falls inside the detector, or where a real one keeps its cryostat or electronics.
    const BackNearLattice back_near = back_near_lattice(gd, opts);
    if (!back_near.thetas_deg.empty()) {
        resp->provenance.back_body_depth_cm = back_near.body_depth_cm;
        const GeometryDescriptor::Envelope body = resp->back_near_body();

        NearFieldModel bn;
        bn.energies_keV = shape_E;
        if (opts.guarded_shape_blend)
            bn.edges_keV = edges;
        for (auto it = back_near.thetas_deg.rbegin(); it != back_near.thetas_deg.rend(); ++it)
            bn.cos_thetas.push_back(std::cos(*it * kPi / 180.0));   // ascending, as the eta tables
        for (const double c : back_near.clearances_cm)
            bn.dists_cm.push_back(a + c);
        bn.dists_cm.push_back(back_near.anchor_d_cm);
        const size_t nnc = bn.cos_thetas.size();
        const size_t nnd = bn.dists_cm.size();
        bn.ln_n.assign(nE_s * nnc * nnd, 0.0);         // the anchor row stays ln N = 0
        bn.frac_sigma.assign(bn.ln_n.size(), 0.002);   // anchor sigma, as the front table's
        // One constant gate, the anchor distance, as the front table's.
        bn.break_cos_thetas = {bn.cos_thetas.front(), bn.cos_thetas.back()};
        bn.break_d_cm.assign(nE_s * 2, bn.dists_cm.back());
        NearFieldModel tn = bn;                        // the total's twin, on the same lattice

        // Node positions and quadratures do not depend on energy.
        std::vector<Eigen::Vector3d> node_pos(nnc * nnd, Eigen::Vector3d::Zero());
        std::vector<ApertureQuadrature> node_q(nnc * nnd);
        for (size_t ic = 0; ic < nnc; ++ic) {
            for (size_t id = 0; id + 1 < nnd; ++id) {
                const Eigen::Vector3d u = source_position(1.0, bn.cos_thetas[ic]);
                node_pos[ic * nnd + id] = body.position_at_clearance(u, bn.dists_cm[id] - a);
                node_q[ic * nnd + id] = resp->make_quadrature(node_pos[ic * nnd + id]);
            }
        }

        std::vector<bool> fep_ok(bn.ln_n.size(), false), tot_ok(bn.ln_n.size(), false);
        std::vector<double> mc_tot(bn.ln_n.size(), 0.0), mc_tot_sig(bn.ln_n.size(), 0.0);
        for (size_t ie = 0; ie < nE_s; ++ie) {
            const double E = shape_E[ie];
            for (size_t ic = 0; ic < nnc; ++ic) {
                for (size_t id = 0; id + 1 < nnd; ++id) {
                    // The node id is the lattice index, so a node skipped below moves no seed.
                    const uint32_t node_id = static_cast<uint32_t>((ie * nnc + ic) * (nnd - 1) + id);
                    const size_t idx = bn.index(ie, ic, id);
                    const Eigen::Vector3d& src = node_pos[ic * nnd + id];
                    const ApertureQuadrature& q = node_q[ic * nnd + id];
                    // Where the direct path is all but blocked the evaluator refuses whatever the
                    //  table says (the shadow gate), and these nodes would run to the CPU cap: no MC,
                    //  held below.
                    if ((q.omega_frac_active > 0.0)
                        && (resp->kernel_transmitted(E, q) / q.omega_frac_active
                            < model_sigma::shadow_refuse_s)) {
                        run.last = NodeStat{};
                        run.last.stage = kBackNearStage;
                        run.last.energy_keV = E;
                        run.tick("Side & back near field");
                        continue;
                    }
                    const EfficiencyResult r = run.run_node(E, src, kBackNearStage, node_id);
                    const double K = resp->kernel_K(E, q, MuChoice::Total);
                    const double fep = r.full_energy_peak_efficiency;
                    if ((fep > 0.0) && (K > 0.0) && (r.fep_uncertainty / fep < kMaxBackNodeRelSigma)) {
                        bool clamped = false;
                        bn.ln_n[idx] = std::log(fep / K)
                                       - resp->eta_fep.eval_ln(E, bn.cos_thetas[ic], 0.0, clamped);
                        bn.frac_sigma[idx] = r.fep_uncertainty / fep;
                        fep_ok[idx] = true;
                    }
                    mc_tot[idx] = r.total_efficiency;
                    mc_tot_sig[idx] = r.total_uncertainty;
                    run.tick("Side & back near field");
                }
            }
        }

        // A node not measured - skipped above, no full-energy counts, or > 50% uncertain - takes the
        //  nearest measured clearance at its energy and angle (the closer one on a tie), else no
        //  correction; with a 100% sigma.  Not another angle's value: when a whole column is
        //  shadowed that would carry beside-the-detector physics behind it, and a step at the
        //  assumed body's back face, where a source inside the body has no correction.
        const auto hold_unmeasured = [nE_s, nnc, nnd](NearFieldModel& m, const std::vector<bool>& ok) {
            for (size_t ie = 0; ie < nE_s; ++ie) {
                for (size_t ic = 0; ic < nnc; ++ic) {
                    for (size_t id = 0; id + 1 < nnd; ++id) {
                        const size_t idx = m.index(ie, ic, id);
                        if (ok[idx])
                            continue;
                        size_t from = idx;
                        for (size_t k = 1; (from == idx) && (k + 1 < nnd); ++k) {
                            if ((id >= k) && ok[m.index(ie, ic, id - k)])
                                from = m.index(ie, ic, id - k);
                            else if ((id + k + 1 < nnd) && ok[m.index(ie, ic, id + k)])
                                from = m.index(ie, ic, id + k);
                        }
                        m.ln_n[idx] = (from == idx) ? 0.0 : m.ln_n[from];
                        m.frac_sigma[idx] = 1.0;
                    }
                }
            }
        };
        hold_unmeasured(bn, fep_ok);
        bn.finalize();

        // The total's twin: ln(MC total / what would otherwise be served - eps_total_at with no back
        //  table yet), from the same histories.
        if (resp->tot_eff.characterized()) {
            for (size_t ic = 0; ic < nnc; ++ic) {
                for (size_t id = 0; id + 1 < nnd; ++id) {
                    for (size_t ie = 0; ie < nE_s; ++ie) {
                        const size_t idx = tn.index(ie, ic, id);
                        const double mc = mc_tot[idx];
                        if (!(mc > 0.0) || !(mc_tot_sig[idx] / mc < kMaxBackNodeRelSigma))
                            continue;
                        const double far = resp->eps_total_at(shape_E[ie], node_pos[ic * nnd + id],
                                                              node_q[ic * nnd + id]).value;
                        if (!(far > 0.0))
                            continue;
                        tn.ln_n[idx] = std::log(mc / far);
                        tn.frac_sigma[idx] = mc_tot_sig[idx] / mc;
                        tot_ok[idx] = true;
                    }
                }
            }
            hold_unmeasured(tn, tot_ok);
            tn.finalize();
            resp->tot_eff.back_near_field = std::move(tn);
        }
        resp->back_near_field = std::move(bn);
    }//if( side & back near field )

    // Last, so the e_nodes indexing and evaluations above - the side & back columns included - see
    //  only measured rows, and a held end row is an exact copy of every column, back ones too.
    hold_eta_table_ends(resp->eta_fep, scan_e_lo, scan_e_hi, kHeldFracSigma);
    if (resp->tot_eff.tier == TotEffTier::EtaTotTable)
        hold_eta_table_ends(resp->tot_eff.eta_tot, scan_e_lo, scan_e_hi, kHeldFracSigma);

    apply_measured_floors(*resp, gd);
    resp->finalize();
    if (opts.progress) opts.progress(1.0, "Done");
    return resp;
}

// ---------------------------------------------------------------------------

namespace {

/// The grounding fit's knots (ln keV) for points at the ln-energies `ln_es` (any order).
std::vector<double> grounding_knots(std::vector<double> ln_es, bool curve_derived) {
    // Knot selection.  The right number of hats depends on whether the points
    // carry statistical scatter, so the two regimes are handled separately:
    //
    //  - `curve_derived` points are deterministic samples of an already-fitted
    //    curve (e.g. a vendor characterization) with no scatter to smooth, so
    //    one knot per distinct energy interpolates them exactly.  Anything
    //    coarser discards real curve structure: measured on two HPGe vendor
    //    characterizations, a 4-hat fit left 2.0-2.2% residual where exact
    //    interpolation leaves none, and leave-one-out (which sees only genuine
    //    between-node predictive error) improved from 1.3-1.4% to 0.5-0.7% --
    //    i.e. the coarse fit was discarding signal, not suppressing noise.
    //
    //  - raw measured points DO carry scatter, and there more hats hurt: with
    //    5% scatter, leave-one-out against the noiseless truth favours ~6 hats
    //    over a saturated fit (2.7% vs 3.2% rms).  So cap at 6, and spread the
    //    knots evenly in ln-E over the measured range, each moved onto the
    //    nearest measured energy (so every knot is supported, and clustered
    //    energies leave no knot without data).  Not at quantiles of the points:
    //    one source with many lines then pulls most knots into its own range.
    //    On a real HPGe calibration (JRC point sources, 31-1769 keV) Eu-152's
    //    ~65 of ~90 points left a single 35-245 keV interval, which had to
    //    straddle the model's low-energy shape error; the grounded response
    //    missed 245-303 keV lines by 3-6%, and synthetic truths with
    //    low-energy structure were recovered to 4.5-5% rms against 2.3-3%
    //    with log-spaced knots (no loss on flat or linear truths).
    //
    // Sorted point ln-energies; knots are chosen from these, so every knot is
    // supported by data by construction.
    std::sort(ln_es.begin(), ln_es.end());

    // Distinct energies, merging any within ~1% of each other (a hat pair that
    // close is not separately determined).
    std::vector<double> ln_distinct = ln_es;
    ln_distinct.erase(std::unique(ln_distinct.begin(), ln_distinct.end(),
                                  [](double x, double y) { return y - x < 0.01; }),
                      ln_distinct.end());

    std::vector<double> knots;
    if (curve_derived) {
        knots = ln_distinct;
    } else {
        // <=6 hats, and enough points to keep ~2 per interval: n_knots-1
        // intervals need 2*(n_knots-1) points, i.e. n_knots <= N/2 + 1.  Always
        // allow the 2 needed to express a slope, since a linear ln-k trend is
        // the dominant real structure and a constant would miss it entirely.
        const int n_support = std::max(2, static_cast<int>(ln_es.size()) / 2 + 1);
        const int n_knots = std::max(1, std::min({6, static_cast<int>(ln_distinct.size()),
                                                  n_support}));
        if (n_knots == 1) {
            knots.push_back(ln_es.front());
        } else {
            // Evenly spaced targets in ln-E, each moved to the nearest distinct
            // measured energy (the lower one on a tie).
            const double lo = ln_es.front(), hi = ln_es.back();
            for (int i = 0; i < n_knots; ++i) {
                const double target = lo + (hi - lo) * double(i) / double(n_knots - 1);
                double nearest = ln_distinct.front();
                for (const double x : ln_distinct)
                    if (std::fabs(x - target) < std::fabs(nearest - target)) nearest = x;
                knots.push_back(nearest);
            }
            // Targets in a sparse stretch can land on the same energy; a repeated
            // knot would make the basis singular.
            knots.erase(std::unique(knots.begin(), knots.end(),
                                    [](double x, double y) { return y - x < 0.01; }),
                        knots.end());

            // Make up any knots so lost: split the widest interval that has a
            // measured energy inside it, at the energy nearest its middle.
            while (static_cast<int>(knots.size()) < n_knots) {
                double best_width = -1.0, best_x = 0.0;
                for (size_t i = 0; i + 1 < knots.size(); ++i) {
                    const double a = knots[i], b = knots[i + 1], mid = 0.5 * (a + b);
                    bool found = false;
                    double x_mid = 0.0;
                    for (const double x : ln_distinct) {
                        if (x < a + 0.01 || x > b - 0.01) continue;
                        if (!found || std::fabs(x - mid) < std::fabs(x_mid - mid)) x_mid = x;
                        found = true;
                    }
                    if (found && (b - a > best_width)) {
                        best_width = b - a;
                        best_x = x_mid;
                    }
                }
                if (best_width < 0.0) break;
                knots.insert(std::upper_bound(knots.begin(), knots.end(), best_x), best_x);
            }
        }
    }
    return knots;
}

/// GLS of ln(measured/model) on the hat basis at `knots`, over the points `idx` of `pts`, with
/// `tau`^2 added to each point's variance (see GroundingOptions).  `source_ids` (parallel to `pts`;
/// negative for none) groups the points whose certificate uncertainty is shared.
struct GroundingGls {
    double tau = 0.0;
    Eigen::VectorXd c;      ///< ln k at the knots
    Eigen::MatrixXd C;      ///< their covariance
    double reml_nll = 0.0;  ///< restricted negative log-likelihood of tau, up to a constant
};

GroundingGls grounding_gls(const std::vector<GroundingPoint>& pts, const std::vector<int>& source_ids,
                           const std::vector<size_t>& idx, const std::vector<double>& knots, double tau) {
    const size_t n = idx.size();
    const int n_knots = static_cast<int>(knots.size());
    Eigen::MatrixXd X(n, n_knots);
    Eigen::VectorXd y(n);
    Eigen::MatrixXd V = Eigen::MatrixXd::Zero(n, n);
    for (size_t i = 0; i < n; ++i) {
        const GroundingPoint& p = pts[idx[i]];
        const std::vector<double> B = hat_basis(std::log(p.energy_keV), knots);
        for (int j = 0; j < n_knots; ++j) X(i, j) = B[j];
        y(i) = std::log(p.measured_eff / p.model_eff);
        V(i, i) = p.frac_stat_sigma * p.frac_stat_sigma + 1e-8 + tau * tau;
    }
    // Per-source certificate blocks: fully correlated within a source.
    for (size_t i = 0; i < n; ++i) {
        const int src = source_ids[idx[i]];
        if (src < 0) continue;
        for (size_t j = 0; j < n; ++j)
            if (source_ids[idx[j]] == src)
                V(i, j) += pts[idx[i]].frac_cert_sigma * pts[idx[j]].frac_cert_sigma;
    }

    // Solves against the Cholesky factor rather than forming V^-1: it runs for every trial tau
    const Eigen::LLT<Eigen::MatrixXd> v_llt(V);
    const Eigen::MatrixXd ViX = v_llt.solve(X);
    const Eigen::VectorXd Viy = v_llt.solve(y);
    const Eigen::MatrixXd A = X.transpose() * ViX;
    const Eigen::VectorXd b = X.transpose() * Viy;
    const Eigen::LDLT<Eigen::MatrixXd> a_ldlt(A);

    GroundingGls answer;
    answer.tau = tau;
    answer.C = a_ldlt.solve(Eigen::MatrixXd::Identity(n_knots, n_knots));
    answer.c = answer.C * b;

    double log_det_v = 0.0, log_det_a = 0.0;
    for (size_t i = 0; i < n; ++i)
        log_det_v += 2.0 * std::log(v_llt.matrixL()(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i)));
    for (int i = 0; i < n_knots; ++i) log_det_a += std::log(std::max(a_ldlt.vectorD()(i), 1e-300));
    const double chi2 = y.dot(Viy) - answer.c.dot(b);  // r' V^-1 r, as A c = b
    answer.reml_nll = 0.5 * (log_det_v + log_det_a + chi2);
    return answer;
}

/// The REML estimate of tau within [lo, hi], with the fit at it: a log-spaced scan (the objective
/// need not be unimodal), then golden-section refinement within the best scan point's neighbours.
GroundingGls reml_tau(const std::vector<GroundingPoint>& pts, const std::vector<int>& source_ids,
                      const std::vector<size_t>& idx, const std::vector<double>& knots, double lo,
                      double hi) {
    const auto at = [&](double t) { return grounding_gls(pts, source_ids, idx, knots, t); };
    GroundingGls best = at(lo);
    if (!(hi > lo)) return best;

    const double a = std::min(std::max(lo, 1e-4), hi);  // a log scale needs a positive start
    std::vector<double> grid;
    if (lo < a) grid.push_back(lo);
    const int n_steps = 24;
    for (int i = 0; i <= n_steps; ++i) grid.push_back(a * std::pow(hi / a, double(i) / n_steps));

    size_t best_index = 0;
    for (size_t i = 1; i < grid.size(); ++i) {
        GroundingGls trial = at(grid[i]);
        if (trial.reml_nll < best.reml_nll) { best = std::move(trial); best_index = i; }
    }

    // The bracket is two scan steps; 15 golden steps leave 1e-3 of it
    double l = grid[best_index > 0 ? best_index - 1 : 0];
    double u = grid[std::min(best_index + 1, grid.size() - 1)];
    const double g = 0.5 * (std::sqrt(5.0) - 1.0);
    double x1 = u - g * (u - l), x2 = l + g * (u - l);
    GroundingGls f1 = at(x1), f2 = at(x2);
    for (int it = 0; it < 15; ++it) {
        if (f1.reml_nll < f2.reml_nll) { u = x2; x2 = x1; f2 = std::move(f1); x1 = u - g * (u - l); f1 = at(x1); }
        else { l = x1; x1 = x2; f1 = std::move(f2); x2 = l + g * (u - l); f2 = at(x2); }
    }
    for (GroundingGls* f : {&f1, &f2})
        if (f->reml_nll < best.reml_nll) best = std::move(*f);
    return best;
}

}  // namespace

void ResponseGenerator::ground_to_points(DetectorResponse& resp,
                                         std::vector<GroundingPoint> points,
                                         bool curve_derived,
                                         const GroundingOptions& options) {
    if (points.empty())
        throw std::runtime_error("ground_to_points: no points");

    // Model efficiencies with any existing grounding REMOVED (k is a ratio
    // to the ungrounded model).
    resp.grounding = GroundingBlock();
    for (GroundingPoint& p : points) {
        p.scatter_outlier = false;
        if (p.model_eff > 0.0) continue;
        const double theta = std::acos(std::min(std::max(p.cos_theta, -1.0), 1.0));
        const EffResult r = resp.eps_fep(p.energy_keV, theta,
                                         p.phi_deg * kPi / 180.0, p.distance_cm);
        p.model_eff = r.value;
    }
    for (const GroundingPoint& p : points)
        if (p.model_eff <= 0.0 || p.measured_eff <= 0.0)
            throw std::runtime_error("ground_to_points: non-positive efficiency");

    const size_t n = points.size();
    std::vector<double> ln_es;
    for (const GroundingPoint& p : points) ln_es.push_back(std::log(p.energy_keV));
    const std::vector<double> knots = grounding_knots(ln_es, curve_derived);
    const int n_knots = static_cast<int>(knots.size());

    // Points sharing a certificate, by number (compared for every trial tau)
    std::vector<int> source_ids(n, -1);
    {
        std::map<std::string, int> ids;
        for (size_t i = 0; i < n; ++i)
            if (!points[i].source_key.empty())
                source_ids[i] = ids.emplace(points[i].source_key, static_cast<int>(ids.size())).first->second;
    }

    // The points' extra scatter (GroundingOptions).  Estimated by REML over the points within
    // outlier_z of the fit - starting from all of them, and repeated until that set settles - but
    // never from fewer than half of them, nor from too few to leave two degrees of freedom.
    double tau = 0.0;
    std::vector<char> counted(n, 1), tau_from(n, 1);  // tau_from: the points the tau used is of
    if (!curve_derived) {
        const double lo = std::max(0.0, options.min_line_frac_sigma);
        const double hi = std::max(lo, options.max_line_frac_sigma);
        tau = lo;
        for (int iter = 0; options.estimate_line_scatter && iter < 10; ++iter) {
            std::vector<size_t> idx;
            std::vector<double> ln_sub;
            for (size_t i = 0; i < n; ++i)
                if (counted[i]) { idx.push_back(i); ln_sub.push_back(ln_es[i]); }
            const std::vector<double> sub_knots = grounding_knots(ln_sub, false);
            if (idx.size() < sub_knots.size() + 2) break;

            const GroundingGls sub = reml_tau(points, source_ids, idx, sub_knots, lo, hi);
            tau = sub.tau;
            tau_from = counted;

            std::vector<char> within(n, 0);
            size_t n_within = 0;
            for (size_t i = 0; i < n; ++i) {
                const GroundingPoint& p = points[i];
                const std::vector<double> B = hat_basis(ln_es[i], sub_knots);
                double fitted = 0.0;
                for (size_t j = 0; j < B.size(); ++j) fitted += B[j] * sub.c(static_cast<Eigen::Index>(j));
                const double cert = p.source_key.empty() ? 0.0 : p.frac_cert_sigma;
                const double var = p.frac_stat_sigma * p.frac_stat_sigma + 1e-8 + cert * cert + tau * tau;
                within[i] = (std::fabs(std::log(p.measured_eff / p.model_eff) - fitted)
                             <= options.outlier_z * std::sqrt(var));
                n_within += within[i];
            }
            if ((2 * n_within < n) || (within == counted)) break;
            counted = within;
        }
        if (options.estimate_line_scatter)
            for (size_t i = 0; i < n; ++i) points[i].scatter_outlier = !tau_from[i];
    }

    std::vector<size_t> all(n);
    for (size_t i = 0; i < n; ++i) all[i] = i;
    const GroundingGls fit = grounding_gls(points, source_ids, all, knots, tau);

    GroundingBlock& g = resp.grounding;
    g.curve_derived = curve_derived;
    g.line_frac_sigma = tau;
    g.points = std::move(points);
    g.knot_ln_energies = knots;
    g.ln_k.assign(fit.c.data(), fit.c.data() + n_knots);
    // A response that carries `model_transfer` already applies the off-axis/near envelope on every
    // query, unconditionally.  The grounding block's own transfer would be a SECOND copy of the
    // same envelope -- and since frac_covariance carries both as correlated common modes, a doubled
    // one.  Same rule as set_anchor_covariance (io/EfficiencyTransfer.cpp); reachable whenever a
    // quick-MC or EFFTRAN response is grounded to measured points.
    if (resp.model_transfer) {
        g.transfer.far_onaxis = 0.0;
        g.transfer.offaxis_mid = 0.0;
        g.transfer.offaxis_low_e = 0.0;
        g.transfer.near_contact = 0.0;
    }
    g.cov.resize(static_cast<size_t>(n_knots) * n_knots);
    for (int i = 0; i < n_knots; ++i)
        for (int j = 0; j < n_knots; ++j)
            g.cov[static_cast<size_t>(i) * n_knots + j] = fit.C(i, j);
}

// ---------------------------------------------------------------------------

std::vector<ProbePoint> ResponseGenerator::probe_bank(
    const GeometryDescriptor& gd, const GenerationOptions& opts, int n_points,
    int start_index, double d_min_cm, double d_max_cm) {
    // This bank rolls its own log-spaced energies rather than going through
    // backbone_scan_energies, so it needs the range check in its own right.
    require_valid_energy_range(opts);
    Runner run(gd, opts);
    run.nodes_total = n_points;
    const bool box = gd.shape == DetectorShape::Box;
    const double phi_span =
        box ? ((gd.dimensions_cm.size() > 1 &&
                std::fabs(gd.dimensions_cm[0] - gd.dimensions_cm[1]) < 1e-9)
                   ? 45.0 : 90.0)
            : 0.0;
    const std::vector<double> edges =
        crystal_edges(gd, opts.e_min_keV, opts.e_max_keV);

    std::vector<ProbePoint> bank;
    bank.reserve(static_cast<size_t>(n_points));
    for (int p0 = 0; p0 < n_points; ++p0) {
        const int p = p0 + start_index;
        const double uE = halton(static_cast<uint64_t>(p), 2);
        const double ud = halton(static_cast<uint64_t>(p), 3);
        const double uc = halton(static_cast<uint64_t>(p), 5);
        const double up = halton(static_cast<uint64_t>(p), 7);

        double E = opts.e_min_keV *
                   std::pow(opts.e_max_keV / opts.e_min_keV, uE);
        if (p % 10 == 9 && !edges.empty()) {
            const double edge = edges[static_cast<size_t>(p / 10) % edges.size()];
            const double off = ((p / 10) % 2 == 0) ? -3.0 : 3.0;
            E = std::max(opts.e_min_keV, edge + off);
        }
        const double d = d_min_cm * std::pow(d_max_cm / d_min_cm, ud);
        const double ct = opts.cos_theta_min + (1.0 - opts.cos_theta_min) * uc;
        const double phi_deg = box ? phi_span * up : 0.0;
        const Eigen::Vector3d src = source_position(d, ct, phi_deg * kPi / 180.0);

        ProbePoint row;
        row.energy_keV = E;
        row.d_cm = d;
        row.cos_theta = ct;
        row.phi_deg = phi_deg;
        row.seed = node_seed(opts.base_seed, /*stage=*/9,
                             static_cast<uint32_t>(p));
        EfficiencyCalculator calc;
        run.configure(calc);
        calc.set_point_source(src);
        SimulationConfig cfg;
        cfg.energy_keV = E;
        // Probe/validation banks always run at the uniform scalar precision --
        // never the generation graded map (they measure, not build).
        apply_node_budget(cfg, opts, opts.node_fep_precision);
        cfg.seed = row.seed;
        const EfficiencyResult r = calc.compute(cfg);
        row.eps_fep = r.full_energy_peak_efficiency;
        row.fep_unc = r.fep_uncertainty;
        row.eps_tot = r.total_efficiency;
        row.tot_unc = r.total_uncertainty;
        bank.push_back(row);
        // Optional cost accounting (e.g. the certificate probe MC cost). Stage 9
        // marks probe-bank nodes; only active when the caller supplies stats_out.
        if (opts.stats_out) {
            NodeStat ns;
            ns.stage = 9;
            ns.energy_keV = E;
            ns.d_cm = d;
            ns.cos_theta = ct;
            ns.events = r.num_events_simulated;
            ns.cpu_s = r.cpu_time_seconds;
            ns.wall_s = r.wall_time_seconds;
            ns.stop = static_cast<uint8_t>(r.stop_reason);
            ns.fep_rel_prec = (r.full_energy_peak_efficiency > 0.0)
                ? r.fep_uncertainty / r.full_energy_peak_efficiency : 0.0;
            ns.tot_rel_prec = (r.total_efficiency > 0.0)
                ? r.total_uncertainty / r.total_efficiency : 0.0;
            opts.stats_out->add(ns);
        }
        run.tick("Probe bank");
    }
    return bank;
}

std::vector<ResponseGenerator::StructuredProbe>
ResponseGenerator::plan_structured_probes(
    const GeometryDescriptor& gd, const GenerationOptions& opts,
    const DetectorResponse& resp, ProbeFamilyMask families, int n_per_family,
    int start_index, double d_min_cm, double d_max_cm) {
    // As probe_bank: the Random family builds its own log-spaced energies.
    require_valid_energy_range(opts);
    std::vector<StructuredProbe> out;
    if (n_per_family <= 0) return out;

    const bool box = gd.shape == DetectorShape::Box;
    const double phi_span =
        box ? ((gd.dimensions_cm.size() > 1 &&
                std::fabs(gd.dimensions_cm[0] - gd.dimensions_cm[1]) < 1e-9)
                   ? 45.0 : 90.0)
            : 0.0;
    const double phi_mid = box ? 0.5 * phi_span : 0.0;

    const double a = gd.transverse_half_extent();
    const double d_far = std::max(opts.far_distance_a * a, 10.0);
    const double d_near06 = std::max(0.6 * a, std::max(d_min_cm, 0.5));

    const std::vector<double>& En = resp.eta_fep.energies_keV;
    const std::vector<double>& Cn = resp.eta_fep.cos_thetas;
    const std::vector<double>& edges = resp.eta_fep.edges_keV;

    // EnergyGap probes run at NODE precision so a failing probe's MC is directly
    // reusable as the inserted backbone node; the rest measure at the scalar.
    const double eg_prec = std::min(opts.node_fep_precision, 0.003);
    const double st_prec = opts.node_fep_precision;

    // Shape (angular-scan carrier) energies: the near-field table's E-axis when
    // present, else a few backbone samples (far-field profile has no near table).
    std::vector<double> shapeE = resp.near_field.energies_keV;
    if (shapeE.empty() && !En.empty()) {
        const int ns = std::min<int>(5, static_cast<int>(En.size()));
        for (int i = 0; i < ns; ++i)
            shapeE.push_back(En[static_cast<size_t>(
                (En.size() - 1) * i / std::max(1, ns - 1))]);
        std::sort(shapeE.begin(), shapeE.end());
        shapeE.erase(std::unique(shapeE.begin(), shapeE.end()), shapeE.end());
    }

    auto want = [&](ProbeFamily f) {
        return (families & probe_family_bit(f)) != 0;
    };
    struct Gap { double v, w; int kind; };  // value, gap-width, kind
    auto widest = [](std::vector<Gap>& g) {
        std::sort(g.begin(), g.end(),
                  [](const Gap& a, const Gap& b) { return a.w > b.w; });
    };

    // ---- EnergyGap: geom-mean midpoints of adjacent backbone nodes (in-segment)
    if (want(ProbeFamily::EnergyGap) && En.size() >= 2) {
        std::vector<Gap> g;
        for (size_t i = 0; i + 1 < En.size(); ++i) {
            if (!edges.empty() &&
                segment_of(En[i], edges) != segment_of(En[i + 1], edges))
                continue;
            g.push_back({std::sqrt(En[i] * En[i + 1]),
                         std::log(En[i + 1] / En[i]), 0});
        }
        widest(g);
        const int n = std::min<int>(n_per_family, static_cast<int>(g.size()));
        for (int i = 0; i < n; ++i)
            out.push_back({g[i].v, d_far, 1.0, 0.0, ProbeFamily::EnergyGap,
                           eg_prec});
    }

    // ---- CtGap: cos-theta midpoints at shape-E node energies, far field
    if (want(ProbeFamily::CtGap) && Cn.size() >= 2 && !shapeE.empty()) {
        std::vector<Gap> g;
        for (size_t i = 0; i + 1 < Cn.size(); ++i)
            g.push_back({0.5 * (Cn[i] + Cn[i + 1]), Cn[i + 1] - Cn[i], 0});
        widest(g);
        const int n = std::min<int>(n_per_family, static_cast<int>(g.size()));
        for (int i = 0; i < n; ++i)
            out.push_back({shapeE[static_cast<size_t>(i) % shapeE.size()], d_far,
                           g[i].v, phi_mid, ProbeFamily::CtGap, st_prec});
    }

    // ---- ShapeEGap: energies between adjacent shape rows, mid-ct, far + d~0.6a
    if (want(ProbeFamily::ShapeEGap) && shapeE.size() >= 2) {
        std::vector<Gap> g;
        for (size_t i = 0; i + 1 < shapeE.size(); ++i) {
            if (!edges.empty() &&
                segment_of(shapeE[i], edges) != segment_of(shapeE[i + 1], edges))
                continue;
            g.push_back({std::sqrt(shapeE[i] * shapeE[i + 1]),
                         std::log(shapeE[i + 1] / shapeE[i]), 0});
        }
        widest(g);
        int pushed = 0;
        for (size_t i = 0; i < g.size() && pushed < n_per_family; ++i) {
            for (const double d : {d_far, d_near06}) {
                if (pushed >= n_per_family) break;
                out.push_back({g[i].v, d, 0.4, phi_mid, ProbeFamily::ShapeEGap,
                               st_prec});
                ++pushed;
            }
        }
    }

    // ---- NearCell: near-field d-gap / ct-gap midpoints (other axes at a node)
    if (want(ProbeFamily::NearCell) && !resp.near_field.empty()) {
        const NearFieldModel& nf = resp.near_field;
        const std::vector<double>& D = nf.dists_cm;
        const std::vector<double>& NC = nf.cos_thetas;
        const std::vector<double>& NE = nf.energies_keV;
        const double ct_rep = NC.empty() ? 1.0 : NC[NC.size() / 2];
        const double E_rep = NE.empty()
            ? (En.empty() ? 662.0 : En[En.size() / 2]) : NE[NE.size() / 2];
        const double d_rep = D.empty() ? d_near06 : D[D.size() / 2];
        std::vector<Gap> g;
        for (size_t i = 0; i + 1 < D.size(); ++i)  // kind 0 = d-gap
            g.push_back({std::sqrt(D[i] * D[i + 1]),
                         std::log(D[i + 1] / std::max(D[i], 1e-9)), 0});
        for (size_t i = 0; i + 1 < NC.size(); ++i)  // kind 1 = ct-gap
            g.push_back({0.5 * (NC[i] + NC[i + 1]), NC[i + 1] - NC[i], 1});
        widest(g);
        const int n = std::min<int>(n_per_family, static_cast<int>(g.size()));
        for (int i = 0; i < n; ++i) {
            if (g[i].kind == 0)
                out.push_back({E_rep, g[i].v, ct_rep, phi_mid,
                               ProbeFamily::NearCell, st_prec});
            else
                out.push_back({E_rep, d_rep, g[i].v, phi_mid,
                               ProbeFamily::NearCell, st_prec});
        }
    }

    // ---- Random: Halton canaries (mirrors probe_bank's sampler)
    if (want(ProbeFamily::Random)) {
        const std::vector<double> pedges =
            crystal_edges(gd, opts.e_min_keV, opts.e_max_keV);
        for (int i = 0; i < n_per_family; ++i) {
            const int pi = start_index + i;
            const double uE = halton(static_cast<uint64_t>(pi), 2);
            const double ud = halton(static_cast<uint64_t>(pi), 3);
            const double uc = halton(static_cast<uint64_t>(pi), 5);
            const double up = halton(static_cast<uint64_t>(pi), 7);
            double E = opts.e_min_keV *
                       std::pow(opts.e_max_keV / opts.e_min_keV, uE);
            if (pi % 10 == 9 && !pedges.empty()) {
                const double edge =
                    pedges[static_cast<size_t>(pi / 10) % pedges.size()];
                const double off = ((pi / 10) % 2 == 0) ? -3.0 : 3.0;
                E = std::max(opts.e_min_keV, edge + off);
            }
            const double d = d_min_cm * std::pow(d_max_cm / d_min_cm, ud);
            const double ct = opts.cos_theta_min + (1.0 - opts.cos_theta_min) * uc;
            const double phi = box ? phi_span * up : 0.0;
            out.push_back({E, d, ct, phi, ProbeFamily::Random, st_prec});
        }
    }
    return out;
}

std::vector<ProbePoint> ResponseGenerator::structured_probe_bank(
    const GeometryDescriptor& gd, const GenerationOptions& opts,
    const DetectorResponse& resp, ProbeFamilyMask families, int n_per_family,
    int start_index, double d_min_cm, double d_max_cm) {
    const std::vector<StructuredProbe> plan = plan_structured_probes(
        gd, opts, resp, families, n_per_family, start_index, d_min_cm, d_max_cm);
    Runner run(gd, opts);
    run.nodes_total = std::max<size_t>(1, plan.size());
    std::vector<ProbePoint> bank;
    bank.reserve(plan.size());
    for (size_t i = 0; i < plan.size(); ++i) {
        const StructuredProbe& sp = plan[i];
        // Deterministic seed: stage 10 (probe bank), node = start_index + i so
        // distinct start_index per iteration gives a disjoint, reproducible set.
        const uint64_t seed = node_seed(opts.base_seed, /*stage=*/10,
                                        static_cast<uint32_t>(start_index +
                                                              static_cast<int>(i)));
        bank.push_back(run_probe_point(run, opts, sp.energy_keV, sp.d_cm,
                                       sp.cos_theta, sp.phi_deg, sp.node_precision,
                                       seed, static_cast<uint8_t>(sp.family),
                                       /*stats stage=*/10));
        run.tick("Structured probes");
    }
    return bank;
}

std::vector<ProbePoint> ResponseGenerator::adversarial_probe_bank(
    const GeometryDescriptor& gd, const GenerationOptions& opts,
    const DetectorResponse& resp, int n_points, int start_index,
    double d_min_cm, double d_max_cm) {
    // Thin wrapper: the EnergyGap/CtGap/NearCell families reproduce the
    // interpolation-gap stresses this used to place by hand. Truncate to
    // n_points total (planner emits up to n_points per family).
    const ProbeFamilyMask fam = probe_family_bit(ProbeFamily::EnergyGap) |
                                probe_family_bit(ProbeFamily::CtGap) |
                                probe_family_bit(ProbeFamily::NearCell);
    std::vector<ProbePoint> bank = structured_probe_bank(
        gd, opts, resp, fam, n_points, start_index, d_min_cm, d_max_cm);
    if (static_cast<int>(bank.size()) > n_points)
        bank.resize(static_cast<size_t>(n_points));
    return bank;
}

void ResponseGenerator::certify(DetectorResponse& resp,
                                const GeometryDescriptor& gd,
                                const GenerationOptions& opts, int n_probes,
                                int seed_offset, ProbeFamilyMask cert_families,
                                double probe_precision) {
    // Fresh quasi-random probe bank at a fixed UNIFORM precision, Halton offset
    // seed_offset (7000 -- disjoint from generation's 5000 and never
    // parity-split). Uniform so the certificate MC never inherits the graded
    // generation map.
    //
    // The default stays 0.005 so every historical caller is bit-identical, but
    // it is a floor on what a certificate can resolve: scored against a model
    // whose error is 0.2%, a 0.5%-precision bank reports its own noise. Pass
    // `probe_precision` when certifying something finer than about 0.5%.
    GenerationOptions probe_opts = opts;
    probe_opts.node_precision = nullptr;
    probe_opts.precision_profile = PrecisionProfile::Uniform;
    probe_opts.node_fep_precision = (probe_precision > 0.0) ? probe_precision : 0.005;
    probe_opts.progress = nullptr;
    probe_opts.cancel = nullptr;
    GenerationStats stats;
    probe_opts.stats_out = &stats;

    std::vector<ProbePoint> bank =
        probe_bank(gd, probe_opts, n_probes, seed_offset);

    // D-b: append the structured families so the certificate's p95/max reflect
    // the worst-case interpolation gaps a random bank under-samples. Each row
    // carries its ProbeFamily tag. 0 (D-a default) keeps this random-only.
    const ProbeFamilyMask sfam = cert_families & kAllStructuredFamilies;
    if (sfam) {
        const std::vector<ProbePoint> sbank = structured_probe_bank(
            gd, probe_opts, resp, sfam, /*n_per_family=*/8, seed_offset);
        bank.insert(bank.end(), sbank.begin(), sbank.end());
    }

    AccuracyCertificate cert;
    cert.probe_seed_base = probe_opts.base_seed;
    cert.iterations = 0;               // caller (closed loop) overrides
    cert.cpu_seconds = stats.total_cpu_s;
    // `converged` is set AFTER scoring, below: it honestly means the certificate
    // met the accuracy gate (fep_p95 <= cert_tol), NOT merely that the probe
    // pass ran. The closed loop further ANDs its own no-actionable-failures
    // condition. A response that certifies above the gate reports converged =
    // false with its true p95 (never a misleading pass).

    // The probes are Monte Carlo of the one element the descriptor describes; the response answers
    //  for the whole detector (DetectorResponse::efficiency_scale), so that is the truth to score.
    const double scale = resp.efficiency_scale;

    std::vector<double> fep_errs, tot_errs;
    for (const ProbePoint& pp_element : bank) {
        ProbePoint pp = pp_element;
        pp.eps_fep *= scale;
        pp.fep_unc *= scale;
        pp.eps_tot *= scale;
        pp.tot_unc *= scale;

        const Eigen::Vector3d src =
            source_position(pp.d_cm, pp.cos_theta, pp.phi_deg * kPi / 180.0);
        const EffResult m = resp.eps_fep_at(pp.energy_keV, src);

        AccuracyCertificate::Row row;
        row.E_keV = pp.energy_keV;
        row.d_cm = pp.d_cm;
        row.cos_theta = pp.cos_theta;
        row.phi_deg = pp.phi_deg;
        row.mc = pp.eps_fep;
        row.mc_sig = pp.fep_unc;
        row.model = m.value;
        row.model_sig = m.sigma;
        row.tag = pp.tag;              // ProbeFamily (0 random; D-b structured)

        // Score only converged probes (mc_sig/mc <= 5%); a noisy MC truth is
        // not a verdict on the model.
        double fep_err = 0.0;
        const bool fep_ok =
            pp.eps_fep > 0.0 && pp.fep_unc / pp.eps_fep <= 0.05;
        if (fep_ok) {
            fep_err = std::fabs(m.value / pp.eps_fep - 1.0);
            fep_errs.push_back(fep_err);
        }
        // Noise-aware pass: within tol OR within 2 sigma of the combined
        // MC + model noise.
        const double noise = 2.0 * std::sqrt(pp.fep_unc * pp.fep_unc +
                                             m.sigma * m.sigma);
        row.pass = fep_ok && (std::fabs(m.value - pp.eps_fep) <=
                              std::max(0.01 * pp.eps_fep, noise));
        cert.rows.push_back(row);

        // Total efficiency: recorded per row, not just percentiled away. The
        // tot_* regime floors have to be derived from this distribution, and a
        // pair of percentiles cannot be deconvolved against the MC noise that
        // produced them.
        const EffResult mt = resp.eps_total_at(pp.energy_keV, src);
        cert.rows.back().mc_tot = pp.eps_tot;
        cert.rows.back().mc_tot_sig = pp.tot_unc;
        cert.rows.back().model_tot = mt.value;
        cert.rows.back().model_tot_sig = mt.sigma;
        if (pp.eps_tot > 0.0 && pp.tot_unc / pp.eps_tot <= 0.05)
            tot_errs.push_back(std::fabs(mt.value / pp.eps_tot - 1.0));
    }

    auto percentile = [](std::vector<double> v, double q) -> double {
        if (v.empty()) return 0.0;
        std::sort(v.begin(), v.end());
        return v[static_cast<size_t>(q * (v.size() - 1))];
    };
    cert.fep_median = percentile(fep_errs, 0.50);
    cert.fep_p95 = percentile(fep_errs, 0.95);
    cert.fep_max = fep_errs.empty()
        ? 0.0 : *std::max_element(fep_errs.begin(), fep_errs.end());
    cert.tot_median = percentile(tot_errs, 0.50);
    cert.tot_p95 = percentile(tot_errs, 0.95);

    // Honest convergence: the certificate met the accuracy gate. Uses the
    // caller's cert_tol (GenerationOptions default 0.012); a response scored
    // above it reports converged = false with its true percentiles.
    cert.converged = !fep_errs.empty() && (cert.fep_p95 <= opts.cert_tol);

    resp.certificate = std::move(cert);
}

int ResponseGenerator::near_field_total_node_count(const DetectorResponse& response) {
    if (response.near_field.empty() || !response.tot_eff.characterized()
        || !response.tot_eff.near_field.empty())
        return 0;
    const NearFieldModel& nf = response.near_field;
    if (nf.dists_cm.size() < 2)
        return 0;
    return static_cast<int>(nf.energies_keV.size() * nf.cos_thetas.size()
                            * (nf.dists_cm.size() - 1));  // the anchor row has no MC
}

bool ResponseGenerator::add_near_field_total(DetectorResponse& response,
                                             const GenerationOptions& options_in) {
    const int nodes_total = near_field_total_node_count(response);
    if (nodes_total <= 0)
        return false;

    // The same graded precision generate() would use (an explicit node_precision wins).
    GenerationOptions options = options_in;
    if (!options.node_precision && options.precision_profile == PrecisionProfile::RelaxMild)
        options.node_precision = relax_mild_precision_map(options.node_fep_precision);

    // The far-field model generate() divides by: no table yet, no grounding, unit scale.
    std::shared_ptr<DetectorResponse> far = DetectorResponse::from_xml_string(response.to_xml_string());
    if (!far)
        throw std::runtime_error("add_near_field_total: could not copy the response");
    far->grounding = GroundingBlock{};
    far->efficiency_scale = 1.0;
    far->tot_eff.near_field = NearFieldModel{};
    far->tot_eff.back_near_field = NearFieldModel{};
    far->finalize();

    NearFieldModel tn = response.near_field;   // axes + breakpoints; values replaced below
    const size_t nnc = tn.cos_thetas.size();
    const size_t nnd = tn.dists_cm.size();
    int node = 0;
    for (size_t ie = 0; ie < tn.energies_keV.size(); ++ie) {
        const double E = tn.energies_keV[ie];
        for (size_t ic = 0; ic < nnc; ++ic) {
            for (size_t id = 0; id + 1 < nnd; ++id) {  // the anchor row stays ln N = 0
                if (options.cancel && options.cancel->load())
                    throw GenerationCancelled();

                const Eigen::Vector3d src = source_position(tn.dists_cm[id], tn.cos_thetas[ic]);
                EfficiencyCalculator calc;
                std::vector<std::unique_ptr<Material>> owned;
                configure_calculator(calc, response.descriptor, owned);
                calc.set_point_source(src);
                SimulationConfig cfg;
                cfg.energy_keV = E;
                // generate()'s near-field node budget, its precision target on the total.
                apply_node_budget(cfg, options, resolve_node_precision(options, /*stage=*/3, E));
                cfg.termination.target_total_rel_precision = cfg.termination.target_fep_rel_precision;
                cfg.termination.target_fep_rel_precision = 0.0;
                cfg.seed = node_seed(options.base_seed, /*stage=*/3, static_cast<uint32_t>(node));
                const EfficiencyResult r = calc.compute(cfg);
                ++node;

                const double mc = r.total_efficiency;
                const double model = far->eps_total_at(E, src, far->make_quadrature(src)).value;
                const size_t idx = tn.index(ie, ic, id);
                if (mc > 0.0 && model > 0.0) {
                    tn.ln_n[idx] = std::log(mc / model);
                    tn.frac_sigma[idx] = r.total_uncertainty / mc;
                } else {
                    // As generate(): hold the smaller-d value rather than kink the PCHIP, with an
                    // honestly inflated sigma.
                    tn.ln_n[idx] = (id > 0) ? tn.ln_n[tn.index(ie, ic, id - 1)] : 0.0;
                    tn.frac_sigma[idx] = 0.75;
                }

                if (options.node_progress) {
                    NodeProgress p;
                    p.nodes_done = node;
                    p.nodes_total = nodes_total;
                    p.stage = 3;
                    p.energy_keV = E;
                    p.events = r.num_events_simulated;
                    p.cpu_s = r.cpu_time_seconds;
                    p.wall_s = r.wall_time_seconds;
                    options.node_progress(p);
                }
                if (options.progress)
                    options.progress(double(node) / nodes_total, "Near-field total");
            }
        }
    }

    response.tot_eff.near_field = std::move(tn);
    response.tot_eff.finalize();
    return true;
}

void ResponseGenerator::configure_calculator(
    EfficiencyCalculator& calc, const GeometryDescriptor& gd,
    std::vector<std::unique_ptr<Material>>& owned_materials) {
    // Validate before instantiating anything, so a bad descriptor cannot leave
    // half-built materials in the caller's vector (same ordering rule as
    // GeometryDescriptor::build_geometry).
    const std::vector<GeometryProblem> probs = gd.problems();
    if (!probs.empty())
        throw std::runtime_error(std::string("configure_calculator: ")
                                 + to_string(probs.front()));

    // Instantiate the descriptor's material table; the calculator keeps raw
    // pointers, so the caller owns their lifetime via owned_materials.
    const size_t base = owned_materials.size();
    owned_materials.reserve(base + gd.materials.size());
    for (const MaterialSpec& spec : gd.materials)
        owned_materials.push_back(std::make_unique<Material>(spec.to_material()));
    auto mat = [&](int idx) -> const Material* {
        if (idx < 0 || idx >= static_cast<int>(gd.materials.size()))
            throw std::runtime_error("configure_calculator: bad material index");
        return owned_materials[base + static_cast<size_t>(idx)].get();
    };

    // Shared with the generator's own per-node setup; see apply_detector_side.
    apply_detector_side(calc, gd, mat);
}

} // namespace ceelo
