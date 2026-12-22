#ifndef CEELO_IO_RESPONSE_GENERATOR_H
#define CEELO_IO_RESPONSE_GENERATOR_H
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

/// @file ResponseGenerator.h
/// @brief MC generation driver for the parameterized DetectorResponse.
///
/// Turns a GeometryDescriptor into a filled DetectorResponse by running
/// precision-targeted CeeLo MC at generator-chosen nodes (the July 2026
/// campaign recipe -- see DetectorResponse.h and, in the dev repo,
/// the detector-response parameterization campaign):
///
///   1. Energy backbone: dense on-axis far-field scan (log grid + K-edge
///      flanks) -> greedy node selection with segment endpoints forced ->
///      locally-smoothed node values (fit through denser data, not raw
///      noisy nodes).
///   2. Angular shape: cos-theta scans at a handful of energies (+ phi for
///      boxes) -> greedy shared cos-theta nodes -> the eta tensor is
///      backbone x lnE-interpolated shape (the S10-validated assembly).
///   3. Near field (general/contact profiles): direct (cos-theta, d) tensor
///      scan below ~4a -> tabulated ln N on that grid per scan energy,
///      PCHIP-interpolated -> measured 1% breakpoints.
///   4. eps_tot tier auto-choice: score kernel-exact and b(E) tiers against
///      the free eps_tot at every scanned node; ship the most compact tier
///      whose 95th-percentile error is <= 1%, else the eta_tot table.
///   5. Grounding (optional, separate call): Level-1 GLS fit of ln k on a
///      hat basis with per-point stat sigma + per-source certificate
///      covariance blocks (spec Eqs. 7a-7d).
///
/// All MC is deterministically seeded from options.base_seed; regeneration
/// with the same options is reproducible (in distribution across threads;
/// bit-exact with num_threads = 1).

#include "io/DetectorResponse.h"

#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace ceelo {

class Material;
class EfficiencyCalculator;

/// Per-MC-node cost/outcome record (generation accounting; one per run_node).
struct NodeStat {
    uint32_t stage = 0;        ///< scan family: 1 backbone, 2 angular, 3 near, 4 side & back,
                               ///< 5 side & back near field
    double energy_keV = 0.0;
    double cos_theta = 1.0;    ///< of the source position vs detector axis
    double d_cm = 0.0;         ///< source distance from the origin
    uint64_t events = 0;
    double cpu_s = 0.0;        ///< summed worker-thread CPU seconds
    double wall_s = 0.0;
    uint8_t stop = 0;          ///< numeric ceelo::StopReason value
    double fep_rel_prec = 0.0; ///< achieved sigma/eps (0 when eps == 0)
    double tot_rel_prec = 0.0; ///< achieved total-efficiency sigma/eps (0 when eps == 0)
    double eps_fep = 0.0;      ///< the node's MC full-energy-peak efficiency, as measured (before
                               ///< any smoothing or node selection) - for auditing the stored grid
    double eps_tot = 0.0;      ///< the node's MC total efficiency, as measured
};

/// Aggregated per-generation MC cost statistics (see GenerationOptions::stats_out).
struct GenerationStats {
    std::vector<NodeStat> nodes;
    double cpu_s_by_stage[8] = {};  ///< indexed by NodeStat::stage (clamped)
    double total_cpu_s = 0.0;       ///< sum of node CPU seconds
    double total_wall_s = 0.0;      ///< sum of node wall seconds (serial nodes)
    uint64_t total_events = 0;

    void add(const NodeStat& ns) {
        nodes.push_back(ns);
        cpu_s_by_stage[ns.stage < 8 ? ns.stage : 7] += ns.cpu_s;
        total_cpu_s += ns.cpu_s;
        total_wall_s += ns.wall_s;
        total_events += ns.events;
    }
};

/// Per-node progress, for a host that wants an exact node count and the node's
/// cost rather than the fraction + stage string `GenerationOptions::progress`
/// gives. Called from the generation thread right after each MC node, on the
/// fixed-grid path (the closed-loop generator's phases each run it as their own
/// fixed-grid generation, so their counts restart per phase).
struct NodeProgress {
    int nodes_done = 0;        ///< nodes finished so far, this one included
    int nodes_total = 0;       ///< estimated_node_count() for the run: an upper bound,
                               ///< since shape energies that snap to the same backbone
                               ///< node merge and the run then finishes a few short
    uint32_t stage = 0;        ///< NodeStat::stage: 1 backbone, 2 angular / transfer
                               ///< anchors, 3 near field. The closed-loop generator's probe
                               ///< banks tick without a grid node, and then carry the previous
                               ///< node's values (0 before the first) - treat anything outside
                               ///< 1-3 as "no stage".
    double energy_keV = 0.0;
    uint64_t events = 0;
    double cpu_s = 0.0;        ///< summed worker-thread CPU seconds of this node
    double wall_s = 0.0;
};

/// The `relax_mild` graded target-precision map (D0 policy memo): low-E rows
/// stay tight, stepping toward 3 MeV where the cap-limited nodes live. Applies
/// to STAGE 2 (angular) and STAGE 3 (near) rows; STAGE 1 backbone stays at
/// `base` (cheap + load-bearing). A pure function of (stage, E) -- deterministic.
std::function<double(uint32_t stage, double E_keV)>
relax_mild_precision_map(double base = 0.003);

/// Structured probe families for the closed-loop generator (D-b). Each value
/// doubles as the certificate Row::tag it produces; Random is the model-form
/// canary. See plan_structured_probes / structured_probe_bank.
enum class ProbeFamily : uint8_t {
    Random    = 0,  ///< quasi-random Halton probe (model-form canary)
    EnergyGap = 1,  ///< geom-mean E midpoint of adjacent backbone nodes, far, on-axis
    CtGap     = 2,  ///< cos-theta midpoint at a shape-E node, far
    ShapeEGap = 3,  ///< E between adjacent shape-E rows, mid-ct, far + d~0.6a
    NearCell  = 4   ///< near-field d-gap / ct-gap midpoint, near field
};

/// Bitmask over ProbeFamily (1 << family). kAllStructuredFamilies selects every
/// structured family (excludes Random); kAllProbeFamilies adds the canary.
using ProbeFamilyMask = uint32_t;
constexpr ProbeFamilyMask probe_family_bit(ProbeFamily f) {
    return ProbeFamilyMask{1} << static_cast<uint32_t>(f);
}
constexpr ProbeFamilyMask kAllStructuredFamilies =
    probe_family_bit(ProbeFamily::EnergyGap) | probe_family_bit(ProbeFamily::CtGap) |
    probe_family_bit(ProbeFamily::ShapeEGap) | probe_family_bit(ProbeFamily::NearCell);
constexpr ProbeFamilyMask kAllProbeFamilies =
    kAllStructuredFamilies | probe_family_bit(ProbeFamily::Random);

/// Closed-loop initial grid selector (D-b). Full = the D0 full grid + relax_mild
/// (safe default, ~2-2.5x, robust by construction). Coarse = the memo's naive
/// 5 shape-E x 6 ct start (fewer nodes -> higher initial p95) so the refinement
/// loop demonstrably lifts it back under the gate.
enum class InitialGrid : uint8_t { Full, Coarse };

/// Options controlling the MC spend and grid budgets.
struct GenerationOptions {
    ResponseProfile profile = ResponseProfile::General;

    /// Per-node MC FEP precision target. 0.01 "fast", 0.003 default,
    /// 0.001 "thorough" (a user-visible choice in InterSpec).
    double node_fep_precision = 0.003;

    /// Graded per-node precision. Uniform (default) => node_fep_precision
    /// everywhere, bit-identical to history. RelaxMild => generate() installs
    /// relax_mild_precision_map(node_fep_precision) into node_precision.
    PrecisionProfile precision_profile = PrecisionProfile::Uniform;

    /// Optional per-node target FEP precision as f(stage, E_keV). Null (default)
    /// uses the scalar node_fep_precision everywhere -- the exact historical
    /// path. Set explicitly to override, or leave null and pick a
    /// precision_profile. Consulted ONLY for generation nodes (stages 1-5);
    /// probe/certificate banks always run at their own uniform precision.
    std::function<double(uint32_t stage, double E_keV)> node_precision;
    /// Nodes above this energy (keV; 0 = none, the default) run at no tighter than
    /// `coarse_precision` - for a host extending the range past the energies it characterizes
    /// carefully, where a coarse value is all that is asked.  A backbone energy right at it is
    /// always kept as an eta node, as the scan's ends are.
    double coarse_above_keV = 0.0;
    double coarse_precision = 0.01;
    uint64_t max_events_per_node = 20000000;
    /// Per-node CPU-time cap, summed across worker threads. A CPU (not wall)
    /// cap keeps the node budget invariant to machine load and to concurrent
    /// jobs; 80 CPU-s reproduces the old 8 wall-s cap at ~10 worker threads,
    /// so the same node population stays cap-limited. An internal wall
    /// backstop (10x this / thread count) still catches a wedged run.
    double max_cpu_seconds_per_node = 80.0;
    /// Minimum MC events per node before precision-based termination.
    uint64_t min_events_per_node = 20000;

    /// Stop each angular (stage 2), near-field (stage 3) and side & back (stage 4) node on
    /// TOTAL-efficiency precision (the node's resolved target) rather than FEP precision; the
    /// on-axis backbone (stage 1) still stops on FEP.  For a host that keeps only the total and the on-axis FEP - InterSpec
    /// attaching the total to an imported FEP grid, grounded on axis.  The total converges on far
    /// fewer histories: 6-16x less CPU per node at >= 662 keV, and a General run of a 5x5 cm HPGe
    /// took 2260 CPU-s instead of about an hour on 4 threads, its total still within 0.84% of
    /// direct MC (RMS <= 0.47%; DESIGN.md "Total efficiency close in").  The off-axis and
    /// near-field FEP keep whatever precision that leaves them (0.3-1.2% at a 0.3% target),
    /// honestly in their sigma.  The cos-theta nodes then also resolve the
    /// total's angular shape (the eta_tot table shares them).  generate() refuses it together
    /// with transfer_mode or closed_loop, whose angular nodes exist for the FEP.
    bool scans_stop_on_total = false;

    /// Log-spaced scan range; generate(), plan_nodes() and estimated_node_count() all throw
    /// std::runtime_error unless 0 < e_min_keV < e_max_keV (a non-positive floor makes the
    /// whole grid NaN). NOTE: unlike TransferResponseOptions::e_min_keV, 0 does NOT mean "auto".
    double e_min_keV = 35.0;
    double e_max_keV = 3000.0;

    int n_energy_nodes = 24;        ///< greedy node CAP (noise/tol-limited, see below)
    int n_cos_theta_nodes = 12;     ///< greedy node CAP (noise/tol-limited)
    int n_energy_scan = 40;         ///< dense backbone scan size
    int n_cos_theta_scan = 14;      ///< dense angular scan size; >= 2 whenever an angular
                                    ///< scan runs (generate() throws otherwise - the last
                                    ///< scan point is the on-axis shape reference)
    int n_shape_energies = 9;       ///< energies carrying the angular/near scans
                                    ///< (log-spaced; denser here resolves the
                                    ///< angular shape's fast low-E variation)
    int n_phi_nodes = 4;            ///< boxes only (quadrant/octant)

    /// Node placement is noise-aware and tolerance-driven: the greedy adds a node
    /// only when its ln-eta interpolation error exceeds BOTH node_interp_tol and
    /// node_noise_k * the local MC sigma (resolving sub-noise structure just fits
    /// scatter). So n_energy_nodes / n_cos_theta_nodes above are CAPS - the target
    /// accuracy decides how many are actually used, and the caps can be generous.
    double node_interp_tol = 0.003; ///< target ln-eta interpolation accuracy
    double node_noise_k = 1.0;      ///< don't resolve below this * local MC sigma

    /// Explicit energy grids, for a host placing energies by density rather than by count (a wide
    /// range keeps its fidelity where it matters, and spends little where it does not).  Empty
    /// (default): the log-spaced n_energy_scan / n_shape_energies grids over [e_min_keV,
    /// e_max_keV], exactly as before.  Set: these energies (those inside [e_min_keV, e_max_keV];
    /// include both ends) replace them.  The backbone still gets its crystal-K-edge flanks, and
    /// shape-energy targets are still snapped to selected backbone nodes.
    std::vector<double> backbone_energies_keV;
    std::vector<double> shape_energy_targets_keV;

    /// Backbone energies below the first one whose on-axis, far-field direct transmission into the
    /// active crystal (ray traced, no MC) reaches this run no MC: they are treated as zero-FEP
    /// energies are - dropped, with eta held from the lowest measured energy (frac_sigma
    /// kHeldFracSigma) - since the attenuation is in the kernel K, and behind a thick window or
    /// dead layer these nodes would otherwise run to the per-node cap for a few counts.  plan_nodes()
    /// leaves them out.  0 (default) runs every energy.
    double skip_transmission_below = 0.0;

    /// Guards on the angular-shape interpolation between shape energies (default off: the plain
    /// ln-E blend, as before):
    ///  - blend only within a crystal-K-edge segment (the nearest shape energy on the same side
    ///    of every edge is held beyond them), and record the edges on the near-field tables so
    ///    their energy interpolation does the same;
    ///  - where the kernel misses the physics (the shape at either bracketing shape energy is
    ///    more than a factor e from on-axis - grazing paths through thick walls at low energy,
    ///    where the MC's counts arrive by scattering and K is nearly 0), blend against the
    ///    kernel's own angular contrast ln K(theta) - ln K(0) instead of ln E, which is exact
    ///    both where the MC follows K and where it no longer depends on it; the two blends'
    ///    difference goes into that node's sigma.  Every measured backbone energy between such
    ///    shape energies is kept as an energy node (no extra MC), since interpolating eta in ln E
    ///    between sparse nodes there would follow K's orders-of-magnitude swing;
    ///  - above the highest shape energy, grow the held shape's sigma with ln(E / that energy),
    ///    at the rate the shape changes between the two highest shape energies.
    /// Where none applies (|shape| <= 1 everywhere, no edge between shape energies, no backbone
    /// node above them) the tables are bit-identical to the plain blend's.
    bool guarded_shape_blend = false;

    /// Relative half-width of the absorption-edge flank pairs in the stored mu tables (see
    /// MuTable::sample): an energy inside a pair interpolates across the edge.
    double mu_edge_flank_rel = 4e-4;

    /// Knots of the total-efficiency b(E) curve, log-spaced over [e_min_keV, e_max_keV].  A host
    /// widening the range scales this to keep their spacing.
    int n_tot_b_knots = 8;

    double far_distance_a = 10.0;   ///< far-field scan distance, units of a
    double cos_theta_min = 0.02;    ///< grazing cutoff of the theta grid

    /// Side and back incidence (theta past 90 degrees, a source beside or behind the detector):
    /// a far-field angular scan behind the face plane, at `back_precision_scale` times the node
    /// precision, whose columns are added to the eta tables below the grazing node.  Each node
    /// samples with the general cone (EfficiencyCalculator::enable_general_cone_sampling).  The
    /// front of the response - every node, value and seed - is identical to a None run.
    /// FullMc fixed-grid generation only (not transfer_mode, not closed_loop).
    using BackCoverage = ceelo::BackCoverage;
    BackCoverage back_coverage = BackCoverage::None;
    double back_precision_scale = 2.0;

    /// With side & back coverage and a near-field profile (General / Contact), also measure the
    /// side & back near-field tables (DetectorResponse::back_near_field and its total twin):
    /// stage 5, the back-coverage angles (plus the crystal's back rim, when no angle is within 4
    /// degrees of it) x clearances past the detector's outside (General
    /// 0.05-2 a, Contact 0.05-3.3 a), each node at `back_precision_scale` with the general cone,
    /// its own node ids so every other node is unchanged.  A node the evaluator would refuse anyway
    /// (direct transmission below model_sigma::shadow_refuse_s) runs no MC.  False leaves the
    /// response exactly as before the tables existed; a host using only part of the response (an
    /// imported grid taking only the total-to-peak ratio at its own nodes) turns it off.
    bool back_near_field = true;

    /// Depth (cm, behind the crystal face) of the detector body the side & back near-field nodes
    /// assume: their clearance is measured from the outer envelope with its back face moved this
    /// far back (when the description stops short of it), so no node is spent where a real
    /// detector keeps its cryostat, PMT or electronics.  A source may still be placed there; it is
    /// left to the kernel, as without the tables.  0 (default): the housing as described.  Dropped
    /// (recorded as 0) when one of the detector's own far-field back nodes falls inside it.
    double back_body_depth_cm = 0.0;

    /// EFFTRAN transfer mode: MC ONLY the on-axis energy backbone (stage 1) and
    /// let the geometry kernel K carry all angular/distance transfer -- the
    /// cheap "anchor once, transfer everywhere" path (~24-40 nodes vs hundreds).
    /// n_anchor_angles == 1 => angle-flat eta (skips the angular scan entirely);
    /// > 1 => a few forced cos-theta MC anchors build a coarse eta(E,theta) for
    /// off-axis accuracy. Either way the near-field MC tensor (stage 3) is
    /// skipped (far-field product) and a SigmaTransferModel is attached so
    /// off-axis/near queries report honest, inflated sigma.
    bool transfer_mode = false;
    /// > 1 spends a few forced cos-theta MC anchors to build a coarse eta(E, theta).
    ///
    /// Angular anchors cut the off-axis BIAS, not the envelope: measured over the detector
    /// corpus, only 45% of the far-field off-axis error is a fixed bias per (detector,
    /// angle), and a perfect angle correction takes the 3.08% RMS residual only to 2.28%.
    /// The other 55% varies with ENERGY at fixed angle, which collapses it to ~0.4% but
    /// needs a full characterization (transfer_mode = false), not more anchors.
    int  n_anchor_angles = 1;

    /// DetectorResponse::efficiency_scale for the result: the number of identical, one-spectrum
    /// elements the one modeled crystal stands for (or an empirical scale).  Everything inside
    /// generation - node MC, closed-loop refinement, the certificate - runs on the one element;
    /// the scale is stamped on the finished response, so a host grounding it afterwards (against
    /// the whole detector's efficiency) fits k(E) with the scale already in the model.
    double efficiency_scale = 1.0;

    uint64_t base_seed = 1;         ///< deterministic node-seed base (never 0)
    unsigned num_threads = 0;       ///< per-node MC threads (0 = auto)
    int kernel_n_rays = 2048;       ///< evaluation-time quadrature rays

    /// Half-width (keV) of the full-energy-peak window the MC scores FEP with.
    /// Applied to the EfficiencyCalculator (which keeps the transport early
    /// kill in step) and recorded in ResponseProvenance.  See
    /// physics/FepWindow.h.
    double fep_window_keV = kDefaultFepWindowKeV;

    // ---- closed-loop refinement (D-b) --------------------------------------
    /// Opt-in closed-loop generation: coarse/full start -> structured probe ->
    /// attribute -> incremental refine -> re-certify. FALSE (default) runs the
    /// fixed-grid generate() path VERBATIM (goldens bit-identical). When true,
    /// generate() dispatches to the loop; the response carries an accuracy
    /// certificate recording convergence (never a silent miss).
    bool closed_loop = false;
    double cert_tol = 0.012;        ///< p95 FEP-error target (D0 memo gate)
    int max_refine_iters = 3;       ///< closed-loop iteration cap
    double refine_cpu_budget_frac = 0.5;  ///< refine MC budget, x initial-grid CPU
    int n_cert_probes = 48;         ///< final-certificate random probes
    InitialGrid initial_grid = InitialGrid::Full;

    /// Optional cost accounting: when non-null, cleared at generation start
    /// and filled with one NodeStat per MC node (caller owns; must outlive
    /// the generate() call). Adds no measurable overhead when null.
    GenerationStats* stats_out = nullptr;

    std::string detector_name;

    /// Progress: fraction complete [0,1] + human-readable stage. Called from
    /// the generation thread between MC nodes (lightweight; no UI work).
    std::function<void(double, const std::string&)> progress;
    /// Per-node progress with an exact node count and the node's cost (see
    /// NodeProgress). Optional and independent of `progress`; same thread and
    /// timing.
    std::function<void(const NodeProgress&)> node_progress;
    /// Cooperative cancellation, polled between MC nodes. A cancelled run
    /// throws GenerationCancelled.
    std::shared_ptr<std::atomic<bool>> cancel;
};

/// Thrown when GenerationOptions::cancel is set during a run.
struct GenerationCancelled : public std::exception {
    const char* what() const noexcept override { return "generation cancelled"; }
};

/// One MC-computed probe/validation point (also the golden-fixture row).
struct ProbePoint {
    double energy_keV = 0.0;
    double d_cm = 0.0;             ///< from the crystal-face origin
    double cos_theta = 1.0;
    double phi_deg = 0.0;
    double eps_fep = 0.0, fep_unc = 0.0;   ///< MC truth, absolute 1-sigma
    double eps_tot = 0.0, tot_unc = 0.0;
    uint64_t seed = 0;
    uint8_t tag = 0;   ///< ProbeFamily of the probe (0 = Random); set by the
                       ///< structured banks, 0 for the plain/adversarial banks
};

class ResponseGenerator {
public:
    /// Full characterization: minutes of MC (profile/precision dependent).
    /// Throws GenerationCancelled on cancel; std::runtime_error on bad input.
    ///
    /// Energies or angles where the MC scores no FEP at all (e.g. 10-20 keV
    /// behind a thick endcap and dead layer) are held from the nearest measured
    /// node, at frac_sigma 0.75: that attenuation is in the kernel K, so they
    /// evaluate to eps ~ 0, still positive and inside [e_min_keV, e_max_keV].
    /// Throws only when no backbone energy scores any FEP.
    static std::shared_ptr<DetectorResponse> generate(
        const GeometryDescriptor& descriptor, const GenerationOptions& options);

    /// Rough node count for the given options (UI time estimates: each node
    /// is one precision-targeted MC run, typically 0.1-8 s).
    ///
    /// Equals plan_nodes().total() on the fixed-grid path. Under `closed_loop` the two
    /// deliberately differ and this one is the figure to trust up front: refinement is
    /// data-driven, so this adds an expected-refine and certificate allowance on top of the
    /// initial grid, while plan_nodes() only ever describes a fixed grid. Neither is exact
    /// for a closed-loop run - a host driving a progress bar must use NodeProgress::nodes_total.
    static int estimated_node_count(const GeometryDescriptor& descriptor,
                                    const GenerationOptions& options);

    /// The stage-by-stage node plan behind estimated_node_count() (fixed-grid
    /// path), in generation order. Stage 1 is exactly the backbone grid
    /// generate() runs. Stages 2/3 are per *shape energy*: the
    /// `n_shape_energies` log-spaced targets, which generate() snaps to the
    /// greedy-selected backbone nodes and merges when two land on the same
    /// one - so total() is an upper bound (== estimated_node_count()).
    struct NodePlan {
        std::vector<double> backbone_energies_keV;  ///< stage 1, sorted, de-duplicated
        std::vector<double> shape_energies_keV;     ///< stage 2/3 target energies
        int n_cos_theta = 0;           ///< stage 2 angles per shape energy (0: flat transfer)
        int n_phi = 1;                 ///< boxes: azimuths per angle
        int n_near_positions = 0;      ///< stage 3 (cos_theta x distance) MC positions per
                                       ///< shape energy (0 for FarField / transfer)
        bool transfer_anchors = false; ///< stage 2 nodes are transfer-mode angle anchors
        int n_back_cos_theta = 0;      ///< side & back incidence angles per shape energy (stage 4)
        int n_back_near_positions = 0; ///< side & back near-field (angle x clearance) positions
                                       ///< per shape energy (stage 5)
        double back_body_depth_cm = 0.0;  ///< the assumed body the stage-5 nodes keep clear of
                                          ///< (0: as described; see GenerationOptions)
        int n_backbone() const { return static_cast<int>(backbone_energies_keV.size()); }
        int n_back() const {
            return static_cast<int>(shape_energies_keV.size()) * n_back_cos_theta * n_phi;
        }
        int n_back_near() const {
            return static_cast<int>(shape_energies_keV.size()) * n_back_near_positions;
        }
        int n_angular() const {
            return static_cast<int>(shape_energies_keV.size()) * n_cos_theta * n_phi;
        }
        int n_near() const {
            return static_cast<int>(shape_energies_keV.size()) * n_near_positions;
        }
        int total() const {
            return n_backbone() + n_angular() + n_near() + n_back() + n_back_near();
        }
    };
    /// NOTE: the fixed-grid path only. `closed_loop` generation refines data-driven, so its node
    /// count is not known upfront and its per-phase NodeProgress counts restart; plan_nodes()
    /// describes the grid as if closed_loop were off, and only then does total() ==
    /// estimated_node_count(). A host driving a progress bar for a closed-loop run must use
    /// NodeProgress::nodes_total rather than this.
    static NodePlan plan_nodes(const GeometryDescriptor& descriptor,
                               const GenerationOptions& options);

    /// The stage-1 energy grid generate() runs: `n_energy_scan` log-spaced
    /// energies over [e_min_keV, e_max_keV] plus a pair of flanks around each
    /// crystal K-edge, sorted and de-duplicated.
    static std::vector<double> backbone_scan_energies(
        const GeometryDescriptor& descriptor, const GenerationOptions& options);

    /// Level-1 grounding (spec Eqs. 7a-7d): fit ln k(E) on a hat basis to
    /// raw measured points via GLS with V = diag(stat^2) + per-source
    /// certificate blocks; fills response.grounding (incl. covariance and a
    /// copy of the points). `points[i].model_eff` may be 0, in which case it
    /// is computed here from the (ungrounded) response at the point's own
    /// geometry. `curve_derived` marks points sampled from a fitted legacy
    /// curve rather than raw peak fits (lower quality; flagged in the block);
    /// it also selects the knot scheme, since such points carry no statistical
    /// scatter to smooth: one knot per distinct energy (exact interpolation)
    /// for curve-derived points, versus <=6 knots spread evenly in ln-E (each on
    /// a measured energy) for raw measured points, where over-fitting scatter
    /// would cost more than the extra flexibility gains.
    /// The points are the WHOLE detector's efficiency, and the model includes
    /// response.efficiency_scale, so set the scale before grounding: k(E) is
    /// then the physics correction to the one modeled element.
    /// `options` sets how the points are weighted (ignored for curve-derived points); the tau used
    /// is response.grounding.line_frac_sigma, and points that did not count toward an estimated
    /// tau are flagged `scatter_outlier`.
    static void ground_to_points(DetectorResponse& response,
                                 std::vector<GroundingPoint> points,
                                 bool curve_derived,
                                 const GroundingOptions& options = GroundingOptions());

    /// Fresh quasi-random MC validation bank (never used in any fit; Halton
    /// offset start_index picks a disjoint set -- never split by parity).
    static std::vector<ProbePoint> probe_bank(
        const GeometryDescriptor& descriptor, const GenerationOptions& options,
        int n_points, int start_index,
        double d_min_cm = 0.5, double d_max_cm = 100.0);

    /// Adversarial (worst-case-interpolation) MC validation bank: places points
    /// at the MIDPOINTS of the widest energy and cos-theta node gaps of an
    /// already-built response, where the stored PCHIP interpolation error peaks
    /// by construction. Unlike the quasi-random probe_bank (which can miss a bad
    /// corner between nodes), this deliberately stresses every interpolation gap,
    /// so it reports the true worst-case error a random bank under-estimates.
    /// Energy midpoints are geometric means within a K-edge segment (never across
    /// an edge); each (E-mid, ct-mid) pair is sampled at a near and a far
    /// distance. Widest gaps first, truncated to n_points.
    ///
    /// D-b: now a thin wrapper over structured_probe_bank with the EnergyGap,
    /// CtGap and NearCell families (the same interpolation-gap stresses it used
    /// to place by hand). Kept for signature compatibility.
    static std::vector<ProbePoint> adversarial_probe_bank(
        const GeometryDescriptor& descriptor, const GenerationOptions& options,
        const DetectorResponse& response, int n_points, int start_index,
        double d_min_cm = 0.5, double d_max_cm = 100.0);

    /// One planned structured probe (family coordinates + tag + per-probe MC
    /// precision), WITHOUT MC -- the pure, deterministic output of the family
    /// planner (unit-testable: counts per family, midpoints within gaps, K-edge
    /// not bridged). structured_probe_bank runs MC at these coordinates.
    struct StructuredProbe {
        double energy_keV = 0.0, d_cm = 0.0, cos_theta = 1.0, phi_deg = 0.0;
        ProbeFamily family = ProbeFamily::Random;
        double node_precision = 0.0;  ///< MC target for this probe (EnergyGap
                                      ///< runs at node precision; else 0.008)
    };

    /// Pure family planner (no MC): places `families` probe coordinates on the
    /// node grid of an already-built `response` -- EnergyGap/CtGap/ShapeEGap/
    /// NearCell at interpolation-gap midpoints, plus Random Halton canaries.
    /// Up to `n_per_family` per selected family; `start_index` offsets the
    /// deterministic seed/Halton sequence. Deterministic for fixed inputs.
    static std::vector<StructuredProbe> plan_structured_probes(
        const GeometryDescriptor& descriptor, const GenerationOptions& options,
        const DetectorResponse& response, ProbeFamilyMask families,
        int n_per_family, int start_index,
        double d_min_cm = 0.5, double d_max_cm = 100.0);

    /// Structured (worst-case-interpolation) MC validation bank -- EXTENDS
    /// adversarial_probe_bank into tagged families. Runs MC at the coordinates
    /// from plan_structured_probes (each at its planned precision) and fills
    /// ProbePoint::tag with the family. The closed-loop generator uses this both
    /// to probe (per iteration) and to certify (the full family).
    static std::vector<ProbePoint> structured_probe_bank(
        const GeometryDescriptor& descriptor, const GenerationOptions& options,
        const DetectorResponse& response, ProbeFamilyMask families,
        int n_per_family, int start_index,
        double d_min_cm = 0.5, double d_max_cm = 100.0);

    /// Attach an honest accuracy certificate to `response`: run a fresh probe
    /// bank (quasi-random, Halton offset `seed_offset` -- disjoint from the
    /// generation scans' 5000 and never parity-split) at a fixed uniform
    /// precision, score each probe's |model/mc - 1| via eps_fep_at/eps_total_at,
    /// and fill response.certificate (summary percentiles over converged probes
    /// + per-probe rows). Metadata about the response, not part of its content
    /// (excluded from content_hash). Deterministic for fixed options.
    /// `cert_families` (D-b) adds tagged structured-family probes to the random
    /// bank so the certificate's p95/max reflect the worst-case interpolation
    /// gaps, not just random coverage. 0 (default) = random-only (the D-a
    /// behaviour, unchanged).
    /// `probe_precision` overrides the certificate bank's fixed uniform MC
    /// target; 0 (the default) keeps the historical 0.005, so every existing
    /// caller is bit-identical. Raise it when the quantity being certified is
    /// smaller than 0.5% - a certificate run at 0.005 against a 0.2% model error
    /// measures its own Monte-Carlo noise.
    static void certify(DetectorResponse& response,
                        const GeometryDescriptor& descriptor,
                        const GenerationOptions& options,
                        int n_probes = 48, int seed_offset = 7000,
                        ProbeFamilyMask cert_families = 0,
                        double probe_precision = 0.0);

    /// Configure `calc`'s DETECTOR side (crystal, bore, dead layer, attenuator
    /// layers, collimator) from a stored descriptor — the same mapping the
    /// generator itself uses per MC node. The instantiated materials are
    /// appended to `owned_materials`, which the caller must keep alive for the
    /// lifetime of `calc` (the calculator holds raw pointers). Source-side
    /// setup (set_*_source / add_source_shield / air) remains the caller's.
    /// For hosts (e.g. InterSpec) running bespoke scenes against a stored
    /// DetectorResponse::descriptor.
    static void configure_calculator(
        EfficiencyCalculator& calc, const GeometryDescriptor& descriptor,
        std::vector<std::unique_ptr<Material>>& owned_materials);

    /// Adds the near-field TOTAL table (TotEffPayload::near_field) to a response made before
    /// generate() filled it (before 2026-10-02): an MC total at every node of the response's own
    /// FEP near-field lattice, ln N_tot = ln(MC total / the far-field model), as generate() builds
    /// it.  Without it a close-in total is the far-field value the kernel carries inward - for the
    /// Detective-X coax 2.6-5.5% low at 0.5 cm (53-384 keV), which under-states cascade
    /// summing-out there.  The far-field model is taken without grounding or efficiency_scale (as
    /// generate() has it when it builds the table), so a grounded response keeps its k(E) on top.
    ///
    /// From `options`: each node's total precision (the stage-3 node precision, as generate()'s
    /// near-field nodes), max_events_per_node / max_cpu_seconds_per_node / min_events_per_node,
    /// base_seed, num_threads, cancel (polled between nodes; throws GenerationCancelled) and
    /// progress / node_progress (stage 3).  The rest is ignored.
    /// Does nothing, and returns false, when #near_field_total_node_count is 0 - no FEP near-field
    /// table, no characterized total, or a total near-field table already.
    static bool add_near_field_total(DetectorResponse& response,
                                     const GenerationOptions& options = GenerationOptions());

    /// The MC nodes #add_near_field_total would run for `response` (0 = nothing to add).
    static int near_field_total_node_count(const DetectorResponse& response);
};

} // namespace ceelo

#endif // CEELO_IO_RESPONSE_GENERATOR_H
