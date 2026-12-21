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

#include "physics/FepWindow.h"

/// @file PhotonTransport.h
/// @brief Photon transport loop inside detector materials.
///
/// Tracks a photon through the detector crystal (and dead layer), handling:
///   - Interaction distance sampling
///   - Interaction type selection (PE, Compton, Rayleigh, PP)
///   - Compton scattering (Klein-Nishina sampling)
///   - Photoelectric absorption (full deposit for now; fluorescence in Phase 3)
///   - Configurable N_max Compton scatter cutoff
///   - Boundary crossing between scoring/non-scoring regions

#include <Eigen/Core>
#include <array>
#include <random>
#include <cstdint>
#include <vector>

namespace ceelo {

class Material;
class Geometry;
struct PathSegment;
struct ElectronDepositResult;
struct ElectronStartRegion;

/// Which detector-side electron walk to run (see ElectronCsda).
enum class ElectronTransport : std::uint8_t {
    /// Straight-line CSDA below 200 keV, Highland condensed-history walk above:
    /// the validated default for FEP and total efficiency.
    Fast,
    /// Mixed elastic walk at every energy with EEDL-fitted large-angle
    /// scattering (diffusion and backscatter at surfaces): spectrum fidelity.
    Detailed,
};

/// Configuration for the transport simulation.
struct TransportConfig {
    int max_compton_scatters = 40;  ///< N_max: force absorption after this many in-crystal Compton scatters.
                                    ///< Set high enough that truncation effectively never fires in the
                                    ///< validated regime (≤3 MeV); the chain terminates naturally as
                                    ///< energy degrades and PE (~E^-3) rises. Force-absorption sets the
                                    ///< TransportResult::forced_absorption flag (diagnostic only).
    double min_energy_keV = 1.0;    ///< Stop tracking below this energy (deposit remaining locally)
    bool enable_rayleigh = true;    ///< Include Rayleigh scattering (form-factor sampling)
    bool enable_pair_production = true; ///< Include pair production with 511 keV tracking
    bool enable_fluorescence = true;    ///< Track K-shell fluorescence X-rays explicitly
    int max_fluorescence_depth = 3;     ///< Max recursive fluorescence cascade depth
    int fluorescence_depth = 0;         ///< Current fluorescence recursion depth (internal)

    /// Doppler-broaden the Compton scattered-photon energy using the bound
    /// electron's momentum (impulse approximation, PENELOPE-style analytic
    /// subshell profiles).  Broadens the Compton edge to match GEANT4's
    /// G4LowEPComptonModel.  The subshell binding energy U_i is deposited
    /// locally (no Compton-vacancy relaxation), so total energy is conserved
    /// exactly and FEP/total efficiency are unaffected.  No fep_only_mode
    /// gating: FEP-only runs full physics inside the crystal and local-U_i
    /// deposition keeps the FEP indicator intact.
    bool enable_doppler_broadening = true;

    /// Relax the K-shell vacancy a Doppler-sampled Compton collision leaves:
    /// emit and transport the K x-ray (omega_K, line by intensity) instead of
    /// depositing the binding energy locally, as photoelectric K vacancies
    /// do. Shapes the K x-ray escape peaks of Compton-first histories (high-Z
    /// crystals above ~300 keV); FEP and total move by well under 0.1%, so it
    /// is a spectrum-fidelity option (off by default). Needs Doppler
    /// broadening (the subshell is only sampled there) and enable_fluorescence.
    bool enable_compton_fluorescence = false;

    /// Energy (keV) this photon can still lose and land in the full-energy
    /// peak the CALLER scores.  Read only in fep_only_mode: by the early kill,
    /// which abandons a photon once that much has escaped, and by
    /// fep_only_entry(), which ends a history whose Compton scatters outside
    /// the crystal have cost that much.  For a photon that reaches the detector
    /// at its line energy it is the scored half-width; EfficiencyCalculator
    /// passes the half-width less whatever the photon has already lost in the
    /// source.  Any LARGER value only wastes time; a SMALLER one discards
    /// events that would have counted, and FEP comes out biased low with no
    /// error and no flag.  See physics/FepWindow.h.
    double fep_window_keV = kDefaultFepWindowKeV;

    /// Enable CSDA electron tracking at interaction sites.
    ///
    /// When true, photoelectrons, Compton recoil electrons, and pair e⁺/e⁻ are
    /// tracked through the geometry using the Continuous Slowing Down Approximation.
    /// This accounts for electrons escaping the scoring volume (e.g. near the crystal
    /// surface), which causes FEP efficiency to be overestimated at high energies.
    ///
    /// Improvement over "deposit locally":
    ///   200 keV: ~2%  |  662 keV: ~7–9%  |  1.5 MeV: ~12–15%  |  3 MeV: ~20%
    ///
    /// The walk now includes Molière (Highland) multiple scattering, discrete
    /// Seltzer-Berger bremsstrahlung with recursive photon transport, and
    /// per-step Bohr energy-loss straggling (Aug 2026); residual FEP
    /// discrepancy vs GEANT4 is ≤ ~0.3% pooled at 2–3 MeV
    /// (studies/high_e_fep/FINDINGS.md).  Delta-ray production is still not
    /// modelled.
    bool enable_electron_csda = true;

    /// The electron walk enable_electron_csda runs. Detailed fixes the
    /// partial-deposit continuum of electrons born near a crystal surface or
    /// dead-layer boundary (straight-line paths reach too far and never
    /// backscatter) and costs a little speed; FEP and total move by ~0.2% or
    /// less, so it is a spectrum-fidelity option. disable_moliere overrides it.
    ElectronTransport electron_transport = ElectronTransport::Fast;

    /// Electron-impact K-shell ionization in the Detailed walk: K x-rays from
    /// the EEDL cross section, emitted like brems photons, with their energy
    /// taken out of the local deposit (the stopping power already holds it).
    /// Restores the E0 - E_K escape lines of electrons near a surface. Needs
    /// ElectronTransport::Detailed; a spectrum-fidelity option.
    bool enable_impact_ionization = false;

    // --- Diagnostic flags for GEANT4 comparison ---

    /// Disable Molière multiple scattering in CSDA electron transport.
    /// All electrons use straight-line CSDA regardless of energy.
    bool disable_moliere = false;

    /// Disable bremsstrahlung emission in CSDA electron transport.
    /// Electrons lose energy only via collision stopping.
    bool disable_brems = false;

    /// Record per-interaction data for diagnostic histograms.
    /// Zero cost when false. Used by diag_interactions tool.
    bool record_interactions = false;

    /// FEP-only mode: end a history as soon as more than fep_window_keV has
    /// escaped the scoring volume for good (it can no longer be full-energy).
    /// A photon that merely LEAVES the scoring volume is followed on -- across
    /// a bore, or scattering back in from the housing it can still make the
    /// peak.  Used by EfficiencyCalculator to short-circuit non-FEP events.
    bool fep_only_mode = false;

    /// Disable the FEP early kill (for benchmarking only): fep_only_mode then
    /// transports every history to the end.
    bool disable_fep_early_kill = false;

    /// Force the photon's first interaction to occur inside the detector
    /// geometry (variance reduction). The pass-through branch is removed and
    /// the history carries weight = 1 - exp(-tau) in TransportResult::weight,
    /// where tau is the total optical depth along the entry ray. The first
    /// interaction point is sampled from the truncated exponential across
    /// segments; everything downstream is analog. Secondaries are never
    /// re-forced (the flag is cleared before any recursive transport).
    /// The optical depth covers the whole ray, beyond the scoring volume too
    /// (a photon can scatter back in).  Ignored where regions overlap (a
    /// negative dead layer): the sum over the trace's segments would count the
    /// overlap twice; those histories are analog.
    bool force_first_interaction = false;
};

/// Interaction types
enum class InteractionType : uint8_t {
    Photoelectric,
    Compton,
    Rayleigh,
    PairProduction
};

/// Per-interaction diagnostic record (only populated when config.record_interactions == true).
struct InteractionRecord {
    InteractionType type;
    Eigen::Vector3d position;
    double energy_before_keV;   ///< Photon energy before this interaction
    double energy_after_keV;    ///< Photon energy after (0 for PE, same for Rayleigh)
    double cos_theta;           ///< Cosine of scattering angle (1.0 for PE)
    bool in_scoring;            ///< Was this interaction in the scoring volume?
    int compton_scatter_index;  ///< 0-based index of Compton scatters (or # prior Comptons for PE)
};

/// Record of a K-vacancy fluorescence event (PE absorption, or a Compton
/// collision with enable_compton_fluorescence).
/// Only populated when config.record_interactions == true.
struct FluorescenceRecord {
    int element_Z = 0;              ///< Element where PE occurred
    bool was_k_shell = false;       ///< K-shell (true) or outer-shell (false) PE
    bool fluorescence_emitted = false; ///< Was a K-fluorescence X-ray emitted?
    double fluorescence_energy_keV = 0.0; ///< Energy of emitted X-ray (0 if Auger)
    bool fluorescence_escaped = false;    ///< Did the X-ray escape the scoring volume?
    double fluorescence_deposit_in_scoring = 0.0; ///< Energy deposited by X-ray in scoring (keV)
    bool from_compton = false;      ///< K vacancy left by a Compton collision, not PE
    /// EADL subshell that filled the K vacancy (0: Auger or no K vacancy);
    /// `k_line_family()` gives the x-ray's K-alpha / K-beta family.
    uint8_t filling_subshell = 0;
    bool from_impact = false;       ///< K vacancy from electron-impact ionization
};

/// Result of transporting a single photon through the detector.
struct TransportResult {
    double energy_deposited_scoring;   ///< Total energy deposited in scoring (active) volume (keV)
    double energy_deposited_total;     ///< Total energy deposited everywhere (keV)
    bool any_interaction_in_scoring;   ///< Did the photon interact at all in scoring volume?
    int num_compton_scatters;          ///< Number of Compton scatters in the crystal
    bool forced_absorption;            ///< Was the photon force-absorbed at N_max?

    /// History weight multiplier accumulated by biasing inside transport
    /// (currently only forced first interaction; always in (0, 1]).
    /// The caller must multiply this into the event weight before tallying.
    double weight = 1.0;

    // Exit state (always populated when photon escapes the geometry)
    bool escaped = false;                       ///< Did the photon exit the detector geometry?
    Eigen::Vector3d exit_position{0,0,0};       ///< Position at escape (world coords)
    Eigen::Vector3d exit_direction{0,0,0};      ///< Direction at escape (normalized)
    double exit_energy_keV = 0.0;               ///< Photon energy at escape (keV)

    /// Per-interaction records (only when config.record_interactions == true).
    std::vector<InteractionRecord> interactions;
    /// Energy of photon at escape (0 if absorbed). Only set when record_interactions == true.
    double escape_energy_keV = 0.0;

    /// Total electron kinetic energy that escaped the scoring volume (keV).
    /// Only set when config.record_interactions == true and enable_electron_csda == true.
    double electron_escape_keV = 0.0;

    /// Fluorescence records (only when config.record_interactions == true).
    std::vector<FluorescenceRecord> fluorescence_records;

    /// Secondary photon that escaped the detector geometry.
    /// Used by the Marinelli environmental bounce loop to recover escaped
    /// fluorescence X-rays, bremsstrahlung, and 511 keV annihilation gammas.
    struct EscapedPhoton {
        Eigen::Vector3d position;
        Eigen::Vector3d direction;
        double energy_keV;
    };

    /// All secondary photons that escaped the crystal during this transport.
    /// Populated at every recursive transport_photon() call site (fluorescence,
    /// bremsstrahlung, pair annihilation). Zero-cost when empty.
    std::vector<EscapedPhoton> escaped_secondaries;

    /// Fate of the first pair-production vertex and of the two annihilation
    /// photons it produced. Populated only when
    /// config.record_interactions == true, entirely from values the pair
    /// branch has already computed: no extra random draws are made and no
    /// branch outside the diagnostic guard is added, so transport results and
    /// the random-number stream are bit-identical when diagnostics are off.
    ///
    /// Only the first pair vertex of a history is described. A pair vertex
    /// inside an annihilation photon's own sub-history (possible only for an
    /// in-flight photon above 1022 keV) belongs to that sub-history.
    struct PairHistory {
        /// One annihilation photon of the first pair vertex.
        struct AnnihilationPhoton {
            double emitted_energy_keV = 0.0;
            double deposited_in_scoring_keV = 0.0;
            double exit_energy_keV = 0.0;
            bool escaped = false;
            /// Compton scattered in the scoring volume before leaving it.
            bool scattered_before_escape = false;
        };

        bool occurred = false;
        /// Pair conversion happened inside the scoring volume.
        bool in_scoring = false;
        /// Positron annihilated in flight, so the photon pair is not 511/511.
        bool annihilated_in_flight = false;
        /// Positron left the geometry before annihilating, so no photon pair
        /// was emitted (`annihilation` stays default).
        bool positron_escaped = false;
        /// Kinetic energy of the electron-positron pair, before escape (keV).
        double pair_kinetic_energy_keV = 0.0;
        /// Pair lepton kinetic energy deposited in the scoring volume (keV).
        double lepton_deposit_in_scoring_keV = 0.0;
        /// Bremsstrahlung energy emitted by the pair leptons (keV).
        double lepton_brems_energy_keV = 0.0;
        std::array<AnnihilationPhoton, 2> annihilation{};

        /// Number of annihilation photons that left the detector geometry.
        int escape_count() const
        {
            return (annihilation[0].escaped ? 1 : 0)
                 + (annihilation[1].escaped ? 1 : 0);
        }

        /// Did any annihilation photon Compton scatter in the scoring volume
        /// before escaping?
        bool any_scattered_escape() const
        {
            return annihilation[0].scattered_before_escape
                || annihilation[1].scattered_before_escape;
        }
    };

    PairHistory pair_history;
};

/// Transport a single photon through the detector geometry.
///
/// The photon enters the detector geometry at a known position and direction.
/// We track it through the path segments (which may include dead layer,
/// active crystal, and possibly bore hole gaps) until it:
///   - Is photoelectrically absorbed
///   - Escapes the geometry
///   - Is force-absorbed after N_max Compton scatters
///   - Drops below the minimum energy threshold
///
/// @param position      Current photon position (world coords)
/// @param direction     Current photon direction (normalized)
/// @param energy_keV    Photon energy in keV
/// @param geometry      The detector geometry
/// @param config        Transport configuration
/// @param rng           Random number generator
/// @return              Transport result with energy deposition info
TransportResult transport_photon(
    Eigen::Vector3d position,
    Eigen::Vector3d direction,
    double energy_keV,
    const Geometry& geometry,
    const TransportConfig& config,
    std::mt19937_64& rng);

/// A ray the caller has already traced through the geometry the photon is about
/// to be transported in: `segments` is Geometry::trace_ray() from the point
/// `t_position` cm BEHIND the photon's start position, along its direction.
/// (A source photon is traced from the source to find where it enters the
/// detector; that trace is also the photon's own first one.)
struct TracedRay {
    const std::vector<PathSegment>* segments = nullptr;
    double t_position = 0.0;
};

/// transport_photon() for a caller that already holds the trace of the
/// photon's ray: the transport starts from it instead of tracing the ray again.
/// The result is the same to rounding.
TransportResult transport_photon(
    Eigen::Vector3d position,
    Eigen::Vector3d direction,
    double energy_keV,
    const Geometry& geometry,
    const TransportConfig& config,
    std::mt19937_64& rng,
    const TracedRay& traced_ray);

/// Where and how a source photon arrives at the scoring volume in FEP-only
/// transport (fep_only_entry()).
struct FepOnlyEntry {
    /// Probability of not being absorbed (photoelectric, pair production) on the
    /// way in; the history carries it as a weight.  0 when the photon is lost.
    double weight = 0.0;
    Eigen::Vector3d position{0.0, 0.0, 0.0};   ///< entry point on the scoring volume
    Eigen::Vector3d direction{0.0, 0.0, 1.0};
    /// Its energy there: the start energy, less whatever Compton scatters on
    /// the way in took (always less than the full-energy window).
    double energy_keV = 0.0;
    bool reached_scoring = false;
    /// With the `ray` argument: how far along that ray the entry point is.
    double ray_t = 0.0;
};

/// FEP-only transport of a source photon through whatever lies between it and
/// the scoring volume (endcap, housing layers, dead layer).
///
/// Only a history that can still be full-energy is worth following, and on the
/// way in that leaves three things a photon can do:
///   - be absorbed (photoelectric, pair production): the history is over.  This
///     is not sampled; its probability is carried as `weight` (the expected
///     value, in place of a 0/1 outcome).
///   - Rayleigh scatter: no energy lost.  Sampled; the photon is re-traced from
///     the scatter point along its new direction.
///   - Compton scatter: sampled exactly as full transport samples it (bound
///     electron, Doppler broadening).  If the energy it has now lost outside the
///     scoring volume reaches the full-energy window the history cannot be
///     full-energy and ends there; otherwise it carries on, at its new energy
///     and direction -- a small-angle scatter in the housing still lands in the
///     peak, and full transport counts it.
/// So the photons that reach the scoring volume, with their weights, are the
/// ones full transport would deliver that can still make the peak.
///
/// `config` supplies the physics switches full transport uses (Rayleigh, pair
/// production, Doppler) and the window, fep_window_keV.
///
/// Needs geometry.regions_disjoint().  Where regions overlap (a negative dead
/// layer reaching into the housing) full transport steps a photon through the
/// overlap as one material while an electron walk finds itself in another, so
/// a Compton scatter "in the housing" there can still deposit its recoil in the
/// crystal; only full transport reproduces that, and EfficiencyCalculator gives
/// such histories full transport.
///
/// `ray`, if given, must hold the caller's Geometry::trace_ray() of the photon's
/// ray from `position` (so it is not traced again), and comes back holding the
/// trace of the flight the photon arrived on, the entry point FepOnlyEntry::ray_t
/// along it -- ready to hand to transport_photon() as a TracedRay.
FepOnlyEntry fep_only_entry(const Eigen::Vector3d& position,
                            const Eigen::Vector3d& direction,
                            double energy_keV,
                            const Geometry& geometry,
                            const TransportConfig& config,
                            std::mt19937_64& rng,
                            std::vector<PathSegment>* ray = nullptr);

/// Walk an electron (or positron) from `position` through the detector
/// geometry with the walk `config` selects (electron_transport,
/// disable_moliere, disable_brems).
ElectronDepositResult walk_electron(const Eigen::Vector3d& position,
                                    const Eigen::Vector3d& direction,
                                    double KE_keV,
                                    const Geometry& geometry,
                                    const TransportConfig& config,
                                    std::mt19937_64& rng,
                                    bool is_positron = false);

/// As above, for a caller that knows the region `position` is in: it spares the
/// walk the ray traces that would re-derive it (see ElectronStartRegion in
/// physics/ElectronCsda.h).  The result does not depend on it.
ElectronDepositResult walk_electron(const Eigen::Vector3d& position,
                                    const Eigen::Vector3d& direction,
                                    double KE_keV,
                                    const Geometry& geometry,
                                    const TransportConfig& config,
                                    std::mt19937_64& rng,
                                    bool is_positron,
                                    const ElectronStartRegion& start_region);

/// The two photons a positron annihilates into.
struct AnnihilationPair {
    std::array<double, 2> energy_keV{0.0, 0.0};
    std::array<Eigen::Vector3d, 2> direction{};
};

/// Sample the annihilation photons of a positron that came to the end of its
/// walk inside the geometry (a positron that escaped makes none).
///  - At rest: two back-to-back 511 keV photons on an isotropic axis.
///  - In flight with `residual_KE_keV` left: 2·mₑc² + residual_KE_keV split by
///    a sampled fraction, in two independent isotropic directions (continuum,
///    not a clean 511 pair; proper two-body boost kinematics are not modelled).
AnnihilationPair sample_annihilation_pair(bool in_flight, double residual_KE_keV,
                                          std::mt19937_64& rng);

} // namespace ceelo
