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

/// @file SourceGeometry.h
/// @brief Source self-attenuation and source-side shielding.
///
/// Models source material (fills the source volume) and concentric shielding
/// shells around the source. For point sources, shielding is spherical shells
/// (direction-independent path). For extended sources (cylindrical/rectangular),
/// shielding follows the source shape.

#include "materials/Material.h"

#include <Eigen/Core>
#include <vector>
#include <optional>
#include <random>
#include <cstddef>
#include <cstdint>

namespace ceelo {

/// One layer of the source's concentric stack - a core, the emitting shell, or
/// a shield.  They are all the same thing geometrically, and are stored in one
/// innermost-first list (SourceGeometry::layers()); "core" and "shield" name
/// only which side of the emitting layer a call to add_core()/add_shield() puts
/// one on.
///
/// Thicknesses (cm) are per local axis of the source shape:
///   - Point / Marinelli: uniform — tx == ty == tz; use scalar_thickness().
///   - Cylindrical: tx == ty = radial thickness, tz = end-cap thickness
///     (same on both end caps).
///   - Rectangular: tx, ty, tz = thickness on both +/- faces of each axis.
/// At least one component is > 0; individual components may be 0.
///
/// `dims` is the layer's OUTER boundary in the source's local frame, read per
/// shape exactly as the tracer reads it - Sphere: {radius, -, -}; Cylinder:
/// {radius, half_length, -}; Box: {hx, hy, hz}.  It is maintained by the
/// add_*/configure_* mutators so the ray march never has to re-derive it, and
/// it is what the GDML export emits.  Meaningless for Marinelli (an L-shaped
/// fill on absolute z-planes, which is not a concentric stack) and zero for a
/// point source's own layer.
struct SourceLayer {
    const Material* material;   ///< nullptr = a genuine non-attenuating void
    double tx;
    double ty;
    double tz;
    Eigen::Vector3d dims{0.0, 0.0, 0.0};

    bool is_uniform() const { return tx == ty && ty == tz; }
    double scalar_thickness() const { return tx; }  ///< Only valid when is_uniform()
};

/// Non-owning view of a contiguous run of layers, so the sub-ranges of the one
/// stack (e.g. "the shields") can be handed out without copying.
class LayerSpan {
public:
    LayerSpan() = default;
    LayerSpan(const SourceLayer* b, const SourceLayer* e) : begin_(b), end_(e) {}
    const SourceLayer* begin() const { return begin_; }
    const SourceLayer* end() const { return end_; }
    std::size_t size() const { return static_cast<std::size_t>(end_ - begin_); }
    bool empty() const { return begin_ == end_; }
    const SourceLayer& operator[](std::size_t i) const { return begin_[i]; }
private:
    const SourceLayer* begin_ = nullptr;
    const SourceLayer* end_ = nullptr;
};

/// Source geometry: source material + concentric shielding shells.
class SourceGeometry {
public:
    SourceGeometry() = default;

    /// Set the material filling the source volume (e.g., soil, water).
    void set_source_material(const Material* mat) {
        source_material_ = mat;
        if (!layers_.empty()) layers_[source_layer_index_].material = mat;
    }
    const Material* source_material() const { return source_material_; }

    /// Add a uniform shielding layer (innermost first). Valid for all shapes.
    void add_shield(const Material* mat, double thickness);

    /// Add a cylindrical-source shielding layer with independent radial and
    /// end-cap thicknesses (cm). The end thickness applies to both end caps.
    /// One (but not both) may be zero, e.g. (t_radial, 0) = side wall only.
    /// Only valid for cylindrical sources.
    void add_shield(const Material* mat, double t_radial, double t_end);

    /// Add a rectangular-source shielding layer with independent x/y/z
    /// thicknesses (cm), applied on both +/- faces of each axis. One or two
    /// may be zero (but not all three). Only valid for rectangular sources.
    void add_shield(const Material* mat, double t_x, double t_y, double t_z);

    /// The layers OUTSIDE the emitting one, innermost-first - what add_shield()
    /// appended, in the order it was appended.
    LayerSpan shields() const {
        if (layers_.empty()) return {};
        const SourceLayer* b = layers_.data() + source_layer_index_ + 1;
        return {b, layers_.data() + layers_.size()};
    }

    /// Add an attenuating layer INSIDE a hollow extended source - a "core".
    ///
    /// The mirror of add_shield(): shields grow outward from the source's outer
    /// surface, cores fill inward from its inner surface, so the two together
    /// describe a full concentric stack with the emitting shell somewhere in the
    /// middle. Cores never emit; they are attenuator only, and they do not
    /// change the source volume or any emission normalization.
    ///
    /// Layers are given OUTERMOST FIRST: the first call is the layer immediately
    /// inside the source shell. Thickness conventions are exactly add_shield()'s
    /// (uniform / radial+end / per-axis), but subtracted going inward. Requires
    /// a hollow extended source (configure_* with a nonzero inner extent); the
    /// summed core thicknesses may not exceed that inner extent. Any space left
    /// over at the centre stays a genuine non-attenuating void, which is how an
    /// air gap or an empty cavity is expressed.
    ///
    /// Before this existed the inner region of a hollow source was always a
    /// non-attenuating void, so a source shell around a dense core over-reported
    /// its efficiency: the far half of the shell was not shadowed by the core at
    /// all. Only ray tracing changes - see trace_source_segments().
    void add_core(const Material* mat, double thickness);

    /// Cylindrical-source core with independent radial and end thicknesses (cm).
    void add_core(const Material* mat, double t_radial, double t_end);

    /// Rectangular-source core with independent x/y/z thicknesses (cm).
    void add_core(const Material* mat, double t_x, double t_y, double t_z);

    /// The whole concentric stack, innermost-first: cores, then the emitting
    /// layer at source_layer_index(), then shields.  This is the geometry the
    /// ray march walks AND the geometry the GDML export emits, so the two
    /// cannot describe different scenes.  Meaningless for Marinelli, whose
    /// layers carry thicknesses only.
    const std::vector<SourceLayer>& layers() const { return layers_; }
    std::size_t source_layer_index() const { return source_layer_index_; }

    /// The layers INSIDE the emitting one, innermost-first (the reverse of the
    /// order add_core() was called in, which is outermost-first).  A leading
    /// unfilled cavity is NOT included - see has_attenuating_interior().
    LayerSpan cores() const {
        if (layers_.empty()) return {};
        const SourceLayer* b = layers_.data() + (has_center_void_ ? 1 : 0);
        return {b, layers_.data() + source_layer_index_};
    }

    /// Whether any attenuating layer sits inside the emitting one.  This is the
    /// gate that selects the ordered ray march over the legacy per-shape
    /// closed-form path, and it is read on EVERY trace_source_segments() call -
    /// including once per Moliere substep - so it is cached, never a scan.
    bool has_attenuating_interior() const { return has_attenuating_interior_; }

    /// Configure for a point source.
    void configure_point(const Eigen::Vector3d& position);

    /// Configure for a cylindrical extended source.
    /// @param inner_radius  Inner (bore) radius for a hollow/annular cylinder
    ///   (tube, pipe, ring). 0 = solid cylinder. The active material occupies the
    ///   annulus [inner_radius, radius]; the central bore is inactive, and
    ///   non-attenuating unless filled with add_core().
    /// @param inner_half_length  Half-length of the hollow region. Negative (the
    ///   default) means a through-bore, i.e. the same half-length as the source:
    ///   a pipe. A smaller value gives a closed inner cavity, which is what a
    ///   stack of nested cylinders needs. Ignored when inner_radius == 0.
    void configure_cylindrical(const Eigen::Vector3d& center, double radius,
                               double half_length, const Eigen::Matrix3d& rotation,
                               double inner_radius = 0.0,
                               double inner_half_length = -1.0);

    /// Configure for a rectangular extended source.
    /// @param inner_half_dims  Inner void half-dimensions for a hollow box
    ///   shell (crate, container wall). All-zero = solid box. The active
    ///   material occupies the outer box minus the inner box (both centered,
    ///   same rotation); the inner box is inactive, and non-attenuating unless
    ///   filled with add_core().
    ///   Must satisfy 0 <= inner < outer componentwise, or be all zero.
    void configure_rectangular(const Eigen::Vector3d& center,
                               const Eigen::Vector3d& half_dims,
                               const Eigen::Matrix3d& rotation,
                               const Eigen::Vector3d& inner_half_dims
                                   = Eigen::Vector3d::Zero());

    /// Configure for a spherical extended source.
    ///
    /// Outer radius first, matching configure_cylindrical() and
    /// EfficiencyCalculator::set_spherical_source(); the two radii used to be
    /// in opposite orders on either side of that boundary.
    /// @param outer_radius  Outer radius.
    /// @param inner_radius  Inner (void) radius for a hollow spherical shell.
    ///   0 = solid ball. The active material occupies the shell
    ///   [inner_radius, outer_radius]; the centre is inactive, and
    ///   non-attenuating unless filled with add_core().
    /// @param rotation  Stored for API symmetry; physically irrelevant for a
    ///   sphere (the volume is rotation-invariant).
    void configure_spherical(const Eigen::Vector3d& center, double outer_radius,
                             double inner_radius, const Eigen::Matrix3d& rotation);

    /// Configure for a Marinelli beaker source.
    /// All z-coordinates are absolute (in detector frame), pre-computed by
    /// EfficiencyCalculator from user-facing parameters relative to z_det_min.
    /// @param well_inner_radius  Inner radius of re-entrant well (cm)
    /// @param outer_radius       Outer radius of beaker body (cm)
    /// @param z_bk               Beaker well opening z (= z_det_min - endcap_to_beaker)
    /// @param z_we               Well end z (= z_det_min + well_depth)
    /// @param z_bot              Beaker bottom z (= z_bk - fill_height)
    void configure_marinelli(double well_inner_radius, double outer_radius,
                             double z_bk, double z_we, double z_bot);

    /// Compute transmission from an emission point through source material + shields.
    /// @param position   Photon emission point (detector frame)
    /// @param direction  Photon direction (normalized)
    /// @param energy_MeV Photon energy
    /// @return Transmission factor (0 to 1)
    double compute_transmission(const Eigen::Vector3d& position,
                                const Eigen::Vector3d& direction,
                                double energy_MeV) const;

    /// Point-source shortcut: direction-independent transmission (spherical shells).
    /// Does not include source material (point sources have no volume).
    double point_source_transmission(double energy_MeV) const;

    /// Outermost extent radius (for overlap checking).
    double outermost_extent_radius() const;

    /// Result of FEP-only source transmission with stochastic Rayleigh.
    struct SourceTransmissionResult {
        double weight;                  ///< Transmission weight (product of exp(-mu_no_rs * L))
        Eigen::Vector3d direction;      ///< May be modified by Rayleigh scatters
        Eigen::Vector3d exit_position;  ///< 3D point where photon exits outermost shield
    };

    /// Compute transmission through source material + shields with stochastic Rayleigh.
    /// Same as compute_transmission() but treats Rayleigh elastically: weights by
    /// exp(-mu_no_rs * path) and stochastically applies Rayleigh direction changes.
    SourceTransmissionResult compute_transmission_fep_only(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double energy_MeV,
        std::mt19937_64& rng) const;

    /// A secondary photon produced in source material (e.g., 511 keV from PP).
    struct SourceSecondaryPhoton {
        enum class Origin : std::uint8_t {
            Unknown,
            PairAnnihilation,
            PairAnnihilationInFlight,
            PhotoelectronBrems,
            ComptonElectronBrems,
            PairElectronBrems,
            PrimaryElectronBrems,
            SecondaryElectronBrems,
            RadioactiveBetaBrems,
            ConversionElectronBrems,
            PrimaryPositronAnnihilation,
            PrimaryPositronAnnihilationInFlight,
            Fluorescence,
            ImpactIonization   ///< K x-ray from electron-impact ionization
        };

        /// Exit phase-space coordinates for transported photons. The
        /// `created_brems_photons` diagnostic uses the creation coordinates
        /// instead, before photon transport.
        Eigen::Vector3d position;
        Eigen::Vector3d direction;
        double energy_keV;          ///< Photon energy
        Origin origin = Origin::Unknown;
        std::uint16_t compton_interactions = 0;
        std::uint16_t rayleigh_interactions = 0;
        bool pair_history = false;
    };

    /// A Compton recoil electron that escaped source material toward the detector.
    /// Produced when source_electron_enabled_ is true and the electron passes
    /// geometric + range filtering (energy > 50 keV, aimed at detector, CSDA range
    /// sufficient to traverse remaining source + wall material).
    struct SourceElectron {
        Eigen::Vector3d position;   ///< Exit position (just past source geometry boundary)
        Eigen::Vector3d direction;  ///< Electron direction
        double energy_keV;          ///< Residual KE at exit (after CSDA through source + wall)
        /// A pair-production positron (walked as one): it still has to
        /// annihilate wherever it stops in the detector.
        bool is_positron = false;
    };

    /// Result of full MC transport through source material + shielding.
    struct SourceFullTransportResult {
        struct TruthLabels {
            std::uint16_t photoelectric_interactions = 0;
            std::uint16_t compton_interactions = 0;
            std::uint16_t rayleigh_interactions = 0;
            std::uint16_t pair_production_interactions = 0;
            bool pair_history = false;
        };

        bool survived;              ///< Photon not absorbed
        Eigen::Vector3d position;   ///< Exit position
        Eigen::Vector3d direction;  ///< Exit direction (may have changed)
        double energy_keV;          ///< Exit energy (may have decreased from Compton)

        /// Secondary photons that exited the source geometry: 511 keV
        /// annihilation gammas from PP, and bremsstrahlung from electrons
        /// stopping in source material/shielding.
        std::vector<SourceSecondaryPhoton> secondaries;

        /// Compton recoil electrons that escaped source material toward the detector.
        /// Only populated when source electron transport is enabled.
        std::vector<SourceElectron> source_electrons;

        /// True if the photon underwent ANY interaction (Compton, PE, PP, or
        /// Rayleigh) in the source geometry. False means the photon exited
        /// with its original direction and energy and produced no
        /// secondaries/electrons (the "unscattered" event class).
        bool interacted = false;

        /// Product of angular importance-sampling weight factors from
        /// Compton-angle biasing (see ComptonBiasConfig). 1.0 when biasing
        /// is off. Must be multiplied into the EVENT weight by the caller
        /// (one weight per event, applied once at the tally).
        double bias_weight = 1.0;

        /// Opt-in transport truth. All fields remain zero when diagnostics are
        /// disabled. Updating these counters consumes no random numbers.
        TruthLabels truth;
    };

    /// Enable component truth labels for source-escape research campaigns.
    /// Disabled by default; the analog transport and RNG stream are unchanged.
    void set_record_truth_labels(bool enable) {
        record_truth_labels_ = enable;
    }
    bool record_truth_labels() const { return record_truth_labels_; }

    /// Enable bound-electron Doppler broadening for Compton collisions in
    /// source material and shielding. Disabled by default so existing
    /// efficiency calculations and RNG streams remain unchanged; the
    /// FullSpecApprox source-escape campaign enables it explicitly.
    void set_compton_doppler_enabled(bool enable) {
        compton_doppler_enabled_ = enable;
    }
    bool compton_doppler_enabled() const {
        return compton_doppler_enabled_;
    }

    /// Compton-angle mixture biasing for the primary photon's first few
    /// Compton vertices in the source geometry: the scatter direction is
    /// sampled from
    ///   q(w) = (1-gamma) * p_analog(w) + gamma * 1[w in detector cone]/Omega_d
    /// where p_analog is the KN x S(x,Z) angular density on the sphere and
    /// the cone subtends the detector bounding sphere from the scatter
    /// point. The event weight gains p/q <= 1/(1-gamma) per biased vertex.
    /// Unbiased (path-space importance sampling); feeds the scattered-in
    /// component of total efficiency. Applied only to the primary photon
    /// (never to annihilation/brems recursion) and never for Marinelli.
    /// Requires set_detector_bounds().
    struct ComptonBiasConfig {
        double cone_fraction = 0.0;   ///< gamma in [0, 0.9]; 0 = disabled
        /// Bias only the first K Compton vertices. K = 1 keeps every
        /// angular-norm evaluation at the (constant) primary energy, where
        /// it is cached — later vertices have continuously varying energies
        /// whose per-call norm quadrature would dominate the vertex cost.
        int max_biased_vertices = 1;
    };
    void set_compton_bias(const ComptonBiasConfig& cfg) { compton_bias_ = cfg; }
    const ComptonBiasConfig& compton_bias() const { return compton_bias_; }

    /// Probability that a photon emitted at `position` along `direction`
    /// crosses the entire source geometry with ZERO interactions:
    ///   T = exp(-sum_seg mu_total * length)
    /// over trace_source_segments(), with the same unmasked mu_total the
    /// analog sampler in transport_source_photon() uses (including
    /// Rayleigh), so T is exactly P(interacted == false) for that sampler.
    /// Used by the two-stream estimator's direct stream.
    ///
    /// @param path_cm  Optional out: total geometric path length (cm)
    ///                 through the source geometry along the ray (for air
    ///                 attenuation bookkeeping).
    double no_interaction_probability(const Eigen::Vector3d& position,
                                      const Eigen::Vector3d& direction,
                                      double energy_keV,
                                      double* path_cm = nullptr) const;

    /// A photon leaving the source geometry, as fep_only_scattered_walk()
    /// delivers it.
    struct FepSourceWalk {
        /// Expected-value weight of the history; 0 when it cannot be full-energy.
        double weight = 0.0;
        Eigen::Vector3d position{0.0, 0.0, 0.0};   ///< where it leaves the source geometry
        Eigen::Vector3d direction{0.0, 0.0, 1.0};
        /// The start energy, less what in-window Compton scatters took.
        double energy_keV = 0.0;
    };

    /// FEP-only transport (EfficiencyCalculator::enable_fep_only_mode) counts
    /// the photons that leave the source still in the full-energy window in two
    /// parts: those that cross it without interacting (no_interaction_probability)
    /// and those that scatter on the way out -- Rayleigh, or Compton costing less
    /// than the window -- and leave in a new direction.  This follows one photon
    /// of the second part:
    ///   - its first interaction is forced to be a scatter on the emission ray
    ///     (weight 1 - exp(-tau_scatter)); later scatters are sampled;
    ///   - photoabsorption and pair production are not sampled but carried as
    ///     weight exp(-mu_absorb * path) over every path it travels;
    ///   - each scatter turns it, and it is re-traced from there; a Compton
    ///     scatter that brings its loss to `fep_window_keV` or more ends the
    ///     history (weight 0).
    /// Unbiased for that part from any emission direction, so the caller samples
    /// emission over the whole sphere: what reaches the detector includes photons
    /// emitted away from it and turned back.
    FepSourceWalk fep_only_scattered_walk(const Eigen::Vector3d& position,
                                          const Eigen::Vector3d& direction,
                                          double energy_keV,
                                          double fep_window_keV,
                                          std::mt19937_64& rng) const;

    /// Full analog MC transport through source material + shielding.
    /// Tracks the photon through source material and concentric shielding shells,
    /// handling PE absorption, Compton scattering (with energy loss), and Rayleigh
    /// scattering (direction change only). After any scatter, re-traces from the
    /// new position/direction.
    ///
    /// @param position   Photon emission point (detector frame)
    /// @param direction  Photon direction (normalized)
    /// @param energy_keV Photon energy in keV
    /// @param rng        Random number generator
    /// @return           Transport result with survived flag, exit position/direction/energy
    SourceFullTransportResult transport_source_photon(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double energy_keV,
        std::mt19937_64& rng) const;

    /// Result of transporting a primary electron or positron born inside the
    /// source geometry. Escaped photons and escaped charged particles are kept
    /// as separate measures: `photons` contains only bremsstrahlung,
    /// annihilation, and photon-transport descendants.
    struct SourcePrimaryElectronResult {
        /// Brems photons at creation, before source photon transport. Populated
        /// only when truth-label recording is enabled, so normal efficiency
        /// transport has no diagnostic allocation or tally overhead.
        std::vector<SourceSecondaryPhoton> created_brems_photons;
        std::vector<SourceSecondaryPhoton> photons;
        bool escaped = false;
        SourceElectron escaped_electron;
        double traversed_gcm2 = 0.0;
        Eigen::Vector3d stop_position{0.0, 0.0, 0.0};
        bool annihilated_in_flight = false;
        double residual_KE_at_annih_keV = 0.0;
    };

    /// Transport an independently supplied electron/positron source through
    /// source material and shielding. This is the public entry point used for
    /// beta-decay and internal-conversion electrons; it does not depend on the
    /// detector-directed source-electron efficiency switch.
    ///
    /// `brems_origin` labels bremsstrahlung photons produced by the primary
    /// charged particle. Photon descendants retain their own physical origin.
    SourcePrimaryElectronResult transport_source_electron(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double kinetic_energy_keV,
        std::mt19937_64& rng,
        bool is_positron = false,
        SourceSecondaryPhoton::Origin brems_origin =
            SourceSecondaryPhoton::Origin::PrimaryElectronBrems) const;

    /// Result of checking whether a photon from outside can re-enter the
    /// Marinelli water volume (e.g., after exiting the crystal).
    struct MarinelliReentryInfo {
        bool can_reenter = false;
        double distance_to_water = 0.0;       ///< Distance from pos to water entry
        double wall_path = 0.0;               ///< Path through beaker wall (0 if no wall, e.g., well opening)
        Eigen::Vector3d water_entry_pos{0,0,0}; ///< Position at water entry (just inside water)
    };

    /// Check if a photon from outside the Marinelli water can re-enter.
    /// Computes the nearest intersection with the water boundary, accounting
    /// for beaker wall traversal. Used for environmental re-scattering loop.
    MarinelliReentryInfo compute_marinelli_reentry(
        const Eigen::Vector3d& pos, const Eigen::Vector3d& dir) const;

    /// Set detector bounding geometry for source electron filtering.
    /// Called by EfficiencyCalculator after detector configuration.
    void set_detector_bounds(double det_radius, double det_z_min, double det_z_max);

    /// Enable/disable source electron transport (Compton recoil electrons
    /// from source material tracked through source geometry toward detector).
    void set_source_electron_transport(bool enable) { source_electron_enabled_ = enable; }

    /// Set minimum electron KE threshold (keV) for source electron tracking.
    void set_source_electron_threshold(double keV) { source_electron_threshold_keV_ = keV; }

    /// Enable/disable bremsstrahlung from electrons (Compton recoil,
    /// photoelectron, pair e+/e-) slowing down in source material/shielding.
    /// Brems photons are transported through the remaining source geometry and
    /// survivors join SourceFullTransportResult::secondaries. Default on
    /// (physics, not variance reduction); the off switch is for A/B
    /// quantification.
    void set_source_brems(bool enable) { source_brems_enabled_ = enable; }
    bool source_brems_enabled() const { return source_brems_enabled_; }

    /// Track pair-production positrons to rest/escape and include in-flight
    /// annihilation (default on). A positron that escapes the source geometry
    /// emits no source annihilation photons; with source-electron transport on
    /// it is handed to the detector as a SourceElectron with is_positron set.
    /// Off annihilates every positron at rest at the pair vertex (A/B only).
    void set_source_positron_transport(bool enable) {
        source_positron_transport_enabled_ = enable;
    }
    bool source_positron_transport_enabled() const {
        return source_positron_transport_enabled_;
    }

    /// Emit the K x-ray of a photoelectric K-shell vacancy in source material
    /// and shields (default on), transported through the remaining source
    /// geometry like the other secondaries (Origin::Fluorescence). It changes
    /// total efficiency and the spectrum of high-Z sources and shields, never
    /// the FEP of the emitted line. Off deposits the binding energy locally
    /// (A/B only).
    void set_source_fluorescence(bool enable) { source_fluorescence_enabled_ = enable; }
    bool source_fluorescence_enabled() const { return source_fluorescence_enabled_; }

    /// Emit electron-impact ionization K x-rays from electrons and positrons
    /// in source material and shields (Origin::ImpactIonization), from the
    /// EEDL K-shell cross section (Z <= 92): per step of a walked electron,
    /// and over the whole slowing-down at the birth point of one that is not
    /// walked. Off by default; spectrum fidelity and the full-spectrum
    /// campaigns turn it on.
    void set_source_impact_ionization(bool enable) { source_impact_ionization_enabled_ = enable; }
    bool source_impact_ionization_enabled() const { return source_impact_ionization_enabled_; }

    /// Include coherent (Rayleigh) scattering in source material and shields.
    /// Enabled by default to preserve the general CeeLo transport behavior.
    /// FullSpecApprox far-field source campaigns disable it because the v1
    /// centered-sphere kernel treats elastic angular redistribution as
    /// cancelling in the angle-integrated far field.
    void set_rayleigh_enabled(bool enable) { rayleigh_enabled_ = enable; }
    bool rayleigh_enabled() const { return rayleigh_enabled_; }

    /// Enable/disable geometric pre-check (electron ray must hit detector bounding cylinder).
    void set_source_electron_geom_check(bool enable) { source_electron_geom_check_ = enable; }

    /// Whether any source material, shields or cores are configured.
    bool has_source_effects() const {
        return source_material_ != nullptr || !shields().empty()
               || has_attenuating_interior_;
    }

    bool is_configured() const { return configured_; }

    // Shape query for GDML export.
    enum class Shape { Point, Cylindrical, Rectangular, Marinelli, Sphere };
    Shape shape() const { return shape_; }

    // Accessors for GDML export.
    const Eigen::Vector3d& point_position() const { return point_position_; }
    const Eigen::Vector3d& cyl_center() const { return cyl_center_; }
    double cyl_radius() const { return cyl_radius_; }
    double cyl_inner_radius() const { return cyl_inner_r_; }
    double cyl_inner_half_length() const { return cyl_inner_half_length_; }
    double cyl_half_length() const { return cyl_half_length_; }
    const Eigen::Vector3d& rect_center() const { return rect_center_; }
    const Eigen::Vector3d& rect_half_dims() const { return rect_half_dims_; }
    const Eigen::Vector3d& rect_inner_half_dims() const { return rect_inner_half_dims_; }
    const Eigen::Vector3d& sphere_center() const { return sphere_center_; }
    double sphere_inner_radius() const { return sphere_inner_r_; }
    double sphere_radius() const { return sphere_radius_; }

    // Marinelli accessors (absolute z-coordinates in detector frame).
    double marinelli_well_inner_radius() const { return marinelli_well_r_; }
    double marinelli_outer_radius() const { return marinelli_outer_r_; }
    double marinelli_z_bk() const { return marinelli_z_bk_; }   ///< Beaker well opening z
    double marinelli_z_we() const { return marinelli_z_we_; }   ///< Well end z
    double marinelli_z_bot() const { return marinelli_z_bot_; } ///< Beaker bottom z

private:
    /// The source's whole concentric stack, INNERMOST-FIRST: one ordering, one
    /// representation.  Layer i fills the region between layer (i-1)'s dims and
    /// its own.  Entry `source_layer_index_` is the single emitting layer;
    /// everything below it came from add_core(), everything above from
    /// add_shield().  A leading entry with a null material is an unfilled
    /// cavity, kept in the list so the ray march can charge it zero attenuation
    /// while still counting its along-ray distance.
    ///
    /// This replaced three separate descriptions (an outermost-first core list,
    /// the source material, and an innermost-first shield list) that had to be
    /// stitched together on every ray.  Storing the stitched form instead is
    /// what lets the tracer and the GDML export read the SAME geometry.
    std::vector<SourceLayer> layers_;
    std::size_t source_layer_index_ = 0;

    /// Cached: is any layer below source_layer_index_ attenuating?  See
    /// has_attenuating_interior().  Set once by add_core(); never recomputed by
    /// scanning, because it is read per Moliere substep.
    bool has_attenuating_interior_ = false;

    /// Whether layers_[0] is an unfilled central cavity.
    bool has_center_void_ = false;

    /// Authoritative source material.  Mirrored into layers_[source_layer_index_]
    /// so the stack is self-contained for the tracer and the export, but kept
    /// here too because set_source_material() may be called before configure_*().
    const Material* source_material_ = nullptr;

    bool configured_ = false;

    // Bremsstrahlung from electrons stopping in source material/shielding
    bool source_brems_enabled_ = true;
    bool source_positron_transport_enabled_ = true;
    bool source_fluorescence_enabled_ = true;
    bool source_impact_ionization_enabled_ = false;
    bool record_truth_labels_ = false;
    bool rayleigh_enabled_ = true;
    bool compton_doppler_enabled_ = false;

    // Source electron transport
    bool source_electron_enabled_ = false;
    double source_electron_threshold_keV_ = 50.0;
    bool source_electron_geom_check_ = false;
    double det_bound_radius_ = 0.0;
    double det_bound_z_min_ = 0.0;
    double det_bound_z_max_ = 0.0;

    // Compton-angle mixture biasing (primary photon only)
    ComptonBiasConfig compton_bias_;

    /// transport_source_photon() body. bias_budget = number of Compton
    /// vertices that may still be angle-biased; the public entry point
    /// passes compton_bias_.max_biased_vertices (0 when disabled or
    /// Marinelli), recursive calls for annihilation gammas and brems
    /// photons always pass 0.
    SourceFullTransportResult transport_source_photon_impl(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double energy_keV,
        std::mt19937_64& rng,
        int bias_budget) const;

    Shape shape_ = Shape::Point;

    // Point source
    Eigen::Vector3d point_position_{0, 0, 0};

    // Cylindrical source
    Eigen::Vector3d cyl_center_{0, 0, 0};
    double cyl_radius_ = 0.0;
    double cyl_inner_r_ = 0.0;   ///< Inner bore radius (0 = solid); annular when > 0
    /// Inner half-length of the hollow region.  Equal to cyl_half_length_ for a
    /// through-bore (a pipe, which is what configure_cylindrical() gives), and
    /// SHORTER for a closed inner cavity - which is how a stack of nested
    /// cylinders (InterSpec's shielding model nests in radius AND length) is
    /// expressed.  Only meaningful when cyl_inner_r_ > 0.
    double cyl_inner_half_length_ = 0.0;
    double cyl_half_length_ = 0.0;
    Eigen::Matrix3d cyl_rotation_ = Eigen::Matrix3d::Identity();

    // Rectangular source
    Eigen::Vector3d rect_center_{0, 0, 0};
    Eigen::Vector3d rect_half_dims_{0, 0, 0};
    Eigen::Vector3d rect_inner_half_dims_{0, 0, 0};  ///< Inner void half-dims (all-zero = solid); box shell when > 0
    Eigen::Matrix3d rect_rotation_ = Eigen::Matrix3d::Identity();

    // Spherical source
    Eigen::Vector3d sphere_center_{0, 0, 0};
    double sphere_inner_r_ = 0.0;  ///< Inner void radius (0 = solid ball); shell when > 0
    double sphere_radius_ = 0.0;   ///< Outer radius
    Eigen::Matrix3d sphere_rotation_ = Eigen::Matrix3d::Identity();

    // Marinelli beaker (absolute z-coordinates in detector frame)
    double marinelli_well_r_ = 0.0;   ///< Inner radius of re-entrant well
    double marinelli_outer_r_ = 0.0;  ///< Outer radius of beaker body
    double marinelli_z_bk_ = 0.0;     ///< Beaker well opening z
    double marinelli_z_we_ = 0.0;     ///< Well end z (= z_det_min + well_depth)
    double marinelli_z_bot_ = 0.0;    ///< Beaker bottom z (= z_bk - fill_height)

    /// Test if a point is inside the Marinelli L-shaped sample volume.
    bool is_inside_marinelli(const Eigen::Vector3d& pos) const;

    /// Which surface a photon exits through in the Marinelli volume.
    enum class MarinelliExitSurface {
        OuterCylinder,  ///< Side wall (r = outer_r)
        WellWall,       ///< Well inner wall (r = well_r)
        Bottom,         ///< Bottom plane (z = z_bot)
        Top,            ///< Top of ring (z = z_we)
        WellOpening,    ///< Open top (z = z_bk, r < well_r) — no beaker wall
        None            ///< Fallback (shouldn't happen)
    };

    /// Exit info from Marinelli boundary: distance and which surface.
    struct MarinelliExitInfo {
        double distance;
        MarinelliExitSurface surface;
    };

    /// Distance from a point inside the Marinelli volume to exit boundary.
    double marinelli_boundary_distance(const Eigen::Vector3d& pos,
                                       const Eigen::Vector3d& dir) const;

    /// Distance + exit surface from a point inside the Marinelli volume.
    MarinelliExitInfo marinelli_exit_info(const Eigen::Vector3d& pos,
                                          const Eigen::Vector3d& dir) const;

    /// Compute angle correction factor for beaker wall at exit surface.
    /// Returns 0.0 if photon exits through well opening (no wall) or is outside sample.
    /// Otherwise returns 1/|cos(incidence)| capped at 20 (grazing incidence limit).
    double marinelli_wall_factor(const Eigen::Vector3d& position,
                                  const Eigen::Vector3d& direction) const;

    /// Path through source material from emission point to boundary.
    double source_material_path(const Eigen::Vector3d& position,
                                const Eigen::Vector3d& direction) const;

public:
    /// Exact (or conservatively under-estimated) distance from an interior
    /// point to the nearest point of the source geometry's OUTER boundary
    /// (source material + shield envelope). Used to cheaply rule out charged-
    /// particle escape: a particle whose CSDA range is shorter than this distance
    /// cannot reach the boundary in any direction (straight-line displacement
    /// <= path length <= range). Returns a value <= the true distance, so a
    /// `range < min_distance_to_boundary` test never wrongly concludes "cannot
    /// escape". Public so the cascade β⁺ positron containment fast-path
    /// (EfficiencyCalculator) can reuse it.
    ///
    /// @param include_shields  When true, measures to the outer shield surface
    ///   (the source-geometry boundary). When false, measures to the
    ///   source-material surface only (the material/shield interface) — used to
    ///   test whether an electron born in the source material stays within it.
    ///   Returns 0.0 for Point (no material volume) when false.
    double min_distance_to_boundary(const Eigen::Vector3d& position,
                                    bool include_shields = true) const;

    /// Conservative clearance from `position` to the nearest boundary of the
    /// connected region occupied by `material`.
    ///
    /// Returns zero when that proof is not cheap (for example, a particle born
    /// in a shield layer of a multi-material geometry), which simply selects
    /// the full charged-particle geometry walk.
    double min_distance_within_material(
        const Eigen::Vector3d& position,
        const Material& material) const;

    /// A segment through a single material layer (for source transport).
    struct SourcePathSegment {
        const Material* material;
        double length;  ///< Path length through this segment (cm)
    };

    /// Build path segments through source material + shielding from a given
    /// position/direction. Used by transport_source_photon() and by
    /// ElectronCsda::walk_in_source_geometry().
    std::vector<SourcePathSegment> trace_source_segments(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double energy_keV) const;

    /// Reusable-output overload of trace_source_segments: fills `out` (cleared
    /// first) instead of heap-allocating a fresh vector per call. `max_segments`
    /// stops the trace once that many segments have been recorded — the Molière
    /// source-escape walk (ElectronCsda::walk_in_source_geometry) passes 1, since
    /// it needs only the first (current material + distance to next interface)
    /// segment and must not pay to trace downstream shells every substep.
    /// Bit-identical to the by-value form: the first `max_segments` segments are
    /// produced by exactly the same arithmetic in the same order (this function
    /// makes no RNG draws).
    void trace_source_segments(
        const Eigen::Vector3d& position,
        const Eigen::Vector3d& direction,
        double energy_keV,
        std::vector<SourcePathSegment>& out,
        std::size_t max_segments = SIZE_MAX) const;

private:
    /// Ordered ray march through the whole concentric stack (cores, source
    /// shell, shields).  Used INSTEAD of the per-layer loops whenever an
    /// attenuating interior is present, because it makes segment ORDER matter -
    /// see the comment on trace_concentric() in the .cpp.  Appends to `out`
    /// (which the caller has cleared) and honours `max_segments`.
    void trace_cored_segments(const Eigen::Vector3d& position,
                              const Eigen::Vector3d& direction,
                              std::vector<SourcePathSegment>& out,
                              std::size_t max_segments) const;

    /// Seed the layer stack the first time a shape is configured, then size it.
    /// A re-configure keeps any layers already added and just re-sizes them.
    void init_layer_stack();

    /// The emitting shell's cavity / outer dims for the current shape, in the
    /// per-shape meaning SourceLayer::dims has.  Zero for Point and Marinelli.
    Eigen::Vector3d shape_inner_dims() const;
    Eigen::Vector3d shape_outer_dims() const;

    /// Recompute every layer's `dims` (and the central void) from the shape's
    /// current dimensions plus the layers' own thicknesses.  THE one place dims
    /// are derived: every mutator ends by calling it, so re-configuring a shape
    /// after layers have been added re-sizes them instead of silently keeping
    /// stale boundaries.
    void rebuild_layer_dims();

    /// The layer thickness triple, read in the per-shape meaning `dims` has.
    Eigen::Vector3d layer_delta(const SourceLayer& l) const;

    /// Append `layer` outside the current outermost one (add_shield).
    void push_shield_layer(SourceLayer layer);

    /// Insert `layer` immediately inside the emitting one (add_core).
    void push_core_layer(SourceLayer layer);

    /// How many layers below the emitting one came from add_core().  With
    /// has_center_void_ this fixes the whole stack layout, so rebuild can
    /// re-derive source_layer_index_ rather than track it through edits.
    std::size_t n_core_layers_ = 0;
};

} // namespace ceelo
