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

/// @file Geometry.h
/// @brief Detector geometry definitions and ray-tracing interface.
///
/// The geometry consists of:
///   1. A detector crystal (cylinder or box), optionally with a bore hole
///   2. A dead layer (innermost non-scoring shell, same material as detector)
///   3. N attenuator layers (concentric shells around the detector)
///
/// ---------------------------------------------------------------------------
/// FRAME AND DISTANCE CONVENTIONS -- read this before touching anything that
/// computes a distance.  Getting these confused does not crash; it silently
/// biases every efficiency, and only shows up against external truth.
///
///   * The CRYSTAL FRAME is the one frame this file works in. The z-axis is the
///     symmetry axis; the CRYSTAL SOLID's front face is at z = 0 and its back
///     face at z = L. A source in front of the detector is at NEGATIVE z.
///
///   * The DEAD LAYER IS CARVED OUT OF THE INSIDE of that solid. It does not
///     move the crystal face and it does not grow the crystal: with a dead
///     layer the solid still spans [0, L] and radius R, while the ACTIVE
///     (scoring) volume shrinks to [t_front, L - t_back] and radius R - t_side.
///     So the front of the crystal is always z = 0; the front of the ACTIVE
///     volume is z = t_front. These are different planes -- say which you mean.
///
///   * ATTENUATOR SHELLS are the only thing that sits in FRONT of the crystal.
///     Each extends its front thickness toward negative z, so the outermost
///     front surface (the "endcap front") is at z = -sum(front thicknesses).
///     The dead layer contributes NOTHING to that sum.
///
/// GeometryDescriptor::endcap_front_offset_cm() is the one place that converts
/// between the endcap-front datum and this frame; see the warning on it.
/// ---------------------------------------------------------------------------

#include <Eigen/Core>
#include <array>
#include <vector>
#include <cmath>
#include <cstdint>
#include <cassert>
#include <optional>
#include <limits>
#include <string>
#include <algorithm>

namespace ceelo {

class Material; // Forward declaration

/// Shape type for the detector
enum class DetectorShape : uint8_t {
    Cylinder,
    Box
};

/// ---------------------------------------------------------------------------
/// CRYSTAL DIMENSION CONVENTION -- stated here, and only here.  Every other
/// header points at this block rather than restating it; a restatement is how
/// VirtualDepthFit came to simulate a crystal half the length it advertised.
///
///   * TRANSVERSE extents are HALVES: a cylinder's radius, a box's half-width
///     and half-height.
///   * The AXIAL extent is the FULL crystal length, face (z = 0) to back
///     (z = L) -- NOT a half-length.
///
/// So a 3"x3" NaI is CylinderDims{ 3.81, 7.62 }, and a 1 x 1 x 0.5 cm CZT slab
/// is BoxDims{ 0.5, 0.5, 0.5 }.
///
/// The mix is deliberate: it is what the ray tracers want (intersect_box takes
/// transverse half-extents and absolute z bounds), and it is serialized into
/// GeometryDescriptor::dimensions_cm and thus into every response file ever
/// written.  Do NOT "unify" it -- that silently invalidates stored responses
/// for no physics gain.
///
/// SOURCES are a separate, self-consistent convention: they are half-extents
/// throughout (set_cylindrical_source's half_length, set_rectangular_source's
/// half_dims), and InterSpec's ShieldingInfo::m_dimensions matches them.  A
/// crystal is measured face to back; a source is centred on a point.  That
/// asymmetry is intentional too.
/// ---------------------------------------------------------------------------

/// Cylindrical crystal dimensions.  See CRYSTAL DIMENSION CONVENTION above.
struct CylinderDims {
    double radius_cm = 0.0;       ///< HALF the crystal diameter
    double full_length_cm = 0.0;  ///< FULL length along z, crystal face to back
};

/// Box crystal dimensions.  See CRYSTAL DIMENSION CONVENTION above.
struct BoxDims {
    double half_x_cm = 0.0;       ///< HALF the crystal width
    double half_y_cm = 0.0;       ///< HALF the crystal height
    double full_length_cm = 0.0;  ///< FULL length along z, crystal face to back
};

/// The serialized `dimensions_cm` layout for these dimensions.
inline std::vector<double> to_dimensions_vector(const CylinderDims& d) {
    return {d.radius_cm, d.full_length_cm};
}

inline std::vector<double> to_dimensions_vector(const BoxDims& d) {
    return {d.half_x_cm, d.half_y_cm, d.full_length_cm};
}

/// Decode a serialized `dimensions_cm`.  Callers that may hold user or file
/// input should consult GeometryDescriptor::problems() first -- these only
/// assert, matching set_detector_from_dimensions_vector().
inline CylinderDims cylinder_dims_from_vector(const std::vector<double>& v) {
    assert(v.size() >= 2);
    return CylinderDims{v[0], v[1]};
}

inline BoxDims box_dims_from_vector(const std::vector<double>& v) {
    assert(v.size() >= 3);
    return BoxDims{v[0], v[1], v[2]};
}

/// Result of a ray intersection with a single geometric primitive.
struct RayHit {
    double t_enter;  ///< Parameter along ray where it enters the shape
    double t_exit;   ///< Parameter along ray where it exits the shape

    bool valid() const {
        return t_enter < t_exit
            && t_exit > 0.0;
    }

    double length() const {
        return t_exit - std::max(t_enter, 0.0);
    }
};

/// A segment of a ray through a specific material region.
struct PathSegment {
    double t_start;         ///< Start parameter along ray (from ray origin)
    double t_end;           ///< End parameter along ray
    const Material* material;  ///< Material in this segment (nullptr = vacuum)
    bool is_scoring;        ///< True if this is the active detector volume

    double length() const { return t_end - t_start; }
};

/// Configuration for a bore hole (coaxial HPGe).
struct BoreHoleConfig {
    double radius;    ///< Bore radius in cm
    double depth;     ///< Bore depth from back face in cm
    bool rounded_tip = false;  ///< Hemispherical closed end (round-tipped drill)
                               ///< instead of a flat bottom; the stated depth is
                               ///< kept, so the hemisphere's apex sits at the
                               ///< same z the flat bottom would.
};

/// The bore must stay inside the crystal wall over its whole depth.  With a
/// bulletized front edge the crystal narrows to `radius - bullet_radius` near
/// the front face, so a deep enough bore can be admissible against the full
/// radius and still be wider than the crystal where it ends.
///
/// Lives here rather than in RayTrace.cpp so Geometry::set_bore_hole,
/// Geometry::set_bullet_radius and GeometryDescriptor::problems() all decide
/// admissibility with one implementation instead of drifting copies.
inline bool bore_fits(double bore_radius, double bore_depth,
                      double radius, double length, double bullet_radius) {
    if (bore_radius >= radius) return false;
    if (bullet_radius <= 0.0) return true;
    const double z_bore_start = length - bore_depth;   // apex, from the front
    if (z_bore_start >= bullet_radius) return true;    // ends behind the fillet
    // Crystal radius at the bore's apex, on the fillet arc.
    const double rho_c = radius - bullet_radius;
    const double dz = bullet_radius - z_bore_start;
    const double r_here = rho_c + std::sqrt(std::max(
        0.0, bullet_radius * bullet_radius - dz * dz));
    return bore_radius < r_here;
}

/// Configuration for the dead layer.
struct DeadLayerConfig {
    double front;     ///< Front face dead layer thickness in cm
    double side;      ///< Side dead layer thickness in cm
    double back;      ///< Back dead layer thickness in cm
};

/// Configuration for an attenuator shell.
struct AttenuatorConfig {
    const Material* material;     ///< Attenuator material
    double front_thickness;  ///< Thickness on front face (cm)
    double side_thickness;   ///< Thickness on sides (cm)
    double z_start;          ///< Axial start of this attenuator
    double z_end;            ///< Axial end of this attenuator
    bool side_only = false;  ///< Tube geometry: side walls only, no front/back disks.
                             ///< Used for collimators that extend past the crystal.
};

/// A flat plate with a coaxial circular hole, standing in front of the detector
/// (a pinhole / aperture collimator, as used for enrichment-meter measurements).
/// Unlike AttenuatorConfig it is not stacked onto the shells: it is a
/// free-standing annulus  hole_radius <= rho <= outer_radius,  z_start <= z <= z_end,
/// that must lie wholly in front of every shell (GeometryDescriptor::problems()
/// checks this).  Cylindrical crystals only.
struct AperturePlateConfig {
    const Material* material;  ///< Plate material
    double hole_radius;        ///< Radius of the open hole (cm); 0 = a solid disk
    double outer_radius;       ///< Outer radius of the plate (cm)
    double z_start;            ///< Front face (cm, crystal frame; negative)
    double z_end;              ///< Back face (cm); <= the front of the shells
};

/// Margin (cm) by which a particle's reach must fall short of
/// Geometry::safety_distance() before a caller that knows the region the
/// particle is in skips the ray trace that would re-derive it.  Ten times the
/// traces' own 1e-8 cm boundary tolerance, inside which "the region a point is
/// in" depends on the direction it is traced along.
constexpr double kRegionShortcutMargin_cm = 1.0e-7;

/// The complete detector geometry: crystal + dead layer + attenuator shells.
class Geometry {
public:
    Geometry();

    /// Set the detector crystal material and dimensions.  The shape follows
    /// from the dimension type, so a Box cannot be declared with two numbers.
    /// See CRYSTAL DIMENSION CONVENTION above for what the fields mean.
    ///
    /// Clears any bore hole, dead layer and bulletization radius: those are
    /// sized against the crystal, so redefining it invalidates them. Call this
    /// first, then declare the rest.
    void set_detector(const Material* material, const CylinderDims& dims);
    void set_detector(const Material* material, const BoxDims& dims);

    /// Deserialization entry point ONLY -- for replaying a stored
    /// GeometryDescriptor::dimensions_cm, whose shape and layout are only
    /// known at run time.  New code uses the typed overloads above.
    ///
    /// Only asserts the vector is long enough; GeometryDescriptor::problems()
    /// is the release-safe guard, and build_geometry() runs it first.
    void set_detector_from_dimensions_vector(DetectorShape shape,
                                             const Material* material,
                                             const std::vector<double>& dimensions_cm);

    /// Set bore hole for coaxial HPGe.
    /// Bore extends from the back face inward along the z-axis.
    /// With `rounded_tip` the closed end is a hemisphere of the bore radius
    /// (a round-tipped drill) rather than a flat bottom; the bore depth is
    /// measured to the apex either way.
    void set_bore_hole(double bore_radius, double bore_depth,
                       bool rounded_tip = false);

    /// Round ("bulletize") the outer front edge of a cylindrical crystal with
    /// a quarter-torus fillet of the given radius, as HPGe crystals usually
    /// are.  Pass 0 (the default) for a sharp 90-degree edge -- that path is
    /// bit-for-bit the same as before this feature existed.
    ///
    /// Composes with a bore hole and with a dead layer: the active volume gets
    /// the inward-offset fillet (see trace_cylinder_geometry).
    void set_bullet_radius(double bullet_radius);

    /// Set dead layer thicknesses, in cm, measured INWARD from the crystal
    /// surface. The dead layer uses the same material as the detector crystal.
    ///
    /// It is carved out of the inside of the crystal: the solid still spans
    /// [0, L] with radius R, and the ACTIVE volume shrinks to
    /// [front, L - back] with radius R - side. The crystal therefore does NOT
    /// get bigger, and its front face does NOT move away from the source --
    /// a dead layer must never be added to any outward distance or offset.
    /// (It was, once, in endcap_front_offset_cm(); that put every
    /// endcap-referenced source one dead-layer thickness too far away.)
    void set_dead_layer(double front, double side, double back = 0.0);

    /// Add an attenuator layer (call from innermost to outermost).
    void add_attenuator(const Material* material,
                        double front_thickness, double side_thickness,
                        double z_start, double z_end);

    /// Add a collimator (tube-shaped, side walls only, no front/back disks).
    /// The inner bore extends the full z range, creating an open tube.
    /// Used for W collimators that extend past the crystal front face.
    void add_collimator(const Material* material, double side_thickness,
                        double z_start, double z_end);

    /// Add a free-standing plate with a coaxial hole in front of the detector;
    /// see AperturePlateConfig.  Cylindrical crystals only.
    void add_aperture_plate(const Material* material, double hole_radius,
                            double outer_radius, double z_start, double z_end);

    /// Trace a ray through the complete geometry (attenuators + dead layer + crystal).
    /// Returns a list of path segments from the ray origin, ordered by distance.
    /// Each segment identifies the material and whether it's scoring (active crystal).
    ///
    /// @param origin  Ray origin (typically the source position)
    /// @param direction  Ray direction (must be normalized)
    /// @return  Ordered list of path segments through materials
    std::vector<PathSegment> trace_ray(const Eigen::Vector3d& origin,
                                       const Eigen::Vector3d& direction) const;

    /// Allocation-aware overload that writes into a caller-provided vector.
    /// Reuses vector capacity across repeated calls in tight transport loops.
    void trace_ray(const Eigen::Vector3d& origin,
                   const Eigen::Vector3d& direction,
                   std::vector<PathSegment>& segments) const;

    /// A lower bound on the distance from `p` to the nearest boundary between
    /// any two regions (active crystal, dead layer, bore, each attenuator
    /// shell, outside): the distance to the nearest of the surfaces those
    /// boundaries lie on, each extended to infinity (z planes, cylinders about
    /// the axis or box planes, the bore's tip sphere, the bullet fillet tori).
    /// A charged particle whose straight-line reach is below it cannot leave
    /// the region it is in. Conservative by construction, never exact.
    double safety_distance(const Eigen::Vector3d& p) const;

    /// True when no two regions overlap, so a point strictly inside one region
    /// (more than a boundary tolerance from every surface) is in exactly that
    /// region and a ray trace from it reports that region first.  False only
    /// for a NEGATIVE dead layer, whose active volume reaches out past the
    /// crystal into the housing.  Callers that carry "the region I am in"
    /// between ray traces (the electron walks' start-region hint) do so only
    /// when this holds.
    bool regions_disjoint() const {
        return !dead_layer_ || (dead_layer_->front >= 0.0 && dead_layer_->side >= 0.0
                                && dead_layer_->back >= 0.0);
    }

    /// Quick test: does the ray hit the outermost boundary of the geometry?
    /// Useful for cone-sampling checks.
    bool ray_hits_outer_boundary(const Eigen::Vector3d& origin,
                                 const Eigen::Vector3d& direction) const;

    /// Bounding radius of the outermost shell, for cone sampling.
    /// Cylinder: outer radius including all attenuators (and any aperture plate
    /// wider than them). Box: half-diagonal.
    ///
    /// NOTE this deliberately adds the side dead layer even though the dead
    /// layer is internal (see set_dead_layer). That makes the value a slight
    /// OVER-estimate, which is exactly what a sampling bound wants -- a cone
    /// that is too wide costs a little efficiency, one that is too narrow
    /// loses real paths. Do not "correct" it: it is a bound, not a dimension.
    double outer_bounding_radius() const;

    /// Get the full axial extent [z_min, z_max] of the outermost shell, as a
    /// bound: it encloses the shells exactly as trace_ray() stacks them (each
    /// front on the previous shell's), the front dead layer, and any aperture plates.
    std::pair<double, double> outer_z_extent() const;

    // Accessors
    DetectorShape shape() const { return shape_; }
    const Material* detector_material() const { return detector_material_; }
    bool has_bore_hole() const { return bore_hole_.has_value(); }
    bool has_dead_layer() const { return dead_layer_.has_value(); }
    bool has_bullet_radius() const { return bullet_radius_ > 0.0; }
    double bullet_radius() const { return bullet_radius_; }
    size_t num_attenuators() const { return attenuators_.size(); }

    // Accessors for geometry export
    const std::optional<BoreHoleConfig>& bore_hole() const { return bore_hole_; }
    const std::optional<DeadLayerConfig>& dead_layer() const { return dead_layer_; }
    const std::vector<AttenuatorConfig>& attenuators() const { return attenuators_; }
    const std::vector<AperturePlateConfig>& aperture_plates() const { return aperture_plates_; }

    // Detector dimensions, as CRYSTAL DIMENSION CONVENTION defines them.
    double detector_radius() const; ///< Only for cylindrical
    double detector_half_x() const; ///< Only for box
    double detector_half_y() const; ///< Only for box
    double detector_length() const; ///< FULL length, both shapes

private:
    DetectorShape shape_ = DetectorShape::Cylinder;
    const Material* detector_material_ = nullptr;

    // Cylinder: radius_, length_
    // Box: half_x_, half_y_, length_
    double radius_ = 0.0;
    double half_x_ = 0.0;
    double half_y_ = 0.0;
    double length_ = 0.0;

    /// Rounded front outer edge; 0 = sharp corner (the common case, and the
    /// only value the pre-bulletization code paths ever see).
    double bullet_radius_ = 0.0;

    std::optional<BoreHoleConfig> bore_hole_;
    std::optional<DeadLayerConfig> dead_layer_;
    std::vector<AttenuatorConfig> attenuators_;
    std::vector<AperturePlateConfig> aperture_plates_;

    // Internal helpers for building the path segments
    void trace_cylinder_geometry(const Eigen::Vector3d& origin,
                                 const Eigen::Vector3d& direction,
                                 std::vector<PathSegment>& segments) const;
    void trace_box_geometry(const Eigen::Vector3d& origin,
                            const Eigen::Vector3d& direction,
                            std::vector<PathSegment>& segments) const;

    /// Shared prologue of the set_detector overloads: adopt the material and
    /// drop everything sized against the previous crystal.
    void begin_crystal(const Material* material);

    /// The surfaces safety_distance() measures to, each extended to infinity.
    /// Rebuilt by every setter, so the query itself is a few subtractions:
    /// the electron walks call it in place of a ray trace.
    struct SafetySurfaces {
        std::vector<double> z_planes;                 ///< z = const
        std::vector<double> radii;                    ///< cylinder: rho = const
        std::vector<std::array<double, 2>> boxes;     ///< box: |x| = hx, |y| = hy
        struct Torus { double rho_c, z_c, r_b; };
        std::vector<Torus> tori;                      ///< bullet fillets
        bool has_tip = false;                         ///< rounded bore tip sphere
        double tip_z = 0.0, tip_r = 0.0;
        bool no_claim = false;                        ///< degenerate corner: report 0
    };
    SafetySurfaces safety_;
    void rebuild_safety_surfaces();
};

} // namespace ceelo
