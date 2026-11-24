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

#include "geometry/RayTrace.h"
#include "geometry/Cylinder.h"
#include "geometry/Box.h"
#include "materials/Material.h"
#include "transport/ComptonScatter.h"

#include <algorithm>
#include <cmath>
#include <cassert>
#include <limits>
#include <optional>
#include <random>
#include <cstdio>    // TEMP(perf)
#include <cstdlib>   // TEMP(perf)

namespace ceelo {

namespace {
constexpr double kTwoPi = 2.0 * 3.14159265358979323846;
} // anonymous namespace

// ---- Geometry member implementations for ray tracing ----

Geometry::Geometry() = default;

// Redefining the crystal invalidates everything sized against the old one:
// a fillet radius, bore or dead layer that no longer fits would otherwise
// survive silently (a stale fillet leaves rho_c <= 0 with no diagnostic in
// any build). Clear them all and make the caller re-declare what it wants.
// The extents are zeroed too, so switching shape cannot leave, say, a radius
// from a previous cylinder sitting behind a box.
void Geometry::begin_crystal(const Material* material) {
    detector_material_ = material;
    bullet_radius_ = 0.0;
    bore_hole_.reset();
    dead_layer_.reset();
    radius_ = half_x_ = half_y_ = length_ = 0.0;
}

void Geometry::set_detector(const Material* material, const CylinderDims& dims) {
    begin_crystal(material);
    shape_ = DetectorShape::Cylinder;
    radius_ = dims.radius_cm;
    length_ = dims.full_length_cm;
    rebuild_safety_surfaces();
}

void Geometry::set_detector(const Material* material, const BoxDims& dims) {
    begin_crystal(material);
    shape_ = DetectorShape::Box;
    half_x_ = dims.half_x_cm;
    half_y_ = dims.half_y_cm;
    length_ = dims.full_length_cm;
    rebuild_safety_surfaces();
}

void Geometry::set_detector_from_dimensions_vector(
        DetectorShape shape, const Material* material,
        const std::vector<double>& dimensions_cm) {
    if (shape == DetectorShape::Cylinder)
        set_detector(material, cylinder_dims_from_vector(dimensions_cm));
    else
        set_detector(material, box_dims_from_vector(dimensions_cm));
}

// bore_fits() now lives in Geometry.h so GeometryDescriptor::problems() can
// apply the same admissibility test these asserts do.

void Geometry::set_bore_hole(double bore_radius, double bore_depth,
                             bool rounded_tip) {
    assert(shape_ == DetectorShape::Cylinder && "Bore hole only for cylindrical detectors");
    assert(bore_radius > 0.0 && bore_radius < radius_);
    assert(bore_depth > 0.0 && bore_depth < length_);
    // The tip hemisphere has to fit inside the bore it caps.
    assert(!rounded_tip || bore_radius <= bore_depth);
    assert(bore_fits(bore_radius, bore_depth, radius_, length_, bullet_radius_)
           && "Bore is wider than the crystal where it ends");
    bore_hole_ = BoreHoleConfig{bore_radius, bore_depth, rounded_tip};
    rebuild_safety_surfaces();
}

void Geometry::set_bullet_radius(double bullet_radius) {
    assert(shape_ == DetectorShape::Cylinder &&
           "Bulletization only for cylindrical detectors");
    assert(bullet_radius >= 0.0);
    // rho_c = radius_ - bullet_radius must stay positive: a fully rounded nose
    // (bullet_radius == radius_) is a different solid and is not supported.
    assert(bullet_radius < radius_);
    assert(bullet_radius < length_);
    // Checked in both setters so the order they are called in does not matter.
    assert((!bore_hole_ || bore_fits(bore_hole_->radius, bore_hole_->depth,
                                     radius_, length_, bullet_radius))
           && "Fillet would narrow the crystal past the existing bore");
    bullet_radius_ = bullet_radius;
    rebuild_safety_surfaces();
}

void Geometry::set_dead_layer(double front, double side, double back) {
    dead_layer_ = DeadLayerConfig{front, side, back};
    rebuild_safety_surfaces();
}

void Geometry::add_attenuator(const Material* material,
                              double front_thickness, double side_thickness,
                              double z_start, double z_end) {
    attenuators_.push_back({material, front_thickness, side_thickness, z_start, z_end, false});
    rebuild_safety_surfaces();
}

void Geometry::add_collimator(const Material* material, double side_thickness,
                              double z_start, double z_end) {
    attenuators_.push_back({material, 0.0, side_thickness, z_start, z_end, true});
    rebuild_safety_surfaces();
}

double Geometry::detector_radius() const {
    assert(shape_ == DetectorShape::Cylinder);
    return radius_;
}

double Geometry::detector_half_x() const {
    assert(shape_ == DetectorShape::Box);
    return half_x_;
}

double Geometry::detector_half_y() const {
    assert(shape_ == DetectorShape::Box);
    return half_y_;
}

double Geometry::detector_length() const {
    return length_;
}

double Geometry::outer_bounding_radius() const {
    double r = 0.0;

    if (shape_ == DetectorShape::Cylinder) {
        r = radius_;
    } else {
        r = std::sqrt(half_x_ * half_x_ + half_y_ * half_y_);
    }

    // Add dead layer side thickness
    if (dead_layer_) {
        r += dead_layer_->side;
    }

    // Add all attenuator side thicknesses
    for (const auto& att : attenuators_) {
        r += att.side_thickness;
    }

    return r;
}

std::pair<double, double> Geometry::outer_z_extent() const {
    double z_min = 0.0;  // Detector front face
    double z_max = length_;

    // Dead layer extends the z range
    if (dead_layer_) {
        z_min -= dead_layer_->front;
        z_max += dead_layer_->back;
    }

    // Attenuators may extend further. trace_ray() stacks each shell's front on
    // the previous shell's (front_z_min = inner_z_min - front_thickness), so a
    // stack of layers that all start at z_start = 0 -- the GeometryDescriptor
    // convention -- reaches further forward than any single z_start - front.
    // The envelope encloses both, so a geometry it already enclosed keeps the
    // same envelope.
    double shell_z_min = 0.0;
    double shell_z_max = length_;
    for (const auto& att : attenuators_) {
        z_min = std::min(z_min, att.z_start - att.front_thickness);
        z_max = std::max(z_max, att.z_end);
        shell_z_min = std::min(shell_z_min - att.front_thickness, att.z_start);
        shell_z_max = std::max(shell_z_max, att.z_end);
    }

    return {std::min(z_min, shell_z_min), std::max(z_max, shell_z_max)};
}

bool Geometry::ray_hits_outer_boundary(const Eigen::Vector3d& origin,
                                       const Eigen::Vector3d& direction) const {
    double r = outer_bounding_radius();
    auto [z_min, z_max] = outer_z_extent();

    if (shape_ == DetectorShape::Cylinder) {
        auto hit = intersect_cylinder(origin, direction, r, z_min, z_max);
        return hit.has_value() && hit->valid();
    } else {
        double hx = half_x_, hy = half_y_;
        if (dead_layer_) {
            hx += dead_layer_->side;
            hy += dead_layer_->side;
        }
        for (const auto& att : attenuators_) {
            hx += att.side_thickness;
            hy += att.side_thickness;
        }
        auto hit = intersect_box(origin, direction, hx, hy, z_min, z_max);
        return hit.has_value() && hit->valid();
    }
}


// ---- Full ray trace through nested geometry ----

std::vector<PathSegment> Geometry::trace_ray(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction) const
{
    std::vector<PathSegment> segments;
    trace_ray(origin, direction, segments);
    return segments;
}

void Geometry::trace_ray(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    std::vector<PathSegment>& segments) const
{
    segments.clear();
    const size_t target_capacity = 8 + attenuators_.size() * 4;
    if (segments.capacity() < target_capacity) {
        segments.reserve(target_capacity);
    }

    if (shape_ == DetectorShape::Cylinder) {
        trace_cylinder_geometry(origin, direction, segments);
    } else {
        trace_box_geometry(origin, direction, segments);
    }

    // TEMP(perf): trace dump for divergence hunting.
    static const bool kDump = std::getenv("CEELO_PERF_TRACE_DUMP") != nullptr;
    if (kDump) {
        std::fprintf(stderr, "TRACE o=(%.17g,%.17g,%.17g) d=(%.17g,%.17g,%.17g) n=%zu",
                     origin.x(), origin.y(), origin.z(),
                     direction.x(), direction.y(), direction.z(), segments.size());
        for (const auto& sg : segments)
            std::fprintf(stderr, " [%.17g,%.17g,%d]", sg.t_start, sg.t_end, int(sg.is_scoring));
        std::fprintf(stderr, "\n");
    }
}


void Geometry::trace_cylinder_geometry(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    std::vector<PathSegment>& segments) const
{
    // Direct shell subtraction for active crystal, dead layer, and attenuators.
    // Keep this path allocation-light; it runs in the innermost transport loops.
    double crystal_r = radius_;
    double crystal_z_min = 0.0;
    double crystal_z_max = length_;

    // Dead layer shell (if present)
    double dl_r = crystal_r;
    double dl_z_min = crystal_z_min;
    double dl_z_max = crystal_z_max;

    if (dead_layer_) {
        // The dead layer sits around the active crystal.
        // Active crystal shrinks inward by dead layer thicknesses.
        double active_r = crystal_r - dead_layer_->side;
        double active_z_min = crystal_z_min + dead_layer_->front;
        double active_z_max = crystal_z_max - dead_layer_->back;

        // Active crystal uses the reduced dimensions
        dl_r = active_r;
        dl_z_min = active_z_min;
        dl_z_max = active_z_max;
    }

    // Rounded front outer edge, if configured.  Sharp crystals -- the common
    // case -- pay only this predicate and take the original code paths below,
    // bit for bit.
    const bool bulletized = (bullet_radius_ > 0.0);
    FrontFillet outer_fillet{0.0, 0.0, 0.0, 0.0};
    FrontFillet active_fillet{0.0, 0.0, 0.0, 0.0};

    if (bulletized) {
        outer_fillet = make_front_fillet(crystal_r, crystal_z_min, bullet_radius_);

        // The active surface is the crystal surface offset inward by the dead
        // layer, so its fillet is the arc tangent to both offset faces.  For
        // equal front/side thicknesses that is exactly the fillet of radius
        // r_b - t about the same centre; for unequal ones we take the smaller
        // (more conservative) radius.  Dead layers are ~0.1 mm against an
        // ~8 mm fillet, so the convention is far below any measurable effect.
        double r_b_active = bullet_radius_;
        if (dead_layer_) {
            r_b_active -= std::max(dead_layer_->front, dead_layer_->side);
            if (r_b_active < 0.0) r_b_active = 0.0;
        }
        active_fillet = make_front_fillet(dl_r, dl_z_min, r_b_active);
        assert(dl_r > 0.0 && r_b_active < dl_r &&
               dl_z_min + r_b_active <= dl_z_max &&
               "Dead layer leaves no room for the bulletized active volume");
    }

    // Apex of the bore, i.e. where the drilled hole's closed end sits.
    // set_bore_hole asserts 0 < depth < length, so the bore never breaks out of
    // the front face.
    const double bore_z_start = bore_hole_ ? (crystal_z_max - bore_hole_->depth) : 0.0;

    // Does the WHOLE bore already lie inside the active volume?  Then removing
    // it from the dead layer below is a no-op -- the dead layer is the crystal
    // minus the active volume minus the bore, and a bore already inside the
    // active volume is already gone -- so that block runs exactly the code it
    // always ran, bit for bit.  Which is what the innermost transport loops of
    // an ordinary coaxial HPGe (no back dead layer) want.
    //
    // Non-strict comparisons on purpose: equality means the bore touches the
    // active volume's boundary from inside, a measure-zero difference that
    // cannot change any interval of positive length.  back == 0.0 gives
    // dl_z_max == crystal_z_max exactly, so the common case takes this path
    // with no epsilon fudge.
    //
    // Tested against the STRAIGHT, flat-bottomed bore, which covers the
    // round-tipped one too: intersect_bore() confines either shape to
    // [bore_z_start, bore_z_end] and the rounded one is never wider than
    // bore_radius, so the rounded bore is a subset of the flat one.
    bool bore_inside_active_volume = false;
    if (bore_hole_ && dead_layer_) {   // only the dead-layer block below reads this
        bore_inside_active_volume =
               (bore_hole_->radius <= dl_r)      // inside the active radius
            && (bore_z_start       >= dl_z_min)  // apex behind the front dead layer
            && (crystal_z_max      <= dl_z_max)  // no back dead layer to drill through
            && (!bulletized                      // and clear of the active fillet
                || bore_hole_->radius <= active_fillet.rho_c
                || bore_z_start       >= active_fillet.z_c);
    }

    // Every distinct solid is intersected ONCE per trace and the interval
    // reused wherever the code below needs it again -- the active solid is also
    // the hole cut out of the dead layer, the bore is cut from both, and each
    // cup's outer cylinder is the next cup's inner one.  Reuse is of whole
    // intervals from the same calls with the same arguments, so the segments
    // are the ones separate calls would give, bit for bit.

    // Active solid before the bore is cut out (forward_only: every use below
    // clamps t_enter to 0).  A dead layer as thick as the fillet leaves the
    // active volume a sharp corner (r_b == 0): no fillet to apply.
    const bool active_filleted = bulletized && active_fillet.r_b > 0.0;
    const std::optional<RayHit> active_solid = active_filleted
        ? intersect_bulletized_cylinder(origin, direction,
                                        dl_r, dl_z_min, dl_z_max, active_fillet,
                                        /*forward_only=*/true)
        : intersect_cylinder(origin, direction, dl_r, dl_z_min, dl_z_max);

    // The bore, computed on first use.
    std::optional<RayHit> bore_hit;
    bool bore_traced = false;
    const auto bore = [&]() -> const std::optional<RayHit>& {
        if (!bore_traced) {
            bore_hit = intersect_bore(origin, direction, bore_hole_->radius,
                                      bore_z_start, crystal_z_max,
                                      bore_hole_->rounded_tip);
            bore_traced = true;
        }
        return bore_hit;
    };

    // Active crystal (innermost)
    if (active_solid && active_solid->valid()) {
        if (bore_hole_) {
            RayHit bore_segments[2];
            const int n_seg = subtract_bore_interval(*active_solid, bore(), bore_segments);
            for (int i = 0; i < n_seg; ++i) {
                if (bore_segments[i].valid()) {
                    double t0 = std::max(bore_segments[i].t_enter, 0.0);
                    double t1 = bore_segments[i].t_exit;
                    segments.push_back({t0, t1, detector_material_, true});
                }
            }
        } else {
            double t0 = std::max(active_solid->t_enter, 0.0);
            segments.push_back({t0, active_solid->t_exit, detector_material_, true});
        }
    }

    // The sharp crystal cylinder: the dead layer's outer surface (before the
    // fillet is applied) and the first cup's inner one.  Computed on first use.
    std::optional<RayHit> crystal_sharp;
    bool crystal_traced = false;
    const auto sharp_crystal = [&]() -> const std::optional<RayHit>& {
        if (!crystal_traced) {
            crystal_sharp = intersect_cylinder(origin, direction, crystal_r,
                                               crystal_z_min, crystal_z_max);
            crystal_traced = true;
        }
        return crystal_sharp;
    };

    // Dead layer.
    //
    // The dead layer is what is left of the crystal once BOTH the active volume
    // and the bore are removed:  dead = solid - active - bore.  A bore is a hole
    // drilled in from the back face and is empty over its WHOLE length, so
    // wherever it runs through dead material rather than active there is no
    // germanium either.  That happens in four ways:
    //     z > dl_z_max   a back dead layer to drill through
    //     z < dl_z_min   a bore deep enough to reach the front dead layer
    //     rho > dl_r     a bore wider than the active radius
    //     inside the removed front corner of a bulletized crystal
    //
    // The library's two other descriptions of this same solid already agree,
    // and all three have to stay in step:
    //   * src/DetectorGeometryDiagram.cpp (InterSpec) reports the user-facing
    //     volumes and masses as v_dead = v_solid - v_bore - v_active;
    //   * src/export/Geant4Export.cpp writes ONE polycone whose rmin is the bore
    //     over the whole crystal profile -- the geometry GEANT4 validates
    //     against.
    //
    // Both subtrahends are convex, so each meets the ray in a single interval
    // and no union logic is needed: cut the active volume out of the crystal
    // interval (the 0-2 pieces this block has always produced), then cut the
    // bore out of each piece.  At most 3 survive -- a bore interval that reached
    // both pieces would have to span the active gap between them, so it trims a
    // suffix from one and a prefix from the other rather than splitting either.
    if (dead_layer_) {
        // The crystal solid: the sharp cylinder, with the fillet applied exactly
        // as intersect_bulletized_cylinder() applies it.
        std::optional<RayHit> outer_hit = sharp_crystal();
        if (bulletized && outer_hit) {
            if (!correct_hit_for_front_fillet(origin, direction, outer_fillet,
                                              *outer_hit, /*forward_only=*/true)
                || outer_hit->t_exit <= 0.0) {
                outer_hit.reset();
            }
        }
        const std::optional<RayHit>& inner_hit = active_solid;

        if (outer_hit && outer_hit->valid()) {
            double t0_out = std::max(outer_hit->t_enter, 0.0);
            double t1_out = outer_hit->t_exit;

            // Crystal minus active volume.  This is the original arithmetic,
            // unchanged, only held in an array so the bore can be cut out of it
            // below -- deliberately NOT routed through subtract_bore_interval(),
            // which differs from it when the active and outer chords are
            // disjoint along the ray (unreachable with non-negative dead layers,
            // reachable with the negative ones test_bounding_cone.cpp supports).
            // Keeping it verbatim is what makes the no-op guarantee
            // unconditional and checkable by inspection.
            RayHit dead[2];
            int n_dead = 0;

            if (inner_hit && inner_hit->valid()) {
                double t0_in = std::max(inner_hit->t_enter, 0.0);
                double t1_in = inner_hit->t_exit;

                // Dead layer segments: [t0_out, t0_in] and [t1_in, t1_out]
                if (t0_out < t0_in - 1e-12) {
                    dead[n_dead++] = RayHit{t0_out, t0_in};
                }
                if (t1_in < t1_out - 1e-12) {
                    dead[n_dead++] = RayHit{t1_in, t1_out};
                }
            } else {
                // Inner crystal missed — entire outer hit is dead layer.  This
                // is the branch that used to hurt most: a ray crossing the front
                // dead layer ahead of a deep bore misses the active cylinder
                // entirely, and the whole crystal chord -- hole included -- was
                // scored as germanium.
                dead[n_dead++] = RayHit{t0_out, t1_out};
            }

            // Null when the bore cannot touch the dead layer.
            const std::optional<RayHit>* dead_bore =
                (bore_hole_ && !bore_inside_active_volume) ? &bore() : nullptr;

            for (int i = 0; i < n_dead; ++i) {
                if (!dead_bore || !*dead_bore) {
                    segments.push_back({dead[i].t_enter, dead[i].t_exit,
                                        detector_material_, false});
                    continue;
                }
                // dead[i] is already clamped to t >= 0, so subtract_bore_interval's
                // unclamped t_enter passthrough gives the same value either way.
                RayHit pieces[2];
                const int n = subtract_bore_interval(dead[i], *dead_bore, pieces);
                for (int j = 0; j < n; ++j) {
                    segments.push_back({pieces[j].t_enter, pieces[j].t_exit,
                                        detector_material_, false});
                }
            }
        }
    }

    // Attenuator shells (from innermost to outermost)
    double inner_r = crystal_r;
    double inner_z_min = crystal_z_min;
    double inner_z_max = crystal_z_max;

    // Interval of the cylinder (inner_r, inner_z_min, inner_z_max): the sharp
    // crystal for the first shell, then each shell's own outer cylinder.
    std::optional<RayHit> prev_outer;
    bool have_prev_outer = false;

    for (const auto& att : attenuators_) {
        double shell_r = inner_r + att.side_thickness;
        double front_z_min = inner_z_min - att.front_thickness;
        double shell_z_min = std::min(front_z_min, att.z_start);
        double shell_z_max = std::max(inner_z_max, att.z_end);

        auto outer_hit = intersect_cylinder(origin, direction,
                                            shell_r, shell_z_min, shell_z_max);

        // For side_only (collimator/tube) attenuators, the inner bore extends
        // the full z range of the outer shell, creating an open tube.
        // For regular (cup) attenuators, the inner subtraction matches the
        // previous shell extent -- the cylinder already intersected as that
        // shell's outer surface.
        std::optional<RayHit> inner_hit;
        if (att.side_only) {
            inner_hit = intersect_cylinder(origin, direction,
                                           inner_r, shell_z_min, shell_z_max);
        } else {
            inner_hit = have_prev_outer ? prev_outer : sharp_crystal();
        }

        if (outer_hit && outer_hit->valid()) {
            double t0_out = std::max(outer_hit->t_enter, 0.0);
            double t1_out = outer_hit->t_exit;

            if (inner_hit && inner_hit->valid()) {
                double t0_in = std::max(inner_hit->t_enter, 0.0);
                double t1_in = inner_hit->t_exit;

                if (t0_out < t0_in - 1e-12) {
                    segments.push_back({t0_out, t0_in, att.material, false});
                }
                if (t1_in < t1_out - 1e-12) {
                    segments.push_back({t1_in, t1_out, att.material, false});
                }
            } else {
                // Inner shell missed — full outer hit is this attenuator
                segments.push_back({t0_out, t1_out, att.material, false});
            }
        }

        inner_r = shell_r;
        inner_z_min = shell_z_min;
        inner_z_max = shell_z_max;
        prev_outer = outer_hit;
        have_prev_outer = true;
    }

    // Sort segments by t_start
    std::sort(segments.begin(), segments.end(),
              [](const PathSegment& a, const PathSegment& b) {
                  return a.t_start < b.t_start;
              });
}


void Geometry::trace_box_geometry(
    const Eigen::Vector3d& origin,
    const Eigen::Vector3d& direction,
    std::vector<PathSegment>& segments) const
{
    // Similar approach to cylinder but using box intersection.
    // No bore hole support for box detectors.

    double active_hx = half_x_;
    double active_hy = half_y_;
    double active_z_min = 0.0;
    double active_z_max = length_;

    double crystal_hx = half_x_;
    double crystal_hy = half_y_;
    double crystal_z_min = 0.0;
    double crystal_z_max = length_;

    if (dead_layer_) {
        active_hx = half_x_ - dead_layer_->side;
        active_hy = half_y_ - dead_layer_->side;
        active_z_min = dead_layer_->front;
        active_z_max = length_ - dead_layer_->back;
    }

    // Active crystal
    if (active_hx > 0.0 && active_hy > 0.0 && active_z_min < active_z_max) {
        auto hit = intersect_box(origin, direction,
                                 active_hx, active_hy, active_z_min, active_z_max);
        if (hit && hit->valid()) {
            double t0 = std::max(hit->t_enter, 0.0);
            segments.push_back({t0, hit->t_exit, detector_material_, true});
        }
    }

    // Dead layer
    if (dead_layer_) {
        auto outer_hit = intersect_box(origin, direction,
                                       crystal_hx, crystal_hy,
                                       crystal_z_min, crystal_z_max);
        auto inner_hit = intersect_box(origin, direction,
                                       active_hx, active_hy,
                                       active_z_min, active_z_max);

        if (outer_hit && outer_hit->valid()) {
            double t0_out = std::max(outer_hit->t_enter, 0.0);
            double t1_out = outer_hit->t_exit;

            if (inner_hit && inner_hit->valid()) {
                double t0_in = std::max(inner_hit->t_enter, 0.0);
                double t1_in = inner_hit->t_exit;

                if (t0_out < t0_in - 1e-12) {
                    segments.push_back({t0_out, t0_in, detector_material_, false});
                }
                if (t1_in < t1_out - 1e-12) {
                    segments.push_back({t1_in, t1_out, detector_material_, false});
                }
            } else {
                segments.push_back({t0_out, t1_out, detector_material_, false});
            }
        }
    }

    // Attenuator shells
    double inner_hx = crystal_hx;
    double inner_hy = crystal_hy;
    double inner_z_min = crystal_z_min;
    double inner_z_max = crystal_z_max;

    for (const auto& att : attenuators_) {
        double shell_hx = inner_hx + att.side_thickness;
        double shell_hy = inner_hy + att.side_thickness;
        double front_z_min = inner_z_min - att.front_thickness;
        double shell_z_min = std::min(front_z_min, att.z_start);
        double shell_z_max = std::max(inner_z_max, att.z_end);

        auto outer_hit = intersect_box(origin, direction,
                                       shell_hx, shell_hy, shell_z_min, shell_z_max);
        auto inner_hit = intersect_box(origin, direction,
                                       inner_hx, inner_hy, inner_z_min, inner_z_max);

        if (outer_hit && outer_hit->valid()) {
            double t0_out = std::max(outer_hit->t_enter, 0.0);
            double t1_out = outer_hit->t_exit;

            if (inner_hit && inner_hit->valid()) {
                double t0_in = std::max(inner_hit->t_enter, 0.0);
                double t1_in = inner_hit->t_exit;

                if (t0_out < t0_in - 1e-12) {
                    segments.push_back({t0_out, t0_in, att.material, false});
                }
                if (t1_in < t1_out - 1e-12) {
                    segments.push_back({t1_in, t1_out, att.material, false});
                }
            } else {
                segments.push_back({t0_out, t1_out, att.material, false});
            }
        }

        inner_hx = shell_hx;
        inner_hy = shell_hy;
        inner_z_min = shell_z_min;
        inner_z_max = shell_z_max;
    }

    // Sort segments by t_start
    std::sort(segments.begin(), segments.end(),
              [](const PathSegment& a, const PathSegment& b) {
                  return a.t_start < b.t_start;
              });
}


void Geometry::rebuild_safety_surfaces() {
    SafetySurfaces s;
    auto plane_z = [&](double z0) {
        if (std::find(s.z_planes.begin(), s.z_planes.end(), z0) == s.z_planes.end())
            s.z_planes.push_back(z0);
    };

    const double t_front = dead_layer_ ? dead_layer_->front : 0.0;
    const double t_side  = dead_layer_ ? dead_layer_->side  : 0.0;
    const double t_back  = dead_layer_ ? dead_layer_->back  : 0.0;
    plane_z(0.0);
    plane_z(length_);
    if (dead_layer_) {
        plane_z(t_front);
        plane_z(length_ - t_back);
    }

    // The shells' z extents, by the recurrence trace_ray() stacks them with.
    double inner_z_min = 0.0, inner_z_max = length_;
    if (shape_ == DetectorShape::Box) {
        s.boxes.push_back({half_x_, half_y_});
        if (dead_layer_) s.boxes.push_back({half_x_ - t_side, half_y_ - t_side});
        double hx = half_x_, hy = half_y_;
        for (const auto& att : attenuators_) {
            hx += att.side_thickness;
            hy += att.side_thickness;
            inner_z_min = std::min(inner_z_min - att.front_thickness, att.z_start);
            inner_z_max = std::max(inner_z_max, att.z_end);
            s.boxes.push_back({hx, hy});
            plane_z(inner_z_min);
            plane_z(inner_z_max);
        }
        safety_ = std::move(s);
        return;
    }

    auto cylinder = [&](double r) {
        if (std::find(s.radii.begin(), s.radii.end(), r) == s.radii.end())
            s.radii.push_back(r);
    };
    cylinder(radius_);
    if (dead_layer_) cylinder(radius_ - t_side);
    if (bore_hole_) {
        const double z_apex = length_ - bore_hole_->depth;
        cylinder(bore_hole_->radius);
        plane_z(z_apex);
        if (bore_hole_->rounded_tip) {
            s.has_tip = true;
            s.tip_z = z_apex + bore_hole_->radius;
            s.tip_r = bore_hole_->radius;
        }
    }
    if (bullet_radius_ > 0.0) {
        auto torus = [&](const FrontFillet& f) { s.tori.push_back({f.rho_c, f.z_c, f.r_b}); };
        torus(make_front_fillet(radius_, 0.0, bullet_radius_));
        if (dead_layer_) {
            const double r_b_active = std::max(
                0.0, bullet_radius_ - std::max(t_front, t_side));
            if (r_b_active > 0.0)
                torus(make_front_fillet(radius_ - t_side, t_front, r_b_active));
            else
                s.no_claim = true;  // degenerate active corner: no claim
        }
    }
    double r = radius_;
    for (const auto& att : attenuators_) {
        r += att.side_thickness;
        inner_z_min = std::min(inner_z_min - att.front_thickness, att.z_start);
        inner_z_max = std::max(inner_z_max, att.z_end);
        cylinder(r);
        plane_z(inner_z_min);
        plane_z(inner_z_max);
    }
    safety_ = std::move(s);
}

double Geometry::safety_distance(const Eigen::Vector3d& p) const {
    if (safety_.no_claim) return 0.0;

    double d = std::numeric_limits<double>::infinity();
    for (double z0 : safety_.z_planes) d = std::min(d, std::abs(p.z() - z0));

    if (shape_ == DetectorShape::Box) {
        const double ax = std::abs(p.x()), ay = std::abs(p.y());
        for (const auto& b : safety_.boxes)
            d = std::min({d, std::abs(ax - b[0]), std::abs(ay - b[1])});
        return d;
    }

    const double rho_sq = p.x() * p.x() + p.y() * p.y();
    const double rho = std::sqrt(rho_sq);
    for (double r : safety_.radii) d = std::min(d, std::abs(rho - r));
    if (safety_.has_tip) {
        const double dz = p.z() - safety_.tip_z;
        d = std::min(d, std::abs(std::sqrt(rho_sq + dz * dz) - safety_.tip_r));
    }
    for (const auto& t : safety_.tori) {
        const double dr = rho - t.rho_c, dz = p.z() - t.z_c;
        d = std::min(d, std::abs(std::sqrt(dr * dr + dz * dz) - t.r_b));
    }
    return d;
}


// ---- Free functions ----

double compute_transmission(const std::vector<PathSegment>& segments,
                            double energy_MeV) {
    double total_mu_L = 0.0;

    for (const auto& seg : segments) {
        if (seg.is_scoring) continue;  // Only attenuating segments
        if (!seg.material) continue;   // Skip vacuum
        double mu = seg.material->mu_total(energy_MeV);
        total_mu_L += mu * seg.length();
    }

    return std::exp(-total_mu_L);
}

double compute_active_path_length(const std::vector<PathSegment>& segments) {
    double total = 0.0;
    for (const auto& seg : segments) {
        if (seg.is_scoring) {
            total += seg.length();
        }
    }
    return total;
}

double compute_transmission_no_rayleigh(const std::vector<PathSegment>& segments,
                                         double energy_MeV) {
    double total_mu_L = 0.0;

    for (const auto& seg : segments) {
        if (seg.is_scoring) continue;
        if (!seg.material) continue;
        MacroscopicXS xs = seg.material->macroscopic_xs(energy_MeV);
        double mu_no_rs = xs.mu_pe + xs.mu_cs + xs.mu_pp;
        total_mu_L += mu_no_rs * seg.length();
    }

    return std::exp(-total_mu_L);
}

RayleighTransmissionResult compute_transmission_stochastic_rayleigh(
    const Eigen::Vector3d& start_position,
    const Eigen::Vector3d& start_direction,
    double energy_keV,
    const Geometry& geometry,
    std::mt19937_64& rng)
{
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    std::poisson_distribution<int> poisson; // parameterized per-segment

    double energy_MeV = energy_keV * 1e-3;
    Eigen::Vector3d position = start_position;
    Eigen::Vector3d direction = start_direction;
    double weight = 1.0;

    constexpr int kMaxRetraces = 10;
    std::vector<PathSegment> segments;

    for (int retrace = 0; retrace <= kMaxRetraces; ++retrace) {
        geometry.trace_ray(position, direction, segments);

        if (segments.empty()) {
            return {weight, position, direction, false};
        }

        bool did_scatter = false;

        for (const auto& seg : segments) {
            if (seg.is_scoring && seg.material) {
                // Reached scoring volume — return entry point
                Eigen::Vector3d entry = position + direction * std::max(seg.t_start, 0.0);
                return {weight, entry, direction, true};
            }

            if (!seg.material) continue;

            double L = seg.length();
            if (L <= 0.0) continue;

            MacroscopicXS xs = seg.material->macroscopic_xs(energy_MeV);
            double mu_no_rs = xs.mu_pe + xs.mu_cs + xs.mu_pp;
            double mu_rs = xs.mu_rs;

            // TEMP(perf): A/B switch for the weighting fix below.
            static const bool kLegacyRayleighWeight =
                std::getenv("CEELO_PERF_LEGACY_RAYLEIGH_WEIGHT") != nullptr;

            // Analytical weight for energy-changing processes over this segment.
            // A photon that Rayleigh-scatters inside it is attenuated only as far
            // as the scatter point: from there it is re-traced along its new
            // direction, and the rest of this layer is charged then.  (Charging
            // the whole segment first and the remainder again after the re-trace
            // attenuated every scattered photon twice over the part of the layer
            // beyond its scatter point -- 1-2% of the full-energy peak at 60 keV
            // behind a germanium dead layer.)
            const double full_segment_weight = weight * std::exp(-mu_no_rs * L);
            if (kLegacyRayleighWeight) {
                weight = full_segment_weight;
                if (weight < 1e-30) {
                    return {0.0, position, direction, false};
                }
            }

            // Stochastic Rayleigh scattering
            double lambda_rs = mu_rs * L;
            int n_scatter = 0;

            if (lambda_rs > 0.01) {
                poisson = std::poisson_distribution<int>(lambda_rs);
                n_scatter = poisson(rng);
            } else if (lambda_rs > 1e-10) {
                // Bernoulli shortcut for thin layers
                n_scatter = (uniform(rng) < lambda_rs) ? 1 : 0;
            }

            if (n_scatter == 0 && !kLegacyRayleighWeight) {
                weight = full_segment_weight;
                if (weight < 1e-30) {
                    return {0.0, position, direction, false};
                }
            }

            if (n_scatter > 0) {
                // Sample scatter position: uniform within the segment
                double frac = uniform(rng);
                if (!kLegacyRayleighWeight) {
                    weight *= std::exp(-mu_no_rs * (frac * L));
                    if (weight < 1e-30) {
                        return {0.0, position, direction, false};
                    }
                }
                double t_scatter = std::max(seg.t_start, 0.0) + frac * L;
                position = position + direction * t_scatter;

                // Select element for Rayleigh scattering (use first element by
                // XS weight — for compounds, select proportionally)
                int Z_rs = seg.material->select_element(energy_MeV, 2 /*RS*/, uniform(rng));

                // Apply all n_scatter Rayleigh deflections
                for (int i = 0; i < n_scatter; ++i) {
                    double cos_theta = sample_rayleigh_cos_theta(Z_rs, energy_keV, rng);
                    double phi = kTwoPi * uniform(rng);
                    direction = rotate_direction(direction, cos_theta, phi);
                }

                // Must re-trace from new position/direction
                did_scatter = true;
                break;
            }
        }

        if (!did_scatter) {
            // Traversed all segments without Rayleigh scatter, no scoring hit
            return {weight, position, direction, false};
        }
    }

    // Exceeded max retraces — treat as miss
    return {weight, position, direction, false};
}

} // namespace ceelo
