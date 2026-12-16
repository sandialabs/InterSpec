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

// Aperture plates: a free-standing plate with a coaxial hole in front of the
// detector (Geometry::add_aperture_plate / GeometryDescriptor::aperture_plates).
// Checked against exact chords, then against the limits a Monte Carlo must
// reproduce: a solid plate is narrow-beam attenuation, a hole wider than the
// detector's view is no plate at all, and a black plate is a pinhole whose
// efficiency is its solid angle times the on-axis intrinsic efficiency.

#define BOOST_TEST_MODULE AperturePlateTests
#include <boost/test/unit_test.hpp>

#include "efficiency/EfficiencyCalculator.h"
#include "geometry/Geometry.h"
#include "geometry/GeometryDescriptor.h"
#include "geometry/RayTrace.h"
#include "materials/Material.h"
#include "test_fep_window.h"

#include <Eigen/Core>
#include <cmath>
#include <vector>

using namespace ceelo;

namespace {

// A planar HPGe roughly like a Canberra BE3825: 3.46 cm radius, 2.58 cm thick.
constexpr double kR = 3.46, kL = 2.58;

// Summed path length through `mat` along a ray.
double path_in(const std::vector<PathSegment>& segs, const Material* mat) {
    double t = 0.0;
    for (const PathSegment& s : segs)
        if (s.material == mat && !s.is_scoring) t += s.length();
    return t;
}

}  // namespace

BOOST_AUTO_TEST_SUITE(Tracing)

BOOST_AUTO_TEST_CASE(chords_through_hole_wall_and_slant) {
    Material ge = make_HPGe(), pb = make_Lead();
    Geometry g;
    g.set_detector(&ge, CylinderDims{kR, kL});
    // 2 cm Pb plate, 0.75 cm hole, 5 cm outer radius, 0.5 cm in front of the crystal.
    g.add_aperture_plate(&pb, 0.75, 5.0, -2.5, -0.5);

    const Eigen::Vector3d z(0.0, 0.0, 1.0);
    // Down the axis: through the hole, no lead, full crystal.
    auto on_axis = g.trace_ray(Eigen::Vector3d(0.0, 0.0, -10.0), z);
    BOOST_CHECK_SMALL(path_in(on_axis, &pb), 1e-12);
    BOOST_CHECK_CLOSE(compute_active_path_length(on_axis), kL, 1e-8);

    // Parallel to the axis at rho = 2 cm: the plate's full thickness.
    auto wall = g.trace_ray(Eigen::Vector3d(2.0, 0.0, -10.0), z);
    BOOST_CHECK_CLOSE(path_in(wall, &pb), 2.0, 1e-8);

    // Outside the plate (rho = 6 cm): misses everything.
    auto miss = g.trace_ray(Eigen::Vector3d(6.0, 0.0, -10.0), z);
    BOOST_CHECK(miss.empty());

    // A slanted ray entering the hole's front at the axis, leaving through the
    // hole wall: lead from where it crosses rho = 0.75 to the plate's back face.
    const Eigen::Vector3d dir = Eigen::Vector3d(1.0, 0.0, 1.0).normalized();
    auto slant = g.trace_ray(Eigen::Vector3d(0.0, 0.0, -2.5), dir);
    // Along the ray, x = z + 2.5; it hits rho = 0.75 at z = -1.75 and the back at z = -0.5.
    BOOST_CHECK_CLOSE(path_in(slant, &pb), (1.25 * std::sqrt(2.0)), 1e-6);

    // Segments must come out ordered and non-overlapping.
    for (size_t i = 1; i < slant.size(); ++i)
        BOOST_CHECK_LE(slant[i - 1].t_end, slant[i].t_start + 1e-12);
}

BOOST_AUTO_TEST_CASE(bounds_include_the_plate) {
    Material ge = make_HPGe(), al = make_Aluminum(), pb = make_Lead();
    Geometry g;
    g.set_detector(&ge, CylinderDims{kR, kL});
    g.add_attenuator(&al, 0.1, 0.1, 0.0, kL);
    g.add_aperture_plate(&pb, 0.75, 5.0, -2.6, -0.6);
    BOOST_CHECK_CLOSE(g.outer_bounding_radius(), 5.0, 1e-12);
    BOOST_CHECK_CLOSE(g.outer_z_extent().first, -2.6, 1e-12);
    // The safety distance must respect the plate's surfaces.
    BOOST_CHECK_LE(g.safety_distance(Eigen::Vector3d(0.7, 0.0, -1.5)), 0.05 + 1e-12);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(Descriptor)

GeometryDescriptor planar_with_plate() {
    GeometryDescriptor gd;
    gd.set_dimensions(CylinderDims{kR, kL});
    gd.materials.push_back(MaterialSpec::from(make_HPGe()));
    gd.materials.push_back(MaterialSpec::from(make_Aluminum()));
    gd.materials.push_back(MaterialSpec::from(make_Lead()));
    gd.crystal_material_index = 0;
    gd.layers.push_back({1, 0.15, 0.15, 0.0, kL});
    gd.aperture_plates.push_back({2, 0.73345, 5.0, -2.2, -0.15});
    return gd;
}

BOOST_AUTO_TEST_CASE(problems_and_text_round_trip) {
    GeometryDescriptor gd = planar_with_plate();
    BOOST_CHECK(gd.problems().empty());

    // Not wholly in front of the endcap (its back face is inside the Al layer).
    GeometryDescriptor bad = gd;
    bad.aperture_plates[0].z_end_cm = -0.1;
    BOOST_CHECK(!bad.problems().empty());
    bad = gd;
    bad.aperture_plates[0].hole_radius_cm = 5.0;   // hole >= outer
    BOOST_CHECK(!bad.problems().empty());

    // The plate is part of the envelope a source must stay outside of, but does
    // not move the endcap reference plane.
    const GeometryDescriptor::Envelope e = gd.outer_envelope();
    BOOST_CHECK_CLOSE(e.radius_cm, 5.0, 1e-12);
    BOOST_CHECK_CLOSE(e.z_min_cm, -2.2, 1e-12);
    BOOST_CHECK_CLOSE(gd.endcap_front_offset_cm(), 0.15, 1e-12);

    const GeometryDescriptor back = GeometryDescriptor::from_text(gd.to_text());
    BOOST_REQUIRE_EQUAL(back.aperture_plates.size(), 1u);
    BOOST_CHECK_EQUAL(back.aperture_plates[0].material_index, 2);
    BOOST_CHECK_EQUAL(back.aperture_plates[0].hole_radius_cm, 0.73345);
    BOOST_CHECK_EQUAL(back.aperture_plates[0].z_start_cm, -2.2);
    BOOST_CHECK_EQUAL(back.to_text(), gd.to_text());

    // A descriptor without plates writes no aperture line (old readers keep working).
    GeometryDescriptor none = gd;
    none.aperture_plates.clear();
    BOOST_CHECK(none.to_text().find("aperture_plate") == std::string::npos);
}

BOOST_AUTO_TEST_SUITE_END()

BOOST_AUTO_TEST_SUITE(MonteCarlo)

// FEP efficiency of the planar crystal for a point source on axis at z = src_z.
EfficiencyResult fep(const Material& ge, const Material* plate_mat, double hole_r,
                     double outer_r, double z0, double z1, double src_z, double keV,
                     uint64_t n) {
    EfficiencyCalculator calc;
    calc.set_fep_window_keV(kTestFepWindowKeV);
    calc.set_detector(&ge, CylinderDims{kR, kL});
    if (plate_mat) calc.add_aperture_plate(plate_mat, hole_r, outer_r, z0, z1);
    calc.set_point_source(Eigen::Vector3d(0.0, 0.0, src_z));
    return calc.compute(keV, n, 0);
}

BOOST_AUTO_TEST_CASE(solid_plate_is_narrow_beam_attenuation) {
    // A far source and a solid (hole radius 0) 1 cm Pb disk: FEP ratio is the
    // narrow-beam transmission.  Rayleigh scatter can keep a photon at full energy, so
    // the ratio sits between exp(-mu t) and exp(-(mu - mu_rayleigh) t).
    Material ge = make_HPGe(), pb = make_Lead();
    const double keV = 1001.0, t = 1.0;
    const auto bare = fep(ge, nullptr, 0, 0, 0, 0, -200.0, keV, 4000000);
    const auto plate = fep(ge, &pb, 0.0, 6.0, -1.5, -0.5, -200.0, keV, 4000000);
    const MacroscopicXS xs = pb.macroscopic_xs(keV / 1000.0);
    const double lo = std::exp(-xs.mu_total() * t);
    const double hi = std::exp(-(xs.mu_total() - xs.mu_rs) * t);
    const double ratio = plate.full_energy_peak_efficiency / bare.full_energy_peak_efficiency;
    const double sigma = ratio * std::hypot(plate.fep_uncertainty / plate.full_energy_peak_efficiency,
                                            bare.fep_uncertainty / bare.full_energy_peak_efficiency);
    BOOST_TEST_MESSAGE("ratio " << ratio << " +- " << sigma << ", bounds " << lo << " .. " << hi);
    BOOST_CHECK_GE(ratio, lo - 3.0 * sigma);
    BOOST_CHECK_LE(ratio, hi + 3.0 * sigma);
}

BOOST_AUTO_TEST_CASE(wide_hole_is_no_plate) {
    // A hole wider than the crystal's view from the source: nothing changes.
    Material ge = make_HPGe(), pb = make_Lead();
    const auto bare = fep(ge, nullptr, 0, 0, 0, 0, -10.0, 662.0, 2000000);
    const auto plate = fep(ge, &pb, 9.0, 11.0, -3.0, -1.0, -10.0, 662.0, 2000000);
    const double diff = plate.full_energy_peak_efficiency - bare.full_energy_peak_efficiency;
    const double sigma = std::hypot(plate.fep_uncertainty, bare.fep_uncertainty);
    BOOST_CHECK_LE(std::abs(diff), 4.0 * sigma);
}

BOOST_AUTO_TEST_CASE(black_pinhole_is_its_solid_angle) {
    // 2 cm of tungsten at 100 keV is black (mu ~ 80/cm).  For an on-axis point source
    // the hole's back edge sets the cone, and both holes below light only the middle of
    // the crystal, where the intrinsic efficiency is the same: so the FEP ratio of two
    // holes is their solid-angle ratio.  (A far-field bare detector is no reference:
    // it averages over the whole face, edge escape included - ~2% lower here.)
    Material ge = make_HPGe(), w = make_Tungsten();
    const double keV = 100.0, z0 = -3.0, z1 = -1.0, src_z = -13.0;
    const double d_back = z1 - src_z;
    auto frac = [&](double a) { return 0.5 * (1.0 - d_back / std::hypot(d_back, a)); };
    const auto small = fep(ge, &w, 0.3, 4.0, z0, z1, src_z, keV, 20000000);
    const auto large = fep(ge, &w, 0.6, 4.0, z0, z1, src_z, keV, 10000000);

    const double ratio = large.full_energy_peak_efficiency / small.full_energy_peak_efficiency;
    const double expected = frac(0.6) / frac(0.3);
    const double rel_sigma = std::hypot(small.fep_uncertainty / small.full_energy_peak_efficiency,
                                        large.fep_uncertainty / large.full_energy_peak_efficiency);
    BOOST_TEST_MESSAGE("pinhole FEP ratio " << ratio << ", solid-angle ratio " << expected
                       << ", rel sigma " << rel_sigma);
    BOOST_CHECK_LE(std::abs(ratio / expected - 1.0), std::max(0.01, 4.0 * rel_sigma));

    // And the absolute value is the solid angle times an intrinsic efficiency that is
    // physical (<= 1, and near 1 at 100 keV in 2.6 cm of Ge).
    const double intr = small.full_energy_peak_efficiency / frac(0.3);
    BOOST_CHECK_LE(intr, 1.0 + 4.0 * rel_sigma);
    BOOST_CHECK_GE(intr, 0.9);
}

BOOST_AUTO_TEST_SUITE_END()
