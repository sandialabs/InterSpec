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

// Full-scene Monte Carlo FEP efficiency for a detector (a GeometryDescriptor text
// file) with a stack of coaxial plates in front of its endcap and a source beyond
// them - a collimated enrichment-meter geometry, for example.  Every photon is
// transported through the whole scene, so this is the reference that does not
// depend on any parametrized (far-field) response.
//
//   stack_scene_eff --geometry det.txt --energies 185.715,1001.03 \
//       --layer plate:Al:0.0501:0:5 --layer plate:Pb:2.0003:0.73345:5 \
//       --layer plate:SS304@7.892:0.7948:0:5 --layer gap:0.102 \
//       --cyl-source 3.5:2.08:U3O8@2.50 --source-window Al:0.1996 --precision 0.003
//
// Layers are listed from the endcap outward and are stacked face to face, the first
// in contact with the endcap.  `plate:MAT:THICK:HOLE_R:OUTER_R` (cm) is a disk with
// a coaxial hole (hole 0 = solid); `gap:THICK` is empty space.  The source's front
// face (or its window's, with --source-window) sits on the last layer.  Materials:
// Pb, Al, Cu, W, Fe, Ge, Air, SS304 (ORNL/TM-2015/370 XRF composition), U3O8; an
// optional `@density` (g/cm3) overrides the default.
//
// Output, one line per energy: energy_keV, FEP efficiency (per photon emitted
// uniformly in the source), its 1-sigma, total efficiency, events.

#include "efficiency/EfficiencyCalculator.h"
#include "geometry/GeometryDescriptor.h"
#include "materials/Material.h"

#include <Eigen/Core>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ceelo;

namespace {

std::vector<std::string> split(const std::string& s, char sep) {
    std::vector<std::string> out;
    std::stringstream ss(s);
    std::string item;
    while (std::getline(ss, item, sep)) out.push_back(item);
    return out;
}

std::vector<double> numbers(const std::string& s, char sep) {
    std::vector<double> out;
    for (const std::string& f : split(s, sep))
        if (!f.empty()) out.push_back(std::stod(f));
    return out;
}

// "NAME" or "NAME@density".
std::unique_ptr<Material> material(const std::string& spec) {
    const std::vector<std::string> parts = split(spec, '@');
    const std::string name = parts.at(0);
    std::unique_ptr<Material> m;
    if (name == "Pb") m.reset(new Material(make_Lead()));
    else if (name == "Al") m.reset(new Material(make_Aluminum()));
    else if (name == "Cu") m.reset(new Material(make_Copper()));
    else if (name == "W") m.reset(new Material(make_Tungsten()));
    else if (name == "Fe") m.reset(new Material(make_Iron()));
    else if (name == "Ge") m.reset(new Material(make_HPGe()));
    else if (name == "Air") m.reset(new Material(make_Air()));
    else if (name == "SS304") {
        // ORNL/TM-2015/370 Table 9 XRF weighted average: Fe 70.868, Cr 18.551, Ni 8.303,
        // Mo 0.303 wt%; the unmeasured 1.975 wt% (Mn/Si/C/P/S) is taken as Mn.
        m.reset(new Material("SS304-ORNL", 7.892,
                             {{26, 0.70868}, {24, 0.18551}, {28, 0.08303}, {42, 0.00303},
                              {25, 0.01975}}));
    } else if (name == "U3O8") {
        // U3O8: U 3*238.03 / (3*238.03 + 8*15.999) = 0.8480 (isotopic mix barely matters).
        m.reset(new Material("U3O8", 8.38, {{92, 0.8480}, {8, 0.1520}}));
    } else {
        throw std::runtime_error("Unknown material '" + name + "'");
    }
    if (parts.size() > 1)
        m.reset(new Material(m->name(), std::stod(parts[1]), m->composition()));
    return m;
}

struct Layer {
    bool is_gap = false;
    const Material* mat = nullptr;
    double thick = 0, hole_r = 0, outer_r = 0;
};

void usage() {
    std::cerr << "Usage: stack_scene_eff --geometry <descriptor.txt> --energies E1,E2,...\n"
                 "    [--layer plate:MAT:THICK:HOLE_R:OUTER_R | gap:THICK]...  (cm, endcap outward)\n"
                 "    (--cyl-source R:H:MAT [--source-window MAT:THICK] | --point-source x,y,z)\n"
                 "    [--precision 0.003] [--max-cpu-s 0] [--max-events 0] [--threads 0] [--seed 0]\n"
                 "    [--position-bias] [--print-geometry]\n";
}

}  // namespace

int main(int argc, char** argv) {
    std::string geometry_path, energies_arg, cyl_arg, window_arg, point_arg;
    std::vector<std::string> layer_args;
    double precision = 0.003, max_cpu = 0.0;
    uint64_t max_events = 0, seed = 0;
    unsigned threads = 0;
    bool print_geometry = false, position_bias = false;

    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&]() -> std::string {
                if (i + 1 >= argc) throw std::runtime_error("Missing value for " + a);
                return argv[++i];
            };
            if (a == "--geometry") geometry_path = value();
            else if (a == "--energies") energies_arg = value();
            else if (a == "--layer") layer_args.push_back(value());
            else if (a == "--cyl-source") cyl_arg = value();
            else if (a == "--source-window") window_arg = value();
            else if (a == "--point-source") point_arg = value();
            else if (a == "--precision") precision = std::stod(value());
            else if (a == "--max-cpu-s") max_cpu = std::stod(value());
            else if (a == "--max-events") max_events = std::stoull(value());
            else if (a == "--threads") threads = static_cast<unsigned>(std::stoul(value()));
            else if (a == "--seed") seed = std::stoull(value());
            else if (a == "--print-geometry") print_geometry = true;
            else if (a == "--position-bias") position_bias = true;
            else if (a == "-h" || a == "--help") { usage(); return 0; }
            else throw std::runtime_error("Unknown argument " + a);
        }
        if (geometry_path.empty() || energies_arg.empty() || (cyl_arg.empty() == point_arg.empty()))
            throw std::runtime_error("Need --geometry, --energies and exactly one source.");

        std::ifstream in(geometry_path.c_str());
        if (!in) throw std::runtime_error("Cannot open " + geometry_path);
        const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        GeometryDescriptor gd = GeometryDescriptor::from_text(text);
        // Validate before building (apply_detector_side's preconditions are only asserts).
        for (const GeometryProblem p : gd.problems())
            throw std::runtime_error(geometry_path + ": " + to_string(p));

        // Owned materials: the descriptor's, then the scene's.
        std::vector<std::unique_ptr<Material>> owned;
        for (const MaterialSpec& ms : gd.materials) owned.emplace_back(new Material(ms.to_material()));
        const size_t n_det_materials = owned.size();

        // Stack the layers outward (toward -z) from the front-most solid of the detector:
        // the endcap face, or a collimator or plate already in the descriptor that reaches
        // further forward (the endcap offset excludes those).
        std::vector<std::unique_ptr<Material>> envelope_materials;
        double z = std::min(-gd.endcap_front_offset_cm(),
                            gd.build_geometry(envelope_materials).outer_z_extent().first);
        std::vector<Layer> layers;
        for (const std::string& la : layer_args) {
            const std::vector<std::string> f = split(la, ':');
            Layer l;
            if (f.size() == 2 && f[0] == "gap") {
                l.is_gap = true;
                l.thick = std::stod(f[1]);
            } else if (f.size() == 5 && f[0] == "plate") {
                owned.push_back(material(f[1]));
                l.mat = owned.back().get();
                l.thick = std::stod(f[2]);
                l.hole_r = std::stod(f[3]);
                l.outer_r = std::stod(f[4]);
            } else {
                throw std::runtime_error("Bad --layer '" + la + "'");
            }
            if (!(l.thick > 0.0)) throw std::runtime_error("Layer thickness must be > 0: " + la);
            layers.push_back(l);
        }

        EfficiencyCalculator calc;
        apply_detector_side(calc, gd, [&](int idx) -> const Material* {
            if (idx < 0 || static_cast<size_t>(idx) >= n_det_materials)
                throw std::runtime_error("Bad material index in descriptor");
            return owned[static_cast<size_t>(idx)].get();
        });
        for (const Layer& l : layers) {
            if (!l.is_gap) {
                calc.add_aperture_plate(l.mat, l.hole_r, l.outer_r, z - l.thick, z);
                std::printf("# plate %-10s z [%8.4f, %8.4f] cm, hole r %.5f, outer r %.3f\n",
                            l.mat->name().c_str(), z - l.thick, z, l.hole_r, l.outer_r);
            } else {
                std::printf("# gap              z [%8.4f, %8.4f] cm\n", z - l.thick, z);
            }
            z -= l.thick;
        }

        if (!cyl_arg.empty()) {
            const std::vector<std::string> f = split(cyl_arg, ':');
            if (f.size() != 3) throw std::runtime_error("Bad --cyl-source '" + cyl_arg + "'");
            const double r = std::stod(f[0]), h = std::stod(f[1]);
            owned.push_back(material(f[2]));
            const Material* src_mat = owned.back().get();
            double window = 0.0;
            const Material* win_mat = nullptr;
            if (!window_arg.empty()) {
                const std::vector<std::string> w = split(window_arg, ':');
                if (w.size() != 2) throw std::runtime_error("Bad --source-window");
                owned.push_back(material(w[0]));
                win_mat = owned.back().get();
                window = std::stod(w[1]);
            }
            // add_source_shield(mat, 0, t_end) covers both end faces; the back one is
            // behind the source and changes nothing toward the detector.
            const double zc = z - window - 0.5 * h;
            calc.set_cylindrical_source(Eigen::Vector3d(0.0, 0.0, zc), r, 0.5 * h);
            calc.set_source_material(src_mat);
            if (win_mat) calc.add_source_shield(win_mat, 0.0, window);
            std::printf("# source %s rho %.4f: cylinder r %.4f, z [%.4f, %.4f] cm, window %.4f cm\n",
                        src_mat->name().c_str(), src_mat->density(), r, zc - 0.5 * h, zc + 0.5 * h,
                        window);
        } else {
            const std::vector<double> p = numbers(point_arg, ',');
            if (p.size() != 3) throw std::runtime_error("Bad --point-source");
            calc.set_point_source(Eigen::Vector3d(p[0], p[1], p[2]));
            std::printf("# point source at (%.4f, %.4f, %.4f) cm\n", p[0], p[1], p[2]);
        }
        // Auto-tuned emission-point biasing toward the detector side of a thick source.
        if (position_bias) calc.enable_position_bias();
        if (print_geometry) std::printf("%s", gd.to_text().c_str());

        std::printf("# energy_keV\tfep_eff\tfep_sigma\ttotal_eff\tevents\tcpu_s\n");
        for (const double e : numbers(energies_arg, ',')) {
            SimulationConfig cfg;
            cfg.energy_keV = e;
            cfg.num_threads = threads;
            cfg.seed = seed;
            cfg.termination.target_fep_rel_precision = precision;
            cfg.termination.max_cpu_seconds = max_cpu;
            cfg.termination.max_events = max_events;
            const EfficiencyResult r = calc.compute(cfg);
            std::printf("%.3f\t%.6e\t%.3e\t%.6e\t%llu\t%.1f\n", e, r.full_energy_peak_efficiency,
                        r.fep_uncertainty, r.total_efficiency,
                        static_cast<unsigned long long>(r.num_events_simulated), r.cpu_time_seconds);
            std::fflush(stdout);
        }
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        usage();
        return 1;
    }
    return 0;
}
