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

#include "materials/Material.h"
#include "cross_sections/CrossSectionData.h"

#include <cassert>
#include <array>
#include <atomic>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace ceelo {

uint64_t Material::next_cache_id() {
    // Materials are built once and then queried millions of times, so one
    // relaxed increment per construction costs nothing measurable. Starts at 1
    // so a zero id can never be mistaken for a live one.
    static std::atomic<uint64_t> counter{1};
    return counter.fetch_add(1, std::memory_order_relaxed);
}

Material::Material(const Material& rhs)
    : name_(rhs.name_)
    , density_g_per_cm3_(rhs.density_g_per_cm3_)
    , composition_(rhs.composition_)
    , number_densities_(rhs.number_densities_)
    , cache_id_(next_cache_id()) {}

Material::Material(Material&& rhs) noexcept
    : name_(std::move(rhs.name_))
    , density_g_per_cm3_(rhs.density_g_per_cm3_)
    , composition_(std::move(rhs.composition_))
    , number_densities_(std::move(rhs.number_densities_))
    , cache_id_(next_cache_id()) {}

Material& Material::operator=(const Material& rhs) {
    if (this != &rhs) {
        name_ = rhs.name_;
        density_g_per_cm3_ = rhs.density_g_per_cm3_;
        composition_ = rhs.composition_;
        number_densities_ = rhs.number_densities_;
        cache_id_ = next_cache_id();   // the composition changed; the memo must not follow
    }
    return *this;
}

Material& Material::operator=(Material&& rhs) noexcept {
    if (this != &rhs) {
        name_ = std::move(rhs.name_);
        density_g_per_cm3_ = rhs.density_g_per_cm3_;
        composition_ = std::move(rhs.composition_);
        number_densities_ = std::move(rhs.number_densities_);
        cache_id_ = next_cache_id();
    }
    return *this;
}

Material::Material(std::string name, double density_g_per_cm3,
                   std::vector<MaterialComponent> composition)
    : name_(std::move(name))
    , density_g_per_cm3_(density_g_per_cm3)
    , composition_(std::move(composition))
    , cache_id_(next_cache_id())
{
    // Written so that NaN is refused too.
    if (!(density_g_per_cm3_ > 0.0) || !std::isfinite(density_g_per_cm3_)) {
        throw std::invalid_argument("Material density must be positive");
    }
    if (composition_.empty()) {
        throw std::invalid_argument("Material must have at least one component");
    }

    // Validate mass fractions sum to approximately 1.0
    double sum = 0.0;
    for (const auto& c : composition_) {
        if (c.Z < 1 || c.Z > kMaxZ) {
            throw std::invalid_argument("Invalid atomic number Z=" + std::to_string(c.Z));
        }
        if (!(c.mass_fraction > 0.0 && c.mass_fraction <= 1.0)) {
            throw std::invalid_argument("Invalid mass fraction for Z=" + std::to_string(c.Z));
        }
        sum += c.mass_fraction;
    }
    if (std::abs(sum - 1.0) > 0.01) {
        throw std::invalid_argument("Mass fractions sum to " + std::to_string(sum)
                                    + ", should be ~1.0");
    }

    // Pre-compute number densities: n_i = rho * N_A * w_i / A_i
    const auto& xs_data = CrossSectionData::instance();
    number_densities_.reserve(composition_.size());
    for (const auto& c : composition_) {
        double A_i = xs_data.atomic_weight(c.Z);
        double n_i = density_g_per_cm3_ * kAvogadro * c.mass_fraction / A_i;
        number_densities_.push_back(n_i);
    }
}

/// Materials of up to this many elements keep each element's cross sections in
/// the cache entry, for select_element().
constexpr size_t kMaxKeptElements = 8;

struct Material::XsCacheEntry {
    uint64_t id;
    double e;
    MacroscopicXS xs;
    /// Each element's microscopic cross sections (barn) at `e`, in composition
    /// order -- exactly what CrossSectionData::all_cross_sections() returns, so
    /// select_element() samples from the same numbers either way.  Only when
    /// `kept` (the material has at most kMaxKeptElements elements).
    bool kept;
    std::array<CrossSectionData::PartialCrossSections, kMaxKeptElements> sigma;
};

const Material::XsCacheEntry& Material::cached_xs(double energy_MeV) const {
    // Per-thread LRU cache keyed on (cache_id_, exact energy).
    // simulate_thread runs at a single fixed primary energy that only changes at
    // Compton vertices, so the same (material, energy) recurs across every transport
    // step / boundary crossing / segment.  macroscopic_xs is a pure function of
    // those inputs (number_densities_ are const after construction;
    // all_cross_sections reads immutable tables, no RNG), so an EXACT-match reuse
    // returns a value bit-for-bit identical to a recompute -- the FEP/total
    // results are unchanged.  The struct is returned BY VALUE (copied out of the
    // entry) because callers mutate their local copy (e.g. PhotonTransport zeroes
    // mu_rs/mu_pp).  Keyed on cache_id_, a per-object identity assigned by every
    // constructor and assignment: keying on `this` guarded only by the density
    // was not enough, because a destroyed Material and a new one built at the
    // same address with the same density but a DIFFERENT composition collided
    // and silently served the first one's cross-sections.  A worker thread's
    // cache lives only for one compute(), the main thread's may persist - which
    // is exactly the lifetime over which addresses get recycled.
    // Bounded LRU (kN entries): secondary energies (Compton/brems
    // continuum) produce many distinct doubles, so an unbounded map would grow
    // without bound -- kN covers the small per-thread working set of materials at
    // the locally-stable current energy.
    // Entries stay in their slots; `order` lists the slots most recently used
    // first, so promoting or inserting one moves a few index bytes, not entries.
    static constexpr int kN = 8;
    struct Cache {
        std::array<XsCacheEntry, kN> entries{};
        std::array<uint8_t, kN> order{};
        int n_filled = 0;
    };
    static thread_local Cache tls;   // one thread-local lookup for all of it

    for (int k = 0; k < tls.n_filled; ++k) {
        const uint8_t slot = tls.order[k];
        const XsCacheEntry& entry = tls.entries[slot];
        if (entry.id == cache_id_ && entry.e == energy_MeV) {
            for (int j = k; j > 0; --j) tls.order[j] = tls.order[j - 1];   // move to front
            tls.order[0] = slot;
            return entry;
        }
    }

    // Insert at the front, evicting the least recently used entry when full.
    const int n = tls.n_filled;
    const uint8_t slot = static_cast<uint8_t>(n < kN ? n : tls.order[kN - 1]);
    for (int j = (n < kN ? n : kN - 1); j > 0; --j) tls.order[j] = tls.order[j - 1];
    tls.order[0] = slot;
    if (n < kN) tls.n_filled = n + 1;

    XsCacheEntry& entry = tls.entries[slot];
    entry.id = cache_id_;
    entry.e = energy_MeV;
    entry.kept = composition_.size() <= kMaxKeptElements;
    MacroscopicXS& result = entry.xs;
    result = MacroscopicXS{0.0, 0.0, 0.0, 0.0};

    // A miss is a new energy (a Compton vertex), at which the per-element cache
    // of all_cross_sections() would miss too: compute directly, with one log10.
    const auto& xs_data = CrossSectionData::instance();
    const double log10_E = std::log10(energy_MeV);
    for (size_t i = 0; i < composition_.size(); ++i) {
        int Z = composition_[i].Z;
        const auto sigma = xs_data.compute_cross_sections(Z, energy_MeV, log10_E);
        if (entry.kept) entry.sigma[i] = sigma;

        // Σ_type = n_i * σ_type (barn) * 1e-24 (cm²/barn)
        double n_i = number_densities_[i] * kBarnToCm2;
        result.mu_pe += n_i * sigma.sigma_pe;
        result.mu_cs += n_i * sigma.sigma_cs;
        result.mu_rs += n_i * sigma.sigma_rs;
        result.mu_pp += n_i * sigma.sigma_pp;
    }
    return entry;
}

MacroscopicXS Material::macroscopic_xs(double energy_MeV) const {
    return cached_xs(energy_MeV).xs;   // a copy: callers mutate theirs
}

double Material::mu_total(double energy_MeV) const {
    auto xs = macroscopic_xs(energy_MeV);
    return xs.mu_total();
}

double Material::mass_attenuation(double energy_MeV) const {
    return mu_total(energy_MeV) / density_g_per_cm3_;
}

int Material::select_element(double energy_MeV, int interaction_type, double xi) const {
    const auto& xs_data = CrossSectionData::instance();

    if (composition_.size() == 1) {
        return composition_[0].Z;
    }

    // Compute partial macroscopic cross-section contribution from each element
    // for the specified interaction type, then sample proportionally
    constexpr size_t kStackCap = 8;
    std::array<double, kStackCap> cumulative_stack{};
    std::vector<double> cumulative_heap;
    double* cumulative = cumulative_stack.data();
    if (composition_.size() > kStackCap) {
        cumulative_heap.resize(composition_.size());
        cumulative = cumulative_heap.data();
    }
    double running_sum = 0.0;

    const XsCacheEntry& cached = cached_xs(energy_MeV);
    for (size_t i = 0; i < composition_.size(); ++i) {
        int Z = composition_[i].Z;
        const CrossSectionData::PartialCrossSections sigma =
            cached.kept ? cached.sigma[i] : xs_data.all_cross_sections(Z, energy_MeV);

        double contribution = 0.0;
        switch (interaction_type) {
            case 0: contribution = number_densities_[i] * sigma.sigma_pe; break;
            case 1: contribution = number_densities_[i] * sigma.sigma_cs; break;
            case 2: contribution = number_densities_[i] * sigma.sigma_rs; break;
            case 3: contribution = number_densities_[i] * sigma.sigma_pp; break;
            default: assert(false && "Invalid interaction type");
        }
        running_sum += contribution;
        cumulative[i] = running_sum;
    }

    if (running_sum <= 0.0) {
        // Fallback: return first element
        return composition_[0].Z;
    }

    double threshold = xi * running_sum;
    for (size_t i = 0; i < composition_.size(); ++i) {
        if (threshold <= cumulative[i]) {
            return composition_[i].Z;
        }
    }

    // Rounding: return last element
    return composition_.back().Z;
}

double Material::element_sigma_pe(double energy_MeV, int Z) const {
    const XsCacheEntry& cached = cached_xs(energy_MeV);
    if (cached.kept) {
        for (size_t i = 0; i < composition_.size(); ++i)
            if (composition_[i].Z == Z) return cached.sigma[i].sigma_pe;
    }
    return CrossSectionData::instance().all_cross_sections(Z, energy_MeV).sigma_pe;
}

double Material::number_density(size_t component_index) const {
    assert(component_index < number_densities_.size());
    return number_densities_[component_index];
}

} // namespace ceelo
