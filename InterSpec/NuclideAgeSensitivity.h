#ifndef NuclideAgeSensitivity_h
#define NuclideAgeSensitivity_h
/* InterSpec: an application to analyze spectral gamma radiation data.

 Copyright 2018 National Technology & Engineering Solutions of Sandia, LLC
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

#include "InterSpec_config.h"

#include <memory>
#include <string>
#include <vector>
#include <utility>
#include <optional>

namespace SandiaDecay
{
  struct Nuclide;
}

/** Decides whether, and how well, a nuclide's age can be determined from its photon spectrum.

 Everything is built on a per-nuclide table (computed once and cached) of how the activity of each
 photon-emitting descendant, per unit parent activity at that age, varies over a log-spaced age grid.
 All lines from one emitter share that age dependence, so the table is small.

 Two levels of question are answered:
 - Nuclide-only: does the photon spectrum shape change meaningfully over plausible ages
   (`age_changes_spectrum`), and past what age does it stop changing (`saturation_age`).
 - Data-aware: given the peaks actually used, and their statistical weights, can the age be
   constrained, and past what age can these peaks no longer tell ages apart (`age_constraint`).

 All ages are in seconds (PhysicalUnits and SandiaDecay agree on this).  All functions are thread-safe.
 */
namespace AgeSensitivity
{
  /** A photon line of a nuclide's decay chain.  Intensity per parent decay, at grid age index `i`, is
   `yield * NuclideAgeTable::emitter_activity[emitter][i]`.
   */
  struct ChainLine
  {
    double energy = 0.0;
    /** Photons per decay of the emitter (branch ratio times intensity; 2 per positron for 511 keV). */
    double yield = 0.0;
    /** Index into `NuclideAgeTable::emitters`. */
    size_t emitter = 0;
  };//struct ChainLine


  struct NuclideAgeTable
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** Ages judged plausible for a source of this nuclide: from the smaller of `min_age_of_interest()`
     and a tenth of the half-life, to roughly ten half-lives (capped at 100 y, but at least the default
     age).  The nuclide-only rules only look at this range. */
    double plausible_min_age = 0.0;
    double plausible_max_age = 0.0;

    /** Log-spaced grid ages; extends past the plausible range so fit gates can use it. */
    std::vector<double> ages;

    /** Photon-emitting members of the chain (including the parent, if it emits photons). */
    std::vector<const SandiaDecay::Nuclide *> emitters;

    /** `emitter_activity[e][i]` is emitter e's activity divided by the parent's, at `ages[i]`.
     Values below the round-off floor are set to zero. */
    std::vector<std::vector<double>> emitter_activity;

    /** All chain photon lines (no energy or yield cut), sorted by energy. */
    std::vector<ChainLine> lines;

    /** See `age_can_be_set(...)`; always true if `age_changes_spectrum` is. */
    bool age_can_be_set = false;

    /** The nuclide-only answer; see `age_changes_spectrum(...)`. */
    bool age_changes_spectrum = false;

    /** Age to use when age can not be set: inside the plausible range, except for nuclides without
     photon-emitting descendants, which keep `PeakDef::defaultDecayTime` (often 0). */
    double fixed_age = 0.0;

    /** See `saturation_age(...)`; computed without energy restrictions. */
    std::optional<double> saturation_age;

    /** Diagnostics: the line pair whose ratio changed most over the plausible range. */
    double best_pair_energy[2] = { 0.0, 0.0 };
    const SandiaDecay::Nuclide *best_pair_emitter[2] = { nullptr, nullptr };
    double best_pair_ln_ratio_range = 0.0;
  };//struct NuclideAgeTable


  /** Returns the cached table for a nuclide (building it on first call).  Returns nullptr for nullptr input.
   Nuclides that decay to stable children, or have no chain photons, get a table without a mixture
   having been built, and `age_changes_spectrum` false.
   */
  std::shared_ptr<const NuclideAgeTable> age_table( const SandiaDecay::Nuclide *nuc );

  /** The youngest source age (seconds) the nuclide-only rules consider; currently one day.
   A nuclide whose descendants all reach equilibrium well before this (ex. Cs137 / Ba137m) can't have
   its age set.  Intended to eventually be a user setting (ex. 0 for lab work with fresh separations).
   */
  double min_age_of_interest();

  /** True if any of the nuclide's descendants' photon lines change in intensity (per unit parent
   activity) by at least 2% over plausible ages, however weak the lines are; ex. Pu239 (U235 ingrowth)
   can have its age set, although its age can't be fit.  Nuclides that fail this should not offer an
   age input, and use `fixed_age`.  Always true if `age_changes_spectrum(nuc)` is.
   */
  bool age_can_be_set( const SandiaDecay::Nuclide *nuc );

  /** True if the age can be fit: the relative intensities of the nuclide's photon lines (25 keV and up, lines within a
   nominal HPGe FWHM merged) change meaningfully over plausible ages: some pair of lines, both at least
   1E-3 of the strongest line at the same age, has its intensity ratio change by at least 2%.
   */
  bool age_changes_spectrum( const SandiaDecay::Nuclide *nuc );

  /** The age to use for a nuclide whose age can not be set (`!age_can_be_set(nuc)`).
   This is `PeakDef::defaultDecayTime` clamped to the plausible age range.
   */
  double fixed_age( const SandiaDecay::Nuclide *nuc );

  /** True if the activity of `emitter` (a descendant of `nuc`, or `nuc` itself) per unit parent activity
   changes by at least 2% over the plausible age range of `nuc`.  No line-yield threshold is applied,
   so this is valid for arbitrarily weak lines.
   */
  bool line_depends_on_age( const SandiaDecay::Nuclide *nuc, const SandiaDecay::Nuclide *emitter );

  /** The age after which the nuclide's spectrum (restricted to lines inside `energy_ranges`, if given)
   stops changing by more than the nuclide-only rule's threshold, up to the plausible maximum age.
   Lines significant at any plausible age are considered at all ages.
   Empty if the spectrum is still changing at the plausible maximum age; the plausible minimum age if
   those lines never change.
   */
  std::optional<double> saturation_age( const SandiaDecay::Nuclide *nuc,
                                        const std::vector<std::pair<double,double>> *energy_ranges = nullptr );

  /** True if the nuclide's age can be set (`age_changes_spectrum`), and the ratios of its lines inside
   `energy_ranges` (keV) change with age - i.e., a fit using only these lines, with the activity free,
   could determine the age.  Uses the same thresholds as `age_changes_spectrum`.
   */
  bool lines_depend_on_age( const SandiaDecay::Nuclide *nuc,
                            const std::vector<std::pair<double,double>> &energy_ranges );


  /** A peak used to fit a nuclide, for the data-aware functions. */
  struct PeakInput
  {
    /** Peak mean energy (keV). */
    double energy = 0.0;

    /** Chain lines within this distance of `energy` (and closer to it than to any other peak of the
     same member) are attributed to this peak.  A value <= 0 means an exact energy match. */
    double half_width = 0.0;

    /** Statistical weight: the peak's squared significance, (area/area_uncertainty)^2. */
    double weight = 0.0;

    /** Emitter of the peak's assigned transition; used if no chain line falls in the window. */
    const SandiaDecay::Nuclide *emitter = nullptr;
  };//struct PeakInput


  /** One nuclide of a group of nuclides sharing a single age. */
  struct GroupMember
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;

    /** If true, the activity is a free parameter (or otherwise determined from the same data), so
     only the age-dependence of peak *ratios* informs the age.  False only for a source with a known,
     fixed activity. */
    bool activity_profiled = true;

    std::vector<PeakInput> peaks;
  };//struct GroupMember


  struct AgeConstraint
  {
    /** No member nuclide's spectrum changes with age, or there are no peaks. */
    bool no_sensitivity = true;

    /** The used peaks have identical age dependence (within 2%) over the gate range, so age is
     degenerate with activity, regardless of statistics. */
    bool structurally_degenerate = true;

    /** Not degenerate, and the best achievable `sigma_ln_age` is at most 1. */
    bool constrainable = false;

    /** Grid ages (inside the gate range) the values below are for. */
    std::vector<double> ages;

    /** Fisher-information estimate of the uncertainty of ln(age), if the true age were `ages[i]`.
     Infinite where the peaks carry no age information. */
    std::vector<double> sigma_ln_age;

    /** Best (smallest) entry of `sigma_ln_age`, and the age it occurs at. */
    double best_sigma_ln_age = 0.0;
    double best_age = 0.0;

    /** The smallest grid age past which these peaks can't distinguish ages (Delta chi2 < 1 to all older
     ages, up to the gate's end).  Empty if the data can tell ages apart up to the gate's end. */
    std::optional<double> effective_max_age;

    /** Indexes (member, peak) ordered by contribution to the age information at `best_age`. */
    std::vector<std::pair<size_t,size_t>> informative_peaks;

    /** Internal per-member, per-peak response curves on `ages`; used by `is_lower_limit`. */
    std::vector<std::vector<std::vector<double>>> responses;
    std::vector<std::vector<double>> weights;
    std::vector<bool> profiled;

    /** True if `fitted_age` can not be distinguished (Delta chi2 < 1) from any older age in the gate range. */
    bool is_lower_limit( const double fitted_age ) const;

    /** Fisher sigma of ln(age) at an arbitrary age (log-interpolated; clamped to the gate range). */
    double sigma_ln_age_at( const double age ) const;
  };//struct AgeConstraint


  /** Evaluates how well a group of nuclides sharing one age can have that age determined from the
   given peaks.  Only ages in [gate_lo, gate_hi] (intersected with each member's age grid) are considered.
   */
  AgeConstraint age_constraint( const std::vector<GroupMember> &members,
                                const double gate_lo, const double gate_hi );

  /** The low end of the gate range to use: the plausible minimum age of the nuclide, or lower if the
   starting age of the fit is lower (e.g., a freshly separated sample). */
  double gate_low_age( const SandiaDecay::Nuclide *nuc, const double starting_age );

  /** Formats an age that is only a lower limit, rounded down to 1 significant figure (2 if the leading
   digit is 1) in the best time unit, with a trailing "+"; ex., 63 y gives "60+ y".  Plain English
   units (for reports and batch); GUI code may want to localize the unit.
   If `include_plus` is false, the "+" is left off (ex., "60 y"), for use in sentences.
   */
  std::string lower_limit_age_str( const double age, const bool include_plus = true );

  /** The value `lower_limit_age_str` displays, in seconds. */
  double lower_limit_age_rounded( const double age );
}//namespace AgeSensitivity

#endif //NuclideAgeSensitivity_h
