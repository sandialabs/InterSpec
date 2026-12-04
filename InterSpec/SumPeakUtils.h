#ifndef SumPeakUtils_h
#define SumPeakUtils_h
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

#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <optional>
#include <functional>

#include "InterSpec/ReactionGamma.h"

class PeakDef;

namespace SandiaDecay
{
  struct Nuclide;
  struct Element;
}

namespace ceelo
{
  struct DecayCascade;
}


/** Session-free helpers for sum peaks: two photons recorded as one pulse, either from a decay
 cascade (true coincidence) or by random coincidence (pile-up).

 Random summing convention (as used throughout InterSpec): with a pile-up resolving time `tau`, a
 line of recorded rate R sums with itself at tau*R^2, and two different lines at 2*tau*R1*R2; each
 full-energy event is lost to summing with probability 1 - exp(-2*tau*n), n the true pulse rate.
 These are the low-rate forms; #pileup_tau_true_rate and #pileup_sum_in_factor make them exact for
 Poisson pulses at high rates.

 Peak areas here are net counts over the spectrum's live time.
 */
namespace SumPeakUtils
{
  /** The decay cascades of a nuclide (with progeny grown in over `age_seconds`; a negative age uses
   `PeakDef::defaultDecayTime`), with x-ray and annihilation members, for finding coincident photon
   pairs; `per_parent_decay` turns a cascade's joint emission probability into one per decay of the
   nuclide at that age.

   Never throws: a nuclide whose decay data the cascade builder rejects gets no cascades (so every
   pair of its lines counts as not coincident).  Results are cached (keyed by nuclide and age), as
   the fit and the reference lines ask for the same nuclides over and over; safe to call from any
   thread.
   */
  struct NuclideCascades
  {
    std::shared_ptr<const std::vector<ceelo::DecayCascade>> cascades;
    double per_parent_decay = 0.0;
  };

  InterSpec_API NuclideCascades nuclide_cascades( const SandiaDecay::Nuclide *nuc, const double age_seconds = -1.0 );

  /** Probability per decay that two coincident photons, within `tol1` of `e1` and `tol2` of `e2`,
   are emitted (summed over every such pair of lines, including two photons of one line, such as
   two Kalpha1 x-rays from two K vacancies).  If `type` is non-null, it is set to the kind of pair
   with the largest probability, e.g. "gamma-gamma" or "x-ray-gamma".  Zero if no such coincidence.
   */
  InterSpec_API double cascade_pair_probability( const NuclideCascades &cascades,
                                                 const double e1, const double tol1,
                                                 const double e2, const double tol2,
                                                 std::string *type = nullptr );

  /** True if `nuc` (with its progeny, at its default age) emits a photon within `tol` of `energy`
   in at least `min_yield` of its decays.
   */
  InterSpec_API bool nuclide_has_line_near( const SandiaDecay::Nuclide *nuc, const double energy,
                                            const double tol, const double min_yield = 1.0E-4 );

  /** The energy tolerance (keV) for matching a sum of two energies to a peak of FWHM `fwhm`. */
  InterSpec_API double sum_match_tolerance( const double fwhm );

  /** The energy a peak is matched on: its assigned photon energy if it has a source, else its mean. */
  InterSpec_API double peak_photon_energy( const PeakDef &peak );

  /** Upper bound on the pile-up resolving time (seconds): the smaller of the dead time per recorded
   count, (real - live)/`total_counts` (when real > live; pile-up rejection makes the real resolving
   time much smaller than this), and #max_pileup_tau_rate over the recorded rate, `total_counts`
   / live time.  Returns nullopt without a live time or counts.
   */
  InterSpec_API std::optional<double> tau_upper_bound( const double live_time, const double real_time,
                                                       const double total_counts );

  /** Pile-up of Poisson pulses with resolving time tau: of a true (input) rate n, a pulse is recorded
   alone with probability exp(-2 tau n), and pulses closer than tau merge into one recorded event,
   so the recorded rate is R = n exp(-tau n).  That peaks at tau n = 1, so tau R can not exceed 1/e;
   the fit holds tau R to at most this value (tau n ~ 0.5, 63% of pulses piled up), well short of
   that, and of where a model this simple can be trusted.
   */
  constexpr double max_pileup_tau_rate = 0.3;

  /** x = tau*n from y = tau*R (see #max_pileup_tau_rate): the solution, below 1, of x exp(-x) = y.
   `y` is clamped to [0, 0.99/e].
   */
  InterSpec_API double pileup_tau_true_rate( const double tau_r );

  /** The factor that makes the random sum of two peaks computed from their *observed* rates,
   2 tau r1 r2 (or tau r^2 for a peak with itself), exact for Poisson pulses:
   exp(2x) (1 - exp(-x)) / x, with x = tau*n (#pileup_tau_true_rate).  The observed rates are
   already depleted by exp(-2x), and a pair is only recorded as a sum if no third pulse joins it.
   1 at x = 0, 1.17 at x = 0.1.
   */
  InterSpec_API double pileup_sum_in_factor( const double tau_n );

  /** The resolving time that makes random summing give a peak `first_order_tau`*K counts, where K is
   #random_sum_k (from observed areas) and `rate` the recorded rate (counts per live second): the tau
   solving tau * pileup_sum_in_factor(pileup_tau_true_rate(tau*rate)) = first_order_tau.  At low
   rates it is `first_order_tau`; it is never larger.  If no tau with tau*rate < 1/e gives that much,
   returns the largest such tau.
   */
  InterSpec_API double pileup_tau_from_first_order( const double first_order_tau, const double rate );

  /** A pile-up resolving time measured from the self-sum peaks of strong lines. */
  struct TauEstimate
  {
    double tau = 0.0;           ///< Inverse-variance weighted mean of the per-line values (seconds)
    double tau_uncert = 0.0;    ///< Statistical uncertainty (seconds)
    size_t num_lines = 0;       ///< How many self-sum peaks were used
    std::string description;    ///< e.g. "1323.60 keV = 2 x 661.80 keV, 119.00 keV = 2 x 59.50 keV"
  };//struct TauEstimate

  /** Measures tau from self-sum peaks: for each significant (>= 10 sigma) peak of energy E with a
   peak at 2E that is smaller, significant (>= 3 sigma), not a real line of its assigned source or of
   the parent line's nuclide, and whose line is not emitted twice in one decay, tau =
   A_2E * live_time / A_E^2.  Values above the dead-time bound are rejected.

   \param peaks All peaks of the spectrum.
   \param window_at Half-width (keV) to look for the 2E peak at energy E.
   \param exclude Sum energies to not use (e.g., a peak being asked about, so it is not circular);
          may be empty.
   */
  InterSpec_API std::optional<TauEstimate> estimate_resolving_time(
                                const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                const double live_time, const double real_time, const double total_counts,
                                const std::function<double(double)> &window_at,
                                const std::function<bool(double)> &exclude = nullptr );

  /** The random summing-in "K" for a peak at `energy`: the sum over every pair (i <= j) of peaks whose
   energies sum to within `tolerance` of `energy`, of m*A_i*A_j/live_time (m = 1 for a peak with
   itself, else 2), so tau*K is the expected number of random-sum counts in that peak.  Sum peaks
   (PeakDef::isSumPeak) and `self` are not used as constituents.  `k_uncert`, if given, receives the
   statistical uncertainty of K.
   */
  InterSpec_API double random_sum_k( const double energy, const double tolerance,
                                     const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                     const double live_time, const PeakDef *self = nullptr,
                                     double *k_uncert = nullptr );

  /** The two peaks a sum peak is made of. */
  struct Constituents
  {
    std::shared_ptr<const PeakDef> first, second;  ///< `first == second` for a self-sum
    double k = 0.0;           ///< m*A1*A2/live_time, so tau*k is this pair's random-sum counts
    double k_uncert = 0.0;
  };//struct Constituents

  /** Finds the peaks a sum peak's two energies (PeakDef::sumPeakEnergies) belong to: for each energy,
   the peak whose photon energy (see #peak_photon_energy) or mean is nearest, within
   max(1 keV, 0.75 FWHM).  On failure returns nullopt, and if `why_not` is given, says why.
   */
  InterSpec_API std::optional<Constituents> resolve_constituents(
                                const PeakDef &sum_peak,
                                const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                const double live_time,
                                std::string *why_not = nullptr );

  /** A peak that looks like a sum peak. */
  struct Candidate
  {
    std::shared_ptr<const PeakDef> sum_peak, first, second;
    double energy_a = 0.0, energy_b = 0.0;   ///< photon energies of first and second (keV)

    /** If the two lines are a cascade of `cascade_nuclide` (a nuclide assigned to either peak). */
    const SandiaDecay::Nuclide *cascade_nuclide = nullptr;
    double coincidence_fraction = 0.0;       ///< per decay

    /** tau that would explain the whole sum peak by random summing (seconds). */
    double implied_tau = 0.0;

    /** Source label to use for PeakDef::setSumPeak (at most one non-null): the cascade's nuclide,
     or the shared source of both constituents. */
    const SandiaDecay::Nuclide *label_nuclide = nullptr;
    const SandiaDecay::Element *label_element = nullptr;
    const ReactionGamma::Reaction *label_reaction = nullptr;

    std::string reason;
  };//struct Candidate

  /** Looks for peaks that are sums of two other peaks: a pair of peaks whose energies add to within
   #sum_match_tolerance of it, each with more area than it, and with the peak not a real line of a
   nuclide assigned to any of the peaks.  The pair must either be a cascade of a nuclide assigned to
   one of them that could give that many counts (the partner detected at most half the time), or
   random summing must be able to explain the peak with a resolving time no more
   than the dead-time bound (and, when the resolving time can be measured from self-sum peaks,
   within a factor of 3 of it).

   \param only_unassigned If true, only peaks without a source are considered as sum peaks.
   Peaks already marked as sum peaks are never returned.
   */
  InterSpec_API std::vector<Candidate> find_sum_peaks( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                                       const double live_time, const double real_time,
                                                       const double total_counts,
                                                       const bool only_unassigned = true );

  /** Marks the peaks that #find_sum_peaks finds (among those with no source) as sum peaks; peaks
   with a source are never changed.  Returns how many peaks were marked.
   */
  InterSpec_API size_t assign_sum_peak_relationships( std::vector<PeakDef> &peaks,
                                                      const double live_time, const double real_time,
                                                      const double total_counts );
}//namespace SumPeakUtils

#endif //SumPeakUtils_h
