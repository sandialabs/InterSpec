#ifndef CascadeSummingCalc_h
#define CascadeSummingCalc_h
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

#include <map>
#include <cmath>
#include <mutex>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include "cascade/AnalyticCascade.h"

class DetectorPeakResponse;
class GadrasShieldScatter;
namespace SandiaDecay{ struct Nuclide; }
namespace ceelo{ class DetectorResponse; struct ApertureQuadrature; }

namespace GammaInteractionCalc
{

/** GADRAS shield-scatter augmentation A(E; AN, AD) of the total efficiency.

 For a shielded source, the photons that scatter in the shield but still reach
 the detector keep the total (any-deposit) efficiency - and hence cascade
 summing-OUT - higher than pure transmission predicts.  Per the validated
 recipe (mc_det_eff_plan/studies/cascade/cascade_shield_gadras_benchmark.md):

     eps_fep_shielded(E) = eps_fep_bare(E) * T(E)                 (no scatter term)
     eps_tot_shielded(E) = eps_tot_bare(E) * ( T(E) + A(E) )
     A(E)  =  Sum_k S(E'_k) * eps_totint(E'_k) / eps_totint(E)

 where S(E'_k) is the GADRAS scattered-photon spectrum at the detector per
 source photon (GadrasShieldScatter::getContinuum with unit intensity - its
 output already includes the transmission scaling) and eps_totint the
 detector's intrinsic total efficiency.  The scatter part of the recipe is
 ~20%-accurate; the summing change is transmission-dominated, so A is a
 second-order restore (see the benchmark's Result 2).

 The table is prebuilt (session thread, at chi2-function creation) on an
 (atomic-number, areal-density) grid for every emission energy the cascade
 evaluation will query; evaluation is bilinear in (AN, AD), so an automatic-
 differentiation dual number (ceres::Jet areal density along the fit ray)
 differentiates through it.  Hydrogen mass-fraction is fixed at the shield
 stack's construction-time value (second-order).
 */
class ShieldScatterAugment
{
public:
  /** Empty/no-op table: evaluate() returns 0. */
  ShieldScatterAugment();

  /** Builds the grid.

   @param energies  Every energy (keV) evaluate() may be asked for.
   @param eps_totint  The detector's intrinsic total efficiency vs energy (keV).
   @param fracH  Hydrogen mass fraction of the shield stack (0..1).
   @param data_directory  Directory holding `sandia.shieldscatter.db`.

   Throws std::runtime_error if the scatter database cannot be loaded.
   */
  void build( const std::vector<double> &energies,
              const std::function<double(double)> &eps_totint,
              const double fracH,
              const std::string &data_directory );

  /** Builds the grid for `energies` from a table already built for other energies, by interpolating (in
   the log of the energy) between `other`s: for a caller with many sets of energies for one detector, for
   which building each from the scatter database would cost too much.  An energy below `other`s lowest
   gets zero, one above its highest the highest's values.  Features sharper than `other`s energy spacing -
   the K edges of the heavier atomic numbers - are smoothed over that spacing.
   */
  void buildFrom( const ShieldScatterAugment &other, const std::vector<double> &energies );

  bool valid() const { return !m_energies.empty(); }

  /** A at (energy, AN, AD).  T is double or an AD dual number (e.g.
   ceres::Jet); AN/AD clamp to the grid (d/dparam = 0 outside, the correct
   derivative of a hard clamp).  `areal_density` in g/cm2.  Returns T(0) for
   an un-built table or an energy that was not in `energies`.
   */
  template <class T>
  T evaluate( const double energy, const T &atomic_number,
              const T &areal_density_gcm2 ) const
  {
    if( m_energies.empty() )
      return T(0.0);

    // Exact-set energy lookup (the partner energies are known up front): the first sorted entry
    //  within 0.25 keV.  Bisect to a start safely below any match, then scan forward with that test.
    size_t ei = m_energies.size();
    const size_t start = static_cast<size_t>( std::lower_bound( m_energies.begin(), m_energies.end(),
                                                                energy - 0.5 ) - m_energies.begin() );
    for( size_t i = start; (i < m_energies.size()) && (m_energies[i] <= (energy + 0.5)); ++i )
    {
      if( std::fabs(m_energies[i] - energy) < 0.25 )
      {
        ei = i;
        break;
      }
    }
    if( ei >= m_energies.size() )
      return T(0.0);

    size_t ai = 0, di = 0;
    T u(0.0), v(0.0);
    gridCell( atomic_number, areal_density_gcm2, ai, di, u, v );

    const double a00 = valueAt( ei, ai, di );
    const double a10 = valueAt( ei, ai+1, di );
    const double a01 = valueAt( ei, ai, di+1 );
    const double a11 = valueAt( ei, ai+1, di+1 );

    return (1.0 - u)*(1.0 - v)*a00 + u*(1.0 - v)*a10
           + (1.0 - u)*v*a01 + u*v*a11;
  }//evaluate(...)


  /** A at (AN, AD) for every energy the table was built for, in ascending order of energy (so matching a
   sorted, duplicate-free `energies` given to build()); `values` is sized to it.  The same as evaluate() at
   each of them, with the (AN, AD) grid cell found once.  `values` is emptied for an un-built table.
   */
  template <class T>
  void evaluateAll( const T &atomic_number, const T &areal_density_gcm2, std::vector<T> &values ) const
  {
    values.clear();
    if( m_energies.empty() )
      return;

    size_t ai = 0, di = 0;
    T u(0.0), v(0.0);
    gridCell( atomic_number, areal_density_gcm2, ai, di, u, v );

    const T w00 = (1.0 - u)*(1.0 - v), w10 = u*(1.0 - v), w01 = (1.0 - u)*v, w11 = u*v;
    values.reserve( m_energies.size() );
    for( size_t ei = 0; ei < m_energies.size(); ++ei )
      values.push_back( w00*valueAt( ei, ai, di ) + w10*valueAt( ei, ai+1, di )
                        + w01*valueAt( ei, ai, di+1 ) + w11*valueAt( ei, ai+1, di+1 ) );
  }//evaluateAll(...)

  /** The energies (keV, ascending) the table was built for. */
  const std::vector<double> &energies() const { return m_energies; }

private:
  /** The (AN, AD) grid cell holding the point, and the point's fractional position in it. */
  template <class T>
  void gridCell( const T &atomic_number, const T &areal_density_gcm2,
                 size_t &ai, size_t &di, T &u, T &v ) const
  {
    // Clamp into the grid; constants zero the derivative lanes (hard clamp).
    T an = atomic_number;
    if( an < m_an_grid.front() )
      an = T( m_an_grid.front() );
    if( an > m_an_grid.back() )
      an = T( m_an_grid.back() );

    T ad = areal_density_gcm2;
    if( ad < m_ad_grid.front() )
      ad = T( m_ad_grid.front() );
    if( ad > m_ad_grid.back() )
      ad = T( m_ad_grid.back() );

    ai = 0;
    while( (ai + 2) < m_an_grid.size() && !(an < m_an_grid[ai+1]) )
      ++ai;
    di = 0;
    while( (di + 2) < m_ad_grid.size() && !(ad < m_ad_grid[di+1]) )
      ++di;

    u = (an - m_an_grid[ai]) / (m_an_grid[ai+1] - m_an_grid[ai]);
    v = (ad - m_ad_grid[di]) / (m_ad_grid[di+1] - m_ad_grid[di]);
  }//gridCell(...)

  double valueAt( const size_t ei, const size_t ai, const size_t di ) const
  {
    return m_table[ (ei*m_an_grid.size() + ai)*m_ad_grid.size() + di ];
  }

  std::vector<double> m_energies;   //every energy evaluate() may be asked for
  std::vector<double> m_an_grid;
  std::vector<double> m_ad_grid;
  std::vector<double> m_table;      //[energy][an][ad], flattened
};//class ShieldScatterAugment


/** True-coincidence (cascade) summing corrections for the Activity/Shielding
 fit.  A thin adapter around CeeLo's analytic summing engine
 (ceelo::compute_cascade_analytic - the exact level-scheme joint-probability
 treatment): this class owns the per-nuclide cascade enumeration (SandiaDecay
 adapter, cached per age bucket), the fit's peak windows, and the GADRAS
 shield-scatter augmentation table; the caller supplies the absolute
 full-energy-peak and total efficiencies at its geometry (which is where all
 fit-parameter dependence enters - as `ceres::Jet` on the Ceres path, so
 d(correction)/d(shield thickness) flows into the Jacobian).

 Built once per fit setup (on the session thread, in
 ShieldingSourceChi2Fcn::create); afterwards only const methods are called
 (from fit worker threads) - the cascade cache is mutex-guarded.
 */
class CascadeSummingCalc
{
public:
  /** @param nuclide_initial_ages  The fits point-source nuclides and their
          starting ages (PhysicalUnits) - used to pre-enumerate cascades and
          collect the partner-energy set.
   @param peak_energy_widths  ShieldingSourceChi2Fcn::observedPeakEnergyWidths
          output: (gamma energy, peak sigma) per fit peak.
   @param photopeak_cluster_sigma  The fits clustering half-width in sigma.
   @param drf  The detector response; must satisfy #drfHasNeededInfo.
   @param shield_fracH  AD-weighted hydrogen mass fraction of the shield stack.
   @param shields_present  Whether to build the scatter-augmentation table.
   @param data_directory  InterSpec static data dir (sandia.shieldscatter.db).
   @param age_fit_nuclides  Those of the nuclides whose age may change during the fit; their
          partner energies cover every member of their decay chain (see #partnerEnergies), the
          others' only what their cascades at the given age emit.
   @param angular_correlation  Whether evaluations apply the gamma-gamma angular correlation
          (`ceelo::AnalyticCascadeOptions::apply_angular_correlation`).
   @param extra_partner_energies  Further energies (keV) the efficiency functors and per-partner
          tables must cover - e.g., the pure-sum windows a volumetric source integrates (see
          DistributedSrcCalcT::m_cascadePureSumTol).  One within 0.25 keV of a partner energy is
          already covered (#nearestEnergyIndex), so is not added.

   Throws std::runtime_error on missing DRF info or scatter-db load failure.
   */
  CascadeSummingCalc( const std::vector<std::pair<const SandiaDecay::Nuclide *,double>> &nuclide_initial_ages,
                      const std::vector<std::pair<double,double>> &peak_energy_widths,
                      const double photopeak_cluster_sigma,
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const double shield_fracH,
                      const bool shields_present,
                      const std::string &data_directory,
                      const std::vector<const SandiaDecay::Nuclide *> &age_fit_nuclides = {},
                      const bool angular_correlation = true,
                      const std::vector<double> &extra_partner_energies = {} );

  /** Re-windowing copy: same physics as `other` (cascade enumeration, partner energies and the
   shield-scatter table are all peak-independent), but for a different set of fit peaks.

   Every expensive part of the primary constructor - `cascades(...)` per nuclide, the daughter
   x-ray line enumeration, the partner-energy detector constants, and
   `ShieldScatterAugment::build(...)` - is reused, including `other`s memoized cascade cache.
   Only the peak windows are rebuilt.

   Use this rather than the shared_ptr when the peak list differs: #evaluate returns one result
   per *stored* window, so a calculator built for a smaller peak set silently applies no
   correction to the peaks it has no window for.
   */
  CascadeSummingCalc( const CascadeSummingCalc &other,
                      const std::vector<std::pair<double,double>> &peak_energy_widths,
                      const double photopeak_cluster_sigma );

  /** Every emission energy (keV, sorted) a correction for these nuclides can query efficiencies
   at, at ANY age - cascade gammas, daughter K/L x-rays, and 511 of every member of each nuclide's
   decay chain; a superset of #allPartnerEnergies for a calculator built for them.  The ages are
   ignored (kept for the call sites).  Enumerates the cascades (not cached), so call it once, off
   the per-evaluation path.
   */
  static std::vector<double> partnerEnergies(
              const std::vector<std::pair<const SandiaDecay::Nuclide *,double>> &nuclide_ages );

  /** Whether the DRF carries the total-efficiency info corrections need. */
  static bool drfHasNeededInfo( const std::shared_ptr<const DetectorPeakResponse> &drf );

  /** The age bucket #cascades() keys its enumeration on - ~2% steps in log-age, so fitting an age
   does not force a re-enumeration every iteration.  Exposed so callers that memoise anything
   derived from a cascade set key on the same bucket: two ages in one bucket produce an identical
   set and therefore an identical correction, while keying on the raw age both never hits and grows
   without bound during an age fit.
   */
  static int ageCacheBucket( const double age );

  /** Cheap pre-fit estimate of the maximum possible summing magnitude
   |1 - C|, for GUI gating: the largest on-axis absolute total efficiency at
   `distance` (DetectorPeakResponse::totalEfficiencyEval, so response-aware;
   sampled 150-1500 keV), with a stated geometry that has no response modeled
   through its curve transfer (CeeLoUtils::geometryModeledDrf), as the fit's
   default (Auto) efficiency model does.  For fixed-geometry DRFs, just the max
   total efficiency.  Returns 0 if the DRF lacks total-efficiency info.
   */
  static double estimateMaxSummingMagnitude( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                             const double distance );

  /** The fits peak windows (energy + clustering tolerance), in the order
   #evaluate returns results.
   */
  const std::vector<ceelo::PeakWindow> &peakWindows() const { return m_windows; }

  /** Every emission energy (gammas, K/L x-ray lines, 511) an evaluation may
   query the efficiency functors / scatter table at.
   */
  const std::vector<double> &allPartnerEnergies() const { return m_partner_energies; }

  /** The detector's far-field intrinsic FEP and total efficiencies at each #allPartnerEnergies
   energy (same order), tabulated once at construction from the DRF given to it: each total-
   efficiency query of a CeeLo response ray-traces a fresh aperture quadrature, and these are
   needed for every partner on every volumetric evaluation.
   */
  const std::vector<double> &partnerFepIntrinsic() const { return m_partner_fep_int; }
  const std::vector<double> &partnerTotIntrinsic() const { return m_partner_tot_int; }

  /** Index of the entry of the sorted `energies` (e.g. #allPartnerEnergies) nearest `energy`, or -1 if none is
   within 0.25 keV.

   It must be the nearest entry: another source's line can sit just 0.25 keV away (U-238's 221.15 keV below
   U-235's 221.40 keV), so taking the first entry at or above `energy - 0.25` can land on that line, fail the
   tolerance, and report no efficiency at all for the exact match just after it.
   */
  static int nearestEnergyIndex( const std::vector<double> &energies, const double energy )
  {
    const std::vector<double>::const_iterator pos = std::lower_bound( energies.begin(), energies.end(), energy );
    int index = -1;
    double diff = 0.25;
    if( (pos != energies.end()) && (std::fabs(*pos - energy) < diff) )
    {
      index = static_cast<int>( pos - energies.begin() );
      diff = std::fabs(*pos - energy);
    }
    if( (pos != energies.begin()) && (std::fabs(*(pos - 1) - energy) < diff) )
      index = static_cast<int>( (pos - 1) - energies.begin() );
    return index;
  }

  const ShieldScatterAugment &scatterAugment() const { return m_scatter; }

  /** Detector absolute FEP / total efficiency at (energy, theta, phi,
   distance), CeeLo-response-aware (near-field / off-axis) with legacy-curve
   fallback - the "bare" part of the efficiency functors (no shields/air).
   */
  static double detectorFepEffAbs( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                   const double energy, const double theta,
                                   const double phi, const double distance );
  static double detectorTotEffAbs( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                   const double energy, const double theta,
                                   const double phi, const double distance );

  /** The acceptance-weighted direction moments of photons of `energy` from the source: `fep`
   selects full-energy detection, else any deposit.  They set the finite-solid-angle gamma-gamma
   angular correlation of the summing corrections (ceelo::EfficiencyProviderT::direction_moments);
   false means the geometry is unknown, and the correlation then takes its collinear limit W(0).
   */
  typedef std::function<bool(double energy, bool fep, ceelo::DirectionMoments &moments)> DirectionMomentsFcn;

  /** Direction moments over a CeeLo response's aperture rays at one source position, each ray
   weighted by its FEP (`fep`) or any-deposit interaction probability - the kernel the response's
   efficiencies are built on (the position-only prefactors do not change the direction shape).  A
   response with no characterized total gives its FEP moments for any-deposit: far closer than the
   collinear fallback.  False if no ray carries weight.
   */
  static bool responseDirectionMoments( const ceelo::DetectorResponse &response,
                                        const ceelo::ApertureQuadrature &quadrature,
                                        const double energy, const bool fep,
                                        ceelo::DirectionMoments &moments );

  /** #DirectionMomentsFcn for a point source at (`theta`, `phi`, `distance` from the face) seen by
   `drf`, matching #detectorFepEffAbs: its CeeLo response's rays when it has one (traced here once),
   else the uniform cone of its stated diameter at `distance` + setback (the flat-disk model).  An
   empty function for a fixed-geometry or invalid DRF, whose geometry is unknown.  Memoises per
   energy; thread-safe.
   */
  static DirectionMomentsFcn detectorDirectionMoments( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                                       const double theta, const double phi,
                                                       const double distance );

  /** An example full-response detector (an HPGe Monte-Carlo response with total efficiency and
   angular response; data/cascade_summing_example_response.xml), for callers whose own detector
   response lacks total-efficiency info: they borrow its total efficiency, scaled by the ratio of
   the full-energy efficiencies.  Loaded once from InterSpec's static data directory and cached;
   nullptr if it can not be loaded.  Thread-safe.
   */
  static std::shared_ptr<const DetectorPeakResponse> exampleDetector();

  /** Wraps an absolute-efficiency function in a cached, log-spaced interpolation
   table, for callers that need an efficiency at many energies.

   A detector-response evaluation costs on the order of half a millisecond, and
   cascade summing asks for an efficiency at every emitted line and every cascade
   partner energy - about a thousand of each for a decay chain, i.e. roughly a
   second of pure response evaluation per update.  The table uses 256 log-spaced
   points between 5 keV and 3.5 MeV, interpolated in log-log; measured against the
   example HPGe response that is within 0.31% everywhere and 0.06% above 60 keV,
   which is far inside what a qualitative display or a summing correction needs.
   Energies outside the tabulated range fall through to `fcn`.

   Points are evaluated on first use, and tables are cached (the last few) under
   `key`, so repeated calls with the same detector and geometry are nearly free.
   `key` must therefore capture everything `fcn` depends on - detector identity,
   distance, and any fallback tier.  Thread-safe.
   */
  static std::function<double(double)> interpolatedEff( const std::string &key,
                                                        std::function<double(double)> fcn );

  /** The cascades for `nuc` at `age` (PhysicalUnits); enumerated on first use
   per (nuclide, age bucket) and cached (thread-safe).
   */
  std::shared_ptr<const std::vector<ceelo::DecayCascade>> cascades(
                    const SandiaDecay::Nuclide *nuc, const double age ) const;

  /** The age (PhysicalUnits) the cascades #cascades gives for (`nuc`, `age`) were enumerated at -
   the first age asked for in its age bucket.  A cascade's branch weight is its emitter's activity at
   this age, for a parent of unit activity at age zero; so a per-decay rate the engine gives (e.g.
   `ceelo::AnalyticPeakResultT::pure_sum_rate`) is per decay of the parent at this age divided by
   the parent's surviving fraction, exp(-lambda * age).
   */
  double enumerationAge( const SandiaDecay::Nuclide *nuc, const double age ) const;

  /** The prepared engine model of #cascades (level-scheme DAGs, occurrence lists, ...), cached
   alongside them, so evaluations do not re-prepare it.
   */
  std::shared_ptr<const ceelo::AnalyticCascadeModel> cascadeModel(
                    const SandiaDecay::Nuclide *nuc, const double age ) const;

  /** Per-window summing results for one nuclide, given the absolute
   efficiencies at the fit geometry.  T = double, or ceres::Jet on the Ceres
   path (the functors then carry the parameter derivatives).  `moments` gives
   the direction moments at that geometry for the angular correlation; empty
   (or false for an energy) means the collinear limit W(0).

   Windows with no emitted line of this nuclide come back `found == false`
   (c_net == 1) - skip those.  Throws if the engine reports unmatched
   energies.
   */
  template <class T>
  std::vector<ceelo::AnalyticPeakResultT<T>> evaluate(
                      const SandiaDecay::Nuclide *nuc,
                      const double age,
                      const std::function<T(double)> &eps_fep_abs,
                      const std::function<T(double)> &eps_tot_abs,
                      const DirectionMomentsFcn &moments = {} ) const
  {
    return evaluateWindows( nuc, age, m_windows, eps_fep_abs, eps_tot_abs, false, moments );
  }

  /** Same as #evaluate, but for an explicit window subset - e.g. the volume
   integrand evaluates a single calculator's window per element.

   With `report_pure_sums`, a window holding no line of the nuclide also gets its pure coincidence-sum rate
   (`ceelo::AnalyticCascadeOptions::report_pure_sums`).
   */
  template <class T>
  std::vector<ceelo::AnalyticPeakResultT<T>> evaluateWindows(
                      const SandiaDecay::Nuclide *nuc,
                      const double age,
                      const std::vector<ceelo::PeakWindow> &windows,
                      const std::function<T(double)> &eps_fep_abs,
                      const std::function<T(double)> &eps_tot_abs,
                      const bool report_pure_sums = false,
                      const DirectionMomentsFcn &moments = {} ) const
  {
    struct FunctorProv final : public ceelo::EfficiencyProviderT<T>
    {
      const std::function<T(double)> *fep_f = nullptr;
      const std::function<T(double)> *tot_f = nullptr;
      const DirectionMomentsFcn *moments_f = nullptr;
      T fep( double e ) const override { return (*fep_f)( e ); }
      T total( double e ) const override { return (*tot_f)( e ); }
      bool has( double ) const override { return true; }
      bool direction_moments( double e, bool fep, ceelo::DirectionMoments &out ) const override
      {
        return moments_f && (*moments_f) && (*moments_f)( e, fep, out );
      }
    };

    const std::shared_ptr<const ceelo::AnalyticCascadeModel> model = cascadeModel( nuc, age );

    FunctorProv prov;
    prov.fep_f = &eps_fep_abs;
    prov.tot_f = &eps_tot_abs;
    prov.moments_f = &moments;

    ceelo::AnalyticCascadeOptions opts;  //defaults: triples + finite-solid-angle angular correlation on
    opts.apply_angular_correlation = m_angular_correlation;
    opts.report_pure_sums = report_pure_sums;
    // A pure sum is an absolute rate, compared against lines whose expected counts (and so the
    //  fitted activity) use SandiaDecay's tabulated intensities - put it on that same scale.
    opts.anchor_pure_sums_to_line_intensities = true;

    std::vector<ceelo::AnalyticPeakResultT<T>> results
              = ceelo::compute_cascade_analytic( *model, windows, prov, opts );

    for( const ceelo::AnalyticPeakResultT<T> &r : results )
    {
      if( !r.unmatched_energies.empty() )
        throw std::runtime_error( "CascadeSummingCalc: efficiency undefined at "
                    + std::to_string(r.unmatched_energies[0]) + " keV" );
    }

    return results;
  }//evaluate(...)

  /** Whether evaluations apply the gamma-gamma angular correlation; see the constructor. */
  bool angularCorrelation() const { return m_angular_correlation; }

private:
  std::vector<ceelo::PeakWindow> m_windows;
  bool m_angular_correlation = true;
  std::vector<double> m_partner_energies;
  std::vector<double> m_partner_fep_int, m_partner_tot_int;
  ShieldScatterAugment m_scatter;

  //Cascade cache: keyed by (nuclide, age bucket).  Age enters the branch
  // weights only through progeny in-growth, so ages are bucketed (~2% steps in
  // log age) to avoid re-enumerating per fit iteration when the age is being
  // fit.  The first age to reach a bucket defines its entry (short-lived
  // progeny grow in proportion to age, so weights can vary by ~2% within a
  // bucket); every evaluation in the bucket then uses that one entry.
  struct CachedCascades
  {
    std::shared_ptr<const std::vector<ceelo::DecayCascade>> cascades;
    std::shared_ptr<const ceelo::AnalyticCascadeModel> model;  //owns a reference to `cascades`
    double age = 0.0;  //the age (PhysicalUnits) they were enumerated at
  };

  /** The cache entry for (nuc, bucket of age), enumerating and preparing it on first use. */
  CachedCascades cachedCascades( const SandiaDecay::Nuclide *nuc, const double age ) const;

  mutable std::mutex m_cascade_mutex;
  mutable std::map<std::pair<const SandiaDecay::Nuclide *,int>, CachedCascades> m_cascades;
};//class CascadeSummingCalc

}//namespace GammaInteractionCalc

#endif //CascadeSummingCalc_h
