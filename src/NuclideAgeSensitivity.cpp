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
#include <limits>
#include <cassert>
#include <sstream>
#include <algorithm>

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/NuclideAgeSensitivity.h"

using namespace std;

namespace
{
  // Thresholds for the nuclide-only rule.
  //  A line must be at least this fraction of the strongest line, at the same age, to count; weaker
  //  lines are not expected to be measurable alongside the main lines.  Relative (not absolute per
  //  decay) so nuclides with weak emissions per decay (ex. Pu241 via U237) are treated fairly.
  const double ns_min_rel_intensity = 1.0E-3;

  //  The "strongest line" a line is compared to is the strongest within this factor in energy.  Lines
  //  far apart in energy see very different detection efficiency, attenuation, and continuum, so a
  //  global comparison would discard weak high-energy lines that are routinely measured (ex. Pa233's
  //  311.9 keV in aged Am241, next to Am241's own 335.4 keV, both ~1E-5 of its 59.5 keV).
  const double ns_local_band_factor = 2.0;

  //  ... but a line must also be at least this fraction of the strongest line anywhere, so the few,
  //  vanishingly weak, lines in an otherwise empty energy region don't count (ex. Pa234 926 keV from
  //  U238 ingrowth in Pu242, at ~1E-11 per decay).
  const double ns_min_global_rel_intensity = 1.0E-5;

  //  Line-ratio change (fractional) that counts as the spectrum changing.  Also bounds the bias from
  //  fixing the age of a nuclide that fails the rule (relevant to MakeDrf and similar).
  const double ns_min_ratio_change = 0.02;

  //  Lines below this energy (mostly L x-rays) are not considered by the nuclide-only rule; they are
  //  rarely quantitatively usable, and would otherwise often be the normalizing "strongest line".
  const double ns_min_energy_kev = 25.0;

  //  Emitter activity, relative to the parent's, below which a value is treated as zero; this is far
  //  below anything measurable, and absorbs round-off from the double precision Bateman solution.
  const double ns_activity_floor = 1.0E-12;

  //  Delta chi2 below which two ages are considered indistinguishable by the data.
  const double ns_max_indistinguishable_chi2 = 1.0;

  //  The data-aware gate requires the age be determinable to within about a factor of e.
  const double ns_max_useful_sigma_ln_age = 1.0;

  const double ns_grid_points_per_decade = 8.0;

  //  The youngest age of a source we expect to analyze (seconds); see `min_age_of_interest()`.
  //  Ingrowth that finishes well before this (ex. Ba137m in Cs137, 2.55 m) doesn't make the age
  //  settable.  May become a user setting (0 for lab work with freshly separated sources); the tables
  //  are cached per nuclide, so changing it would require clearing those caches.
  const double ns_min_age_of_interest = PhysicalUnits::day;

  //  Floor on the age grid, so a zero `ns_min_age_of_interest` still gives a log-spaced grid.
  const double ns_min_grid_age = PhysicalUnits::second;

  const double ns_ln_min_change = std::log( 1.0 + ns_min_ratio_change );


  /** Nominal HPGe FWHM (keV), used to merge lines that would not be resolved. */
  double nominal_fwhm( const double energy )
  {
    return std::sqrt( 0.64 + 0.0021*energy );
  }


  bool is_photon( const SandiaDecay::ProductType type )
  {
    return (type == SandiaDecay::GammaParticle)
           || (type == SandiaDecay::XrayParticle)
           || (type == SandiaDecay::PositronParticle);
  }


  bool has_photons( const SandiaDecay::Nuclide *nuc )
  {
    for( const SandiaDecay::Transition *t : nuc->decaysToChildren )
    {
      for( const SandiaDecay::RadParticle &p : t->products )
      {
        if( is_photon(p.type) && (p.intensity > 0.0f) )
          return true;
      }
    }
    return false;
  }//has_photons(...)


  /** A group of lines that would not be resolved from each other; its intensity at grid age i is
   `sum_e yield_by_emitter[e] * emitter_activity[e][i]`. */
  struct Observable
  {
    double energy = 0.0;
    vector<pair<size_t,double>> yield_by_emitter;
  };


  /** Merges lines (passing `keep`) within a nominal FWHM of the first line of each group. */
  template<class Pred>
  vector<Observable> make_observables( const AgeSensitivity::NuclideAgeTable &table, Pred keep )
  {
    vector<Observable> answer;
    double group_start = -1.0;
    map<size_t,double> group;

    auto flush = [&](){
      if( group.empty() )
        return;
      Observable obs;
      obs.energy = group_start;
      obs.yield_by_emitter.assign( begin(group), end(group) );
      answer.push_back( std::move(obs) );
      group.clear();
    };

    for( const AgeSensitivity::ChainLine &line : table.lines )
    {
      if( !keep(line) || !(line.yield > 0.0) )
        continue;

      if( group.empty() || ((line.energy - group_start) > nominal_fwhm(group_start)) )
      {
        flush();
        group_start = line.energy;
      }
      group[line.emitter] += line.yield;
    }//for( const ChainLine &line : table.lines )

    flush();
    return answer;
  }//make_observables(...)


  /** Observable intensities, `[obs][age index]`, for age indexes [i_lo, i_hi]. */
  vector<vector<double>> observable_intensities( const AgeSensitivity::NuclideAgeTable &table,
                                                 const vector<Observable> &obs,
                                                 const size_t i_lo, const size_t i_hi )
  {
    vector<vector<double>> answer( obs.size(), vector<double>(i_hi - i_lo + 1, 0.0) );
    for( size_t m = 0; m < obs.size(); ++m )
    {
      for( size_t i = i_lo; i <= i_hi; ++i )
      {
        double sum = 0.0;
        for( const pair<size_t,double> &ey : obs[m].yield_by_emitter )
          sum += ey.second * table.emitter_activity[ey.first][i];
        answer[m][i - i_lo] = sum;
      }
    }
    return answer;
  }//observable_intensities(...)


  /** Marks which observables are significant: at least `ns_min_rel_intensity` of the strongest
   observable at the same age within `ns_local_band_factor` in energy, and `ns_min_global_rel_intensity`
   of the strongest overall.  `obs` must be sorted by energy. */
  vector<vector<bool>> significance( const vector<Observable> &obs, const vector<vector<double>> &intensities )
  {
    assert( obs.size() == intensities.size() );
    vector<vector<bool>> answer( intensities.size() );
    if( intensities.empty() )
      return answer;

    const size_t nages = intensities[0].size();
    vector<double> global_max( nages, 0.0 );
    for( const vector<double> &row : intensities )
      for( size_t i = 0; i < nages; ++i )
        global_max[i] = std::max( global_max[i], row[i] );

    size_t band_lo = 0, band_hi = 0;  //window [band_lo, band_hi) of observables near obs[m]
    for( size_t m = 0; m < obs.size(); ++m )
    {
      const double energy = obs[m].energy;
      while( (band_lo < m) && (obs[band_lo].energy < energy/ns_local_band_factor) )
        ++band_lo;
      band_hi = std::max( band_hi, m + 1 );
      while( (band_hi < obs.size()) && (obs[band_hi].energy <= energy*ns_local_band_factor) )
        ++band_hi;

      answer[m].resize( nages );
      for( size_t i = 0; i < nages; ++i )
      {
        double local_max = 0.0;
        for( size_t n = band_lo; n < band_hi; ++n )
          local_max = std::max( local_max, intensities[n][i] );
        answer[m][i] = (intensities[m][i] > 0.0)
                       && (intensities[m][i] >= ns_min_rel_intensity*local_max)
                       && (intensities[m][i] >= ns_min_global_rel_intensity*global_max[i]);
      }
    }//for( loop over observables )

    return answer;
  }//significance(...)


  /** Indexes of observables that are significant at least at two ages; the only ones pairs can be made of. */
  vector<size_t> candidate_observables( const vector<vector<bool>> &sig )
  {
    vector<size_t> answer;
    for( size_t m = 0; m < sig.size(); ++m )
    {
      if( std::count( begin(sig[m]), end(sig[m]), true ) >= 2 )
        answer.push_back( m );
    }
    return answer;
  }


  /** For each pair of candidate observables, the latest age index `k` (relative to the arrays) such
   that the pair's ln-ratio varies by at least the threshold over ages [k, end] (both significant).
   Returns -1 if no pair ever does.  If `best_range` is given, it gets the largest ln-ratio range of any
   pair over the whole range, and `best_pair` the pair. */
  long latest_changing_index( const vector<vector<double>> &intensities,
                              const vector<vector<bool>> &sig,
                              double *best_range, pair<size_t,size_t> *best_pair )
  {
    const vector<size_t> cands = candidate_observables( sig );
    long latest = -1;
    if( best_range )
      *best_range = 0.0;

    for( size_t a = 0; a < cands.size(); ++a )
    {
      const size_t m = cands[a];
      for( size_t b = a + 1; b < cands.size(); ++b )
      {
        const size_t n = cands[b];
        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        long latest_for_pair = -1;
        const long nages = static_cast<long>( intensities[m].size() );
        for( long i = nages - 1; i >= 0; --i )
        {
          if( !sig[m][i] || !sig[n][i] )
            continue;
          const double r = std::log( intensities[m][i] / intensities[n][i] );
          lo = std::min( lo, r );
          hi = std::max( hi, r );
          if( (latest_for_pair < 0) && ((hi - lo) >= ns_ln_min_change) )
            latest_for_pair = i;
        }//for( loop backwards over ages )

        latest = std::max( latest, latest_for_pair );
        if( best_range && (hi > lo) && ((hi - lo) > *best_range) )
        {
          *best_range = hi - lo;
          if( best_pair )
            *best_pair = { m, n };
        }
      }//for( loop over second observable )
    }//for( loop over first observable )

    return latest;
  }//latest_changing_index(...)


  /** Index range of `table.ages` inside [lo, hi]; returns false if none. */
  bool index_range( const vector<double> &ages, const double lo, const double hi, size_t &i_lo, size_t &i_hi )
  {
    i_lo = ages.size();
    i_hi = 0;
    for( size_t i = 0; i < ages.size(); ++i )
    {
      if( (ages[i] >= lo*(1.0 - 1.0E-9)) && (ages[i] <= hi*(1.0 + 1.0E-9)) )
      {
        i_lo = std::min( i_lo, i );
        i_hi = std::max( i_hi, i );
      }
    }
    return (i_lo <= i_hi) && (i_lo < ages.size());
  }//index_range(...)


  /** True if emitter `e`'s activity, relative to the parent's, changes by at least the rule's
   threshold (or goes between zero and non-zero) over the plausible age range.  No yield threshold.
   */
  bool emitter_activity_changes( const AgeSensitivity::NuclideAgeTable &table, const size_t e )
  {
    size_t i_lo = 0, i_hi = 0;
    if( (e >= table.emitter_activity.size())
       || !index_range( table.ages, table.plausible_min_age, table.plausible_max_age, i_lo, i_hi ) )
      return false;

    const vector<double> &act = table.emitter_activity[e];
    bool any_zero = false, any_positive = false;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for( size_t i = i_lo; i <= i_hi; ++i )
    {
      if( act[i] > 0.0 )
      {
        any_positive = true;
        lo = std::min( lo, std::log(act[i]) );
        hi = std::max( hi, std::log(act[i]) );
      }else
      {
        any_zero = true;
      }
    }

    return any_positive && (any_zero || ((hi - lo) >= ns_ln_min_change));
  }//emitter_activity_changes(...)


  std::optional<double> compute_saturation_age( const AgeSensitivity::NuclideAgeTable &tbl,
                                                const std::vector<std::pair<double,double>> *energy_ranges )
  {
    using AgeSensitivity::ChainLine;
    const AgeSensitivity::NuclideAgeTable * const table = &tbl;
    if( table->ages.empty() )
      return std::nullopt;

    // Only the plausible range: past it the parent has decayed away, and long-lived descendants pile up
    //  relative to it, which is not a meaningful "aging".
    size_t i_lo = 0, i_hi = 0;
    if( !index_range( table->ages, table->plausible_min_age, table->plausible_max_age, i_lo, i_hi ) )
      return std::nullopt;
  
    const vector<Observable> obs = make_observables( *table, [energy_ranges]( const ChainLine &l ) -> bool {
      if( !energy_ranges )
        return (l.energy >= ns_min_energy_kev);
      for( const pair<double,double> &r : *energy_ranges )
      {
        if( (l.energy >= r.first) && (l.energy <= r.second) )
          return true;
      }
      return false;
    } );
  
    // A line significant at any plausible age counts at all ages: a line that becomes weak relative to
    //  the ingrowing ones (ex. Pu241's 208 keV vs Am241's 59.5 keV) usually stays measurable, since
    //  detection efficiency and attenuation rarely favor the line that grew in.
    const vector<vector<double>> intensities = observable_intensities( *table, obs, i_lo, i_hi );
    vector<vector<bool>> sig = significance( obs, intensities );
    for( size_t m = 0; m < sig.size(); ++m )
    {
      const bool ever = std::count( begin(sig[m]), end(sig[m]), true ) > 0;
      for( size_t i = 0; i < sig[m].size(); ++i )
        sig[m][i] = ever && (intensities[m][i] > 0.0);
    }
    const long latest = latest_changing_index( intensities, sig, nullptr, nullptr );
  
    if( latest < 0 )
      return table->ages[i_lo];  //Never changes over the range; "saturated" from the start.
  
    const size_t sat_index = i_lo + static_cast<size_t>( latest ) + 1;
    if( sat_index >= i_hi )
      return std::nullopt;     //Still changing at the end of the plausible range.
  
    return table->ages[sat_index];
  }//compute_saturation_age(...)


  shared_ptr<const AgeSensitivity::NuclideAgeTable> build_table( const SandiaDecay::Nuclide *nuc )
  {
    auto table = make_shared<AgeSensitivity::NuclideAgeTable>();
    table->nuclide = nuc;

    const double hl = nuc->halfLife;
    const double default_age = PeakDef::defaultDecayTime( nuc );
    table->plausible_min_age = std::max( ns_min_grid_age,
                                         std::min( AgeSensitivity::min_age_of_interest(), 0.1*hl ) );
    table->plausible_max_age = std::max( std::min( 10.0*hl, 100.0*PhysicalUnits::year ), default_age );
    table->plausible_max_age = std::max( table->plausible_max_age, 10.0*table->plausible_min_age );
    // Without photon-emitting descendants the age changes nothing, so keep the usual default (often 0)
    table->fixed_age = default_age;

    if( nuc->isStable() || nuc->decaysToStableChildren() )
      return table;

    // The age grid is built from the half-life, so guard against malformed decay data
    assert( (hl > 0.0) && std::isfinite(hl) );
    if( !(hl > 0.0) || !std::isfinite(hl) )
      return table;

    // Photon-emitting chain members, and their lines
    const vector<const SandiaDecay::Nuclide *> chain = nuc->descendants();
    for( const SandiaDecay::Nuclide *member : chain )
    {
      if( !member || member->isStable() || !has_photons(member) )
        continue;

      const size_t index = table->emitters.size();
      table->emitters.push_back( member );
      for( const SandiaDecay::Transition *t : member->decaysToChildren )
      {
        for( const SandiaDecay::RadParticle &p : t->products )
        {
          if( !is_photon(p.type) || !(p.intensity > 0.0f) )
            continue;

          AgeSensitivity::ChainLine line;
          line.emitter = index;
          if( p.type == SandiaDecay::PositronParticle )
          {
            line.energy = 510.998950;
            line.yield = 2.0 * t->branchRatio * p.intensity;
          }else
          {
            line.energy = p.energy;
            line.yield = t->branchRatio * p.intensity;
          }
          table->lines.push_back( line );
        }//for( loop over products )
      }//for( loop over transitions )
    }//for( loop over chain members )

    std::sort( begin(table->lines), end(table->lines),
      []( const AgeSensitivity::ChainLine &lhs, const AgeSensitivity::ChainLine &rhs ){
        return lhs.energy < rhs.energy;
    } );

    bool any_progeny_emitter = false;
    for( const SandiaDecay::Nuclide *e : table->emitters )
      any_progeny_emitter |= (e != nuc);
    if( !any_progeny_emitter )
      return table;

    // The age grid: log-spaced, plus the plausible limits and the fixed age
    const double grid_lo = std::min( table->plausible_min_age, 60.0*PhysicalUnits::second );
    const double grid_hi = std::max( table->plausible_max_age,
                                     std::min( 200.0*PhysicalUnits::year, 50.0*hl ) );
    const double ndecades = std::log10( grid_hi / grid_lo );
    const size_t npoints = static_cast<size_t>( std::ceil( ns_grid_points_per_decade*ndecades ) ) + 1;
    for( size_t i = 0; i < npoints; ++i )
      table->ages.push_back( grid_lo * std::pow( 10.0, ndecades*i/(npoints - 1.0) ) );
    table->ages.push_back( table->plausible_min_age );
    table->ages.push_back( table->plausible_max_age );
    std::sort( begin(table->ages), end(table->ages) );
    table->ages.erase( std::unique( begin(table->ages), end(table->ages),
                         []( double a, double b ){ return std::fabs(a - b) < 1.0E-6*b; } ),
                       end(table->ages) );

    // Emitter activities relative to the parent's, at each age
    SandiaDecay::NuclideMixture mixture;
    mixture.addNuclideByActivity( nuc, 1.0 );

    map<const SandiaDecay::Nuclide *,size_t> emitter_index;
    for( size_t e = 0; e < table->emitters.size(); ++e )
      emitter_index[table->emitters[e]] = e;

    table->emitter_activity.assign( table->emitters.size(), vector<double>(table->ages.size(), 0.0) );
    for( size_t i = 0; i < table->ages.size(); ++i )
    {
      const vector<SandiaDecay::NuclideActivityPair> acts = mixture.activity( table->ages[i] );
      double parent_act = 0.0;
      for( const SandiaDecay::NuclideActivityPair &na : acts )
        parent_act = (na.nuclide == nuc) ? na.activity : parent_act;

      if( !(parent_act > 0.0) || std::isinf(parent_act) )
        continue;

      for( const SandiaDecay::NuclideActivityPair &na : acts )
      {
        const auto pos = emitter_index.find( na.nuclide );
        if( pos == end(emitter_index) )
          continue;
        const double rel = na.activity / parent_act;
        table->emitter_activity[pos->second][i] = (rel >= ns_activity_floor && !std::isinf(rel)) ? rel : 0.0;
      }
    }//for( loop over ages )

    // The nuclide-only rule, over the plausible range
    size_t i_lo = 0, i_hi = 0;
    if( index_range( table->ages, table->plausible_min_age, table->plausible_max_age, i_lo, i_hi ) )
    {
      const vector<Observable> obs = make_observables( *table, []( const AgeSensitivity::ChainLine &l ){
        return l.energy >= ns_min_energy_kev;
      } );
      const vector<vector<double>> intensities = observable_intensities( *table, obs, i_lo, i_hi );
      const vector<vector<bool>> sig = significance( obs, intensities );

      double best_range = 0.0;
      pair<size_t,size_t> best_pair{ 0, 0 };
      const long latest = latest_changing_index( intensities, sig, &best_range, &best_pair );
      table->age_changes_spectrum = (latest >= 0);
      table->best_pair_ln_ratio_range = best_range;
      if( best_range > 0.0 )
      {
        const size_t mn[2] = { best_pair.first, best_pair.second };
        for( size_t j = 0; j < 2; ++j )
        {
          const Observable &o = obs[mn[j]];
          table->best_pair_energy[j] = o.energy;
          // Name the emitter with the largest contribution at the end of the range
          double max_contrib = -1.0;
          for( const pair<size_t,double> &ey : o.yield_by_emitter )
          {
            const double contrib = ey.second * table->emitter_activity[ey.first][i_hi];
            if( contrib > max_contrib )
            {
              max_contrib = contrib;
              table->best_pair_emitter[j] = table->emitters[ey.first];
            }
          }
        }//for( j )
      }//if( best_range > 0.0 )
    }//if( plausible range has grid points )

    // Settable if any descendant's lines change in intensity at all, however weak
    for( size_t e = 0; !table->age_can_be_set && (e < table->emitters.size()); ++e )
      table->age_can_be_set = (table->emitters[e] != nuc) && emitter_activity_changes( *table, e );
    // (two emitters each changing just under 2% can change a line ratio by more than 2%)
    table->age_can_be_set |= table->age_changes_spectrum;

    // The spectrum at the fixed age then represents any plausible age
    table->fixed_age = std::min( std::max( default_age, table->plausible_min_age ), table->plausible_max_age );
    if( table->age_changes_spectrum )
      table->saturation_age = compute_saturation_age( *table, nullptr );

    return table;
  }//build_table(...)


  /** Linear interpolation, in ln(age), of `values` (on `ages`) at `age`; clamped at the ends. */
  double interpolate( const vector<double> &ages, const vector<double> &values, const double age )
  {
    assert( !ages.empty() && (ages.size() == values.size()) );
    if( age <= ages.front() )
      return values.front();
    if( age >= ages.back() )
      return values.back();
    const size_t upper = static_cast<size_t>( std::upper_bound( begin(ages), end(ages), age ) - begin(ages) );
    const size_t lower = upper - 1;
    const double frac = std::log(age/ages[lower]) / std::log(ages[upper]/ages[lower]);
    return values[lower] + frac*(values[upper] - values[lower]);
  }


  /** Chi2 separation, profiling the activity if `profiled`, between responses `p0` (taken as the truth,
   measured with weights `w`) and `p1`. */
  double chi2_separation( const vector<double> &p0, const vector<double> &p1,
                          const vector<double> &w, const bool profiled )
  {
    double sum_w = 0.0, sum_wr = 0.0, sum_wrr = 0.0, sum_fixed = 0.0;
    for( size_t p = 0; p < p0.size(); ++p )
    {
      if( !(p0[p] > 0.0) || !(w[p] > 0.0) )
        continue;
      const double r = p1[p] / p0[p];
      sum_w += w[p];
      sum_wr += w[p]*r;
      sum_wrr += w[p]*r*r;
      sum_fixed += w[p]*(r - 1.0)*(r - 1.0);
    }

    if( !profiled )
      return sum_fixed;
    if( !(sum_wrr > 0.0) )
      return 0.0;
    return std::max( 0.0, sum_w - sum_wr*sum_wr/sum_wrr );
  }//chi2_separation(...)
}//namespace


namespace AgeSensitivity
{

std::shared_ptr<const NuclideAgeTable> age_table( const SandiaDecay::Nuclide *nuc )
{
  if( !nuc )
    return nullptr;

  // Nuclide pointers from DecayDataBaseServer are valid for the life of the program, so are safe
  //  keys; tables are immutable once built.  Building one is ~ms, so we build outside the lock.
  static std::mutex s_mutex;
  static map<const SandiaDecay::Nuclide *,shared_ptr<const NuclideAgeTable>> s_cache;
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    const auto pos = s_cache.find( nuc );
    if( pos != end(s_cache) )
      return pos->second;
  }

  shared_ptr<const NuclideAgeTable> table = build_table( nuc );

  std::lock_guard<std::mutex> lock( s_mutex );
  s_cache[nuc] = table;
  return table;
}//age_table(...)


bool age_changes_spectrum( const SandiaDecay::Nuclide *nuc )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  return table && table->age_changes_spectrum;
}


double min_age_of_interest()
{
  return ns_min_age_of_interest;
}


bool age_can_be_set( const SandiaDecay::Nuclide *nuc )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  return table && table->age_can_be_set;
}


double fixed_age( const SandiaDecay::Nuclide *nuc )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  return table ? table->fixed_age : 0.0;
}


bool line_depends_on_age( const SandiaDecay::Nuclide *nuc, const SandiaDecay::Nuclide *emitter )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  if( !table || !emitter )
    return false;

  const auto pos = std::find( begin(table->emitters), end(table->emitters), emitter );
  if( pos == end(table->emitters) )
    return false;
  return emitter_activity_changes( *table, static_cast<size_t>( pos - begin(table->emitters) ) );
}//line_depends_on_age(...)


std::optional<double> saturation_age( const SandiaDecay::Nuclide *nuc,
                                      const std::vector<std::pair<double,double>> *energy_ranges )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  if( !table )
    return std::nullopt;
  if( !energy_ranges )
    return table->saturation_age;

  // Fits may ask for the same nuclide and ranges many times, so cache these too
  using Key = std::pair<const SandiaDecay::Nuclide *, std::vector<std::pair<double,double>>>;
  static std::mutex s_range_mutex;
  static std::map<Key, std::optional<double>> s_range_cache;

  Key key( nuc, *energy_ranges );
  {
    std::lock_guard<std::mutex> lock( s_range_mutex );
    const auto pos = s_range_cache.find( key );
    if( pos != end(s_range_cache) )
      return pos->second;
  }

  const std::optional<double> answer = compute_saturation_age( *table, energy_ranges );

  std::lock_guard<std::mutex> lock( s_range_mutex );
  if( s_range_cache.size() > 1000 )  // ROIs vary between problems; dont grow without bound
    s_range_cache.clear();
  s_range_cache.emplace( std::move(key), answer );
  return answer;
}//saturation_age(...)


bool lines_depend_on_age( const SandiaDecay::Nuclide *nuc,
                          const std::vector<std::pair<double,double>> &energy_ranges )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  if( !table || !table->age_changes_spectrum )
    return false;

  // `saturation_age` gives the first plausible grid age if the lines never change
  size_t i_lo = 0, i_hi = 0;
  if( !index_range( table->ages, table->plausible_min_age, table->plausible_max_age, i_lo, i_hi ) )
    return false;
  const std::optional<double> saturation = saturation_age( nuc, &energy_ranges );
  return !saturation || (*saturation > table->ages[i_lo]);
}//lines_depend_on_age(...)


double gate_low_age( const SandiaDecay::Nuclide *nuc, const double starting_age )
{
  const shared_ptr<const NuclideAgeTable> table = age_table( nuc );
  if( !table || table->ages.empty() )
    return 0.0;

  double lo = table->plausible_min_age;
  if( starting_age > 0.0 )
    lo = std::min( lo, 0.3*starting_age );
  return std::max( lo, table->ages.front() );
}//gate_low_age(...)


AgeConstraint age_constraint( const std::vector<GroupMember> &members,
                              const double gate_lo, const double gate_hi )
{
  AgeConstraint answer;
  answer.best_sigma_ln_age = std::numeric_limits<double>::infinity();

  // The gate can't extend past the members' age grids (and may be given as infinite)
  double grid_max = 0.0;
  for( const GroupMember &member : members )
  {
    const shared_ptr<const NuclideAgeTable> table = age_table( member.nuclide );
    if( table && !table->ages.empty() )
      grid_max = std::max( grid_max, table->ages.back() );
  }
  const double gate_end = std::min( gate_hi, grid_max );

  if( !(gate_lo > 0.0) || !(gate_end > gate_lo) )
    return answer;

  // Common grid over the gate
  const double ndecades = std::log10( gate_end / gate_lo );
  const size_t npoints = std::max( size_t(3),
                                   static_cast<size_t>( std::ceil( ns_grid_points_per_decade*ndecades ) ) + 1 );
  for( size_t i = 0; i < npoints; ++i )
    answer.ages.push_back( gate_lo * std::pow( 10.0, ndecades*i/(npoints - 1.0) ) );
  const size_t nages = answer.ages.size();

  answer.responses.resize( members.size() );
  answer.weights.resize( members.size() );
  answer.profiled.resize( members.size(), true );

  bool any_ageable = false, any_peak = false;
  for( size_t mi = 0; mi < members.size(); ++mi )
  {
    const GroupMember &member = members[mi];
    const shared_ptr<const NuclideAgeTable> table = age_table( member.nuclide );
    answer.profiled[mi] = member.activity_profiled;
    answer.responses[mi].assign( member.peaks.size(), vector<double>(nages, 0.0) );
    answer.weights[mi].assign( member.peaks.size(), 0.0 );
    if( !table )
      continue;

    any_ageable |= table->age_changes_spectrum;

    // Emitter activities interpolated to the common grid; nuclides without a grid (no progeny
    //  photons) only have the parent, at unit relative activity.
    vector<vector<double>> act( table->emitters.size(), vector<double>(nages, 1.0) );
    if( !table->ages.empty() )
    {
      for( size_t e = 0; e < table->emitters.size(); ++e )
        for( size_t i = 0; i < nages; ++i )
          act[e][i] = interpolate( table->ages, table->emitter_activity[e], answer.ages[i] );
    }

    // Attribute each chain line to the nearest of this member's peaks within that peak's window
    vector<vector<double>> &resp = answer.responses[mi];
    vector<bool> got_line( member.peaks.size(), false );
    for( const ChainLine &line : table->lines )
    {
      size_t nearest = member.peaks.size();
      double nearest_dist = std::numeric_limits<double>::infinity();
      for( size_t p = 0; p < member.peaks.size(); ++p )
      {
        const PeakInput &peak = member.peaks[p];
        const double dist = std::fabs( line.energy - peak.energy );
        const bool inside = (peak.half_width > 0.0) ? (dist <= peak.half_width) : (dist < 1.0E-3);
        if( inside && (dist < nearest_dist) )
        {
          nearest = p;
          nearest_dist = dist;
        }
      }
      if( nearest >= member.peaks.size() )
        continue;

      got_line[nearest] = true;
      for( size_t i = 0; i < nages; ++i )
        resp[nearest][i] += line.yield * act[line.emitter][i];
    }//for( loop over chain lines )

    for( size_t p = 0; p < member.peaks.size(); ++p )
    {
      const PeakInput &peak = member.peaks[p];
      answer.weights[mi][p] = std::max( 0.0, peak.weight );
      any_peak |= (peak.weight > 0.0);

      if( got_line[p] )
        continue;

      // No line in the window; fall back to the emitter of the peak's transition
      const auto pos = std::find( begin(table->emitters), end(table->emitters), peak.emitter );
      if( pos != end(table->emitters) )
        resp[p] = act[pos - begin(table->emitters)];
    }//for( loop over peaks )
  }//for( loop over members )

  answer.no_sensitivity = !any_ageable || !any_peak;

  // Structural test: some pair of a member's peaks (or a single peak, if activity is fixed) whose
  //  response ratio changes over the gate.
  bool degenerate = true;
  for( size_t mi = 0; degenerate && (mi < members.size()); ++mi )
  {
    const vector<vector<double>> &resp = answer.responses[mi];
    const vector<double> &w = answer.weights[mi];
    for( size_t p = 0; degenerate && (p < resp.size()); ++p )
    {
      if( !(w[p] > 0.0) )
        continue;

      const size_t q_begin = answer.profiled[mi] ? (p + 1) : p;
      for( size_t q = q_begin; degenerate && (q < resp.size()); ++q )
      {
        if( !(w[q] > 0.0) )
          continue;

        double lo = std::numeric_limits<double>::infinity(), hi = -lo;
        size_t nvalid = 0;
        for( size_t i = 0; i < nages; ++i )
        {
          const double num = resp[p][i];
          const double den = (q == p) ? 1.0 : resp[q][i];
          if( !(num > 0.0) || !(den > 0.0) )
            continue;
          const double r = std::log( num / den );
          lo = std::min( lo, r );
          hi = std::max( hi, r );
          nvalid += 1;
        }
        if( (nvalid >= 2) && ((hi - lo) >= ns_ln_min_change) )
          degenerate = false;
      }//for( loop over q )
    }//for( loop over p )
  }//for( loop over members )

  answer.structurally_degenerate = degenerate;

  // Fisher information for ln(age), with activities profiled
  answer.sigma_ln_age.assign( nages, std::numeric_limits<double>::infinity() );
  vector<vector<vector<double>>> grads( members.size() );
  for( size_t mi = 0; mi < members.size(); ++mi )
  {
    const vector<vector<double>> &resp = answer.responses[mi];
    grads[mi].assign( resp.size(), vector<double>(nages, 0.0) );
    for( size_t p = 0; p < resp.size(); ++p )
    {
      for( size_t i = 0; i < nages; ++i )
      {
        const size_t i0 = (i == 0) ? 0 : (i - 1);
        const size_t i1 = std::min( i + 1, nages - 1 );
        if( !(resp[p][i0] > 0.0) || !(resp[p][i1] > 0.0) || (i0 == i1) )
          continue;
        grads[mi][p][i] = std::log( resp[p][i1]/resp[p][i0] ) / std::log( answer.ages[i1]/answer.ages[i0] );
      }
    }
  }//for( loop over members )

  for( size_t i = 0; i < nages; ++i )
  {
    double info = 0.0;
    for( size_t mi = 0; mi < members.size(); ++mi )
    {
      double sw = 0.0, swg = 0.0, swgg = 0.0;
      for( size_t p = 0; p < grads[mi].size(); ++p )
      {
        const double w = answer.weights[mi][p];
        if( !(w > 0.0) || !(answer.responses[mi][p][i] > 0.0) )
          continue;
        const double g = grads[mi][p][i];
        sw += w;
        swg += w*g;
        swgg += w*g*g;
      }
      info += swgg - ((answer.profiled[mi] && (sw > 0.0)) ? (swg*swg/sw) : 0.0);
    }//for( loop over members )

    if( info > 0.0 )
      answer.sigma_ln_age[i] = 1.0 / std::sqrt( info );

    if( answer.sigma_ln_age[i] < answer.best_sigma_ln_age )
    {
      answer.best_sigma_ln_age = answer.sigma_ln_age[i];
      answer.best_age = answer.ages[i];
    }
  }//for( loop over ages )

  answer.constrainable = !answer.no_sensitivity && !answer.structurally_degenerate
                         && (answer.best_sigma_ln_age <= ns_max_useful_sigma_ln_age);

  // Peaks ordered by their contribution at the best age
  {
    const size_t i = static_cast<size_t>( std::find( begin(answer.ages), end(answer.ages), answer.best_age )
                                          - begin(answer.ages) );
    vector<pair<double,pair<size_t,size_t>>> contribs;
    for( size_t mi = 0; (i < nages) && (mi < members.size()); ++mi )
    {
      double sw = 0.0, swg = 0.0;
      for( size_t p = 0; p < grads[mi].size(); ++p )
      {
        sw += answer.weights[mi][p];
        swg += answer.weights[mi][p] * grads[mi][p][i];
      }
      const double gbar = (answer.profiled[mi] && (sw > 0.0)) ? (swg / sw) : 0.0;
      for( size_t p = 0; p < grads[mi].size(); ++p )
      {
        const double d = grads[mi][p][i] - gbar;
        const double c = answer.weights[mi][p] * d * d;
        if( c > 0.0 )
          contribs.push_back( { c, { mi, p } } );
      }
    }
    std::sort( begin(contribs), end(contribs), []( const auto &l, const auto &r ){ return l.first > r.first; } );
    for( const auto &c : contribs )
      answer.informative_peaks.push_back( c.second );
  }

  // Effective maximum age: smallest grid age that can't be distinguished from any older one
  if( !answer.no_sensitivity && !answer.structurally_degenerate )
  {
    for( size_t i = 0; i + 1 < nages; ++i )
    {
      double max_chi2 = 0.0;
      for( size_t j = i + 1; (j < nages) && (max_chi2 < ns_max_indistinguishable_chi2); ++j )
      {
        double chi2 = 0.0;
        for( size_t mi = 0; mi < members.size(); ++mi )
        {
          vector<double> p0( answer.responses[mi].size() ), p1( answer.responses[mi].size() );
          for( size_t p = 0; p < p0.size(); ++p )
          {
            p0[p] = answer.responses[mi][p][i];
            p1[p] = answer.responses[mi][p][j];
          }
          chi2 += chi2_separation( p0, p1, answer.weights[mi], answer.profiled[mi] );
        }
        max_chi2 = std::max( max_chi2, chi2 );
      }//for( loop over older ages )

      if( max_chi2 < ns_max_indistinguishable_chi2 )
      {
        answer.effective_max_age = answer.ages[i];
        break;
      }
    }//for( loop over ages )
  }else if( !answer.no_sensitivity || any_peak )
  {
    answer.effective_max_age = answer.ages.front();
  }

  return answer;
}//age_constraint(...)


bool AgeConstraint::is_lower_limit( const double fitted_age ) const
{
  if( ages.empty() )
    return false;

  if( fitted_age >= ages.back() )
    return effective_max_age.has_value();

  vector<vector<double>> at_fit( responses.size() );
  for( size_t mi = 0; mi < responses.size(); ++mi )
  {
    at_fit[mi].resize( responses[mi].size() );
    for( size_t p = 0; p < responses[mi].size(); ++p )
      at_fit[mi][p] = interpolate( ages, responses[mi][p], fitted_age );
  }

  for( size_t j = 0; j < ages.size(); ++j )
  {
    if( ages[j] <= fitted_age )
      continue;

    double chi2 = 0.0;
    for( size_t mi = 0; mi < responses.size(); ++mi )
    {
      vector<double> p1( responses[mi].size() );
      for( size_t p = 0; p < p1.size(); ++p )
        p1[p] = responses[mi][p][j];
      chi2 += chi2_separation( at_fit[mi], p1, weights[mi], profiled[mi] );
    }
    if( chi2 >= ns_max_indistinguishable_chi2 )
      return false;
  }//for( loop over older ages )

  return true;
}//is_lower_limit(...)


double AgeConstraint::sigma_ln_age_at( const double age ) const
{
  if( ages.empty() )
    return std::numeric_limits<double>::infinity();

  // Interpolate the information (1/sigma^2), which is finite where sigma is infinite
  vector<double> info( sigma_ln_age.size() );
  for( size_t i = 0; i < info.size(); ++i )
    info[i] = std::isinf( sigma_ln_age[i] ) ? 0.0 : 1.0/(sigma_ln_age[i]*sigma_ln_age[i]);
  const double f = interpolate( ages, info, age );
  return (f > 0.0) ? 1.0/std::sqrt(f) : std::numeric_limits<double>::infinity();
}//sigma_ln_age_at(...)


namespace
{
  struct TimeUnit
  {
    const char *name;
    double value;
  };

  TimeUnit lower_limit_unit( const double age )
  {
    if( age >= PhysicalUnits::year )
      return { "y", PhysicalUnits::year };
    if( age >= PhysicalUnits::day )
      return { "d", PhysicalUnits::day };
    if( age >= PhysicalUnits::hour )
      return { "h", PhysicalUnits::hour };
    if( age >= PhysicalUnits::minute )
      return { "min", PhysicalUnits::minute };
    return { "s", PhysicalUnits::second };
  }

  /** Rounds `value` down to 1 significant figure (2 if the leading digit is 1). */
  double round_down_sig( const double value )
  {
    if( !(value > 0.0) || std::isinf(value) )
      return 0.0;
    const double expon = std::floor( std::log10( value ) );
    const double leading = std::floor( value / std::pow(10.0, expon) + 1.0E-9 );
    const double ndigits = (leading < 2.0) ? 2.0 : 1.0;
    const double scale = std::pow( 10.0, expon - ndigits + 1.0 );
    return scale * std::floor( value/scale + 1.0E-9 );
  }
}//namespace


double lower_limit_age_rounded( const double age )
{
  const TimeUnit unit = lower_limit_unit( age );
  return unit.value * round_down_sig( age / unit.value );
}


std::string lower_limit_age_str( const double age, const bool include_plus )
{
  const TimeUnit unit = lower_limit_unit( age );
  const double value = round_down_sig( age / unit.value );
  ostringstream strm;
  strm << value << (include_plus ? "+ " : " ") << unit.name;
  return strm.str();
}//lower_limit_age_str(...)

}//namespace AgeSensitivity
