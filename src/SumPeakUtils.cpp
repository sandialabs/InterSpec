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

#include <set>
#include <map>
#include <cmath>
#include <mutex>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>

#include "SpecUtils/SpecFile.h"

#include "SandiaDecay/SandiaDecay.h"

#include "cascade/CascadeTypes.h"
#include "cascade/SandiaDecayCascade.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/PhysicalUnits.h"

using namespace std;

namespace
{
  double significance( const PeakDef &p )
  {
    return (p.peakAreaUncert() > 0.0) ? (p.peakArea() / p.peakAreaUncert()) : 0.0;
  }

  double fwhm_of( const PeakDef &p )
  {
    return p.gausPeak() ? p.fwhm() : 0.5*p.roiWidth();
  }

  /** The source label two constituent peaks share (as PeakDef::setSumPeak takes it), if any. */
  void shared_label( const PeakDef &a, const PeakDef &b, SumPeakUtils::Candidate &cand )
  {
    if( a.parentNuclide() && (a.parentNuclide() == b.parentNuclide()) )
      cand.label_nuclide = a.parentNuclide();
    else if( a.xrayElement() && (a.xrayElement() == b.xrayElement()) )
      cand.label_element = a.xrayElement();
    else if( a.reaction() && (a.reaction() == b.reaction()) )
      cand.label_reaction = a.reaction();
  }//shared_label(...)
}//namespace


namespace SumPeakUtils
{

NuclideCascades nuclide_cascades( const SandiaDecay::Nuclide *nuc, const double age_seconds )
{
  NuclideCascades answer;
  if( !nuc )
    return answer;

  const double age = (age_seconds >= 0.0) ? age_seconds
                                          : (PeakDef::defaultDecayTime( nuc, nullptr ) / PhysicalUnits::second);

  // The adapter starts from a unit parent activity, decayed to `age`.
  const double parent_activity = std::exp( -nuc->decayConstant() * age );
  if( !(parent_activity > 0.0) || std::isinf(parent_activity) )
    return answer;

  answer.per_parent_decay = 1.0 / parent_activity;

  // Cache by nuclide and age (to a part in 1E6); building Eu-152's or a decay chain's cascades
  //  takes milliseconds, and the same few nuclides are asked for on every fit evaluation setup and
  //  reference-line update.  The cascades are immutable once built, so sharing them is safe.
  static std::mutex s_mutex;
  static map<pair<const SandiaDecay::Nuclide *,long long>,shared_ptr<const vector<ceelo::DecayCascade>>> s_cache;
  const long long age_key = std::llround( 1.0E6 * std::log1p( std::max( 0.0, age ) ) );
  const pair<const SandiaDecay::Nuclide *,long long> key( nuc, age_key );
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    const auto pos = s_cache.find( key );
    if( pos != end(s_cache) )
    {
      answer.cascades = pos->second;
      return answer;
    }
  }

  shared_ptr<const vector<ceelo::DecayCascade>> cascades;
  try
  {
    ceelo::cascade_adapter::CascadeOptions copt;
    copt.age_seconds = age;
    copt.prompt_equilibrium = false;
    copt.include_xrays = true;
    copt.vacancy_xray_model = false;  // x-rays linked to the gammas, and K x-rays to each other
    copt.include_annihilation = true;
    cascades = make_shared<vector<ceelo::DecayCascade>>( ceelo::cascade_adapter::build_cascades( nuc, copt ) );
  }catch( std::exception &e )
  {
    // The builder rejects inconsistent decay data; treat the nuclide as having no coincidences.
    cerr << "SumPeakUtils::nuclide_cascades: no cascades for " << nuc->symbol << ": " << e.what() << endl;
    cascades = make_shared<vector<ceelo::DecayCascade>>();
  }

  {
    std::lock_guard<std::mutex> lock( s_mutex );
    if( s_cache.size() > 256 )  //bounded; a session only uses a handful
      s_cache.clear();
    s_cache[key] = cascades;
  }

  answer.cascades = cascades;
  return answer;
}//nuclide_cascades(...)


double cascade_pair_probability( const NuclideCascades &nuc_cascades,
                                 const double e1, const double tol1,
                                 const double e2, const double tol2,
                                 std::string *type )
{
  const auto type_name = []( const ceelo::CascadeParticleType t ) -> const char * {
    switch( t )
    {
      case ceelo::CascadeParticleType::Gamma:    return "gamma";
      case ceelo::CascadeParticleType::Xray:     return "x-ray";
      case ceelo::CascadeParticleType::Annih511: return "annihilation";
    }
    return "photon";
  };

  if( type )
    type->clear();

  if( !nuc_cascades.cascades )
    return 0.0;

  const double per_parent_decay = nuc_cascades.per_parent_decay;

  double total = 0.0, largest = 0.0;
  for( const ceelo::DecayCascade &dc : *nuc_cascades.cascades )
  {
    std::set<std::pair<size_t,size_t>> seen;  // a link may be listed from either member
    for( size_t a = 0; a < dc.members.size(); ++a )
    {
      const ceelo::CascadeMember &ma = dc.members[a];

      // Two photons of this one line (a link always joins two different members)
      if( (ma.self_pair_prob > 0.0)
         && (fabs(ma.energy_keV - e1) <= tol1) && (fabs(ma.energy_keV - e2) <= tol2) )
      {
        const double prob = per_parent_decay * dc.branch_weight * ma.self_pair_prob;
        total += prob;
        if( prob > largest )
        {
          largest = prob;
          if( type )
            *type = string( type_name( ma.type ) ) + "-" + type_name( ma.type );
        }
      }//if( member a pairs with itself )

      for( const ceelo::CoincidenceLink &link : ma.coincident )
      {
        const size_t b = link.partner;
        if( (b >= dc.members.size()) || (b == a) || !seen.insert( {std::min(a,b), std::max(a,b)} ).second )
          continue;

        const ceelo::CascadeMember &mb = dc.members[b];
        const bool forward = (fabs(ma.energy_keV - e1) <= tol1) && (fabs(mb.energy_keV - e2) <= tol2);
        const bool backward = (fabs(ma.energy_keV - e2) <= tol2) && (fabs(mb.energy_keV - e1) <= tol1);
        if( !forward && !backward )
          continue;

        const double prob = per_parent_decay * dc.branch_weight * ma.intensity * link.prob;
        if( !(prob > 0.0) )
          continue;

        total += prob;
        if( prob > largest )
        {
          largest = prob;
          // Gamma last, so the names read "x-ray-gamma", "annihilation-gamma"
          const bool a_first = (ma.type != ceelo::CascadeParticleType::Gamma);
          if( type )
            *type = string( type_name( a_first ? ma.type : mb.type ) ) + "-" + type_name( a_first ? mb.type : ma.type );
        }
      }//for( loop over links of member a )
    }//for( loop over members )
  }//for( loop over cascades )

  return total;
}//cascade_pair_probability(...)


bool nuclide_has_line_near( const SandiaDecay::Nuclide *nuc, const double energy,
                            const double tol, const double min_yield )
{
  if( !nuc )
    return false;

  const double activity = 1.0*SandiaDecay::Bq;
  SandiaDecay::NuclideMixture mix;
  mix.addAgedNuclideByActivity( nuc, activity, PeakDef::defaultDecayTime( nuc, nullptr ) / PhysicalUnits::second );
  for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
  {
    if( ((erp.numPerSecond / activity) >= min_yield) && (fabs( erp.energy - energy ) <= tol) )
      return true;
  }

  return false;
}//nuclide_has_line_near(...)


double sum_match_tolerance( const double fwhm )
{
  return std::max( 0.5, 0.5*fwhm + 0.25 );
}


double peak_photon_energy( const PeakDef &peak )
{
  if( peak.hasSourceGammaAssigned() )
  {
    try
    {
      return peak.gammaParticleEnergy();
    }catch( std::exception & )
    {
    }
  }//if( peak.hasSourceGammaAssigned() )

  return peak.mean();
}//peak_photon_energy(...)


std::optional<double> tau_upper_bound( const double live_time, const double real_time,
                                       const double total_counts )
{
  if( !(live_time > 0.0) || !(total_counts > 0.0) )
    return std::nullopt;

  const double pileup_limit = max_pileup_tau_rate * live_time / total_counts;
  if( !(real_time > live_time) )
    return pileup_limit;

  return std::min( pileup_limit, (real_time - live_time) / total_counts );
}//tau_upper_bound(...)


// Euler's number (M_E is not standard C++)
constexpr double sm_e = 2.718281828459045;


double pileup_tau_true_rate( const double tau_r )
{
  // Newton's method on f(x) = x exp(-x) - y, from x = y; f is concave on [0,1) so the iterates
  //  rise monotonically to the root.  Converges to double precision in a few steps for y <= 0.3.
  const double y = std::min( std::max( tau_r, 0.0 ), 0.99 / sm_e );
  double x = y;
  for( int i = 0; i < 100; ++i )
  {
    const double ex = std::exp( -x );
    const double step = (x*ex - y) / ((1.0 - x) * ex);
    x -= step;
    if( fabs(step) <= 1.0E-15 * std::max( x, 1.0E-300 ) )
      break;
  }
  return x;
}//pileup_tau_true_rate(...)


double pileup_sum_in_factor( const double tau_n )
{
  const double x = std::max( tau_n, 0.0 );
  if( x < 1.0E-4 )
    return 1.0 + 1.5*x;
  return std::exp( 2.0*x ) * (-std::expm1( -x )) / x;
}//pileup_sum_in_factor(...)


double pileup_tau_from_first_order( const double first_order_tau, const double rate )
{
  if( !(first_order_tau > 0.0) || !(rate > 0.0) )
    return std::max( first_order_tau, 0.0 );

  // tau * factor(tau) increases with tau; bisect on [0, min(first_order_tau, 0.99/(e rate))]
  const auto effective = [rate]( const double tau ) -> double {
    return tau * pileup_sum_in_factor( pileup_tau_true_rate( tau * rate ) );
  };
  double lo = 0.0, hi = std::min( first_order_tau, 0.99 / (sm_e * rate) );
  if( effective( hi ) <= first_order_tau )
    return hi;
  for( int i = 0; i < 200; ++i )
  {
    const double mid = 0.5*(lo + hi);
    (effective( mid ) < first_order_tau) ? (lo = mid) : (hi = mid);
    if( (hi - lo) <= 1.0E-14 * hi )
      break;
  }
  return 0.5*(lo + hi);
}//pileup_tau_from_first_order(...)


}//namespace SumPeakUtils


namespace
{
  /** One self-sum peak's resolving time: the sum peak's energy, tau, its uncertainty, and a
   description; see #estimate_resolving_time. */
  struct SelfSumTau
  {
    double sum_energy, tau, tau_uncert;
    std::string description;
  };

  std::vector<SelfSumTau> self_sum_taus( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                         const double live_time, const double real_time,
                                         const double total_counts,
                                         const std::function<double(double)> &window_at )
  {
    vector<SelfSumTau> answer;
    if( !(live_time > 0.0) || !window_at )
      return answer;

  const std::optional<double> upper_bound = SumPeakUtils::tau_upper_bound( live_time, real_time, total_counts );

  // Cascades, built once per nuclide.
  map<const SandiaDecay::Nuclide *, SumPeakUtils::NuclideCascades> cascade_cache;
  const auto line_self_coincident = [&cascade_cache]( const PeakDef &peak ) -> bool {
    const SandiaDecay::Nuclide * const nuc = peak.parentNuclide();
    if( !nuc )
      return false;
    auto pos = cascade_cache.find( nuc );
    if( pos == end(cascade_cache) )
    {
      SumPeakUtils::NuclideCascades c;
      try
      {
        c = SumPeakUtils::nuclide_cascades( nuc );
      }catch( std::exception & )
      {
      }
      pos = cascade_cache.emplace( nuc, c ).first;
    }
    const double tol = std::max( 1.0, 0.5*fwhm_of(peak) );
    return (SumPeakUtils::cascade_pair_probability( pos->second, peak.mean(), tol, peak.mean(), tol ) > 0.0);
  };

  // A peak with a source assigned that has a real line at its energy is not a sum peak.
  const auto is_assigned_real_line = []( const PeakDef &peak ) -> bool {
    const SandiaDecay::Nuclide * const nuc = peak.parentNuclide();
    if( !nuc )
      return (peak.xrayElement() || peak.reaction());
    return SumPeakUtils::nuclide_has_line_near( nuc, peak.mean(), std::max( 1.0, 0.5*fwhm_of(peak) ) );
  };

  const auto nearest_peak = [&peaks]( const double energy, const double window ) -> shared_ptr<const PeakDef> {
    shared_ptr<const PeakDef> nearest;
    for( const shared_ptr<const PeakDef> &peak : peaks )
    {
      if( !peak || !peak->gausPeak() )
        continue;
      const double diff = fabs( peak->mean() - energy );
      if( (diff <= window) && (!nearest || (diff < fabs( nearest->mean() - energy ))) )
        nearest = peak;
    }
    return nearest;
  };

  for( const shared_ptr<const PeakDef> &parent : peaks )
  {
    if( !parent || !parent->gausPeak() || (significance( *parent ) < 10.0) )
      continue;

    const double sum_energy = 2.0 * parent->mean();
    const double window = window_at( sum_energy );

    // A peak at 2E may instead be a real line - of the peak's assigned source, or of the line's
    //  own nuclide (e.g., Eu152's 688.7 keV next to 2 x 344.3 keV).
    const shared_ptr<const PeakDef> sum_peak = nearest_peak( sum_energy, window );
    if( !sum_peak || (significance( *sum_peak ) < 3.0) || (sum_peak->peakArea() >= parent->peakArea())
       || is_assigned_real_line( *sum_peak ) || line_self_coincident( *parent )
       || SumPeakUtils::nuclide_has_line_near( parent->parentNuclide(), sum_peak->mean(), window ) )
      continue;

    // ... and a "pile-up" time longer than the dead time per count means it is something else.
    const double tau = SumPeakUtils::pileup_tau_from_first_order(
                  sum_peak->peakArea() * live_time / (parent->peakArea() * parent->peakArea()),
                  total_counts / live_time );
    if( upper_bound && (tau > *upper_bound) )
      continue;

    const double frac_uncert = std::sqrt( std::pow( 1.0/std::max(significance(*sum_peak), 1.0E-6), 2.0 )
                                          + 4.0*std::pow( 1.0/significance(*parent), 2.0 ) );
    char buffer[96];
    snprintf( buffer, sizeof(buffer), "%.2f keV = 2 x %.2f keV", sum_peak->mean(), parent->mean() );
    answer.push_back( { sum_peak->mean(), tau, tau*frac_uncert, buffer } );
  }//for( loop over potential self-summing peaks )

  return answer;
  }//self_sum_taus(...)


  /** The inverse-variance weighted mean of the self-sum resolving times, leaving out those whose
   sum peak `exclude` rejects. */
  std::optional<SumPeakUtils::TauEstimate> combine_taus( const std::vector<SelfSumTau> &taus,
                                                        const std::function<bool(double)> &exclude )
  {

  // Inverse-variance weighted mean; the weakest self-sum peaks have the largest uncertainty.
  SumPeakUtils::TauEstimate answer;
  answer.num_lines = 0;
  double sum_w = 0.0, sum_wt = 0.0;
  for( const SelfSumTau &t : taus )
  {
    if( exclude && exclude( t.sum_energy ) )
      continue;
    const double w = 1.0 / std::max( t.tau_uncert*t.tau_uncert, 1.0E-30 );
    sum_w += w;
    sum_wt += w * t.tau;
    answer.num_lines += 1;
    answer.description += (answer.description.empty() ? "" : ", ") + t.description;
  }

  if( !answer.num_lines || !(sum_w > 0.0) )
    return std::nullopt;

  answer.tau = sum_wt / sum_w;
  answer.tau_uncert = 1.0 / std::sqrt( sum_w );
  return answer;
  }//combine_taus(...)
}//namespace


namespace SumPeakUtils
{
std::optional<TauEstimate> estimate_resolving_time( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                                    const double live_time, const double real_time,
                                                    const double total_counts,
                                                    const std::function<double(double)> &window_at,
                                                    const std::function<bool(double)> &exclude )
{
  return combine_taus( self_sum_taus( peaks, live_time, real_time, total_counts, window_at ), exclude );
}//estimate_resolving_time(...)


double random_sum_k( const double energy, const double tolerance,
                     const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                     const double live_time, const PeakDef *self, double *k_uncert )
{
  if( k_uncert )
    *k_uncert = 0.0;

  if( !(live_time > 0.0) )
    return 0.0;

  vector<const PeakDef *> constituents;
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    if( p && (p.get() != self) && !p->isSumPeak() && (p->peakArea() > 0.0) && (p->mean() < energy) )
      constituents.push_back( p.get() );
  }

  double k = 0.0, k_var = 0.0;
  for( size_t i = 0; i < constituents.size(); ++i )
  {
    const PeakDef &a = *constituents[i];
    for( size_t j = i; j < constituents.size(); ++j )
    {
      const PeakDef &b = *constituents[j];
      if( fabs( a.mean() + b.mean() - energy ) > tolerance )
        continue;

      const double m = (i == j) ? 1.0 : 2.0;
      const double pair_k = m * a.peakArea() * b.peakArea() / live_time;
      const double fa = (a.peakAreaUncert() > 0.0) ? (a.peakAreaUncert() / a.peakArea()) : 0.0;
      const double fb = (b.peakAreaUncert() > 0.0) ? (b.peakAreaUncert() / b.peakArea()) : 0.0;
      const double frac_var = (i == j) ? (4.0*fa*fa) : (fa*fa + fb*fb);

      k += pair_k;
      k_var += pair_k * pair_k * frac_var;
    }//for( size_t j = i; j < constituents.size(); ++j )
  }//for( size_t i = 0; i < constituents.size(); ++i )

  if( k_uncert )
    *k_uncert = std::sqrt( k_var );

  return k;
}//random_sum_k(...)


std::optional<Constituents> resolve_constituents( const PeakDef &sum_peak,
                                                  const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                                  const double live_time,
                                                  std::string *why_not )
{
  const auto fail = [why_not]( const string &msg ) -> std::optional<Constituents> {
    if( why_not )
      *why_not = msg;
    return std::nullopt;
  };

  if( !sum_peak.isSumPeak() )
    return fail( "the peak is not marked as a sum peak" );

  if( !(live_time > 0.0) )
    return fail( "the spectrum has no live time" );

  const std::array<float,2> energies = sum_peak.sumPeakEnergies();

  const auto find_peak = [&]( const double energy ) -> shared_ptr<const PeakDef> {
    shared_ptr<const PeakDef> best;
    double best_diff = std::numeric_limits<double>::max();
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      if( !p || (p.get() == &sum_peak) || p->isSumPeak() || !(p->peakArea() > 0.0) )
        continue;

      const double tol = std::max( 1.0, 0.75*fwhm_of(*p) );
      const double diff = std::min( fabs( p->mean() - energy ), fabs( peak_photon_energy(*p) - energy ) );
      if( (diff <= tol) && (diff < best_diff) )
      {
        best_diff = diff;
        best = p;
      }
    }//for( const shared_ptr<const PeakDef> &p : peaks )
    return best;
  };//find_peak

  Constituents answer;
  answer.first = find_peak( energies[0] );
  answer.second = find_peak( energies[1] );

  char buffer[160];
  if( !answer.first || !answer.second )
  {
    const double missing_energy = answer.first ? energies[1] : energies[0];

    // Sum peaks are not used as constituents; say so, rather than that nothing is fit there
    bool is_sum_peak = false;
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      is_sum_peak = is_sum_peak || (p && (p.get() != &sum_peak) && p->isSumPeak()
                                    && (fabs( p->mean() - missing_energy ) <= std::max( 1.0, 0.75*fwhm_of(*p) )));
    }

    if( is_sum_peak )
      snprintf( buffer, sizeof(buffer), "the %.2f keV peak it sums from is itself a sum peak,"
                " and sum peaks are not used as constituents", missing_energy );
    else
      snprintf( buffer, sizeof(buffer), "there is no fitted peak at %.2f keV", missing_energy );
    return fail( buffer );
  }

  const bool self_sum = (answer.first == answer.second);
  const double a1 = answer.first->peakArea(), a2 = answer.second->peakArea();
  const double m = self_sum ? 1.0 : 2.0;
  answer.k = m * a1 * a2 / live_time;

  const double f1 = (answer.first->peakAreaUncert() > 0.0) ? (answer.first->peakAreaUncert() / a1) : 0.0;
  const double f2 = (answer.second->peakAreaUncert() > 0.0) ? (answer.second->peakAreaUncert() / a2) : 0.0;
  answer.k_uncert = answer.k * (self_sum ? (2.0*f1) : std::sqrt( f1*f1 + f2*f2 ));

  return answer;
}//resolve_constituents(...)


std::vector<Candidate> find_sum_peaks( const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                       const double live_time, const double real_time,
                                       const double total_counts,
                                       const bool only_unassigned )
{
  vector<Candidate> answer;
  if( !(live_time > 0.0) )
    return answer;

  const std::optional<double> upper_bound = tau_upper_bound( live_time, real_time, total_counts );

  // The nuclides assigned to the peaks: a candidate at a real line of any of these is not a sum peak.
  set<const SandiaDecay::Nuclide *> nuclides;
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    if( p && p->parentNuclide() )
      nuclides.insert( p->parentNuclide() );
  }

  map<const SandiaDecay::Nuclide *, NuclideCascades> cascade_cache;
  const auto cascades_of = [&cascade_cache]( const SandiaDecay::Nuclide *nuc ) -> const NuclideCascades & {
    auto pos = cascade_cache.find( nuc );
    if( pos == end(cascade_cache) )
      pos = cascade_cache.emplace( nuc, nuclide_cascades( nuc ) ).first;
    return pos->second;
  };

  // Each nuclide's photon lines per decay (at its default age), built once
  map<const SandiaDecay::Nuclide *, vector<SandiaDecay::EnergyRatePair>> photon_cache;
  const auto photons_of = [&photon_cache]( const SandiaDecay::Nuclide *nuc ) -> const vector<SandiaDecay::EnergyRatePair> & {
    auto pos = photon_cache.find( nuc );
    if( pos == end(photon_cache) )
    {
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nuc, 1.0*SandiaDecay::Bq, PeakDef::defaultDecayTime( nuc, nullptr ) / PhysicalUnits::second );
      vector<SandiaDecay::EnergyRatePair> photons = mix.photons( 0.0 );
      for( SandiaDecay::EnergyRatePair &erp : photons )
        erp.numPerSecond /= (1.0*SandiaDecay::Bq);   //per decay
      pos = photon_cache.emplace( nuc, std::move(photons) ).first;
    }
    return pos->second;
  };
  const auto has_line_near = [&photons_of]( const SandiaDecay::Nuclide *nuc, const double energy,
                                            const double tol, const double min_yield ) -> bool {
    for( const SandiaDecay::EnergyRatePair &erp : photons_of( nuc ) )
    {
      if( (erp.numPerSecond >= min_yield) && (fabs( erp.energy - energy ) <= tol) )
        return true;
    }
    return false;
  };

  // The resolving times the self-sum peaks give, computed once; each target leaves its own out
  const auto window_at = []( const double e ) -> double { return std::max( 1.0, 0.0015*e ); };
  const vector<SelfSumTau> self_sums = self_sum_taus( peaks, live_time, real_time, total_counts, window_at );

  for( const shared_ptr<const PeakDef> &target : peaks )
  {
    if( !target || !target->gausPeak() || !(target->peakArea() > 0.0) || target->isSumPeak() )
      continue;

    if( only_unassigned && target->hasSourceGammaAssigned() )
      continue;

    const double fwhm = fwhm_of( *target );
    const double tol = sum_match_tolerance( fwhm );

    // A real line of a nuclide in the spectrum (at least 1E-3 per decay) need not be a sum peak.
    bool is_real_line = false;
    for( const SandiaDecay::Nuclide *nuc : nuclides )
      is_real_line = is_real_line || has_line_near( nuc, target->mean(), std::max( 1.0, 0.5*fwhm ), 1.0E-3 );
    if( is_real_line )
      continue;

    // Measure tau without this peak, so it is not circular.
    const std::optional<TauEstimate> measured_tau
                  = combine_taus( self_sums, [&]( const double e ){ return fabs( e - target->mean() ) <= tol; } );

    std::optional<Candidate> best;
    double best_score = 0.0;

    for( size_t i = 0; i < peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &a = peaks[i];
      if( !a || (a == target) || a->isSumPeak() || !(a->peakArea() > target->peakArea()) )
        continue;

      for( size_t j = i; j < peaks.size(); ++j )
      {
        const shared_ptr<const PeakDef> &b = peaks[j];
        if( !b || (b == target) || b->isSumPeak() || !(b->peakArea() > target->peakArea()) )
          continue;

        const double ea = peak_photon_energy( *a ), eb = peak_photon_energy( *b );
        if( (fabs( a->mean() + b->mean() - target->mean() ) > tol) && (fabs( ea + eb - target->mean() ) > tol) )
          continue;

        Candidate cand;
        cand.sum_peak = target;
        cand.first = a;
        cand.second = b;
        cand.energy_a = ea;
        cand.energy_b = eb;

        const double m = (i == j) ? 1.0 : 2.0;
        cand.implied_tau = pileup_tau_from_first_order( target->peakArea() * live_time
                                                        / (m * a->peakArea() * b->peakArea()),
                                                        total_counts / live_time );

        // Is the pair a cascade of a nuclide assigned to either peak?
        for( const SandiaDecay::Nuclide *nuc : { a->parentNuclide(), b->parentNuclide() } )
        {
          if( !nuc || (nuc == cand.cascade_nuclide) )
            continue;
          const double tol_a = std::max( 1.0, 0.5*fwhm_of(*a) ), tol_b = std::max( 1.0, 0.5*fwhm_of(*b) );
          const double prob = cascade_pair_probability( cascades_of( nuc ), ea, tol_a, eb, tol_b );
          if( prob > cand.coincidence_fraction )
          {
            cand.cascade_nuclide = nuc;
            cand.coincidence_fraction = prob;
          }
        }//for( nuclides of the two peaks )

        // A cascade must be able to give this many counts: the partner of a line of area N is
        //  emitted with it with probability P/I (I that line's yield), and is detected at most about
        //  half the time, even with the source on the detector.
        if( cand.cascade_nuclide )
        {
          double yield_a = 0.0, yield_b = 0.0;
          for( const SandiaDecay::EnergyRatePair &erp : photons_of( cand.cascade_nuclide ) )
          {
            const double y = erp.numPerSecond;
            yield_a += (fabs( erp.energy - ea ) <= std::max( 1.0, 0.5*fwhm_of(*a) )) ? y : 0.0;
            yield_b += (fabs( erp.energy - eb ) <= std::max( 1.0, 0.5*fwhm_of(*b) )) ? y : 0.0;
          }

          const double max_detector_eff = 0.5;
          const double max_counts = max_detector_eff * cand.coincidence_fraction
                     * std::max( (yield_a > 0.0) ? (a->peakArea() / yield_a) : 0.0,
                                 (yield_b > 0.0) ? (b->peakArea() / yield_b) : 0.0 );
          if( target->peakArea() > max_counts )
          {
            cand.cascade_nuclide = nullptr;
            cand.coincidence_fraction = 0.0;
          }
        }//if( cand.cascade_nuclide )

        char buffer[256];
        double score = 0.0;
        if( cand.cascade_nuclide )
        {
          cand.label_nuclide = cand.cascade_nuclide;
          snprintf( buffer, sizeof(buffer), "%.2f + %.2f keV are emitted together in %.2g of %s decays",
                    ea, eb, cand.coincidence_fraction, cand.cascade_nuclide->symbol.c_str() );
          score = a->peakArea() * b->peakArea() * cand.coincidence_fraction;
        }else
        {
          // Random summing must be able to explain it: under the dead-time limit, and within a
          //  factor of three of what the other self-sum peaks give.  With no self-sum peak to
          //  measure tau by, the dead-time limit (often 30x the real resolving time) is too loose to
          //  tell a random sum from an unrelated peak, so only a line summing with itself, which is a
          //  specific signature, is accepted then.
          if( upper_bound && (cand.implied_tau > *upper_bound) )
            continue;
          if( measured_tau && ((cand.implied_tau > 3.0*measured_tau->tau) || (cand.implied_tau < measured_tau->tau/3.0)) )
            continue;
          if( !measured_tau && (i != j) )
            continue;
          if( !upper_bound && !measured_tau )
            continue;

          shared_label( *a, *b, cand );
          snprintf( buffer, sizeof(buffer), "random sum of %.2f + %.2f keV (resolving time %.2g us would explain it%s)",
                    ea, eb, 1.0E6*cand.implied_tau,
                    measured_tau ? "; self-sum peaks give a similar value" : "" );
          // Prefer the pair random summing predicts the most of
          score = m * a->peakArea() * b->peakArea() * 1.0E-6;
        }//if( cascade ) / else

        cand.reason = buffer;
        if( !best || (score > best_score) )
        {
          best = cand;
          best_score = score;
        }
      }//for( size_t j = i; j < peaks.size(); ++j )
    }//for( size_t i = 0; i < peaks.size(); ++i )

    if( best )
      answer.push_back( *best );
  }//for( const shared_ptr<const PeakDef> &target : peaks )

  return answer;
}//find_sum_peaks(...)


size_t assign_sum_peak_relationships( std::vector<PeakDef> &peaks,
                                      const double live_time, const double real_time,
                                      const double total_counts )
{
  vector<shared_ptr<const PeakDef>> ptrs;
  for( const PeakDef &p : peaks )
    ptrs.push_back( make_shared<PeakDef>( p ) );

  const vector<Candidate> candidates = find_sum_peaks( ptrs, live_time, real_time, total_counts, true );

  size_t nassigned = 0;
  for( const Candidate &cand : candidates )
  {
    const auto pos = std::find( begin(ptrs), end(ptrs), cand.sum_peak );
    assert( pos != end(ptrs) );
    if( pos == end(ptrs) )
      continue;

    PeakDef &peak = peaks[pos - begin(ptrs)];
    if( peak.hasSourceGammaAssigned() )
      continue;

    try
    {
      peak.setSumPeak( static_cast<float>(cand.energy_a), static_cast<float>(cand.energy_b),
                       cand.label_nuclide, cand.label_element, cand.label_reaction );
      peak.useForShieldingSourceFit( true );
      peak.useForManualRelEff( false );
      ++nassigned;
    }catch( std::exception & )
    {
    }
  }//for( const Candidate &cand : candidates )

  return nassigned;
}//assign_sum_peak_relationships(...)

}//namespace SumPeakUtils
