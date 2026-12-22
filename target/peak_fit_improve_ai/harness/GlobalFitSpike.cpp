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
#include <set>
#include <cmath>
#include <mutex>
#include <atomic>
#include <thread>
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <cstdio>
#include <sstream>
#include <algorithm>
#include <stdexcept>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/FitPeaksForNuclides.h"

#include "GlobalFitCore.h"
#include "GlobalFitSpike.h"

using namespace std;

namespace
{
const double sk_fwhm_to_sigma = 1.0 / 2.354820045;
const double sk_electron_mass = 510.998950;
const double sk_tail_reach_fwhm = 6.0;   // a skewed column reaches this many FWHM below its line

/** Background lines a spike may label "background": the common field lines, the strongest NORM chain
 lines, LaBr3's own La138 lines (Ba K x-rays, also any Cs137's), lead's K x-rays, and the usual check sources (a compact copy of FitPeaksForNuclides'
 tables, kept here so the spike leaves src/ alone). */
struct KnownLine
{
  double energy;
  const char *parent;
};

const KnownLine sk_known_background[] = {
  { 32.19, "La138" }, { 37.26, "La138" }, { 63.29, "U238" }, { 72.80, "Pb" }, { 74.97, "Pb" }, { 84.94, "Pb" },
  { 87.3, "Pb" }, { 92.6, "U238" }, { 186.2, "Ra226" },
  { 209.25, "Th232" }, { 238.63, "Th232" }, { 241.99, "Ra226" }, { 270.24, "Th232" }, { 295.22, "Ra226" },
  { 338.32, "Th232" }, { 351.93, "Ra226" }, { 463.0, "Th232" }, { 583.19, "Th232" }, { 609.31, "Ra226" },
  { 661.66, "Cs137" }, { 727.33, "Th232" }, { 768.36, "Ra226" }, { 788.74, "La138" }, { 794.95, "Th232" }, { 860.56, "Th232" },
  { 911.20, "Th232" }, { 934.06, "Ra226" }, { 964.77, "Th232" }, { 968.97, "Th232" }, { 1120.29, "Ra226" },
  { 1173.23, "Co60" }, { 1238.11, "Ra226" }, { 1332.49, "Co60" }, { 1377.67, "Ra226" }, { 1435.80, "La138" },
  { 1460.82, "K40" }, { 1468.0, "La138" }, { 1588.2, "Th232" }, { 1729.6, "Ra226" }, { 1764.49, "Ra226" }, { 1847.4, "Ra226" },
  { 2204.06, "Ra226" }, { 2614.51, "Th232" }
};

const KnownLine sk_common_lines[] = {
  { 238.63, "Th232" }, { 351.93, "Ra226" }, { 583.19, "Th232" }, { 609.31, "Ra226" }, { 911.20, "Th232" },
  { 1120.29, "Ra226" }, { 1460.82, "K40" }, { 1764.49, "Ra226" }, { 2614.51, "Th232" }
};

const KnownLine *nearest_known( const KnownLine *begin_line, const KnownLine *end_line, const double energy,
                                const double window )
{
  const KnownLine *best = nullptr;
  double best_dist = window;
  for( const KnownLine *k = begin_line; k != end_line; ++k )
  {
    const double d = std::fabs( k->energy - energy );
    if( d < best_dist )
    {
      best = k;
      best_dist = d;
    }
  }
  return best;
}

const KnownLine *known_background_line( const double energy, const double window )
{
  return nearest_known( std::begin(sk_known_background), std::end(sk_known_background), energy, window );
}


/** One emitted line of a requested source. */
struct SourceLine
{
  size_t source = 0;
  double energy = 0.0;       // where it sits
  double eff_energy = 0.0;   // where its efficiency is taken (the parent's, for an escape)
  double yield = 0.0;        // per unit activity (an escape: the parent's times the escape fraction)
  bool xray = false;
  bool iodine_escape = false;
  int pair_escape = 0;       // 1 single, 2 double escape: free amplitude, never predicted
  double rel_yield = 0.0;    // relative to the source's strongest line of its kind (gamma, or x-ray)
};


/** Lines closer than Options::merge_fwhm: one model column. */
struct Feature
{
  size_t source = 0;         // features are single-source; overlaps between sources are separate columns
  vector<size_t> lines;      // into the SourceLine list
  vector<double> weights;    // relative contributions, summing to 1
  double mean = 0.0;
  double sigma = 0.0;
  size_t column = 0;
  double area = 0.0, area_sigma = 0.0, z = 0.0;
  double z_union = 0.0;      // z of it together with the free features within Options::union_fwhm
  double predicted = -1.0;   // relative-efficiency prediction of the area (< 0: none)
  bool envelope_ok = true;
  bool delivered = false;
  size_t dominant_line = 0;  // index into SourceLine of the largest contribution
  double shift = 0.0;        // keV added to every line's energy (scatter- or calibration-shifted centroids)
  bool tied = false;         // shares its source's column, weighted by the relative-efficiency prediction
  double tie_weight = 0.0;   // its share of that column
  bool step = false;         // has a step column under it (see Options::step_terms)
  double visible = 1.0;      // fraction of its counts the turn-on passes
  bool bkg_shadowed = false; // a weak line under a background line the foreground shows (no background spectrum)
  vector<size_t> companions; // NaI iodine escapes of its lines: in its column at their escape fractions, no
  vector<double> companion_weights;   // ... amplitude of their own; weights relative to the feature's area
  vector<double> gross_energies;      // background lines delivered as part of it (Options::gross_fwhm): in its
  vector<double> gross_weights;       // ... column at their background area relative to its own
};


/** A background or nuisance line: free (or fixed) amplitude at a measured energy. */
struct ExtraLine
{
  double energy = 0.0;
  bool background = false;
  bool fixed = false;        // held at fixed_area: a background line under a source feature, or too weak to free
  double fixed_area = 0.0;
  double fixed_sigma = 0.0;  // ... and its uncertainty, which joins the weights' variance
  bool joined = false;       // part of a delivered feature's column (gross areas): neither offset nor column
  bool deliver_fixed = false;// delivered as a background peak at fixed_area, though held in the fit (gross areas)
  size_t column = 0;
  double area = 0.0, area_sigma = 0.0, z = 0.0;
  bool delivered = false;
};


/** The shape of every peak column and delivered peak: Gaussian, or (CZT) InterSpec's GADRAS CZT shape with a
 low tail measured on the spectrum (see Options::czt_tail). */
struct PeakShape
{
  PeakDef::SkewType type = PeakDef::SkewType::NoSkew;
  vector<double> pars;       // num_skew_parameters( type ) values, SkewPar0 first
};


/** A GADRAS detector directory's response, read once per directory. */
shared_ptr<const DetectorPeakResponse> detector_response( const string &dir )
{
  static std::mutex s_mutex;
  static map<string,shared_ptr<const DetectorPeakResponse>> s_drfs;
  std::lock_guard<std::mutex> lock( s_mutex );
  shared_ptr<const DetectorPeakResponse> &drf = s_drfs[dir];
  if( !drf )
  {
    auto answer = make_shared<DetectorPeakResponse>();
    answer->fromGadrasDirectory( dir );
    drf = answer;
  }
  return drf;
}//detector_response(...)


/** The peak shape a detector response gives fitted peaks (its PeakFitDetPrefs skew, every coefficient fixed). */
PeakShape detector_peak_shape( const string &dir )
{
  const shared_ptr<const PeakFitDetPrefs> prefs = detector_response( dir )->peakFitDetPrefs();
  PeakShape shape;
  if( prefs && (prefs->m_peak_skew_type != PeakDef::SkewType::NoSkew) )
  {
    shape.type = prefs->m_peak_skew_type;
    shape.pars.assign( PeakDef::num_skew_parameters( shape.type ), 0.0 );
    for( size_t k = 0; k < shape.pars.size(); ++k )
    {
      if( !prefs->m_lower_energy_skew[k].has_value() )
        throw runtime_error( "detector " + dir + " leaves skew parameter " + std::to_string( k ) + " to the fit" );
      shape.pars[k] = *prefs->m_lower_energy_skew[k];
    }
  }
  return shape;
}//detector_peak_shape(...)


/** ln(relative efficiency) = beta_source + sum_k c_k ln(E)^k, from the significant single-source features. */
struct RelEff
{
  bool valid = false;
  map<size_t,double> beta;     // per source
  vector<double> c;            // c[0] unused
  size_t num_rows = 0;
  map<size_t,size_t> rows_per_source;
  map<size_t,pair<double,double>> x_range;   // per source: ln(E) span of its rows (predictions interpolate)

  double ln_eff( const double energy ) const
  {
    const double x = std::log( std::max( energy, 1.0 ) );
    double v = 0.0, xp = 1.0;
    for( size_t k = 1; k < c.size(); ++k )
    {
      xp *= x;
      v += c[k] * xp;
    }
    return v;
  }
};


vector<SourceLine> make_source_lines( const vector<RelActCalcAuto::SrcVariant> &sources,
                                      const PeakFitUtils::CoarseResolutionType det_type,
                                      const double lo, const double hi, const GlobalFit::FwhmFcn &fwhm,
                                      const GlobalFitSpike::Options &opt, vector<string> &trace )
{
  vector<SourceLine> answer;
  const bool nai = (det_type == PeakFitUtils::CoarseResolutionType::Low);
  const double keep_lo = lo - 1.5*fwhm( lo ), keep_hi = hi + 1.5*fwhm( hi );

  for( size_t s = 0; s < sources.size(); ++s )
  {
    const RelActCalcAuto::SrcVariant &src = sources[s];
    vector<SandiaDecay::EnergyRatePair> photons;
    vector<double> gamma_energies;
    bool all_xray = false;
    if( const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( src ) )
    {
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nuc, 1.0, PeakDef::defaultDecayTime( nuc ) );
      photons = mix.photons( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy );
      for( const SandiaDecay::EnergyRatePair &g : mix.gammas( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy, true ) )
        gamma_energies.push_back( g.energy );
    }else if( const SandiaDecay::Element * const el = RelActCalcAuto::element( src ) )
    {
      for( const SandiaDecay::EnergyIntensityPair &x : el->xrays )
        photons.emplace_back( x.intensity, x.energy );
      all_xray = true;
    }else if( const ReactionGamma::Reaction * const rxn = RelActCalcAuto::reaction( src ) )
    {
      for( const ReactionGamma::Reaction::EnergyYield &g : rxn->gammas )
        photons.emplace_back( g.abundance, g.energy );
    }
    const auto is_xray = [&]( const double energy ) -> bool {
      if( all_xray )
        return true;
      if( gamma_energies.empty() )
        return false;
      for( const double g : gamma_energies )
      {
        if( std::fabs( g - energy ) <= 1.0E-4 )
          return false;
      }
      return true;
    };
    // Relative yields are taken within a kind: an x-ray-dominated nuclide (Pu239, Am241) would otherwise
    // have every gamma below any sensible cut
    double max_yield = 0.0, max_gamma = 0.0, max_xray = 0.0;
    for( const SandiaDecay::EnergyRatePair &p : photons )
    {
      max_yield = std::max( max_yield, p.numPerSecond );
      if( is_xray( p.energy ) )
        max_xray = std::max( max_xray, p.numPerSecond );
      else
        max_gamma = std::max( max_gamma, p.numPerSecond );
    }
    if( !(max_yield > 0.0) )
      continue;

    size_t count = 0;
    for( const SandiaDecay::EnergyRatePair &p : photons )
    {
      const bool xray = is_xray( p.energy );
      const double kind_max = xray ? max_xray : max_gamma;
      const double rel = (kind_max > 0.0) ? (p.numPerSecond / kind_max) : 0.0;
      // decay-data x-ray yields can be orders of magnitude low (I123's Te K, In111's Cd K), so x-rays
      // are kept far weaker; the data decide in pass 1
      if( xray ? ((p.numPerSecond / max_yield) < opt.min_relative_yield_xray) : (rel < opt.min_relative_yield) )
        continue;
      if( (p.energy >= keep_lo) && (p.energy <= keep_hi) )
      {
        SourceLine l;
        l.source = s;
        l.energy = l.eff_energy = p.energy;
        l.yield = p.numPerSecond;
        l.xray = xray;
        l.rel_yield = rel;
        answer.push_back( l );
        count += 1;
      }

      // NaI iodine K x-ray escapes, tied to the parent's efficiency
      if( nai && (rel >= PeakFitUtils::sm_iodine_escape_min_relative_yield) )
      {
        double ka = 0.0, kb = 0.0;
        PeakFitUtils::nai_iodine_escape_fractions( p.energy, ka, kb );
        const double escape_energies[2] = { p.energy - PeakFitUtils::sm_iodine_kalpha_escape_kev,
                                            p.energy - PeakFitUtils::sm_iodine_kbeta_escape_kev };
        const double fractions[2] = { ka, kb };
        for( int k = 0; k < 2; ++k )
        {
          if( (fractions[k] > 0.0) && (escape_energies[k] >= keep_lo) && (escape_energies[k] <= keep_hi) )
          {
            SourceLine l;
            l.source = s;
            l.energy = escape_energies[k];
            l.eff_energy = p.energy;
            l.yield = p.numPerSecond * fractions[k];
            l.xray = xray;
            l.iodine_escape = true;
            l.rel_yield = rel * fractions[k];
            answer.push_back( l );
          }
        }
      }

      // Pair-production escapes of high-energy lines: free amplitudes (their fraction depends on the crystal)
      if( !xray && (p.energy >= 1600.0) && (rel >= 0.01) )
      {
        for( int k = 1; k <= 2; ++k )
        {
          const double e = p.energy - k*sk_electron_mass;
          if( (e >= keep_lo) && (e <= keep_hi) )
          {
            SourceLine l;
            l.source = s;
            l.energy = e;
            l.eff_energy = p.energy;
            l.yield = 0.01 * p.numPerSecond;
            l.pair_escape = k;
            l.rel_yield = rel;
            answer.push_back( l );
          }
        }
      }
    }//for( photons )
    trace.push_back( "source " + RelActCalcAuto::to_name( src ) + ": " + std::to_string( count ) + " lines in range" );
  }//for( sources )

  std::sort( begin(answer), end(answer), []( const SourceLine &a, const SourceLine &b ){ return a.energy < b.energy; } );
  return answer;
}//make_source_lines(...)


/** Relative weight of a line: source scale x yield x relative efficiency. */
double line_weight( const SourceLine &l, const RelEff &eff, const vector<double> &source_scale )
{
  double w = source_scale[l.source] * l.yield;
  if( eff.valid )
  {
    const map<size_t,double>::const_iterator b = eff.beta.find( l.source );
    if( b != end(eff.beta) )
      w = std::exp( b->second + eff.ln_eff( l.eff_energy ) ) * l.yield;
  }
  return w;
}


vector<Feature> make_features( const vector<SourceLine> &lines, const vector<double> &source_scale,
                               const GlobalFit::FwhmFcn &fwhm, const double merge_fwhm, const double cross_merge_fwhm,
                               const bool tie_escapes )
{
  // Agglomerative: repeatedly merge the two adjacent features whose yield-weighted centroids are closest,
  // while closer than merge_fwhm.  Unlike growing a feature from its first line, this cannot chain
  // through a dense line list: a feature stays about merge_fwhm wide.
  struct Cluster
  {
    vector<size_t> lines;
    double weight = 0.0;
    double centroid = 0.0;
  };
  // Per source: across sources the relative strengths are unknown until the efficiency is fit, so
  // overlapping lines of different sources stay separate columns (and are tested together, see z_union)
  size_t num_sources = 0;
  for( const SourceLine &l : lines )
    num_sources = std::max( num_sources, l.source + 1 );
  vector<Feature> features;
  for( size_t src = 0; src < num_sources; ++src )
  {
  vector<Cluster> clusters;
  for( size_t i = 0; i < lines.size(); ++i )
  {
    if( (lines[i].source != src) || (tie_escapes && lines[i].iodine_escape) )
      continue;
    Cluster c;
    c.lines.push_back( i );
    c.weight = std::max( source_scale[lines[i].source] * lines[i].yield, 1.0E-300 );
    c.centroid = lines[i].energy;
    clusters.push_back( c );
  }
  while( clusters.size() > 1 )
  {
    size_t best = 0;
    double best_d = std::numeric_limits<double>::infinity();
    for( size_t k = 0; (k + 1) < clusters.size(); ++k )
    {
      const double mid = 0.5*(clusters[k].centroid + clusters[k+1].centroid);
      const double d = (clusters[k+1].centroid - clusters[k].centroid) / fwhm( mid );
      if( d < best_d )
      {
        best_d = d;
        best = k;
      }
    }
    if( best_d > merge_fwhm )
      break;
    Cluster &a = clusters[best];
    const Cluster &b = clusters[best+1];
    a.centroid = (a.weight*a.centroid + b.weight*b.centroid) / (a.weight + b.weight);
    a.weight += b.weight;
    a.lines.insert( end(a.lines), begin(b.lines), end(b.lines) );
    clusters.erase( begin(clusters) + best + 1 );
  }
  for( const Cluster &c : clusters )
  {
    Feature f;
    f.source = src;
    f.lines = c.lines;
    features.push_back( f );
  }
  }//for( sources )

  // Features of different sources that coincide (a daughter both requested sources share, a common
  // element's x-rays) are one column: identical shapes cannot be told apart, and as separate columns
  // each would test as absent.  The source credited is the one contributing the most yield.
  const auto centroid = [&]( const Feature &f ) -> double {
    double sw = 0.0, se = 0.0;
    for( const size_t li : f.lines )
    {
      const double w = source_scale[lines[li].source] * lines[li].yield;
      sw += w;
      se += w * lines[li].energy;
    }
    return (sw > 0.0) ? (se / sw) : lines[f.lines.front()].energy;
  };
  std::sort( begin(features), end(features), [&]( const Feature &a, const Feature &b ){ return centroid( a ) < centroid( b ); } );
  vector<Feature> merged;
  for( const Feature &f : features )
  {
    if( !merged.empty() )
    {
      Feature &prev = merged.back();
      const double c0 = centroid( prev ), c1 = centroid( f );
      if( (c1 - c0) <= (cross_merge_fwhm * fwhm( 0.5*(c0 + c1) )) )
      {
        prev.lines.insert( end(prev.lines), begin(f.lines), end(f.lines) );
        continue;
      }
    }
    merged.push_back( f );
  }
  // Iodine escapes ride in their parent line's column: the escape fraction is detector physics, and a
  // free escape column takes whatever structure sits 28 keV below a strong line
  if( tie_escapes )
  {
    for( size_t i = 0; i < lines.size(); ++i )
    {
      if( !lines[i].iodine_escape )
        continue;
      for( Feature &f : merged )
      {
        bool parent = false;
        for( const size_t li : f.lines )
          parent = parent || ((lines[li].source == lines[i].source) && (std::fabs( lines[li].energy - lines[i].eff_energy ) < 1.0E-6));
        if( parent )
        {
          f.companions.push_back( i );
          break;
        }
      }
    }
  }
  for( Feature &f : merged )
  {
    map<size_t,double> by_source;
    for( const size_t li : f.lines )
      by_source[lines[li].source] += source_scale[lines[li].source] * lines[li].yield;
    double best = -1.0;
    for( const pair<const size_t,double> &bs : by_source )
    {
      if( bs.second > best )
      {
        best = bs.second;
        f.source = bs.first;
      }
    }
  }
  return merged;
}//make_features(...)


/** Sets weights, mean, sigma and the dominant line of each feature at width scale `scale`. */
void update_feature_shapes( vector<Feature> &features, const vector<SourceLine> &lines, const RelEff &eff,
                            const vector<double> &source_scale, const GlobalFit::FwhmFcn &fwhm, const double scale )
{
  for( Feature &f : features )
  {
    f.weights.assign( f.lines.size(), 0.0 );
    double total = 0.0;
    for( size_t k = 0; k < f.lines.size(); ++k )
    {
      f.weights[k] = std::max( line_weight( lines[f.lines[k]], eff, source_scale ), 1.0E-300 );
      total += f.weights[k];
    }
    f.companion_weights.assign( f.companions.size(), 0.0 );
    for( size_t k = 0; k < f.companions.size(); ++k )
      f.companion_weights[k] = line_weight( lines[f.companions[k]], eff, source_scale ) / total;
    double mean = 0.0, best = -1.0;
    for( size_t k = 0; k < f.lines.size(); ++k )
    {
      f.weights[k] /= total;
      mean += f.weights[k] * (lines[f.lines[k]].energy + f.shift);
      if( f.weights[k] > best )
      {
        best = f.weights[k];
        f.dominant_line = f.lines[k];
      }
    }
    double var = 0.0;
    for( size_t k = 0; k < f.lines.size(); ++k )
    {
      const double e = lines[f.lines[k]].energy + f.shift;
      const double s = scale * fwhm( e ) * sk_fwhm_to_sigma;
      var += f.weights[k] * (s*s + (e - mean)*(e - mean));
    }
    f.mean = mean;
    f.sigma = std::sqrt( var );
  }
}//update_feature_shapes(...)


/** A step under a feature: half an erfc at its centroid, decaying below it.  Small-angle scatter in the
 source, shield or phantom piles up just under each line, sharper than the continuum's smoothing length. */
GlobalFit::Column step_column( const Feature &f, const GlobalFit::Channels &ch, const double decay_fwhm )
{
  GlobalFit::Column col;
  char label[64];
  snprintf( label, sizeof(label), "step_%.1f", f.mean );
  col.label = label;
  const double decay = decay_fwhm * ch.fwhm( f.mean );
  const size_t lo = ch.index_of( f.mean - 5.0*decay ), hi = ch.index_of( f.mean + 4.0*f.sigma );
  col.offset = lo;
  col.values.assign( hi - lo + 1, 0.0 );
  for( size_t i = 0; i < col.values.size(); ++i )
  {
    const double e = ch.center[lo + i];
    const double width = ch.edges[lo + i + 1] - ch.edges[lo + i];
    col.values[i] = width * 0.5 * std::erfc( (e - f.mean) / (f.sigma * std::sqrt( 2.0 )) )
                    * std::exp( -std::max( 0.0, f.mean - e ) / decay );
  }
  return col;
}//step_column(...)


/** GlobalFit::gaussian_column() in `shape`: a skewed distribution is integrated over the channels from
 sk_tail_reach_fwhm below each line to 6 sigma above it, or over all but 1E-4 of it if that reaches further. */
GlobalFit::Column shaped_column( const GlobalFit::Channels &ch, const vector<GlobalFit::Line> &lines, const PeakShape &shape,
                                 const string &label )
{
  if( (shape.type == PeakDef::SkewType::NoSkew) || (ch.n == 0) )
    return GlobalFit::gaussian_column( ch, lines, label );
  double lo_e = std::numeric_limits<double>::infinity(), hi_e = -lo_e;
  for( const GlobalFit::Line &l : lines )
  {
    if( !(l.sigma > 0.0) || (l.weight == 0.0) )
      continue;
    double lo = l.energy - sk_tail_reach_fwhm * l.sigma / sk_fwhm_to_sigma, hi = l.energy + 6.0*l.sigma;
    try
    {
      // a detector's tails can reach further (the GR1's high tail); all but 1E-4 of the line
      const pair<double,double> limits = PeakDists::coverage_limits( 1.0E-4, shape.type, l.energy, l.sigma,
                                                                     shape.pars.data() );
      lo = std::min( lo, limits.first );
      hi = std::max( hi, limits.second );
    }catch( std::exception & )
    {
    }
    lo_e = std::min( lo_e, lo );
    hi_e = std::max( hi_e, hi );
  }
  GlobalFit::Column col;
  col.label = label;
  if( !(hi_e > lo_e) || (hi_e <= ch.edges.front()) || (lo_e >= ch.edges.back()) )
  {
    col.values.assign( 1, 0.0 );
    return col;
  }
  const size_t first = ch.index_of( lo_e ), last = ch.index_of( hi_e );
  col.offset = first;
  col.values.assign( last - first + 1, 0.0 );
  const vector<float> edges( begin(ch.edges) + first, begin(ch.edges) + last + 2 );
  for( const GlobalFit::Line &l : lines )
  {
    if( (l.sigma > 0.0) && (l.weight != 0.0) )
      PeakDists::photopeak_function_integral<double>( l.energy, l.sigma, l.weight, shape.type, shape.pars.data(),
                                                      col.values.size(), edges.data(), col.values.data() );
  }
  return col;
}//shaped_column(...)


GlobalFit::Column feature_column( const Feature &f, const vector<SourceLine> &lines, const GlobalFit::Channels &ch,
                                  const double scale, const PeakShape &shape = PeakShape() )
{
  vector<GlobalFit::Line> gl;
  for( size_t k = 0; k < f.lines.size(); ++k )
  {
    const double e = lines[f.lines[k]].energy + f.shift;
    gl.push_back( { e, scale * ch.fwhm( e ) * sk_fwhm_to_sigma, f.weights[k] } );
  }
  for( size_t k = 0; k < f.companions.size(); ++k )
  {
    const double e = lines[f.companions[k]].energy + f.shift;
    gl.push_back( { e, scale * ch.fwhm( e ) * sk_fwhm_to_sigma, f.companion_weights[k] } );
  }
  for( size_t k = 0; k < f.gross_energies.size(); ++k )
  {
    const double e = f.gross_energies[k];
    gl.push_back( { e, scale * ch.fwhm( e ) * sk_fwhm_to_sigma, f.gross_weights[k] } );
  }
  char label[64];
  snprintf( label, sizeof(label), "feature_%.1f", f.mean );
  return shaped_column( ch, gl, shape, label );
}


GlobalFit::Column line_column( const double energy, const GlobalFit::Channels &ch, const double scale, const string &prefix,
                               const PeakShape &shape = PeakShape() )
{
  GlobalFit::Line l;
  l.energy = energy;
  l.sigma = scale * ch.fwhm( energy ) * sk_fwhm_to_sigma;
  l.weight = 1.0;
  char label[64];
  snprintf( label, sizeof(label), "%s_%.1f", prefix.c_str(), energy );
  return shaped_column( ch, { l }, shape, label );
}


RelEff fit_rel_eff( const vector<Feature> &features, const vector<SourceLine> &lines, const vector<bool> &source_present,
                    const double present_z, const int max_order, const long exclude_feature )
{
  struct Row { size_t source; double x; double y; double w; };
  vector<Row> rows;
  for( size_t fi = 0; fi < features.size(); ++fi )
  {
    const Feature &f = features[fi];
    if( (static_cast<long>(fi) == exclude_feature) || (f.z < present_z) || !(f.area > 0.0) )
      continue;
    const size_t src = lines[f.dominant_line].source;
    if( !source_present[src] )
      continue;
    // Gammas only (decay-data x-ray yields and the modelled escape fractions are not reliable enough),
    // and the leading source's: another source's lines in the feature must be minor beside its own
    bool gamma = true;
    double yield = 0.0, xsum = 0.0, own_rel = 0.0, other_rel = 0.0;
    for( const size_t li : f.lines )
    {
      const SourceLine &l = lines[li];
      if( l.source != src )
      {
        other_rel += l.rel_yield;
        continue;
      }
      gamma = gamma && !l.pair_escape && !l.xray && !l.iodine_escape;
      own_rel += l.rel_yield;
      yield += l.yield;
      xsum += l.yield * std::log( l.eff_energy );
    }
    if( !gamma || !(yield > 0.0) || (other_rel > 0.1*own_rel) )
      continue;
    Row r;
    r.source = src;
    r.x = xsum / yield;
    r.y = std::log( f.area / yield );
    const double rel = (f.area_sigma > 0.0) ? (f.area_sigma / f.area) : 1.0;
    r.w = 1.0 / (rel*rel + 0.1*0.1);
    rows.push_back( r );
  }

  RelEff eff;
  if( rows.empty() )
    return eff;
  map<size_t,size_t> src_index;
  for( const Row &r : rows )
  {
    if( !src_index.count( r.source ) )
    {
      const size_t idx = src_index.size();
      src_index[r.source] = idx;
    }
    eff.rows_per_source[r.source] += 1;
    if( !eff.x_range.count( r.source ) )
      eff.x_range[r.source] = { r.x, r.x };
    eff.x_range[r.source].first = std::min( eff.x_range[r.source].first, r.x );
    eff.x_range[r.source].second = std::max( eff.x_range[r.source].second, r.x );
  }
  const size_t nsrc = src_index.size();
  const int order = static_cast<int>( std::min<long>( max_order, std::max<long>( 0, static_cast<long>(rows.size()) - static_cast<long>(nsrc) - 1 ) ) );
  const size_t npar = nsrc + order;
  Eigen::MatrixXd M = Eigen::MatrixXd::Zero( npar, npar );
  Eigen::VectorXd v = Eigen::VectorXd::Zero( npar );
  for( const Row &r : rows )
  {
    Eigen::VectorXd x = Eigen::VectorXd::Zero( npar );
    x( src_index[r.source] ) = 1.0;
    double xp = 1.0;
    for( int k = 1; k <= order; ++k )
    {
      xp *= r.x;
      x( nsrc + k - 1 ) = xp;
    }
    M += r.w * x * x.transpose();
    v += r.w * x * r.y;
  }
  for( size_t k = 0; k < npar; ++k )
    M( k, k ) += 1.0E-9;
  const Eigen::VectorXd sol = M.ldlt().solve( v );
  for( const pair<const size_t,size_t> &s : src_index )
    eff.beta[s.first] = sol( s.second );
  eff.c.assign( order + 1, 0.0 );
  for( int k = 1; k <= order; ++k )
    eff.c[k] = sol( nsrc + k - 1 );
  eff.num_rows = rows.size();
  eff.valid = true;
  return eff;
}//fit_rel_eff(...)


/** The feature's area the efficiency predicts, or -1 if it cannot.  `partial`: a line of a source with no
 efficiency of its own adds nothing instead of voiding the prediction (a lower bound; U235's 143.8 keV line
 shares its feature with U234's trace Th230 143.9 keV line). */
double predict_area( const Feature &f, const vector<SourceLine> &lines, const RelEff &eff, const bool partial = false )
{
  if( !eff.valid )
    return -1.0;
  double total = 0.0;
  bool any = false;
  for( const size_t li : f.lines )
  {
    const SourceLine &l = lines[li];
    if( l.pair_escape )
      return -1.0;
    const map<size_t,double>::const_iterator b = eff.beta.find( l.source );
    if( b == end(eff.beta) )
    {
      if( partial )
        continue;
      return -1.0;
    }
    total += std::exp( b->second + eff.ln_eff( l.eff_energy ) ) * l.yield;
    any = true;
  }
  return any ? total : -1.0;
}


/** A line of the background fit, at the foreground live time. */
struct BackgroundLine
{
  double energy = 0.0;
  double area = 0.0;
  double sigma = 0.0;
};

/** The background spectrum's continuum and lines, both at the foreground live time. */
struct BackgroundModel
{
  bool valid = false;
  vector<double> continuum;
  vector<double> variance;             // of `continuum`, from the smoothing's effective channel count
  vector<BackgroundLine> lines;        // every line column of the fit, significant or not
};

BackgroundModel fit_background( const shared_ptr<const SpecUtils::Measurement> &bg, const SpecUtils::Measurement &fg,
                                const GlobalFit::Channels &ch, const PeakFitUtils::CoarseResolutionType det_type,
                                const GlobalFitSpike::Options &opt, vector<string> &trace )
{
  BackgroundModel answer;
  if( !bg || !bg->gamma_counts() || (bg->num_gamma_channels() != fg.num_gamma_channels()) || !(bg->live_time() > 0.0f) )
    return answer;
  const double ratio = fg.live_time() / bg->live_time();

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
  const vector<shared_ptr<const PeakDef>> bg_peaks
                   = ExperimentalAutomatedPeakSearch::search_for_peaks( bg, nullptr, nullptr, true, prefs );

  GlobalFit::Problem p;
  p.step_halving = opt.irls_step_halving;
  p.ch = ch;
  p.data.resize( ch.n );
  for( size_t i = 0; i < ch.n; ++i )
    p.data[i] = (*bg->gamma_counts())[ch.first + i];
  vector<double> energies;
  for( const shared_ptr<const PeakDef> &pk : bg_peaks )
  {
    if( !pk || !pk->gausPeak() || (pk->mean() < ch.edges.front()) || (pk->mean() > ch.edges.back()) )
      continue;
    const double z = (pk->amplitudeUncert() > 0.0) ? (pk->amplitude() / pk->amplitudeUncert()) : 0.0;
    if( z < 3.0 )
      continue;
    energies.push_back( pk->mean() );
  }
  // The known field lines too, seen or not: a line the background shows only weakly is still background
  // in the foreground, and the smooth template cannot carry it (it follows about half a peak)
  const size_t num_search = energies.size();
  for( const KnownLine &k : sk_known_background )
  {
    if( (k.energy < ch.edges.front()) || (k.energy > ch.edges.back()) )
      continue;
    const double half = 0.5 * ch.fwhm( k.energy );
    bool covered = false;
    for( size_t i = 0; i < num_search; ++i )
      covered = covered || (std::fabs( energies[i] - k.energy ) <= half);
    if( covered )
      continue;
    if( (energies.size() > num_search) && ((k.energy - energies.back()) <= half) )
      energies.back() = 0.5 * (energies.back() + k.energy);   // unresolved known lines: one column
    else
      energies.push_back( k.energy );
  }
  for( const double e : energies )
    p.columns.push_back( line_column( e, ch, 1.0, "bgpk" ) );
  p.spline_first = p.columns.size();
  const vector<GlobalFit::Column> spline = GlobalFit::spline_columns( ch, opt.knot_spacing );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = opt.knot_spacing;
  p.smoothing_length = 0.5;
  p.penalty_order = 2;
  const GlobalFit::Solution sol = GlobalFit::solve( p );
  if( !sol.ok )
    return answer;

  answer.continuum = GlobalFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count );
  answer.variance.assign( ch.n, 0.0 );
  for( size_t i = 0; i < ch.n; ++i )
  {
    answer.continuum[i] = std::max( 0.0, answer.continuum[i] * ratio );
    // a smoothing length of 0.5 FWHM averages about that many channels' worth of counts
    const double width = ch.edges[i+1] - ch.edges[i];
    const double n_eff = std::max( 1.0, 0.5 * ch.fwhm_eff( ch.center[i] ) / width );
    answer.variance[i] = ratio * answer.continuum[i] / n_eff;
  }
  size_t num_significant = 0;
  for( size_t k = 0; k < energies.size(); ++k )
  {
    BackgroundLine l;
    l.energy = energies[k];
    l.area = std::max( 0.0, sol.coef[k] ) * ratio;
    l.sigma = sol.coef_sigma[k] * ratio;
    num_significant += ((l.sigma > 0.0) && ((l.area / l.sigma) >= opt.background_line_z)) ? 1 : 0;
    answer.lines.push_back( l );
  }
  answer.valid = true;
  trace.push_back( "background: " + std::to_string( bg_peaks.size() ) + " search peaks, "
                   + std::to_string( answer.lines.size() ) + " lines (" + std::to_string( num_significant )
                   + " significant), live-time ratio " + std::to_string( ratio ) );
  return answer;
}//fit_background(...)


/** Everything the global problem is built from. */
struct Model
{
  GlobalFit::Channels ch;
  vector<double> data;
  vector<SourceLine> lines;
  vector<Feature> features;
  vector<ExtraLine> extras;
  vector<double> physics_energies;   // strong lines given edge and backscatter terms
  BackgroundModel bg;
  vector<double> source_scale;
  vector<bool> source_present;       // false: the source showed no line of its own (see Options::source_evidence)
  RelEff eff;
  double width_scale = 1.0;
  PeakShape shape;
  double turnon_e0 = 0.0;            // detector turn-on: model times Phi((E - e0)/w); w <= 0 = none
  double turnon_w = 0.0;
  // column bookkeeping of the last build
  size_t bg_column = std::numeric_limits<size_t>::max();
  size_t physics_first = 0, physics_count = 0;
};


double turn_on_at( const Model &m, const double energy )
{
  if( !(m.turnon_w > 0.0) )
    return 1.0;
  return 0.5 * std::erfc( -(energy - m.turnon_e0) / (m.turnon_w * std::sqrt( 2.0 )) );
}

/** Multiplies a column by the turn-on (a no-op without one). */
void apply_turn_on( GlobalFit::Column &col, const Model &m )
{
  if( !(m.turnon_w > 0.0) )
    return;
  for( size_t i = 0; i < col.values.size(); ++i )
    col.values[i] *= turn_on_at( m, m.ch.center[col.offset + i] );
}


GlobalFit::Problem build_problem( Model &m, const GlobalFitSpike::Options &opt )
{
  GlobalFit::Problem p;
  p.step_halving = opt.irls_step_halving;
  p.ch = m.ch;
  p.data = m.data;
  m.bg_column = std::numeric_limits<size_t>::max();
  if( m.bg.valid && !opt.background_fixed )
  {
    GlobalFit::Column col;
    col.label = "bg_template";
    col.offset = 0;
    col.values = m.bg.continuum;
    m.bg_column = p.columns.size();
    p.columns.push_back( col );
  }
  update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, m.ch.fwhm, m.width_scale );
  map<size_t,vector<size_t>> tied_by_source;
  for( size_t fi = 0; fi < m.features.size(); ++fi )
  {
    Feature &f = m.features[fi];
    if( f.tied )
    {
      tied_by_source[f.source].push_back( fi );
      continue;
    }
    f.column = p.columns.size();
    p.columns.push_back( feature_column( f, m.lines, m.ch, m.width_scale, m.shape ) );
  }
  // The weak features of a source share one column, in the proportions its efficiency predicts
  for( const pair<const size_t,vector<size_t>> &tied : tied_by_source )
  {
    GlobalFit::Column shared;
    shared.label = "tied_source" + std::to_string( tied.first );
    shared.offset = 0;
    shared.values.assign( m.ch.n, 0.0 );
    double total = 0.0;
    for( const size_t fi : tied.second )
      total += m.features[fi].tie_weight;
    for( const size_t fi : tied.second )
    {
      Feature &f = m.features[fi];
      f.column = p.columns.size();
      const double share = (total > 0.0) ? (f.tie_weight / total) : (1.0 / tied.second.size());
      const GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale, m.shape );
      for( size_t i = 0; i < col.values.size(); ++i )
        shared.values[col.offset + i] += share * col.values[i];
    }
    p.columns.push_back( shared );
  }
  p.offset.assign( m.ch.n, 0.0 );
  p.extra_variance.assign( m.ch.n, 0.0 );
  for( ExtraLine &x : m.extras )
  {
    if( x.joined )
    {
      x.column = std::numeric_limits<size_t>::max();
      continue;
    }
    const GlobalFit::Column col = line_column( x.energy, m.ch, m.width_scale, x.background ? "bkg" : "nuis", m.shape );
    if( x.fixed )
    {
      for( size_t i = 0; i < col.values.size(); ++i )
      {
        p.offset[col.offset + i] += x.fixed_area * col.values[i];
        p.extra_variance[col.offset + i] += std::pow( x.fixed_sigma * col.values[i], 2.0 );
      }
      x.column = std::numeric_limits<size_t>::max();
      continue;
    }
    x.column = p.columns.size();
    p.columns.push_back( col );
  }
  m.physics_first = p.columns.size();
  for( const double e : m.physics_energies )
  {
    p.columns.push_back( GlobalFit::compton_edge_column( m.ch, e, "edge" ) );
    p.columns.push_back( GlobalFit::backscatter_column( m.ch, e, "bs" ) );
  }
  for( const Feature &f : m.features )
  {
    if( f.step )
      p.columns.push_back( step_column( f, m.ch, opt.step_decay_fwhm ) );
  }
  m.physics_count = p.columns.size() - m.physics_first;
  p.spline_first = p.columns.size();
  const vector<GlobalFit::Column> spline = GlobalFit::spline_columns( m.ch, opt.knot_spacing );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = opt.knot_spacing;
  p.smoothing_length = opt.smoothing_length;
  p.penalty_order = opt.penalty_order;
  // The turn-on multiplies every modelled shape, but not the background template: a measured
  // spectrum already carries the detector's turn-on.
  if( m.turnon_w > 0.0 )
  {
    for( size_t c = 0; c < p.columns.size(); ++c )
    {
      if( c == m.bg_column )
        continue;
      double before = 0.0, after = 0.0;
      for( const double v : p.columns[c].values )
        before += v;
      apply_turn_on( p.columns[c], m );
      for( const double v : p.columns[c].values )
        after += v;
      // A shape the turn-on removes almost entirely has no data to fit it, only a 1/T-inflated area
      if( (c < p.spline_first) && (after < 0.1*before) )
        std::fill( begin(p.columns[c].values), end(p.columns[c].values), 0.0 );
    }
    for( size_t i = 0; i < m.ch.n; ++i )
      p.offset[i] *= turn_on_at( m, m.ch.center[i] );
  }
  if( m.bg.valid && opt.background_fixed )
  {
    for( size_t i = 0; i < m.ch.n; ++i )
    {
      p.offset[i] += m.bg.continuum[i];
      p.extra_variance[i] += m.bg.variance[i];
    }
  }
  return p;
}//build_problem(...)


/** Area, uncertainty and deviance z of every feature and free extra line. */
void assess( Model &m, const GlobalFit::Problem &p, const GlobalFit::Solution &sol, const double union_fwhm,
             const double present_z, const int opt_null_irls, const int threads )
{
  // Refitting without the columns (likelihood ratio) is the costly step: the refits are independent, so
  // they run `threads` at a time, with results identical to running them in turn
  const auto lr_z = [&]( const vector<vector<size_t>> &excluded, const int irls ) -> vector<double> {
    vector<double> answer( excluded.size(), std::numeric_limits<double>::quiet_NaN() );   // NaN: refit failed
    const auto one = [&]( const size_t k ) {
      const GlobalFit::Solution null_sol = GlobalFit::solve( p, irls, &sol, excluded[k], false );
      if( null_sol.ok )
        answer[k] = std::sqrt( std::max( 0.0, null_sol.objective - sol.objective ) );
    };
    const size_t num_threads = std::min( excluded.size(), static_cast<size_t>( std::max( threads, 1 ) ) );
    if( num_threads <= 1 )
    {
      for( size_t k = 0; k < excluded.size(); ++k )
        one( k );
      return answer;
    }
    std::atomic<size_t> next( 0 );
    vector<std::thread> pool;
    for( size_t t = 0; t < num_threads; ++t )
    {
      pool.emplace_back( [&]() {
        for( size_t k = next++; k < excluded.size(); k = next++ )
          one( k );
      } );
    }
    for( std::thread &t : pool )
      t.join();
    return answer;
  };

  // Neighbours can only take up the removed counts, so the ratio z never exceeds the Wald z (amplitude over
  // its uncertainty), and a column whose Wald z is below 1 cannot reach any threshold: its refit is skipped
  const auto needs_refit = [&sol]( const size_t col ) -> bool {
    return (sol.coef[col] > 0.0) && !((sol.coef_sigma[col] > 0.0) && ((sol.coef[col] / sol.coef_sigma[col]) < 1.0));
  };
  const auto wald_z = [&sol]( const size_t col ) -> double {
    return (sol.coef[col] > 0.0) ? (sol.coef[col] / sol.coef_sigma[col]) : 0.0;
  };

  map<size_t,double> tied_total;
  for( const Feature &f : m.features )
  {
    if( f.tied )
      tied_total[f.column] += f.tie_weight;
  }
  vector<vector<size_t>> excluded;
  vector<double *> targets;
  for( Feature &f : m.features )
  {
    if( f.tied )
    {
      const double share = (tied_total[f.column] > 0.0) ? (f.tie_weight / tied_total[f.column]) : 0.0;
      f.area = share * sol.coef[f.column];
      f.area_sigma = share * sol.coef_sigma[f.column];
      f.z = 0.0;
      continue;
    }
    f.area = sol.coef[f.column];
    f.area_sigma = sol.coef_sigma[f.column];
    f.z = wald_z( f.column );
    if( needs_refit( f.column ) )
    {
      excluded.push_back( { f.column } );
      targets.push_back( &f.z );
    }
  }
  for( ExtraLine &x : m.extras )
  {
    if( x.fixed )
      continue;
    x.area = sol.coef[x.column];
    x.area_sigma = sol.coef_sigma[x.column];
    x.z = wald_z( x.column );
    if( needs_refit( x.column ) )
    {
      excluded.push_back( { x.column } );
      targets.push_back( &x.z );
    }
  }
  {
    const vector<double> z = lr_z( excluded, opt_null_irls );
    for( size_t k = 0; k < z.size(); ++k )
      *targets[k] = std::isnan( z[k] ) ? 0.0 : z[k];
  }

  // Neighbours share counts, so each alone can test weak while together they are plain: the union of the
  // free features within union_fwhm of one is tested as a whole (only needed where it alone falls short)
  excluded.clear();
  targets.clear();
  for( Feature &f : m.features )
  {
    f.z_union = f.z;
    if( f.tied || (f.z >= present_z) )
      continue;
    vector<size_t> members;
    for( const Feature &g : m.features )
    {
      if( !g.tied && (std::fabs( g.mean - f.mean ) <= (union_fwhm * m.ch.fwhm( f.mean ))) )
        members.push_back( g.column );
    }
    if( members.size() < 2 )
      continue;
    excluded.push_back( members );
    targets.push_back( &f.z_union );
  }
  const vector<double> z = lr_z( excluded, 8 );
  for( size_t k = 0; k < z.size(); ++k )
  {
    if( !std::isnan( z[k] ) )
      *targets[k] = z[k];
  }
}//assess(...)


/** Builds a delivered peak for a feature, with its source attribution. */
PeakDef feature_peak( const Feature &f, const vector<SourceLine> &lines, const vector<RelActCalcAuto::SrcVariant> &sources )
{
  PeakDef peak( f.mean, f.sigma, f.area );
  peak.setAmplitudeUncert( f.area_sigma );
  const SourceLine &dom = lines[f.dominant_line];
  const RelActCalcAuto::SrcVariant &src = sources[dom.source];
  if( const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( src ) )
  {
    const SandiaDecay::Transition *transition = nullptr;
    size_t index = 0;
    PeakDef::SourceGammaType type = PeakDef::SourceGammaType::NormalGamma;
    PeakDef::findNearestPhotopeak( nuc, dom.eff_energy, 1.0, false, -1.0, transition, index, type );
    if( dom.pair_escape == 1 )
      type = PeakDef::SourceGammaType::SingleEscapeGamma;
    else if( dom.pair_escape == 2 )
      type = PeakDef::SourceGammaType::DoubleEscapeGamma;
    peak.setNuclearTransition( nuc, transition, transition ? static_cast<int>(index) : -1, type );
  }else if( const SandiaDecay::Element * const el = RelActCalcAuto::element( src ) )
  {
    peak.setXray( el, static_cast<float>( dom.energy ) );
  }else if( const ReactionGamma::Reaction * const rxn = RelActCalcAuto::reaction( src ) )
  {
    peak.setReaction( rxn, static_cast<float>( dom.eff_energy ), PeakDef::SourceGammaType::NormalGamma );
  }
  if( dom.iodine_escape )
  {
    char label[64];
    snprintf( label, sizeof(label), "I escape of %.1f keV", dom.eff_energy );
    peak.setUserLabel( label );
  }
  return peak;
}//feature_peak(...)


/** A delivered feature's lines in groups the data can resolve (weighted centroids at least `split_fwhm` apart):
 each a Feature holding its share of the feature's area, moments and dominant line.  A group under `min_share` of
 the area, or too weak to show on its own (its share of the feature's z below `min_z`), joins its nearest
 neighbour.  One group when nothing splits. */
vector<Feature> split_feature( const Feature &f, const vector<SourceLine> &lines, const GlobalFit::FwhmFcn &fwhm,
                               const double split_fwhm, const double width_scale, const double min_share, const double min_z )
{
  struct Group { vector<size_t> k; double w = 0.0, c = 0.0; };
  vector<size_t> order( f.lines.size() );
  for( size_t k = 0; k < order.size(); ++k )
    order[k] = k;
  std::sort( begin(order), end(order), [&]( size_t a, size_t b ){ return lines[f.lines[a]].energy < lines[f.lines[b]].energy; } );
  vector<Group> groups;
  for( const size_t k : order )
  {
    Group g;
    g.k.push_back( k );
    g.w = f.weights[k];
    g.c = lines[f.lines[k]].energy + f.shift;
    groups.push_back( g );
  }
  const auto join = [&groups]( const size_t a ){   // groups a and a+1
    Group &x = groups[a];
    const Group &y = groups[a+1];
    x.c = (x.w + y.w > 0.0) ? ((x.w*x.c + y.w*y.c) / (x.w + y.w)) : x.c;
    x.w += y.w;
    x.k.insert( end(x.k), begin(y.k), end(y.k) );
    groups.erase( begin(groups) + a + 1 );
  };
  while( groups.size() > 1 )
  {
    size_t best = 0;
    double best_d = std::numeric_limits<double>::infinity();
    for( size_t a = 0; (a + 1) < groups.size(); ++a )
    {
      const double d = (groups[a+1].c - groups[a].c) / fwhm( 0.5*(groups[a].c + groups[a+1].c) );
      if( d < best_d )
      {
        best_d = d;
        best = a;
      }
    }
    if( best_d >= split_fwhm )
      break;
    join( best );
  }
  for( bool minor = true; minor && (groups.size() > 1); )
  {
    minor = false;
    for( size_t a = 0; a < groups.size(); ++a )
    {
      if( (groups[a].w >= min_share) && ((groups[a].w * f.z) >= min_z) )
        continue;
      const bool left = (a > 0) && ((a + 1 == groups.size()) || ((groups[a].c - groups[a-1].c) < (groups[a+1].c - groups[a].c)));
      join( left ? (a - 1) : a );
      minor = true;
      break;
    }
  }

  vector<Feature> parts;
  for( const Group &g : groups )
  {
    Feature part = f;
    part.lines.clear();
    part.weights.clear();
    part.companions.clear();
    part.gross_energies.clear();
    part.gross_weights.clear();
    double best = -1.0, var = 0.0;
    for( const size_t k : g.k )
    {
      part.lines.push_back( f.lines[k] );
      part.weights.push_back( (g.w > 0.0) ? (f.weights[k] / g.w) : 0.0 );
      const double e = lines[f.lines[k]].energy + f.shift;
      const double sg = width_scale * fwhm( e ) * sk_fwhm_to_sigma;
      var += part.weights.back() * (sg*sg + (e - g.c)*(e - g.c));
      if( f.weights[k] > best )
      {
        best = f.weights[k];
        part.dominant_line = f.lines[k];
      }
    }
    part.mean = g.c;
    part.sigma = std::sqrt( var );
    part.area = f.area * g.w;
    part.area_sigma = f.area_sigma * g.w;
    parts.push_back( part );
  }
  return parts;
}//split_feature(...)


PeakDef background_peak( const ExtraLine &x, const double sigma )
{
  PeakDef peak( x.energy, sigma, x.area );
  peak.setAmplitudeUncert( x.area_sigma );
  const KnownLine * const known = known_background_line( x.energy, 2.0*sigma );
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const nuc = (known && db) ? db->nuclide( known->parent ) : nullptr;
  if( nuc )
  {
    const SandiaDecay::Transition *transition = nullptr;
    size_t index = 0;
    PeakDef::SourceGammaType type = PeakDef::SourceGammaType::NormalGamma;
    PeakDef::findNearestPhotopeak( nuc, known->energy, 1.0, false, -1.0, transition, index, type );
    peak.setNuclearTransition( nuc, transition, transition ? static_cast<int>(index) : -1, type );
  }else if( const SandiaDecay::Element * const el = (known && db) ? db->element( known->parent ) : nullptr )
  {
    peak.setXray( el, static_cast<float>( known->energy ) );
  }
  peak.setUserLabel( "background" );
  return peak;
}//background_peak(...)


/** One peak for two delivered peaks the data cannot separate (`a` below `b`): areas add, moments match, and
 the identity is `b`'s if `keep_b`, else `a`'s. */
PeakDef combine_peaks( const PeakDef &a, const PeakDef &b, const bool keep_b )
{
  const double wa = std::max( a.amplitude(), 0.0 ), wb = std::max( b.amplitude(), 0.0 );
  const double total = std::max( wa + wb, 1.0E-12 );
  const double mean = (wa*a.mean() + wb*b.mean()) / total;
  const double var = (wa*(a.sigma()*a.sigma() + std::pow( a.mean() - mean, 2.0 ))
                      + wb*(b.sigma()*b.sigma() + std::pow( b.mean() - mean, 2.0 ))) / total;
  PeakDef combined = keep_b ? b : a;
  combined.setMean( mean );
  combined.setSigma( std::sqrt( var ) );
  combined.setAmplitude( a.amplitude() + b.amplitude() );
  combined.setAmplitudeUncert( std::sqrt( std::pow( a.amplitudeUncert(), 2.0 ) + std::pow( b.amplitudeUncert(), 2.0 ) ) );
  return combined;
}//combine_peaks(...)


/** Groups delivered peaks into ROIs and gives each a polynomial continuum fit to the global model less
 the ROI's own peaks.  `peak_part` is the model's non-continuum counts (for the valley test). */
void assemble_rois( vector<PeakDef> &peaks, const GlobalFit::Channels &ch, const vector<double> &model,
                    const vector<double> &external_continuum,
                    const vector<double> &undelivered_energies, const SpecUtils::Measurement &foreground,
                    const double min_lower_energy, const GlobalFitSpike::Options &opt, vector<string> &trace )
{
  std::sort( begin(peaks), end(peaks), []( const PeakDef &a, const PeakDef &b ){ return a.mean() < b.mean(); } );
  if( peaks.empty() )
    return;

  // Peak heights (max counts in a channel) for the valley test
  const auto peak_counts = [&ch]( const PeakDef &p ) -> vector<double> {
    vector<double> c( ch.n, 0.0 );
    const size_t lo = ch.index_of( p.mean() - 6.0*p.sigma() ), hi = ch.index_of( p.mean() + 6.0*p.sigma() );
    vector<float> edges( (hi - lo) + 2 );
    for( size_t i = lo; i <= (hi + 1); ++i )
      edges[i - lo] = static_cast<float>( ch.edges[i] );
    vector<double> part( (hi - lo) + 1, 0.0 );
    p.gauss_integral( &edges[0], &part[0], part.size() );
    for( size_t i = lo; i <= hi; ++i )
      c[i] = part[i - lo];
    return c;
  };
  // The valley between two peaks is judged on the delivered peaks alone: what the drawn fit will show
  vector<double> height( peaks.size(), 0.0 ), delivered_part( ch.n, 0.0 );
  for( size_t k = 0; k < peaks.size(); ++k )
  {
    const vector<double> c = peak_counts( peaks[k] );
    height[k] = *std::max_element( begin(c), end(c) );
    for( size_t i = 0; i < ch.n; ++i )
      delivered_part[i] += c[i];
  }

  vector<vector<size_t>> groups;
  for( size_t k = 0; k < peaks.size(); ++k )
  {
    if( groups.empty() )
    {
      groups.push_back( { k } );
      continue;
    }
    const size_t prev = groups.back().back();
    const double sep = (peaks[k].mean() - peaks[prev].mean()) / (0.5*(peaks[k].fwhm() + peaks[prev].fwhm()));
    bool together = (sep < opt.share_fwhm);
    if( !together && (sep <= opt.split_fwhm) )
    {
      double valley = std::numeric_limits<double>::infinity();
      for( size_t i = ch.index_of( peaks[prev].mean() ); i <= ch.index_of( peaks[k].mean() ); ++i )
        valley = std::min( valley, delivered_part[i] );
      together = (valley >= 0.5*std::min( height[prev], height[k] ));
    }
    if( together )
      groups.back().push_back( k );
    else
      groups.push_back( { k } );
  }

  // Span cap: a chain of close peaks is split at its widest gap until its outer peaks are within
  // max_roi_span_fwhm of each other (hand fits keep ROIs short; a long one also needs a curved continuum)
  for( size_t g = 0; g < groups.size(); ++g )
  {
    const vector<size_t> &grp = groups[g];
    const double span = peaks[grp.back()].mean() - peaks[grp.front()].mean();
    double mean_fwhm = 0.0;
    for( const size_t k : grp )
      mean_fwhm += peaks[k].fwhm() / grp.size();
    if( (grp.size() < 2) || (span <= opt.max_roi_span_fwhm * mean_fwhm) )
      continue;
    size_t cut = 1;
    double widest = -1.0;
    for( size_t j = 1; j < grp.size(); ++j )
    {
      const double gap = (peaks[grp[j]].mean() - peaks[grp[j-1]].mean()) / (0.5*(peaks[grp[j]].fwhm() + peaks[grp[j-1]].fwhm()));
      if( gap > widest )
      {
        widest = gap;
        cut = j;
      }
    }
    const vector<size_t> left( begin(grp), begin(grp) + cut ), right( begin(grp) + cut, end(grp) );
    groups[g] = left;
    groups.insert( begin(groups) + g + 1, right );
    g -= 1;   // re-examine the left part
  }

  // Extents (keeping clear of undelivered strong lines and of each other) and continua; an ROI whose
  // quadratic cannot follow the global model is split at its widest gap, or a lone peak's sides shrunk.
  vector<double> side( groups.size(), opt.roi_side_fwhm );
  vector<pair<double,double>> extents;
  struct RoiContinuum
  {
    PeakContinuum::OffsetType type = PeakContinuum::OffsetType::Linear;
    vector<double> coefs;
    double ref = 0.0;
    double worst = 0.0;
  };
  vector<RoiContinuum> continua;

  const auto fit_continuum = [&]( const vector<size_t> &grp, const double lo, const double hi ) -> RoiContinuum {
    RoiContinuum answer;
    const size_t c0 = ch.index_of( lo ), c1 = ch.index_of( hi );
    answer.ref = 0.5*(lo + hi);
    vector<double> own( ch.n, 0.0 );
    for( const size_t k : grp )
    {
      const vector<double> c = peak_counts( peaks[k] );
      for( size_t i = c0; i <= c1; ++i )
        own[i] += c[i];
    }
    // The CDF-step basis: the ROI peaks' cumulative area, anchored at the ROI's channel edges as
    // PeakContinuum::offset_integral_cdf_step evaluates it (the average of each channel's edge CDFs)
    const double anchor_lo = ch.edges[c0], anchor_hi = ch.edges[c1 + 1];
    const auto gauss_cdf = []( const double x, const PeakDef &p ) -> double {
      return 0.5 * std::erfc( -(x - p.mean()) / (p.sigma() * std::sqrt( 2.0 )) );
    };
    vector<double> cumulative( c1 - c0 + 1, 0.0 );
    for( const size_t k : grp )
    {
      const PeakDef &p = peaks[k];
      const double f0 = gauss_cdf( anchor_lo, p ), f1 = gauss_cdf( anchor_hi, p );
      for( size_t i = c0; i <= c1; ++i )
      {
        const double cdf = 0.5*(gauss_cdf( ch.edges[i], p ) + gauss_cdf( ch.edges[i+1], p ));
        cumulative[i - c0] += p.amplitude() * (std::min( std::max( cdf, f0 ), f1 ) - f0);
      }
    }
    // Weighted LLS of (model - own peaks): Linear, then a linear continuum with a step under the peaks
    // (the scatter shoulder the global model's step terms carry), then Quadratic; the first that follows
    // the model within a sigma everywhere, else the closest
    const PeakContinuum::OffsetType types[] = { PeakContinuum::OffsetType::Linear,
      PeakContinuum::OffsetType::LinearStepCDF, PeakContinuum::OffsetType::Quadratic };
    RoiContinuum best;
    best.worst = std::numeric_limits<double>::infinity();
    for( const PeakContinuum::OffsetType type : types )
    {
      const bool step = (type == PeakContinuum::OffsetType::LinearStepCDF);
      if( step && !opt.deliver_step_continuum )
        continue;
      const int npar = (type == PeakContinuum::OffsetType::Linear) ? 2 : 3;
      Eigen::MatrixXd M = Eigen::MatrixXd::Zero( npar, npar );
      Eigen::VectorXd v = Eigen::VectorXd::Zero( npar );
      vector<Eigen::VectorXd> rows;
      for( size_t i = c0; i <= c1; ++i )
      {
        const double x0 = ch.edges[i] - answer.ref, x1 = ch.edges[i+1] - answer.ref;
        Eigen::VectorXd x( npar );
        x(0) = x1 - x0;
        x(1) = 0.5*(x1*x1 - x0*x0);
        if( npar > 2 )
          x(2) = step ? (cumulative[i - c0] * (x1 - x0)) : ((x1*x1*x1 - x0*x0*x0) / 3.0);
        const double w = 1.0 / std::max( model[i], 1.0 );
        M += w * x * x.transpose();
        v += w * x * (model[i] - own[i]);
        rows.push_back( x );
      }
      const Eigen::VectorXd sol = M.ldlt().solve( v );
      RoiContinuum trial;
      trial.ref = answer.ref;
      trial.type = type;
      trial.coefs.assign( sol.data(), sol.data() + npar );
      for( size_t i = c0; i <= c1; ++i )
      {
        const double fit = rows[i - c0].dot( sol );
        trial.worst = std::max( trial.worst, std::fabs( model[i] - own[i] - fit ) / std::sqrt( std::max( model[i], 1.0 ) ) );
      }
      if( trial.worst < best.worst )
        best = trial;
      if( best.worst <= 1.0 )
        break;
    }
    answer = best;
    return answer;
  };

  for( int pass = 0; pass < 20; ++pass )
  {
    extents.assign( groups.size(), { 0.0, 0.0 } );
    for( size_t g = 0; g < groups.size(); ++g )
    {
      const PeakDef &first = peaks[groups[g].front()], &last = peaks[groups[g].back()];
      double lo = first.mean() - side[g] * first.fwhm();
      double hi = last.mean() + side[g] * last.fwhm();
      for( const double e : undelivered_energies )
      {
        const double f = ch.fwhm( e );
        if( (e < first.mean()) && (e > (lo - f)) )
          lo = std::min( std::max( lo, e + f ), first.mean() - 0.75*first.fwhm() );
        if( (e > last.mean()) && (e < (hi + f)) )
          hi = std::max( std::min( hi, e - f ), last.mean() + 0.75*last.fwhm() );
      }
      // not into the detector turn-on, where the model only roughly follows the data
      lo = std::max( lo, std::min( min_lower_energy, first.mean() - 0.5*first.fwhm() ) );
      extents[g] = { std::max( lo, ch.edges.front() ), std::min( hi, ch.edges.back() ) };
    }
    for( size_t g = 1; g < groups.size(); ++g )
    {
      if( extents[g].first < extents[g-1].second )
      {
        const double mid = 0.5*(peaks[groups[g-1].back()].mean() + peaks[groups[g].front()].mean());
        extents[g-1].second = mid;
        extents[g].first = mid;
      }
    }

    // An External continuum is the global model itself, so nothing needs splitting to be followed
    if( opt.deliver_external_continuum )
      break;

    continua.assign( groups.size(), RoiContinuum() );
    bool changed = false;
    for( size_t g = 0; (g < groups.size()) && !changed; ++g )
    {
      continua[g] = fit_continuum( groups[g], extents[g].first, extents[g].second );
      if( continua[g].worst <= opt.roi_max_misfit )
        continue;
      if( groups[g].size() >= 2 )
      {
        const vector<size_t> grp = groups[g];
        size_t cut = 1;
        double widest = -1.0;
        for( size_t j = 1; j < grp.size(); ++j )
        {
          const double gap = (peaks[grp[j]].mean() - peaks[grp[j-1]].mean()) / (0.5*(peaks[grp[j]].fwhm() + peaks[grp[j-1]].fwhm()));
          if( gap > widest )
          {
            widest = gap;
            cut = j;
          }
        }
        if( widest >= 1.0 )   // never split peaks closer than a FWHM: they are one feature in the data
        {
          groups[g] = vector<size_t>( begin(grp), begin(grp) + cut );
          groups.insert( begin(groups) + g + 1, vector<size_t>( begin(grp) + cut, end(grp) ) );
          side.insert( begin(side) + g + 1, side[g] );
          changed = true;
        }
      }else if( side[g] > 1.0 )
      {
        side[g] = 1.0;
        changed = true;
      }
    }//for( groups )
    if( !changed )
      break;
  }//for( passes )

  if( opt.deliver_external_continuum )
  {
    // One histogram for every ROI: the global model less the delivered peaks' columns, so each ROI draws
    // the global fit (undelivered weak lines and fixed background lines stay in it, where they belong)
    auto counts = std::make_shared<vector<float>>( foreground.num_gamma_channels(), 0.0f );
    for( size_t i = 0; i < ch.n; ++i )
      (*counts)[ch.first + i] = static_cast<float>( external_continuum[i] );
    auto continuum_hist = std::make_shared<SpecUtils::Measurement>();
    continuum_hist->set_gamma_counts( counts, foreground.live_time(), foreground.real_time() );
    continuum_hist->set_energy_calibration( foreground.energy_calibration() );
    for( size_t g = 0; g < groups.size(); ++g )
    {
      const shared_ptr<PeakContinuum> cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::External );
      cont->setRange( extents[g].first, extents[g].second );
      cont->setExternalContinuum( continuum_hist );
      for( const size_t k : groups[g] )
        peaks[k].setContinuum( cont );
    }
    trace.push_back( "rois: " + std::to_string( groups.size() ) + " External for " + std::to_string( peaks.size() ) + " peaks" );
    return;
  }//if( opt.deliver_external_continuum )

  size_t num_quadratic = 0, num_step = 0, num_misfit = 0;
  for( size_t g = 0; g < groups.size(); ++g )
  {
    const RoiContinuum &rc = continua[g];
    num_quadratic += (rc.type == PeakContinuum::OffsetType::Quadratic) ? 1 : 0;
    num_step += (rc.type == PeakContinuum::OffsetType::LinearStepCDF) ? 1 : 0;
    num_misfit += (rc.worst > opt.roi_max_misfit) ? 1 : 0;
    const shared_ptr<PeakContinuum> cont = make_shared<PeakContinuum>();
    cont->setType( rc.type );
    cont->setRange( extents[g].first, extents[g].second );
    cont->setParameters( rc.ref, rc.coefs, vector<double>() );
    for( const size_t k : groups[g] )
      peaks[k].setContinuum( cont );
  }//for( groups )

  trace.push_back( "rois: " + std::to_string( groups.size() ) + " (" + std::to_string( num_quadratic ) + " quadratic, "
                   + std::to_string( num_step ) + " step, "
                   + std::to_string( num_misfit ) + " still misfit) for " + std::to_string( peaks.size() ) + " peaks" );
}//assemble_rois(...)

}//namespace


namespace GlobalFitSpike
{

bool Options::set_field( const string &name, const string &value )
{
  const map<string,double *> doubles = {
    { "smoothing_length", &smoothing_length }, { "knot_spacing", &knot_spacing }, { "min_energy", &min_energy },
    { "min_relative_yield", &min_relative_yield }, { "min_relative_yield_xray", &min_relative_yield_xray },
    { "tie_max_predicted_z", &tie_max_predicted_z }, { "free_min_relative_yield", &free_min_relative_yield },
    { "union_fwhm", &union_fwhm }, { "cross_merge_fwhm", &cross_merge_fwhm }, { "promote_search_z", &promote_search_z },
    { "promote_fwhm", &promote_fwhm }, { "union_member_min_z", &union_member_min_z },
    { "deliver_nuisance_z", &deliver_nuisance_z }, { "merge_delivered_fwhm", &merge_delivered_fwhm }, { "merge_fwhm", &merge_fwhm }, { "split_feature_fwhm", &split_feature_fwhm }, { "split_min_share", &split_min_share }, { "merge_bin_factor", &merge_bin_factor }, { "physics_min_energy", &physics_min_energy },
    { "gross_fwhm", &gross_fwhm }, { "gross_min_z", &gross_min_z }, { "tail_min_z", &tail_min_z }, { "tail_min_energy", &tail_min_energy },
    { "tail_prior_661", &tail_prior_661 }, { "tail_prior_power", &tail_prior_power }, { "tail_prior_weight", &tail_prior_weight },
    { "physics_min_z", &physics_min_z }, { "background_line_z", &background_line_z }, { "nuisance_min_z", &nuisance_min_z },
    { "present_z", &present_z }, { "turnon_zone_fwhm", &turnon_zone_fwhm }, { "turnon_zone_min_z", &turnon_zone_min_z }, { "envelope_k", &envelope_k }, { "envelope_tau_gamma", &envelope_tau_gamma },
    { "envelope_tau_xray", &envelope_tau_xray }, { "envelope_max_extrapolation", &envelope_max_extrapolation }, { "deliver_background_z", &deliver_background_z },
    { "share_fwhm", &share_fwhm }, { "split_fwhm", &split_fwhm }, { "roi_side_fwhm", &roi_side_fwhm },
    { "max_roi_span_fwhm", &max_roi_span_fwhm }, { "roi_max_misfit", &roi_max_misfit }, { "shift_min_z", &shift_min_z },
    { "max_shift_fwhm", &max_shift_fwhm }, { "evidence_other_fraction", &evidence_other_fraction },
    { "evidence_prominent_yield", &evidence_prominent_yield },
    { "shift_kernel_ln", &shift_kernel_ln }, { "shift_prior_weight", &shift_prior_weight },
    { "nobkg_feature_clear_fwhm", &nobkg_feature_clear_fwhm }, { "calibration_search_min_z", &calibration_search_min_z },
    { "nobkg_weak_line_rel_yield", &nobkg_weak_line_rel_yield }, { "min_width_search_peaks", &min_width_search_peaks }, { "labr_alpha_min_energy", &labr_alpha_min_energy },
    { "step_min_z", &step_min_z }, { "step_min_room", &step_min_room }, { "step_decay_fwhm", &step_decay_fwhm }, { "step_max_energy", &step_max_energy },
    { "width_refine_min_z", &width_refine_min_z }, { "width_refine_max_scale", &width_refine_max_scale },
    { "width_refine_min_change", &width_refine_min_change }, { "min_visible_fraction", &min_visible_fraction },
    { "width_multiplet_broadening", &width_multiplet_broadening }, { "width_tilt_min_span", &width_tilt_min_span },
    { "width_tilt_max", &width_tilt_max }, { "width_tilt_prior_weight", &width_tilt_prior_weight }
  };
  const map<string,int *> ints = { { "penalty_order", &penalty_order }, { "rel_eff_order", &rel_eff_order },
                                   { "null_irls", &null_irls }, { "shift_poly_order", &shift_poly_order },
                                   { "gross_beside", &gross_beside }, { "assess_threads", &assess_threads },
                                   { "drf_fwhm", &drf_fwhm } };
  const map<string,bool *> bools = { { "physics_terms", &physics_terms }, { "background_template", &background_template },
                                     { "width_scale_search", &width_scale_search }, { "turn_on", &turn_on }, { "tie_weak_features", &tie_weak_features }, { "tier_partial_prediction", &tier_partial_prediction }, { "gross_coincident_any_z", &gross_coincident_any_z }, { "irls_step_halving", &irls_step_halving }, { "external_smooth", &external_smooth }, { "tie_below_range", &tie_below_range },
                                     { "background_fixed", &background_fixed }, { "source_evidence", &source_evidence },
                                     { "shift_carry_over", &shift_carry_over }, { "nobkg_known_lines", &nobkg_known_lines },
                                     { "step_terms", &step_terms },
                                     { "deliver_step_continuum", &deliver_step_continuum },
                                     { "tie_iodine_escapes", &tie_iodine_escapes },
                                     { "width_refine", &width_refine },
                                     { "deliver_external_continuum", &deliver_external_continuum },
                                     { "nobkg_shadow_weak_lines", &nobkg_shadow_weak_lines }, { "nobkg_credit_sources", &nobkg_credit_sources },
                                     { "labr_intrinsic_lines", &labr_intrinsic_lines },
                                     { "czt_step_terms", &czt_step_terms }, { "czt_tail", &czt_tail },
                                     { "labr_shadow_xray_lines", &labr_shadow_xray_lines }, 
                                     { "dummy_never", nullptr } };
  const map<string,string *> strings = { { "skew_drf_dir", &skew_drf_dir } };
  try
  {
    if( strings.count( name ) )
      *strings.at( name ) = value;
    else if( doubles.count( name ) )
      *doubles.at( name ) = std::stod( value );
    else if( ints.count( name ) )
      *ints.at( name ) = std::stoi( value );
    else if( bools.count( name ) )
      *bools.at( name ) = (value == "1") || (value == "true");
    else
      return false;
  }catch( std::exception & )
  {
    return false;
  }
  return true;
}//Options::set_field(...)


string Options::to_string() const
{
  ostringstream out;
  out << "smoothing_length=" << smoothing_length << " penalty_order=" << penalty_order << " knot_spacing=" << knot_spacing
      << " min_energy=" << min_energy << " min_relative_yield=" << min_relative_yield << " merge_fwhm=" << merge_fwhm
      << " physics_terms=" << physics_terms << " physics_min_energy=" << physics_min_energy << " physics_min_z=" << physics_min_z
      << " background_template=" << background_template << " background_line_z=" << background_line_z
      << " nuisance_min_z=" << nuisance_min_z << " present_z=" << present_z << " envelope_k=" << envelope_k
      << " envelope_tau_gamma=" << envelope_tau_gamma << " envelope_tau_xray=" << envelope_tau_xray
      << " rel_eff_order=" << rel_eff_order << " width_scale_search=" << width_scale_search
      << " deliver_background_z=" << deliver_background_z << " share_fwhm=" << share_fwhm << " split_fwhm=" << split_fwhm
      << " roi_side_fwhm=" << roi_side_fwhm << " source_evidence=" << source_evidence << " shift_carry_over=" << shift_carry_over << " step_terms=" << step_terms << " tie_iodine_escapes=" << tie_iodine_escapes << " width_refine=" << width_refine << " external=" << deliver_external_continuum << " gross_fwhm=" << gross_fwhm << " czt_tail=" << czt_tail << " skew_drf_dir=" << skew_drf_dir;
  return out.str();
}//Options::to_string()


namespace
{
/** Width corrections measured on the strong features: a smooth scale on the resolution model. */
struct WidthCorrection
{
  struct Anchor { double x, ln_scale, w; };
  vector<Anchor> anchors;
  double kernel_ln = 0.7;
  double prior_weight = 10.0;

  double scale_at( const double energy ) const
  {
    const double x = std::log( std::max( energy, 1.0 ) );
    double sw = prior_weight, sws = 0.0;
    for( const Anchor &a : anchors )
    {
      const double k = a.w * std::exp( -0.5 * std::pow( (x - a.x) / kernel_ln, 2.0 ) );
      sw += k;
      sws += k * a.ln_scale;
    }
    return std::exp( sws / sw );
  }

  double max_change() const
  {
    double answer = 0.0;
    for( const Anchor &a : anchors )
      answer = std::max( answer, std::fabs( std::log( scale_at( std::exp( a.x ) ) ) ) );
    return answer;
  }
};//struct WidthCorrection


Result fit_impl( const shared_ptr<const SpecUtils::Measurement> &foreground,
                 const shared_ptr<const SpecUtils::Measurement> &background,
                 const vector<RelActCalcAuto::SrcVariant> &sources,
                 const vector<shared_ptr<const PeakDef>> &auto_search_peaks,
                 const PeakFitUtils::CoarseResolutionType det_type,
                 const Options &opt, const WidthCorrection *correction, WidthCorrection *measured )
{
  Result result;
  vector<string> &trace = result.trace;
  try
  {
    if( !foreground || !foreground->gamma_counts() || !foreground->channel_energies() )
      throw runtime_error( "no foreground spectrum" );
    const SpecUtils::Measurement &fg = *foreground;
    trace.push_back( "options: " + opt.to_string() );

    // 1. Range: the spectroscopic extent, no lower than min_energy
    size_t lo_ch = 0, hi_ch = fg.num_gamma_channels() - 1;
    if( !PeakFitUtils::find_spectroscopic_extent( foreground, lo_ch, hi_ch ) )
    {
      lo_ch = 0;
      hi_ch = fg.num_gamma_channels() - 1;
    }
    const size_t extent_lo_ch = lo_ch;
    if( opt.turn_on )
    {
      // The turn-on is modelled, so the range starts at the first live channel above min_energy
      lo_ch = fg.find_gamma_channel( static_cast<float>(opt.min_energy) );
      const vector<float> &counts = *fg.gamma_counts();
      while( ((lo_ch + 1) < hi_ch) && !(counts[lo_ch] > 0.0f) )
        lo_ch += 1;
    }else
    {
      lo_ch = std::max( lo_ch, fg.find_gamma_channel( static_cast<float>(opt.min_energy) ) );
    }
    // The extent ends where the counts do, which can be inside the top line's upper half (a shielded Na22's
    // 1274.5 keV on a small CZT): carry the range on a few FWHM; empty channels cost nothing
    {
      const double e_hi = fg.gamma_channel_upper( hi_ch );
      const double margin = 3.0 * FitPeaksForNuclides::detail::class_shape_fwhm( det_type, e_hi );
      hi_ch = std::max( hi_ch, fg.find_gamma_channel( static_cast<float>( e_hi + margin ) ) );
    }
    hi_ch = std::min( hi_ch, fg.num_gamma_channels() - 2 );
    if( hi_ch < (lo_ch + 20) )
      throw runtime_error( "spectroscopic range too short" );

    // 2. Resolution from the search peaks, anchored to the detector class's shape
    vector<float> fwhm_coefs, fwhm_uncerts;
    double fwhm_lo = 0.0, fwhm_hi = 0.0;
    string note;
    const DetectorPeakResponse::ResolutionFnctForm form = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;
    // One search peak cannot say how wide every peak is (it may be a merged multiplet or a hump): with
    // fewer than min_width_search_peaks plain ones, the detector class's curve (the strong features then
    // measure their own widths, see width_refine)
    vector<shared_ptr<const PeakDef>> width_peaks;
    {
      // A search peak over a multiplet of the requested sources' lines measures their spread, not the resolution
      const GlobalFit::FwhmFcn class_fwhm = [det_type]( const double e ) -> double {
        return FitPeaksForNuclides::detail::class_shape_fwhm( det_type, e );
      };
      vector<string> unused;
      const vector<SourceLine> lines = (opt.width_multiplet_broadening > 0.0)
                  ? make_source_lines( sources, det_type, fg.gamma_channel_lower( lo_ch ), fg.gamma_channel_upper( hi_ch ),
                                       class_fwhm, opt, unused )
                  : vector<SourceLine>();
      string dropped;
      for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
      {
        if( !pk )
          continue;
        const double sigma = class_fwhm( pk->mean() ) * sk_fwhm_to_sigma;
        double broadening = 1.0;
        for( size_t s = 0; s < sources.size(); ++s )
        {
          // this source's prominent lines within a FWHM, by yield (one source: one activity)
          double max_yield = 0.0;
          for( const SourceLine &l : lines )
          {
            if( (l.source == s) && (l.rel_yield >= 0.05) && (std::fabs( l.energy - pk->mean() ) <= sigma / sk_fwhm_to_sigma) )
              max_yield = std::max( max_yield, l.yield );
          }
          double sw = 0.0, se = 0.0, see = 0.0;
          for( const SourceLine &l : lines )
          {
            if( (l.source != s) || (l.rel_yield < 0.05) || (std::fabs( l.energy - pk->mean() ) > sigma / sk_fwhm_to_sigma)
                || (l.yield < 0.1*max_yield) )
              continue;
            sw += l.yield;
            se += l.yield * l.energy;
            see += l.yield * l.energy * l.energy;
          }
          if( sw > 0.0 )
          {
            const double var = std::max( 0.0, see/sw - (se/sw)*(se/sw) );
            broadening = std::max( broadening, std::sqrt( 1.0 + var / (sigma*sigma) ) );
          }
        }
        if( broadening > (1.0 + opt.width_multiplet_broadening) )
          dropped += " " + SpecUtils::printCompact( pk->mean(), 4 );
        else
          width_peaks.push_back( pk );
      }
      if( !dropped.empty() )
        trace.push_back( "width model: search peaks over multiplets left out:" + dropped );
    }
    size_t num_width_peaks = 0;
    for( const shared_ptr<const PeakDef> &pk : width_peaks )
    {
      if( pk && pk->gausPeak() && (pk->amplitudeUncert() > 0.0) && ((pk->amplitude() / pk->amplitudeUncert()) >= 5.0)
          && (pk->mean() >= opt.min_energy) )
        num_width_peaks += 1;
    }
    // The class curve's energy dependence can be wrong for the detector (a 1 cm CZT cube is 22.5 keV wide at
    // 662 keV and 38.8 at 1332, the GR1-like class curve 15.8 and 20.6, so its 1 MeV peaks were trimmed as
    // "off shape" and modelled half as wide): plain search peaks spanning enough energy tilt it by a power law
    double tilt = 0.0;
    if( opt.width_tilt_min_span > 0.0 )
    {
      struct Point { double x, r, w; };
      vector<Point> points;
      for( const shared_ptr<const PeakDef> &pk : width_peaks )
      {
        const double z = (pk && pk->gausPeak() && (pk->amplitudeUncert() > 0.0)) ? (pk->amplitude() / pk->amplitudeUncert()) : 0.0;
        if( (z < 8.0) || (pk->mean() < opt.min_energy) || !(pk->fwhm() > 0.0) )
          continue;
        const double g = FitPeaksForNuclides::detail::class_shape_fwhm( det_type, pk->mean() );
        points.push_back( { std::log( pk->mean() / 300.0 ), std::log( pk->fwhm() / g ), std::min( z, 50.0 ) } );
      }
      for( int pass = 0; pass < 2; ++pass )
      {
        double sw = 0.0, sx = 0.0, sr = 0.0, x_lo = 1.0E9, x_hi = -1.0E9;
        for( const Point &p : points )
        {
          sw += p.w; sx += p.w*p.x; sr += p.w*p.r;
          x_lo = std::min( x_lo, p.x );
          x_hi = std::max( x_hi, p.x );
        }
        if( (points.size() < 3) || ((x_hi - x_lo) < std::log( opt.width_tilt_min_span )) )
        {
          tilt = 0.0;
          break;
        }
        const double xm = sx/sw, rm = sr/sw;
        double sxx = 0.0, sxr = 0.0;
        for( const Point &p : points )
        {
          sxx += p.w*(p.x - xm)*(p.x - xm);
          sxr += p.w*(p.x - xm)*(p.r - rm);
        }
        tilt = std::clamp( sxr / (sxx + opt.width_tilt_prior_weight), -opt.width_tilt_max, opt.width_tilt_max );
        // a broadened peak (multiplet, scatter) is not the resolution: drop the worst outliers, refit once
        vector<Point> kept;
        for( const Point &p : points )
        {
          if( std::fabs( p.r - (rm + tilt*(p.x - xm)) ) <= 0.25 )
            kept.push_back( p );
        }
        if( kept.size() == points.size() )
          break;
        points.swap( kept );
      }
      if( tilt != 0.0 )
      {
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "width model: class curve tilted by (E/300)^%.3f from %zu search peaks", tilt, points.size() );
        trace.push_back( buffer );
      }
    }
    // the detector's own resolution curve, when it is given: the shape the search peaks scale, or the curve
    // itself (search peaks over scatter humps can scale it 2x on a weak spectrum)
    const shared_ptr<const DetectorPeakResponse> drf = ((opt.drf_fwhm > 0) && !opt.skew_drf_dir.empty())
                                                       ? detector_response( opt.skew_drf_dir ) : nullptr;
    const bool use_drf = drf && drf->hasResolutionInfo();
    if( use_drf )
      trace.push_back( (opt.drf_fwhm >= 2) ? "width model: the detector's resolution curve"
                                           : "width model: the detector's resolution curve is the shape prior" );
    const std::function<double(double)> shape_prior = [det_type, tilt, drf, use_drf]( const double e ) -> double {
      if( use_drf )
        return drf->peakResolutionFWHM( static_cast<float>( e ) );
      return FitPeaksForNuclides::detail::class_shape_fwhm( det_type, e ) * std::pow( std::max( e, 1.0 ) / 300.0, tilt );
    };

    try
    {
      if( use_drf && (opt.drf_fwhm >= 2) )
        throw runtime_error( "the detector's" );
      if( num_width_peaks < static_cast<size_t>( opt.min_width_search_peaks ) )
        throw runtime_error( std::to_string( num_width_peaks ) + " search peaks with z >= 5" );
      FitPeaksForNuclides::detail::fit_fwhm_function_robust( width_peaks, foreground, det_type, opt.min_energy,
                                                             ((tilt != 0.0) || use_drf) ? shape_prior : nullptr, form, fwhm_coefs,
                                                             fwhm_uncerts, fwhm_lo, fwhm_hi, note );
    }catch( std::exception &e )
    {
      fwhm_coefs.clear();   // the prior curve as it is (see the lambda below)
      note = string( use_drf ? "fwhm model: detector curve (" : "fwhm model: class prior (" ) + e.what() + ")";
    }
    trace.push_back( note );
    const GlobalFit::FwhmFcn base_fwhm = [form, fwhm_coefs, fwhm_lo, fwhm_hi, shape_prior]( const double e ) -> double {
      const double f = FitPeaksForNuclides::detail::model_fwhm_at( e, form, fwhm_coefs, fwhm_lo, fwhm_hi );
      return (f > 0.0) ? f : shape_prior( e );
    };
    const WidthCorrection width_correction = correction ? *correction : WidthCorrection();
    const GlobalFit::FwhmFcn fwhm = correction
                       ? GlobalFit::FwhmFcn( [base_fwhm, width_correction]( const double e ) -> double {
                           return base_fwhm( e ) * width_correction.scale_at( e );
                         } )
                       : base_fwhm;
    if( correction )
    {
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "width correction from %zu strong features: x%.3f at 60 keV, x%.3f at 662 keV",
                correction->anchors.size(), correction->scale_at( 60.0 ), correction->scale_at( 662.0 ) );
      trace.push_back( buffer );
    }

    Model m;
    if( !opt.skew_drf_dir.empty() )
    {
      m.shape = detector_peak_shape( opt.skew_drf_dir );
      char buffer[200];
      snprintf( buffer, sizeof(buffer), "peak shape from the detector: %s", PeakDef::to_string( m.shape.type ) );
      string pars = buffer;
      for( const double v : m.shape.pars )
        pars += " " + SpecUtils::printCompact( v, 4 );
      trace.push_back( pars );
    }
    m.ch = GlobalFit::make_channels( fg, lo_ch, hi_ch, fwhm );
    m.data.resize( m.ch.n );
    for( size_t i = 0; i < m.ch.n; ++i )
      m.data[i] = (*fg.gamma_counts())[lo_ch + i];
    result.first_channel = lo_ch;
    const double range_lo = m.ch.edges.front(), range_hi = m.ch.edges.back();
    {
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "range %.1f-%.1f keV, %zu channels, %.1f FWHM", range_lo, range_hi, m.ch.n,
                m.ch.u.back() - m.ch.u.front() );
      trace.push_back( buffer );
    }

    // 3. Source lines and features
    m.lines = make_source_lines( sources, det_type, range_lo, range_hi, fwhm, opt, trace );
    m.source_scale.assign( sources.size(), 1.0 );
    m.source_present.assign( sources.size(), true );
    {
      vector<double> max_yield( sources.size(), 0.0 );
      for( const SourceLine &l : m.lines )
        max_yield[l.source] = std::max( max_yield[l.source], l.yield );
      for( size_t s = 0; s < sources.size(); ++s )
        m.source_scale[s] = (max_yield[s] > 0.0) ? (1.0 / max_yield[s]) : 1.0;
    }
    // Lines closer than a channel cannot be told apart however narrow the peaks: features merge on the
    // resolution the binning leaves (SAM's 12.5 keV channels hold 8.5 keV FWHM peaks at 60 keV, and four
    // features and two steps in the four channels below 70 keV left Pu239's fit underdetermined)
    const GlobalFit::FwhmFcn merge_width = [&]( const double e ) -> double {
      const double f = fwhm( e );
      if( !(opt.merge_bin_factor > 0.0) )
        return f;
      const size_t i = m.ch.index_of( e );
      const double bin = (i < m.ch.n) ? (m.ch.edges[i+1] - m.ch.edges[i]) : 0.0;
      return std::sqrt( f*f + std::pow( opt.merge_bin_factor * bin, 2.0 ) );
    };
    m.features = make_features( m.lines, m.source_scale, merge_width, opt.merge_fwhm, opt.cross_merge_fwhm, opt.tie_iodine_escapes );
    update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, fwhm, 1.0 );
    // A search peak on a feature is data evidence the efficiency cannot overrule (a shield can make a
    // source's weak high-energy lines its plainest ones)
    const auto search_evidence = [&]( const Feature &f ) -> bool {
      for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
      {
        if( !pk || !pk->gausPeak() || !(pk->amplitudeUncert() > 0.0) )
          continue;
        if( ((pk->amplitude() / pk->amplitudeUncert()) >= opt.promote_search_z)
            && (std::fabs( pk->mean() - f.mean ) <= (opt.promote_fwhm * fwhm( f.mean ))) )
          return true;
      }
      return false;
    };

    // Initial tiers by relative yield: a source's weak lines share its column until the efficiency says
    // which of them the data can show
    if( opt.tie_weak_features )
    {
      for( Feature &f : m.features )
      {
        double rel = 0.0, weight = 0.0;
        for( const size_t li : f.lines )
        {
          rel = std::max( rel, m.lines[li].rel_yield );
          weight += line_weight( m.lines[li], m.eff, m.source_scale );
        }
        f.tied = (rel < opt.free_min_relative_yield) && !search_evidence( f );
        f.tie_weight = weight;
      }
    }

    const auto near_feature = [&m, &fwhm]( const double e, const double num_fwhm ) -> bool {
      for( const Feature &f : m.features )
      {
        if( std::fabs( f.mean - e ) <= num_fwhm * fwhm( e ) )
          return true;
      }
      return false;
    };
    // Free extra lines only: a fixed background line is part of the offset, not a competing column
    const auto near_extra = [&m, &fwhm]( const double e, const double num_fwhm ) -> bool {
      for( const ExtraLine &x : m.extras )
      {
        if( !x.fixed && (std::fabs( x.energy - e ) <= num_fwhm * fwhm( e )) )
          return true;
      }
      return false;
    };

    // 4. Background: template + its lines; else the common field lines from the foreground search
    if( background && opt.background_template )
      m.bg = fit_background( background, fg, m.ch, det_type, opt, trace );
    if( m.bg.valid )
    {
      // Every background line stays in the model: free where the background plainly shows it and nothing
      // else claims it (so it can be delivered), else held at the background's own area
      for( const BackgroundLine &l : m.bg.lines )
      {
        const bool significant = (l.sigma > 0.0) && ((l.area / l.sigma) >= opt.background_line_z);
        ExtraLine x;
        x.energy = l.energy;
        x.background = true;
        x.fixed = !significant || near_feature( l.energy, 1.0 ) || near_extra( l.energy, 0.5 );
        x.fixed_area = l.area;
        x.fixed_sigma = l.sigma;
        m.extras.push_back( x );
      }
    }else
    {
      for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
      {
        if( !pk || !pk->gausPeak() || (pk->amplitudeUncert() <= 0.0) )
          continue;
        // Any known background line the foreground plainly shows (an instrument's own Cs137 and its Ba
        // x-rays, not just the NORM lines) is its own column, whatever source line sits beside it
        const double z = pk->amplitude() / pk->amplitudeUncert();
        if( (z < opt.background_line_z) || near_extra( pk->mean(), 0.5 )
            || (opt.nobkg_credit_sources && near_feature( pk->mean(), 0.5 ))
            || (!opt.nobkg_shadow_weak_lines && near_feature( pk->mean(), opt.nobkg_feature_clear_fwhm )) )
          continue;
        const KnownLine * const known = opt.nobkg_known_lines
                    ? known_background_line( pk->mean(), 0.5*fwhm( pk->mean() ) )
                    : nearest_known( std::begin(sk_common_lines), std::end(sk_common_lines), pk->mean(), 0.5*fwhm( pk->mean() ) );
        if( !known )
          continue;

        // ... unless a source's prominent line sits on it (the source explains the peak); a source's weak
        // line there does not compete for its counts: a z = 80 Cs137 peak is background, not Am241's
        // 662.4 keV line (a 4e-6 branch)
        vector<Feature *> beside;
        bool prominent = false;
        for( Feature &f : m.features )
        {
          if( std::fabs( f.mean - pk->mean() ) > 0.5*fwhm( pk->mean() ) )
            continue;
          beside.push_back( &f );
          prominent = prominent || (m.lines[f.dominant_line].rel_yield >= opt.nobkg_weak_line_rel_yield);
        }
        if( prominent )
          continue;
        ExtraLine x;
        x.energy = pk->mean();
        x.background = true;
        m.extras.push_back( x );
        for( Feature *f : beside )
        {
          f->bkg_shadowed = true;
          f->tied = true;
        }
      }
    }

    // A LaBr3 crystal's own La138 is always there: without a background spectrum its lines are columns
    // whatever the search found or the sources emit (a Pu239 38.7 keV line must not take its Ba K-beta)
    if( !m.bg.valid && opt.labr_intrinsic_lines && (det_type == PeakFitUtils::CoarseResolutionType::LaBr) )
    {
      for( const double e : { 32.19, 37.26, 788.74, 1435.80, 1468.0 } )
      {
        if( (e < range_lo) || (e > range_hi) )
          continue;
        // a source line under the crystal's own Ba K x-rays cannot be told from them (the pair is z ~ 70 in
        // 300 s): it takes its area from its source's other lines (U235's 37.8 keV line took 4800 counts,
        // a Pu239 38.7 keV line 13000 where 1500 were predicted)
        // A source line takes the Ba K x-rays it sits on (nobkg_credit_sources).  The 789 and 1436/1468 keV
        // lines ride on beta-gamma and x-ray summing shapes no source peak stands in for (uranium's trace U232
        // and U238 lines split the 789 keV hump into four or five peaks), so only a requested La138 takes those
        bool credited = false;
        for( const Feature &f : m.features )
        {
          const bool la138 = (RelActCalcAuto::to_name( sources[m.lines[f.dominant_line].source] ) == "La138");
          credited = credited || ((std::fabs( f.mean - e ) <= 0.5*fwhm( e )) && ((e < 40.0) || la138));
        }
        if( opt.nobkg_credit_sources && credited )
          continue;
        if( opt.labr_shadow_xray_lines && (e < 40.0) )
        {
          for( Feature &f : m.features )
          {
            if( std::fabs( f.mean - e ) <= 0.5*fwhm( e ) )
            {
              f.bkg_shadowed = true;
              f.tied = true;
            }
          }
        }
        if( near_extra( e, 0.5 ) )
          continue;
        ExtraLine x;
        x.energy = e;
        x.background = true;
        m.extras.push_back( x );
      }
    }

    // Nuisance: strong, photopeak-wide search peaks nothing else explains
    for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
    {
      if( !pk || !pk->gausPeak() || (pk->amplitudeUncert() <= 0.0) )
        continue;
      const double e = pk->mean();
      if( (e < range_lo) || (e > range_hi) )
        continue;
      const double z = pk->amplitude() / pk->amplitudeUncert();
      const double ratio = pk->fwhm() / fwhm( e );
      if( (z < opt.nuisance_min_z) || (ratio < 0.6) || (ratio > 1.4) || near_feature( e, 1.0 ) || near_extra( e, 1.0 ) )
        continue;
      ExtraLine x;
      x.energy = e;
      x.background = (known_background_line( e, 0.5*fwhm( e ) ) != nullptr);
      m.extras.push_back( x );
    }
    trace.push_back( std::to_string( m.lines.size() ) + " source lines in " + std::to_string( m.features.size() )
                     + " features; " + std::to_string( m.extras.size() ) + " background/nuisance lines" );

    // 5. Pass 1: free features, then the relative efficiency they imply
    GlobalFit::Problem p = build_problem( m, opt );
    GlobalFit::Solution sol = GlobalFit::solve( p );
    if( !sol.ok )
      throw runtime_error( "pass 1 solve failed: " + sol.error );

    // The turn-on, by deviance over a grid: a discriminator sits at the first live channels and its
    // smear is electronic noise, narrower than a peak (a wide or late edge trades with the low-energy
    // peaks and inflates them by 1/T); "none" competes too
    if( opt.turn_on )
    {
      const double extent_lo = fg.gamma_channel_lower( extent_lo_ch );
      double best_dev = sol.objective, best_e0 = 0.0, best_w = 0.0;
      const double e_start = range_lo - 0.5*fwhm( range_lo );
      const double e_stop = range_lo + 1.5*fwhm( range_lo );
      for( double e0 = e_start; e0 <= e_stop; e0 += 0.25*fwhm( e0 ) )
      {
        for( const double wf : { 0.15, 0.3, 0.5 } )
        {
          m.turnon_e0 = e0;
          m.turnon_w = wf * fwhm( e0 );
          const GlobalFit::Problem trial = build_problem( m, opt );
          const GlobalFit::Solution ts = GlobalFit::solve( trial, 8, &sol, {}, false );
          if( ts.ok && (ts.objective < best_dev) )
          {
            best_dev = ts.objective;
            best_e0 = m.turnon_e0;
            best_w = m.turnon_w;
          }
        }
      }
      m.turnon_e0 = best_e0;
      m.turnon_w = best_w;
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "turn-on: E0 %.1f keV, w %.1f keV (spectroscopic extent %.1f keV)",
                best_e0, best_w, extent_lo );
      trace.push_back( buffer );
      p = build_problem( m, opt );
      sol = GlobalFit::solve( p );
    }
    assess( m, p, sol, opt.union_fwhm, opt.present_z, opt.null_irls, opt.assess_threads );

    // Steps under the strong features before their centroids are searched: without one, a peak moves
    // toward its scatter shoulder to take it (Tc99m's 140.5 keV in a phantom fit 2 keV low and 12 % high)
    // (not for CZT: its hole-trapping tail looks like a step but is part of the peak)
    const bool use_steps = opt.step_terms && (opt.czt_step_terms || (det_type != PeakFitUtils::CoarseResolutionType::CZT));
    // A step needs spectrum below its line to be told from the peak: one at the turn-on is the peak again
    // (Pu239's 15.9 keV feature and its step were one column on SAM)
    const auto wants_step = [&]( const Feature &f ) -> bool {
      const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;
      return use_steps && !f.tied && (f.z >= opt.step_min_z) && (f.mean <= opt.step_max_energy)
             && (f.mean >= (turned_on + opt.step_min_room * merge_width( f.mean )));
    };
    if( use_steps )
    {
      size_t num_steps = 0;
      for( Feature &f : m.features )
      {
        f.step = wants_step( f );
        num_steps += f.step ? 1 : 0;
      }
      if( num_steps )
      {
        p = build_problem( m, opt );
        sol = GlobalFit::solve( p, 8, &sol );
        if( !sol.ok )
          throw runtime_error( "solve with steps failed: " + sol.error );
        assess( m, p, sol, opt.union_fwhm, opt.present_z, opt.null_irls, opt.assess_threads );
      }
    }

    // Centroid shifts of the strong features (scatter in the source or shield moves low-energy peaks;
    // calibration offsets move all of them): one golden-section search per feature, strongest first
    {
      vector<size_t> order;
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        if( m.features[fi].z >= opt.shift_min_z )
          order.push_back( fi );
      }
      std::sort( begin(order), end(order), [&m]( size_t a, size_t b ){ return m.features[a].z > m.features[b].z; } );
      for( const size_t fi : order )
      {
        Feature &f = m.features[fi];
        const double limit = opt.max_shift_fwhm * fwhm( f.mean );
        const auto deviance_at = [&]( const double shift ) -> double {
          f.shift = shift;
          GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale, m.shape );
          apply_turn_on( col, m );
          p.columns[f.column] = col;
          const GlobalFit::Solution ts = GlobalFit::solve( p, 8, &sol, {}, false );
          return ts.ok ? ts.objective : std::numeric_limits<double>::infinity();
        };
        const double gr = 0.5*(std::sqrt( 5.0 ) - 1.0);
        double a = -limit, b = limit;
        double c = b - gr*(b - a), d = a + gr*(b - a);
        double fc = deviance_at( c ), fd = deviance_at( d );
        for( int it = 0; it < 10; ++it )
        {
          if( fc < fd )
          {
            b = d; d = c; fd = fc;
            c = b - gr*(b - a);
            fc = deviance_at( c );
          }else
          {
            a = c; c = d; fc = fd;
            d = a + gr*(b - a);
            fd = deviance_at( d );
          }
        }
        const double best = 0.5*(a + b);
        const double dev_best = deviance_at( best ), dev_zero = deviance_at( 0.0 );
        f.shift = (dev_best < dev_zero) ? best : 0.0;
        GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale, m.shape );
        apply_turn_on( col, m );
        p.columns[f.column] = col;
        sol = GlobalFit::solve( p, 8, &sol );
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "shift of feature %.2f keV: %+.2f keV", f.mean, f.shift );
        trace.push_back( buffer );
      }

      // Calibration: a gain or non-linearity error moves every line, not just the strong ones (NGH's lines
      // above 1 MeV sit ~0.17 FWHM high), so the strong features' shifts, in FWHM and smoothed over ln(E),
      // carry over to the rest; with no strong feature near, the prior weight keeps a line where it is.
      if( opt.shift_carry_over )
      {
        struct Anchor { double x, s, w; };
        vector<Anchor> anchors;
        for( const size_t fi : order )
        {
          const Feature &f = m.features[fi];
          anchors.push_back( { std::log( f.mean ), f.shift / fwhm( f.mean ), std::min( f.z, 50.0 ) } );
        }
        // Free background lines sit where the background spectrum's search put them: against their known
        // energies they measure the calibration too (NGH's Cs137 reads 666.5 keV)
        for( const ExtraLine &x : m.extras )
        {
          if( x.fixed || !x.background || (x.z < opt.shift_min_z) )
            continue;
          const KnownLine * const known = known_background_line( x.energy, 0.5*fwhm( x.energy ) );
          if( known )
            anchors.push_back( { std::log( known->energy ), (x.energy - known->energy) / fwhm( known->energy ), std::min( x.z, 50.0 ) } );
        }
        // So do foreground search peaks on an isolated feature led by one line (half weight: a search
        // centroid is pulled by whatever sits beside the peak)
        for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
        {
          if( !pk || !pk->gausPeak() || !(pk->amplitudeUncert() > 0.0) )
            continue;
          const double z = pk->amplitude() / pk->amplitudeUncert();
          if( z < opt.calibration_search_min_z )
            continue;
          const Feature *match = nullptr;
          bool isolated = true;
          for( const Feature &f : m.features )
          {
            const double d = std::fabs( f.mean - pk->mean() ) / fwhm( f.mean );
            if( (d <= 0.4) && !f.tied && (f.z < opt.shift_min_z) && (match == nullptr) )
              match = &f;
            else if( (d <= 1.5) && (f.z >= opt.present_z) )
              isolated = false;
          }
          if( !match || !isolated )
            continue;
          double dominant = 0.0;
          for( const double w : match->weights )
            dominant = std::max( dominant, w );
          if( dominant < 0.8 )
            continue;
          const double nominal = match->mean - match->shift;
          anchors.push_back( { std::log( nominal ), (pk->mean() - nominal) / fwhm( nominal ), 0.5*std::min( z, 50.0 ) } );
        }
        // A calibration error is smooth over the whole range, but a kernel only reaches as far as its anchors
        // (NGH's weak lines above 1 MeV were left 0.2 FWHM low): a polynomial in E (keV, residuals in FWHM)
        // carries it, held toward no shift by prior anchors at the range's ends and middle, and the kernel
        // smooths what the polynomial leaves (a shield's scatter shifts are local)
        Eigen::Vector3d poly = Eigen::Vector3d::Zero();   // keV, in u = E/1000
        const int order = std::min( opt.shift_poly_order, 2 );
        if( (order >= 0) && !anchors.empty() )
        {
          Eigen::Matrix3d M = Eigen::Matrix3d::Zero();
          Eigen::Vector3d v = Eigen::Vector3d::Zero();
          const auto add_row = [&]( const double e, const double s, const double w ) {
            const double u = e / 1000.0, f = fwhm( e );
            Eigen::Vector3d row( 1.0 / f, (order >= 1) ? (u / f) : 0.0, (order >= 2) ? (u*u / f) : 0.0 );
            M += w * row * row.transpose();
            v += w * row * s;
          };
          for( const Anchor &a : anchors )
            add_row( std::exp( a.x ), a.s, a.w );
          for( const double e : { range_lo, std::sqrt( range_lo * range_hi ), range_hi } )
            add_row( e, 0.0, opt.shift_prior_weight );
          for( int k = order + 1; k < 3; ++k )
            M( k, k ) = 1.0;   // unused terms
          poly = M.ldlt().solve( v );
          if( !poly.allFinite() )
            poly = Eigen::Vector3d::Zero();
        }
        const auto poly_at = [&poly]( const double e ) -> double {
          const double u = e / 1000.0;
          return poly(0) + poly(1)*u + poly(2)*u*u;
        };

        size_t num_moved = 0;
        for( Feature &f : m.features )
        {
          if( f.z >= opt.shift_min_z )
            continue;
          const double x = std::log( f.mean );
          double sw = opt.shift_prior_weight, sws = 0.0;
          for( const Anchor &a : anchors )
          {
            const double k = a.w * std::exp( -0.5 * std::pow( (x - a.x) / opt.shift_kernel_ln, 2.0 ) );
            const double e = std::exp( a.x );
            sw += k;
            sws += k * (a.s - poly_at( e ) / fwhm( e ));
          }
          const double nominal = f.mean - f.shift;
          const double limit = (order >= 0) ? (opt.max_shift_fwhm * fwhm( f.mean )) : std::numeric_limits<double>::infinity();
          f.shift = std::max( -limit, std::min( limit, poly_at( nominal ) + (sws / sw) * fwhm( f.mean ) ) );
          num_moved += (std::fabs( f.shift ) > 0.02 * fwhm( f.mean )) ? 1 : 0;
        }
        char buffer[192];
        snprintf( buffer, sizeof(buffer), "calibration shift carried to %zu features from %zu anchors; polynomial %+.2f %+.2f %+.2f keV"
                  " (shift at 100/1000/2000 keV: %+.2f/%+.2f/%+.2f)", num_moved, anchors.size(), poly(0), poly(1), poly(2),
                  poly_at( 100.0 ), poly_at( 1000.0 ), poly_at( 2000.0 ) );
        trace.push_back( buffer );
        if( num_moved )
        {
          p = build_problem( m, opt );
          sol = GlobalFit::solve( p, 8, &sol );
          if( !sol.ok )
            throw runtime_error( "solve after the calibration shift failed: " + sol.error );
          assess( m, p, sol, opt.union_fwhm, opt.present_z, opt.null_irls, opt.assess_threads );
        }
      }
    }

    // CZT: incomplete charge collection gives every peak a low-side tail holding a share of its counts that
    // grows with energy (as Gaussians, GR1 areas ran 3, 7 and 17 % low at 100-300, 300-1000 and > 1000 keV).
    // Each strong feature measures its own tail (InterSpec's GADRAS CZT shape: the tail % at its energy, by
    // golden-section on the deviance); a power law in energy through them sets the shape of every column and
    // delivered peak.  Before the widths, which a Gaussian measures wider on a tailed peak.
    if( opt.czt_tail && opt.skew_drf_dir.empty() && (det_type == PeakFitUtils::CoarseResolutionType::CZT) )
    {
      struct TailAnchor { double x, y, w; };   // ln(E/661), ln(tail % at E), weight
      vector<TailAnchor> anchors;
      const size_t npar = PeakDef::num_skew_parameters( PeakDef::SkewType::GadrasCZT );
      for( Feature &f : m.features )
      {
        if( f.tied || (f.z < opt.tail_min_z) || (f.mean < opt.tail_min_energy) )
          continue;
        const GlobalFit::Column original = p.columns[f.column];
        const auto deviance_at = [&]( const double ln_tail ) -> double {
          PeakShape trial;
          trial.type = PeakDef::SkewType::GadrasCZT;
          trial.pars.assign( npar, 0.0 );
          trial.pars[0] = std::exp( ln_tail );
          GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale, trial );
          apply_turn_on( col, m );
          p.columns[f.column] = col;
          const GlobalFit::Solution ts = GlobalFit::solve( p, 8, &sol, {}, false );
          return ts.ok ? ts.objective : std::numeric_limits<double>::infinity();
        };
        const double gr = 0.5*(std::sqrt( 5.0 ) - 1.0);
        double a = std::log( 0.3 ), b = std::log( 100.0 );
        double c = b - gr*(b - a), d = a + gr*(b - a);
        double fc = deviance_at( c ), fd = deviance_at( d );
        for( int it = 0; it < 12; ++it )
        {
          if( fc < fd )
          {
            b = d; d = c; fd = fc;
            c = b - gr*(b - a);
            fc = deviance_at( c );
          }else
          {
            a = c; c = d; fc = fd;
            d = a + gr*(b - a);
            fd = deviance_at( d );
          }
        }
        const double best = 0.5*(a + b);
        const double gain = sol.objective - deviance_at( best );
        p.columns[f.column] = original;
        anchors.push_back( { std::log( f.mean / 661.0 ), best, std::min( f.z, 100.0 ) } );
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "tail of feature %.2f keV: %.2f %% (deviance %.1f lower than a Gaussian)",
                  f.mean, std::exp( best ), gain );
        trace.push_back( buffer );
      }

      const size_t num_measured = anchors.size();
      if( (opt.tail_prior_weight > 0.0) && (opt.tail_prior_661 > 0.0) )
      {
        for( const double e : { 200.0, 661.0, 1500.0 } )
        {
          const double x = std::log( e / 661.0 );
          anchors.push_back( { x, std::log( opt.tail_prior_661 ) + opt.tail_prior_power * x, opt.tail_prior_weight } );
        }
      }
      if( !anchors.empty() )
      {
        double sw = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0, x_lo = anchors.front().x, x_hi = x_lo;
        for( const TailAnchor &t : anchors )
        {
          sw += t.w; sx += t.w*t.x; sy += t.w*t.y; sxx += t.w*t.x*t.x; sxy += t.w*t.x*t.y;
          x_lo = std::min( x_lo, t.x );
          x_hi = std::max( x_hi, t.x );
        }
        // the power needs anchors spread in energy; GADRAS treats a negative power as none
        const double det = sw*sxx - sx*sx;
        const double power = ((anchors.size() >= 2) && ((x_hi - x_lo) >= 0.3) && (det > 0.0))
                             ? std::max( 0.0, std::min( 3.0, (sw*sxy - sx*sy) / det ) ) : 0.0;
        const double ln_tail_661 = (sy - power*sx) / sw;
        m.shape.type = PeakDef::SkewType::GadrasCZT;
        m.shape.pars.assign( npar, 0.0 );
        m.shape.pars[0] = std::exp( ln_tail_661 );
        m.shape.pars[2] = power;

        p = build_problem( m, opt );
        sol = GlobalFit::solve( p, 8, &sol );
        if( !sol.ok )
          throw runtime_error( "solve with the CZT tail failed: " + sol.error );
        assess( m, p, sol, opt.union_fwhm, opt.present_z, opt.null_irls, opt.assess_threads );
        char buffer[160];
        snprintf( buffer, sizeof(buffer), "CZT tail: %.2f %% at 661 keV, power %.2f, from %zu features and the class prior",
                  m.shape.pars[0], power, num_measured );
        trace.push_back( buffer );
      }
    }

    // Widths: the resolution model comes from search peaks, which merge multiplets (Gd153's 97+103 keV in
    // CZT made it twice too wide); each strong feature, knowing its own lines, measures a width scale.  Only
    // narrowing is trusted much: a wider peak always takes some continuum, so deviance favours it.
    if( measured && opt.width_refine )
    {
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        Feature &f = m.features[fi];
        if( f.tied || (f.z < opt.width_refine_min_z) )
          continue;
        const GlobalFit::Column original = p.columns[f.column];
        const auto deviance_at = [&]( const double ln_scale ) -> double {
          GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale * std::exp( ln_scale ), m.shape );
          apply_turn_on( col, m );
          p.columns[f.column] = col;
          const GlobalFit::Solution ts = GlobalFit::solve( p, 8, &sol, {}, false );
          return ts.ok ? ts.objective : std::numeric_limits<double>::infinity();
        };
        const double gr = 0.5*(std::sqrt( 5.0 ) - 1.0);
        double a = std::log( 0.5 ), b = std::log( opt.width_refine_max_scale );
        double c = b - gr*(b - a), d = a + gr*(b - a);
        double fc = deviance_at( c ), fd = deviance_at( d );
        for( int it = 0; it < 12; ++it )
        {
          if( fc < fd )
          {
            b = d; d = c; fd = fc;
            c = b - gr*(b - a);
            fc = deviance_at( c );
          }else
          {
            a = c; c = d; fc = fd;
            d = a + gr*(b - a);
            fd = deviance_at( d );
          }
        }
        const double best = 0.5*(a + b);
        p.columns[f.column] = original;
        measured->anchors.push_back( { std::log( f.mean ), best, std::min( f.z, 100.0 ) } );
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "width of feature %.2f keV: x%.3f", f.mean, std::exp( best ) );
        trace.push_back( buffer );
      }
    }

    // Source evidence: a requested source must show a gamma no other requested source explains.  A trace
    // source whose lines sit on another's (U232's 238.6 keV on Ra226's 242.0 keV in uranium ore) would
    // otherwise be credited with them and anchor its own efficiency on them.  A source showing no such
    // line, while another source does, is demoted: its features are tied and shared ones go to the
    // others.  Only a source with a prominent line of its own to show is judged (Xe133's 81 keV is
    // Xe133m's too, so Xe133m's 233 keV decides), and sources without gammas (an element's x-rays) are exempt.
    if( opt.source_evidence && (sources.size() > 1) )
    {
      const auto is_gamma = []( const SourceLine &l ) -> bool { return !l.xray && !l.iodine_escape && !l.pair_escape; };
      vector<bool> has_gamma( sources.size(), false );
      for( const SourceLine &l : m.lines )
        has_gamma[l.source] = has_gamma[l.source] || is_gamma( l );
      // The feature is source s's own when s's gamma leads it and no other source has a comparably
      // prominent line in or under it (weak coincidences, Ra226's 580 keV beside U232's 583 keV, do not count)
      vector<double> evidence( sources.size(), 0.0 );
      vector<bool> own_feature( m.features.size(), false );
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        const Feature &f = m.features[fi];
        if( f.tied )
          continue;
        const size_t s = m.lines[f.dominant_line].source;
        bool own = is_gamma( m.lines[f.dominant_line] );
        double own_rel = 0.0;
        for( const size_t li : f.lines )
        {
          if( m.lines[li].source == s )
            own_rel = std::max( own_rel, m.lines[li].rel_yield );
        }
        for( size_t li = 0; own && (li < m.lines.size()); ++li )
        {
          const SourceLine &l = m.lines[li];
          own = (l.source == s) || (l.rel_yield < opt.evidence_other_fraction * own_rel)
                || (std::fabs( l.energy - f.mean ) > fwhm( f.mean ));
        }
        own_feature[fi] = own;
        if( own && (f.z >= opt.present_z) )
          evidence[s] = std::max( evidence[s], f.z );
      }

      // Prominence counts what the detector sees: yields weighted by the efficiency shape of the sources
      // that did show themselves (U238's 1001 keV is its strongest gamma, but at NaI efficiency its 63 keV
      // line is the plainer one).  No such shape, no judgement.
      vector<bool> shown( sources.size(), false );
      for( size_t s = 0; s < sources.size(); ++s )
        shown[s] = (evidence[s] >= opt.present_z);
      const RelEff shape = fit_rel_eff( m.features, m.lines, shown, opt.present_z, opt.rel_eff_order, -1 );
      double xlo = std::numeric_limits<double>::infinity(), xhi = -xlo;
      for( const pair<const size_t,pair<double,double>> &r : shape.x_range )
      {
        xlo = std::min( xlo, r.second.first );
        xhi = std::max( xhi, r.second.second );
      }
      const auto seen_yield = [&]( const SourceLine &l ) -> double {
        const double x = std::min( std::max( std::log( l.eff_energy ), xlo ), xhi );
        return l.yield * std::exp( shape.ln_eff( std::exp( x ) ) );
      };
      vector<double> max_seen( sources.size(), 0.0 );
      for( const SourceLine &l : m.lines )
      {
        if( is_gamma( l ) )
          max_seen[l.source] = std::max( max_seen[l.source], seen_yield( l ) );
      }
      trace.push_back( "evidence shape: " + string( shape.valid ? "valid" : "invalid" ) + ", "
                       + std::to_string( shape.num_rows ) + " rows" );
      vector<bool> had_chance( sources.size(), false );   // it has a prominent line of its own to show
      for( size_t fi = 0; shape.valid && (fi < m.features.size()); ++fi )
      {
        if( !own_feature[fi] )
          continue;
        const Feature &f = m.features[fi];
        const size_t s = m.lines[f.dominant_line].source;
        for( const size_t li : f.lines )
        {
          const SourceLine &l = m.lines[li];
          if( (l.source == s) && is_gamma( l ) && (max_seen[s] > 0.0)
              && ((seen_yield( l ) / max_seen[s]) >= opt.evidence_prominent_yield) )
            had_chance[s] = true;
        }
      }
      const bool any = (*std::max_element( begin(evidence), end(evidence) )) >= opt.present_z;
      for( size_t s = 0; s < sources.size(); ++s )
      {
        char buffer[160];
        snprintf( buffer, sizeof(buffer), "source %s evidence: z %.2f%s%s", RelActCalcAuto::to_name( sources[s] ).c_str(),
                  evidence[s], had_chance[s] ? "" : " (no prominent own line)", has_gamma[s] ? "" : " (no gammas)" );
        trace.push_back( buffer );
      }
      bool demoted = false;
      for( size_t s = 0; any && (s < sources.size()); ++s )
      {
        if( !has_gamma[s] || !had_chance[s] || (evidence[s] >= opt.present_z) )
          continue;
        m.source_present[s] = false;
        m.source_scale[s] *= 1.0E-6;
        demoted = true;
        char buffer[160];
        snprintf( buffer, sizeof(buffer), "source %s: no line of its own (best z %.2f): demoted",
                  RelActCalcAuto::to_name( sources[s] ).c_str(), evidence[s] );
        trace.push_back( buffer );
      }
      if( demoted )
      {
        update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, fwhm, m.width_scale );
        for( Feature &f : m.features )
          f.source = m.lines[f.dominant_line].source;
      }
    }
    m.eff = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, opt.rel_eff_order, -1 );

    // Re-tier with the efficiency: a feature is free when the efficiency predicts the data can show it
    // (z >= tie_max_predicted_z) or it was free and the data did show it (alone or with its neighbours);
    // the rest share their source's column, so a dense list of weak lines cannot comb the continuum
    if( opt.tie_weak_features )
    {
      size_t num_tied = 0;
      for( Feature &f : m.features )
      {
        const SourceLine &dom = m.lines[f.dominant_line];
        double relative = 0.0;   // the feature's relative prediction within its source
        for( const size_t li : f.lines )
          relative += line_weight( m.lines[li], m.eff, m.source_scale );
        // (a partial prediction only for a gamma: x-ray yields are not reliable enough, and Pu239's L x-rays at
        // the turn-on, freed so, took 63000 counts and broke the presence tests)
        const bool partial = opt.tier_partial_prediction && !dom.xray && !dom.iodine_escape && !dom.pair_escape;
        const double pred = predict_area( f, m.lines, m.eff, partial );
        double background = 0.0;
        const double half = fwhm( f.mean );
        for( size_t i = 0; i < m.ch.n; ++i )
        {
          if( std::fabs( m.ch.center[i] - f.mean ) <= half )
            background += sol.model[i];
        }
        const double pred_z = (pred > 0.0) ? (pred / std::sqrt( pred + std::max( background, 1.0 ) )) : 0.0;
        const bool shown = !f.tied && ((f.z >= opt.present_z) || (f.z_union >= opt.present_z));
        // a feature centred below the first live channel cannot be measured: free, it can take any amount of
        // the turn-on's rise (Pu239's L x-rays at 12 keV went from 0 to 63000 counts on an unrelated change)
        f.tied = !m.source_present[f.source] || f.bkg_shadowed || (opt.tie_below_range && (f.mean < range_lo))
                 || (!shown && (pred_z < opt.tie_max_predicted_z) && !dom.pair_escape && !search_evidence( f ));
        f.tie_weight = relative;
        num_tied += f.tied ? 1 : 0;
      }
      trace.push_back( std::to_string( num_tied ) + " of " + std::to_string( m.features.size() ) + " features tied to their source" );
    }

    // 6. Pass 2: physics terms at the strong lines, feature weights from the efficiency, width scale
    if( opt.physics_terms )
    {
      vector<double> strong;
      for( const Feature &f : m.features )
      {
        if( (f.z >= opt.physics_min_z) && (f.mean >= opt.physics_min_energy) )
          strong.push_back( f.mean );
      }
      for( const ExtraLine &x : m.extras )
      {
        const double z = x.fixed ? ((x.fixed_sigma > 0.0) ? (x.fixed_area / x.fixed_sigma) : 0.0) : x.z;
        if( (z >= opt.physics_min_z) && (x.energy >= opt.physics_min_energy) )
          strong.push_back( x.energy );
      }
      std::sort( begin(strong), end(strong) );
      for( Feature &f : m.features )
        f.step = wants_step( f );
      for( const double e : strong )
      {
        if( m.physics_energies.empty() || ((e - m.physics_energies.back()) > fwhm( e )) )
          m.physics_energies.push_back( e );
      }
    }

    if( opt.width_scale_search )
    {
      vector<pair<double,double>> trials;   // scale, deviance
      for( double s = 0.85; s <= 1.2001; s += 0.05 )
      {
        m.width_scale = s;
        const GlobalFit::Problem trial = build_problem( m, opt );
        const GlobalFit::Solution ts = GlobalFit::solve( trial );
        if( ts.ok )
          trials.emplace_back( s, ts.objective );
      }
      if( !trials.empty() )
      {
        size_t best = 0;
        for( size_t k = 1; k < trials.size(); ++k )
          best = (trials[k].second < trials[best].second) ? k : best;
        double scale = trials[best].first;
        if( (best > 0) && ((best + 1) < trials.size()) )
        {
          // parabola through the best and its neighbours
          const double d0 = trials[best-1].second, d1 = trials[best].second, d2 = trials[best+1].second;
          const double denom = d0 - 2.0*d1 + d2;
          if( denom > 0.0 )
            scale += 0.05 * 0.5 * (d0 - d2) / denom;
        }
        m.width_scale = scale;
        trace.push_back( "width scale " + std::to_string( scale ) );
      }
    }

    p = build_problem( m, opt );
    sol = GlobalFit::solve( p );
    if( !sol.ok )
      throw runtime_error( "pass 2 solve failed: " + sol.error );
    assess( m, p, sol, opt.union_fwhm, opt.present_z, opt.null_irls, opt.assess_threads );
    m.eff = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, opt.rel_eff_order, -1 );

    // 7. Presence: deviance z, then the efficiency envelope (leave-one-out prediction; only an area too
    // HIGH for the source's other lines says the feature took structure - a low one is still a line)
    map<size_t,double> strongest_z;   // per dominant source: its anchor is never judged
    for( const Feature &f : m.features )
    {
      const size_t s = m.lines[f.dominant_line].source;
      strongest_z[s] = std::max( strongest_z[s], f.z );
    }
    for( size_t fi = 0; fi < m.features.size(); ++fi )
    {
      Feature &f = m.features[fi];
      const SourceLine &dom = m.lines[f.dominant_line];
      f.envelope_ok = true;
      f.predicted = -1.0;
      if( !f.tied && ((f.z >= opt.present_z) || (f.z_union >= opt.present_z)) )
      {
        const RelEff loo = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, opt.rel_eff_order, static_cast<long>(fi) );
        const map<size_t,size_t>::const_iterator rows = loo.rows_per_source.find( dom.source );
        const map<size_t,pair<double,double>>::const_iterator span = loo.x_range.find( dom.source );
        // The curve predicts by interpolation; it may reach a little past its lines (efficiency changes
        // slowly), with the tolerance widened by the distance: beyond that it is not judged.
        const double x = std::log( dom.eff_energy );
        double beyond = 0.0;
        if( span != end(loo.x_range) )
          beyond = std::max( 0.0, std::max( span->second.first - x, x - span->second.second ) );
        const bool in_reach = (span != end(loo.x_range)) && (beyond <= opt.envelope_max_extrapolation);
        const bool can_judge = loo.valid && (rows != end(loo.rows_per_source)) && (rows->second >= 2) && in_reach
                               && (f.z < strongest_z[dom.source]) && !dom.pair_escape;
        if( can_judge )
        {
          f.predicted = predict_area( f, m.lines, loo );
          if( f.predicted > 0.0 )
          {
            const double tau = (dom.xray ? opt.envelope_tau_xray : opt.envelope_tau_gamma) + beyond;
            const double rel = (f.area_sigma > 0.0) ? (f.area_sigma / f.area) : 0.0;
            f.envelope_ok = (std::log( f.area / f.predicted ) <= opt.envelope_k * std::sqrt( tau*tau + rel*rel ));
          }
        }
      }
      // Above the turn-on: enough of it passes the discriminator to be seen.  A line the threshold cuts in
      // half (Pd103's 39.8 keV in a CZT whose threshold is 40 keV) is delivered as what the data show.
      f.visible = 1.0;
      if( m.turnon_w > 0.0 )
      {
        const GlobalFit::Column bare = feature_column( f, m.lines, m.ch, m.width_scale, m.shape );
        double all = 0.0, seen = 0.0;
        for( size_t i = 0; i < bare.values.size(); ++i )
        {
          all += bare.values[i];
          seen += bare.values[i] * turn_on_at( m, m.ch.center[bare.offset + i] );
        }
        f.visible = (all > 0.0) ? (seen / all) : 0.0;
      }
      // (a line centred below the first live channel is the turn-on's own rise, not a cut line)
      const bool above_turn_on = (m.turnon_w > 0.0)
                    ? ((f.visible >= 0.5) || ((f.visible >= opt.min_visible_fraction) && (f.mean >= range_lo)))
                    : (f.mean >= (range_lo + 0.5*fwhm( f.mean )));
      // On a NaI's turn-on rise a modest feature is mostly the rise (reviewers: Tc99m's K x-rays at 18-21 keV
      // and U's L x-rays overshoot the data); a plain one still shows (Cd109's 22 keV, z ~ 300), as does a
      // source's leading gamma
      const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;   // 90 % passed
      const bool leading_gamma = !dom.xray && !dom.iodine_escape && !dom.pair_escape && (dom.rel_yield >= 0.5);
      const bool clear_of_rise = (det_type != PeakFitUtils::CoarseResolutionType::Low)
                                 || (f.mean >= (turned_on + opt.turnon_zone_fwhm * fwhm( f.mean )))
                                 || (std::max( f.z, f.z_union ) >= opt.turnon_zone_min_z) || leading_gamma;
      const bool present = ((f.z >= opt.present_z)
                            || ((f.z_union >= opt.present_z) && (f.z >= opt.union_member_min_z)))
                           && clear_of_rise;
      f.delivered = !f.tied && present && f.envelope_ok && above_turn_on;
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "feature %.2f keV (%zu lines, %s%s%s): area %.1f +- %.1f, z %.2f (union %.2f), predicted %.1f%s%s",
                f.mean, f.lines.size(), RelActCalcAuto::to_name( sources[dom.source] ).c_str(),
                dom.iodine_escape ? " I-escape" : (dom.pair_escape ? " pair-escape" : (dom.xray ? " x-ray" : "")),
                f.tied ? " tied" : "", f.area, f.area_sigma, f.z, f.z_union, f.predicted,
                f.envelope_ok ? "" : " ENVELOPE", f.delivered ? " DELIVERED" : "" );
      trace.push_back( buffer );
    }

    // Gross areas: the background is not subtracted from the foreground, so a background line under a
    // delivered source peak is part of what the data show there.  Presence was judged with the line held at
    // the background's area (a source cannot take background counts).  For delivery, one too close or too
    // weak to fit on its own joins the feature's column (at its background-to-source ratio) and one beside
    // it is freed; a last solve fits them to the foreground.  Adding the background's area instead would
    // carry its noise: a short background misjudges a line, and the spline, not the peak, absorbs that.
    if( opt.gross_fwhm > 0.0 )
    {
      size_t num_changed = 0;
      for( ExtraLine &x : m.extras )
      {
        const double z = (x.fixed_sigma > 0.0) ? (x.fixed_area / x.fixed_sigma) : 0.0;
        if( !x.fixed || !x.background )
          continue;
        Feature *nearest = nullptr;
        for( Feature &f : m.features )
        {
          if( f.delivered && (f.area > 0.0)
              && (!nearest || (std::fabs( f.mean - x.energy ) < std::fabs( nearest->mean - x.energy ))) )
            nearest = &f;
        }
        const double dist = nearest ? std::fabs( nearest->mean - x.energy ) : 0.0;
        if( !nearest )
          continue;
        // One on the peak joins however weakly a short background shows it: it adds nothing to the peak's
        // shape, so the foreground alone sets the gross area (a 300 s IdentiFINDER-LaBr3 background shows
        // no line at z >= 3, and Pb212's 238.6 keV line stayed in the continuum under U232's, 57 % low)
        const bool coincident = opt.gross_coincident_any_z && (dist < (opt.merge_delivered_fwhm * fwhm( x.energy )));
        if( (z < opt.gross_min_z) && !coincident )
          continue;
        if( dist > (opt.gross_fwhm * fwhm( x.energy )) )
        {
          // Beside the peak, in its ROI (an NGH's own Cs137 in the 541-683 keV ROI of Ir192's 605 keV line): one
          // the background shows plainly is fitted to the foreground and delivered as a background peak, rather
          // than held in the continuum at the background spectrum's area and position
          if( (opt.gross_beside > 0) && (z >= opt.deliver_background_z)
              && (dist <= ((opt.roi_side_fwhm + 1.0) * fwhm( x.energy ))) )
          {
            if( opt.gross_beside >= 2 )
            {
              x.fixed = false;
              x.z = z;
              ++num_changed;
            }else
            {
              x.deliver_fixed = true;
            }
            char buffer[192];
            snprintf( buffer, sizeof(buffer), "background line %.2f keV (area %.1f +- %.1f in the background) %s in the ROI of the %.2f keV feature (gross)",
                      x.energy, x.fixed_area, x.fixed_sigma, x.deliver_fixed ? "delivered at that area" : "freed", nearest->mean );
            trace.push_back( buffer );
          }
          continue;
        }
        const bool join = (dist < (opt.merge_delivered_fwhm * fwhm( x.energy ))) || (z < opt.deliver_background_z);
        if( join )
        {
          // At the background spectrum's reading of it.  Moving a coincident one to the feature's position
          // (NGH's background K40 reads 1458 keV, the foreground ~1477, the feature 1467) did slightly worse
          // overall, since the weak features are the ones still placed low (g34)
          nearest->gross_energies.push_back( x.energy );
          nearest->gross_weights.push_back( std::max( 0.0, x.fixed_area ) / nearest->area );
          x.joined = true;
        }else
        {
          x.fixed = false;
          x.z = z;   // it is there as surely as the background shows it
        }
        ++num_changed;
        char buffer[160];
        snprintf( buffer, sizeof(buffer), "background line %.2f keV (area %.1f +- %.1f in the background) %s the %.2f keV feature (gross)",
                  x.energy, x.fixed_area, x.fixed_sigma, join ? "joins" : "freed beside", nearest->mean );
        trace.push_back( buffer );
      }

      if( num_changed )
      {
        p = build_problem( m, opt );
        sol = GlobalFit::solve( p );
        if( !sol.ok )
          throw runtime_error( "gross solve failed: " + sol.error );
        // Areas from it; presence stays as judged above
        map<size_t,double> tied_total;
        for( const Feature &f : m.features )
        {
          if( f.tied )
            tied_total[f.column] += f.tie_weight;
        }
        for( Feature &f : m.features )
        {
          const double share = f.tied ? ((tied_total[f.column] > 0.0) ? (f.tie_weight / tied_total[f.column]) : 0.0) : 1.0;
          f.area = share * sol.coef[f.column];
          f.area_sigma = share * sol.coef_sigma[f.column];
        }
        for( ExtraLine &x : m.extras )
        {
          if( x.fixed || x.joined )
            continue;
          x.area = sol.coef[x.column];
          x.area_sigma = sol.coef_sigma[x.column];
        }
      }
    }

    // 8. Delivery: features, then background lines on or beside the delivered ROIs
    const double peak_scale = m.width_scale;
    vector<PeakDef> peaks;
    for( const Feature &f : m.features )
    {
      if( !f.delivered )
        continue;
      // Lines it holds that the data resolve from each other are delivered as their own peaks, at the model's
      // shares of its area (one Gaussian with the feature's moments missed both flanks of Zr95's 724/757 keV)
      const vector<Feature> parts = ((opt.split_feature_fwhm > 0.0) && (f.visible >= 0.5) && (f.lines.size() > 1))
                                    ? split_feature( f, m.lines, fwhm, opt.split_feature_fwhm, peak_scale,
                                                     opt.split_min_share, opt.present_z ) : vector<Feature>();
      if( parts.size() > 1 )
      {
        vector<PeakDef> part_peaks;
        for( const Feature &part : parts )
          part_peaks.push_back( feature_peak( part, m.lines, sources ) );
        // gross: each background line in its column joins the nearest part
        for( size_t k = 0; k < f.gross_energies.size(); ++k )
        {
          const double e = f.gross_energies[k];
          size_t near = 0;
          for( size_t j = 1; j < part_peaks.size(); ++j )
            near = (std::fabs( part_peaks[j].mean() - e ) < std::fabs( part_peaks[near].mean() - e )) ? j : near;
          const double added = f.area * f.gross_weights[k];
          const double uncert = part_peaks[near].amplitudeUncert() * (part_peaks[near].amplitude() + added)
                                / std::max( part_peaks[near].amplitude(), 1.0E-12 );
          part_peaks[near] = combine_peaks( part_peaks[near], PeakDef( e, peak_scale * fwhm( e ) * sk_fwhm_to_sigma, added ), false );
          part_peaks[near].setAmplitudeUncert( uncert );
        }
        peaks.insert( end(peaks), begin(part_peaks), end(part_peaks) );
      }else
      {
        PeakDef peak = feature_peak( f, m.lines, sources );
        // Gross: the background lines in its column are part of the peak (moments matched, the source's identity)
        double gross_factor = 1.0;
        for( size_t k = 0; k < f.gross_energies.size(); ++k )
        {
          const double e = f.gross_energies[k];
          peak = combine_peaks( peak, PeakDef( e, peak_scale * fwhm( e ) * sk_fwhm_to_sigma, f.area * f.gross_weights[k] ), false );
          gross_factor += f.gross_weights[k];
        }
        peak.setAmplitudeUncert( f.area_sigma * gross_factor );
        if( f.visible < 0.5 )
        {
          // the part the discriminator passes: its moments and counts, which is what the data show
          GlobalFit::Column col = feature_column( f, m.lines, m.ch, m.width_scale, m.shape );
          apply_turn_on( col, m );
          double sum = 0.0, sum_e = 0.0, sum_e2 = 0.0;
          for( size_t i = 0; i < col.values.size(); ++i )
          {
            const double e = m.ch.center[col.offset + i];
            sum += col.values[i];
            sum_e += col.values[i] * e;
            sum_e2 += col.values[i] * e * e;
          }
          if( sum > 0.0 )
          {
            const double mean = sum_e / sum;
            peak.setMean( mean );
            peak.setSigma( std::sqrt( std::max( sum_e2/sum - mean*mean, 0.25*f.sigma*f.sigma ) ) );
            peak.setAmplitude( f.area * gross_factor * f.visible );
            peak.setAmplitudeUncert( f.area_sigma * gross_factor * f.visible );
          }
        }
        peaks.push_back( peak );
      }
      // Its iodine escapes, where their tied area stands out of what lies under them
      for( size_t k = 0; k < f.companions.size(); ++k )
      {
        Feature esc;
        esc.dominant_line = f.companions[k];
        esc.mean = m.lines[f.companions[k]].energy + f.shift;
        esc.sigma = m.width_scale * fwhm( esc.mean ) * sk_fwhm_to_sigma;
        esc.area = f.area * f.companion_weights[k];
        esc.area_sigma = f.area_sigma * f.companion_weights[k];
        double under = 0.0;
        for( size_t i = 0; i < m.ch.n; ++i )
        {
          if( std::fabs( m.ch.center[i] - esc.mean ) <= fwhm( esc.mean ) )
            under += sol.model[i];
        }
        if( (esc.area / std::sqrt( std::max( under, 1.0 ) )) >= opt.present_z )
          peaks.push_back( feature_peak( esc, m.lines, sources ) );
      }
    }

    vector<double> undelivered;
    for( ExtraLine &x : m.extras )
    {
      if( x.deliver_fixed )
      {
        ExtraLine held = x;
        held.area = x.fixed_area;
        held.area_sigma = x.fixed_sigma;
        x.delivered = true;
        peaks.push_back( background_peak( held, peak_scale * fwhm( x.energy ) * sk_fwhm_to_sigma ) );
        continue;
      }
      if( x.fixed )
        continue;
      const double sigma = peak_scale * fwhm( x.energy ) * sk_fwhm_to_sigma;
      bool beside = false;
      for( const PeakDef &pk : peaks )
        beside = beside || (std::fabs( pk.mean() - x.energy ) <= ((opt.roi_side_fwhm + 1.0) * fwhm( x.energy )));
      // Background lines beside a delivered ROI (their flanks shape its edge); other strong peaks the
      // requested sources do not explain (cascade sums, unlisted lines) are delivered unlabelled
      // LaBr3's own alpha contamination makes bumps above ~1.6 MeV: modelled, but not delivered as peaks
      const bool labr_alpha = (det_type == PeakFitUtils::CoarseResolutionType::LaBr) && !x.background
                              && (opt.labr_alpha_min_energy > 0.0) && (x.energy >= opt.labr_alpha_min_energy);
      x.delivered = x.background ? ((x.z >= opt.deliver_background_z) && beside)
                                 : ((x.z >= opt.deliver_nuisance_z) && !labr_alpha);
      if( x.delivered && x.background )
      {
        peaks.push_back( background_peak( x, sigma ) );
      }else if( x.delivered )
      {
        PeakDef peak( x.energy, sigma, x.area );
        peak.setAmplitudeUncert( x.area_sigma );
        peak.setUserLabel( "unidentified" );
        peaks.push_back( peak );
      }
      else if( x.z >= opt.present_z )
        undelivered.push_back( x.energy );
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "%s line %.2f keV: area %.1f +- %.1f, z %.2f%s", x.background ? "background" : "nuisance",
                x.energy, x.area, x.area_sigma, x.z, x.delivered ? " DELIVERED" : "" );
      trace.push_back( buffer );
    }

    // A peak centred below the first live channel (an escape under the turn-on) has no data to show it
    // or to fit an ROI around it
    {
      const size_t before = peaks.size();
      peaks.erase( std::remove_if( begin(peaks), end(peaks), [range_lo]( const PeakDef &pk ) -> bool {
        return pk.mean() < range_lo;
      } ), end(peaks) );
      if( peaks.size() != before )
        trace.push_back( std::to_string( before - peaks.size() ) + " peaks below the start of the range not delivered" );
    }

    // Delivered peaks closer than merge_delivered_fwhm are one peak in the data: combine them (area
    // summed, moments matched, the larger one's source - but with gross areas a source's over the
    // background's, since the background under a source peak is part of it)
    {
      std::sort( begin(peaks), end(peaks), []( const PeakDef &a, const PeakDef &b ){ return a.mean() < b.mean(); } );
      vector<PeakDef> merged;
      for( const PeakDef &pk : peaks )
      {
        if( !merged.empty() && ((pk.mean() - merged.back().mean()) < (opt.merge_delivered_fwhm * fwhm( pk.mean() ))) )
        {
          const PeakDef &a = merged.back();
          const bool a_bkg = (a.userLabel() == "background"), b_bkg = (pk.userLabel() == "background");
          const bool keep_b = ((opt.gross_fwhm > 0.0) && (a_bkg != b_bkg)) ? a_bkg
                              : (std::max( pk.amplitude(), 0.0 ) > std::max( a.amplitude(), 0.0 ));
          merged.back() = combine_peaks( a, pk, keep_b );
          continue;
        }
        merged.push_back( pk );
      }
      peaks = std::move( merged );
    }

    // Every delivered peak in the model's shape (the CZT tail)
    if( m.shape.type != PeakDef::SkewType::NoSkew )
    {
      for( PeakDef &pk : peaks )
      {
        pk.setSkewType( m.shape.type );
        for( size_t k = 0; k < m.shape.pars.size(); ++k )
          pk.set_coefficient( m.shape.pars[k], static_cast<PeakDef::CoefficientType>( PeakDef::SkewPar0 + k ) );
      }
    }

    // 9. Components, ROIs and their continua
    const vector<double> spline = GlobalFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count );
    const vector<double> physics = GlobalFit::component( p, sol, m.physics_first, m.physics_first + m.physics_count );
    vector<double> bg_template( m.ch.n, 0.0 ), lines_part( p.offset ), features_part( m.ch.n, 0.0 );
    if( m.bg_column < p.columns.size() )
    {
      bg_template = GlobalFit::component( p, sol, m.bg_column, m.bg_column + 1 );
    }else if( m.bg.valid && opt.background_fixed )
    {
      for( size_t i = 0; i < m.ch.n; ++i )
      {
        bg_template[i] = m.bg.continuum[i];
        lines_part[i] -= bg_template[i];
      }
    }
    for( const ExtraLine &x : m.extras )
    {
      if( x.fixed )
        continue;
      const vector<double> c = GlobalFit::component( p, sol, x.column, x.column + 1 );
      for( size_t i = 0; i < c.size(); ++i )
        lines_part[i] += c[i];
    }
    for( const Feature &f : m.features )
    {
      const vector<double> c = GlobalFit::component( p, sol, f.column, f.column + 1 );
      for( size_t i = 0; i < c.size(); ++i )
        features_part[i] += c[i];
    }
    vector<double> continuum( m.ch.n ), peak_part( m.ch.n );
    for( size_t i = 0; i < m.ch.n; ++i )
    {
      continuum[i] = spline[i] + physics[i] + bg_template[i];
      peak_part[i] = sol.model[i] - continuum[i];
    }

    // The External continuum: the model less what is delivered as peaks, taken from the model's own
    // columns (all of a feature's lines and escapes, not the single Gaussian it is delivered as), so no
    // peak-shape residue is left in it
    vector<double> external_continuum( sol.model );
    const auto subtract_column = [&]( const size_t col ) {
      const vector<double> c = GlobalFit::component( p, sol, col, col + 1 );
      for( size_t i = 0; i < c.size(); ++i )
        external_continuum[i] -= c[i];
    };
    for( const Feature &f : m.features )
    {
      if( f.delivered )
        subtract_column( f.column );
    }
    for( const ExtraLine &x : m.extras )
    {
      if( !x.fixed && x.delivered )
        subtract_column( x.column );
    }
    for( const ExtraLine &x : m.extras )
    {
      if( !x.deliver_fixed )
        continue;
      // as build_problem() put it in the offset: the background's area, through the turn-on
      GlobalFit::Column col = line_column( x.energy, m.ch, m.width_scale, "bkg", m.shape );
      apply_turn_on( col, m );
      for( size_t i = 0; i < col.values.size(); ++i )
        external_continuum[col.offset + i] -= x.fixed_area * col.values[i];
    }
    // ... or only its smooth parts (spline, physics terms, background template): a line it fits but does not
    // deliver then shows above the fitted total, not as a hump in the continuum under its neighbours
    if( opt.external_smooth )
      external_continuum = continuum;
    for( double &v : external_continuum )
      v = std::max( 0.0, v );

    const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;   // 90 % passed
    assemble_rois( peaks, m.ch, sol.model, external_continuum, undelivered, fg, turned_on, opt, trace );

    vector<double> delivered( m.ch.n, 0.0 );
    for( const PeakDef &pk : peaks )
    {
      const double reach = (pk.skewType() == PeakDef::SkewType::NoSkew) ? 0.0 : (sk_tail_reach_fwhm * pk.fwhm());
      const size_t lo = m.ch.index_of( pk.mean() - 6.0*pk.sigma() - reach ), hi = m.ch.index_of( pk.mean() + 6.0*pk.sigma() );
      vector<float> edges;
      for( size_t i = lo; i <= (hi + 1); ++i )
        edges.push_back( static_cast<float>( m.ch.edges[i] ) );
      vector<double> part( (hi - lo) + 1, 0.0 );
      pk.gauss_integral( &edges[0], &part[0], part.size() );
      for( size_t i = lo; i <= hi; ++i )
        delivered[i] += part[i - lo];
    }

    result.components["total"] = sol.model;
    result.components["continuum"] = continuum;
    result.components["spline"] = spline;
    result.components["physics"] = physics;
    result.components["bg_template"] = bg_template;
    result.components["lines"] = lines_part;
    result.components["features"] = features_part;
    result.components["delivered"] = delivered;
    for( const Feature &f : m.features )
    {
      if( !f.tied && (f.area > 0.0) )
        result.line_components.push_back( { f.mean, GlobalFit::component( p, sol, f.column, f.column + 1 ) } );
    }
    for( const ExtraLine &x : m.extras )
    {
      if( x.joined )
        continue;
      if( !x.fixed )
      {
        result.line_components.push_back( { x.energy, GlobalFit::component( p, sol, x.column, x.column + 1 ) } );
        continue;
      }
      // as build_problem() put it in the offset: the background's area, through the turn-on
      GlobalFit::Column col = line_column( x.energy, m.ch, m.width_scale, "bkg", m.shape );
      apply_turn_on( col, m );
      vector<double> counts( m.ch.n, 0.0 );
      for( size_t i = 0; i < col.values.size(); ++i )
        counts[col.offset + i] = x.fixed_area * col.values[i];
      result.line_components.push_back( { x.energy, counts } );
    }

    {
      char buffer[200];
      snprintf( buffer, sizeof(buffer), "final: deviance %.1f, chi2/channel %.3f, %zu physics terms, %zu peaks delivered",
                sol.deviance, sol.chi2 / m.ch.n, m.physics_energies.size(), peaks.size() );
      trace.push_back( buffer );
    }
    result.peaks = std::move( peaks );
    result.ok = true;
  }catch( std::exception &e )
  {
    result.ok = false;
    result.error = e.what();
    trace.push_back( string( "error: " ) + e.what() );
  }
  return result;
}//fit_impl(...)
}//namespace


Result fit( const shared_ptr<const SpecUtils::Measurement> &foreground,
            const shared_ptr<const SpecUtils::Measurement> &background,
            const vector<RelActCalcAuto::SrcVariant> &sources,
            const vector<shared_ptr<const PeakDef>> &auto_search_peaks,
            const PeakFitUtils::CoarseResolutionType det_type,
            const Options &opt )
{
  // A second pass, on the corrected resolution, only when the strong features say it is well off
  WidthCorrection measured;
  Result first = fit_impl( foreground, background, sources, auto_search_peaks, det_type, opt, nullptr, &measured );
  if( !first.ok || !opt.width_refine || measured.anchors.empty()
      || (measured.max_change() < std::log( opt.width_refine_min_change )) )
    return first;
  Result second = fit_impl( foreground, background, sources, auto_search_peaks, det_type, opt, &measured, nullptr );
  if( !second.ok )
    return first;
  first.trace.push_back( "---- refit on the corrected resolution ----" );
  second.trace.insert( begin(second.trace), begin(first.trace), end(first.trace) );
  return second;
}//fit(...)

}//namespace GlobalFitSpike
