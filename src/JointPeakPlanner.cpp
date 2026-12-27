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
#include <array>
#include <cmath>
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

#include <boost/math/distributions/students_t.hpp>

#include "Eigen/Dense"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/MassAttenuationTool.h"

#include "InterSpec/WarpedSplineFit.h"
#include "InterSpec/JointPeakPlanner.h"

using namespace std;

namespace
{
const double sk_fwhm_to_sigma = 1.0 / 2.354820045;
const double sk_electron_mass = 510.998950;
const double sk_tail_reach_fwhm = 6.0;   // a skewed column reaches this many FWHM below its line

// The tuning, as measured on the GADRAS-inject corpora (2026-11/12, "g61"); the comments say what each
//  threshold decides.  FWHM-relative values are in the resolution model's FWHM.
// Model
const double sk_smoothing_length = 1.0;      // continuum stiffness L (FWHM)
const int sk_penalty_order = 3;              // third differences: a sharper cut between broad and narrow features
const double sk_knot_spacing = 0.5;          // spline knots (FWHM)
const double sk_min_energy = 15.0;           // keV; the range starts at the first live channel above this
const double sk_min_relative_yield = 1.0E-6; // gammas weaker than this fraction of their source's strongest are dropped
const double sk_min_relative_yield_xray = 1.0E-7;   // ... x-rays far weaker (decay-data x-ray yields can be badly low)
const double sk_merge_fwhm = 0.75;           // a source's lines whose weighted centroids are this close share a feature,
const double sk_merge_bin_factor = 1.0;      // ... the FWHM combined in quadrature with this many channel widths
const double sk_cross_merge_fwhm = 0.3;      // features of different sources this close become one column
const double sk_free_min_relative_yield = 0.01;  // before the efficiency is known, lines this strong are free
const double sk_tie_max_predicted_z = 1.0;   // later, features predicted below this z share their source's column, ...
const double sk_promote_search_z = 3.0;      // ... unless a search peak this significant ...
const double sk_promote_fwhm = 0.5;          // ... is this close
const double sk_step_min_z = 8.0;            // a step under each feature this significant in pass 1, ...
const double sk_step_decay_fwhm = 3.0;       // ... decaying below the line over this many FWHM, ...
const double sk_step_min_room = 2.0;         // ... with this many (merge) widths above the turn-on's 90 % point ...
const double sk_step_max_energy = 300.0;     // ... up to this energy (above, a shield's scatter spreads far below the line)
const double sk_physics_min_energy = 250.0;  // Compton edges and backscatter for lines above this ...
const double sk_physics_min_z = 10.0;        // ... this significant
const double sk_background_line_z = 5.0;     // background (or foreground known-line) search peaks this strong get columns
const double sk_nuisance_min_z = 5.0;        // unexplained foreground search peaks this strong get columns
const size_t sk_min_width_search_peaks = 2;  // fewer search peaks (z >= 5) than this: the class resolution curve
const double sk_drf_width_tolerance = 1.35;   // a detector response whose curve the strong search peaks' median width ...
const size_t sk_drf_width_min_peaks = 3;      // ... (of this many, z >= sk_drf_width_min_z; fewer widen it) is this far off is not the detector's
const double sk_drf_fwhm_min_class_fraction = 0.25;  // a response's FWHM under this fraction of its detector class' is not a
                                                     //  width (a resolution polynomial falling to zero below its fit range)
const double sk_drf_width_min_z = 10.0;
// Presence
const int sk_null_irls = 8;                  // IRLS iterations of a presence test's refit (warm-started)
const double sk_union_fwhm = 1.5;            // free features this close are also tested together, ...
const double sk_union_member_min_z = 2.0;    // ... and one is delivered if the union is significant and it reaches this
const double sk_envelope_k = 3.0;            // a feature is delivered within k sigma of its relative-efficiency prediction,
const double sk_envelope_tau_gamma = 0.5;    // ... with this model scatter (in ln) for a gamma ...
const double sk_envelope_tau_xray = 3.0;     // ... and this for an x-ray (yields can be far off: effectively exempt)
const double sk_envelope_max_extrapolation = 0.35;  // ln(E) beyond the source's fitted gammas still judged
const double sk_envelope_keep_search_z = 10.0;  // an automated-search peak this strong (amplitude / its uncertainty), within ...
const double sk_envelope_keep_fwhm = 0.5;       // ... this many FWHM of a feature (and nearer it than any other), keeps it
const int sk_rel_eff_order = 2;              // ln(eff) polynomial order in ln(E)
const double sk_rel_eff_ln_band = 20.0;      // extrapolated ln(eff) stays this close to its range over the rows (an
                                             // overflow guard, not a physical bound: it binds only on runaway curves)
// Siblings: a feature sets a floor on its decay group's lines below it in energy (see the presence step)
const double sk_group_min_half_life = 10.0 * SandiaDecay::day;  // a chain member this long-lived (or a noble gas)
                                                                //  can be out of equilibrium: it heads its own group
const double sk_sibling_min_transmission = 1.0E-4;  // the thickest shield allowed passes this much of the feature's line
const double sk_sibling_slack = 3.0;                // ... and the floor is relaxed this much more (weak lines' yields)
const double sk_min_visible_fraction = 0.2;  // a feature the turn-on cuts is delivered while this much of it passes
const double sk_turnon_zone_fwhm = 1.0;      // NaI: within this many FWHM above the turn-on's 90 % point a feature is
const double sk_turnon_zone_min_z = 10.0;    // ... delivered only this plain
const double sk_evidence_other_fraction = 0.1;   // another source's line within 1 FWHM spoils a feature's claim to be
                                                 // its source's own if its relative yield is this fraction of the feature's
const double sk_evidence_prominent_yield = 0.1;  // only a source with an own line this strong (relative) is judged
// Widths and centroids
const double sk_width_refine_min_z = 30.0;   // features this strong measure their width; a resolution model off by
const double sk_width_refine_min_change = 1.05;  // ... this much somewhere is corrected and the fit rerun, ...
const double sk_width_refine_max_scale = 1.15;   // ... widening capped (deviance favours wide peaks)
// Calibration pre-pass (see calibration_prepass): a field scintillator's gain can be off by several percent.  The widths
//  and shares describe where the strong search peaks of well-calibrated spectra sit; the answer hardly depends on them.
const double sk_cal_min_energy = 30.0;       // keV; search peaks below are not anchors
const double sk_cal_anchor_min_z = 5.0;      // search peaks at least this significant are anchors
const double sk_cal_max_gain = 0.08;         // the gain error searched, +-
const double sk_cal_gain_step = 0.0005;
const double sk_cal_max_offset = 10.0;       // keV, the offset error searched, +-
const double sk_cal_offset_step = 0.25;
const double sk_cal_core_fwhm = 0.10;        // a peak sits within this many FWHM (sigma) of its line, or, ...
const double sk_cal_tail_fwhm = 0.25;        // ... blended, scattered or tailing, within this many, ...
const double sk_cal_tail_share = 0.3;        // ... this share of the time ...
const double sk_cal_nonlinearity = 0.003;    // ... with this much (fraction of the energy) left of a linear calibration ...
const double sk_cal_min_sigma = 0.5;         // ... and this many keV
const double sk_cal_visible_decades = 1.2;   // a line this many decades under its source's strongest is not expected as a peak
const double sk_cal_chance_share = 0.1;      // this share of the peaks is on no known line (Compton edges, scatter), or, ...
const double sk_cal_poor_list_share = 0.5;   // ... if the list lacks a source in the spectrum, this one, ...
const double sk_cal_poor_list_prob = 0.2;    // ... which has this probability
const double sk_cal_background_share = 0.25; // ... and this share of the others is background, ...
const double sk_cal_background_plainest = 3.0;  // ... whose K40 and Tl208 peaks are this likely, relative to its other plain ones, ...
const double sk_cal_background_minor = 0.1;  // ... and its lesser lines this
const double sk_cal_good_prob = 0.85;        // before looking: the calibration is good, to about ...
const double sk_cal_good_gain = 0.006;       // ... this gain and ...
const double sk_cal_good_offset = 1.0;       // ... offset (keV), with this probability; ...
const double sk_cal_drift_prob = 0.09;       // ... its gain alone has drifted (temperature, high voltage), with this one; ...
const double sk_cal_bad_gain = 0.04;         // ... else both are off, by about this gain ...
const double sk_cal_bad_offset = 4.0;        // ... and offset (keV)
const double sk_cal_harm_fwhm = 0.5;         // a line this many FWHM off its peak is lost
const double sk_cal_max_harm_ratio = 0.5;    // a correction must cut the expected harm to this fraction, ...
const double sk_cal_min_move_fwhm = 0.35;    // ... and move a matched line this far (less is sk_max_shift_fwhm's to take)
const double sk_cal_same_map_fwhm = 0.25;    // maps this close at every matched line are one correction
const double sk_cal_min_span_for_offset = 1.5;  // three matched lines spanning this energy ratio can fit an offset and a gain, ...
const double sk_cal_offset_confidence = 0.99;   // ... used if they call for the offset with this confidence (F test): it
                                                //  extrapolates to the lines below them
const double sk_shift_min_z = 20.0;          // features this strong may shift their centroid ...
const double sk_max_shift_fwhm = 0.3;        // ... by up to this much (scatter, calibration); the others take the
const double sk_shift_kernel_ln = 0.5;       // ... strong ones' shifts through a Gaussian kernel this wide in ln(E), ...
const double sk_shift_prior_weight = 5.0;    // ... shrunk toward no shift by this weight (an anchor weighs min(z, 50))
const double sk_calibration_search_min_z = 8.0;  // a search peak this significant on an isolated feature is an anchor too
// Delivery
const double sk_deliver_background_z = 5.0;  // background lines delivered (labelled "background") at this z
const double sk_deliver_nuisance_z = 5.0;    // unexplained peaks delivered (labelled "unidentified") at this z, ...
const double sk_labr_alpha_min_energy = 1600.0;  // ... except, for LaBr3, above this (its alpha-contamination bumps)
const double sk_sure_planned_z = 6.0;        // a planned peak more significant than this is there, whatever its ROI says ...
// ... (fit_planned_roi): how far, relative to it, a planned area may be off as a prior, for a requested source's peak ...
const double sk_planned_area_scatter = 0.15;
const double sk_planned_unrequested_scatter = 0.5;  // ... and another's; ...
const double sk_planned_mean_scatter = 0.1;  // ... its mean (FWHM); the relative errors of ...
const double sk_planned_peak_error = 0.03;   // ... a Gaussian peak's shape, and of ...
const double sk_planned_continuum_error = 0.01;  // ... a simple continuum's; and ...
const double sk_planned_equal_chi2 = 16.0;   // ... continua whose chi2 is this close to the chosen one's do as well
// ... Where the widths are known: how far (ratio) a ROI's own may be off, as they trade with the continuum's bend; and a
//     continuum lower than this times both its ends has given its counts to a peak
const double sk_planned_known_width = 1.25, sk_planned_continuum_dip = 0.5;
const double sk_merge_delivered_fwhm = 0.5;  // delivered peaks closer than this become one peak
const double sk_split_feature_fwhm = 0.5;    // a delivered feature's line groups this far apart become their own peaks ...
const double sk_split_min_share = 0.10;      // ... each this much of the area and alone above present_z
const double sk_gross_fwhm = 1.0;            // a fixed background line this close to a delivered source peak is part of it
const double sk_gross_min_z = 3.0;           // ... if the background shows it this plainly (or it is within
                                             //     sk_merge_delivered_fwhm, at any z)
const double sk_share_fwhm = 1.4;            // delivered peaks closer than this share an ROI, ...
const double sk_split_fwhm = 2.9;            // ... further than this are split; between, the valley decides
const double sk_roi_side_fwhm = 1.5;         // ROI extent beyond the outer peaks
const double sk_max_roi_span_fwhm = 6.0;     // outermost peaks of an ROI at most this far apart

/** Background lines a spike may label "background": the common field lines, the strongest NORM chain
 lines, LaBr3's own La138 lines (Ba K x-rays, also any Cs137's), lead's K x-rays, and the usual check sources (a compact copy of FitPeaksForNuclides'
 tables). */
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
  const SandiaDecay::Nuclide *group = nullptr;  // nuclide sources: the head of the decay group whose members
                                                //  emit it - lines of one group keep their ratios at any age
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


/** The peak shape a detector response gives fitted peaks (its PeakFitDetPrefs skew, every coefficient fixed);
 Gaussian if it leaves any skew coefficient to the fit. */
PeakShape detector_peak_shape( const DetectorPeakResponse &drf, vector<string> &trace )
{
  const shared_ptr<const PeakFitDetPrefs> prefs = drf.peakFitDetPrefs();
  PeakShape shape;
  if( !prefs || (prefs->m_peak_skew_type == PeakDef::SkewType::NoSkew) )
    return shape;
  shape.type = prefs->m_peak_skew_type;
  shape.pars.assign( PeakDef::num_skew_parameters( shape.type ), 0.0 );
  for( size_t k = 0; k < shape.pars.size(); ++k )
  {
    if( !prefs->m_lower_energy_skew[k].has_value() )
    {
      trace.push_back( "peak shape: the detector leaves skew parameter " + std::to_string( k ) + " to the fit; Gaussian" );
      return PeakShape();
    }
    shape.pars[k] = *prefs->m_lower_energy_skew[k];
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
  double v_lo = 0.0, v_hi = 0.0;              // the polynomial's range over the rows' ln(E) span

  double polynomial( const double x ) const
  {
    double v = 0.0, xp = 1.0;
    for( size_t k = 1; k < c.size(); ++k )
    {
      xp *= x;
      v += c[k] * xp;
    }
    return v;
  }

  /** Extrapolated, the curve stays within sk_rel_eff_ln_band of its range over its rows: a polynomial fitted to a
   few bunched features (Mo99's 740-970 keV) and extrapolated to the source's x-rays overflowed the line weights. */
  double ln_eff( const double energy ) const
  {
    const double v = polynomial( std::log( std::max( energy, 1.0 ) ) );
    return std::min( std::max( v, v_lo - sk_rel_eff_ln_band ), v_hi + sk_rel_eff_ln_band );
  }
};


/** The head of a chain member's decay group: the member itself if it is the source, lives at least
 sk_group_min_half_life, or is a noble gas (it can leave the source); else its parents' head, when its parents in
 the chain all have the same one. */
const SandiaDecay::Nuclide *group_head( const SandiaDecay::Nuclide *member, const SandiaDecay::Nuclide *source,
                                        const set<const SandiaDecay::Nuclide *> &chain )
{
  const int z = member->atomicNumber;
  const bool noble = (z == 2) || (z == 10) || (z == 18) || (z == 36) || (z == 54) || (z == 86);
  if( (member == source) || (member->halfLife >= sk_group_min_half_life) || noble )
    return member;
  const SandiaDecay::Nuclide *head = nullptr;
  for( const SandiaDecay::Transition *t : member->decaysFromParents )
  {
    if( !t || !t->parent || (t->parent == member) || !(t->branchRatio > 0.0) || !chain.count( t->parent ) )
      continue;
    const SandiaDecay::Nuclide * const h = group_head( t->parent, source, chain );
    if( head && (h != head) )
      return member;
    head = h;
  }
  return head ? head : member;
}//group_head(...)


vector<SourceLine> make_source_lines( const vector<RelActCalcAuto::SrcVariant> &sources,
                                      const PeakFitUtils::CoarseResolutionType det_type,
                                      const double lo, const double hi, const WarpedSplineFit::FwhmFcn &fwhm,
                                      vector<string> &trace )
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
    map<double,pair<double,const SandiaDecay::Nuclide *>> group_at;   // energy -> (rate, group) of its main emitter
    if( const SandiaDecay::Nuclide * const nuc = RelActCalcAuto::nuclide( src ) )
    {
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nuc, 1.0, PeakDef::defaultDecayTime( nuc ) );
      photons = mix.photons( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy );
      // Each chain member's own photons (a mixture of it alone, at time zero), credited to its decay group
      const vector<const SandiaDecay::Nuclide *> descendants = nuc->descendants();
      const set<const SandiaDecay::Nuclide *> chain( begin(descendants), end(descendants) );
      for( const SandiaDecay::NuclideActivityPair &na : mix.activity( 0.0 ) )
      {
        if( !na.nuclide || !(na.activity > 0.0) )
          continue;
        SandiaDecay::NuclideMixture own;
        own.addNuclideByActivity( na.nuclide, na.activity );
        const SandiaDecay::Nuclide * const head = group_head( na.nuclide, nuc, chain );
        for( const SandiaDecay::EnergyRatePair &p : own.photons( 0.0, SandiaDecay::NuclideMixture::OrderByEnergy ) )
        {
          pair<double,const SandiaDecay::Nuclide *> &g = group_at[p.energy];
          if( p.numPerSecond > g.first )
            g = { p.numPerSecond, head };
        }
      }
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
      if( xray ? ((p.numPerSecond / max_yield) < sk_min_relative_yield_xray) : (rel < sk_min_relative_yield) )
        continue;
      if( (p.energy >= keep_lo) && (p.energy <= keep_hi) )
      {
        SourceLine l;
        l.source = s;
        l.energy = l.eff_energy = p.energy;
        l.yield = p.numPerSecond;
        l.xray = xray;
        l.rel_yield = rel;
        const map<double,pair<double,const SandiaDecay::Nuclide *>>::const_iterator g = group_at.lower_bound( p.energy - 1.0E-3 );
        if( (g != end(group_at)) && (std::fabs( g->first - p.energy ) <= 1.0E-3) )
          l.group = g->second.second;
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


}//namespace


namespace JointPeakPlanner
{
bool drf_resolution_fits( const shared_ptr<const DetectorPeakResponse> &drf,
                          const vector<shared_ptr<const PeakDef>> &auto_search_peaks, double &ratio, size_t &num_peaks )
{
  ratio = 1.0;
  num_peaks = 0;
  if( !drf || !drf->hasResolutionInfo() )
    return false;
  vector<double> ln_ratios;
  for( const shared_ptr<const PeakDef> &p : auto_search_peaks )
  {
    if( !p || !p->gausPeak() || (p->amplitudeUncert() <= 0.0) || (p->mean() < sk_min_energy)
        || ((p->amplitude() / p->amplitudeUncert()) < sk_drf_width_min_z) )
      continue;
    const double f = drf->peakResolutionFWHM( static_cast<float>( p->mean() ) );
    if( (f > 0.0) && (p->fwhm() > 0.0) )
      ln_ratios.push_back( std::log( p->fwhm() / f ) );
  }
  num_peaks = ln_ratios.size();
  if( ln_ratios.empty() )
    return true;
  std::sort( begin(ln_ratios), end(ln_ratios) );
  const size_t n = ln_ratios.size();
  const double median = (n % 2) ? ln_ratios[n/2] : 0.5*(ln_ratios[n/2 - 1] + ln_ratios[n/2]);
  ratio = std::exp( median );
  // The tolerance widens as fewer peaks measure the width (a median of n scatters about as 1/sqrt(n))
  const double tolerance = std::log( sk_drf_width_tolerance ) * std::sqrt( double(sk_drf_width_min_peaks) / n );
  return (n >= sk_drf_width_min_peaks) ? (std::fabs( median ) <= std::log( sk_drf_width_tolerance ))
                                       : (std::fabs( median ) <= tolerance);
}//drf_resolution_fits(...)


double drf_fwhm( const DetectorPeakResponse &drf, const PeakFitUtils::CoarseResolutionType det_type, const double energy )
{
  const double f = drf.peakResolutionFWHM( static_cast<float>( energy ) );
  const double class_fwhm = FitPeaksForNuclides::detail::class_shape_fwhm( det_type, energy );
  if( std::isfinite( f ) && (!(class_fwhm > 0.0) || (f >= sk_drf_fwhm_min_class_fraction * class_fwhm)) )
    return f;
  return class_fwhm;
}//drf_fwhm(...)
}//namespace JointPeakPlanner


namespace
{
using JointPeakPlanner::drf_fwhm;
using JointPeakPlanner::drf_resolution_fits;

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
                               const WarpedSplineFit::FwhmFcn &fwhm, const double merge_fwhm, const double cross_merge_fwhm )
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
    if( (lines[i].source != src) || lines[i].iodine_escape )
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

  // Features of different sources that coincide (a progeny both requested sources share, a common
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
                            const vector<double> &source_scale, const WarpedSplineFit::FwhmFcn &fwhm, const double scale )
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
WarpedSplineFit::Column step_column( const Feature &f, const WarpedSplineFit::Channels &ch, const double decay_fwhm )
{
  WarpedSplineFit::Column col;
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


/** WarpedSplineFit::gaussian_column() in `shape`: a skewed distribution is integrated over the channels from
 sk_tail_reach_fwhm below each line to 6 sigma above it, or over all but 1E-4 of it if that reaches further. */
WarpedSplineFit::Column shaped_column( const WarpedSplineFit::Channels &ch, const vector<WarpedSplineFit::Line> &lines, const PeakShape &shape,
                                 const string &label )
{
  if( (shape.type == PeakDef::SkewType::NoSkew) || (ch.n == 0) )
    return WarpedSplineFit::gaussian_column( ch, lines, label );
  double lo_e = std::numeric_limits<double>::infinity(), hi_e = -lo_e;
  for( const WarpedSplineFit::Line &l : lines )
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
  WarpedSplineFit::Column col;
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
  for( const WarpedSplineFit::Line &l : lines )
  {
    if( (l.sigma > 0.0) && (l.weight != 0.0) )
      PeakDists::photopeak_function_integral<double>( l.energy, l.sigma, l.weight, shape.type, shape.pars.data(),
                                                      col.values.size(), edges.data(), col.values.data() );
  }
  return col;
}//shaped_column(...)


WarpedSplineFit::Column feature_column( const Feature &f, const vector<SourceLine> &lines, const WarpedSplineFit::Channels &ch,
                                  const double scale, const PeakShape &shape = PeakShape() )
{
  vector<WarpedSplineFit::Line> gl;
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


WarpedSplineFit::Column line_column( const double energy, const WarpedSplineFit::Channels &ch, const double scale, const string &prefix,
                               const PeakShape &shape = PeakShape() )
{
  WarpedSplineFit::Line l;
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
  const double x_lo = std::min_element( begin(rows), end(rows), []( const Row &a, const Row &b ){ return a.x < b.x; } )->x;
  const double x_hi = std::max_element( begin(rows), end(rows), []( const Row &a, const Row &b ){ return a.x < b.x; } )->x;
  eff.v_lo = eff.v_hi = eff.polynomial( x_lo );
  for( int i = 1; i <= 32; ++i )
  {
    const double v = eff.polynomial( x_lo + (x_hi - x_lo) * i / 32.0 );
    eff.v_lo = std::min( eff.v_lo, v );
    eff.v_hi = std::max( eff.v_hi, v );
  }
  eff.num_rows = rows.size();
  eff.valid = true;
  return eff;
}//fit_rel_eff(...)


/** The feature's area the efficiency predicts, or -1 if it cannot (a line of a source without an efficiency). */
double predict_area( const Feature &f, const vector<SourceLine> &lines, const RelEff &eff )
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
      return -1.0;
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

BackgroundModel fit_background( const shared_ptr<const SpecUtils::Measurement> &input_bg, const SpecUtils::Measurement &fg,
                                const WarpedSplineFit::Channels &ch, const PeakFitUtils::CoarseResolutionType det_type,
                                vector<string> &trace )
{
  BackgroundModel answer;
  const shared_ptr<const SpecUtils::EnergyCalibration> fg_cal = fg.energy_calibration();
  if( !input_bg || !input_bg->gamma_counts() || !(input_bg->live_time() > 0.0f) || !fg_cal || !fg_cal->valid()
      || !input_bg->energy_calibration() || !input_bg->energy_calibration()->valid() )
    return answer;

  // On the foreground's channels: a background on another calibration (another detector or day, or a
  //  foreground the calibration pre-pass corrected) is rebinned by energy
  shared_ptr<const SpecUtils::Measurement> bg = input_bg;
  if( *input_bg->energy_calibration() != *fg_cal )
  {
    try
    {
      const shared_ptr<SpecUtils::Measurement> rebinned = make_shared<SpecUtils::Measurement>( *input_bg );
      rebinned->rebin( fg_cal );
      bg = rebinned;
      trace.push_back( "background: rebinned onto the foreground's energy calibration" );
    }catch( std::exception &e )
    {
      trace.push_back( string( "background: not used, could not rebin it onto the foreground's calibration: " ) + e.what() );
      return answer;
    }
  }//if( the background is on another calibration )
  if( !bg->gamma_counts() || (bg->num_gamma_channels() != fg.num_gamma_channels()) )
    return answer;
  const double ratio = fg.live_time() / bg->live_time();

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
  const vector<shared_ptr<const PeakDef>> bg_peaks
                   = ExperimentalAutomatedPeakSearch::search_for_peaks( bg, nullptr, nullptr, true, prefs );

  WarpedSplineFit::Problem p;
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
  const vector<WarpedSplineFit::Column> spline = WarpedSplineFit::spline_columns( ch, sk_knot_spacing );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = sk_knot_spacing;
  p.smoothing_length = 0.5;
  p.penalty_order = 2;
  const WarpedSplineFit::Solution sol = WarpedSplineFit::solve( p );
  if( !sol.ok )
    return answer;

  answer.continuum = WarpedSplineFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count );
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
    num_significant += ((l.sigma > 0.0) && ((l.area / l.sigma) >= sk_background_line_z)) ? 1 : 0;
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
  WarpedSplineFit::Channels ch;
  vector<double> data;
  vector<SourceLine> lines;
  vector<Feature> features;
  vector<ExtraLine> extras;
  vector<double> physics_energies;   // strong lines given edge and backscatter terms
  BackgroundModel bg;
  vector<double> source_scale;
  vector<bool> source_present;       // false: the source showed no line of its own (see Options::source_evidence)
  RelEff eff;
  PeakShape shape;
  double turnon_e0 = 0.0;            // detector turn-on: model times Phi((E - e0)/w); w <= 0 = none
  double turnon_w = 0.0;
  // column bookkeeping of the last build
  size_t physics_first = 0, physics_count = 0;
};


double turn_on_at( const Model &m, const double energy )
{
  if( !(m.turnon_w > 0.0) )
    return 1.0;
  return 0.5 * std::erfc( -(energy - m.turnon_e0) / (m.turnon_w * std::sqrt( 2.0 )) );
}

/** Multiplies a column by the turn-on (a no-op without one). */
void apply_turn_on( WarpedSplineFit::Column &col, const Model &m )
{
  if( !(m.turnon_w > 0.0) )
    return;
  for( size_t i = 0; i < col.values.size(); ++i )
    col.values[i] *= turn_on_at( m, m.ch.center[col.offset + i] );
}


WarpedSplineFit::Problem build_problem( Model &m )
{
  WarpedSplineFit::Problem p;
  p.ch = m.ch;
  p.data = m.data;
  update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, m.ch.fwhm, 1.0 );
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
    p.columns.push_back( feature_column( f, m.lines, m.ch, 1.0, m.shape ) );
  }
  // The weak features of a source share one column, in the proportions its efficiency predicts
  for( const pair<const size_t,vector<size_t>> &tied : tied_by_source )
  {
    WarpedSplineFit::Column shared;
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
      const WarpedSplineFit::Column col = feature_column( f, m.lines, m.ch, 1.0, m.shape );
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
    const WarpedSplineFit::Column col = line_column( x.energy, m.ch, 1.0, x.background ? "bkg" : "nuis", m.shape );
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
    p.columns.push_back( WarpedSplineFit::compton_edge_column( m.ch, e, "edge" ) );
    p.columns.push_back( WarpedSplineFit::backscatter_column( m.ch, e, "bs" ) );
  }
  for( const Feature &f : m.features )
  {
    if( f.step )
      p.columns.push_back( step_column( f, m.ch, sk_step_decay_fwhm ) );
  }
  m.physics_count = p.columns.size() - m.physics_first;
  p.spline_first = p.columns.size();
  const vector<WarpedSplineFit::Column> spline = WarpedSplineFit::spline_columns( m.ch, sk_knot_spacing );
  p.columns.insert( end(p.columns), begin(spline), end(spline) );
  p.spline_count = spline.size();
  p.knot_spacing = sk_knot_spacing;
  p.smoothing_length = sk_smoothing_length;
  p.penalty_order = sk_penalty_order;
  // The turn-on multiplies every modelled shape, but not the background template: a measured
  // spectrum already carries the detector's turn-on.
  if( m.turnon_w > 0.0 )
  {
    for( size_t c = 0; c < p.columns.size(); ++c )
    {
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
  if( m.bg.valid )
  {
    // held at the live-time scale: a source cannot remove background
    for( size_t i = 0; i < m.ch.n; ++i )
    {
      p.offset[i] += m.bg.continuum[i];
      p.extra_variance[i] += m.bg.variance[i];
    }
  }
  return p;
}//build_problem(...)


/** Area, uncertainty and deviance z of every feature and free extra line. */
void assess( Model &m, const WarpedSplineFit::Problem &p, const WarpedSplineFit::Solution &sol, const double union_fwhm,
             const double present_z, const int opt_null_irls, const int threads )
{
  // Refitting without the columns (likelihood ratio) is the costly step: the refits are independent, so
  // they run `threads` at a time, with results identical to running them in turn
  const auto lr_z = [&]( const vector<vector<size_t>> &excluded, const int irls ) -> vector<double> {
    vector<double> answer( excluded.size(), std::numeric_limits<double>::quiet_NaN() );   // NaN: refit failed
    const auto one = [&]( const size_t k ) {
      const WarpedSplineFit::Solution null_sol = WarpedSplineFit::solve( p, irls, &sol, excluded[k], false );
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
vector<Feature> split_feature( const Feature &f, const vector<SourceLine> &lines, const WarpedSplineFit::FwhmFcn &fwhm,
                               const double split_fwhm, const double min_share, const double min_z )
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
      const double sg = fwhm( e ) * sk_fwhm_to_sigma;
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


/** Groups delivered peaks into ROIs that share one External continuum: the global model less the delivered
 peaks (`external_continuum`). */
void assemble_rois( vector<PeakDef> &peaks, const WarpedSplineFit::Channels &ch,
                    const vector<double> &external_continuum,
                    const vector<double> &undelivered_energies, const SpecUtils::Measurement &foreground,
                    const double min_lower_energy, vector<string> &trace )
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
    bool together = (sep < sk_share_fwhm);
    if( !together && (sep <= sk_split_fwhm) )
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
    if( (grp.size() < 2) || (span <= sk_max_roi_span_fwhm * mean_fwhm) )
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

  // Extents, keeping clear of undelivered strong lines and of each other
  vector<pair<double,double>> extents( groups.size(), { 0.0, 0.0 } );
  {
    for( size_t g = 0; g < groups.size(); ++g )
    {
      const PeakDef &first = peaks[groups[g].front()], &last = peaks[groups[g].back()];
      double lo = first.mean() - sk_roi_side_fwhm * first.fwhm();
      double hi = last.mean() + sk_roi_side_fwhm * last.fwhm();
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
  }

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
  }
}//assemble_rois(...)


/** The non-null `peaks` in order of mean.  The planner keeps the first of near-coincident features, so what it
 decides must not depend on how the caller gathered the peaks (e.g., in continuum-address order, which differs
 from process to process). */
vector<shared_ptr<const PeakDef>> by_mean( const vector<shared_ptr<const PeakDef>> &peaks )
{
  vector<shared_ptr<const PeakDef>> answer;
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    if( p )
      answer.push_back( p );
  }
  std::stable_sort( begin(answer), end(answer), []( const shared_ptr<const PeakDef> &a, const shared_ptr<const PeakDef> &b ){
    if( a->mean() != b->mean() )
      return a->mean() < b->mean();
    return a->amplitude() < b->amplitude();
  } );
  return answer;
}//by_mean(...)

}//namespace


namespace JointPeakPlanner
{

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
                 const shared_ptr<const DetectorPeakResponse> &drf,
                 const Options &opt, const WidthCorrection *correction, WidthCorrection *measured )
{
  const auto check_cancel = [&opt](){
    if( opt.cancel_flag && opt.cancel_flag->load() )
      throw runtime_error( "cancelled" );
  };
  Result result;
  vector<string> &trace = result.trace;
  try
  {
    if( !foreground || !foreground->gamma_counts() || !foreground->channel_energies() )
      throw runtime_error( "no foreground spectrum" );
    const SpecUtils::Measurement &fg = *foreground;

    // 1. Range: the spectroscopic extent, no lower than min_energy
    size_t lo_ch = 0, hi_ch = fg.num_gamma_channels() - 1;
    if( !PeakFitUtils::find_spectroscopic_extent( foreground, lo_ch, hi_ch ) )
    {
      lo_ch = 0;
      hi_ch = fg.num_gamma_channels() - 1;
    }
    const size_t extent_lo_ch = lo_ch;
    {
      // The turn-on is modelled, so the range starts at the first live channel above min_energy
      lo_ch = fg.find_gamma_channel( static_cast<float>(sk_min_energy) );
      const vector<float> &counts = *fg.gamma_counts();
      while( ((lo_ch + 1) < hi_ch) && !(counts[lo_ch] > 0.0f) )
        lo_ch += 1;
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
    for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
    {
      if( pk )
        width_peaks.push_back( pk );
    }
    size_t num_width_peaks = 0;
    for( const shared_ptr<const PeakDef> &pk : width_peaks )
    {
      if( pk && pk->gausPeak() && (pk->amplitudeUncert() > 0.0) && ((pk->amplitude() / pk->amplitudeUncert()) >= 5.0)
          && (pk->mean() >= sk_min_energy) )
        num_width_peaks += 1;
    }
    // The detector's own resolution curve, when it has one, is the model as it is: search peaks over scatter
    //  humps can scale a curve 2x on a weak spectrum (strong features still correct it, see the width refinement)
    double drf_ratio = 1.0;
    size_t drf_num_peaks = 0;
    const bool use_drf = drf_resolution_fits( drf, auto_search_peaks, drf_ratio, drf_num_peaks );
    if( drf && drf->hasResolutionInfo() )
    {
      char buffer[192];
      snprintf( buffer, sizeof(buffer), "width model: the detector's resolution curve%s (%zu search peaks, median x%.2f"
                " its width)", use_drf ? "" : " is not this detector's; not used", drf_num_peaks, drf_ratio );
      trace.push_back( buffer );
    }
    const std::function<double(double)> shape_prior = [det_type, drf, use_drf]( const double e ) -> double {
      if( use_drf )
        return drf_fwhm( *drf, det_type, e );
      return FitPeaksForNuclides::detail::class_shape_fwhm( det_type, e );
    };

    try
    {
      if( use_drf )
        throw runtime_error( "the detector's" );
      if( num_width_peaks < sk_min_width_search_peaks )
        throw runtime_error( std::to_string( num_width_peaks ) + " search peaks with z >= 5" );
      FitPeaksForNuclides::detail::fit_fwhm_function_robust( width_peaks, foreground, det_type, sk_min_energy,
                                                             nullptr, form, fwhm_coefs, fwhm_uncerts, fwhm_lo, fwhm_hi, note );
    }catch( std::exception &e )
    {
      fwhm_coefs.clear();   // the prior curve as it is (see the lambda below)
      note = string( use_drf ? "fwhm model: detector curve (" : "fwhm model: class prior (" ) + e.what() + ")";
    }
    trace.push_back( note );
    const WarpedSplineFit::FwhmFcn base_fwhm = [form, fwhm_coefs, fwhm_lo, fwhm_hi, shape_prior]( const double e ) -> double {
      const double f = FitPeaksForNuclides::detail::model_fwhm_at( e, form, fwhm_coefs, fwhm_lo, fwhm_hi );
      return (f > 0.0) ? f : shape_prior( e );
    };
    const WidthCorrection width_correction = correction ? *correction : WidthCorrection();
    const WarpedSplineFit::FwhmFcn fwhm = correction
                       ? WarpedSplineFit::FwhmFcn( [base_fwhm, width_correction]( const double e ) -> double {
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
    // A response whose resolution is not this detector's is another detector's: its peak shape is not this one's
    if( drf && (use_drf || !drf->hasResolutionInfo()) )
    {
      m.shape = detector_peak_shape( *drf, trace );
      char buffer[200];
      snprintf( buffer, sizeof(buffer), "peak shape from the detector: %s", PeakDef::to_string( m.shape.type ) );
      string pars = buffer;
      for( const double v : m.shape.pars )
        pars += " " + SpecUtils::printCompact( v, 4 );
      trace.push_back( pars );
    }
    m.ch = WarpedSplineFit::make_channels( fg, lo_ch, hi_ch, fwhm );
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
    m.lines = make_source_lines( sources, det_type, range_lo, range_hi, fwhm, trace );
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
    const WarpedSplineFit::FwhmFcn merge_width = [&]( const double e ) -> double {
      const double f = fwhm( e );
      const size_t i = m.ch.index_of( e );
      const double bin = (i < m.ch.n) ? (m.ch.edges[i+1] - m.ch.edges[i]) : 0.0;
      return std::sqrt( f*f + std::pow( sk_merge_bin_factor * bin, 2.0 ) );
    };
    m.features = make_features( m.lines, m.source_scale, merge_width, sk_merge_fwhm, sk_cross_merge_fwhm );
    update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, fwhm, 1.0 );
    // A search peak on a feature is data evidence the efficiency cannot overrule (a shield can make a
    // source's weak high-energy lines its plainest ones)
    const auto search_evidence = [&]( const Feature &f ) -> bool {
      for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
      {
        if( !pk || !pk->gausPeak() || !(pk->amplitudeUncert() > 0.0) )
          continue;
        if( ((pk->amplitude() / pk->amplitudeUncert()) >= sk_promote_search_z)
            && (std::fabs( pk->mean() - f.mean ) <= (sk_promote_fwhm * fwhm( f.mean ))) )
          return true;
      }
      return false;
    };

    // Initial tiers by relative yield: a source's weak lines share its column until the efficiency says
    // which of them the data can show
    for( Feature &f : m.features )
    {
      double rel = 0.0, weight = 0.0;
      for( const size_t li : f.lines )
      {
        rel = std::max( rel, m.lines[li].rel_yield );
        weight += line_weight( m.lines[li], m.eff, m.source_scale );
      }
      f.tied = (rel < sk_free_min_relative_yield) && !search_evidence( f );
      f.tie_weight = weight;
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
    if( background )
      m.bg = fit_background( background, fg, m.ch, det_type, trace );
    if( m.bg.valid )
    {
      // Every background line stays in the model: free where the background plainly shows it and nothing
      // else claims it (so it can be delivered), else held at the background's own area
      for( const BackgroundLine &l : m.bg.lines )
      {
        const bool significant = (l.sigma > 0.0) && ((l.area / l.sigma) >= sk_background_line_z);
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
        // x-rays, not just the NORM lines) is its own column - unless a source feature is within half a FWHM:
        // without a background spectrum nothing tells them apart, so the source takes the peak (user,
        // 2026-11-08: U232 gets the Th-chain lines in uranium)
        const double z = pk->amplitude() / pk->amplitudeUncert();
        if( (z < sk_background_line_z) || near_extra( pk->mean(), 0.5 ) || near_feature( pk->mean(), 0.5 ) )
          continue;
        if( !known_background_line( pk->mean(), 0.5*fwhm( pk->mean() ) ) )
          continue;
        ExtraLine x;
        x.energy = pk->mean();
        x.background = true;
        m.extras.push_back( x );
      }
    }

    // A LaBr3 crystal's own La138 is always there: without a background spectrum its lines are columns
    // whatever the search found or the sources emit (a Pu239 38.7 keV line must not take its Ba K-beta)
    if( !m.bg.valid && (det_type == PeakFitUtils::CoarseResolutionType::LaBr) )
    {
      for( const double e : { 32.19, 37.26, 788.74, 1435.80, 1468.0 } )
      {
        if( (e < range_lo) || (e > range_hi) )
          continue;
        // A source line takes the Ba K x-rays it sits on (they cannot be told apart).  The 789 and 1436/1468 keV
        // lines ride on beta-gamma and x-ray summing shapes no source peak stands in for (uranium's trace U232
        // and U238 lines split the 789 keV hump into four or five peaks), so only a requested La138 takes those
        bool credited = false;
        for( const Feature &f : m.features )
        {
          const bool la138 = (RelActCalcAuto::to_name( sources[m.lines[f.dominant_line].source] ) == "La138");
          credited = credited || ((std::fabs( f.mean - e ) <= 0.5*fwhm( e )) && ((e < 40.0) || la138));
        }
        if( credited )
          continue;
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
      if( (z < sk_nuisance_min_z) || (ratio < 0.6) || (ratio > 1.4) || near_feature( e, 1.0 ) || near_extra( e, 1.0 ) )
        continue;
      ExtraLine x;
      x.energy = e;
      x.background = (known_background_line( e, 0.5*fwhm( e ) ) != nullptr);
      m.extras.push_back( x );
    }
    trace.push_back( std::to_string( m.lines.size() ) + " source lines in " + std::to_string( m.features.size() )
                     + " features; " + std::to_string( m.extras.size() ) + " background/nuisance lines" );

    // 5. Pass 1: free features, then the relative efficiency they imply
    WarpedSplineFit::Problem p = build_problem( m );
    check_cancel();
    WarpedSplineFit::Solution sol = WarpedSplineFit::solve( p );
    if( !sol.ok )
      throw runtime_error( "pass 1 solve failed: " + sol.error );

    // The turn-on, by deviance over a grid: a discriminator sits at the first live channels and its
    // smear is electronic noise, narrower than a peak (a wide or late edge trades with the low-energy
    // peaks and inflates them by 1/T); "none" competes too
    {
      const double extent_lo = fg.gamma_channel_lower( extent_lo_ch );
      double best_dev = sol.objective, best_e0 = 0.0, best_w = 0.0;
      const double e_start = range_lo - 0.5*fwhm( range_lo );
      const double e_stop = range_lo + 1.5*fwhm( range_lo );
      const double min_step = 0.05*(e_stop - e_start) + 1.0E-6;   // so a width model at zero still ends the scan
      for( double e0 = e_start; e0 <= e_stop; e0 += std::max( 0.25*fwhm( e0 ), min_step ) )
      {
        for( const double wf : { 0.15, 0.3, 0.5 } )
        {
          m.turnon_e0 = e0;
          m.turnon_w = wf * fwhm( e0 );
          const WarpedSplineFit::Problem trial = build_problem( m );
          check_cancel();
          const WarpedSplineFit::Solution ts = WarpedSplineFit::solve( trial, 8, &sol, {}, false );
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
      result.turn_on_energy = (best_w > 0.0) ? best_e0 : 0.0;
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "turn-on: E0 %.1f keV, w %.1f keV (spectroscopic extent %.1f keV)",
                best_e0, best_w, extent_lo );
      trace.push_back( buffer );
      p = build_problem( m );
      check_cancel();
      sol = WarpedSplineFit::solve( p );
    }
    assess( m, p, sol, sk_union_fwhm, opt.present_z, sk_null_irls, opt.assess_threads );

    // Steps under the strong features before their centroids are searched: without one, a peak moves
    // toward its scatter shoulder to take it (Tc99m's 140.5 keV in a phantom fit 2 keV low and 12 % high)
    // (every detector type; CZT was measured with the detector response's skewed peak shape)
    // A step needs spectrum below its line to be told from the peak: one at the turn-on is the peak again
    // (Pu239's 15.9 keV feature and its step were one column on SAM)
    const auto wants_step = [&]( const Feature &f ) -> bool {
      const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;
      return !f.tied && (f.z >= sk_step_min_z) && (f.mean <= sk_step_max_energy)
             && (f.mean >= (turned_on + sk_step_min_room * merge_width( f.mean )));
    };
    {
      size_t num_steps = 0;
      for( Feature &f : m.features )
      {
        f.step = wants_step( f );
        num_steps += f.step ? 1 : 0;
      }
      if( num_steps )
      {
        p = build_problem( m );
        check_cancel();
        sol = WarpedSplineFit::solve( p, 8, &sol );
        if( !sol.ok )
          throw runtime_error( "solve with steps failed: " + sol.error );
        assess( m, p, sol, sk_union_fwhm, opt.present_z, sk_null_irls, opt.assess_threads );
      }
    }

    // Centroid shifts of the strong features (scatter in the source or shield moves low-energy peaks;
    // calibration offsets move all of them): one golden-section search per feature, strongest first
    {
      vector<size_t> order;
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        if( opt.fit_centroid_shifts && (m.features[fi].z >= sk_shift_min_z) )
          order.push_back( fi );
      }
      std::sort( begin(order), end(order), [&m]( size_t a, size_t b ){ return m.features[a].z > m.features[b].z; } );
      for( const size_t fi : order )
      {
        Feature &f = m.features[fi];
        const double limit = sk_max_shift_fwhm * fwhm( f.mean );
        const auto deviance_at = [&]( const double shift ) -> double {
          f.shift = shift;
          WarpedSplineFit::Column col = feature_column( f, m.lines, m.ch, 1.0, m.shape );
          apply_turn_on( col, m );
          p.columns[f.column] = col;
          check_cancel();
          const WarpedSplineFit::Solution ts = WarpedSplineFit::solve( p, 8, &sol, {}, false );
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
        WarpedSplineFit::Column col = feature_column( f, m.lines, m.ch, 1.0, m.shape );
        apply_turn_on( col, m );
        p.columns[f.column] = col;
        check_cancel();
        sol = WarpedSplineFit::solve( p, 8, &sol );
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "shift of feature %.2f keV: %+.2f keV", f.mean, f.shift );
        trace.push_back( buffer );
      }

      // Calibration: a gain or non-linearity error moves every line, not just the strong ones (NGH's lines
      // above 1 MeV sit ~0.17 FWHM high), so the strong features' shifts, in FWHM and smoothed over ln(E),
      // carry over to the rest; with no strong feature near, the prior weight keeps a line where it is.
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
          if( x.fixed || !x.background || (x.z < sk_shift_min_z) )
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
          if( z < sk_calibration_search_min_z )
            continue;
          const Feature *match = nullptr;
          bool isolated = true;
          for( const Feature &f : m.features )
          {
            const double d = std::fabs( f.mean - pk->mean() ) / fwhm( f.mean );
            if( (d <= 0.4) && !f.tied && (f.z < sk_shift_min_z) && (match == nullptr) )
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
        size_t num_moved = 0;
        for( Feature &f : m.features )
        {
          if( f.z >= sk_shift_min_z )
            continue;
          // (not capped: every anchor is within half a FWHM of its line, and the kernel only averages them)
          const double x = std::log( f.mean );
          double sw = sk_shift_prior_weight, sws = 0.0;
          for( const Anchor &a : anchors )
          {
            const double k = a.w * std::exp( -0.5 * std::pow( (x - a.x) / sk_shift_kernel_ln, 2.0 ) );
            sw += k;
            sws += k * a.s;
          }
          f.shift = (sws / sw) * fwhm( f.mean );
          num_moved += (std::fabs( f.shift ) > 0.02 * fwhm( f.mean )) ? 1 : 0;
        }
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "calibration shift carried to %zu features from %zu anchors", num_moved, anchors.size() );
        trace.push_back( buffer );
        if( num_moved )
        {
          p = build_problem( m );
          check_cancel();
          sol = WarpedSplineFit::solve( p, 8, &sol );
          if( !sol.ok )
            throw runtime_error( "solve after the calibration shift failed: " + sol.error );
          assess( m, p, sol, sk_union_fwhm, opt.present_z, sk_null_irls, opt.assess_threads );
        }
      }
    }

    // Widths: the resolution model comes from search peaks, which merge multiplets (Gd153's 97+103 keV in
    // CZT made it twice too wide); each strong feature, knowing its own lines, measures a width scale.  Only
    // narrowing is trusted much: a wider peak always takes some continuum, so deviance favours it.
    if( measured )
    {
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        Feature &f = m.features[fi];
        if( f.tied || (f.z < sk_width_refine_min_z) )
          continue;
        const WarpedSplineFit::Column original = p.columns[f.column];
        const auto deviance_at = [&]( const double ln_scale ) -> double {
          WarpedSplineFit::Column col = feature_column( f, m.lines, m.ch, std::exp( ln_scale ), m.shape );
          apply_turn_on( col, m );
          p.columns[f.column] = col;
          check_cancel();
          const WarpedSplineFit::Solution ts = WarpedSplineFit::solve( p, 8, &sol, {}, false );
          return ts.ok ? ts.objective : std::numeric_limits<double>::infinity();
        };
        const double gr = 0.5*(std::sqrt( 5.0 ) - 1.0);
        double a = std::log( 0.5 ), b = std::log( sk_width_refine_max_scale );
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
    if( sources.size() > 1 )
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
          own = (l.source == s) || (l.rel_yield < sk_evidence_other_fraction * own_rel)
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
      const RelEff shape = fit_rel_eff( m.features, m.lines, shown, opt.present_z, sk_rel_eff_order, -1 );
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
              && ((seen_yield( l ) / max_seen[s]) >= sk_evidence_prominent_yield) )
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
        update_feature_shapes( m.features, m.lines, m.eff, m.source_scale, fwhm, 1.0 );
        for( Feature &f : m.features )
          f.source = m.lines[f.dominant_line].source;
      }
    }
    m.eff = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, sk_rel_eff_order, -1 );

    // Re-tier with the efficiency: a feature is free when the efficiency predicts the data can show it
    // (z >= tie_max_predicted_z) or it was free and the data did show it (alone or with its neighbours);
    // the rest share their source's column, so a dense list of weak lines cannot comb the continuum
    {
      size_t num_tied = 0;
      for( Feature &f : m.features )
      {
        const SourceLine &dom = m.lines[f.dominant_line];
        double relative = 0.0;   // the feature's relative prediction within its source
        for( const size_t li : f.lines )
          relative += line_weight( m.lines[li], m.eff, m.source_scale );
        const double pred = predict_area( f, m.lines, m.eff );
        double background = 0.0;
        const double half = fwhm( f.mean );
        for( size_t i = 0; i < m.ch.n; ++i )
        {
          if( std::fabs( m.ch.center[i] - f.mean ) <= half )
            background += sol.model[i];
        }
        const double pred_z = (pred > 0.0) ? (pred / std::sqrt( pred + std::max( background, 1.0 ) )) : 0.0;
        const bool shown = !f.tied && ((f.z >= opt.present_z) || (f.z_union >= opt.present_z));
        f.tied = !m.source_present[f.source]
                 || (!shown && (pred_z < sk_tie_max_predicted_z) && !dom.pair_escape && !search_evidence( f ));
        f.tie_weight = relative;
        num_tied += f.tied ? 1 : 0;
      }
      trace.push_back( std::to_string( num_tied ) + " of " + std::to_string( m.features.size() ) + " features tied to their source" );
    }

    // 6. Pass 2: physics terms at the strong lines, feature weights from the efficiency, width scale
    {
      vector<double> strong;
      for( const Feature &f : m.features )
      {
        if( (f.z >= sk_physics_min_z) && (f.mean >= sk_physics_min_energy) )
          strong.push_back( f.mean );
      }
      for( const ExtraLine &x : m.extras )
      {
        const double z = x.fixed ? ((x.fixed_sigma > 0.0) ? (x.fixed_area / x.fixed_sigma) : 0.0) : x.z;
        if( (z >= sk_physics_min_z) && (x.energy >= sk_physics_min_energy) )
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

    p = build_problem( m );
    check_cancel();
    sol = WarpedSplineFit::solve( p );
    if( !sol.ok )
      throw runtime_error( "pass 2 solve failed: " + sol.error );
    assess( m, p, sol, sk_union_fwhm, opt.present_z, sk_null_irls, opt.assess_threads );
    m.eff = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, sk_rel_eff_order, -1 );

    // 7. Presence: deviance z, then the efficiency envelope (leave-one-out prediction; only an area too
    // HIGH for the source's other lines says the feature took structure - a low one is still a line)
    map<size_t,double> strongest_z;   // per dominant source: its anchor is never judged
    for( Feature &f : m.features )
    {
      const size_t s = m.lines[f.dominant_line].source;
      strongest_z[s] = std::max( strongest_z[s], f.z );
      // the fraction of it the turn-on passes
      f.visible = 1.0;
      if( m.turnon_w > 0.0 )
      {
        const WarpedSplineFit::Column bare = feature_column( f, m.lines, m.ch, 1.0, m.shape );
        double all = 0.0, seen = 0.0;
        for( size_t i = 0; i < bare.values.size(); ++i )
        {
          all += bare.values[i];
          seen += bare.values[i] * turn_on_at( m, m.ch.center[bare.offset + i] );
        }
        f.visible = (all > 0.0) ? (seen / all) : 0.0;
      }
    }

    // Siblings: a feature's area sets a floor on the stronger lines of its decay group below it in energy - the
    //  efficiency falls with energy, and a shield raises the higher line's share only so far before it removes
    //  the feature itself (it passes at least sk_sibling_min_transmission of it, through lead or uranium, the
    //  steepest absorbers).  A feature its fitted siblings fall short of is something else under the source's
    //  label, whatever the efficiency curve (fitted to those same features) predicts: U238's 0.01 % Pa234m lines
    //  at 1394-1437 keV took a LaBr3's La138 blend while their 1001 keV line was barely seen.  Unlike the
    //  envelope this judges a source's anchor, and no search peak keeps a feature it rejects.
    vector<string> sibling_veto( m.features.size() );   // empty: not vetoed
    {
      const auto plain = []( const SourceLine &l ){ return l.group && !l.xray && !l.iodine_escape && !l.pair_escape; };
      // mu(E_g) / mu(E_f) of the steeper of lead and uranium
      const auto mu_ratio = []( const double e_g, const double e_f ) -> double {
        double answer = 0.0;
        for( const int atomic_number : { 82, 92 } )
          answer = std::max( answer, MassAttenuation::massAttenuationCoefficientElement( atomic_number, e_g )
                                     / MassAttenuation::massAttenuationCoefficientElement( atomic_number, e_f ) );
        return answer;
      };
      // the most a feature's area can be: its fit, or (at its bound, with no uncertainty) what the counts under it allow
      vector<double> upper( m.features.size(), 0.0 );
      for( size_t gi = 0; gi < m.features.size(); ++gi )
      {
        const Feature &g = m.features[gi];
        double under = 0.0;
        for( size_t i = 0; i < m.ch.n; ++i )
        {
          if( std::fabs( m.ch.center[i] - g.mean ) <= fwhm( g.mean ) )
            under += sol.model[i];
        }
        upper[gi] = std::max( g.area, 0.0 ) + sk_envelope_k * std::max( g.area_sigma, std::sqrt( std::max( under, 1.0 ) ) );
      }
      // Something else that can explain the peak within a FWHM: a known background line, a LaBr3's own alpha
      //  bumps, a modelled background or nuisance line, or another source's free feature.  Without one the feature
      //  is the source's line, and the shortfall of its lower siblings a stronger shield than
      //  sk_sibling_min_transmission assumes: a strong source behind a thick one (shielded Am241's 99-146 keV lines,
      //  with 59.5 keV nearly gone).
      const auto explained_otherwise = [&m, &fwhm, det_type]( const Feature &f ) -> bool {
        const double w = fwhm( f.mean );
        if( known_background_line( f.mean, w )
            || ((det_type == PeakFitUtils::CoarseResolutionType::LaBr) && (f.mean >= sk_labr_alpha_min_energy)) )
          return true;
        for( const ExtraLine &x : m.extras )
        {
          if( std::fabs( x.energy - f.mean ) <= w )
            return true;
        }
        for( const Feature &o : m.features )
        {
          if( !o.tied && (o.source != f.source) && (std::fabs( o.mean - f.mean ) <= w) )
            return true;
        }
        return false;
      };
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        const Feature &f = m.features[fi];
        const SourceLine &dom = m.lines[f.dominant_line];
        if( f.tied || !((f.z >= opt.present_z) || (f.z_union >= opt.present_z)) || !plain( dom ) || !explained_otherwise( f ) )
          continue;
        double group_weight = 0.0, group_yield = 0.0;   // the share of the feature its group gives
        for( size_t k = 0; k < f.lines.size(); ++k )
        {
          const SourceLine &l = m.lines[f.lines[k]];
          if( plain( l ) && (l.group == dom.group) )
          {
            group_weight += f.weights[k];
            group_yield += l.yield;
          }
        }
        const double area_lo = group_weight * (f.area - 2.0*f.area_sigma);
        if( (group_weight < 0.5) || !(area_lo > 0.0) || !(group_yield > 0.0) )
          continue;
        for( size_t gi = 0; gi < m.features.size(); ++gi )
        {
          const Feature &g = m.features[gi];
          // (a tied sibling too: the counts under it still bound it)
          if( (gi == fi) || (g.source != f.source) || (g.mean > (f.mean - fwhm( f.mean ))) )
            continue;
          double yield = 0.0, yield_energy = 0.0;
          for( const size_t li : g.lines )
          {
            const SourceLine &l = m.lines[li];
            if( plain( l ) && (l.group == dom.group) && (l.eff_energy < dom.eff_energy) )
            {
              yield += l.yield;
              yield_energy += l.yield * l.eff_energy;
            }
          }
          if( !(yield > 0.0) )
            continue;
          const double e_g = yield_energy / yield;
          // T_g / T_f = T_f^(mu_g/mu_f - 1) for a shield passing T_f, lowest at T_f = sk_sibling_min_transmission
          const double rho = std::min( 1.0, std::pow( sk_sibling_min_transmission, mu_ratio( e_g, dom.eff_energy ) - 1.0 ) );
          const double floor = area_lo * (yield / group_yield) * rho * g.visible / sk_sibling_slack;
          if( upper[gi] < floor )
          {
            char buffer[128];
            snprintf( buffer, sizeof(buffer), " SIBLINGS (%.1f keV: %.1f +- %.1f, floor %.1f)", g.mean, g.area, g.area_sigma, floor );
            sibling_veto[fi] = buffer;
            break;
          }
        }
      }
    }
    for( size_t fi = 0; fi < m.features.size(); ++fi )
    {
      Feature &f = m.features[fi];
      const SourceLine &dom = m.lines[f.dominant_line];
      f.envelope_ok = true;
      f.predicted = -1.0;
      if( !f.tied && sibling_veto[fi].empty() && ((f.z >= opt.present_z) || (f.z_union >= opt.present_z)) )
      {
        const RelEff loo = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, sk_rel_eff_order, static_cast<long>(fi) );
        const map<size_t,size_t>::const_iterator rows = loo.rows_per_source.find( dom.source );
        const map<size_t,pair<double,double>>::const_iterator span = loo.x_range.find( dom.source );
        // The curve predicts by interpolation; it may reach a little past its lines (efficiency changes
        // slowly), with the tolerance widened by the distance: beyond that it is not judged.
        const double x = std::log( dom.eff_energy );
        double beyond = 0.0;
        if( span != end(loo.x_range) )
          beyond = std::max( 0.0, std::max( span->second.first - x, x - span->second.second ) );
        const bool in_reach = (span != end(loo.x_range)) && (beyond <= sk_envelope_max_extrapolation);
        const bool can_judge = loo.valid && (rows != end(loo.rows_per_source)) && (rows->second >= 2) && in_reach
                               && (f.z < strongest_z[dom.source]) && !dom.pair_escape;
        if( can_judge )
        {
          f.predicted = predict_area( f, m.lines, loo );
          if( f.predicted > 0.0 )
          {
            const double tau = (dom.xray ? sk_envelope_tau_xray : sk_envelope_tau_gamma) + beyond;
            const double rel = (f.area_sigma > 0.0) ? (f.area_sigma / f.area) : 0.0;
            f.envelope_ok = (std::log( f.area / f.predicted ) <= sk_envelope_k * std::sqrt( tau*tau + rel*rel ));
          }
        }
      }
      // Safety net: the envelope may not drop a strong peak the automated search found on this feature and on
      //  no other (the prediction can be what is wrong: progeny in-growth, an efficiency shape the source's
      //  other lines do not pin down)
      bool kept_by_search = false;
      if( !sibling_veto[fi].empty() )
        f.envelope_ok = false;
      else if( !f.envelope_ok )
      {
        for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
        {
          if( !pk || (pk->amplitudeUncert() <= 0.0) || ((pk->amplitude() / pk->amplitudeUncert()) < sk_envelope_keep_search_z)
              || (std::fabs( pk->mean() - f.mean ) > sk_envelope_keep_fwhm * fwhm( f.mean )) )
            continue;
          // (a free background column within a FWHM, or nearer than the feature, explains the peak: a LaBr3's
          //  La138 1436 keV blend, not U238's 0.01 % lines on its flanks)
          const double dist = std::fabs( f.mean - pk->mean() );
          const bool nearest = std::none_of( begin(m.features), end(m.features), [&pk, &f, dist]( const Feature &o ){
            return (&o != &f) && (std::fabs( o.mean - pk->mean() ) < dist);
          } ) && std::none_of( begin(m.extras), end(m.extras), [&pk, dist, &fwhm]( const ExtraLine &x ){
            return x.background && !x.fixed
                   && (std::fabs( x.energy - pk->mean() ) <= std::max( dist, fwhm( x.energy ) ));
          } );
          kept_by_search = kept_by_search || nearest;
        }
        f.envelope_ok = kept_by_search;
      }
      // Above the turn-on: enough of it passes the discriminator to be seen (set above).  A line the threshold
      // cuts in half (Pd103's 39.8 keV in a CZT whose threshold is 40 keV) is delivered as what the data show.
      // (a line centred below the first live channel is the turn-on's own rise, not a cut line)
      const bool above_turn_on = (m.turnon_w > 0.0)
                    ? ((f.visible >= 0.5) || ((f.visible >= sk_min_visible_fraction) && (f.mean >= range_lo)))
                    : (f.mean >= (range_lo + 0.5*fwhm( f.mean )));
      // On a NaI's turn-on rise a modest feature is mostly the rise (reviewers: Tc99m's K x-rays at 18-21 keV
      // and U's L x-rays overshoot the data); a plain one still shows (Cd109's 22 keV, z ~ 300), as does a
      // source's leading gamma
      const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;   // 90 % passed
      const bool leading_gamma = !dom.xray && !dom.iodine_escape && !dom.pair_escape && (dom.rel_yield >= 0.5);
      const bool clear_of_rise = (det_type != PeakFitUtils::CoarseResolutionType::Low)
                                 || (f.mean >= (turned_on + sk_turnon_zone_fwhm * fwhm( f.mean )))
                                 || (std::max( f.z, f.z_union ) >= sk_turnon_zone_min_z) || leading_gamma;
      const bool present = ((f.z >= opt.present_z)
                            || ((f.z_union >= opt.present_z) && (f.z >= sk_union_member_min_z)))
                           && clear_of_rise;
      f.delivered = !f.tied && present && f.envelope_ok && above_turn_on;
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "feature %.2f keV (%zu lines, %s%s%s): area %.1f +- %.1f, z %.2f (union %.2f), predicted %.1f%s%s",
                f.mean, f.lines.size(), RelActCalcAuto::to_name( sources[dom.source] ).c_str(),
                dom.iodine_escape ? " I-escape" : (dom.pair_escape ? " pair-escape" : (dom.xray ? " x-ray" : "")),
                f.tied ? " tied" : "", f.area, f.area_sigma, f.z, f.z_union, f.predicted,
                f.envelope_ok ? (kept_by_search ? " ENVELOPE-but-search-peak" : "")
                              : (sibling_veto[fi].empty() ? " ENVELOPE" : sibling_veto[fi].c_str()),
                f.delivered ? " DELIVERED" : "" );
      trace.push_back( buffer );
    }

    // Vetoed features leave the model and it is solved again, so what they took goes back to the lines beside
    //  them (the La138 column under U238's): presence stays as judged above
    if( std::any_of( begin(sibling_veto), end(sibling_veto), []( const string &v ){ return !v.empty(); } ) )
    {
      vector<Feature> kept;
      size_t num_nuisance = 0;
      for( size_t fi = 0; fi < m.features.size(); ++fi )
      {
        const Feature &f = m.features[fi];
        if( sibling_veto[fi].empty() )
        {
          kept.push_back( f );
          continue;
        }
        // A strong search peak it had taken is still a peak, now one the sources do not explain (Tl208's 2614 keV
        //  double escape under U238's 1593 keV lines): its column passes to a nuisance line there, unless a free
        //  background or nuisance line already holds it
        const PeakDef *nearest = nullptr;
        for( const shared_ptr<const PeakDef> &pk : auto_search_peaks )
        {
          if( !pk || !pk->gausPeak() || (pk->amplitudeUncert() <= 0.0)
              || ((pk->amplitude() / pk->amplitudeUncert()) < sk_nuisance_min_z)
              || (std::fabs( pk->mean() - f.mean ) > 0.5*fwhm( f.mean ))
              || ((pk->fwhm() / fwhm( pk->mean() )) < 0.6) || ((pk->fwhm() / fwhm( pk->mean() )) > 1.4) )
            continue;
          if( !nearest || (std::fabs( pk->mean() - f.mean ) < std::fabs( nearest->mean() - f.mean )) )
            nearest = pk.get();
        }
        if( nearest && !near_extra( nearest->mean(), 0.5 ) )
        {
          // (with a background spectrum the background is modelled: what is left is not background)
          ExtraLine x;
          x.energy = nearest->mean();
          x.background = !m.bg.valid && (known_background_line( x.energy, 0.5*fwhm( x.energy ) ) != nullptr);
          m.extras.push_back( x );
          num_nuisance += 1;
        }
      }
      m.features.swap( kept );
      p = build_problem( m );
      check_cancel();
      sol = WarpedSplineFit::solve( p );
      if( !sol.ok )
        throw runtime_error( "sibling solve failed: " + sol.error );
      assess( m, p, sol, sk_union_fwhm, opt.present_z, sk_null_irls, opt.assess_threads );
      m.eff = fit_rel_eff( m.features, m.lines, m.source_present, opt.present_z, sk_rel_eff_order, -1 );
      trace.push_back( std::to_string( sibling_veto.size() - m.features.size() ) + " features vetoed by their siblings ("
                       + std::to_string( num_nuisance ) + " nuisance lines added); solved again" );
    }

    // Gross areas: the background is not subtracted from the foreground, so a background line under a
    // delivered source peak is part of what the data show there.  Presence was judged with the line held at
    // the background's area (a source cannot take background counts).  For delivery, one too close or too
    // weak to fit on its own joins the feature's column (at its background-to-source ratio) and one beside
    // it is freed; a last solve fits them to the foreground.  Adding the background's area instead would
    // carry its noise: a short background misjudges a line, and the spline, not the peak, absorbs that.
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
        const bool coincident = (dist < (sk_merge_delivered_fwhm * fwhm( x.energy )));
        if( (z < sk_gross_min_z) && !coincident )
          continue;
        if( dist > (sk_gross_fwhm * fwhm( x.energy )) )
        {
          // Beside the peak, in its ROI (an NGH's own Cs137 in the 541-683 keV ROI of Ir192's 605 keV line): one
          // the background shows plainly is delivered as a background peak at the background's area (held there
          // in the fit; fitted to the foreground beside a big peak it trades with the continuum: NGH Cs137 fitted
          // 0.69-1.16x the true line, the background's own area ~+-12 %)
          if( (z >= sk_deliver_background_z) && (dist <= ((sk_roi_side_fwhm + 1.0) * fwhm( x.energy ))) )
          {
            x.deliver_fixed = true;
            char buffer[192];
            snprintf( buffer, sizeof(buffer), "background line %.2f keV (area %.1f +- %.1f in the background) delivered at that area in the ROI of the %.2f keV feature (gross)",
                      x.energy, x.fixed_area, x.fixed_sigma, nearest->mean );
            trace.push_back( buffer );
          }
          continue;
        }
        const bool join = (dist < (sk_merge_delivered_fwhm * fwhm( x.energy ))) || (z < sk_deliver_background_z);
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
        p = build_problem( m );
        check_cancel();
        sol = WarpedSplineFit::solve( p );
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
    vector<PeakDef> peaks;
    for( const Feature &f : m.features )
    {
      if( !f.delivered )
        continue;
      // Lines it holds that the data resolve from each other are delivered as their own peaks, at the model's
      // shares of its area (one Gaussian with the feature's moments missed both flanks of Zr95's 724/757 keV)
      const vector<Feature> parts = ((f.visible >= 0.5) && (f.lines.size() > 1))
                                    ? split_feature( f, m.lines, fwhm, sk_split_feature_fwhm, sk_split_min_share, opt.present_z )
                                    : vector<Feature>();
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
          part_peaks[near] = combine_peaks( part_peaks[near], PeakDef( e, fwhm( e ) * sk_fwhm_to_sigma, added ), false );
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
          peak = combine_peaks( peak, PeakDef( e, fwhm( e ) * sk_fwhm_to_sigma, f.area * f.gross_weights[k] ), false );
          gross_factor += f.gross_weights[k];
        }
        peak.setAmplitudeUncert( f.area_sigma * gross_factor );
        if( f.visible < 0.5 )
        {
          // the part the discriminator passes: its moments and counts, which is what the data show
          WarpedSplineFit::Column col = feature_column( f, m.lines, m.ch, 1.0, m.shape );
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
        esc.sigma = fwhm( esc.mean ) * sk_fwhm_to_sigma;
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
        peaks.push_back( background_peak( held, fwhm( x.energy ) * sk_fwhm_to_sigma ) );
        continue;
      }
      if( x.fixed )
        continue;
      const double sigma = fwhm( x.energy ) * sk_fwhm_to_sigma;
      bool beside = false;
      for( const PeakDef &pk : peaks )
        beside = beside || (std::fabs( pk.mean() - x.energy ) <= ((sk_roi_side_fwhm + 1.0) * fwhm( x.energy )));
      // Background lines beside a delivered ROI (their flanks shape its edge); other strong peaks the
      // requested sources do not explain (cascade sums, unlisted lines) are delivered unlabelled
      // LaBr3's own alpha contamination makes bumps above ~1.6 MeV: modelled, but not delivered as peaks
      const bool labr_alpha = (det_type == PeakFitUtils::CoarseResolutionType::LaBr) && !x.background
                              && (x.energy >= sk_labr_alpha_min_energy);
      x.delivered = x.background ? ((x.z >= sk_deliver_background_z) && beside)
                                 : ((x.z >= sk_deliver_nuisance_z) && !labr_alpha);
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
        if( !merged.empty() && ((pk.mean() - merged.back().mean()) < (sk_merge_delivered_fwhm * fwhm( pk.mean() ))) )
        {
          const PeakDef &a = merged.back();
          const bool a_bkg = (a.userLabel() == "background"), b_bkg = (pk.userLabel() == "background");
          const bool keep_b = (a_bkg != b_bkg) ? a_bkg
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
    const vector<double> spline = WarpedSplineFit::component( p, sol, p.spline_first, p.spline_first + p.spline_count );
    const vector<double> physics = WarpedSplineFit::component( p, sol, m.physics_first, m.physics_first + m.physics_count );
    vector<double> bg_template( m.ch.n, 0.0 ), lines_part( p.offset ), features_part( m.ch.n, 0.0 );
    if( m.bg.valid )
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
      const vector<double> c = WarpedSplineFit::component( p, sol, x.column, x.column + 1 );
      for( size_t i = 0; i < c.size(); ++i )
        lines_part[i] += c[i];
    }
    for( const Feature &f : m.features )
    {
      const vector<double> c = WarpedSplineFit::component( p, sol, f.column, f.column + 1 );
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
      const vector<double> c = WarpedSplineFit::component( p, sol, col, col + 1 );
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
      WarpedSplineFit::Column col = line_column( x.energy, m.ch, 1.0, "bkg", m.shape );
      apply_turn_on( col, m );
      for( size_t i = 0; i < col.values.size(); ++i )
        external_continuum[col.offset + i] -= x.fixed_area * col.values[i];
    }
    for( double &v : external_continuum )
      v = std::max( 0.0, v );

    const double turned_on = (m.turnon_w > 0.0) ? (m.turnon_e0 + 1.2816*m.turnon_w) : range_lo;   // 90 % passed
    assemble_rois( peaks, m.ch, external_continuum, undelivered, fg, turned_on, trace );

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
        result.line_components.push_back( { f.mean, WarpedSplineFit::component( p, sol, f.column, f.column + 1 ) } );
    }
    for( const ExtraLine &x : m.extras )
    {
      if( x.joined )
        continue;
      if( !x.fixed )
      {
        result.line_components.push_back( { x.energy, WarpedSplineFit::component( p, sol, x.column, x.column + 1 ) } );
        continue;
      }
      // as build_problem() put it in the offset: the background's area, through the turn-on
      WarpedSplineFit::Column col = line_column( x.energy, m.ch, 1.0, "bkg", m.shape );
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


/** The fallback when PeakFitLM cannot fit a policy ROI (a scintillator binned coarser than its resolution - the
 SAM-Eagle's channels are ~12 keV wide at 60 keV - leaves too few channels for its non-linear fit): with means
 and widths held at the planner's, peak amplitudes and a polynomial continuum are a linear fit.  When even that
 is under-determined or gives a non-positive amplitude (lines closer than a channel), the planner's own
 amplitudes, from its whole-spectrum fit, are kept and only the continuum under them is fit.  Either way the
 peaks get an ordinary continuum: the planner's External one must not reach the user.  `hold_amplitudes`: only
 the continuum is fit.  A CDF step becomes the
 data-defined step of the same order (its step coefficient is the non-linear part).  Returns the peaks, or an
 empty vector if the ROI has too few channels for even a continuum. */
vector<shared_ptr<const PeakDef>> linear_fallback_fit( const vector<shared_ptr<const PeakDef>> &roi_peaks,
                                                       const shared_ptr<const SpecUtils::Measurement> &data,
                                                       const double roi_lower, const double roi_upper,
                                                       PeakContinuum::OffsetType continuum,
                                                       const bool hold_amplitudes, string &how )
{
  vector<shared_ptr<const PeakDef>> answer;
  const shared_ptr<const vector<float>> channel_energies = data ? data->channel_energies() : nullptr;
  if( roi_peaks.empty() || !channel_energies || (channel_energies->size() < 3) )
    return answer;
  const vector<float> &energies = *channel_energies;
  const vector<float> &counts = *data->gamma_counts();
  const size_t first = data->find_gamma_channel( static_cast<float>( std::max( roi_lower, static_cast<double>( energies.front() ) ) ) );
  const size_t last = std::min( data->find_gamma_channel( static_cast<float>( roi_upper ) ), energies.size() - 2 );
  if( last <= first )
    return answer;
  const size_t nbin = last - first + 1;

  switch( continuum )
  {
    case PeakContinuum::OffsetType::FlatStepCDF:     continuum = PeakContinuum::OffsetType::FlatStep;     break;
    case PeakContinuum::OffsetType::LinearStepCDF:   continuum = PeakContinuum::OffsetType::LinearStep;   break;
    case PeakContinuum::OffsetType::BiLinearStepCDF: continuum = PeakContinuum::OffsetType::BiLinearStep; break;
    case PeakContinuum::OffsetType::NoOffset:
    case PeakContinuum::OffsetType::External:        continuum = PeakContinuum::OffsetType::Linear;       break;
    default: break;
  }
  const PeakDef &shape = *roi_peaks.front();
  vector<double> skew_pars;
  for( size_t i = 0; i < PeakDef::num_skew_parameters( shape.skewType() ); ++i )
    skew_pars.push_back( shape.coefficient( static_cast<PeakDef::CoefficientType>( PeakDef::SkewPar0 + i ) ) );
  const double ref_energy = 0.5 * (energies[first] + energies[last + 1]);

  // Fits the given continuum, with free amplitudes or (free_amplitudes false) the planner's held
  const auto try_fit = [&]( const PeakContinuum::OffsetType type, const bool free_amplitudes ) -> bool {
    const size_t num_pars = PeakContinuum::num_parameters( type ) + (free_amplitudes ? roi_peaks.size() : 0);
    if( nbin < (num_pars + 1) )
      return false;
    vector<double> means, sigmas, amps, cont, amp_uncerts, cont_uncerts;
    vector<PeakDef> fixed;
    for( const shared_ptr<const PeakDef> &p : roi_peaks )
    {
      if( free_amplitudes )
      {
        means.push_back( p->mean() );
        sigmas.push_back( p->sigma() );
      }else
      {
        fixed.push_back( *p );
      }
    }
    try
    {
      fit_amp_and_offset( &energies[first], &counts[first], nbin, type, ref_energy, means, sigmas, fixed,
                          shape.skewType(), skew_pars.empty() ? nullptr : skew_pars.data(), amps, cont,
                          amp_uncerts, cont_uncerts );
    }catch( std::exception & )
    {
      return false;
    }
    if( free_amplitudes && ((amps.size() != roi_peaks.size()) || std::any_of( begin(amps), end(amps), []( const double a ){
          return !std::isfinite( a ) || (a <= 0.0); } )) )
      return false;
    if( std::any_of( begin(cont), end(cont), []( const double c ){ return !std::isfinite( c ); } ) )
      return false;

    auto cont_ptr = make_shared<PeakContinuum>();
    cont_ptr->setType( type );
    cont_ptr->setRange( energies[first], energies[last + 1] );
    cont_ptr->setParameters( ref_energy, cont, cont_uncerts );
    for( size_t i = 0; i < roi_peaks.size(); ++i )
    {
      auto p = make_shared<PeakDef>( *roi_peaks[i] );
      if( free_amplitudes )
      {
        p->setAmplitude( amps[i] );
        p->setAmplitudeUncert( (i < amp_uncerts.size()) ? amp_uncerts[i] : 0.0 );
      }
      p->setContinuum( cont_ptr );
      answer.push_back( p );
    }
    how = string( free_amplitudes ? "amplitudes and " : "planned amplitudes, " )
          + PeakContinuum::offset_type_str( type ) + " continuum (" + std::to_string( nbin ) + " channels)";
    return true;
  };

  // The policy's continuum, then lower orders, first with free amplitudes, then with the planner's
  const vector<PeakContinuum::OffsetType> orders = { continuum, PeakContinuum::OffsetType::Linear,
                                                     PeakContinuum::OffsetType::Constant };
  for( const bool free_amplitudes : { true, false } )
  {
    if( free_amplitudes && hold_amplitudes )
      continue;
    for( const PeakContinuum::OffsetType type : orders )
    {
      if( try_fit( type, free_amplitudes ) )
        return answer;
    }
  }
  return answer;
}//linear_fallback_fit(...)
}//namespace


Result fit( const shared_ptr<const SpecUtils::Measurement> &foreground,
            const shared_ptr<const SpecUtils::Measurement> &background,
            const vector<RelActCalcAuto::SrcVariant> &sources,
            const vector<shared_ptr<const PeakDef>> &input_search_peaks,
            const PeakFitUtils::CoarseResolutionType det_type,
            const shared_ptr<const DetectorPeakResponse> &drf,
            const Options &opt )
{
  const vector<shared_ptr<const PeakDef>> auto_search_peaks = by_mean( input_search_peaks );

  // A second pass, on the corrected resolution, only when the strong features say it is well off
  WidthCorrection measured;
  Result first = fit_impl( foreground, background, sources, auto_search_peaks, det_type, drf, opt, nullptr, &measured );
  if( !first.ok || measured.anchors.empty() || (measured.max_change() < std::log( sk_width_refine_min_change )) )
    return first;
  Result second = fit_impl( foreground, background, sources, auto_search_peaks, det_type, drf, opt, &measured, nullptr );
  if( !second.ok )
    return first;
  first.trace.push_back( "---- refit on the corrected resolution ----" );
  second.trace.insert( begin(second.trace), begin(first.trace), end(first.trace) );
  return second;
}//fit(...)

namespace
{
/** A ROI's fit with the areas of the whole-spectrum fit as a prior (see fit_planned_roi). */
struct PlannedRoiFit
{
  vector<shared_ptr<PeakDef>> peaks;      // as planned: same order and number
  double chi2 = 0.0, prior = 0.0;
  size_t num_continuum_par = 0, num_channel = 0;
  bool ok = false;
  bool dips = false;    // the continuum, under a peak, as none does
  /** With the Bayesian information criterion's price for each parameter of the continuum. */
  double cost() const { return chi2 + prior + std::log( std::max<size_t>( num_channel, 3 ) )*num_continuum_par; }
  bool is_better_than( const PlannedRoiFit &rhs, const double price = 0.0 ) const
  {
    return (dips != rhs.dips) ? rhs.dips : ((cost() + price) < rhs.cost());
  }
};//struct PlannedRoiFit


/** Whether the peak is of a source nobody asked for, handed over since it is beside one of a requested source. */
bool is_unrequested( const PeakDef &p )
{
  return (p.userLabel() == "background") || (p.userLabel() == "unidentified");
}


/** The variance of a planned area as a prior. */
double planned_area_variance( const PeakDef &p )
{
  // Without a background record (nothing else ties them) the areas of other sources' lines are known less well
  const double scatter = is_unrequested( p ) ? sk_planned_unrequested_scatter : sk_planned_area_scatter;
  return std::pow( std::max( p.amplitudeUncert(), 1.0 ), 2.0 ) + std::pow( scatter*p.amplitude(), 2.0 );
}


/** How far a peak's area and mean are from a planned one's, as a chi2. */
double distance_from_plan( const PeakDef &p, const PeakDef &planned )
{
  return std::pow( p.amplitude() - planned.amplitude(), 2.0 ) / planned_area_variance( planned )
         + std::pow( (p.mean() - planned.mean())/(sk_planned_mean_scatter*planned.fwhm()), 2.0 );
}


/** Fills in chi2, prior and num_channel of a fit from its peaks and their continuum, as anyone drawing them would.
 The variance has the relative errors of the shapes as well, which a Gaussian on a simple continuum always has. */
void judge_planned_fit( PlannedRoiFit &fit, const vector<shared_ptr<const PeakDef>> &planned,
                        const shared_ptr<const SpecUtils::Measurement> &data )
{
  fit.ok = false;
  const vector<shared_ptr<const PeakDef>> peaks( begin(fit.peaks), end(fit.peaks) );
  if( peaks.empty() || (peaks.size() != planned.size()) )
    return;
  const PeakContinuum &continuum = *peaks.front()->continuum();
  const vector<float> &energies = *data->channel_energies(), &counts = *data->gamma_counts();
  const size_t first = data->find_gamma_channel( static_cast<float>( continuum.lowerEnergy() ) );
  const size_t last = std::min( data->find_gamma_channel( static_cast<float>( continuum.upperEnergy() ) ), energies.size() - 2 );
  if( last <= first )
    return;
  const size_t n = last - first + 1;
  vector<double> under( n, 0.0 ), above( n, 0.0 );
  continuum.offset_integral( &energies[first], &under[0], n, data, peaks );
  for( const shared_ptr<const PeakDef> &p : peaks )
    p->gauss_integral( &energies[first], &above[0], n );
  fit.chi2 = fit.prior = 0.0;
  fit.num_channel = n;
  for( size_t i = 0; i < n; ++i )
  {
    under[i] = std::max( under[i], 0.0 );
    const double model = under[i] + above[i];
    const double variance = std::max( model, 1.0 ) + std::pow( sk_planned_peak_error*above[i], 2.0 )
                            + std::pow( sk_planned_continuum_error*under[i], 2.0 );
    fit.chi2 += std::pow( counts[first+i] - model, 2.0 ) / variance;
  }
  fit.dips = (*std::min_element( begin(under), end(under) ) < sk_planned_continuum_dip*std::min( under.front(), under.back() ));
  for( size_t j = 0; j < planned.size(); ++j )
    fit.prior += distance_from_plan( *peaks[j], *planned[j] );
  fit.ok = std::isfinite( fit.cost() );
}//judge_planned_fit(...)


/** Puts a free fit's peaks in the plan's order, and gives each the source, label and color of its planned one (`named`).
 Overlapping peaks can pass each other in a fit: which is which is what brings them closest to the plan, not which one the
 fit started where. */
void match_to_plan( vector<shared_ptr<PeakDef>> &fit, const vector<shared_ptr<const PeakDef>> &named,
                    const vector<shared_ptr<const PeakDef>> &planned )
{
  std::stable_sort( begin(fit), end(fit), []( const shared_ptr<PeakDef> &a, const shared_ptr<PeakDef> &b ){ return a->mean() < b->mean(); } );
  for( bool improved = true; improved; )
  {
    improved = false;
    for( size_t i = 0; i < fit.size(); ++i )
    {
      for( size_t j = i + 1; j < fit.size(); ++j )
      {
        const double now = distance_from_plan( *fit[i], *planned[i] ) + distance_from_plan( *fit[j], *planned[j] );
        const double swapped = distance_from_plan( *fit[j], *planned[i] ) + distance_from_plan( *fit[i], *planned[j] );
        if( swapped < (now - 1.0E-6) )
        {
          std::swap( fit[i], fit[j] );
          improved = true;
        }
      }
    }
  }//while( improved )
  for( size_t j = 0; j < fit.size(); ++j )
  {
    auto p = make_shared<PeakDef>( *named[j] );
    for( int c = 0; c < static_cast<int>( PeakDef::NumCoefficientTypes ); ++c )
    {
      const PeakDef::CoefficientType type = static_cast<PeakDef::CoefficientType>( c );
      p->set_coefficient( fit[j]->coefficient( type ), type );
      p->set_uncertainty( fit[j]->uncertainty( type ), type );
    }
    p->setContinuum( fit[j]->continuum() );
    fit[j] = p;
  }
}//match_to_plan(...)


/** Least squares for the areas (not negative) and one form of continuum, at the planned means and widths, with
 the planned areas as a prior if `use_prior`.  The step of a CDF continuum follows the areas, so a few rounds. */
PlannedRoiFit fit_planned_areas( const vector<shared_ptr<const PeakDef>> &planned,
                                 const shared_ptr<const SpecUtils::Measurement> &data,
                                 const PeakContinuum::OffsetType type, const bool use_prior )
{
  typedef PeakContinuum::OffsetType T;
  PlannedRoiFit answer;
  const double lower = planned.front()->continuum()->lowerEnergy(), upper = planned.front()->continuum()->upperEnergy();
  const vector<float> &energies = *data->channel_energies(), &counts = *data->gamma_counts();
  const size_t first = data->find_gamma_channel( static_cast<float>( lower ) );
  const size_t last = std::min( data->find_gamma_channel( static_cast<float>( upper ) ), energies.size() - 2 );
  const Eigen::Index num_step = ((type == T::FlatStepCDF) || (type == T::LinearStepCDF)) ? 1 : ((type == T::BiLinearStepCDF) ? 2 : 0);
  const Eigen::Index num_poly = static_cast<Eigen::Index>( PeakContinuum::num_parameters( type ) ) - num_step;
  const Eigen::Index num_cont = num_poly + num_step, num_peak = static_cast<Eigen::Index>( planned.size() );
  const Eigen::Index n = (last > first) ? static_cast<Eigen::Index>( last - first + 1 ) : 0;
  if( n < (num_cont + num_peak + 1) )
    return answer;

  Eigen::MatrixXd X = Eigen::MatrixXd::Zero( n, num_cont + num_peak );
  for( Eigen::Index i = 0; i < n; ++i )
  {
    const double x0 = energies[first+i] - lower, x1 = energies[first+i+1] - lower;
    for( Eigen::Index k = 0; k < num_poly; ++k )
      X(i,k) = (std::pow( x1, k + 1.0 ) - std::pow( x0, k + 1.0 )) / (k + 1.0);
  }
  // The step of all peaks together, one count high per keV
  auto unit_step = make_shared<PeakContinuum>();
  unit_step->setType( T::FlatStepCDF );
  unit_step->setRange( lower, upper );
  unit_step->setParameters( lower, vector<double>{ 0.0, 1.0 }, vector<double>{ 0.0, 0.0 } );
  for( Eigen::Index j = 0; j < num_peak; ++j )
  {
    PeakDef unit( *planned[j] );
    unit.setAmplitude( 1.0 );
    vector<double> shape( n, 0.0 );
    unit.gauss_integral( &energies[first], &shape[0], static_cast<size_t>( n ) );
    X.col( num_cont + j ) = Eigen::Map<const Eigen::VectorXd>( shape.data(), n );
    answer.peaks.push_back( make_shared<PeakDef>( *planned[j] ) );
    answer.peaks.back()->setContinuum( unit_step );
  }

  Eigen::VectorXd y( n ), variance( n ), coef;
  for( Eigen::Index i = 0; i < n; ++i )
  {
    y(i) = counts[first+i];
    variance(i) = std::max( 1.0, y(i) );
  }
  Eigen::MatrixXd covariance;
  vector<char> is_zero( planned.size(), 0 );
  for( int round = 0; round < 6; ++round )
  {
    if( num_step )
    {
      vector<double> step( n, 0.0 );
      const vector<shared_ptr<const PeakDef>> peaks( begin(answer.peaks), end(answer.peaks) );
      unit_step->offset_integral( &energies[first], &step[0], static_cast<size_t>( n ), data, peaks );
      for( Eigen::Index i = 0; i < n; ++i )
      {
        X(i,num_poly) = step[i];
        if( num_step > 1 )
          X(i,num_poly+1) = step[i] * (0.5*(energies[first+i] + energies[first+i+1]) - lower);
      }
    }
    const Eigen::MatrixXd weighted = variance.cwiseInverse().asDiagonal() * X;
    Eigen::MatrixXd H = X.transpose() * weighted;
    Eigen::VectorXd b = weighted.transpose() * y;
    for( Eigen::Index j = 0; j < num_peak; ++j )
    {
      const Eigen::Index k = num_cont + j;
      if( use_prior )
      {
        const double weight = 1.0/planned_area_variance( *planned[j] );
        H(k,k) += weight;
        b(k) += weight * planned[j]->amplitude();
      }
      if( is_zero[j] )
      {
        H.row( k ).setZero();
        H.col( k ).setZero();
        H(k,k) = 1.0;
        b(k) = 0.0;
      }
    }
    const Eigen::VectorXd scale = H.diagonal().cwiseMax( 1.0E-300 ).cwiseSqrt().cwiseInverse();
    Eigen::MatrixXd scaled = scale.asDiagonal() * H * scale.asDiagonal();
    scaled.diagonal().array() += 1.0E-12;
    const Eigen::LDLT<Eigen::MatrixXd> ldlt( scaled );
    coef = scale.asDiagonal() * ldlt.solve( scale.asDiagonal() * b );
    covariance = scale.asDiagonal() * ldlt.solve( Eigen::MatrixXd::Identity( H.rows(), H.cols() ) ) * scale.asDiagonal();
    if( !coef.allFinite() || !covariance.allFinite() )
      return answer;
    for( Eigen::Index j = 0; j < num_peak; ++j )
    {
      is_zero[j] |= (coef(num_cont+j) < 0.0);
      answer.peaks[j]->setAmplitude( std::max( 0.0, coef(num_cont+j) ) );
    }
    const Eigen::VectorXd above = X.rightCols( num_peak ) * coef.tail( num_peak ).cwiseMax( 0.0 );
    const Eigen::VectorXd under = (X.leftCols( num_cont ) * coef.head( num_cont )).cwiseMax( 0.0 );
    variance = (above + under).cwiseMax( 1.0 ) + (sk_planned_peak_error*above).cwiseAbs2() + (sk_planned_continuum_error*under).cwiseAbs2();
  }//for( rounds )

  vector<double> values, uncertainties;
  for( Eigen::Index k = 0; k < num_cont; ++k )
  {
    values.push_back( coef(k) );
    uncertainties.push_back( std::sqrt( std::max( 0.0, covariance(k,k) ) ) );
  }
  auto continuum = make_shared<PeakContinuum>();
  continuum->setType( type );
  continuum->setRange( lower, upper );
  continuum->setParameters( lower, values, uncertainties );
  for( Eigen::Index j = 0; j < num_peak; ++j )
  {
    answer.peaks[j]->setAmplitudeUncert( std::sqrt( std::max( 0.0, covariance(num_cont+j,num_cont+j) ) ) );
    answer.peaks[j]->setContinuum( continuum );
  }
  answer.num_continuum_par = static_cast<size_t>( num_cont );
  judge_planned_fit( answer, planned, data );
  return answer;
}//fit_planned_areas(...)


/** Fits a ROI's peaks, planned by a whole-spectrum fit that knows their areas better than a ROI often can (what is a
 weak peak and what a bend of the continuum), but has a continuum the ROI's simple one can not follow everywhere.  So
 the planned areas are a prior, every simple continuum is tried, and the one that describes the data and the plan best is
 taken: never a peak held against the data.  Means, then widths (little, if `widths_are_known`), are freed where the data
 still disagree.  The spread of the areas among the continua that do about as well, and what they are off the plan, are part
 of their uncertainty.  Peaks the data refute are taken out of `planned`; empty if none is left, or if nothing can be fit. */
vector<shared_ptr<const PeakDef>> fit_planned_roi( vector<shared_ptr<const PeakDef>> &planned,
                                                   const shared_ptr<const SpecUtils::Measurement> &data,
                                                   const PeakContinuum::OffsetType policy_type,
                                                   const PeakFitUtils::CoarseResolutionType det_type,
                                                   const bool widths_are_known,
                                                   const shared_ptr<std::atomic_bool> &cancel_flag,
                                                   size_t &num_dropped, vector<string> &trace )
{
  typedef PeakContinuum::OffsetType T;
  vector<T> types{ policy_type };      // more flexible ones (cubic, bi-linear step) take counts from the peaks
  for( const T type : { T::Linear, T::Quadratic, T::FlatStepCDF, T::LinearStepCDF } )
  {
    if( type != policy_type )
      types.push_back( type );
  }

  vector<PlannedRoiFit> fits;
  const auto best_of_all = [&]() -> const PlannedRoiFit * {
    fits.clear();
    for( const T type : types )
    {
      fits.push_back( fit_planned_areas( planned, data, type, true ) );
      fits.back().dips = fits.back().dips && widths_are_known;
    }
    const PlannedRoiFit *best = nullptr;
    for( const PlannedRoiFit &fit : fits )
      best = (fit.ok && (!best || fit.is_better_than( *best ))) ? &fit : best;
    return best;
  };
  const PlannedRoiFit *best = best_of_all();
  if( !best )
    return {};

  // A weak planned peak that the ROI's data alone do not show, on the same continuum, was a mistake
  const PlannedRoiFit data_only = fit_planned_areas( planned, data, best->peaks.front()->continuum()->type(), false );
  if( data_only.ok )
  {
    vector<shared_ptr<const PeakDef>> kept;
    for( size_t j = 0; j < planned.size(); ++j )
    {
      const PeakDef &p = *planned[j], &q = *data_only.peaks[j];
      const double missing = p.amplitude() - q.amplitude();
      const bool refuted = (p.amplitude() < sk_sure_planned_z*p.amplitudeUncert()) && (q.amplitude() < 0.3*p.amplitude())
                           && (missing > 2.0*std::hypot( p.amplitudeUncert(), q.amplitudeUncert() ));
      if( !refuted )
        kept.push_back( planned[j] );
    }
    if( kept.size() < planned.size() )
    {
      num_dropped += planned.size() - kept.size();
      trace.push_back( "policy refit: " + std::to_string( planned.size() - kept.size() ) + " weak planned peaks the ROI does not show are dropped" );
      planned = kept;
      best = planned.empty() ? nullptr : best_of_all();
      if( !best )
        return {};
    }
  }//if( data_only.ok )

  PlannedRoiFit answer = *best;
  string how = "planned means";
  for( const bool free_widths : { false, true } )
  {
    // Freeing them must be called for: a width trades with the continuum
    if( answer.chi2 < (free_widths ? 2.0 : 1.0)*answer.num_channel )
      break;
    vector<shared_ptr<const PeakDef>> input;
    for( const shared_ptr<PeakDef> &p : answer.peaks )
    {
      auto np = make_shared<PeakDef>( *p );
      np->setAmplitude( std::max( np->amplitude(), 1.0 ) );
      np->setFitFor( PeakDef::Mean, true );
      np->setFitFor( PeakDef::GaussAmplitude, true );
      np->setFitFor( PeakDef::Sigma, free_widths );
      for( const PeakDef::CoefficientType c : { PeakDef::SkewPar0, PeakDef::SkewPar1, PeakDef::SkewPar2,
                                                PeakDef::SkewPar3, PeakDef::SkewPar4, PeakDef::SkewPar5 } )
        np->setFitFor( c, false );
      input.push_back( np );
    }
    PlannedRoiFit freed;
    freed.num_continuum_par = answer.num_continuum_par;
    try
    {
      for( const shared_ptr<const PeakDef> &p : PeakFitLM::fit_peaks_in_roi_LM( input, data, det_type, {}, cancel_flag ) )
        freed.peaks.push_back( make_shared<PeakDef>( *p ) );
      if( freed.peaks.size() == planned.size() )
        match_to_plan( freed.peaks, input, planned );
      judge_planned_fit( freed, planned, data );
    }catch( std::exception & )
    {
      freed.ok = false;
    }
    freed.dips = freed.dips && widths_are_known;
    for( size_t j = 0; freed.ok && widths_are_known && (j < planned.size()); ++j )
      freed.ok = (std::fabs( std::log( freed.peaks[j]->fwhm()/planned[j]->fwhm() ) ) < std::log( sk_planned_known_width ));
    if( freed.ok && freed.is_better_than( answer, 2.0*planned.size() ) )
    {
      answer = freed;
      how = free_widths ? "means and widths free" : "means free";
    }
  }//for( means free, then widths as well )

  vector<double> spread( planned.size(), 0.0 );
  for( const PlannedRoiFit &other : fits )
  {
    for( size_t j = 0; other.ok && (other.chi2 < (best->chi2 + sk_planned_equal_chi2)) && (j < planned.size()); ++j )
      spread[j] = std::max( spread[j], std::fabs( other.peaks[j]->amplitude() - best->peaks[j]->amplitude() ) );
  }
  // ... as is what the whole spectrum and the ROI make of the same counts differently: both are sensible fits, and simulated
  // spectra show errors of about that size on top of the statistical ones.  Nor does a ROI, with the widths held, know an area
  // better than the whole spectrum does.
  for( size_t j = 0; j < planned.size(); ++j )
  {
    PeakDef &p = *answer.peaks[j];
    const double sigma = std::sqrt( std::pow( std::max( p.amplitudeUncert(), 0.0 ), 2.0 ) + spread[j]*spread[j]
                                    + std::pow( p.amplitude() - planned[j]->amplitude(), 2.0 ) );
    p.setAmplitudeUncert( std::max( planned[j]->amplitudeUncert(), sigma ) );
  }

  char buffer[256];
  snprintf( buffer, sizeof(buffer), "policy refit: %s, %s; chi2 %.1f for %zu channels, %.1f against the plan", how.c_str(),
            PeakContinuum::offset_type_str( answer.peaks.front()->continuum()->type() ), answer.chi2, answer.num_channel, answer.prior );
  trace.push_back( buffer );

  // Nor is a weak one left to draw where next to nothing is
  vector<shared_ptr<const PeakDef>> peaks;
  for( size_t j = 0; j < planned.size(); ++j )
  {
    const bool is_weak = (planned[j]->amplitude() < sk_sure_planned_z*planned[j]->amplitudeUncert());
    if( !is_weak || (answer.peaks[j]->amplitude() > answer.peaks[j]->amplitudeUncert()) )
      peaks.push_back( answer.peaks[j] );
  }
  num_dropped += answer.peaks.size() - peaks.size();
  if( peaks.empty() )
    planned.clear();
  return peaks;
}//fit_planned_roi(...)


}//namespace


vector<shared_ptr<const PeakDef>> refit_in_policy_rois( const vector<PeakDef> &planned,
                                                        const shared_ptr<const SpecUtils::Measurement> &foreground,
                                                        const vector<shared_ptr<const PeakDef>> &input_search_peaks,
                                                        const shared_ptr<const PeakFitDetPrefs> &prefs,
                                                        const PeakFitUtils::CoarseResolutionType det_type,
                                                        const double turn_on_energy,
                                                        const shared_ptr<std::atomic_bool> &cancel_flag,
                                                        vector<string> &trace,
                                                        const vector<pair<double,double>> &kept_ranges,
                                                        const std::function<bool(const PeakDef &)> &is_known,
                                                        const bool widths_are_known )
{
  const vector<shared_ptr<const PeakDef>> auto_search_peaks = by_mean( input_search_peaks );
  vector<shared_ptr<const PeakDef>> peaks;
  for( const PeakDef &p : planned )
  {
    if( p.gausPeak() && (p.amplitude() > 0.0) && (p.mean() > 0.0) && (p.sigma() > 0.0) )
      peaks.push_back( make_shared<PeakDef>( p ) );
  }
  std::sort( begin(peaks), end(peaks), []( const shared_ptr<const PeakDef> &a, const shared_ptr<const PeakDef> &b ){
    return a->mean() < b->mean();
  } );
  vector<shared_ptr<const PeakDef>> answer;
  if( peaks.empty() || !foreground )
    return answer;

  // The policy's widths: the detector class' curve through the planned peaks' resolution, at the strongest one;
  //  its obstacles: the other planned peaks (a ROI's own lines are never its obstacles), and the automated-search
  //  peaks no planned peak is within a FWHM of: the planner decided which features there are, and delivers a
  //  feature of several lines as one peak, so a search peak on a feature's shoulder is that feature.
  size_t strongest = 0;
  for( size_t i = 1; i < peaks.size(); ++i )
    strongest = (peaks[i]->amplitude() > peaks[strongest]->amplitude()) ? i : strongest;
  const double ref_energy = peaks[strongest]->mean();
  const double ref_fwhm = PeakRoiPolicy::fwhm_from_peaks( foreground, det_type, peaks, ref_energy );
  // The planned peak shape (a detector response's skew) is the shape the ROIs are drawn for
  auto policy_prefs = make_shared<PeakFitDetPrefs>( prefs ? *prefs : PeakFitDetPrefs() );
  policy_prefs->m_det_type = det_type;
  policy_prefs->m_peak_skew_type = peaks[strongest]->skewType();
  PeakRoiPolicy policy( foreground, policy_prefs, nullptr, ref_energy, (ref_fwhm > 0.0) ? ref_fwhm : peaks[strongest]->fwhm() );
  vector<shared_ptr<const PeakDef>> obstacles( begin(peaks), end(peaks) );
  for( const shared_ptr<const PeakDef> &a : auto_search_peaks )
  {
    const bool explained = a && std::any_of( begin(peaks), end(peaks), [&a]( const shared_ptr<const PeakDef> &p ){
      return std::fabs( p->mean() - a->mean() ) < p->fwhm();
    } );
    if( a && !explained )
      obstacles.push_back( a );
  }
  policy.set_obstacles( obstacles );

  struct Roi
  {
    vector<size_t> members;
    PeakRoiPolicy::RoiChoice choice;
  };
  vector<Roi> rois;
  const auto line_of = [&peaks]( const size_t i ) -> PeakRoiPolicy::Line {
    PeakRoiPolicy::Line line;
    line.energy = peaks[i]->mean();
    line.amplitude = peaks[i]->amplitude();
    return line;
  };
  const auto roi_peaks = [&peaks]( const Roi &roi ) -> vector<shared_ptr<const PeakDef>> {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( roi.choice.continuum );
    cont->setRange( roi.choice.lower, roi.choice.upper );
    vector<shared_ptr<const PeakDef>> out;
    for( const size_t i : roi.members )
    {
      auto p = make_shared<PeakDef>( *peaks[i] );
      p->setContinuum( cont );
      out.push_back( p );
    }
    return out;
  };
  // A kept ROI (`kept_ranges`) is no new ROI's: one stays between them, is never joined across one, and a line
  //  inside one gets no ROI
  const auto spans_kept = [&kept_ranges]( const double lo, const double hi ) -> bool {
    return std::any_of( begin(kept_ranges), end(kept_ranges), [lo, hi]( const pair<double,double> &r ){
      return (r.second >= lo) && (r.first <= hi);
    } );
  };

  // (Re)chooses a ROI's extent and continuum above `lower_limit`; when the policy finds no ROI for a grown
  //  member list, the previous extent is widened to take in the new lines instead.
  const auto choose = [&]( Roi &roi, double lower_limit ) -> bool {
    vector<PeakRoiPolicy::Line> lines;
    for( const size_t i : roi.members )
      lines.push_back( line_of( i ) );
    const double lo_mean = peaks[roi.members.front()]->mean(), hi_mean = peaks[roi.members.back()]->mean();
    double upper_limit = std::numeric_limits<double>::infinity();
    for( const pair<double,double> &r : kept_ranges )
    {
      if( r.second < lo_mean )
        lower_limit = std::max( lower_limit, r.second );
      else if( r.first > hi_mean )
        upper_limit = std::min( upper_limit, r.first );
    }
    if( spans_kept( lo_mean, hi_mean ) )
    {
      roi.choice = PeakRoiPolicy::RoiChoice();
      roi.choice.reason = "inside an existing ROI that is kept";
      return false;
    }
    const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( lines, lower_limit, upper_limit );
    if( choice.valid )
    {
      roi.choice = choice;
      return true;
    }
    if( !roi.choice.valid )
    {
      roi.choice = choice;
      return false;
    }
    for( const size_t i : roi.members )
    {
      const double f = std::max( peaks[i]->fwhm(), 0.0 );
      roi.choice.lower = std::max( lower_limit, std::min( roi.choice.lower, peaks[i]->mean() - 1.5*f ) );
      roi.choice.upper = std::min( upper_limit, std::max( roi.choice.upper, peaks[i]->mean() + 1.5*f ) );
    }
    roi.choice.continuum = policy.choose_continuum( roi.choice.lower, roi.choice.upper, lines );
    return true;
  };

  size_t num_joined = 0, num_no_roi = 0;
  for( size_t i = 0; i < peaks.size(); ++i )
  {
    const double limit_below_last = (rois.size() > 1) ? rois[rois.size() - 2].choice.upper
                                                       : -std::numeric_limits<double>::infinity();
    const bool may_join = !rois.empty() && !spans_kept( peaks[rois.back().members.front()]->mean(), peaks[i]->mean() );
    if( may_join && policy.should_join( { line_of( i ) }, roi_peaks( rois.back() ) ) )
    {
      rois.back().members.push_back( i );
      choose( rois.back(), limit_below_last );
      num_joined += 1;
      continue;
    }
    Roi roi;
    roi.members.push_back( i );
    const double limit = rois.empty() ? -std::numeric_limits<double>::infinity() : rois.back().choice.upper;
    if( !choose( roi, limit ) )
    {
      if( roi.choice.no_room && may_join )
      {
        rois.back().members.push_back( i );
        choose( rois.back(), limit_below_last );
        num_joined += 1;
        continue;
      }
      num_no_roi += 1;
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "policy refit: no ROI for the %.2f keV peak (%s); not delivered",
                peaks[i]->mean(), roi.choice.reason.c_str() );
      trace.push_back( buffer );
      continue;
    }
    rois.push_back( roi );
  }//for( size_t i = 0; i < peaks.size(); ++i )

  // Below the detector turn-on the channels hold the discriminator's cut, which no peak-plus-polynomial
  //  describes (a held-width peak at the edge fits to no area there): a ROI starts no lower
  for( Roi &roi : rois )
  {
    const double lowest_mean = peaks[roi.members.front()]->mean();
    if( (turn_on_energy > 0.0) && (roi.choice.lower < turn_on_energy) && (turn_on_energy < lowest_mean) )
    {
      vector<PeakRoiPolicy::Line> lines;
      for( const size_t i : roi.members )
        lines.push_back( line_of( i ) );
      roi.choice.lower = turn_on_energy;
      roi.choice.continuum = policy.choose_continuum( roi.choice.lower, roi.choice.upper, lines );
      roi.choice.reason += " | lower clipped to the " + SpecUtils::printCompact( turn_on_energy, 4 ) + " keV turn-on";
    }
  }

  std::map<string,size_t> num_by_type;
  size_t num_failed = 0, num_dropped = 0;
  for( const Roi &roi : rois )
  {
    if( cancel_flag && cancel_flag->load() )
      throw runtime_error( "cancelled" );
    num_by_type[PeakContinuum::offset_type_str( roi.choice.continuum )] += 1;
    {
      string energies;
      for( const size_t i : roi.members )
        energies += (energies.empty() ? "" : ",") + SpecUtils::printCompact( peaks[i]->mean(), 5 );
      trace.push_back( "policy refit ROI " + SpecUtils::printCompact( roi.choice.lower, 5 ) + "-"
                       + SpecUtils::printCompact( roi.choice.upper, 5 ) + " keV [" + energies + "] "
                       + PeakContinuum::offset_type_str( roi.choice.continuum ) + ": " + roi.choice.reason );
    }
    // Skew and width held at the planner's (its resolution model; a free width trades with the continuum)
    vector<shared_ptr<const PeakDef>> input;
    for( const shared_ptr<const PeakDef> &p : roi_peaks( roi ) )
    {
      auto np = make_shared<PeakDef>( *p );
      for( const PeakDef::CoefficientType c : { PeakDef::SkewPar0, PeakDef::SkewPar1, PeakDef::SkewPar2,
                                                PeakDef::SkewPar3, PeakDef::SkewPar4, PeakDef::SkewPar5 } )
        np->setFitFor( c, false );
      np->setFitFor( PeakDef::Sigma, false );
      input.push_back( np );
    }
    const bool roi_is_known = is_known && std::all_of( begin(roi.members), end(roi.members), [&]( const size_t i ){ return is_known( *peaks[i] ); } );
    vector<shared_ptr<const PeakDef>> fit;
    string failure = "no peaks returned";
    try
    {
      fit = roi_is_known ? fit_planned_roi( input, foreground, roi.choice.continuum, det_type, widths_are_known, cancel_flag, num_dropped, trace )
                              : PeakFitLM::fit_peaks_in_roi_LM( input, foreground, det_type, {}, cancel_flag );
    }catch( std::exception &e )
    {
      failure = e.what();
    }
    if( input.empty() )
      continue;    // the data refute all of its peaks
    if( fit.empty() )
    {
      num_failed += 1;
      string how;
      fit = linear_fallback_fit( input, foreground, roi.choice.lower, roi.choice.upper, roi.choice.continuum, false, how );
      trace.push_back( "policy refit: ROI fit failed (" + failure + "); "
                       + (fit.empty() ? string( "too few channels, peaks not delivered" ) : ("linear fit of " + how)) );
      if( fit.empty() )
        num_no_roi += roi.members.size();
    }
    for( const shared_ptr<const PeakDef> &p : fit )
    {
      if( !p || !(p->amplitude() > 0.0) )
      {
        num_dropped += 1;
        continue;
      }
      // The width and skew were held for this fit only: the peak goes out with the fit-for flags it came in
      //  with (of the member nearest it), so a later refit of the ROI fits them
      size_t nearest = roi.members.front();
      for( const size_t i : roi.members )
        nearest = (std::fabs( peaks[i]->mean() - p->mean() ) < std::fabs( peaks[nearest]->mean() - p->mean() )) ? i : nearest;
      auto out = make_shared<PeakDef>( *p );
      for( const PeakDef::CoefficientType c : { PeakDef::Sigma, PeakDef::SkewPar0, PeakDef::SkewPar1, PeakDef::SkewPar2,
                                                PeakDef::SkewPar3, PeakDef::SkewPar4, PeakDef::SkewPar5 } )
        out->setFitFor( c, peaks[nearest]->fitFor( c ) );
      if( roi_is_known )
      {
        for( const PeakDef::CoefficientType c : { PeakDef::Mean, PeakDef::GaussAmplitude } )
          out->setFitFor( c, true );
      }
      answer.push_back( out );
    }
  }//for( const Roi &roi : rois )

  string types;
  for( const auto &t : num_by_type )
    types += (types.empty() ? "" : ", ") + std::to_string( t.second ) + " " + t.first;
  char buffer[512];
  snprintf( buffer, sizeof(buffer), "policy refit: %zu planned peaks in %zu ROIs (%s; %zu joined a neighbour), %zu without a ROI,"
            " %zu ROI fits failed (linear fallback), %zu peaks fit to no area dropped",
            peaks.size(), rois.size(), types.c_str(), num_joined, num_no_roi, num_failed, num_dropped );
  trace.push_back( buffer );
  return answer;
}//refit_in_policy_rois(...)

shared_ptr<const SpecUtils::Measurement> recalibrated( const shared_ptr<const SpecUtils::Measurement> &meas,
                                                       const double offset, const double gain )
{
  if( !meas || !meas->energy_calibration() || !meas->energy_calibration()->valid() )
    return meas;
  const shared_ptr<const SpecUtils::EnergyCalibration> cal = meas->energy_calibration();
  const size_t nchannel = cal->num_channels();
  const auto corrected = [offset, gain]( const double e ) -> double { return (e - offset) / (1.0 + gain); };
  auto new_cal = make_shared<SpecUtils::EnergyCalibration>();
  switch( cal->type() )
  {
    case SpecUtils::EnergyCalType::Polynomial:
    case SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial:
    case SpecUtils::EnergyCalType::FullRangeFraction:
    {
      // Both forms are linear in their coefficients, so the map applies to the coefficients
      vector<float> c = cal->coefficients();
      for( size_t i = 0; i < c.size(); ++i )
        c[i] = static_cast<float>( (i == 0) ? corrected( c[i] ) : (c[i] / (1.0 + gain)) );
      if( cal->type() == SpecUtils::EnergyCalType::FullRangeFraction )
        new_cal->set_full_range_fraction( nchannel, c, cal->deviation_pairs() );
      else
        new_cal->set_polynomial( nchannel, c, cal->deviation_pairs() );
      break;
    }
    case SpecUtils::EnergyCalType::LowerChannelEdge:
    {
      vector<float> edges( begin(*cal->channel_energies()), end(*cal->channel_energies()) );
      for( float &e : edges )
        e = static_cast<float>( corrected( e ) );
      new_cal->set_lower_channel_energy( nchannel, std::move( edges ) );
      break;
    }
    case SpecUtils::EnergyCalType::InvalidEquationType:
      return meas;
  }//switch( cal->type() )
  auto answer = make_shared<SpecUtils::Measurement>( *meas );
  answer->set_energy_calibration( new_cal );
  return answer;
}//recalibrated(...)


CalibrationCorrection calibration_prepass( const shared_ptr<const SpecUtils::Measurement> &foreground,
                                           const vector<RelActCalcAuto::SrcVariant> &sources,
                                           const vector<shared_ptr<const PeakDef>> &input_search_peaks,
                                           const PeakFitUtils::CoarseResolutionType det_type,
                                           const shared_ptr<const DetectorPeakResponse> &drf )
{
  const vector<shared_ptr<const PeakDef>> auto_search_peaks = by_mean( input_search_peaks );
  CalibrationCorrection answer;
  if( !foreground || !foreground->energy_calibration() || !foreground->energy_calibration()->valid() )
    return answer;

  const double lo = foreground->gamma_energy_min(), hi = foreground->gamma_energy_max();
  double drf_ratio = 1.0;
  size_t drf_num_peaks = 0;
  const bool use_drf = drf_resolution_fits( drf, auto_search_peaks, drf_ratio, drf_num_peaks );
  const auto expected_fwhm = [use_drf, &drf, det_type]( const double e ) -> double {
    return std::max( 0.1, use_drf ? drf_fwhm( *drf, det_type, e )
                                  : FitPeaksForNuclides::detail::class_shape_fwhm( det_type, e ) );
  };

  // Anchors: well-measured search peaks (their energies as measured), and the widths they show
  vector<double> anchors;
  vector<pair<double,double>> width_ratios;  // ln(measured / expected), weight
  double sum_weight = 0.0;
  for( const shared_ptr<const PeakDef> &p : auto_search_peaks )
  {
    if( !p || !p->gausPeak() || (p->amplitudeUncert() <= 0.0) || (p->mean() < sk_cal_min_energy) )
      continue;
    const double z = p->amplitude() / p->amplitudeUncert();
    if( z < sk_cal_anchor_min_z )
      continue;
    anchors.push_back( p->mean() );
    if( p->fwhm() > 0.0 )
    {
      width_ratios.push_back( { std::log( p->fwhm() / expected_fwhm( p->mean() ) ), std::min( z, 100.0 ) } );
      sum_weight += width_ratios.back().second;
    }
  }
  if( anchors.size() < 2 )
  {
    answer.trace.push_back( "calibration pre-pass: fewer than two search peaks strong enough to anchor it" );
    return answer;
  }

  // A detector can resolve several times better than its class (a pixelated CZT): the weighted median width of its
  //  peaks, shrunk toward the class' for few of them, then says what "on a line" means.  Never wider: blends and
  //  Compton edges are.
  double width_scale = 1.0;
  std::sort( begin(width_ratios), end(width_ratios) );
  double cumulative = 0.0;
  for( const pair<double,double> &r : width_ratios )
  {
    cumulative += r.second;
    if( cumulative < 0.5*sum_weight )
      continue;
    const double n = static_cast<double>( width_ratios.size() );
    width_scale = std::clamp( std::exp( r.first * n / (n + 1.0) ), 0.15, 1.0 );
    break;
  }
  const WarpedSplineFit::FwhmFcn fwhm = [&expected_fwhm, width_scale]( const double e ) -> double {
    return std::max( 0.1, width_scale * expected_fwhm( std::max( e, 10.0 ) ) );
  };

  // The lines a strong peak can be, each with the chance that a given peak is it: a requested source's by how
  //  plainly it shows, relative to the source's strongest as it is, and to its strongest at or above the line (a
  //  shield takes a source's lower lines away: a shielded Se75's plainest are 572 and 618 keV, 1E-3 of its 265 keV
  //  and less); the background's; and a LaBr3 crystal's own La138 lines.
  struct Line { double energy, weight; };
  vector<Line> lines;
  // True energies the search can put a peak at
  const double true_lo = std::max( 5.0, (lo - sk_cal_max_offset) / (1.0 + sk_cal_max_gain) );
  const double true_hi = (hi + sk_cal_max_offset) / (1.0 - sk_cal_max_gain);
  {
    vector<string> unused_trace;
    const vector<SourceLine> source_lines = make_source_lines( sources, det_type, true_lo, true_hi, fwhm, unused_trace );
    const auto visibility = []( const double relative_yield ) -> double {
      return (relative_yield > 0.0) ? std::max( 0.0, 1.0 + std::log10( relative_yield )/sk_cal_visible_decades ) : 0.0;
    };
    // Where the peak of a line sits if its neighbours blend into it
    const auto blend_energy = [&source_lines, &fwhm]( const SourceLine &line ) -> double {
      double sum = 0.0, sum_energy = 0.0;
      for( const SourceLine &l : source_lines )
      {
        if( (l.source == line.source) && (std::fabs( l.energy - line.energy ) < fwhm( line.energy )) )
        {
          sum += l.yield;
          sum_energy += l.yield * l.energy;
        }
      }
      return sum_energy / sum;
    };
    double sum = 0.0;
    for( size_t s = 0; s < sources.size(); ++s )
    {
      double max_gamma = 0.0, max_xray = 0.0, max_above = 0.0;
      for( const SourceLine &l : source_lines )
      {
        if( l.source == s )
          (l.xray ? max_xray : max_gamma) = std::max( (l.xray ? max_xray : max_gamma), l.yield );
      }
      for( vector<SourceLine>::const_reverse_iterator l = source_lines.rbegin(); l != source_lines.rend(); ++l )
      {
        if( l->source != s )
          continue;
        if( !l->xray )
          max_above = std::max( max_above, l->yield );
        const double weight = l->xray ? visibility( l->yield / max_xray )
                                      : 0.5*(visibility( l->yield / max_gamma ) + visibility( l->yield / max_above ));
        if( !(weight > 0.0) )
          continue;
        // Lines about a FWHM apart may show as two peaks or as one
        lines.push_back( { l->energy, 0.5*weight } );
        lines.push_back( { blend_energy( *l ), 0.5*weight } );
        sum += weight;
      }
    }//for( size_t s = 0; s < sources.size(); ++s )
    const size_t num_source = lines.size();

    const bool labr = (det_type == PeakFitUtils::CoarseResolutionType::LaBr);
    double background_sum = 1.0;
    lines.push_back( { 511.0, 1.0 } );
    for( const KnownLine &k : sk_known_background )
    {
      const auto is_any_of = [&k]( const std::initializer_list<double> &energies ) -> bool {
        return std::any_of( begin(energies), end(energies), [&k]( const double e ){ return std::fabs( e - k.energy ) < 0.1; } );
      };
      double weight = is_any_of( { 1460.82, 2614.51 } ) ? sk_cal_background_plainest
                      : (is_any_of( { 609.31, 661.66, 1120.29, 1764.49 } ) ? 1.0 : sk_cal_background_minor);
      if( string(k.parent) == "La138" )
      {
        // Its Ba K x-rays are Cs137's as well (an instrument's own check source)
        const bool barium = (k.energy < 40.0);
        if( labr && (barium || (k.energy > 1400.0)) )
          weight = 2.0;
        else if( !labr && !barium )
          continue;
      }
      lines.push_back( { k.energy, weight } );
      background_sum += weight;
    }

    const double background_share = (sum > 0.0) ? sk_cal_background_share : 1.0;
    for( size_t i = 0; i < lines.size(); ++i )
      lines[i].weight *= (i < num_source) ? ((1.0 - background_share)/sum) : (background_share/background_sum);
  }

  // The density (per keV) of strong peaks over true energy, if all are on lines, and if all fall anywhere (evenly in FWHM)
  double num_fwhm = 0.0;
  for( double e = std::max( lo, sk_cal_min_energy ); e < hi; e += fwhm( e ) )
    num_fwhm += 1.0;
  num_fwhm = std::max( num_fwhm, 1.0 );
  const auto chance_density = [&fwhm, num_fwhm]( const double e ) -> double {
    return 1.0 / (num_fwhm * fwhm( e ));
  };
  // How far (sigma, keV) a peak sits from its line
  const auto line_sigma = [&fwhm]( const double e, const bool tail ) -> double {
    return std::sqrt( std::pow( (tail ? sk_cal_tail_fwhm : sk_cal_core_fwhm) * fwhm( e ), 2.0 )
                      + std::pow( sk_cal_nonlinearity * e, 2.0 ) + std::pow( sk_cal_min_sigma, 2.0 ) );
  };
  const double step = 0.5;  // keV
  vector<double> line_density( static_cast<size_t>( (true_hi - true_lo)/step ) + 2, 0.0 );
  for( const Line &l : lines )
  {
    for( const bool tail : { false, true } )
    {
      const double sigma = line_sigma( l.energy, tail );
      const double height = l.weight * (tail ? sk_cal_tail_share : (1.0 - sk_cal_tail_share)) / (sigma * std::sqrt( 2.0*PhysicalUnits::pi ));
      const double first = std::max( 0.0, std::ceil( (l.energy - 4.0*sigma - true_lo)/step ) );
      for( size_t i = static_cast<size_t>( first ); (i < line_density.size()) && ((true_lo + i*step) < (l.energy + 4.0*sigma)); ++i )
        line_density[i] += height * std::exp( -0.5*std::pow( (true_lo + i*step - l.energy)/sigma, 2.0 ) );
    }
  }
  // ... and ln of their mixtures: the list explains the spectrum, or lacks a source
  const double chance_shares[2] = { sk_cal_chance_share, sk_cal_poor_list_share };
  vector<array<double,2>> ln_density( line_density.size() );
  for( size_t i = 0; i < ln_density.size(); ++i )
  {
    for( size_t k = 0; k < 2; ++k )
      ln_density[i][k] = std::log( (1.0 - chance_shares[k])*line_density[i] + chance_shares[k]*chance_density( true_lo + i*step ) );
  }
  const auto table_index = [&line_density, true_lo, step]( const double e ) -> size_t {
    return static_cast<size_t>( std::clamp( std::round( (e - true_lo)/step ), 0.0, line_density.size() - 1.0 ) );
  };
  const auto on_line = [&]( const double e ) -> bool {
    return ((1.0 - sk_cal_chance_share) * line_density[table_index( e )]) > (sk_cal_chance_share * chance_density( e ));
  };

  // The probability of every map, measured energy = offset + (1 + gain) true energy, "no error" among them, given
  //  where the peaks are.  Over +-10 keV and +-8 % some map puts a couple of peaks on lines by chance: each such map
  //  is one of many, so it does not outweigh a calibration that is usually good.
  struct Map { double offset, gain, probability; };
  vector<Map> maps;
  {
    const auto gauss = []( const double x, const double sigma ){ return std::exp( -0.5*x*x/(sigma*sigma) ) / sigma; };
    const int num_gain = static_cast<int>( std::lround( sk_cal_max_gain / sk_cal_gain_step ) );
    const int num_offset = static_cast<int>( std::lround( sk_cal_max_offset / sk_cal_offset_step ) );
    maps.reserve( (2*num_gain + 1) * (2*num_offset + 1) );
    double best = -std::numeric_limits<double>::infinity();
    for( int i = -num_gain; i <= num_gain; ++i )
    {
      const double gain = i * sk_cal_gain_step;
      const double good = sk_cal_good_prob * gauss( gain, sk_cal_good_gain );
      const double drift = sk_cal_drift_prob * gauss( gain, sk_cal_bad_gain );
      const double bad = (1.0 - sk_cal_good_prob - sk_cal_drift_prob) * gauss( gain, sk_cal_bad_gain );
      for( int j = -num_offset; j <= num_offset; ++j )
      {
        const double offset = j * sk_cal_offset_step;
        array<double,2> ln_like{ std::log( 1.0 - sk_cal_poor_list_prob ), std::log( sk_cal_poor_list_prob ) };
        for( const double e : anchors )
        {
          const array<double,2> &d = ln_density[table_index( (e - offset)/(1.0 + gain) )];
          ln_like[0] += d[0];
          ln_like[1] += d[1];
        }
        const double larger = std::max( ln_like[0], ln_like[1] );
        const double ln_prob = std::log( (good + drift) * gauss( offset, sk_cal_good_offset ) + bad * gauss( offset, sk_cal_bad_offset ) )
                               + larger + std::log1p( std::exp( std::min( ln_like[0], ln_like[1] ) - larger ) );
        maps.push_back( { offset, gain, ln_prob } );
        best = std::max( best, ln_prob );
      }
    }
    // Only maps with a noticeable probability are kept, the most probable first
    maps.erase( std::remove_if( begin(maps), end(maps), [best]( const Map &m ){ return m.probability < (best - 12.0); } ), end(maps) );
    double sum = 0.0;
    for( Map &m : maps )
      sum += (m.probability = std::exp( m.probability - best ));
    for( Map &m : maps )
      m.probability /= sum;
    std::iter_swap( begin(maps), std::max_element( begin(maps), end(maps), []( const Map &a, const Map &b ){
      return a.probability < b.probability;
    } ) );
  }

  // The correction: the mean of the maps that agree with the most probable one, at the peaks it puts on lines
  double offset = maps.front().offset, gain = maps.front().gain;
  const auto miss = [&fwhm]( const Map &m, const double e, const double o, const double g ) -> double {
    return std::fabs( (m.offset - o) + (m.gain - g)*e ) / fwhm( e );  // of a line at true energy e, in FWHM
  };
  vector<double> matched;  // true energies, under the correction, of the anchors on a line
  for( int round = 0; round < 2; ++round )
  {
    matched.clear();
    for( const double e : anchors )
    {
      if( on_line( (e - offset)/(1.0 + gain) ) )
        matched.push_back( (e - offset)/(1.0 + gain) );
    }
    double sum = 0.0, sum_offset = 0.0, sum_gain = 0.0;
    for( const Map &m : maps )
    {
      const bool agrees = std::all_of( begin(matched), end(matched), [&]( const double e ){
        return miss( m, e, offset, gain ) < sk_cal_same_map_fwhm;
      } );
      if( !agrees )
        continue;
      sum += m.probability;
      sum_offset += m.probability * m.offset;
      sum_gain += m.probability * m.gain;
    }
    if( sum > 0.0 )
    {
      offset = sum_offset / sum;
      gain = sum_gain / sum;
    }
  }//for( int round = 0; round < 2; ++round )

  // What keeping the calibration, and correcting it, are expected to cost over all the maps: the matched lines lost
  //  (each by the square of how far off it is, up to all of it at sk_cal_harm_fwhm)
  double harm_kept = 0.0, harm_corrected = 0.0, max_move = 0.0;
  for( const double e : matched )
  {
    for( const Map &m : maps )
    {
      const double weight = m.probability / matched.size();
      harm_kept += weight * std::min( 1.0, std::pow( miss( m, e, 0.0, 0.0 )/sk_cal_harm_fwhm, 2.0 ) );
      harm_corrected += weight * std::min( 1.0, std::pow( miss( m, e, offset, gain )/sk_cal_harm_fwhm, 2.0 ) );
    }
    max_move = std::max( max_move, std::fabs( offset + gain*e )/fwhm( e ) );
  }

  char buffer[320];
  snprintf( buffer, sizeof(buffer), "calibration pre-pass: %zu anchors, %zu on a line as calibrated, %zu after"
            " offset %+.2f keV and gain %+.2f %% (moves lines up to %.2f FWHM; expected harm %.3f -> %.3f; widths %.2f of the"
            " expected)", anchors.size(), static_cast<size_t>( std::count_if( begin(anchors), end(anchors), on_line ) ),
            matched.size(), offset, 100.0*gain, max_move, harm_kept, harm_corrected, width_scale );
  answer.trace.push_back( buffer );
  string pair_list = "calibration pre-pass pairs (measured->line keV):";
  for( const double e : matched )
  {
    const vector<Line>::const_iterator nearest = std::min_element( begin(lines), end(lines), [e]( const Line &a, const Line &b ){
      return std::fabs( a.energy - e ) < std::fabs( b.energy - e );
    } );
    snprintf( buffer, sizeof(buffer), " %.1f->%.1f", offset + (1.0 + gain)*e, nearest->energy );
    pair_list += buffer;
  }
  answer.trace.push_back( pair_list );
  answer.num_anchors = matched.size();

  // Smaller moves are the planner's own centroid shifts to take (and leave a well-calibrated spectrum exactly as it
  //  was); one matched peak could as well be another line
  if( (matched.size() < 2) || (max_move < sk_cal_min_move_fwhm) || (harm_corrected > sk_cal_max_harm_ratio*harm_kept) )
  {
    answer.trace.push_back( "calibration pre-pass: calibration kept" );
    return answer;
  }

  // The maps' mean leans toward no offset.  Where peaks enough to tell an offset from a gain plainly call for one, least
  //  squares on them finds it.  Each peak aims at the lines it can be under the mean map, weighted by how probably it is
  //  each (so a blend's peak aims between its lines) and how closely it would sit on it.
  if( (matched.size() >= 3) && (matched.back() >= sk_cal_min_span_for_offset*matched.front()) )
  {
    struct Aim { double measured, line, weight; };
    vector<Aim> aims;
    double sw = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
    for( const double e : matched )
    {
      double sum = 0.0, w = 0.0, wx = 0.0;
      for( const Line &l : lines )
      {
        for( const bool tail : { false, true } )
        {
          const double sigma = line_sigma( l.energy, tail ), pull = (e - l.energy)/sigma;
          if( std::fabs( pull ) > 4.0 )
            continue;
          const double p = l.weight * (tail ? sk_cal_tail_share : (1.0 - sk_cal_tail_share)) * std::exp( -0.5*pull*pull ) / sigma;
          sum += p;
          w += p / (sigma*sigma);
          wx += p * l.energy / (sigma*sigma);
        }
      }
      if( !(w > 0.0) )
        continue;
      const Aim a{ offset + (1.0 + gain)*e, wx/w, w/sum };
      aims.push_back( a );
      sw += a.weight;
      sx += a.weight * a.line;
      sy += a.weight * a.measured;
      sxx += a.weight * a.line * a.line;
      sxy += a.weight * a.line * a.measured;
    }//for( const double e : matched )

    const double det = sw*sxx - sx*sx;
    const double slope = (det > 0.0) ? ((sw*sxy - sx*sy)/det) : 1.0;
    const double fit_gain = slope - 1.0, fit_offset = (det > 0.0) ? ((sy - slope*sx)/sw) : 0.0;
    const auto scatter = [&aims]( const double o, const double g ) -> double {
      double sum = 0.0;
      for( const Aim &a : aims )
        sum += a.weight * std::pow( a.measured - o - (1.0 + g)*a.line, 2.0 );
      return sum;
    };
    const bool usable = (aims.size() >= 3) && (det > 0.0)
                        && (std::fabs( fit_offset ) <= sk_cal_max_offset) && (std::fabs( fit_gain ) <= sk_cal_max_gain)
                        && std::all_of( begin(matched), end(matched), [&]( const double e ){
      return miss( Map{ fit_offset, fit_gain, 0.0 }, e, offset, gain ) < sk_cal_same_map_fwhm;
    } );
    // One more parameter always cuts the scatter, by chance alone as well
    const double num_free = std::max( 1.0, static_cast<double>( aims.size() ) - 2.0 );
    const double t = boost::math::quantile( boost::math::students_t( num_free ), 0.5*(1.0 + sk_cal_offset_confidence) );
    if( usable && ((scatter( fit_offset, fit_gain )*(1.0 + t*t/num_free)) < scatter( offset, gain )) )
    {
      offset = fit_offset;
      gain = fit_gain;
      snprintf( buffer, sizeof(buffer), "calibration pre-pass: refined to offset %+.2f keV and gain %+.2f %%", offset, 100.0*gain );
      answer.trace.push_back( buffer );
    }
  }//if( enough matched peaks to fit an offset and a gain )
  answer.applied = true;
  answer.offset = offset;
  answer.gain = gain;
  return answer;
}//calibration_prepass(...)

}//namespace JointPeakPlanner
