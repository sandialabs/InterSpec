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
#include <deque>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <cstdio>
#include <limits>
#include <optional>
#include <algorithm>
#include <stdexcept>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/MakeDrfSumming.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;

namespace
{
  typedef GammaInteractionCalc::ShieldingSourceChi2Fcn Chi2Fcn;

  /** The Activity/Shielding fit of one calibration spectrum, as #summingFactors makes it. */
  struct SpectrumFit
  {
    /** Empty if the fit was made; else why not. */
    string error;

    /** Indices, into SampleInput::peaks, of the lines the fit used (its source peaks). */
    vector<size_t> linePeaks;

    /** The number of sum peaks the fit was given. */
    size_t numSumPeaks = 0;

    shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results;
  };//struct SpectrumFit


  /** Whether two sources are at the same place, behind the same shielding - so the spectrum can be fit
   as one point source of their nuclides. */
  bool same_setup( const MakeDrfCalc::CalSource &a, const MakeDrfCalc::CalSource &b )
  {
    const auto close = []( const double x, const double y ){
      return fabs( x - y ) <= 1.0E-6 * std::max( fabs(x), fabs(y) );
    };
    return close( a.distance, b.distance )
           && (a.shieldMaterial == b.shieldMaterial)
           && close( a.shieldThickness, b.shieldThickness )
           && close( a.shieldAtomicNumber, b.shieldAtomicNumber )
           && close( a.shieldArealDensity, b.shieldArealDensity );
  }//same_setup(...)


  /** The shielding of a calibration source, as the Activity/Shielding fit takes it; empty for none. */
  vector<ShieldingSourceFitCalc::ShieldingInfo> source_shielding( const MakeDrfCalc::CalSource &src )
  {
    vector<ShieldingSourceFitCalc::ShieldingInfo> answer;
    ShieldingSourceFitCalc::ShieldingInfo shield;
    shield.m_forFitting = true;
    shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
    shield.m_dimensions[0] = shield.m_dimensions[1] = shield.m_dimensions[2] = 0.0;

    if( src.shieldMaterial && (src.shieldThickness > 0.0) )
    {
      shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shield.m_isGenericMaterial = false;
      shield.m_material = src.shieldMaterial;
      shield.m_dimensions[0] = src.shieldThickness;
      answer.push_back( shield );
    }else if( !src.shieldMaterial && (src.shieldAtomicNumber >= 1.0) && (src.shieldArealDensity > 0.0) )
    {
      shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
      shield.m_isGenericMaterial = true;
      shield.m_material = nullptr;
      shield.m_dimensions[0] = src.shieldAtomicNumber;
      shield.m_dimensions[1] = src.shieldArealDensity;
      answer.push_back( shield );
    }

    return answer;
  }//source_shielding(...)


  /** Fits `spec` as a point source of its nuclides (activities free, ages fixed), correcting for
   cascade summing, and - if `random_sum` - for random summing with the resolving time fit to the
   spectrum's sum peaks (`fit_time`, if it has any) or `tau`. */
  SpectrumFit fit_spectrum( const MakeDrfCalc::SummingSpectrum &spec,
                            const shared_ptr<const DetectorPeakResponse> &drf,
                            const bool air_attenuation, const bool random_sum,
                            const bool fit_time, const double tau )
  {
    SpectrumFit answer;
    const MakeDrfCalc::SampleInput &input = spec.input;

    if( !spec.spectrum || !(spec.spectrum->live_time() > 0.0f) )
    {
      answer.error = "it has no spectrum with a live time";
      return answer;
    }

    // The usable sources with a nuclide: all at one place, behind the same shielding, each nuclide once
    vector<size_t> nuc_sources;
    for( size_t i = 0; i < input.sources.size(); ++i )
    {
      const MakeDrfCalc::CalSource &src = input.sources[i];
      if( !src.usable || !src.nuclide )
        continue;

      for( const size_t j : nuc_sources )
      {
        if( input.sources[j].nuclide == src.nuclide )
        {
          answer.error = "it has more than one " + src.nuclide->symbol + " source";
          return answer;
        }
        if( !same_setup( input.sources[j], src ) )
        {
          answer.error = "its sources are not all at the same distance, with the same shielding";
          return answer;
        }
      }//for( const size_t j : nuc_sources )

      nuc_sources.push_back( i );
    }//for( size_t i = 0; i < input.sources.size(); ++i )

    if( nuc_sources.empty() )
    {
      answer.error = "it has no source with a nuclide";
      return answer;
    }

    const MakeDrfCalc::CalSource &setup = input.sources[nuc_sources.front()];
    if( !(setup.distance > 0.0) )
    {
      answer.error = "its sources have no distance";
      return answer;
    }

    // Every peak of the spectrum (each gamma line counts toward the nearest fit peak, and random sums
    //  come from all of them); the lines used are the source peaks assigned one of their source's
    //  gammas, and the sum peaks are used to fit the resolving time.
    std::deque<shared_ptr<const PeakDef>> peaks;
    set<const SandiaDecay::Nuclide *> fit_nuclides;
    for( size_t i = 0; i < input.peaks.size(); ++i )
    {
      const MakeDrfCalc::SamplePeak &sp = input.peaks[i];
      if( !sp.peak )
        continue;

      auto peak = make_shared<PeakDef>( *sp.peak );
      peak->useForShieldingSourceFit( false );

      const MakeDrfCalc::CalSource * const src = ((sp.source >= 0) && (static_cast<size_t>(sp.source) < input.sources.size()))
                                                 ? &input.sources[static_cast<size_t>(sp.source)] : nullptr;
      if( src && src->usable && src->nuclide && (peak->parentNuclide() == src->nuclide) && peak->nuclearTransition() )
      {
        peak->useForShieldingSourceFit( true );
        if( peak->useForShieldingSourceFit() )  //it also needs a gamma (or x-ray) of the nuclide assigned
        {
          answer.linePeaks.push_back( i );
          fit_nuclides.insert( src->nuclide );
        }else
        {
          peak->useForShieldingSourceFit( false );
        }
      }else if( random_sum && fit_time && peak->isSumPeak() )
      {
        peak->useForShieldingSourceFit( true );
        answer.numSumPeaks += 1;
      }

      peaks.push_back( peak );
    }//for( size_t i = 0; i < input.peaks.size(); ++i )

    if( answer.linePeaks.empty() )
    {
      answer.error = "none of its source peaks is assigned a gamma of its source";
      return answer;
    }

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.multiple_nucs_contribute_to_peaks = true;
    options.attenuate_for_air = air_attenuation;
    options.background_peak_subtract = false;
    options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    options.photopeak_cluster_sigma = MakeDrfCalc::sm_photopeakClusterSigma;
    options.correct_for_cascade_summing = true;
    options.random_sum.enabled = random_sum;
    options.random_sum.fit_time = fit_time;
    options.random_sum.resolving_time = tau;

    // Only the nuclides with a line in the fit can be its sources (the fit takes them from the peaks)
    vector<ShieldingSourceFitCalc::SourceFitDef> sources;
    const double real_time = spec.spectrum->real_time();
    for( const size_t i : nuc_sources )
    {
      const MakeDrfCalc::CalSource &cs = input.sources[i];
      if( !fit_nuclides.count( cs.nuclide ) )
        continue;

      ShieldingSourceFitCalc::SourceFitDef src;
      src.nuclide = cs.nuclide;
      src.activity = cs.activity;
      src.fitActivity = true;
      src.age = std::max( 0.0, cs.age );
      src.fitAge = false;
      src.ageDefiningNuc = nullptr;
      src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
      sources.push_back( src );

      // As MakeDrfCalc::samplePoints decides it (only the activity, which is fit, depends on it)
      if( real_time > MakeDrfCalc::sm_decayDuringMeasFraction * cs.nuclide->halfLife )
        options.account_for_decay_during_meas = true;
    }//for( const size_t i : nuc_sources )

    Chi2Fcn::ShieldSourceInput fit_input;
    fit_input.config.distance = setup.distance;
    fit_input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    fit_input.config.shieldings = source_shielding( setup );
    fit_input.config.sources = sources;
    fit_input.config.options = options;
    fit_input.detector = drf;
    fit_input.foreground = spec.spectrum;
    fit_input.foreground_peaks = peaks;
    fit_input.supplemental_options.compute = false;

    try
    {
      const pair<shared_ptr<Chi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars = Chi2Fcn::create( fit_input );

      auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
      auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
      ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                         make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                         progress, [](){}, results, [](){} );

      if( (results->successful != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final)
          || !results->peak_calc_details )
      {
        answer.error = "the activity fit failed"
                       + (results->errormsgs.empty() ? string() : (": " + results->errormsgs.front()));
        return answer;
      }

      answer.results = results;
    }catch( std::exception &e )
    {
      answer.error = string("the activity fit failed: ") + e.what();
    }//try / catch

    return answer;
  }//fit_spectrum(...)


  /** The summing factor F = c L / (1 - tau f(x) r) of a line with cascade factor `c` and random sum-in
   per unit resolving time `r` (over its peak's area), in a spectrum recorded at `rate` counts per live
   second; `loss` gets L = exp(-2x).  See MeasuredEffPoint::pileupRate.  Infinite if the random sum-in
   would be the whole peak. */
  double summing_factor( const double c, const double rate, const double r, const double tau, double &loss )
  {
    const bool random = (tau > 0.0) && (rate > 0.0);
    const double x = random ? SumPeakUtils::pileup_tau_true_rate( tau * rate ) : 0.0;
    loss = exp( -2.0 * x );
    const double sum_in_frac = random ? (tau * SumPeakUtils::pileup_sum_in_factor( x ) * r) : 0.0;
    return (sum_in_frac < 1.0) ? (c * loss / (1.0 - sum_in_frac)) : std::numeric_limits<double>::infinity();
  }//summing_factor(...)
}//namespace


namespace MakeDrfCalc
{

bool SummingOptions::operator==( const SummingOptions &rhs ) const
{
  return (enabled == rhs.enabled) && (fitResolvingTime == rhs.fitResolvingTime)
         && (resolvingTime == rhs.resolvingTime);
}//SummingOptions::operator==


std::string whyNoSummingCorrection( const std::shared_ptr<const DetectorPeakResponse> &drf )
{
  if( !drf || !drf->isValid() )
    return "there is no detector response yet";

  if( drf->isFixedGeometry() )
    return "it is only made for sources at a distance, not a fixed-geometry efficiency";

  if( !GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( drf ) )
    return "it needs the detector's total efficiency, which only a Monte Carlo response of its full"
           " geometry has (a quick one is enough)";

  return "";
}//whyNoSummingCorrection(...)


SummingResult summingFactors( const std::vector<SummingSpectrum> &spectra,
                              const std::shared_ptr<const DetectorPeakResponse> &drf,
                              const SummingOptions &options,
                              const bool airAttenuation )
{
  const string why_not = whyNoSummingCorrection( drf );
  if( !why_not.empty() )
    throw runtime_error( "Summing corrections can not be computed: " + why_not + "." );

  const double us = 1.0E-6 * PhysicalUnits::second;

  SummingResult answer;
  answer.factors.resize( spectra.size() );
  for( size_t i = 0; i < spectra.size(); ++i )
    answer.factors[i].resize( spectra[i].input.peaks.size() );

  // A spectrum none of whose peaks is for a source (e.g., one whose peaks are all left out) needs no
  //  factors, and can give no resolving time either
  const auto has_source_peak = []( const SummingSpectrum &spec ) -> bool {
    return std::any_of( begin(spec.input.peaks), end(spec.input.peaks),
                        [&spec]( const SamplePeak &p ){
                          return p.peak && (p.source >= 0) && (static_cast<size_t>(p.source) < spec.input.sources.size())
                                 && spec.input.sources[static_cast<size_t>(p.source)].usable;
                        } );
  };

  // The resolving time: one for the detector, fit to the sum peaks of every spectrum that has some.
  const auto has_sum_peak = [&has_source_peak]( const SummingSpectrum &spec ) -> bool {
    return has_source_peak( spec )
           && std::any_of( begin(spec.input.peaks), end(spec.input.peaks),
                           []( const SamplePeak &p ){ return p.peak && p.peak->isSumPeak(); } );
  };

  double tau = (options.resolvingTime > 0.0) ? options.resolvingTime : 0.0;
  if( options.fitResolvingTime )
  {
    double sum_w = 0.0, sum_wt = 0.0;
    bool any_sum_peaks = false;
    for( const SummingSpectrum &spec : spectra )
    {
      if( !has_sum_peak( spec ) )
        continue;
      any_sum_peaks = true;

      const SpectrumFit fit = fit_spectrum( spec, drf, airAttenuation, true, true, tau );
      if( !fit.error.empty() )
      {
        answer.warnings.push_back( spec.label + ": its sum peaks were not used for the resolving time, as "
                                   + fit.error + "." );
        continue;
      }

      const shared_ptr<ShieldingSourceFitCalc::ModelFitResults> &results = fit.results;
      if( !results->random_sum || !results->random_sum->time_was_fit )
      {
        string why = "none of them could be used";
        if( results->random_sum && !results->random_sum->notes.empty() )
          why += " (" + results->random_sum->notes.front() + ")";
        answer.warnings.push_back( spec.label + ": its sum peaks were not used for the resolving time: "
                                   + why + "." );
        continue;
      }

      const ShieldingSourceFitCalc::RandomSumResults &rs = *results->random_sum;
      if( !(rs.resolving_time_uncert > 0.0) || !std::isfinite(rs.resolving_time_uncert) )
      {
        answer.warnings.push_back( spec.label + ": the resolving time its sum peaks give has no"
                                   " uncertainty, so it was not used." );
        continue;
      }

      const double w = 1.0 / (rs.resolving_time_uncert * rs.resolving_time_uncert);
      sum_w += w;
      sum_wt += w * rs.resolving_time;
      answer.numSumPeaks += rs.sum_peaks.size();
      answer.numSumPeakSpectra += 1;
      for( const string &note : rs.notes )
        answer.warnings.push_back( spec.label + ": " + note );
    }//for( const SummingSpectrum &spec : spectra )

    if( sum_w > 0.0 )
    {
      tau = std::max( 0.0, sum_wt / sum_w );
      answer.resolvingTimeFit = true;
      answer.resolvingTimeUncert = 1.0 / sqrt( sum_w );
    }else if( any_sum_peaks && (tau > 0.0) )
    {
      // (with no sum peaks at all, the entered time is simply what there is to use)
      answer.warnings.push_back( "No sum peak gave a resolving time, so the entered "
                                 + SpecUtils::printCompact( tau / us, 4 ) + " us was used." );
    }
  }//if( options.fitResolvingTime )

  // No resolving time (it is optional): only cascade summing is corrected for, which a resolving time
  //  of zero says
  const bool random_sum = (tau > 0.0);
  answer.resolvingTime = random_sum ? tau : 0.0;

  // The factors, every spectrum with the one resolving time
  bool any_factor = false;
  for( size_t spec_index = 0; spec_index < spectra.size(); ++spec_index )
  {
    const SummingSpectrum &spec = spectra[spec_index];
    const SampleInput &input = spec.input;
    vector<SummingFactor> &factors = answer.factors[spec_index];
    if( !has_source_peak( spec ) )
      continue;

    const double live_time = spec.spectrum ? spec.spectrum->live_time() : 0.0;
    const double rate = (live_time > 0.0) ? (spec.spectrum->gamma_count_sum() / live_time) : 0.0;

    // A resolving time longer than this spectrum's dead time per count allows is impossible (an
    //  Activity/Shielding fit would use that limit instead); used as given, so the correction stays
    //  one that can be redone for another time, but said.
    if( random_sum && spec.spectrum )
    {
      const std::optional<double> upper = SumPeakUtils::tau_upper_bound( live_time, spec.spectrum->real_time(),
                                                                         spec.spectrum->gamma_count_sum() );
      if( upper && (tau > *upper) )
        answer.warnings.push_back( spec.label + ": the resolving time, " + SpecUtils::printCompact( tau / us, 4 )
                                   + " us, is longer than the " + SpecUtils::printCompact( *upper / us, 3 )
                                   + " us its dead time and count rate allow; check it." );
    }//if( random_sum && spec.spectrum )

    // The peaks random sums come from: all of the spectrum's (as the activity fit takes them)
    vector<shared_ptr<const PeakDef>> all_peaks;
    for( const SamplePeak &sp : input.peaks )
    {
      if( sp.peak )
        all_peaks.push_back( sp.peak );
    }

    const SpectrumFit fit = fit_spectrum( spec, drf, airAttenuation, random_sum, false, tau );
    if( !fit.error.empty() )
      answer.warnings.push_back( spec.label + ": cascade summing was not corrected for, as " + fit.error
                                 + (random_sum ? " (only random summing was)." : ".") );

    for( size_t peak_index = 0; peak_index < input.peaks.size(); ++peak_index )
    {
      const SamplePeak &sp = input.peaks[peak_index];
      if( !sp.peak || (sp.source < 0) || (static_cast<size_t>(sp.source) >= input.sources.size())
          || !input.sources[static_cast<size_t>(sp.source)].usable )
        continue;

      const PeakDef &peak = *sp.peak;
      SummingFactor &factor = factors[peak_index];
      factor = SummingFactor();
      factor.pileupRate = rate;

      // Random sums put tau K counts into the peak, K as the activity fit has it (from the observed
      //  peaks).  So of the area A the point's efficiency came from, the line alone gives the fraction
      //  1 - tau f(x) K/A, less its summing (c_net) and pile-up (L) losses: F = c_net L / (1 - tau f(x)
      //  K/A).  Nothing in it depends on the fit's activities, so it can be redone exactly for another
      //  resolving time, for which K/A is kept even without one now (see recorrectForResolvingTime).
      const double area = ((peak_index < spec.netAreas.size()) && (spec.netAreas[peak_index] > 0.0))
                          ? spec.netAreas[peak_index] : peak.peakArea();
      if( (live_time > 0.0) && (area > 0.0) )
      {
        const double fwhm = peak.gausPeak() ? peak.fwhm() : 0.5*peak.roiWidth();
        const double k = SumPeakUtils::random_sum_k( peak.mean(), SumPeakUtils::sum_match_tolerance( fwhm ),
                                                     all_peaks, live_time );
        factor.randomSumInPerTau = k / area;
      }

      // The cascade part: from the activity fit's calculation for the line (its log has one entry per
      //  fit peak, at its mean)
      const GammaInteractionCalc::PeakDetail *detail = nullptr;
      if( fit.error.empty()
          && (std::find( begin(fit.linePeaks), end(fit.linePeaks), peak_index ) != end(fit.linePeaks)) )
      {
        for( const GammaInteractionCalc::PeakDetail &pd : *fit.results->peak_calc_details )
        {
          if( !pd.isSumPeak && (fabs( pd.energy - peak.mean() ) < 1.0E-3) )
          {
            detail = &pd;
            break;
          }
        }
      }//if( the peak is a line of the fit )

      if( detail && detail->cascadeCorrApplied )
      {
        factor.cascadeComputed = true;
        factor.cascadeOut = detail->cascadeSummingOut;
        factor.cascadeIn = detail->cascadeSummingIn;
      }else if( fit.error.empty() && input.sources[static_cast<size_t>(sp.source)].nuclide )
      {
        char buffer[160];
        snprintf( buffer, sizeof(buffer), ": cascade summing is not corrected for in the %.2f keV peak, as %s",
                  peak.mean(), (detail ? "it could not be computed for it."
                                       : "it is not a gamma or x-ray of its source the activity fit can use.") );
        answer.warnings.push_back( spec.label + buffer );
      }

      const double c_net = factor.cascadeFactor();
      factor.factor = summing_factor( c_net, rate, factor.randomSumInPerTau, tau, factor.pileupLoss );
      factor.randomSumIn = factor.factor - c_net * factor.pileupLoss;

      if( !(factor.factor > 0.0) || !std::isfinite(factor.factor) )
      {
        char buffer[128];
        snprintf( buffer, sizeof(buffer), "the %.2f keV peak's summing factor came out as %g", peak.mean(), factor.factor );
        answer.warnings.push_back( spec.label + ": " + buffer + ", so it was not corrected." );
        factor = SummingFactor();
        continue;
      }

      factor.computed = factor.cascadeComputed || (factor.factor != 1.0);
      any_factor = any_factor || factor.computed;
    }//for( size_t peak_index = 0; peak_index < input.peaks.size(); ++peak_index )
  }//for( size_t spec_index = 0; spec_index < spectra.size(); ++spec_index )

  // The range of the factors
  if( any_factor )
  {
    answer.minFactor = std::numeric_limits<double>::max();
    answer.maxFactor = -std::numeric_limits<double>::max();
    for( const vector<SummingFactor> &spec_factors : answer.factors )
    {
      for( const SummingFactor &f : spec_factors )
      {
        if( !f.computed )
          continue;
        answer.minFactor = std::min( answer.minFactor, f.factor );
        answer.maxFactor = std::max( answer.maxFactor, f.factor );
      }
    }
  }//if( any_factor )

  return answer;
}//summingFactors(...)


std::shared_ptr<const DetectorPeakResponse> summingDrf( const MeasuredDrfPoints &points,
                                                        const GeometryChoice &geom,
                                                        const FitResults &fit,
                                                        const std::shared_ptr<const ceelo::DetectorResponse> &mcResponse )
{
  shared_ptr<ceelo::DetectorResponse> response = std::const_pointer_cast<ceelo::DetectorResponse>( mcResponse );  //only read
  if( response && response->grounding.empty() )
  {
    const vector<ceelo::GroundingPoint> ground_pts = CeeLoUtils::groundingPoints( points.points() );
    if( !ground_pts.empty() )
    {
      response = ceelo::DetectorResponse::from_xml_string( response->to_xml_string() );
      if( !response )
        throw runtime_error( "summingDrf: could not copy the Monte Carlo response" );
      response->efficiency_scale = geom.efficiencyMultiple;
      CeeLoUtils::groundResponseToFacePoints( *response, ground_pts, /*curve_derived=*/false,
                                              CeeLoUtils::measuredPointGroundingOptions() );
    }
  }//if( a response not corrected to the points )

  return assembleDrf( "summing", "", points, geom, fit, response );
}//summingDrf(...)


bool summingSecondPassWanted( const SummingResult &result )
{
  double max_out = 0.0, max_dev = 0.0;
  for( const vector<SummingFactor> &spec_factors : result.factors )
  {
    for( const SummingFactor &f : spec_factors )
    {
      if( !f.computed )
        continue;
      if( f.cascadeComputed )
        max_out = std::max( max_out, 1.0 - f.cascadeOut );
      max_dev = std::max( max_dev, fabs( 1.0 - f.factor ) );
    }
  }//for( const vector<SummingFactor> &spec_factors : result.factors )

  return (max_out * max_dev) > 1.0E-4;
}//summingSecondPassWanted(...)


void applySummingFactor( MeasuredEffPoint &point, const SummingFactor &factor )
{
  // What a later resolving time needs, even for a point with nothing to correct now
  if( factor.pileupRate > 0.0 )
  {
    point.pileupRate = static_cast<float>( factor.pileupRate );
    point.randomSumInPerTau = static_cast<float>( factor.randomSumInPerTau );
  }

  if( !factor.computed || !(factor.factor > 0.0) )
    return;

  point.efficiency = static_cast<float>( point.efficiency / factor.factor );
  point.summingFactor = static_cast<float>( factor.factor );
  point.cascadeFactor = static_cast<float>( factor.cascadeFactor() );
  point.pileupLoss = static_cast<float>( factor.pileupLoss );
}//applySummingFactor(...)


size_t recorrectForResolvingTime( std::vector<MeasuredEffPoint> &points, const double tau )
{
  if( !(tau >= 0.0) || !std::isfinite(tau) )
    throw runtime_error( "Invalid resolving time." );

  vector<MeasuredEffPoint> answer = points;
  size_t ncorrected = 0;
  for( MeasuredEffPoint &p : answer )
  {
    if( !p.summingCorrected() )
      continue;

    if( !(p.pileupRate > 0.0f) )
      throw runtime_error( "The summing correction of the " + SpecUtils::printCompact( p.energy, 6 )
                           + " keV point did not record its spectrum's count rate, so it can not be"
                           " redone for another resolving time." );

    double loss = 1.0;
    const double factor = summing_factor( p.cascadeFactor, p.pileupRate, p.randomSumInPerTau, tau, loss );
    const double old_factor = p.summingFactor;
    if( !(factor > 0.0) || !std::isfinite(factor) || !(old_factor > 0.0) )
      throw runtime_error( "The summing correction of the " + SpecUtils::printCompact( p.energy, 6 )
                           + " keV point can not be redone for this resolving time." );

    p.efficiency = static_cast<float>( p.efficiency * old_factor / factor );
    p.summingFactor = static_cast<float>( factor );
    p.pileupLoss = static_cast<float>( loss );
    ncorrected += 1;
  }//for( MeasuredEffPoint &p : answer )

  points.swap( answer );
  return ncorrected;
}//recorrectForResolvingTime(...)

}//namespace MakeDrfCalc
