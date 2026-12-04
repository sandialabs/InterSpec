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

/* Holds the Activity/Shielding fit's summing corrections (cascade and random/pile-up) to real data:
 the JRC open-data point sources on a 45% coaxial HPGe at 205, 105, and "60" mm (Travar et al.,
 Appl. Radiat. Isot. 236 (2026) 112783), as characterized in InterSpec - an N42 file with the
 user's peak fits and the sources as item records, and a detector response with total efficiency.

 Neither file is in the repository; pass --n42=<file> and --drf=<drf.xml> (the
 INTERSPEC_JRC_SUMMING_N42 / INTERSPEC_JRC_SUMMING_DRF CMake variables do, with
 INTERSPEC_ENABLE_JRC_SUMMING_TEST on).  Without them the test passes, having done nothing.

 The file's sum peaks were not fit consistently, so before fitting, in memory only: the sum peaks
 that were given a source are relabelled, the rest tagged (SumPeakUtils), sum peaks whose area
 uncertainty is far beyond counting statistics refit, and clearly present but unfit sum peaks fit.

 The "60 mm" distance is not what it is labelled (activities come out 9-18% high), so it is used only
 where the distance cancels.  What it holds the fit to:
 - The resolving time is fit from the random-only sum peaks, and lies in the range seen by hand for
   this MCA (Cs-137 0.50-0.75 us, consistent over distance; Am-241 0.35-0.60 us; Ba-133 0.45-0.75 us).
 - Eu-152's lines from its EC (Sm-152) and beta- (Gd-152) branches are never emitted in the same
   decay, so their sums (466 keV = 121.8 + 344.3, 1752 keV = 344.3 + 1408.0) are purely random and
   the resolving time is fit from them too.  Where every sum peak also holds a cascade sum (Na-22),
   the resolving time is not fit.
 - Every sum peak is predicted within 4 sigma.
 - The line-to-line spread of observed/predicted for Ba-133 and Eu-152 is smaller with both
   corrections, at 105 mm and "60 mm".
 - The 105 mm / 205 mm activity ratios of Ba-133, Cs-137, Co-60, and Eu-152 agree more closely with
   both corrections (they spread by 1% without them).
 */

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE test_JrcSumming_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;
using GammaInteractionCalc::ShieldingSourceChi2Fcn;

namespace
{
const double us = 1.0E-6 * PhysicalUnits::second;

/** The value of the `--name=value` argument of the test, or empty. */
string test_argument( const string &name )
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string value;
  const string prefix = "--" + name + "=";
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, prefix ) )
      value = arg.substr( prefix.size() );
  }
  SpecUtils::ireplace_all( value, "%20", " " );

  return value;
}//test_argument(...)


void set_data_dir()
{
  string datadir = test_argument( "datadir" );
  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//set_data_dir()


/** Relabels, as sum peaks, the file's sum peaks that were given a source (Ba-133 437 keV as an
 Eu-152 double escape, Am-241 119 keV as an x-ray), then tags the unassigned ones. */
size_t tag_sum_peaks( vector<PeakDef> &peaks, const SandiaDecay::Nuclide *nuc, const SpecUtils::Measurement &m )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  size_t nchanged = 0;
  for( PeakDef &p : peaks )
  {
    if( p.isSumPeak() )
      continue;

    if( (nuc == db->nuclide("Ba133")) && (fabs(p.mean() - 437.0) < 0.6) )
      p.setSumPeak( 80.9979f, 356.0129f, nuc );
    else if( (nuc == db->nuclide("Am241")) && (fabs(p.mean() - 119.0) < 0.6) )
      p.setSumPeak( 59.5409f, 59.5409f, nuc );
    else if( (nuc == db->nuclide("Eu152")) && (fabs(p.mean() - 366.52) < 0.4) )
      p.setSumPeak( 121.7817f, 244.6974f, nuc );
    else
      continue;

    p.useForShieldingSourceFit( true );
    p.useForManualRelEff( false );
    ++nchanged;
  }//for( PeakDef &p : peaks )

  nchanged += SumPeakUtils::assign_sum_peak_relationships( peaks, m.live_time(), m.real_time(), m.gamma_count_sum() );

  return nchanged;
}//tag_sum_peaks(...)


/** Refits the ROI of each sum peak whose area uncertainty is over 25% (the file's fit of the Cs-137
 "60 mm" 1323 keV peak is 12259 +- 9900 counts), with the skew held at the file's values. */
void refit_suspect_sum_peaks( vector<PeakDef> &peaks, const shared_ptr<const SpecUtils::Measurement> &m )
{
  for( size_t i = 0; i < peaks.size(); ++i )
  {
    if( !peaks[i].isSumPeak() || !(peaks[i].peakArea() > 0.0)
        || (peaks[i].peakAreaUncert() < 0.25*peaks[i].peakArea()) )
      continue;

    vector<size_t> members;
    vector<shared_ptr<const PeakDef>> inpeaks;
    for( size_t j = 0; j < peaks.size(); ++j )
    {
      if( peaks[j].continuum() != peaks[i].continuum() )
        continue;

      shared_ptr<PeakDef> q = make_shared<PeakDef>( peaks[j] );
      for( int c = PeakDef::SkewPar0; c <= PeakDef::SkewPar5; ++c )
        q->setFitFor( PeakDef::CoefficientType(c), false );
      members.push_back( j );
      inpeaks.push_back( q );
    }//for( size_t j = 0; j < peaks.size(); ++j )

    vector<shared_ptr<const PeakDef>> refit;
    try
    {
      refit = PeakFitLM::fit_peaks_in_roi_LM( inpeaks, m, PeakFitUtils::CoarseResolutionType::High );
    }catch( std::exception &e )
    {
      BOOST_TEST_MESSAGE( "Refit of " << peaks[i].mean() << " keV failed: " << e.what() );
    }

    if( refit.size() != members.size() )
      continue;

    for( const size_t j : members )
    {
      size_t best = 0;  //refit order may differ; match by mean
      for( size_t r = 1; r < refit.size(); ++r )
      {
        if( fabs(refit[r]->mean() - peaks[j].mean()) < fabs(refit[best]->mean() - peaks[j].mean()) )
          best = r;
      }
      PeakDef updated = *refit[best];
      updated.inheritUserSelectedOptions( peaks[j], false );
      peaks[j] = updated;
    }//for( const size_t j : members )
  }//for( size_t i = 0; i < peaks.size(); ++i )
}//refit_suspect_sum_peaks(...)


/** Fits the sum peaks that are clearly present but were not fit, where nothing else is fit within
 5 FWHM; keeps those over 3 sigma.  A sum peak is at least as wide as a line, so a weak peak whose
 free fit comes out narrower than 80% of the detector's FWHM is refit with the width held. */
void add_missing_sum_peaks( vector<PeakDef> &peaks, const SandiaDecay::Nuclide *nuc,
                            const shared_ptr<const SpecUtils::Measurement> &m,
                            const shared_ptr<const DetectorPeakResponse> &drf )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();

  struct Candidate { const char *nuc; float e1, e2; };
  const vector<Candidate> candidates{
    { "Cs137", 661.657f, 661.657f }, { "Am241", 59.5409f, 59.5409f }, { "Na22", 510.999f, 1274.537f },
    { "Ba133", 80.9979f, 383.8485f }, { "Ba133", 276.3989f, 302.8508f }, { "Ba133", 302.8508f, 302.8508f },
    { "Ba133", 276.3989f, 356.0129f }, { "Ba133", 80.9979f, 356.0129f }, { "Ba133", 302.8508f, 356.0129f },
    { "Ba133", 356.0129f, 356.0129f }, { "Ba133", 356.0129f, 383.8485f },
    { "Eu152", 121.7817f, 344.2785f }, { "Eu152", 344.2785f, 1408.006f }   //random only (see above)
  };

  for( const Candidate &c : candidates )
  {
    const double energy = c.e1 + c.e2;
    if( (db->nuclide( c.nuc ) != nuc) || (energy > (m->gamma_energy_max() - 15.0)) )
      continue;

    const double fwhm = drf->hasResolutionInfo() ? drf->peakResolutionFWHM( static_cast<float>(energy) )
                                                 : (0.0014*energy + 0.6);
    bool occupied = false;
    for( const PeakDef &p : peaks )
      occupied = occupied || (fabs( p.mean() - energy ) < 5.0*fwhm);
    if( occupied )
      continue;

    vector<shared_ptr<const PeakDef>> fit;
    for( const bool hold_width : { false, true } )
    {
      shared_ptr<PeakDef> p = make_shared<PeakDef>( energy, fwhm/2.35482, 100.0 );
      p->continuum()->setType( PeakContinuum::Linear );
      p->continuum()->setRange( energy - 4.0*fwhm, energy + 4.0*fwhm );
      if( hold_width )
        p->setFitFor( PeakDef::Sigma, false );

      fit.clear();
      try
      {
        fit = PeakFitLM::fit_peaks_in_roi_LM( { p }, m, PeakFitUtils::CoarseResolutionType::High );
      }catch( std::exception & )
      {
      }

      if( (fit.size() != 1) || (fit[0]->fwhm() >= 0.8*fwhm) )
        break;
    }//for( hold_width )

    if( (fit.size() != 1) || !(fit[0]->peakArea() > 3.0*fit[0]->peakAreaUncert())
        || (fabs(fit[0]->mean() - energy) > fwhm) )
      continue;

    PeakDef added = *fit[0];
    added.setSumPeak( c.e1, c.e2, nuc );
    added.useForShieldingSourceFit( true );
    peaks.push_back( added );
  }//for( const Candidate &c : candidates )
}//add_missing_sum_peaks(...)


/** One spectrum's fit, with or without both summing corrections. */
struct FitOutcome
{
  bool ok = false;
  double activity_ratio = 0.0;  //fit activity / certificate
  double line_spread = -1.0;    //standard deviation of observed/predicted over the source's lines (3+)
  shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> results;
};


FitOutcome fit_spectrum( const vector<PeakDef> &peaks, const MakeDrfCalc::SourceSpec &spec, const double activity,
                         const vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                         const shared_ptr<const DetectorPeakResponse> &drf,
                         const shared_ptr<const SpecUtils::Measurement> &m, const bool correct )
{
  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = spec.nuclide;
  src.activity = activity;
  src.fitActivity = true;
  src.age = (spec.ageAtReference > 0.0) ? spec.ageAtReference : PeakDef::defaultDecayTime( spec.nuclide );
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  options.attenuate_for_air = true;
  options.multiple_nucs_contribute_to_peaks = true;
  options.background_peak_subtract = false;
  options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
  options.correct_for_cascade_summing = correct;
  options.random_sum.enabled = correct;
  options.random_sum.fit_time = true;
  options.random_sum.resolving_time = 0.6*us;  //used where no sum peak can fit it

  ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config.distance = spec.distance;
  input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  input.config.shieldings = shieldings;
  input.config.sources = { src };
  input.config.options = options;
  input.detector = drf;
  input.foreground = m;
  for( const PeakDef &p : peaks )
    input.foreground_peaks.push_back( make_shared<PeakDef>( p ) );
  input.supplemental_options.compute = false;

  const pair<shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars
                                                                    = ShieldingSourceChi2Fcn::create( input );
  shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  shared_ptr<ShieldingSourceFitCalc::ModelFitProgress> progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                     make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                     progress, [](){}, results, [](){} );

  FitOutcome answer;
  answer.results = results;
  answer.ok = (results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final)
              && !results->fit_src_info.empty();
  if( !answer.ok )
    return answer;

  answer.activity_ratio = results->fit_src_info[0].activity / activity;

  vector<double> ratios;
  if( results->peak_calc_details )
  {
    for( const GammaInteractionCalc::PeakDetail &pd : *results->peak_calc_details )
    {
      if( !pd.isSumPeak && (pd.expectedCounts > 0.0) )
        ratios.push_back( pd.observedCounts / pd.expectedCounts );
    }
  }//if( results->peak_calc_details )

  if( ratios.size() >= 3 )
  {
    double mean = 0.0, var = 0.0;
    for( const double r : ratios )
      mean += r / ratios.size();
    for( const double r : ratios )
      var += (r - mean)*(r - mean) / ratios.size();
    answer.line_spread = sqrt( var );
  }//if( ratios.size() >= 3 )

  return answer;
}//fit_spectrum(...)
}//namespace


BOOST_AUTO_TEST_CASE( SummingCorrections )
{
  const string n42_path = test_argument( "n42" );
  const string drf_path = test_argument( "drf" );
  if( n42_path.empty() || drf_path.empty() )
  {
    BOOST_TEST_MESSAGE( "No --n42= and --drf= given; nothing to test." );
    BOOST_CHECK( true );
    return;
  }

  set_data_dir();
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  SpecMeas meas;
  BOOST_REQUIRE_MESSAGE( meas.load_N42_file( n42_path ), "Could not load '" << n42_path << "'" );

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( drf_path ), "No DRF file '" << drf_path << "'" );
  rapidxml::file<char> drf_file( drf_path.c_str() );
  rapidxml::xml_document<char> drf_doc;
  drf_doc.parse<rapidxml::parse_trim_whitespace>( drf_file.data() );
  shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>();
  BOOST_REQUIRE_NO_THROW( drf->fromXml( drf_doc.first_node( "DetectorPeakResponse" ) ) );
  BOOST_REQUIRE_MESSAGE( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( drf ),
                         "The DRF must have total efficiency (for cascade summing)" );

  // Results by nuclide, then distance (mm)
  map<string, map<int, pair<FitOutcome, FitOutcome>>> outcomes;  //{uncorrected, corrected}
  size_t num_spectra = 0;

  for( const int sample : meas.sample_numbers() )
  {
    const set<int> samples{ sample };
    const shared_ptr<SpecUtils::Measurement> m = meas.sum_measurements( samples, meas.detector_names(), nullptr );
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> file_peaks = meas.peaks( samples );
    const vector<MakeDrfCalc::CalFileSource> srcs = MakeDrfCalc::calFileSources( meas, samples );
    if( !m || !file_peaks || srcs.empty() || !srcs[0].spec.nuclide )
      continue;

    const MakeDrfCalc::SourceSpec &spec = srcs[0].spec;
    const SandiaDecay::Nuclide * const nuc = spec.nuclide;
    const int distance_mm = static_cast<int>( std::round( spec.distance / PhysicalUnits::mm ) );

    double activity = spec.activity;
    if( spec.referenceTime && !SpecUtils::is_special( m->start_time() ) )
    {
      double elapsed = chrono::duration<double>( m->start_time() - *spec.referenceTime ).count();
      if( !spec.referenceHasTimeOfDay )
        elapsed = 86400.0 * std::floor( elapsed / 86400.0 + 0.5 );
      activity = MakeDrfCalc::decayedActivity( nuc, spec.activity, elapsed );
    }

    // The source's capsule, as the file records it
    vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
    if( !spec.shieldMaterial.empty() && (spec.shieldThickness > 0.0) && matdb->material( spec.shieldMaterial ) )
    {
      ShieldingSourceFitCalc::ShieldingInfo shield;
      shield.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shield.m_isGenericMaterial = false;
      shield.m_forFitting = true;
      shield.m_material = matdb->material( spec.shieldMaterial );
      shield.m_dimensions[0] = spec.shieldThickness;
      shield.m_dimensions[1] = shield.m_dimensions[2] = 0.0;
      shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
      shieldings.push_back( shield );
    }else if( spec.shieldArealDensity > 0.0 )
    {
      ShieldingSourceFitCalc::ShieldingInfo shield;
      shield.m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
      shield.m_isGenericMaterial = true;
      shield.m_forFitting = true;
      shield.m_material = nullptr;
      shield.m_dimensions[0] = spec.shieldAtomicNumber;
      shield.m_dimensions[1] = spec.shieldArealDensity;
      shield.m_dimensions[2] = 0.0;
      shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
      shieldings.push_back( shield );
    }//if( capsule material ) / else if( capsule areal density )

    vector<PeakDef> peaks;
    for( const shared_ptr<const PeakDef> &p : *file_peaks )
      peaks.push_back( *p );
    tag_sum_peaks( peaks, nuc, *m );
    refit_suspect_sum_peaks( peaks, m );
    add_missing_sum_peaks( peaks, nuc, m, drf );

    const FitOutcome plain = fit_spectrum( peaks, spec, activity, shieldings, drf, m, false );
    const FitOutcome corrected = fit_spectrum( peaks, spec, activity, shieldings, drf, m, true );
    BOOST_CHECK_MESSAGE( plain.ok && corrected.ok, "Sample " << sample << " (" << nuc->symbol << ", "
                         << distance_mm << " mm): fit failed" );
    if( !plain.ok || !corrected.ok )
      continue;

    ++num_spectra;
    outcomes[nuc->symbol][distance_mm] = { plain, corrected };

    BOOST_REQUIRE( corrected.results->random_sum );
    const ShieldingSourceFitCalc::RandomSumResults &rs = *corrected.results->random_sum;

    cout << "Sample " << sample << " " << nuc->symbol << " " << distance_mm << " mm: A/cert "
         << plain.activity_ratio << " -> " << corrected.activity_ratio << ", tau " << rs.resolving_time/us
         << (rs.time_was_fit ? " us (fit)" : " us (not fit)") << ", loss " << 100.0*rs.loss_fraction << "%" << endl;

    // Every sum peak is predicted within 4 sigma - where the distance is known: the "60 mm" set
    //  comes out ~10-20% above the certificates, so the source was nearer, and a cascade sum, as the
    //  product of two efficiencies, is under-predicted by about as much again.
    for( const ShieldingSourceFitCalc::RandomSumResults::SumPeak &sp : rs.sum_peaks )
    {
      if( distance_mm < 100 )
        continue;
      BOOST_CHECK_MESSAGE( fabs(sp.num_sigma_off) < 4.0, nuc->symbol << " " << distance_mm << " mm sum peak at "
                           << sp.mean << " keV: observed " << sp.observed_counts << ", predicted "
                           << sp.expected_counts << " (" << sp.num_sigma_off << " sigma)" );
    }

    // The resolving time is fit from every sum peak used, but only pinned down by random-only ones
    //  (Na-22's 1785 keV, ~98% cascade sum, leaves it to the cascade model's accuracy)
    bool any_random_only = false;
    for( const ShieldingSourceFitCalc::RandomSumResults::SumPeak &sp : rs.sum_peaks )
      any_random_only = any_random_only || ((sp.cascade_counts <= 0.0) && (sp.random_counts > 0.0));

    const string name = nuc->symbol;
    BOOST_CHECK_MESSAGE( (name != "Na22") || !any_random_only, "Na-22 has no random-only sum peak in range" );
    BOOST_CHECK_MESSAGE( rs.sum_peaks.empty() || rs.time_was_fit, name << " " << distance_mm
                         << " mm: resolving time not fit" );
    if( any_random_only )
    {
      // In the range seen by hand for this MCA, allowing for the fit uncertainty of weak sum peaks
      const double lower = (name == "Am241") ? 0.35 : 0.45, upper = (name == "Am241") ? 0.60 : 0.75;
      const double nearest = std::clamp( rs.resolving_time/us, lower, upper );
      BOOST_CHECK_MESSAGE( fabs(rs.resolving_time/us - nearest) <= 2.0*rs.resolving_time_uncert/us,
                           name << " " << distance_mm << " mm: resolving time " << rs.resolving_time/us << " +- "
                           << rs.resolving_time_uncert/us << " us, outside [" << lower << ", " << upper << "]" );
    }
  }//for( const int sample : meas.sample_numbers() )

  BOOST_REQUIRE_MESSAGE( num_spectra >= 20, "Only " << num_spectra << " spectra fit" );

  // The Cs-137 resolving time does not depend on distance
  vector<double> cs_taus;
  for( const pair<const int, pair<FitOutcome, FitOutcome>> &d : outcomes["Cs137"] )
  {
    if( d.second.second.results->random_sum->time_was_fit )
      cs_taus.push_back( d.second.second.results->random_sum->resolving_time );
  }
  BOOST_CHECK_EQUAL( cs_taus.size(), 3 );
  if( !cs_taus.empty() )
  {
    const double lo = *min_element( begin(cs_taus), end(cs_taus) );
    const double hi = *max_element( begin(cs_taus), end(cs_taus) );
    BOOST_CHECK_MESSAGE( hi < 1.2*lo, "Cs-137 resolving times vary from " << lo/us << " to " << hi/us << " us" );
  }

  // The summing pattern across Ba-133 and Eu-152 lines flattens at 105 mm and "60 mm"
  for( const string name : { "Ba133", "Eu152" } )
  {
    for( const pair<const int, pair<FitOutcome, FitOutcome>> &d : outcomes[name] )
    {
      if( d.first > 150 )
        continue;
      const double before = d.second.first.line_spread, after = d.second.second.line_spread;
      cout << name << " " << d.first << " mm line spread: " << before << " -> " << after << endl;
      BOOST_CHECK_MESSAGE( (after > 0.0) && (after < before), name << " " << d.first
                           << " mm: line spread " << before << " -> " << after );
    }
  }//for( Ba133, Eu152 )

  // The 105/205 mm activity ratios of the high-energy nuclides agree with both corrections
  double min_plain = 10.0, max_plain = 0.0, min_corr = 10.0, max_corr = 0.0;
  for( const string name : { "Ba133", "Cs137", "Co60", "Eu152" } )
  {
    const map<int, pair<FitOutcome, FitOutcome>> &d = outcomes[name];
    BOOST_REQUIRE_MESSAGE( d.count(105) && d.count(205), name << " is missing its 105 or 205 mm spectrum" );
    const double plain = d.at(105).first.activity_ratio / d.at(205).first.activity_ratio;
    const double corr = d.at(105).second.activity_ratio / d.at(205).second.activity_ratio;
    cout << name << " 105/205 mm activity: " << plain << " -> " << corr << endl;
    min_plain = std::min( min_plain, plain );
    max_plain = std::max( max_plain, plain );
    min_corr = std::min( min_corr, corr );
    max_corr = std::max( max_corr, corr );
  }//for( high-energy nuclides )

  BOOST_CHECK_MESSAGE( (max_corr - min_corr) < (max_plain - min_plain),
                       "105/205 mm ratios spread " << (max_plain - min_plain) << " -> " << (max_corr - min_corr) );
  BOOST_CHECK_MESSAGE( (max_corr - min_corr) < 0.005, "Corrected 105/205 mm ratios spread " << (max_corr - min_corr) );
}//BOOST_AUTO_TEST_CASE( SummingCorrections )
