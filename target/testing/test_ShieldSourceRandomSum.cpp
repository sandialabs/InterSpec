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

// Tests of the Activity/Shielding fit's random-summing (pile-up) correction: the option's
//  serialization, recovering the resolving time and activities from synthetic peaks, the
//  forward models' agreement and derivatives, and what happens to unusable sum peaks.

#include "InterSpec_config.h"

#include <map>
#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <random>
#include <numeric>
#include <fstream>
#include <iterator>

#define BOOST_TEST_MODULE ShieldSourceRandomSum_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "ceres/jet.h"

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"

#include "io/DetectorResponse.h"

using namespace std;
using ShieldingSourceFitCalc::SourceFitDef;
using ShieldingSourceFitCalc::RandomSumSpec;
using GammaInteractionCalc::ShieldingSourceChi2Fcn;

namespace
{
  string g_data_dir, g_test_data_dir;

  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char ** const argv = boost::unit_test::framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
      if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
        g_test_data_dir = arg.substr( 14 );
    }

    if( datadir.empty() )
    {
      for( const char *d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
        {
          datadir = d;
          break;
        }
      }
    }//if( datadir.empty() )

    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
    BOOST_REQUIRE( DecayDataBaseServer::database() );
    BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
    g_data_dir = datadir;
    if( g_test_data_dir.empty() )
      g_test_data_dir = SpecUtils::append_path( SpecUtils::parent_path( datadir ), "target/testing/test_data" );
  }//set_data_dir()


  /** A DRF with total efficiency, so cascade summing can be computed: the LANL Detective-X curve
   with test_CascadeSummingFit's grounded Monte Carlo response attached. */
  shared_ptr<DetectorPeakResponse> cascade_drf()
  {
    std::ifstream tsv( SpecUtils::append_path( g_data_dir, "common_drfs.tsv" ).c_str() );
    BOOST_REQUIRE( tsv.is_open() );
    shared_ptr<DetectorPeakResponse> drf;
    string line;
    while( !drf && std::getline( tsv, line ) )
    {
      if( line.find( "ORTEC Detective-X_LANL_100cm" ) != string::npos )
        drf = DetectorPeakResponse::parseSingleCsvLineRelEffDrf( line );
    }
    BOOST_REQUIRE( drf && drf->isValid() );

    const string resp_path = SpecUtils::append_path( g_test_data_dir, "cascade_truth/detective_x_grounded_response.xml" );
    std::ifstream resp_file( resp_path.c_str() );
    BOOST_REQUIRE_MESSAGE( resp_file.is_open(), "Could not open " << resp_path );
    const string xml( (std::istreambuf_iterator<char>(resp_file)), std::istreambuf_iterator<char>() );
    shared_ptr<ceelo::DetectorResponse> resp = ceelo::DetectorResponse::from_xml_string( xml );
    BOOST_REQUIRE( resp );

    auto answer = make_shared<DetectorPeakResponse>( *drf );
    answer->setCeeloResponse( resp );
    return answer;
  }//cascade_drf()


  const SandiaDecay::Nuclide *nuc( const char *symbol )
  {
    const SandiaDecay::Nuclide * const n = DecayDataBaseServer::database()->nuclide( symbol );
    BOOST_REQUIRE_MESSAGE( n, "No nuclide " << symbol );
    return n;
  }


  pair<const SandiaDecay::Transition *, int> find_gamma( const SandiaDecay::Nuclide *emitter, const double energy )
  {
    const SandiaDecay::Transition *best = nullptr;
    int best_index = -1;
    double best_diff = 1.0;
    for( const SandiaDecay::Transition *trans : emitter->decaysToChildren )
    {
      for( size_t i = 0; i < trans->products.size(); ++i )
      {
        const SandiaDecay::RadParticle &part = trans->products[i];
        if( (part.type == SandiaDecay::GammaParticle) && (fabs(part.energy - energy) < best_diff) )
        {
          best = trans;
          best_index = static_cast<int>( i );
          best_diff = fabs( part.energy - energy );
        }
      }
    }
    BOOST_REQUIRE_MESSAGE( best, "No " << energy << " keV gamma from " << emitter->symbol );
    return { best, best_index };
  }//find_gamma(...)


  SourceFitDef make_src( const char *symbol, const double activity )
  {
    SourceFitDef src;
    src.nuclide = nuc( symbol );
    src.activity = activity;
    src.fitActivity = true;
    src.age = PeakDef::defaultDecayTime( src.nuclide );
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
    src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
    return src;
  }//make_src(...)


  /** The yield (per decay of the parent, at its default age) of the lines within 0.5 keV of `energy`. */
  double yield_near( const char *parent, const double energy )
  {
    SandiaDecay::NuclideMixture mix;
    mix.addAgedNuclideByActivity( nuc(parent), 1.0*SandiaDecay::Bq,
                                  PeakDef::defaultDecayTime( nuc(parent) ) / PhysicalUnits::second );
    double yield = 0.0;
    for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
    {
      if( fabs( erp.energy - energy ) < 0.5 )
        yield += erp.numPerSecond / (1.0*SandiaDecay::Bq);
    }
    return yield;
  }//yield_near(...)


  /** A synthetic Cs137 + K40 measurement with a 100% efficient detector, where every peak has lost
   the fraction 1 - exp(-2 tau R) to random summing, and the sum peaks at 2 x 661.66 and
   661.66 + 1460.82 keV hold tau*K counts. */
  struct Scene
  {
    double tau = 0.6E-6 * PhysicalUnits::second;
    double live_time = 1000.0 * PhysicalUnits::second;
    double total_counts = 1.5E7;          //R = 15 kcps
    double cs137 = 1.0E4 * PhysicalUnits::bq;
    double k40 = 1.0E3 * PhysicalUnits::bq;
    bool exact_areas = true;             //area uncertainties are sqrt(area) regardless

    // tau times the true pulse rate, the fraction of events kept, and the random sums' high-rate factor
    double tau_n() const { return SumPeakUtils::pileup_tau_true_rate( tau * total_counts / live_time ); }
    double loss_mult() const { return std::exp( -2.0 * tau_n() ); }
    double sum_factor() const { return SumPeakUtils::pileup_sum_in_factor( tau_n() ); }
  };//struct Scene


  ShieldingSourceChi2Fcn::ShieldSourceInput make_input( const Scene &sc, const RandomSumSpec &spec,
                                                        const bool include_sum_peaks,
                                                        const bool include_cross_sum = true )
  {
    const double distance = 100.0*PhysicalUnits::cm;
    const double sigma = 0.6;

    auto detector = make_shared<DetectorPeakResponse>();
    detector->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm, PhysicalUnits::keV,
                                       0, 3000*PhysicalUnits::keV,
                                       DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );

    // The spectrum only sets the total count rate.
    auto foreground = make_shared<SpecUtils::Measurement>();
    auto spec_counts = make_shared<vector<float>>( 4, static_cast<float>(0.25*sc.total_counts) );
    foreground->set_gamma_counts( spec_counts, static_cast<float>(sc.live_time), static_cast<float>(sc.live_time) );

    const double lt_s = sc.live_time / PhysicalUnits::second;
    const double a662 = sc.loss_mult() * sc.cs137 * yield_near( "Cs137", 661.657 ) * lt_s
                        * detector->efficiency( 661.657f, distance );
    const double a1461 = sc.loss_mult() * sc.k40 * yield_near( "K40", 1460.82 ) * lt_s
                         * detector->efficiency( 1460.82f, distance );

    std::deque<std::shared_ptr<const PeakDef>> peaks;

    auto p662 = make_shared<PeakDef>( 661.657, sigma, a662 );
    p662->setPeakAreaUncert( sqrt(a662) );
    {
      const auto g = find_gamma( nuc("Ba137m"), 661.657 );
      p662->setNuclearTransition( nuc("Cs137"), g.first, g.second, PeakDef::NormalGamma );
    }
    p662->useForShieldingSourceFit( true );
    peaks.push_back( p662 );

    auto p1461 = make_shared<PeakDef>( 1460.82, sigma, a1461 );
    p1461->setPeakAreaUncert( sqrt(a1461) );
    {
      const auto g = find_gamma( nuc("K40"), 1460.82 );
      p1461->setNuclearTransition( nuc("K40"), g.first, g.second, PeakDef::NormalGamma );
    }
    p1461->useForShieldingSourceFit( true );
    peaks.push_back( p1461 );

    if( include_sum_peaks )
    {
      const double s1 = sc.tau * sc.sum_factor() * a662 * a662 / sc.live_time;
      auto self_sum = make_shared<PeakDef>( 2.0*661.657, sigma, s1 );
      self_sum->setPeakAreaUncert( sqrt(s1) );
      self_sum->setSumPeak( 661.657f, 661.657f, nuc("Cs137") );
      self_sum->useForShieldingSourceFit( true );
      peaks.push_back( self_sum );

      if( include_cross_sum )
      {
        const double s2 = 2.0 * sc.tau * sc.sum_factor() * a662 * a1461 / sc.live_time;
        auto cross_sum = make_shared<PeakDef>( 661.657 + 1460.82, sigma, s2 );
        cross_sum->setPeakAreaUncert( sqrt(s2) );
        cross_sum->setSumPeak( 661.657f, 1460.82f );
        cross_sum->useForShieldingSourceFit( true );
        peaks.push_back( cross_sum );
      }
    }//if( include_sum_peaks )

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.attenuate_for_air = false;
    options.multiple_nucs_contribute_to_peaks = true;
    options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    options.random_sum = spec;

    ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.sources = { make_src( "Cs137", 0.5*sc.cs137 ), make_src( "K40", 0.5*sc.k40 ) };
    input.config.options = options;
    input.detector = detector;
    input.foreground = foreground;
    input.foreground_peaks = peaks;
    input.supplemental_options.compute = true;

    return input;
  }//make_input(...)


  struct FitOut
  {
    shared_ptr<ShieldingSourceChi2Fcn> fcn;
    ShieldingSourceFitCalc::FitParameters pars;
    shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results;
  };

  FitOut fit( const ShieldingSourceChi2Fcn::ShieldSourceInput &input )
  {
    FitOut answer;
    const auto fcn_pars = ShieldingSourceChi2Fcn::create( input );
    answer.fcn = fcn_pars.first;
    answer.pars = fcn_pars.second;
    answer.results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    ShieldingSourceFitCalc::fit_model( "", answer.fcn,
                                       make_shared<ShieldingSourceFitCalc::FitParameters>( answer.pars ),
                                       progress, [](){}, answer.results, [](){} );
    return answer;
  }//fit(...)


  double activity_of( const ShieldingSourceFitCalc::ModelFitResults &res, const char *symbol )
  {
    for( const SourceFitDef &src : res.fit_src_info )
    {
      if( src.nuclide && (src.nuclide->symbol == symbol) )
        return src.activity;
    }
    BOOST_REQUIRE_MESSAGE( false, "No fit result for " << symbol );
    return 0.0;
  }//activity_of(...)


  bool has_warning( const ShieldingSourceFitCalc::ModelFitResults &res, const string &substr )
  {
    for( const string &w : res.warnings )
    {
      if( SpecUtils::icontains( w, substr ) )
        return true;
    }
    return false;
  }//has_warning(...)
}//namespace


BOOST_AUTO_TEST_CASE( RandomSumSpecSerialization )
{
  set_data_dir();

  for( const bool use_it : { false, true } )
  {
    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    if( use_it )
    {
      options.random_sum.enabled = true;
      options.random_sum.fit_time = false;
      options.random_sum.resolving_time = 0.537E-6 * PhysicalUnits::second;
    }

    rapidxml::xml_document<char> doc;
    rapidxml::xml_node<char> * const root = doc.allocate_node( rapidxml::node_element, "Options" );
    doc.append_node( root );
    options.serialize( root );

    string xml;
    rapidxml::print( std::back_inserter(xml), doc, 0 );
    BOOST_CHECK_EQUAL( SpecUtils::icontains( xml, "RandomSumming" ), use_it );

    // Wrong values first, so reading must overwrite them
    ShieldingSourceFitCalc::ShieldingSourceFitOptions read;
    read.random_sum.enabled = !use_it;
    read.random_sum.resolving_time = 9.0;
    BOOST_REQUIRE_NO_THROW( read.deSerialize( root ) );
    BOOST_CHECK( read.random_sum == options.random_sum );
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    BOOST_CHECK_NO_THROW( ShieldingSourceFitCalc::ShieldingSourceFitOptions::equalEnough( options, read ) );
#endif
  }//for( const bool use_it : { false, true } )

  BOOST_CHECK( RandomSumSpec().is_default() );
}//RandomSumSpecSerialization


// The resolving time comes back from the sum peaks, and the activities with it; without the
//  correction the activities are low by the loss.
BOOST_AUTO_TEST_CASE( RecoversTauAndActivity )
{
  set_data_dir();
  const Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  spec.fit_time = true;
  spec.resolving_time = 2.0E-6 * PhysicalUnits::second;  //a deliberately poor start

  const FitOut on = fit( make_input( sc, spec, true ) );
  BOOST_REQUIRE( on.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( on.results->random_sum );
  const ShieldingSourceFitCalc::RandomSumResults &rs = *on.results->random_sum;

  BOOST_CHECK( rs.time_was_fit );
  BOOST_CHECK_CLOSE( rs.resolving_time, sc.tau, 1.0E-3 );   //exact synthetic data
  BOOST_CHECK( rs.resolving_time_uncert > 0.0 );
  BOOST_CHECK_LT( rs.resolving_time_uncert, 0.05*sc.tau );
  BOOST_CHECK_CLOSE( rs.total_rate, sc.total_counts / sc.live_time, 1.0E-6 );
  BOOST_CHECK_CLOSE( rs.loss_fraction, 1.0 - sc.loss_mult(), 1.0E-3 );
  BOOST_CHECK_EQUAL( rs.sum_peaks.size(), 2 );
  for( const auto &sp : rs.sum_peaks )
  {
    BOOST_CHECK_LT( fabs(sp.num_sigma_off), 0.01 );
    BOOST_CHECK_CLOSE( sp.implied_resolving_time, sc.tau, 0.01 );
    BOOST_CHECK_EQUAL( sp.cascade_counts, 0.0 );
  }

  BOOST_CHECK_CLOSE( activity_of( *on.results, "Cs137" ), sc.cs137, 1.0E-3 );
  BOOST_CHECK_CLOSE( activity_of( *on.results, "K40" ), sc.k40, 1.0E-3 );

  // The per-peak log carries the loss and the sum-in
  BOOST_REQUIRE( on.results->peak_calc_details );
  for( const auto &pd : *on.results->peak_calc_details )
  {
    BOOST_CHECK( pd.randomSumCorrApplied );
    BOOST_CHECK_CLOSE( pd.randomSumLossMult, sc.loss_mult(), 1.0E-3 );
    if( pd.isSumPeak )
      BOOST_CHECK_CLOSE( pd.randomSumInCounts, pd.observedCounts, 0.01 );
    else
      BOOST_CHECK_EQUAL( pd.randomSumInCounts, 0.0 );
  }

  // The supplemental pass sees the sum peaks as used
  BOOST_REQUIRE_EQUAL( on.results->supplemental_peak_info.size(), 4 );
  for( const auto &info : on.results->supplemental_peak_info )
    BOOST_CHECK( info.used_for_fit );

  // Off: the sum peaks are not used, and the activities are low by the loss.
  RandomSumSpec off_spec;
  const FitOut off = fit( make_input( sc, off_spec, true ) );
  BOOST_REQUIRE( off.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_CHECK( !off.results->random_sum );
  BOOST_CHECK_EQUAL( off.fcn->peaks().size(), 2 );
  BOOST_CHECK_EQUAL( off.pars.parameters().size() + 1, on.pars.parameters().size() );
  BOOST_CHECK_CLOSE( activity_of( *off.results, "Cs137" ), sc.loss_mult() * sc.cs137, 1.0E-3 );
}//RecoversTauAndActivity


// A synthetic peak (one standing in for a peak that was not observed, as a batch analysis adds for
//  an exemplar peak it could not fit) is not fit to, but the supplemental pass predicts its counts
//  from the fitted model, as for an ordinary peak the fit did not use.  (That pass flags it in a
//  model it only evaluates; with asserts on, this used to trip `create()`'s check that synthetic
//  peaks are never flagged.)
BOOST_AUTO_TEST_CASE( SyntheticPeakIsPredictedNotFit )
{
  set_data_dir();
  const Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  spec.fit_time = false;
  spec.resolving_time = sc.tau;

  // Cs-137's weak 283.5 keV gamma, not used in the fit (as a synthetic peak, its area is meaningless).
  auto unused_peak = make_shared<PeakDef>( 283.5, 0.6, 1.0 );
  unused_peak->setPeakAreaUncert( 1.0 );
  {
    const auto g = find_gamma( nuc("Cs137"), 283.5 );
    unused_peak->setNuclearTransition( nuc("Cs137"), g.first, g.second, PeakDef::NormalGamma );
  }
  unused_peak->useForShieldingSourceFit( false );

  // The fit without the peak, with it as an ordinary unused peak, and with (a copy of) it synthetic.
  const FitOut base = fit( make_input( sc, spec, true ) );

  ShieldingSourceChi2Fcn::ShieldSourceInput plain_input = make_input( sc, spec, true );
  plain_input.foreground_peaks.push_back( unused_peak );
  const FitOut plain = fit( plain_input );

  const shared_ptr<const PeakDef> synthetic = make_shared<PeakDef>( *unused_peak );
  ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input( sc, spec, true );
  input.foreground_peaks.push_back( synthetic );
  input.synthetic_peaks.push_back( synthetic );
  const FitOut with = fit( input );

  for( const FitOut *f : { &base, &plain, &with } )
    BOOST_REQUIRE( f->results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );

  // Not fit to: the fit is the same as without it.
  BOOST_CHECK_EQUAL( with.fcn->peaks().size(), base.fcn->peaks().size() );
  BOOST_CHECK_CLOSE( activity_of( *with.results, "Cs137" ), activity_of( *base.results, "Cs137" ), 1.0E-6 );
  BOOST_CHECK_CLOSE( activity_of( *with.results, "K40" ), activity_of( *base.results, "K40" ), 1.0E-6 );

  typedef ShieldingSourceFitCalc::SupplementalPeakInfo SuppInfo;
  const auto info_at = []( const FitOut &f, const double energy ) -> const SuppInfo * {
    for( const SuppInfo &info : f.results->supplemental_peak_info )
    {
      if( info.peak && !info.peak->isSumPeak() && (fabs( info.peak->mean() - energy ) < 0.01) )
        return &info;
    }
    return nullptr;
  };

  const SuppInfo * const synth_info = info_at( with, 283.5 );
  const SuppInfo * const plain_info = info_at( plain, 283.5 );
  const SuppInfo * const info_662 = info_at( with, 661.657 );
  BOOST_REQUIRE( synth_info && plain_info && info_662 );
  BOOST_CHECK( synth_info->peak == synthetic );
  BOOST_CHECK( synth_info->synthetic && !plain_info->synthetic );
  BOOST_CHECK( !synth_info->used_for_fit );
  BOOST_REQUIRE_MESSAGE( synth_info->model_evaluated, "not evaluated: " << synth_info->not_evaluated_reason );
  BOOST_REQUIRE( plain_info->model_evaluated && info_662->model_evaluated && (info_662->expected_counts > 0.0) );

  // Predicted as the ordinary unused peak is, and relative to the 662 keV peak by yield and
  //  efficiency alone (the random-sum loss is the same for every peak).
  BOOST_CHECK_CLOSE( synth_info->expected_counts, plain_info->expected_counts, 1.0E-9 );

  const double y283 = yield_near( "Cs137", 283.5 ), y662 = yield_near( "Cs137", 661.657 );
  const double eff283 = input.detector->efficiency( 283.5f, input.config.distance );
  const double eff662 = input.detector->efficiency( 661.657f, input.config.distance );
  BOOST_CHECK_CLOSE( synth_info->expected_counts / info_662->expected_counts,
                     (y283*eff283) / (y662*eff662), 1.0E-4 );
}//SyntheticPeakIsPredictedNotFit


// At 150 kcps (tau*n ~ 0.1, a fifth of every peak lost) the exact pile-up terms still recover tau
//  and the activities from exact synthetic data.
BOOST_AUTO_TEST_CASE( RecoversTauAtHighRate )
{
  set_data_dir();
  Scene sc;
  sc.total_counts = 1.5E8;
  BOOST_REQUIRE_GT( sc.tau_n(), 0.09 );

  RandomSumSpec spec;
  spec.enabled = true;
  spec.fit_time = true;
  spec.resolving_time = 0.2E-6 * PhysicalUnits::second;

  const FitOut on = fit( make_input( sc, spec, true ) );
  BOOST_REQUIRE( on.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( on.results->random_sum );
  const ShieldingSourceFitCalc::RandomSumResults &rs = *on.results->random_sum;
  BOOST_CHECK( rs.time_was_fit );
  BOOST_CHECK_CLOSE( rs.resolving_time, sc.tau, 1.0E-3 );
  BOOST_CHECK_CLOSE( rs.loss_fraction, 1.0 - sc.loss_mult(), 1.0E-3 );
  BOOST_CHECK_GT( rs.loss_fraction, 0.15 );
  for( const auto &sp : rs.sum_peaks )
    BOOST_CHECK_CLOSE( sp.implied_resolving_time, sc.tau, 0.01 );
  BOOST_CHECK_CLOSE( activity_of( *on.results, "Cs137" ), sc.cs137, 1.0E-3 );
  BOOST_CHECK_CLOSE( activity_of( *on.results, "K40" ), sc.k40, 1.0E-3 );
  BOOST_CHECK( has_warning( *on.results, "of every peak" ) );   //a loss this large is pointed out
}//RecoversTauAtHighRate


// The pile-up relations (SumPeakUtils::pileup_*) against a simulated Poisson pulse train, where
//  pulses closer than tau merge into one recorded event: the recorded rate, the fraction of a
//  line's pulses recorded alone, and the two-pulse sums, from the observed rates.
BOOST_AUTO_TEST_CASE( PileupMatchesPoissonSimulation )
{
  for( const double x_true : { 0.02, 0.1, 0.25 } )
  {
    const double tau = 1.0, n = x_true / tau;   //arbitrary time unit
    const double p_a = 0.3, p_b = 0.2;          //pulse is line a, line b, or else something else
    std::mt19937_64 rng( 12345 );
    std::exponential_distribution<double> gap_dist( n );
    std::uniform_real_distribution<double> type_dist( 0.0, 1.0 );

    const size_t num_pulses = 4000000;
    double time = 0.0;
    size_t num_events = 0, alone_a = 0, alone_b = 0, sum_aa = 0, sum_ab = 0;
    vector<int> group;  //types of the pulses in the current group: 0 = a, 1 = b, 2 = other
    const auto close_group = [&](){
      if( group.empty() )
        return;
      num_events += 1;
      if( group.size() == 1 )
      {
        alone_a += (group[0] == 0);
        alone_b += (group[0] == 1);
      }else if( group.size() == 2 )
      {
        sum_aa += ((group[0] == 0) && (group[1] == 0));
        sum_ab += (((group[0] == 0) && (group[1] == 1)) || ((group[0] == 1) && (group[1] == 0)));
      }
      group.clear();
    };

    for( size_t i = 0; i < num_pulses; ++i )
    {
      const double gap = gap_dist( rng );
      time += gap;
      if( gap >= tau )
        close_group();
      const double u = type_dist( rng );
      group.push_back( (u < p_a) ? 0 : ((u < (p_a + p_b)) ? 1 : 2) );
    }
    close_group();

    const double recorded_rate = num_events / time;
    const double x = SumPeakUtils::pileup_tau_true_rate( tau * recorded_rate );
    BOOST_CHECK_CLOSE( x, x_true, 0.5 );

    // A line's pulses recorded alone: exp(-2 tau n)
    BOOST_CHECK_CLOSE( alone_a / (p_a * n * time), std::exp( -2.0*x ), 0.5 );

    // The sums, from the observed (alone) rates
    const double r_a = alone_a / time, r_b = alone_b / time;
    const double factor = SumPeakUtils::pileup_sum_in_factor( x );
    BOOST_CHECK_CLOSE( static_cast<double>(sum_aa), tau * factor * r_a * r_a * time, 3.0 );
    BOOST_CHECK_CLOSE( static_cast<double>(sum_ab), 2.0 * tau * factor * r_a * r_b * time, 3.0 );

    // ... and the resolving time back from the first-order one
    const double first_order_tau = sum_aa / (r_a * r_a * time);
    BOOST_CHECK_CLOSE( SumPeakUtils::pileup_tau_from_first_order( first_order_tau, recorded_rate ), tau, 3.0 );
  }//for( three rates )

  // Low-rate limits, and the inverse
  BOOST_CHECK_CLOSE( SumPeakUtils::pileup_sum_in_factor( 0.0 ), 1.0, 1.0E-12 );
  BOOST_CHECK_CLOSE( SumPeakUtils::pileup_sum_in_factor( 0.1 ), std::exp( 0.2 ) * (1.0 - std::exp( -0.1 )) / 0.1, 1.0E-10 );
  for( const double x : { 1.0E-6, 0.01, 0.3, 0.6 } )
    BOOST_CHECK_CLOSE( SumPeakUtils::pileup_tau_true_rate( x * std::exp( -x ) ), x, 1.0E-8 );
}//PileupMatchesPoissonSimulation


// A resolving time held at an entered value, with no sum peaks.
BOOST_AUTO_TEST_CASE( FixedTauAndWarnings )
{
  set_data_dir();
  const Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  spec.fit_time = true;    //but nothing to fit it from
  spec.resolving_time = sc.tau;

  const FitOut fixed = fit( make_input( sc, spec, false ) );
  BOOST_REQUIRE( fixed.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( fixed.results->random_sum );
  BOOST_CHECK( !fixed.results->random_sum->time_was_fit );
  BOOST_CHECK_CLOSE( fixed.results->random_sum->resolving_time, sc.tau, 1.0E-6 );
  BOOST_CHECK( has_warning( *fixed.results, "no usable sum peaks" ) );
  BOOST_CHECK_CLOSE( activity_of( *fixed.results, "Cs137" ), sc.cs137, 1.0E-3 );

  // The parameter is there, but constant
  const vector<ShieldingSourceFitCalc::FitParameter> &pars = fixed.pars.parameters();
  BOOST_REQUIRE( !pars.empty() );
  BOOST_CHECK_EQUAL( pars.back().name, "RandomSumTime" );
  BOOST_CHECK( pars.back().is_const );
  BOOST_CHECK_EQUAL( fixed.fcn->randomSumParIndex(), pars.size() - 1 );

  // No time at all
  spec.resolving_time = 0.0;
  const FitOut none = fit( make_input( sc, spec, false ) );
  BOOST_REQUIRE( none.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_CHECK( has_warning( *none.results, "no resolving time is known" ) );

  // An impossible time (a millisecond: a unit mix-up) is held at the dead time per count, saying so
  spec.resolving_time = 1.0E-3 * PhysicalUnits::second;
  const FitOut absurd = fit( make_input( sc, spec, false ) );
  BOOST_REQUIRE( absurd.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( absurd.results->random_sum );
  BOOST_CHECK( absurd.results->random_sum->resolving_time < 1.0E-4 * PhysicalUnits::second );
  BOOST_CHECK_CLOSE( absurd.results->random_sum->resolving_time, absurd.results->random_sum->resolving_time_upper, 1.0E-6 );
  BOOST_CHECK( has_warning( *absurd.results, "which is impossible" ) );
}//FixedTauAndWarnings


// A sum peak whose expected counts can not be computed is left out, saying why; a doubtful one is
//  used, with a caution - here one random summing could only give with an impossible resolving time.
BOOST_AUTO_TEST_CASE( UnusableSumPeaks )
{
  set_data_dir();
  const Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input( sc, spec, true, false );

  // A sum peak of a line that is not fit
  auto orphan = make_shared<PeakDef>( 1800.0, 0.6, 50.0 );
  orphan->setPeakAreaUncert( sqrt(50.0) );
  orphan->setSumPeak( 900.0f, 900.0f );
  orphan->useForShieldingSourceFit( true );
  input.foreground_peaks.push_back( orphan );

  // A "sum peak" that random summing could only give with an absurd resolving time
  auto big = make_shared<PeakDef>( 1460.82 + 1460.82, 0.6, 5.0E4 );
  big->setPeakAreaUncert( sqrt(5.0E4) );
  big->setSumPeak( 1460.82f, 1460.82f, nuc("K40") );
  big->useForShieldingSourceFit( true );
  input.foreground_peaks.push_back( big );

  const FitOut out = fit( input );
  BOOST_REQUIRE( out.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_CHECK_EQUAL( out.fcn->numSumPeaks(), 2 );
  BOOST_REQUIRE( out.results->random_sum );
  BOOST_CHECK( has_warning( *out.results, "not used" ) && has_warning( *out.results, "no fitted peak at 900" ) );
  BOOST_CHECK( has_warning( *out.results, "upper limit" ) );

  // The two sum peaks can not agree on a resolving time, which is pointed out
  BOOST_CHECK( has_warning( *out.results, "sigma from the model" ) );

  // Without the doubtful one, the resolving time comes back
  input.foreground_peaks.pop_back();
  const FitOut good = fit( input );
  BOOST_REQUIRE( good.results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_CHECK_EQUAL( good.fcn->numSumPeaks(), 1 );
  BOOST_REQUIRE( good.results->random_sum );
  BOOST_CHECK_EQUAL( good.results->random_sum->notes.size(), 1 );
  BOOST_CHECK_CLOSE( good.results->random_sum->resolving_time, sc.tau, 1.0E-3 );
  BOOST_CHECK_CLOSE( activity_of( *good.results, "Cs137" ), sc.cs137, 1.0E-3 );
}//UnusableSumPeaks


// The fit path (expected_peak_counts_imp) and the display path (energy_chi_contributions) agree,
//  and the resolving time's derivative is right.
BOOST_AUTO_TEST_CASE( ForwardModelParityAndDerivative )
{
  set_data_dir();
  Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  spec.resolving_time = 0.8E-6 * PhysicalUnits::second;
  const ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input( sc, spec, true );
  const auto fcn_pars = ShieldingSourceChi2Fcn::create( input );
  const shared_ptr<ShieldingSourceChi2Fcn> fcn = fcn_pars.first;
  const vector<double> params = fcn_pars.second.values();
  BOOST_REQUIRE_EQUAL( params.size(), fcn->numExpectedFitParameters() );

  ShieldingSourceChi2Fcn::NucMixtureCache mix1, mix2;
  const vector<double> fit_path = fcn->expected_peak_counts_imp<double>( params, mix1 );
  vector<GammaInteractionCalc::PeakDetail> details;
  const vector<GammaInteractionCalc::PeakResultPlotInfo> display
               = fcn->energy_chi_contributions( params, vector<double>(params.size(), 0.0), mix2, &details );
  BOOST_REQUIRE_EQUAL( fit_path.size(), display.size() );
  BOOST_REQUIRE_EQUAL( fit_path.size(), 4 );
  for( size_t i = 0; i < fit_path.size(); ++i )
    BOOST_CHECK_CLOSE( fit_path[i], display[i].expectedCounts, 1.0E-9 );

  // d(expected)/d(tau) through a Jet on the time parameter only, against a central difference.
  typedef ceres::Jet<double,1> Jet1;
  const size_t tau_index = fcn->randomSumParIndex();
  vector<Jet1> jet_params( params.size() );
  for( size_t i = 0; i < params.size(); ++i )
    jet_params[i] = Jet1( params[i] );
  jet_params[tau_index].v[0] = 1.0;

  ShieldingSourceChi2Fcn::NucMixtureCache mix3, mix4, mix5;
  const vector<Jet1> jets = fcn->expected_peak_counts_imp<Jet1>( jet_params, mix3 );

  const double h = 1.0E-4;   //microseconds
  vector<double> up = params, down = params;
  up[tau_index] += h;
  down[tau_index] -= h;
  const vector<double> f_up = fcn->expected_peak_counts_imp<double>( up, mix4 );
  const vector<double> f_down = fcn->expected_peak_counts_imp<double>( down, mix5 );
  BOOST_REQUIRE_EQUAL( jets.size(), f_up.size() );
  for( size_t i = 0; i < jets.size(); ++i )
  {
    const double numeric = (f_up[i] - f_down[i]) / (2.0*h);
    BOOST_CHECK_CLOSE( jets[i].a, fit_path[i], 1.0E-9 );
    BOOST_CHECK_CLOSE( jets[i].v[0], numeric, 1.0E-4 );
  }
}//ForwardModelParityAndDerivative


// The sum-in K of a normal peak: a sum of two lines landing on a fit peak adds counts to it.
BOOST_AUTO_TEST_CASE( SumInToNormalPeak )
{
  set_data_dir();
  Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  spec.fit_time = false;
  spec.resolving_time = sc.tau;

  // A Cs137 + "X" scene, where X's line at 798.8 keV sums with 661.66 keV onto K40's 1460.82 keV
  //  peak.  Here X is just an unassigned peak, which is all K needs.
  ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input( sc, spec, false );
  const double ax = 1.0E6;
  auto px = make_shared<PeakDef>( 1460.82 - 661.657, 0.6, ax );
  px->setPeakAreaUncert( sqrt(ax) );
  input.foreground_peaks.push_back( px );

  const auto fcn_pars = ShieldingSourceChi2Fcn::create( input );
  const vector<double> &ks = fcn_pars.first->randomSumK();
  BOOST_REQUIRE_EQUAL( ks.size(), 2 );
  const double a662 = input.foreground_peaks[0]->peakArea();
  BOOST_CHECK_EQUAL( ks[0], 0.0 );
  BOOST_CHECK_CLOSE( ks[1], 2.0 * a662 * ax / sc.live_time, 1.0E-9 );
}//SumInToNormalPeak


// A sum peak whose two lines are a decay cascade gets the cascade's sum counts: as many as a simple
//  estimate gives, the same in both forward models, independent of the source age, and whether or
//  not the lines are also corrected for cascade summing.
BOOST_AUTO_TEST_CASE( CascadeSumPeak )
{
  set_data_dir();

  const double activity = 3.7E4 * PhysicalUnits::bq;
  const double live_time = 3600.0 * PhysicalUnits::second;
  const double distance = 10.0 * PhysicalUnits::cm;

  const auto make_cascade_input = [&]( const shared_ptr<DetectorPeakResponse> &drf, const bool correct_lines ) {
    auto foreground = make_shared<SpecUtils::Measurement>();
    foreground->set_gamma_counts( make_shared<vector<float>>( 4, 1.0E5f ),
                                  static_cast<float>(live_time), static_cast<float>(live_time) );

    std::deque<std::shared_ptr<const PeakDef>> peaks;
    for( const double energy : { 80.9979, 356.0129 } )
    {
      auto p = make_shared<PeakDef>( energy, 0.5, 1.0E6 );
      p->setPeakAreaUncert( 1.0E3 );
      const auto g = find_gamma( nuc("Ba133"), energy );
      p->setNuclearTransition( nuc("Ba133"), g.first, g.second, PeakDef::NormalGamma );
      p->useForShieldingSourceFit( true );
      peaks.push_back( p );
    }

    auto sum = make_shared<PeakDef>( 437.01, 0.55, 1.0E4 );
    sum->setPeakAreaUncert( 100.0 );
    sum->setSumPeak( 80.9979f, 356.0129f, nuc("Ba133") );
    sum->useForShieldingSourceFit( true );
    peaks.push_back( sum );

    ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
    options.attenuate_for_air = false;
    options.drf_uncert_method = ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    options.correct_for_cascade_summing = correct_lines;
    options.random_sum.enabled = true;
    options.random_sum.fit_time = false;
    options.random_sum.resolving_time = 0.0;   //only the cascade part

    ShieldingSourceChi2Fcn::ShieldSourceInput input;
    input.config.distance = distance;
    input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
    input.config.sources = { make_src( "Ba133", activity ) };
    input.config.options = options;
    input.detector = drf;
    input.foreground = foreground;
    input.foreground_peaks = peaks;
    input.supplemental_options.compute = false;
    return input;
  };//make_cascade_input

  const shared_ptr<DetectorPeakResponse> drf = cascade_drf();
  const auto fcn_pars = ShieldingSourceChi2Fcn::create( make_cascade_input( drf, true ) );
  const shared_ptr<ShieldingSourceChi2Fcn> fcn = fcn_pars.first;
  BOOST_REQUIRE_EQUAL( fcn->numSumPeaks(), 1 );
  BOOST_REQUIRE( fcn->sumPeakHasCascadePart( fcn->peaks().back() ) );

  vector<double> params = fcn_pars.second.values();
  ShieldingSourceChi2Fcn::NucMixtureCache mix1, mix2;
  const vector<double> counts = fcn->expected_peak_counts_imp<double>( params, mix1 );
  BOOST_REQUIRE_EQUAL( counts.size(), 3 );
  const double pure_sum = counts[2];
  BOOST_CHECK_GT( pure_sum, 0.0 );

  // Display path, and its log of the cascade part
  vector<GammaInteractionCalc::PeakDetail> details;
  const auto display = fcn->energy_chi_contributions( params, vector<double>(params.size(), 0.0), mix2, &details );
  BOOST_REQUIRE_EQUAL( display.size(), 3 );
  for( size_t i = 0; i < 3; ++i )
    BOOST_CHECK_CLOSE( display[i].expectedCounts, counts[i], 1.0E-9 );
  BOOST_CHECK( details[2].isSumPeak );
  BOOST_CHECK_CLOSE( details[2].sumCascadeCounts, pure_sum, 1.0E-9 );
  BOOST_CHECK_SMALL( details[2].sumLineCounts, 1.0E-6*pure_sum );

  // A simple estimate: A LT sum_pairs P_ij eps_i eps_j, over the cascade pairs that sum to 437 keV.
  //  The engine also has the angular correlation (more sums), and loses the sums a third coincident
  //  photon - mostly the Cs K x-rays every Ba133 electron capture gives - is detected with (fewer
  //  sums); at 10 cm the latter wins, by about 20 %.
  {
    const SumPeakUtils::NuclideCascades casc = SumPeakUtils::nuclide_cascades( nuc("Ba133") );
    double estimate = 0.0;
    const vector<pair<double,double>> pairs{ {80.9979, 356.0129}, {53.1622, 383.8485}, {160.612, 276.3989} };
    for( const pair<double,double> &p : pairs )
    {
      const double prob = SumPeakUtils::cascade_pair_probability( casc, p.first, 0.3, p.second, 0.3 );
      const double eps1 = fcn->pointSourceFepEff( p.first ).value;
      const double eps2 = fcn->pointSourceFepEff( p.second ).value;
      estimate += activity * (live_time / PhysicalUnits::second) * prob * eps1 * eps2;
    }
    BOOST_TEST_MESSAGE( "Ba133 437 keV cascade sum: engine " << pure_sum << ", estimate " << estimate );
    BOOST_CHECK_GT( pure_sum / estimate, 0.70 );
    BOOST_CHECK_LT( pure_sum / estimate, 1.10 );
  }

  // Independent of the age, given the activity at the measurement
  {
    vector<double> aged = params;
    aged[1] = 3.0 * params[1];
    ShieldingSourceChi2Fcn::NucMixtureCache mix3;
    const vector<double> aged_counts = fcn->expected_peak_counts_imp<double>( aged, mix3 );
    BOOST_CHECK_CLOSE( aged_counts[2], pure_sum, 0.1 );
  }

  // Without cascade summing correction nothing models the cascade part: the sum peak is used as a
  //  random sum, with a caution saying so, and the lines are not corrected.
  {
    const auto fcn_pars_off = ShieldingSourceChi2Fcn::create( make_cascade_input( drf, false ) );
    BOOST_CHECK_EQUAL( fcn_pars_off.first->numSumPeaks(), 1 );
    BOOST_CHECK( !fcn_pars_off.first->sumPeakHasCascadePart( fcn_pars_off.first->peaks().back() ) );
    BOOST_REQUIRE_EQUAL( fcn_pars_off.first->randomSumNotes().size(), 1 );
    BOOST_CHECK( SpecUtils::icontains( fcn_pars_off.first->randomSumNotes()[0], "correction is off" ) );
    ShieldingSourceChi2Fcn::NucMixtureCache mix4;
    const vector<double> off_counts = fcn_pars_off.first->expected_peak_counts_imp<double>(
                                                                    fcn_pars_off.second.values(), mix4 );
    BOOST_REQUIRE_EQUAL( off_counts.size(), 3 );
    BOOST_CHECK_EQUAL( off_counts[2], 0.0 );        //no resolving time either
    BOOST_CHECK_GT( off_counts[1], counts[1] );     //356 keV does not sum out
  }

  // A sum peak with a cascade part sets the resolving time too
  {
    ShieldingSourceChi2Fcn::ShieldSourceInput input = make_cascade_input( drf, true );
    input.config.options.random_sum.fit_time = true;
    input.config.options.random_sum.resolving_time = 0.5E-6 * PhysicalUnits::second;
    const auto fit_pars = ShieldingSourceChi2Fcn::create( input );
    BOOST_CHECK( fit_pars.first->randomSumTimeIsFit() );
    BOOST_CHECK( !fit_pars.second.parameters().back().is_const );
    BOOST_CHECK( fit_pars.first->randomSumNotes().empty() );
  }

  // A DRF without total efficiency can not give the cascade part (or correct the lines): the sum
  //  peak is used as a random sum, saying so.
  {
    auto plain = make_shared<DetectorPeakResponse>();
    plain->fromExpOfLogPowerSeries( {0.0f, 0.0f}, {}, distance, 5*PhysicalUnits::cm, PhysicalUnits::keV,
                                    0, 3000*PhysicalUnits::keV,
                                    DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    const auto plain_pars = ShieldingSourceChi2Fcn::create( make_cascade_input( plain, false ) );
    BOOST_CHECK_EQUAL( plain_pars.first->numSumPeaks(), 1 );
    BOOST_REQUIRE_EQUAL( plain_pars.first->randomSumNotes().size(), 1 );
    BOOST_CHECK( SpecUtils::icontains( plain_pars.first->randomSumNotes()[0], "decay cascade of Ba133" ) );
  }
}//CascadeSumPeak


// The JSON and both report templates carry the random-summing results.
BOOST_AUTO_TEST_CASE( ReportsRender )
{
  set_data_dir();
  const Scene sc;

  RandomSumSpec spec;
  spec.enabled = true;
  ShieldingSourceChi2Fcn::ShieldSourceInput input = make_input( sc, spec, true );
  auto orphan = make_shared<PeakDef>( 1800.0, 0.6, 50.0 );
  orphan->setPeakAreaUncert( sqrt(50.0) );
  orphan->setSumPeak( 900.0f, 900.0f );
  orphan->useForShieldingSourceFit( true );
  input.foreground_peaks.push_back( orphan );

  const FitOut out = fit( input );
  BOOST_REQUIRE( out.results->random_sum );

  nlohmann::json data;
  data["Filename"] = "test.n42";
  data["HasFitResults"] = true;
  data["HasErrorMessage"] = false;
  for( const char *asset : { "D3_JS", "SpectrumChart_JS", "SpectrumChart_CSS",
                             "ShieldingSourceFitPlot_JS", "ShieldingSourceFitPlot_CSS" } )
    data[asset] = "";
  BatchInfoLog::add_exe_info_to_json( data );
  BatchInfoLog::shield_src_fit_results_to_json( *out.results, nullptr, true, data );

  BOOST_REQUIRE( data.contains("RandomSumming") );
  BOOST_CHECK( data["HasRandomSumming"].get<bool>() );
  BOOST_CHECK( data["ActShieldFitSetup"]["FitOptions"]["CorrectForRandomSumming"].get<bool>() );
  BOOST_CHECK( data["RandomSumming"]["TimeWasFit"].get<bool>() );
  BOOST_CHECK_CLOSE( data["RandomSumming"]["Time_us"].get<double>(), 0.6, 1.0E-3 );
  BOOST_CHECK_EQUAL( data["RandomSumming"]["SumPeaks"].size(), 2 );
  BOOST_CHECK_EQUAL( data["RandomSumming"]["Notes"].size(), 1 );

  bool found_sum_peak = false, found_loss = false;
  for( const nlohmann::json &peak : data["PeaksUsedForActivityFitting"]["Peaks"] )
  {
    found_sum_peak = found_sum_peak || peak["IsSumPeak"].get<bool>();
    found_loss = found_loss || peak.contains("RandomSumCorrection");
  }
  BOOST_CHECK( found_sum_peak && found_loss );

  const string tmplt_dir = BatchInfoLog::default_template_dir();
  BatchPeak::BatchPeakFitOptions options;
  const BatchInfoLog::TemplateRenderType type = BatchInfoLog::TemplateRenderType::ActShieldIndividual;
  inja::Environment batch_env = BatchInfoLog::get_default_inja_env( tmplt_dir );
  inja::Environment gui_env = BatchInfoLog::get_default_inja_env( tmplt_dir );

  for( const bool is_gui : { false, true } )
  {
    string txt, html;
    BOOST_REQUIRE_NO_THROW( txt = is_gui ? gui_env.render_file( "std_fit_log.tmplt.txt", data )
                                         : BatchInfoLog::render_template( "txt", batch_env, type, options, data ) );
    BOOST_REQUIRE_NO_THROW( html = is_gui ? gui_env.render_file( "act_fit.tmplt.html", data )
                                          : BatchInfoLog::render_template( "html", batch_env, type, options, data ) );

    BOOST_CHECK_MESSAGE( txt.find( "Random (pile-up) summing corrected for: resolving time" ) != string::npos, txt );
    BOOST_CHECK_MESSAGE( txt.find( "Sum peak 1323.31 keV (661.657 + 661.657, Cs137)" ) != string::npos, txt );
    BOOST_CHECK_MESSAGE( txt.find( "\n    Sum peak 2122.48 keV (661.657 + 1460.82)" ) != string::npos, txt );  //on its own line
    BOOST_CHECK( txt.find( "random summing multiplier" ) != string::npos );
    BOOST_CHECK( html.find( "RandomSumSummary" ) != string::npos );
    BOOST_CHECK( html.find( "no fitted peak at 900" ) != string::npos );
  }//for( is_gui )
}//ReportsRender
