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

/* Tests the optional coincidence-summing correction of Make Detector Response's efficiency points
 (MakeDrfSumming.h), as the DRF workspace makes it, and the pile-up resolving time the DRF then
 carries (DetectorPeakResponse::pileupResolvingTime):
 - the factors are the Activity/Shielding fit's, computed with the DRF of the uncorrected fit, and
   divided out of the points; Cs-137 gets only the pile-up loss, Co-60's cascade summing is about the
   partner's total efficiency;
 - off by default, and refused without the detector's total efficiency;
 - one resolving time, fit to sum peaks, or entered (and used when there are none);
 - the factors and the resolving time are kept through the DRF's XML, its database extras, and the
   characterization file, which restores the option; the resolving time is not in the hash;
 - the Activity/Shielding fit uses the detector's resolving time when none is entered.
 No Wt session is needed.
 */

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <sstream>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE test_MakeDrfSumming_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/ContentHasher.h"
#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/DrfModifyCalc.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/MakeDrfSumming.h"
#include "InterSpec/MakeDrfWorkspace.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DetectorGeometryState.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

using namespace std;
using Workspace = MakeDrfWorkspace;

namespace
{
/** Gives the tests MakeDrfWorkspace's sample inputs, to compute factors with the same inputs it does. */
struct WsAccess : public MakeDrfWorkspace
{
  using MakeDrfWorkspace::sampleInput;
  using MakeDrfWorkspace::entrySources;
};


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
  }
  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.reactiongamma.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( datadir, "sandia.decay.xml" ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//set_data_dir()


const SandiaDecay::Nuclide *nuclide( const string &name )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );
  const SandiaDecay::Nuclide * const nuc = db->nuclide( name );
  BOOST_REQUIRE_MESSAGE( nuc, "No nuclide " << name );
  return nuc;
}//nuclide(...)


SpecUtils::time_point_t when( const string &text )
{
  const SpecUtils::time_point_t t = SpecUtils::time_from_string( text );
  BOOST_REQUIRE_MESSAGE( !SpecUtils::is_special( t ), "Bad time " << text );
  return t;
}


const double sm_live_time = 1000.0;
const double sm_us = 1.0E-6 * PhysicalUnits::second;


/** A Gaussian peak assigned to `nuc`'s line nearest `energy` (and centered on it). */
shared_ptr<PeakDef> make_peak( const SandiaDecay::Nuclide *nuc, const double energy,
                               const double sigma, const double area )
{
  shared_ptr<PeakDef> peak = make_shared<PeakDef>( energy, sigma, area );
  peak->setAmplitudeUncert( sqrt( std::max( area, 1.0 ) ) );
  peak->setSigmaUncert( 0.01*sigma );

  const SandiaDecay::Transition *transition = nullptr;
  size_t index = 0;
  PeakDef::SourceGammaType type = PeakDef::NormalGamma;
  PeakDef::findNearestPhotopeak( nuc, energy, 0.5, false, -1.0, transition, index, type );
  BOOST_REQUIRE_MESSAGE( transition, "No " << nuc->symbol << " line near " << energy << " keV" );
  peak->setNuclearTransition( nuc, transition, static_cast<int>(index), type );
  peak->setMean( peak->gammaParticleEnergy() );

  return peak;
}//make_peak(...)


/** A flat spectrum of `continuum` counts in each of 4096 0.5 keV channels: what sets the pile-up
 rate (~20 kcps for 5000), as the peaks are small next to it. */
shared_ptr<SpecUtils::Measurement> make_spectrum( const double continuum )
{
  const size_t nchannel = 4096;
  shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(continuum) );
  shared_ptr<SpecUtils::Measurement> m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );
  shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 0.5f }, {} );
  m->set_energy_calibration( cal );
  m->set_start_time( when( "2023-06-16T13:35:36" ) );
  return m;
}//make_spectrum(...)


Workspace::SourceSpec make_source( const string &nuc, const double distance )
{
  Workspace::SourceSpec spec;
  spec.nuclide = nuclide( nuc );
  spec.activity = 370.3E3 * PhysicalUnits::bq;
  spec.activityUncert = 0.006 * spec.activity;
  spec.referenceTime = when( "2021-05-18T00:00:00" );
  spec.distance = distance;
  spec.distanceUncert = 1.0 * PhysicalUnits::mm;
  return spec;
}//make_source(...)


/** A 6 cm by 5.5 cm HPGe cylinder, 5 mm behind a 1 mm aluminum endcap: a full geometry, but - with
 only the instant, curve-transfer response - no total efficiency. */
Workspace::Geometry hpge_geometry()
{
  DetectorGeometryState state;
  state.shape = 0;
  const vector<string> &crystals = CeeLoUtils::crystalMaterialNames();
  const vector<string>::const_iterator hpge = std::find( begin(crystals), end(crystals), "HPGe" );
  BOOST_REQUIRE( hpge != end(crystals) );
  state.crystalMaterial = static_cast<int>( hpge - begin(crystals) );
  state.dim1 = "6 cm";
  state.dim2 = "55 mm";
  state.deadFront = "0.7 mm";
  DetectorGeometryState::Layer gap, endcap;
  gap.material = "vacuum";
  gap.frontThickness = gap.sideThickness = "5 mm";
  endcap.material = "Al";
  endcap.frontThickness = endcap.sideThickness = "1 mm";
  state.layers = { gap, endcap };

  Workspace::Geometry geom;
  geom.descriptor = make_shared<const ceelo::GeometryDescriptor>( DetectorGeometryCalc::toDescriptor( state ) );
  return geom;
}//hpge_geometry()


/** Describes the detector of `ws` as the example HPGe whose Monte Carlo response InterSpec ships
 (CascadeSummingCalc::exampleDetector), and gives it that response: what has a total efficiency. */
void set_monte_carlo_detector( Workspace &ws )
{
  const shared_ptr<const DetectorPeakResponse> example = GammaInteractionCalc::CascadeSummingCalc::exampleDetector();
  BOOST_REQUIRE_MESSAGE( example, "The example detector response could not be loaded" );
  const shared_ptr<const ceelo::DetectorResponse> response = example->ceeloResponse();
  BOOST_REQUIRE( response && response->tot_eff.characterized() );

  Workspace::Geometry geom;
  geom.descriptor = make_shared<const ceelo::GeometryDescriptor>( response->descriptor );
  geom.efficiencyMultiple = response->efficiency_scale;
  ws.setGeometry( geom );

  Workspace::McResponse mc;
  mc.response = ceelo::DetectorResponse::from_xml_string( response->to_xml_string() );
  mc.madeWith = "the example detector's";
  ws.setMcResponse( std::move(mc) );
  BOOST_REQUIRE( ws.mcResponse() );
}//set_monte_carlo_detector(...)


/** The areas a detector with this intrinsic efficiency (in MeV) gives, on a flat disk of 6 cm. */
double placeholder_eff( const double energy_kev, const double distance )
{
  const vector<float> coefs{ -1.6f, -0.9f, -0.1f };
  return DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy_kev/1000.0), coefs )
         * DetectorPeakResponse::fractionalSolidAngle( 6.0*PhysicalUnits::cm, distance );
}


/** A workspace with the example Monte Carlo detector and one entry: Cs-137 and Co-60 together at
 `distance`, their three lines' areas from #placeholder_eff, on a spectrum of ~20 kcps.
 `extra_peaks` are added. */
void setup_workspace( Workspace &ws, const double distance,
                      const vector<shared_ptr<PeakDef>> &extra_peaks = {} )
{
  set_monte_carlo_detector( ws );

  Workspace::Entry entry;
  entry.key = "cs_co";
  entry.fileName = "cs_co.n42";
  entry.sampleNumbers = "1";
  entry.spectrum = make_spectrum( 5000.0 );
  entry.liveTime = entry.realTime = sm_live_time;
  entry.startTime = when( "2023-06-16T13:35:36" );
  entry.sources = { make_source( "Cs137", distance ), make_source( "Co60", distance ) };
  entry.peaks = { make_peak( nuclide("Cs137"), 661.66, 0.8, 1000.0 ),
                  make_peak( nuclide("Co60"), 1173.23, 1.0, 1000.0 ),
                  make_peak( nuclide("Co60"), 1332.49, 1.05, 1000.0 ) };
  const int id = ws.addOrReplaceEntry( entry );

  // The areas the placeholder efficiency gives
  const Workspace::Computed computed = ws.compute( true );
  for( const Workspace::Point &point : computed.points )
  {
    BOOST_REQUIRE( point.point.status == MakeDrfCalc::PeakPoint::Status::Used );
    const double area = placeholder_eff( point.point.energy, distance ) * point.point.sourceRate * sm_live_time;
    shared_ptr<PeakDef> peak = make_shared<PeakDef>( *entry.peaks.at( point.peak ) );
    peak->setAmplitude( area );
    peak->setAmplitudeUncert( sqrt( area ) );
    entry.peaks.at( point.peak ) = peak;
  }
  for( const shared_ptr<PeakDef> &p : extra_peaks )
    entry.peaks.push_back( p );

  BOOST_REQUIRE_EQUAL( ws.addOrReplaceEntry( entry ), id );
}//setup_workspace(...)


/** The fit point of `ws`'s fit at `energy` (keV, within 0.5). */
const Workspace::Point &point_at( const Workspace::Fit &fit, const double energy )
{
  for( const Workspace::Point &p : fit.computed.points )
  {
    if( (p.point.status == MakeDrfCalc::PeakPoint::Status::Used) && (fabs( p.point.energy - energy ) < 0.5) )
      return p;
  }
  BOOST_FAIL( "No point at " << energy << " keV" );
  return fit.computed.points.front();
}//point_at(...)


/** The fraction of events not lost to pile-up, as the correction defines it. */
double expected_pileup_loss( const SpecUtils::Measurement &spectrum, const double tau )
{
  const double rate = spectrum.gamma_count_sum() / spectrum.live_time();
  return exp( -2.0 * SumPeakUtils::pileup_tau_true_rate( tau * rate ) );
}


/** An unassigned peak at 1332.49 - 661.66 keV: with Cs-137's 662 keV peak, it random-sums into
 Co-60's 1332 keV line (by ~0.1% of it at 1 us, for the areas at 5 cm). */
shared_ptr<PeakDef> sum_in_peak()
{
  const double area = 3.0E5;
  shared_ptr<PeakDef> peak = make_shared<PeakDef>( 1332.49 - 661.66, 0.8, area );
  peak->setAmplitudeUncert( sqrt( area ) );
  return peak;
}//sum_in_peak()


/** How far, in percent, a point whose correction is redone for another resolving time may be from one
 corrected with that time from the start.  The random-summing part is redone exactly, the cascade
 part is kept - but a correction large enough for a second pass (MakeDrfCalc::summingSecondPassWanted,
 as these are: 20 kcps, 5 cm) has its cascade part go by the corrected efficiency, which the time
 changes: by about (1 - cascade factor) x the change in F. */
double redone_tolerance( const MeasuredEffPoint &from, const MeasuredEffPoint &to )
{
  return 0.01 + 120.0 * fabs( 1.0 - from.cascadeFactor ) * fabs( to.summingFactor - from.summingFactor );
}


/** The measured points of the DRF `ws` assembles from a fit with `options`. */
vector<MeasuredEffPoint> fit_points( Workspace &ws, const Workspace::FitOptions &options )
{
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "points", "" );
  BOOST_REQUIRE( drf->measuredPoints() );
  return drf->measuredPoints()->points();
}//fit_points(...)


/** `drf` written to XML and read back. */
shared_ptr<DetectorPeakResponse> xml_round_trip( const DetectorPeakResponse &drf )
{
  rapidxml::xml_document<char> doc;
  drf.toXml( &doc, &doc );
  string xml;
  rapidxml::print( std::back_inserter(xml), doc, 0 );

  rapidxml::xml_document<char> doc2;
  doc2.parse<rapidxml::parse_trim_whitespace>( &xml[0] );
  shared_ptr<DetectorPeakResponse> answer = make_shared<DetectorPeakResponse>();
  answer->fromXml( doc2.first_node( "DetectorPeakResponse" ) );
  return answer;
}//xml_round_trip(...)
}//namespace


BOOST_AUTO_TEST_CASE( off_by_default )
{
  set_data_dir();
  BOOST_CHECK( !Workspace::FitOptions().summing.enabled );
  BOOST_CHECK( !MakeDrfCalc::SummingOptions().enabled );
  BOOST_CHECK( MakeDrfCalc::SummingOptions().fitResolvingTime );

  Workspace ws;
  setup_workspace( ws, 5.0*PhysicalUnits::cm );
  const Workspace::Computed computed = ws.compute( true );
  const Workspace::Fit &fit = ws.fit( ws.fitOptions() );
  BOOST_CHECK( !fit.summing );
  BOOST_CHECK( !fit.results.pileupResolvingTime );

  // The points are as measured
  for( const Workspace::Point &p : fit.computed.points )
  {
    BOOST_CHECK( !p.point.measured.summingCorrected() );
    BOOST_CHECK( !p.summing.computed );
    const Workspace::Point *before = nullptr;
    for( const Workspace::Point &c : computed.points )
      before = (c.peak == p.peak) ? &c : before;
    BOOST_REQUIRE( before );
    BOOST_CHECK_EQUAL( p.point.measured.efficiency, before->point.measured.efficiency );
  }

  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "off", "" );
  BOOST_CHECK( !drf->pileupResolvingTime() );
}//BOOST_AUTO_TEST_CASE( off_by_default )


BOOST_AUTO_TEST_CASE( factors_are_divided_out )
{
  set_data_dir();
  const double distance = 5.0 * PhysicalUnits::cm;
  const double tau = 1.0 * sm_us;

  Workspace ws;
  setup_workspace( ws, distance );

  Workspace::FitOptions options = ws.fitOptions();
  const Workspace::Fit &fit0 = ws.fit( options );
  const vector<float> coefs0 = fit0.results.eff.coefs;
  map<double,float> measured_eff;  //energy -> efficiency as measured
  for( const Workspace::Point &p : fit0.computed.points )
    measured_eff[p.point.energy] = p.point.measured.efficiency;
  const shared_ptr<DetectorPeakResponse> drf0 = ws.assembleDrf( "uncorrected", "" );
  BOOST_REQUIRE( GammaInteractionCalc::CascadeSummingCalc::drfHasNeededInfo( drf0 ) );
  BOOST_CHECK( MakeDrfCalc::whyNoSummingCorrection( drf0 ).empty() );

  // The DRF the factors are computed with: the uncorrected fit's, its response (which the example
  //  detector's is not) corrected to the points
  BOOST_REQUIRE( ws.mcResponse() && ws.mcResponse()->response->grounding.empty() );
  const shared_ptr<const DetectorPeakResponse> summing_drf0
              = MakeDrfCalc::summingDrf( fit0.measured, fit0.geometry, fit0.results, ws.mcResponse()->response );
  BOOST_REQUIRE( summing_drf0->ceeloResponse() && !summing_drf0->ceeloResponse()->grounding.empty() );
  BOOST_CHECK( ws.mcResponse()->response->grounding.empty() );  //not changed

  // The factors as computed directly, with the DRF of the uncorrected fit
  options.summing.enabled = true;
  options.summing.fitResolvingTime = false;
  options.summing.resolvingTime = tau;
  const Workspace::Entry &entry = ws.entries().front();
  MakeDrfCalc::SummingSpectrum spec;
  spec.input = WsAccess::sampleInput( entry, WsAccess::entrySources( entry ) );
  spec.spectrum = entry.spectrum;
  spec.label = "test";
  const MakeDrfCalc::SummingResult direct = MakeDrfCalc::summingFactors( { spec }, summing_drf0, options.summing, true );
  BOOST_REQUIRE_EQUAL( direct.factors.size(), 1u );
  BOOST_CHECK_CLOSE( direct.resolvingTime, tau, 1.0E-9 );
  BOOST_CHECK( !direct.resolvingTimeFit );

  // The workspace fit with the correction
  const Workspace::Fit &fit = ws.fit( options );
  BOOST_REQUIRE( fit.summing );
  BOOST_CHECK_CLOSE( fit.summing->resolvingTime, tau, 1.0E-9 );
  for( const string &w : fit.summing->warnings )
    BOOST_TEST_MESSAGE( "Note: " << w );

  const double loss = expected_pileup_loss( *entry.spectrum, tau );
  BOOST_CHECK_LT( loss, 0.97 );  //~20 kcps at 1 us: a few percent

  for( const double energy : { 661.66, 1173.23, 1332.49 } )
  {
    const Workspace::Point &p = point_at( fit, energy );
    const MakeDrfCalc::SummingFactor &f = p.summing;
    BOOST_REQUIRE( f.computed );

    // As computed directly - but for the second pass's change to the cascade part (this correction is
    //  large enough to want one, see below) - and divided out of the point, which records it
    const MakeDrfCalc::SummingFactor &d = direct.factors[0].at( p.peak );
    BOOST_CHECK_CLOSE( f.pileupLoss, d.pileupLoss, 1.0E-9 );
    BOOST_CHECK_SMALL( f.factor - d.factor, 0.1*fabs( 1.0 - f.factor ) );
    BOOST_CHECK( (f.cascadeOut == 1.0) || (f.cascadeOut < d.cascadeOut) );  //the corrected efficiency is higher
    BOOST_CHECK_CLOSE( f.factor, f.cascadeFactor()*f.pileupLoss + f.randomSumIn, 1.0E-9 );
    BOOST_CHECK_CLOSE( p.point.measured.efficiency * f.factor, measured_eff[p.point.energy], 1.0E-4 );
    BOOST_CHECK_CLOSE( p.point.measured.summingFactor, f.factor, 1.0E-4 );
    BOOST_CHECK_CLOSE( p.point.measured.cascadeFactor, f.cascadeFactor(), 1.0E-4 );
    BOOST_CHECK_CLOSE( p.point.measured.pileupLoss, f.pileupLoss, 1.0E-4 );
    BOOST_CHECK_CLOSE( p.data.summing_factor, f.factor, 1.0E-4 );

    // Every line loses the same fraction to pile-up
    BOOST_CHECK_CLOSE( f.pileupLoss, loss, 1.0E-3 );
  }//for( loop over lines )

  // Cs-137's 662 keV line has no cascade partner
  const MakeDrfCalc::SummingFactor &cs = point_at( fit, 661.66 ).summing;
  BOOST_CHECK( cs.cascadeComputed );
  BOOST_CHECK_CLOSE( cs.cascadeOut, 1.0, 1.0E-6 );
  BOOST_CHECK_SMALL( cs.cascadeIn, 1.0E-6 );

  // Co-60's 1173 keV gamma is followed by the 1332 keV one in (nearly) every decay, so it is summed
  //  out by about that line's total efficiency at the source (the angular correlation is a few %)
  const MakeDrfCalc::SummingFactor &co1173 = point_at( fit, 1173.23 ).summing;
  BOOST_CHECK( co1173.cascadeComputed );
  const double tot1332 = GammaInteractionCalc::CascadeSummingCalc::detectorTotEffAbs( summing_drf0, 1332.49, 0.0, 0.0, distance );
  BOOST_TEST_MESSAGE( "Co60 1173 keV: c_out " << co1173.cascadeOut << ", total efficiency of 1332 keV " << tot1332 );
  BOOST_CHECK_GT( 1.0 - co1173.cascadeOut, 0.01 );
  BOOST_CHECK_CLOSE( 1.0 - co1173.cascadeOut, tot1332, 20.0 );

  // The corrected curve is higher by about the factor (the example response is not corrected to the
  //  points, so the DRF's efficiency is its own either way), and the DRF carries the resolving time
  BOOST_REQUIRE( fit.results.effInMeV );
  const double ratio = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( 1.17323f, fit.results.eff.coefs )
                       / DetectorPeakResponse::expOfLogPowerSeriesEfficiency( 1.17323f, coefs0 );
  BOOST_TEST_MESSAGE( "Curve at 1173 keV, corrected over uncorrected: " << ratio << "; factor " << co1173.factor );
  BOOST_CHECK_GT( ratio, 1.0 + 0.5*(1.0 - co1173.factor) );
  const shared_ptr<DetectorPeakResponse> drf1 = ws.assembleDrf( "corrected", "" );
  BOOST_REQUIRE( drf1->pileupResolvingTime() );
  BOOST_CHECK_CLOSE( drf1->pileupResolvingTime()->value, tau, 1.0E-9 );
  BOOST_CHECK( !drf1->pileupResolvingTime()->fromSumPeaks );

  // A 6% correction changes the efficiency the cascade part goes by enough to want a second pass, with
  //  the corrected fit's DRF; a third would change them by a small part of the correction
  const shared_ptr<const DetectorPeakResponse> summing_drf1
              = MakeDrfCalc::summingDrf( fit.measured, fit.geometry, fit.results, ws.mcResponse()->response );
  const MakeDrfCalc::SummingResult again = MakeDrfCalc::summingFactors( { spec }, summing_drf1, options.summing, true );
  BOOST_CHECK( MakeDrfCalc::summingSecondPassWanted( direct ) );
  for( const double energy : { 661.66, 1173.23, 1332.49 } )
  {
    const Workspace::Point &p = point_at( fit, energy );
    BOOST_CHECK_SMALL( again.factors[0].at( p.peak ).factor - p.summing.factor, 1.0E-2*fabs( 1.0 - p.summing.factor ) + 1.0E-6 );
  }
}//BOOST_AUTO_TEST_CASE( factors_are_divided_out )


BOOST_AUTO_TEST_CASE( needs_total_efficiency )
{
  set_data_dir();
  Workspace ws;
  setup_workspace( ws, 10.0*PhysicalUnits::cm );

  Workspace::FitOptions options = ws.fitOptions();
  options.summing.enabled = true;
  options.summing.resolvingTime = 1.0 * sm_us;
  BOOST_REQUIRE_NO_THROW( ws.fit( options ) );

  // A full geometry, but only the instant response carried from the curve; and just a diameter
  Workspace::Geometry disk;
  disk.diameter = 6.0 * PhysicalUnits::cm;
  for( const Workspace::Geometry &geom : { hpge_geometry(), disk } )
  {
    ws.setGeometry( geom );
    BOOST_CHECK( !ws.mcResponse() );
    options.summing.enabled = true;
    BOOST_CHECK_THROW( ws.fit( options ), std::runtime_error );
    BOOST_CHECK( !ws.lastFit() );  //nothing kept

    options.summing.enabled = false;
    BOOST_REQUIRE_NO_THROW( ws.fit( options ) );
    const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "no total", "" );
    BOOST_CHECK( !MakeDrfCalc::whyNoSummingCorrection( drf ).empty() );
    BOOST_CHECK_THROW( MakeDrfCalc::summingFactors( {}, drf, options.summing, true ), std::runtime_error );
  }
}//BOOST_AUTO_TEST_CASE( needs_total_efficiency )


BOOST_AUTO_TEST_CASE( resolving_time )
{
  set_data_dir();
  const double distance = 20.0 * PhysicalUnits::cm;
  const double tau_true = 0.8 * sm_us;

  // The Cs-137 self-sum peak at 1323 keV a resolving time of `tau_true` gives
  Workspace probe;
  setup_workspace( probe, distance );
  const shared_ptr<const PeakDef> cs_peak = probe.entries().front().peaks.front();
  const shared_ptr<const SpecUtils::Measurement> spectrum = probe.entries().front().spectrum;
  const double rate = spectrum->gamma_count_sum() / sm_live_time;
  const double x = SumPeakUtils::pileup_tau_true_rate( tau_true * rate );
  const double a662 = cs_peak->peakArea();
  const double sum_area = tau_true * (a662 * a662 / sm_live_time) * SumPeakUtils::pileup_sum_in_factor( x );
  BOOST_REQUIRE_GT( sum_area, 50.0 );

  shared_ptr<PeakDef> sum_peak = make_shared<PeakDef>( 2.0*661.657, 1.15/2.35482, sum_area );
  sum_peak->setAmplitudeUncert( 0.02 * sum_area );
  sum_peak->setSumPeak( 661.657f, 661.657f, nuclide("Cs137") );

  Workspace ws;
  setup_workspace( ws, distance, { sum_peak } );

  // Fit to the sum peak: one resolving time, about the true one
  Workspace::FitOptions options = ws.fitOptions();
  options.summing.enabled = true;
  options.summing.fitResolvingTime = true;
  options.summing.resolvingTime = 3.0 * sm_us;  //what would be used without a sum peak
  {
    const Workspace::Fit &fit = ws.fit( options );
    BOOST_REQUIRE( fit.summing );
    for( const string &w : fit.summing->warnings )
      BOOST_TEST_MESSAGE( "Note: " << w );
    BOOST_CHECK( fit.summing->resolvingTimeFit );
    BOOST_CHECK_EQUAL( fit.summing->numSumPeaks, 1u );
    BOOST_CHECK_EQUAL( fit.summing->numSumPeakSpectra, 1u );
    BOOST_CHECK_CLOSE( fit.summing->resolvingTime, tau_true, 3.0 );
    BOOST_CHECK_GT( fit.summing->resolvingTimeUncert, 0.0 );
    BOOST_CHECK_CLOSE( point_at( fit, 661.66 ).summing.pileupLoss,
                       expected_pileup_loss( *spectrum, fit.summing->resolvingTime ), 1.0E-3 );

    const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "fit tau", "" );
    BOOST_REQUIRE( drf->pileupResolvingTime() );
    BOOST_CHECK( drf->pileupResolvingTime()->fromSumPeaks );
    BOOST_CHECK_GT( drf->pileupResolvingTime()->uncert, 0.0 );
    BOOST_CHECK_EQUAL( drf->pileupResolvingTime()->fitValue, drf->pileupResolvingTime()->value );
    BOOST_CHECK_EQUAL( drf->pileupResolvingTime()->fitUncert, drf->pileupResolvingTime()->uncert );
  }

  // Entered: the sum peak is not used
  options.summing.fitResolvingTime = false;
  {
    const Workspace::Fit &fit = ws.fit( options );
    BOOST_REQUIRE( fit.summing );
    BOOST_CHECK( !fit.summing->resolvingTimeFit );
    BOOST_CHECK_CLOSE( fit.summing->resolvingTime, 3.0*sm_us, 1.0E-9 );
    BOOST_CHECK_EQUAL( ws.assembleDrf( "entered tau", "" )->pileupResolvingTime()->fitValue, 0.0 );
  }

  // No sum peak: the entered time, in either mode
  Workspace no_sum;
  setup_workspace( no_sum, distance );
  options.summing.fitResolvingTime = true;
  {
    const Workspace::Fit &fit = no_sum.fit( options );
    BOOST_REQUIRE( fit.summing );
    BOOST_CHECK( !fit.summing->resolvingTimeFit );
    BOOST_CHECK_CLOSE( fit.summing->resolvingTime, 3.0*sm_us, 1.0E-9 );
    BOOST_CHECK_LT( point_at( fit, 661.66 ).summing.pileupLoss, 0.95 );
  }

  // Neither (the resolving time is optional): only cascade summing is corrected for
  options.summing.resolvingTime = 0.0;
  for( const bool fit_tau : { true, false } )
  {
    options.summing.fitResolvingTime = fit_tau;
    const Workspace::Fit &fit = no_sum.fit( options );
    BOOST_REQUIRE( fit.summing );
    BOOST_CHECK_EQUAL( fit.summing->resolvingTime, 0.0 );
    BOOST_CHECK( !fit.summing->resolvingTimeFit );
    BOOST_CHECK_CLOSE( point_at( fit, 661.66 ).summing.factor, 1.0, 1.0E-9 );  //Cs-137: nothing to correct
    BOOST_CHECK_EQUAL( point_at( fit, 661.66 ).summing.pileupLoss, 1.0 );
    BOOST_CHECK( point_at( fit, 1173.23 ).summing.cascadeOut < 1.0 );
    BOOST_CHECK_LT( point_at( fit, 1173.23 ).point.measured.summingFactor, 1.0f );
    BOOST_CHECK( !no_sum.assembleDrf( "no tau", "" )->pileupResolvingTime() );
  }
}//BOOST_AUTO_TEST_CASE( resolving_time )


BOOST_AUTO_TEST_CASE( kept_with_the_detector )
{
  set_data_dir();
  Workspace ws;
  setup_workspace( ws, 5.0*PhysicalUnits::cm );

  Workspace::FitOptions options = ws.fitOptions();
  options.summing.enabled = true;
  options.summing.fitResolvingTime = false;
  options.summing.resolvingTime = 1.25 * sm_us;
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "summing corrected", "test" );
  BOOST_REQUIRE( drf->pileupResolvingTime() );
  BOOST_REQUIRE( drf->measuredPoints() );
  const size_t num_corrected = std::count_if( begin(drf->measuredPoints()->points()), end(drf->measuredPoints()->points()),
                                              []( const MeasuredEffPoint &p ){ return p.summingCorrected(); } );
  BOOST_CHECK_EQUAL( num_corrected, 3u );

  // XML
  const shared_ptr<DetectorPeakResponse> reread = xml_round_trip( *drf );
  BOOST_REQUIRE( reread->pileupResolvingTime() );
  BOOST_CHECK_CLOSE( reread->pileupResolvingTime()->value, 1.25*sm_us, 1.0E-5 );
  BOOST_CHECK( !reread->pileupResolvingTime()->fromSumPeaks );
  BOOST_REQUIRE( reread->measuredPoints() );
  BOOST_REQUIRE_EQUAL( reread->measuredPoints()->points().size(), drf->measuredPoints()->points().size() );
  for( size_t i = 0; i < drf->measuredPoints()->points().size(); ++i )
  {
    const MeasuredEffPoint &a = drf->measuredPoints()->points()[i], &b = reread->measuredPoints()->points()[i];
    BOOST_CHECK_CLOSE( a.efficiency, b.efficiency, 1.0E-4 );
    BOOST_CHECK_CLOSE( a.summingFactor, b.summingFactor, 1.0E-4 );
    BOOST_CHECK_CLOSE( a.cascadeFactor, b.cascadeFactor, 1.0E-4 );
    BOOST_CHECK_CLOSE( a.pileupLoss, b.pileupLoss, 1.0E-4 );
    BOOST_CHECK_GT( a.pileupRate, 1.0E4f );
    BOOST_CHECK_CLOSE( a.pileupRate, b.pileupRate, 1.0E-4 );
    BOOST_CHECK_EQUAL( a.randomSumInPerTau, b.randomSumInPerTau );  //zero: nothing sums into these lines
    BOOST_CHECK( b.summingCorrected() );
  }
  BOOST_CHECK_EQUAL( reread->hashValue(), drf->hashValue() );
#if( PERFORM_DEVELOPER_CHECKS )
  BOOST_CHECK_NO_THROW( DetectorPeakResponse::equalEnough( *drf, *reread ) );
#endif

  // The database extras
  DetectorPeakResponse from_db( *drf );
  from_db.setPileupResolvingTime( std::nullopt );
  from_db.setDrfExtraFromXmlString( drf->drfExtraToXmlString() );
  BOOST_REQUIRE( from_db.pileupResolvingTime() );
  BOOST_CHECK( *from_db.pileupResolvingTime() == *reread->pileupResolvingTime() );

  // The resolving time is not in the hash (editing it is not another detector), but compared
  DetectorPeakResponse edited( *drf );
  DetectorPeakResponse::PileupResolvingTime tau;
  tau.value = 2.0 * sm_us;
  tau.uncert = 0.1 * sm_us;
  tau.fromSumPeaks = true;
  tau.fitValue = 1.9 * sm_us;
  tau.fitUncert = 0.05 * sm_us;
  edited.setPileupResolvingTime( tau );
  BOOST_CHECK_EQUAL( edited.hashValue(), drf->hashValue() );
  BOOST_CHECK( !(edited == *drf) );
  BOOST_CHECK( *xml_round_trip( edited )->pileupResolvingTime() == tau );
  {
    DetectorPeakResponse extras( edited );
    extras.setPileupResolvingTime( std::nullopt );
    extras.setDrfExtraFromXmlString( edited.drfExtraToXmlString() );
    BOOST_REQUIRE( extras.pileupResolvingTime() );
    BOOST_CHECK( *extras.pileupResolvingTime() == tau );
  }
  DetectorPeakResponse::PileupResolvingTime bad_fit = tau;
  bad_fit.fitValue = -1.0;
  BOOST_CHECK_THROW( edited.setPileupResolvingTime( bad_fit ), std::runtime_error );
  edited.setPileupResolvingTime( std::nullopt );
  BOOST_CHECK( !xml_round_trip( edited )->pileupResolvingTime() );
  BOOST_CHECK_THROW( edited.setPileupResolvingTime( DetectorPeakResponse::PileupResolvingTime() ), std::runtime_error );

  // The points' factors change their hash; points without are hashed as before
  MeasuredDrfPoints plain, corrected;
  MeasuredEffPoint pt;
  pt.energy = 661.66f;
  pt.efficiency = 0.001f;
  pt.fracStatUncert = 0.01f;
  plain.setPoints( { pt } );
  ceelo::ContentHasher hash_plain, hash_default;
  plain.appendToHash( hash_plain );
  MeasuredEffPoint with = pt;
  with.summingFactor = with.cascadeFactor = with.pileupLoss = 1.0f;
  corrected.setPoints( { with } );
  corrected.appendToHash( hash_default );
  BOOST_CHECK_EQUAL( hash_plain.value(), hash_default.value() );
  with.summingFactor = 0.99f;
  corrected.setPoints( { with } );
  ceelo::ContentHasher hash_corrected;
  corrected.appendToHash( hash_corrected );
  BOOST_CHECK_NE( hash_plain.value(), hash_corrected.value() );

  // The characterization file restores the option
  const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( ws.calFileInput( drf ) );
  BOOST_REQUIRE( file );
  std::stringstream strm;
  BOOST_REQUIRE( file->write_2012_N42( strm ) );
  SpecMeas reread_file;
  BOOST_REQUIRE( reread_file.load_from_N42( strm ) );
  Workspace loaded;
  loaded.loadCalFile( MakeDrfCalc::parseCalFile( reread_file ), reread_file.uuid(), "test.n42" );
  BOOST_CHECK( loaded.fitOptions().summing.enabled );
  BOOST_CHECK( !loaded.fitOptions().summing.fitResolvingTime );
  BOOST_CHECK_CLOSE( loaded.fitOptions().summing.resolvingTime, 1.25*sm_us, 1.0E-5 );
}//BOOST_AUTO_TEST_CASE( kept_with_the_detector )


BOOST_AUTO_TEST_CASE( activity_fit_uses_the_detectors_resolving_time )
{
  set_data_dir();
  const double distance = 20.0 * PhysicalUnits::cm;
  Workspace ws;
  setup_workspace( ws, distance );
  ws.fit( ws.fitOptions() );
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "with tau", "" );
  DetectorPeakResponse::PileupResolvingTime tau;
  tau.value = 1.5 * sm_us;
  drf->setPileupResolvingTime( tau );

  const Workspace::Entry &entry = ws.entries().front();
  std::deque<shared_ptr<const PeakDef>> peaks;
  for( const shared_ptr<const PeakDef> &p : entry.peaks )
  {
    if( p->parentNuclide() == nuclide("Cs137") )
    {
      shared_ptr<PeakDef> copy = make_shared<PeakDef>( *p );
      copy->useForShieldingSourceFit( true );
      peaks.push_back( copy );
    }
  }
  BOOST_REQUIRE_EQUAL( peaks.size(), 1u );

  ShieldingSourceFitCalc::SourceFitDef src;
  src.nuclide = nuclide( "Cs137" );
  src.activity = 300.0E3 * PhysicalUnits::bq;
  src.fitActivity = true;
  src.age = 0.0;
  src.fitAge = false;
  src.ageDefiningNuc = nullptr;
  src.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;

  GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput input;
  input.config.distance = distance;
  input.config.geometry = GammaInteractionCalc::GeometryType::Spherical;
  input.config.sources = { src };
  input.config.options.background_peak_subtract = false;
  input.config.options.random_sum.enabled = true;
  input.config.options.random_sum.fit_time = true;  //no sum peaks: not fit
  input.config.options.random_sum.resolving_time = 0.0;  //none entered
  input.detector = drf;
  input.foreground = entry.spectrum;
  input.foreground_peaks = peaks;
  input.supplemental_options.compute = false;

  const auto fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
  auto results = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  auto progress = make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
  ShieldingSourceFitCalc::fit_model( "", fcn_pars.first,
                                     make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second ),
                                     progress, [](){}, results, [](){} );
  BOOST_REQUIRE( results->successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final );
  BOOST_REQUIRE( results->random_sum );
  BOOST_CHECK( !results->random_sum->time_was_fit );
  BOOST_CHECK_CLOSE( results->random_sum->resolving_time, tau.value, 1.0E-6 );
  const bool said = std::any_of( begin(results->random_sum->notes), end(results->random_sum->notes),
                     []( const string &n ){ return n.find( "detector response" ) != string::npos; } );
  BOOST_CHECK( said );

  // One entered is used instead
  input.config.options.random_sum.resolving_time = 0.5 * sm_us;
  const auto fcn_pars2 = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( input );
  auto results2 = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
  ShieldingSourceFitCalc::fit_model( "", fcn_pars2.first,
                                     make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars2.second ),
                                     progress, [](){}, results2, [](){} );
  BOOST_REQUIRE( results2->random_sum );
  BOOST_CHECK_CLOSE( results2->random_sum->resolving_time, 0.5*sm_us, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( activity_fit_uses_the_detectors_resolving_time )


BOOST_AUTO_TEST_CASE( redone_for_another_resolving_time )
{
  set_data_dir();
  const double distance = 5.0 * PhysicalUnits::cm;
  const double tau1 = 1.0 * sm_us, tau2 = 2.0 * sm_us;

  Workspace ws;
  setup_workspace( ws, distance, { sum_in_peak() } );
  const double rate = ws.entries().front().spectrum->gamma_count_sum() / sm_live_time;

  Workspace::FitOptions options = ws.fitOptions();
  options.summing.enabled = true;
  options.summing.fitResolvingTime = false;

  // What the correction keeps for a later time reproduces the factor it applied
  options.summing.resolvingTime = tau1;
  {
    const Workspace::Fit &fit = ws.fit( options );
    const double x = SumPeakUtils::pileup_tau_true_rate( tau1 * rate );
    for( const double energy : { 661.66, 1173.23, 1332.49 } )
    {
      const Workspace::Point &p = point_at( fit, energy );
      BOOST_CHECK_CLOSE( p.summing.pileupRate, rate, 1.0E-6 );
      BOOST_CHECK_CLOSE( p.point.measured.pileupRate, rate, 1.0E-4 );
      BOOST_CHECK_CLOSE( p.point.measured.randomSumInPerTau, p.summing.randomSumInPerTau, 1.0E-4 );
      const double sum_in_frac = tau1 * SumPeakUtils::pileup_sum_in_factor( x ) * p.summing.randomSumInPerTau;
      BOOST_CHECK_CLOSE( p.summing.factor, p.summing.cascadeFactor() * p.summing.pileupLoss / (1.0 - sum_in_frac), 1.0E-9 );
    }

    // The 662 + 671 keV random sums land in the 1332 keV line, and only there
    BOOST_CHECK_GT( point_at( fit, 1332.49 ).summing.randomSumIn, 2.0E-4 );
    BOOST_CHECK_EQUAL( point_at( fit, 661.66 ).summing.randomSumIn, 0.0 );
  }

  const vector<MeasuredEffPoint> pts1 = fit_points( ws, options );
  options.summing.resolvingTime = tau2;
  const vector<MeasuredEffPoint> pts2 = fit_points( ws, options );
  options.summing.resolvingTime = 0.0;
  const vector<MeasuredEffPoint> pts0 = fit_points( ws, options );
  BOOST_REQUIRE_EQUAL( pts1.size(), 3u );
  BOOST_REQUIRE_EQUAL( pts2.size(), pts1.size() );
  BOOST_REQUIRE_EQUAL( pts0.size(), pts1.size() );

  // Redone for another time, the points are what a correction with that time gives (see
  //  redone_tolerance), and the random-summing part exactly so
  struct Case{ const vector<MeasuredEffPoint> *from; double tau; const vector<MeasuredEffPoint> *expected; };
  for( const Case &c : { Case{ &pts1, tau2, &pts2 }, Case{ &pts2, tau1, &pts1 }, Case{ &pts1, 0.0, &pts0 },
                         Case{ &pts0, tau1, &pts1 } } )
  {
    vector<MeasuredEffPoint> pts = *c.from;
    BOOST_CHECK_EQUAL( MakeDrfCalc::recorrectForResolvingTime( pts, c.tau ), pts.size() );
    for( size_t i = 0; i < pts.size(); ++i )
    {
      const MeasuredEffPoint &got = pts[i], &want = (*c.expected)[i];
      BOOST_TEST_MESSAGE( "tau " << c.tau/sm_us << " us, " << got.energy << " keV: " << got.efficiency
                          << " vs " << want.efficiency << " (F " << got.summingFactor << " vs " << want.summingFactor << ")" );
      BOOST_CHECK_CLOSE( got.efficiency, want.efficiency, redone_tolerance( (*c.from)[i], want ) );
      BOOST_CHECK_CLOSE( got.summingFactor, want.summingFactor, redone_tolerance( (*c.from)[i], want ) );
      BOOST_CHECK_CLOSE( got.pileupLoss, want.pileupLoss, 1.0E-3 );
      BOOST_CHECK_EQUAL( got.cascadeFactor, (*c.from)[i].cascadeFactor );
      // As measured, the point is the same
      BOOST_CHECK_CLOSE( got.efficiency*got.summingFactor, (*c.from)[i].efficiency*(*c.from)[i].summingFactor, 1.0E-4 );
    }
  }//for( each case )

  // Points not corrected are left alone; one without its spectrum's rate can not be redone
  vector<MeasuredEffPoint> mixed = pts1;
  mixed.push_back( MeasuredEffPoint() );
  mixed.back().energy = 100.0f;
  mixed.back().efficiency = 0.01f;
  BOOST_CHECK_EQUAL( MakeDrfCalc::recorrectForResolvingTime( mixed, tau2 ), pts1.size() );
  BOOST_CHECK_EQUAL( mixed.back().efficiency, 0.01f );
  BOOST_CHECK( !mixed.back().summingCorrected() );
  vector<MeasuredEffPoint> no_rate = pts1;
  no_rate[1].pileupRate = 0.0f;
  const vector<MeasuredEffPoint> before = no_rate;
  BOOST_CHECK_THROW( MakeDrfCalc::recorrectForResolvingTime( no_rate, tau2 ), std::runtime_error );
  BOOST_CHECK( no_rate == before );
}//BOOST_AUTO_TEST_CASE( redone_for_another_resolving_time )


BOOST_AUTO_TEST_CASE( editor_redoes_the_correction )
{
  set_data_dir();
  typedef DetectorPeakResponse::PileupResolvingTime Tau;
  const double distance = 5.0 * PhysicalUnits::cm;
  const double tau1 = 1.0 * sm_us, tau2 = 2.0 * sm_us;

  Workspace ws;
  setup_workspace( ws, distance, { sum_in_peak() } );
  Workspace::FitOptions options = ws.fitOptions();
  options.summing.enabled = true;
  options.summing.fitResolvingTime = false;
  options.summing.resolvingTime = tau2;
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf2 = ws.assembleDrf( "tau 2", "" );
  options.summing.resolvingTime = 0.0;
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf0 = ws.assembleDrf( "no tau", "" );
  options.summing.resolvingTime = tau1;
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf1 = ws.assembleDrf( "tau 1", "" );
  BOOST_REQUIRE( drf1->pileupResolvingTime() && drf1->measuredPoints() );
  BOOST_REQUIRE( DrfModifyCalc::editorForDrf( *drf1 ) == DrfModifyCalc::AnchorEditor::RefitPoints );

  // The response grounded to the points, as Make Detector Response leaves a Monte Carlo of the geometry
  //  (the example response is not)
  {
    const shared_ptr<ceelo::DetectorResponse> grounded
                       = ceelo::DetectorResponse::from_xml_string( drf1->ceeloResponse()->to_xml_string() );
    CeeLoUtils::groundResponseToFacePoints( *grounded, CeeLoUtils::groundingPoints( drf1->measuredPoints()->points() ),
                                            false, CeeLoUtils::measuredPointGroundingOptions() );
    drf1->setCeeloResponse( grounded );
  }

  // The same time: nothing to do
  {
    DetectorPeakResponse working( *drf1 );
    vector<DrfModifyCalc::Problem> problems;
    BOOST_CHECK( DrfModifyCalc::applyResolvingTimeChange( working, tau1, true, problems ) );
    BOOST_CHECK( problems.empty() );
    BOOST_CHECK( working == *drf1 );
  }

  // A new time: the points re-corrected, the equation re-fit to them, the response re-grounded
  DetectorPeakResponse working( *drf1 );
  Tau tau = *drf1->pileupResolvingTime();
  tau.value = tau2;
  working.setPileupResolvingTime( tau );
  vector<DrfModifyCalc::Problem> problems;
  BOOST_REQUIRE( DrfModifyCalc::applyResolvingTimeChange( working, tau1, true, problems ) );
  for( const DrfModifyCalc::Problem &p : problems )
    BOOST_TEST_MESSAGE( "Problem: " << p.messageId << " " << p.arg );
  BOOST_CHECK( !DrfModifyCalc::anyBlocking( problems ) );

  const vector<MeasuredEffPoint> &got = working.measuredPoints()->points();
  const vector<MeasuredEffPoint> &want = drf2->measuredPoints()->points();
  BOOST_REQUIRE_EQUAL( got.size(), want.size() );
  for( size_t i = 0; i < got.size(); ++i )
    BOOST_CHECK_CLOSE( got[i].efficiency, want[i].efficiency,
                       redone_tolerance( drf1->measuredPoints()->points()[i], want[i] ) );
  BOOST_CHECK( working.measuredPoints()->sources() == drf1->measuredPoints()->sources() );

  // The equation is the one fit to those points (about as the DRF made with that time has it)
  for( const float energy : { 661.66f, 1173.23f, 1332.49f } )
  {
    const double eff = working.farFieldIntrinsicEfficiency( energy );
    BOOST_CHECK_CLOSE( eff, drf2->farFieldIntrinsicEfficiency( energy ), 0.25 );
    BOOST_CHECK_GT( fabs( eff/drf1->farFieldIntrinsicEfficiency( energy ) - 1.0 ), 1.0E-3 );
  }

  const shared_ptr<const ceelo::DetectorResponse> resp = working.ceeloResponse();
  BOOST_REQUIRE( resp && !resp->grounding.empty() );
  BOOST_CHECK( resp != drf1->ceeloResponse() );
  BOOST_REQUIRE_EQUAL( resp->grounding.points.size(), got.size() );
  for( const ceelo::GroundingPoint &gp : resp->grounding.points )
  {
    const auto pos = std::find_if( begin(got), end(got),
                                   [&gp]( const MeasuredEffPoint &p ){ return fabs( p.energy - gp.energy_keV ) < 0.01; } );
    BOOST_REQUIRE( pos != end(got) );
    BOOST_CHECK_CLOSE( gp.measured_eff, pos->efficiency, 1.0E-4 );
  }
  BOOST_CHECK( *working.pileupResolvingTime() == tau );

  // To no time at all: only the cascade correction is left
  {
    DetectorPeakResponse to_none( *drf1 );
    to_none.setPileupResolvingTime( std::nullopt );
    vector<DrfModifyCalc::Problem> none_problems;
    BOOST_REQUIRE( DrfModifyCalc::applyResolvingTimeChange( to_none, tau1, true, none_problems ) );
    for( size_t i = 0; i < got.size(); ++i )
    {
      BOOST_CHECK_CLOSE( to_none.measuredPoints()->points()[i].efficiency, drf0->measuredPoints()->points()[i].efficiency,
                         redone_tolerance( drf1->measuredPoints()->points()[i], drf0->measuredPoints()->points()[i] ) );
      BOOST_CHECK_EQUAL( to_none.measuredPoints()->points()[i].pileupLoss, 1.0f );
    }
  }

  // The curve not from the points (a removed anchor): only the points are redone
  {
    DetectorPeakResponse points_only( *drf1 );
    points_only.setPileupResolvingTime( tau );
    vector<DrfModifyCalc::Problem> only_problems;
    BOOST_REQUIRE( DrfModifyCalc::applyResolvingTimeChange( points_only, tau1, false, only_problems ) );
    BOOST_CHECK( only_problems.empty() );
    BOOST_CHECK( *points_only.measuredPoints() == *working.measuredPoints() );
    BOOST_CHECK( points_only.efficiencyCurve() == drf1->efficiencyCurve() );
    BOOST_CHECK( points_only.ceeloResponse() == drf1->ceeloResponse() );
  }

  // A curve-transfer response (what Make Detector Response attaches without a Monte Carlo one) is
  //  rebuilt from the re-fit equation: the efficiency the detector gives follows the edit
  {
    DetectorPeakResponse transfer( *drf1 );
    const ceelo::GeometryDescriptor geom = drf1->ceeloResponse()->descriptor;
    transfer.setCeeloResponse( nullptr );
    const shared_ptr<const DetectorPeakResponse> transfer_ptr( shared_ptr<const void>(), &transfer );
    transfer.setCeeloResponse( MakeDrfCalc::curveTransferResponse( transfer_ptr, geom ) );
    const shared_ptr<const ceelo::DetectorResponse> old_resp = transfer.ceeloResponse();
    BOOST_REQUIRE( old_resp && (old_resp->provenance.method == ceelo::ProductionMethod::CurveTransfer) );
    const DetectorPeakResponse before( transfer );

    transfer.setPileupResolvingTime( tau );
    vector<DrfModifyCalc::Problem> transfer_problems;
    BOOST_REQUIRE( DrfModifyCalc::applyResolvingTimeChange( transfer, tau1, true, transfer_problems ) );
    for( const DrfModifyCalc::Problem &p : transfer_problems )
      BOOST_TEST_MESSAGE( "Problem: " << p.messageId << " " << p.arg );
    BOOST_CHECK( !DrfModifyCalc::anyBlocking( transfer_problems ) );
    const shared_ptr<const ceelo::DetectorResponse> new_resp = transfer.ceeloResponse();
    BOOST_REQUIRE( new_resp && (new_resp != old_resp) );
    BOOST_CHECK( new_resp->provenance.method == ceelo::ProductionMethod::CurveTransfer );

    for( const float energy : { 661.66f, 1173.23f, 1332.49f } )
    {
      const double curve_ratio = transfer.farFieldIntrinsicEfficiency( energy ) / before.farFieldIntrinsicEfficiency( energy );
      const double ratio = transfer.efficiency( energy, distance ) / before.efficiency( energy, distance );
      BOOST_TEST_MESSAGE( energy << " keV: efficiency x" << ratio << ", curve x" << curve_ratio );
      BOOST_CHECK_GT( fabs( ratio - 1.0 ), 1.0E-3 );
      BOOST_CHECK_CLOSE( ratio, curve_ratio, 0.1 );
    }
  }

  // A response not grounded to the points is left, with a note
  {
    DetectorPeakResponse ungrounded( *drf1 );
    ungrounded.setCeeloResponse( CeeLoUtils::withoutGrounding( *drf1->ceeloResponse() ) );
    ungrounded.setPileupResolvingTime( tau );
    const shared_ptr<const ceelo::DetectorResponse> bare = ungrounded.ceeloResponse();
    vector<DrfModifyCalc::Problem> bare_problems;
    BOOST_REQUIRE( DrfModifyCalc::applyResolvingTimeChange( ungrounded, tau1, true, bare_problems ) );
    BOOST_CHECK( ungrounded.ceeloResponse() == bare );
    BOOST_REQUIRE_EQUAL( bare_problems.size(), 1u );
    BOOST_CHECK_EQUAL( bare_problems[0].messageId, "dmw-note-pileup-response-not-regrounded" );
    BOOST_CHECK( !bare_problems[0].blocking );
  }

  // Points without their spectrum's rate can not be redone: refused, the DRF as it was
  {
    vector<MeasuredEffPoint> pts = drf1->measuredPoints()->points();
    for( MeasuredEffPoint &p : pts )
      p.pileupRate = 0.0f;
    auto measured = make_shared<MeasuredDrfPoints>( *drf1->measuredPoints() );
    measured->setPoints( pts );
    DetectorPeakResponse legacy( *drf1 );
    legacy.setMeasuredPoints( measured );
    legacy.setPileupResolvingTime( tau );
    const DetectorPeakResponse legacy_before( legacy );
    vector<DrfModifyCalc::Problem> legacy_problems;
    BOOST_CHECK( !DrfModifyCalc::applyResolvingTimeChange( legacy, tau1, true, legacy_problems ) );
    BOOST_CHECK( DrfModifyCalc::anyBlocking( legacy_problems ) );
    BOOST_CHECK( legacy == legacy_before );
  }

  // A DRF whose points were not corrected for summing: the time is just the time
  {
    options.summing.enabled = false;
    ws.fit( options );
    const shared_ptr<DetectorPeakResponse> plain = ws.assembleDrf( "plain", "" );
    DetectorPeakResponse edited( *plain );
    edited.setPileupResolvingTime( tau );
    const DetectorPeakResponse edited_before( edited );
    vector<DrfModifyCalc::Problem> plain_problems;
    BOOST_CHECK( DrfModifyCalc::applyResolvingTimeChange( edited, 0.0, true, plain_problems ) );
    BOOST_CHECK( plain_problems.empty() );
    BOOST_CHECK( edited == edited_before );
  }
}//BOOST_AUTO_TEST_CASE( editor_redoes_the_correction )
