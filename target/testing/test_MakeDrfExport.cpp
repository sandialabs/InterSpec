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

/* Tests the parts of "Make Detector Response" that record a characterization, and that are shared
 by the tool and anything else that makes a DRF (see MakeDrfCalc.h): the sample times, the decay of
 a source to the measurement, the source remarks, the characterization spectrum file, and the CSV
 summary.  No Wt session is needed.
 */

#include "InterSpec_config.h"

#include <set>
#include <cmath>
#include <ctime>
#include <deque>
#include <chrono>
#include <memory>
#include <string>
#include <tuple>
#include <vector>
#include <sstream>
#include <utility>
#include <optional>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE test_MakeDrfExport_suite
#include <boost/test/included/unit_test.hpp>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DetectorGeometryState.h"

// CeeLo (external_libs/CeeLo/src)
#include "geometry/GeometryDescriptor.h"

using namespace std;

namespace
{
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


/** A Gaussian peak assigned to `nuc`'s line nearest `energy` (and centered on it). */
shared_ptr<const PeakDef> make_peak( const SandiaDecay::Nuclide *nuc, const double energy,
                                     const double sigma, const double area, const double area_uncert )
{
  shared_ptr<PeakDef> peak = make_shared<PeakDef>( energy, sigma, area );
  peak->setAmplitudeUncert( area_uncert );
  peak->setSigmaUncert( 0.01*sigma );

  if( nuc )
  {
    const SandiaDecay::Transition *transition = nullptr;
    size_t index = 0;
    PeakDef::SourceGammaType type = PeakDef::NormalGamma;
    PeakDef::findNearestPhotopeak( nuc, energy, 0.5, false, -1.0, transition, index, type );
    BOOST_REQUIRE_MESSAGE( transition, "No " << nuc->symbol << " line near " << energy << " keV" );
    peak->setNuclearTransition( nuc, transition, static_cast<int>(index), type );
    peak->setMean( peak->gammaParticleEnergy() );
  }//if( nuc )

  return peak;
}//make_peak(...)


/** A spectrum with a flat continuum, 3 keV channels from 0 keV. */
shared_ptr<SpecUtils::Measurement> make_spectrum( const string &title, const float live_time,
                                                  const float real_time, const int sample,
                                                  const string &detector = "Aa1" )
{
  const size_t nchannel = 1024;
  shared_ptr<SpecUtils::Measurement> m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( nchannel, 10.0f ), live_time, real_time );

  shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 3.0f }, {} );
  m->set_energy_calibration( cal );
  m->set_title( title );
  m->set_sample_number( sample );
  m->set_detector_name( detector );
  m->set_start_time( SpecUtils::time_from_string( "2023-06-14T10:00:00" ) );

  return m;
}//make_spectrum(...)


/** True if `haystack` has a line that is exactly `line`. */
bool has_line( const string &haystack, const string &line )
{
  vector<string> lines;
  SpecUtils::split_no_delim_compress( lines, haystack, "\r\n" );
  return std::find( begin(lines), end(lines), line ) != end(lines);
}//has_line(...)


/** A measured point and its chart/CSV description, on the efficiency curve `coefs` (MeV) of a
 detector of `diameter` at `distance`. */
void add_point( const double energy, const vector<float> &coefs, const double diameter,
                const double distance, const string &source_key,
                vector<MeasuredEffPoint> &measured, vector<MakeDrfCalc::EffDataPoint> &data )
{
  const double intrinsic = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy/1000.0), coefs );
  const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( diameter, distance );
  const double live_time = 600.0, source_rate = 1.0E4;
  const double area = intrinsic * solid_angle * source_rate * live_time;

  MeasuredEffPoint raw;
  raw.energy = static_cast<float>( energy );
  raw.efficiency = static_cast<float>( intrinsic * solid_angle );
  raw.fracStatUncert = static_cast<float>( 1.0 / sqrt(area) );
  raw.fracCertUncert = 0.01f;
  raw.sourceKey = source_key;
  raw.distance = static_cast<float>( distance );
  raw.distanceUncert = static_cast<float>( 1.0*PhysicalUnits::mm );
  raw.peakArea = static_cast<float>( area );
  raw.peakAreaUncert = static_cast<float>( sqrt(area) );
  raw.liveTime = static_cast<float>( live_time );
  raw.fileName = "cal, file.n42";
  raw.sampleNumbers = "1-3,5";
  measured.push_back( raw );

  MakeDrfCalc::EffDataPoint point;
  point.energy = raw.energy;
  point.livetime = raw.liveTime;
  point.peak_area = raw.peakArea;
  point.peak_area_uncertainty = raw.peakAreaUncert;
  point.peak_fwhm = static_cast<float>( 1.0 + 0.001*energy );
  point.peak_fwhm_uncertainty = 0.02f;
  point.source_count_rate = static_cast<float>( source_rate );
  point.source_count_rate_uncertainty = static_cast<float>( 0.01*source_rate );
  point.distance = raw.distance;
  point.source_information = "Cs137, a source";
  data.push_back( point );
}//add_point(...)
}//namespace


BOOST_AUTO_TEST_CASE( sample_times )
{
  // Two samples of two detectors: the detectors of a sample count at the same time
  SpecUtils::SpecFile file;
  file.add_measurement( make_spectrum( "a", 90.0f, 100.0f, 1, "Aa1" ), false );
  file.add_measurement( make_spectrum( "b", 95.0f, 101.0f, 1, "Ba1" ), false );
  file.add_measurement( make_spectrum( "c", 190.0f, 200.0f, 2, "Aa1" ), false );
  file.add_measurement( make_spectrum( "d", 180.0f, 198.0f, 2, "Ba1" ), false );
  file.cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );

  const vector<string> dets = file.detector_names();
  BOOST_REQUIRE_EQUAL( dets.size(), 2u );

  const MakeDrfCalc::SampleTimes both = MakeDrfCalc::sampleTimes( file, {1, 2}, dets );
  BOOST_CHECK_CLOSE( both.liveTime, 90.0 + 95.0 + 190.0 + 180.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( both.realTime, 101.0 + 200.0, 1.0E-6 );

  const MakeDrfCalc::SampleTimes one = MakeDrfCalc::sampleTimes( file, {2}, {"Ba1"} );
  BOOST_CHECK_CLOSE( one.liveTime, 180.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( one.realTime, 198.0, 1.0E-6 );

  const MakeDrfCalc::SampleTimes none = MakeDrfCalc::sampleTimes( file, {7}, dets );
  BOOST_CHECK_EQUAL( none.liveTime, 0.0 );
  BOOST_CHECK_EQUAL( none.realTime, 0.0 );

  // A detector with no spectrum to speak of (five channels or fewer; a neutron detector's, say)
  //  does not count - neither its live time, nor its (longer) real time
  SpecUtils::SpecFile with_stub;
  with_stub.add_measurement( make_spectrum( "a", 90.0f, 100.0f, 1, "Aa1" ), false );
  shared_ptr<SpecUtils::Measurement> stub = make_shared<SpecUtils::Measurement>();
  stub->set_gamma_counts( make_shared<vector<float>>( 5, 1.0f ), 500.0f, 600.0f );
  shared_ptr<SpecUtils::EnergyCalibration> stub_cal = make_shared<SpecUtils::EnergyCalibration>();
  stub_cal->set_polynomial( 5, { 0.0f, 3.0f }, {} );
  stub->set_energy_calibration( stub_cal );
  stub->set_sample_number( 1 );
  stub->set_detector_name( "Stub" );
  with_stub.add_measurement( stub, false );
  with_stub.cleanup_after_load( SpecUtils::SpecFile::DontChangeOrReorderSamples );
  BOOST_REQUIRE_EQUAL( with_stub.detector_names().size(), 2u );
  const MakeDrfCalc::SampleTimes real = MakeDrfCalc::sampleTimes( with_stub, {1}, with_stub.detector_names() );
  BOOST_CHECK_CLOSE( real.liveTime, 90.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( real.realTime, 100.0, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( sample_times )


BOOST_AUTO_TEST_CASE( decayed_activity )
{
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );
  const double act = 386.1E3 * PhysicalUnits::bq;

  BOOST_CHECK_CLOSE( MakeDrfCalc::decayedActivity( co60, act, 0.0 ), act, 1.0E-9 );

  // 18 May 2012 to 16 June 2023, in whole days as Make Detector Response counts them
  const double seconds = 4046.0 * 24.0 * 3600.0;
  const double expected = act * std::exp( -std::log(2.0) * seconds / co60->halfLife );
  BOOST_CHECK_CLOSE( MakeDrfCalc::decayedActivity( co60, act, seconds ), expected, 1.0E-6 );
  BOOST_CHECK_LT( expected, 0.25*act );  //more than two half lives

  // Half a day matters for something short lived
  const SandiaDecay::Nuclide * const tc99m = nuclide( "Tc99m" );
  const double half_day = MakeDrfCalc::decayedActivity( tc99m, act, 12.0*3600.0 );
  BOOST_CHECK_CLOSE( half_day, act * std::exp( -std::log(2.0) * 12.0*3600.0 / tc99m->halfLife ), 1.0E-6 );
  BOOST_CHECK_LT( half_day, 0.3*act );

  BOOST_CHECK_THROW( MakeDrfCalc::decayedActivity( nullptr, act, 1.0 ), std::exception );
}//BOOST_AUTO_TEST_CASE( decayed_activity )


BOOST_AUTO_TEST_CASE( gadras_source_string )
{
  const double activity = 10.0 * PhysicalUnits::microCi;
  const string act_ci = PhysicalUnits::printToBestActivityUnits( activity, 5, true );
  const string act_bq = PhysicalUnits::printToBestActivityUnits( activity, 5, false );
  BOOST_REQUIRE( SpecUtils::icontains( act_ci, "ci" ) );
  BOOST_REQUIRE( SpecUtils::icontains( act_bq, "bq" ) );

  MakeDrfCalc::SourceRemarkInput src;
  src.nuclide = nuclide( "Cs137" );
  src.activity = activity;
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ), "137Cs," + act_ci );

  src.useCurie = false;
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ), "137Cs," + act_bq );

  // A metastable state goes after the element
  src.nuclide = nuclide( "Tc99m" );
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ), "99Tcm," + act_bq );

  // Shielding, age, and distance, in the order Make Detector Response reads them back
  src.nuclide = nuclide( "Am241" );
  src.useCurie = true;
  src.hasShielding = true;
  src.shieldAtomicNumber = 26.0;
  src.shieldArealDensity = 0.5 * PhysicalUnits::gram / PhysicalUnits::cm2;
  src.ageText = "31.07 y";
  src.distance = 20.0 * PhysicalUnits::cm;
  src.distanceUncert = 1.0 * PhysicalUnits::mm;
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ),
                     "241Am," + act_ci + "{26.000000,0.500000} Age=31.07 y Distance="
                     + PhysicalUnits::printToBestLengthUnits( src.distance, 6 )
                     + " DistanceUncert=" + PhysicalUnits::printToBestLengthUnits( src.distanceUncert, 6 ) );

  // Shielding ticked, but nothing entered: the placeholder the tool has always written
  src.shieldAtomicNumber = 14.0;
  src.shieldArealDensity = 0.0;
  src.ageText.clear();
  src.distanceUncert = 0.0;
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ),
                     "241Am," + act_ci + "{14.000000,0.000000} Distance="
                     + PhysicalUnits::printToBestLengthUnits( src.distance, 6 ) );

  // No distance (a fixed geometry): its uncertainty is left out too.  And no nuclide: no prefix.
  src.nuclide = nullptr;
  src.hasShielding = false;
  src.distance = 0.0;
  src.distanceUncert = 1.0 * PhysicalUnits::mm;
  BOOST_CHECK_EQUAL( MakeDrfCalc::gadrasLikeSourceString( src ), act_ci );
}//BOOST_AUTO_TEST_CASE( gadras_source_string )


BOOST_AUTO_TEST_CASE( measured_source_info )
{
  set_data_dir();
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );
  const shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );

  MakeDrfCalc::CalSource cs;
  cs.nuclide = nuclide( "Cs137" );
  cs.activity = 370.3E3 * PhysicalUnits::bq;
  cs.fracActivityUncert = 0.006;
  cs.age = 11.0 * PhysicalUnits::year;
  cs.distance = 20.5 * PhysicalUnits::cm;
  cs.distanceUncert = 1.0 * PhysicalUnits::mm;
  cs.shieldAtomicNumber = 13.0;
  cs.shieldArealDensity = 0.27 * PhysicalUnits::gram / PhysicalUnits::cm2;

  const MeasuredSourceInfo generic = MakeDrfCalc::measuredSourceInfo( cs, "Cs137#2", "Assay 2012-05-18" );
  BOOST_CHECK_EQUAL( generic.sourceKey, "Cs137#2" );
  BOOST_CHECK_EQUAL( generic.nuclide, "Cs137" );
  BOOST_CHECK_CLOSE( generic.activity, cs.activity, 1.0E-9 );
  BOOST_CHECK_CLOSE( generic.fracActivityUncert, 0.006f, 1.0E-4 );
  BOOST_CHECK_CLOSE( generic.age, cs.age, 1.0E-9 );
  BOOST_CHECK_CLOSE( generic.distance, static_cast<float>(cs.distance), 1.0E-4 );
  BOOST_CHECK_CLOSE( generic.distanceUncert, static_cast<float>(cs.distanceUncert), 1.0E-4 );
  BOOST_CHECK_CLOSE( generic.shieldAtomicNumber, 13.0f, 1.0E-4 );
  BOOST_CHECK_CLOSE( generic.shieldArealDensity, static_cast<float>(cs.shieldArealDensity), 1.0E-4 );
  BOOST_CHECK( generic.shieldMaterial.empty() );
  BOOST_CHECK_EQUAL( generic.assayInfo, "Assay 2012-05-18" );

  // A named material is recorded by name, with the atomic number and areal density it amounts to
  cs.shieldMaterial = iron;
  cs.shieldThickness = 2.0 * PhysicalUnits::mm;
  const MeasuredSourceInfo named = MakeDrfCalc::measuredSourceInfo( cs, "Cs137#0", "" );
  BOOST_CHECK_EQUAL( named.shieldMaterial, iron->name );
  BOOST_CHECK_CLOSE( named.shieldAtomicNumber, 26.0f, 0.1 );
  BOOST_CHECK_CLOSE( named.shieldArealDensity, static_cast<float>(iron->density * cs.shieldThickness), 1.0E-4 );

  // No nuclide (a source given by its activity): no age to record
  MakeDrfCalc::CalSource user;
  user.activity = 1.0E3 * PhysicalUnits::bq;
  user.age = 5.0 * PhysicalUnits::year;
  const MeasuredSourceInfo no_nuc = MakeDrfCalc::measuredSourceInfo( user, "user#0", "" );
  BOOST_CHECK( no_nuc.nuclide.empty() );
  BOOST_CHECK_LT( no_nuc.age, 0.0 );
}//BOOST_AUTO_TEST_CASE( measured_source_info )


BOOST_AUTO_TEST_CASE( eff_data_point )
{
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );

  MakeDrfCalc::SampleInput input;
  input.liveTime = 600.0;
  input.realTime = 610.0;
  MakeDrfCalc::CalSource src;
  src.nuclide = cs137;
  src.activity = 1.0E5 * PhysicalUnits::bq;
  src.fracActivityUncert = 0.02;
  src.age = 2.0 * PhysicalUnits::year;
  src.distance = 25.0 * PhysicalUnits::cm;
  input.sources.push_back( src );

  MakeDrfCalc::SamplePeak sp;
  sp.peak = make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 );
  sp.source = 0;
  input.peaks.push_back( sp );

  const MakeDrfCalc::SampleResult result = MakeDrfCalc::samplePoints( input, {}, false );
  BOOST_REQUIRE_EQUAL( result.points.size(), 1u );
  const MakeDrfCalc::PeakPoint &pt = result.points[0];
  BOOST_REQUIRE( pt.status == MakeDrfCalc::PeakPoint::Status::Used );

  const MakeDrfCalc::EffDataPoint point = MakeDrfCalc::effDataPoint( pt, input );
  BOOST_CHECK_CLOSE( point.energy, static_cast<float>(pt.energy), 1.0E-4 );
  BOOST_CHECK_CLOSE( point.livetime, 600.0f, 1.0E-4 );
  BOOST_CHECK_CLOSE( point.peak_area, 5.0E4f, 1.0E-4 );
  BOOST_CHECK_CLOSE( point.peak_area_uncertainty, 250.0f, 1.0E-4 );
  BOOST_CHECK_CLOSE( point.peak_fwhm, static_cast<float>(sp.peak->fwhm()), 1.0E-4 );
  BOOST_CHECK_CLOSE( point.peak_fwhm_uncertainty, static_cast<float>(2.35482*0.01*1.2), 1.0E-3 );
  BOOST_CHECK_CLOSE( point.source_count_rate, static_cast<float>(pt.sourceRate), 1.0E-4 );
  BOOST_CHECK_CLOSE( point.source_count_rate_uncertainty, static_cast<float>(0.02*pt.sourceRate), 1.0E-3 );
  BOOST_CHECK_CLOSE( point.distance, static_cast<float>(src.distance), 1.0E-4 );
  BOOST_CHECK( point.use_for_fwhm_fit );
  BOOST_CHECK_LE( point.background_peak_live_time, 0.0f );
  BOOST_CHECK( point.source_information.empty() );  //user-facing text: the caller's
  BOOST_CHECK( !point.residual.valid() );
  BOOST_CHECK( point.peak_color.empty() );

  // Two sources at different distances: each point is at its own source's; and a data-defined
  //  peak (which has no width), with a color
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );
  MakeDrfCalc::CalSource far_src = src;
  far_src.nuclide = co60;
  far_src.distance = 80.0 * PhysicalUnits::cm;
  input.sources.push_back( far_src );

  shared_ptr<PeakDef> data_defined = make_shared<PeakDef>( *make_peak( co60, 1332.49, 1.6, 2.0E4, 150.0 ) );
  data_defined->m_type = PeakDef::DataDefined;
  data_defined->continuum()->setRange( 1325.0, 1340.0 );
  data_defined->setLineColor( Wt::WColor( 255, 0, 0 ) );
  MakeDrfCalc::SamplePeak co_peak;
  co_peak.peak = data_defined;
  co_peak.source = 1;
  input.peaks.push_back( co_peak );

  const MakeDrfCalc::SampleResult both = MakeDrfCalc::samplePoints( input, {}, false );
  BOOST_REQUIRE_EQUAL( both.points.size(), 2u );
  for( const MakeDrfCalc::PeakPoint &p : both.points )
  {
    const MakeDrfCalc::EffDataPoint d = MakeDrfCalc::effDataPoint( p, input );
    if( p.peak == 0 )
    {
      BOOST_CHECK_CLOSE( d.distance, static_cast<float>(src.distance), 1.0E-4 );
      BOOST_CHECK_GT( d.peak_fwhm, 0.0f );
    }else
    {
      BOOST_CHECK_CLOSE( d.distance, static_cast<float>(far_src.distance), 1.0E-4 );
      BOOST_CHECK_EQUAL( d.peak_fwhm, 0.0f );
      BOOST_CHECK_EQUAL( d.peak_fwhm_uncertainty, 0.0f );
      BOOST_CHECK( !d.use_for_fwhm_fit );
      BOOST_CHECK( !d.peak_color.empty() );
    }
  }//for( loop over points )
}//BOOST_AUTO_TEST_CASE( eff_data_point )


BOOST_AUTO_TEST_CASE( cal_file )
{
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );

  MakeDrfCalc::CalFileInput input;

  // A source spectrum whose title already gives a (stale) distance, with a stale source remark
  MakeDrfCalc::CalFileSample fore;
  const shared_ptr<SpecUtils::Measurement> fore_spectrum = make_spectrum( "Cs137 @ 10 cm H=100 cm", 600.0f, 610.0f, 3 );
  fore_spectrum->set_remarks( { "Source: 137Cs,1 uCi", "Operator note" } );
  fore.spectrum = fore_spectrum;
  fore.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 ), true );
  fore.peaks.emplace_back( make_peak( nullptr, 1460.8, 1.6, 300.0, 30.0 ), false );
  fore.sourceRemarks = { "Source: 137Cs,10.0 uCi Distance=25 cm", "InterSpec-Source: nuc=Cs137; act=10.0 uCi" };
  fore.titleDistance = 25.0 * PhysicalUnits::cm;
  fore.manufacturer = "First Maker";
  fore.instrumentModel = "First Model";
  input.samples.push_back( fore );

  // A second source spectrum, with no distance in its title
  MakeDrfCalc::CalFileSample second;
  second.spectrum = make_spectrum( "Co60", 300.0f, 305.0f, 7 );
  second.peaks.emplace_back( make_peak( co60, 1173.2, 1.5, 2.0E4, 150.0 ), true );
  second.peaks.emplace_back( make_peak( co60, 1332.5, 1.6, 1.8E4, 140.0 ), true );
  second.sourceRemarks = { "Source: 60Co,5.0 uCi Distance=50 cm" };
  second.titleDistance = 50.0 * PhysicalUnits::cm;
  second.manufacturer = "Last Maker";
  second.instrumentModel = "Last Model";
  second.instrumentId = "SN123";
  second.detectorType = SpecUtils::DetectorType::DetectiveEx100;
  input.samples.push_back( second );

  // A background, with a peak that is subtracted
  MakeDrfCalc::CalFileSample back;
  back.spectrum = make_spectrum( "Background", 3600.0f, 3600.0f, 9 );
  back.isBackground = true;
  back.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 400.0, 40.0 ), true );
  back.manufacturer = "Last Maker";
  back.instrumentModel = "Last Model";
  back.instrumentId = "SN123";
  back.detectorType = SpecUtils::DetectorType::DetectiveEx100;
  input.samples.push_back( back );

  // A sample with no spectrum is skipped
  input.samples.emplace_back();

  const float diameter = static_cast<float>( 6.0 * PhysicalUnits::cm );
  input.drf = make_shared<DetectorPeakResponse>( "Test DRF", "for the cal file" );
  input.drf->fromExpOfLogPowerSeries( { -1.6f, -0.9f, -0.1f }, {}, 0.0f, diameter, static_cast<float>(PhysicalUnits::MeV),
                                      50.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_REQUIRE( input.drf->isValid() );

  const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( input );
  BOOST_REQUIRE( file );
  BOOST_REQUIRE_EQUAL( file->num_measurements(), 3u );

  // Written and read back, as the record of the characterization is
  std::stringstream n42;
  BOOST_REQUIRE( file->write_2012_N42( n42 ) );
  SpecMeas reread;
  BOOST_REQUIRE( reread.load_from_N42( n42 ) );
  BOOST_REQUIRE_EQUAL( reread.num_measurements(), 3u );

  BOOST_CHECK_EQUAL( reread.manufacturer(), "Last Maker" );
  BOOST_CHECK_EQUAL( reread.instrument_model(), "Last Model" );
  BOOST_CHECK_EQUAL( reread.instrument_id(), "SN123" );
  BOOST_CHECK( reread.detector_type() == SpecUtils::DetectorType::DetectiveEx100 );

  const shared_ptr<const DetectorPeakResponse> drf = reread.detector();
  BOOST_REQUIRE( drf );
  BOOST_CHECK_EQUAL( drf->name(), "Test DRF" );
  BOOST_CHECK_CLOSE( drf->detectorDiameter(), diameter, 1.0E-4 );

  shared_ptr<const SpecUtils::Measurement> fore_m, second_m, back_m;
  for( const shared_ptr<const SpecUtils::Measurement> &m : reread.measurements() )
  {
    BOOST_REQUIRE( m );
    if( SpecUtils::istarts_with( m->title(), "Cs137" ) )
      fore_m = m;
    else if( SpecUtils::istarts_with( m->title(), "Co60" ) )
      second_m = m;
    else if( SpecUtils::istarts_with( m->title(), "Background" ) )
      back_m = m;
  }//for( loop over measurements )
  BOOST_REQUIRE( fore_m && second_m && back_m );

  // The distance in a title is replaced, or added
  const string dist25 = PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm );
  const string dist50 = PhysicalUnits::printToBestLengthUnits( 50.0*PhysicalUnits::cm );
  BOOST_CHECK_EQUAL( fore_m->title(), "Cs137 @ " + dist25 + " H=100 cm" );
  BOOST_CHECK_EQUAL( second_m->title(), "Co60 @ " + dist50 );
  BOOST_CHECK_EQUAL( back_m->title(), "Background" );

  BOOST_CHECK( fore_m->source_type() == SpecUtils::SourceType::Foreground );
  BOOST_CHECK( second_m->source_type() == SpecUtils::SourceType::Foreground );
  BOOST_CHECK( back_m->source_type() == SpecUtils::SourceType::Background );

  // The source remarks come first, and replace the spectrum's own; its other remarks are kept
  const vector<string> &remarks = fore_m->remarks();
  BOOST_REQUIRE_GE( remarks.size(), 3u );
  BOOST_CHECK_EQUAL( remarks[0], "Source: 137Cs,10.0 uCi Distance=25 cm" );
  BOOST_CHECK_EQUAL( remarks[1], "InterSpec-Source: nuc=Cs137; act=10.0 uCi" );
  BOOST_CHECK( std::find( begin(remarks), end(remarks), "Operator note" ) != end(remarks) );
  BOOST_CHECK( std::find( begin(remarks), end(remarks), "Source: 137Cs,1 uCi" ) == end(remarks) );

  // Each spectrum has its peaks, flagged with whether they were used
  const auto peaks_of = [&reread]( const shared_ptr<const SpecUtils::Measurement> &m ){
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = reread.peaks( { m->sample_number() } );
    BOOST_REQUIRE( peaks );
    return *peaks;
  };

  const deque<shared_ptr<const PeakDef>> fore_peaks = peaks_of( fore_m );
  BOOST_REQUIRE_EQUAL( fore_peaks.size(), 2u );
  for( const shared_ptr<const PeakDef> &p : fore_peaks )
  {
    const bool is_cs = (fabs( p->mean() - 661.66 ) < 1.0);
    BOOST_CHECK_EQUAL( p->useForDrfIntrinsicEffFit(), is_cs );
    BOOST_CHECK( is_cs == (p->parentNuclide() == cs137) );
  }

  BOOST_CHECK_EQUAL( peaks_of( second_m ).size(), 2u );
  const deque<shared_ptr<const PeakDef>> back_peaks = peaks_of( back_m );
  BOOST_REQUIRE_EQUAL( back_peaks.size(), 1u );
  BOOST_CHECK( back_peaks[0]->useForDrfIntrinsicEffFit() );
  BOOST_CHECK_CLOSE( back_peaks[0]->amplitude(), 400.0, 1.0E-3 );

  // What was passed in is not modified: the file has copies of the peaks, and of the spectra
  BOOST_CHECK( fore.peaks[1].first->useForDrfIntrinsicEffFit() );
  BOOST_CHECK_EQUAL( fore.spectrum->title(), "Cs137 @ 10 cm H=100 cm" );
  BOOST_CHECK_EQUAL( fore.spectrum->sample_number(), 3 );
  BOOST_CHECK_EQUAL( fore.spectrum->remarks().size(), 2u );
  BOOST_CHECK_EQUAL( back.spectrum->sample_number(), 9 );

  // ...so the same input makes the same file again
  const shared_ptr<SpecMeas> file_again = MakeDrfCalc::assembleCalFile( input );
  BOOST_REQUIRE( file_again );
  BOOST_CHECK_EQUAL( file_again->num_measurements(), 3u );
  for( const shared_ptr<const SpecUtils::Measurement> &m : file_again->measurements() )
  {
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = file_again->peaks( { m->sample_number() } );
    BOOST_CHECK( peaks && !peaks->empty() );
  }


  // Spectra that share a sample number (two files, each with one spectrum and no start time) each
  //  keep their own peaks
  MakeDrfCalc::CalFileInput same_numbers;
  for( const char * const nuc : { "Cs137", "Co60" } )
  {
    MakeDrfCalc::CalFileSample sample;
    const shared_ptr<SpecUtils::Measurement> spectrum = make_spectrum( nuc, 600.0f, 610.0f, 1 );
    spectrum->set_start_time( SpecUtils::time_point_t{} );
    sample.spectrum = spectrum;
    const bool is_cs = (string(nuc) == "Cs137");
    sample.peaks.emplace_back( make_peak( nuclide(nuc), (is_cs ? 661.66 : 1173.23), 1.2, 5.0E4, 250.0 ), true );
    if( !is_cs )
      sample.peaks.emplace_back( make_peak( nuclide(nuc), 1332.49, 1.3, 4.0E4, 200.0 ), true );
    same_numbers.samples.push_back( sample );
  }
  const shared_ptr<SpecMeas> same_file = MakeDrfCalc::assembleCalFile( same_numbers );
  BOOST_REQUIRE( same_file );
  BOOST_REQUIRE_EQUAL( same_file->num_measurements(), 2u );
  size_t num_cs_peaks = 0, num_co_peaks = 0;
  for( const shared_ptr<const SpecUtils::Measurement> &m : same_file->measurements() )
  {
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = same_file->peaks( { m->sample_number() } );
    BOOST_REQUIRE_MESSAGE( peaks, "The " << m->title() << " spectrum lost its peaks" );
    if( m->title() == "Cs137" )
      num_cs_peaks = peaks->size();
    else
      num_co_peaks = peaks->size();
  }
  BOOST_CHECK_EQUAL( num_cs_peaks, 1u );
  BOOST_CHECK_EQUAL( num_co_peaks, 2u );


  // A title with an '@' that is not followed by a distance is left as it is
  MakeDrfCalc::CalFileInput odd;
  MakeDrfCalc::CalFileSample odd_sample;
  odd_sample.spectrum = make_spectrum( "Cs137 @ the bench", 600.0f, 610.0f, 1 );
  odd_sample.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 ), true );
  odd_sample.titleDistance = 25.0 * PhysicalUnits::cm;
  odd.samples.push_back( odd_sample );
  const shared_ptr<SpecMeas> odd_file = MakeDrfCalc::assembleCalFile( odd );
  BOOST_REQUIRE( odd_file );
  BOOST_CHECK_EQUAL( odd_file->measurements().at(0)->title(), "Cs137 @ the bench" );


  // A fixed geometry has no distances: titles say so instead
  MakeDrfCalc::CalFileInput fixed;
  fixed.fixedGeometry = true;
  MakeDrfCalc::CalFileSample fixed_sample;
  fixed_sample.spectrum = make_spectrum( "Soil sample", 600.0f, 610.0f, 1 );
  fixed_sample.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 ), true );
  fixed_sample.titleDistance = 25.0 * PhysicalUnits::cm;  //ignored
  fixed.samples.push_back( fixed_sample );
  const shared_ptr<SpecMeas> fixed_file = MakeDrfCalc::assembleCalFile( fixed );
  BOOST_REQUIRE( fixed_file );
  BOOST_REQUIRE_EQUAL( fixed_file->num_measurements(), 1u );
  BOOST_CHECK_EQUAL( fixed_file->measurements()[0]->title(), "Soil sample Fixed Geometry" );
  BOOST_CHECK( !fixed_file->detector() );

  // ...once
  fixed.samples[0].spectrum = make_spectrum( "Soil sample, fixed geometry", 600.0f, 610.0f, 1 );
  BOOST_CHECK_EQUAL( MakeDrfCalc::assembleCalFile( fixed )->measurements().at(0)->title(), "Soil sample, fixed geometry" );

  // Nothing to write
  BOOST_CHECK( !MakeDrfCalc::assembleCalFile( MakeDrfCalc::CalFileInput() ) );
}//BOOST_AUTO_TEST_CASE( cal_file )


BOOST_AUTO_TEST_CASE( source_from_gadras_like_string )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const u232 = nuclide( "U232" );

  // What gadrasLikeSourceString writes, reads back
  MakeDrfCalc::SourceRemarkInput written;
  written.nuclide = u232;
  written.activity = 10.0 * PhysicalUnits::microCi;
  written.hasShielding = true;
  written.shieldAtomicNumber = 26.0;
  written.shieldArealDensity = 10.0 * PhysicalUnits::gram / PhysicalUnits::cm2;
  written.ageText = "2.5 y";
  written.distance = 25.0 * PhysicalUnits::cm;
  written.distanceUncert = 1.0 * PhysicalUnits::mm;

  std::optional<MakeDrfCalc::SourceSpec> spec
                     = MakeDrfCalc::sourceFromGadrasLikeString( MakeDrfCalc::gadrasLikeSourceString( written ) );
  BOOST_REQUIRE( spec );
  BOOST_CHECK( spec->nuclide == u232 );
  BOOST_CHECK_CLOSE( spec->activity, written.activity, 1.0E-3 );
  BOOST_CHECK( !spec->referenceTime );
  BOOST_CHECK_EQUAL( spec->activityUncert, 0.0 );
  BOOST_CHECK_CLOSE( spec->shieldAtomicNumber, 26.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( spec->shieldArealDensity, written.shieldArealDensity, 1.0E-4 );
  BOOST_CHECK_CLOSE( spec->ageAtReference, 2.5*PhysicalUnits::year, 1.0E-6 );
  BOOST_CHECK_CLOSE( spec->distance, written.distance, 1.0E-6 );
  BOOST_CHECK_CLOSE( spec->distanceUncert, written.distanceUncert, 1.0E-6 );

  // Just the source, as GADRAS itself writes it
  spec = MakeDrfCalc::sourceFromGadrasLikeString( "137Cs,10.0 uCi" );
  BOOST_REQUIRE( spec );
  BOOST_CHECK( spec->nuclide == cs137 );
  BOOST_CHECK_CLOSE( spec->activity, 10.0*PhysicalUnits::microCi, 1.0E-6 );
  BOOST_CHECK_LT( spec->distance, 0.0 );
  BOOST_CHECK_LT( spec->ageAtReference, 0.0 );
  BOOST_CHECK_EQUAL( spec->shieldArealDensity, 0.0 );

  // A metastable state is written with its "m" after the element
  for( const char * const meta : { "Ho166m", "Am242m", "Tc99m" } )
  {
    MakeDrfCalc::SourceRemarkInput meta_src;
    meta_src.nuclide = nuclide( meta );
    meta_src.activity = 37.0E3 * PhysicalUnits::bq;
    meta_src.useCurie = false;
    const string text = MakeDrfCalc::gadrasLikeSourceString( meta_src );
    spec = MakeDrfCalc::sourceFromGadrasLikeString( text );
    BOOST_REQUIRE_MESSAGE( spec, "'" << text << "' was not read as a source" );
    BOOST_CHECK( spec->nuclide == meta_src.nuclide );
  }

  // GADRAS writes curie as "C"
  spec = MakeDrfCalc::sourceFromGadrasLikeString( "133Ba,10uC{26,10}" );
  BOOST_REQUIRE( spec.has_value() );
  BOOST_CHECK_CLOSE_FRACTION( spec->activity, 10.0*PhysicalUnits::microCi, 1.0E-9 );

  // The uncertainty of a distance is not the distance
  spec = MakeDrfCalc::sourceFromGadrasLikeString( "137Cs,37 kBq DistanceUncert=2 mm Distance=1.5 m" );
  BOOST_REQUIRE( spec );
  BOOST_CHECK_CLOSE( spec->distance, 1.5*PhysicalUnits::m, 1.0E-6 );
  BOOST_CHECK_CLOSE( spec->distanceUncert, 2.0*PhysicalUnits::mm, 1.0E-6 );

  // Not sources
  BOOST_CHECK( !MakeDrfCalc::sourceFromGadrasLikeString( "" ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromGadrasLikeString( "Background" ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromGadrasLikeString( "137Cs" ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromGadrasLikeString( "Unobtainium,10 uCi" ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromGadrasLikeString( "137Cs,a lot" ) );

  BOOST_CHECK_CLOSE( MakeDrfCalc::distanceFromSpectrumTitle( "60Co,58.599uCi @ 100cm H=83.5cm" ), 100.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK_CLOSE( MakeDrfCalc::distanceFromSpectrumTitle( "U-232 @ the bench, then @ 25 cm" ), 25.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK_LT( MakeDrfCalc::distanceFromSpectrumTitle( "Background, H=100 cm" ), 0.0 );

  // Other numbers may follow the distance, like the count time, or the thickness of a shield
  const vector<pair<string,double>> title_distances{ { "Cs137 @ 25 cm 30 min", 25.0 }, { "Cs137 @ 25 cm 10 minutes", 25.0 },
    { "Cs137 @ 50 cm 5 mm Pb", 50.0 }, { "Cs137 @ 100 cm 2 in lead", 100.0 }, { "Cs137 @ 25 cm 3 MeV range", 25.0 },
    { "Eu152 @ 25 cm 20 M", 25.0 }, { "Cs137 @ 1 m 2 in lead", 100.0 }, { "Cs137 @ 25 cm (5 mm Pb)", 25.0 },
    { "Cs137 @1m 50cm", 150.0 }, { "Cs137 @ 1 meter 50 cm 5 mm Pb", 150.0 }, { "Cs137 @ 1.5E1 CM, 1200 s", 15.0 },
    { "Cs137 @ 5' 3\" 10 min", 63.0*2.54 }, { "Cs137 @ 5 ft 3.5 in", 63.5*2.54 }, { "Cs137 @ 2 in", 5.08 },
    { "Cs137 @ 3 MeV", -1.0 }, { "Cs137 @ 30 min", -1.0 }, { "Cs137 @ 25 cm (H @ 5 cm)", 25.0 },
    { "Cs137 @ 25.@ 5 cm", 5.0 }, { "me@lab Cs137 @1m@shelf", 100.0 } };
  for( const pair<string,double> &dist : title_distances )
  {
    const double distance = MakeDrfCalc::distanceFromSpectrumTitle( dist.first );
    const double expected = (dist.second > 0.0) ? dist.second*PhysicalUnits::cm : -1.0;
    BOOST_CHECK_MESSAGE( fabs(distance - expected) < 1.0E-6*PhysicalUnits::cm,
                         "'" << dist.first << "' gave " << distance/PhysicalUnits::cm << " cm" );
  }

  // A title is whatever a file has in it: a very long one is not a problem
  string long_title = "Cs137 @";
  for( size_t i = 0; i < 20000; ++i )
    long_title += " 1m";
  BOOST_CHECK_NO_THROW( MakeDrfCalc::distanceFromSpectrumTitle( long_title ) );
  SpecUtils::ireplace_all( long_title, " 1m", "@1" );
  BOOST_CHECK_LT( MakeDrfCalc::distanceFromSpectrumTitle( long_title ), 0.0 );

  // ... and does not take long: these took over ten seconds together, instead of around 0.1 s
  const std::clock_t start = std::clock();
  for( const string at : { "@1", "@x", "@", "@(", "@ 1 " } )
  {
    string title = "Cs137 ";
    while( title.size() < 1024 )
      title += at;
    BOOST_CHECK_LT( MakeDrfCalc::distanceFromSpectrumTitle( title ), 0.0 );
  }
  BOOST_CHECK_LT( static_cast<double>(std::clock() - start) / CLOCKS_PER_SEC, 4.0 );

  // The same for a text with many keys that have no value after them
  size_t num_tries = 0;
  const auto to_distance = [&num_tries]( const string &text ) -> double {
    num_tries += 1;
    return MakeDrfCalc::distanceInText( text );
  };//to_distance

  std::optional<double> keyed = MakeDrfCalc::keyedValue( "Distance=?, dist=unknown, Distance = 30 cm, 5 mm Pb", {"distance", "dist"}, to_distance );
  BOOST_REQUIRE( keyed.has_value() );
  BOOST_CHECK_CLOSE( *keyed, 30.0*PhysicalUnits::cm, 1.0E-6 );

  string many_keys;
  for( size_t i = 0; i < 2000; ++i )
    many_keys += "dist=1 ";
  num_tries = 0;
  keyed = MakeDrfCalc::keyedValue( many_keys, {"distance", "dist"}, to_distance );
  BOOST_CHECK( !keyed.has_value() );
  BOOST_CHECK_LE( num_tries, 500 );
}//BOOST_AUTO_TEST_CASE( source_from_gadras_like_string )


namespace
{
/** Checks the distance of a title, given after an "@", or as "Distance=". */
void check_title_distance( const string &text, const double expected_cm )
{
  const double from_title = MakeDrfCalc::distanceFromSpectrumTitle( "Cs137 @ " + text );
  BOOST_CHECK_MESSAGE( fabs(from_title - expected_cm*PhysicalUnits::cm) < 1.0E-6*PhysicalUnits::cm,
                       "'Cs137 @ " << text << "' gave " << from_title/PhysicalUnits::cm << " cm, and not " << expected_cm );

  const double keyed = MakeDrfCalc::keyedValue( "Distance=" + text, {"distance", "dist"}, MakeDrfCalc::distanceInText ).value_or( -1.0 );
  BOOST_CHECK_MESSAGE( fabs(keyed - expected_cm*PhysicalUnits::cm) < 1.0E-6*PhysicalUnits::cm,
                       "'Distance=" << text << "' gave " << keyed/PhysicalUnits::cm << " cm, and not " << expected_cm );
}//check_title_distance(...)
}//namespace


// "1 m 2 cm Pb" is a distance of 1 m, with 2 cm of lead: a second length is not of the distance if it is the thickness of a shield
BOOST_AUTO_TEST_CASE( title_distance_before_shield_thickness )
{
  set_data_dir();

  const vector<pair<string,double>> distances{ { "1 m 2 cm Pb", 100.0 }, { "1m 2cm Pb", 100.0 }, { "1m 2cm of lead", 100.0 }, { "1 m 2 cm lead", 100.0 },
    { "1 m 2.5 cm Pb", 100.0 }, { "1 meter 2 cm lead", 100.0 }, { "1.5 m 1 cm Fe", 150.0 }, { "1 m 1 cm Fe, 300 s", 100.0 }, { "1 m 2 cm Al", 100.0 },
    { "1 m 2 cm aluminum", 100.0 }, { "1 m 1 cm Cu", 100.0 }, { "1 m 1 cm W", 100.0 }, { "1 m 1 cm tungsten", 100.0 }, { "1 m 10 cm concrete", 100.0 },
    { "1 m 50 cm water", 100.0 }, { "1 m 10 cm polyethylene", 100.0 }, { "1 m 2 cm stainless steel", 100.0 }, { "5 ft 3 in steel", 152.4 },
    { "5 ft 3 in of lead", 152.4 }, { "5' 3\" Pb", 152.4 }, { "1 m 2 cm thick Pb", 100.0 }, { "1 m 2 cm thick shield", 100.0 }, { "1 m 2 cm shield", 100.0 },
    { "1 m 2 cm shielding", 100.0 }, { "1 m 2 cm absorber", 100.0 }, { "1 m 2 cm Lead", 100.0 }, { "1 M 2 CM PB", 100.0 }, { "1 M 2 CM LEAD", 100.0 },
    { "1 m 2 cm (Pb)", 100.0 }, { "1 m 2 cm-Pb", 100.0 }, { "1 m 2 cm Pb 300 s", 100.0 }, { "1 m 1 cm Fe 60 s", 100.0 }, { "1 m 1 cm Al 30 min", 100.0 }, { "1 m 2 cm Pb 210 uCi", 100.0 } };
  for( const pair<string,double> &dist : distances )
    check_title_distance( dist.first, dist.second );

  // Without a space between the two lengths
  for( const pair<string,double> &dist : vector<pair<string,double>>{ { "1m2cm Pb", 100.0 }, { "1m2 cm Pb", 100.0 }, { "1 m2cm Pb", 100.0 },
                                                                      { "1.5m10cm water", 150.0 }, { "1m2cm of lead, 300 s", 100.0 }, { "1meter2cm lead", 100.0 },
                                                                      { "5ft3in steel", 152.4 }, { "5'3\" Pb", 152.4 }, { "1M2CM PB", 100.0 } } )
    check_title_distance( dist.first, dist.second );

  // With something in parentheses between them
  for( const pair<string,double> &dist : vector<pair<string,double>>{ { "1 m (3.28 ft) 2 cm Pb", 100.0 }, { "1 m (from face) 2 cm Pb", 100.0 },
                                                                      { "1m(3.28ft)2cm Pb", 100.0 }, { "1.5 m (side) (59 in) 10 cm mild steel", 150.0 },
                                                                      { "5 ft (1.52 m) 3 in lead", 152.4 } } )
    check_title_distance( dist.first, dist.second );

  // With words before the material that say which kind it is
  for( const string material : { "carbon steel", "mild steel", "low carbon steel", "low-carbon steel", "cold rolled steel", "cast iron", "304 stainless", "316L SS", "SS304", "SS",
                                 "A36 steel", "6061 aluminum", "borated poly", "borated polyethylene", "5% borated poly", "high density polyethylene", "high-density poly", "solid Pb",
                                 "of solid lead", "(mild steel)", "heavy concrete", "reinforced concrete", "dry sand", "leaded glass", "MILD STEEL", "PVC" } )
  {
    check_title_distance( "1 m 2 cm " + material, 100.0 );
    check_title_distance( "1m2cm " + material, 100.0 );
  }
}//BOOST_AUTO_TEST_CASE( title_distance_before_shield_thickness )


// ... but anything else after it does not make it one; these were read this way before too
BOOST_AUTO_TEST_CASE( title_distance_of_two_lengths )
{
  set_data_dir();

  const vector<string> after_metres{ "", ", Cs137", " Co60", " Co-60", " Co 60", " 60Co", " Cs137 10 uCi", " cobalt-60", " Pb210", " Pb-210", " 210Pb", " Fe55", " Fe-55",
    " In111", " In-111", " Al26", " in air", " in front", " IN BOX", " from face", " at 45 deg", " H=83.5cm", " 300 s", " 30 min", " 5 mm Pb", " 5 mm lead",
    ", 2 cm Pb", ", 5 mm Pb shield", " shielded", " unshielded", " bare", " NaI", " NaI 3x3", " HPGe", " Ge det", " CZT", " leading edge", " feet", " alpha",
    " no shield", " without shield", " w/o Pb", " with Pb", " and 2 mm Pb", " run 3", " Shelf 2",
    " lead-210", " SN 12345", " SN: 12", " W/ PB", " W/O PB", " DU", " - Pb shield", " bgo", " plastic scintillator", " Be-7",
    " solid angle", " high", " high voltage", " carbon", " 304", " 300 W", " 300 V", " 300 s steel", " 300 mm steel", " 137 Cs", " 5%", " low rate", " (from face), Pb", " heavy", " solid Co-60" };
  for( const string &after : after_metres )
  {
    check_title_distance( "1 m 50 cm" + after, 150.0 );
    check_title_distance( "1m 50cm" + after, 150.0 );
    check_title_distance( "1m50cm" + after, 150.0 );
    check_title_distance( "1 m (from face) 50 cm" + after, 150.0 );
  }

  for( const string &after : { "", ", Cs137", " Co60", " Co-60", " In-111", " in air", " 5 mm Pb", " H=100 cm", " 300 s" } )
  {
    check_title_distance( "5 ft 3 in" + after, 160.02 );
    check_title_distance( "5ft3in" + after, 160.02 );
  }
  check_title_distance( "5' 3\"", 160.02 );
  check_title_distance( "5' 3\" 10 min", 160.02 );

  // A single length, whatever is after it
  for( const string &after : { " Pb", " 5 mm Pb", " 2 in lead", " Pb shield", " water", " thick", " (5 mm Pb)" } )
    check_title_distance( "50 cm" + after, 50.0 );
  check_title_distance( "1 m Pb", 100.0 );
  check_title_distance( "1 m, 2 cm Pb", 100.0 );
  check_title_distance( "1 m 2 in lead", 100.0 );
  check_title_distance( "1 m 20 mm Pb", 100.0 );
}//BOOST_AUTO_TEST_CASE( title_distance_of_two_lengths )


// The shield that is after the distance does not change what else is read from a title, or what is written to a characterization file
BOOST_AUTO_TEST_CASE( title_with_shield_after_distance )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs @ 1 m 2 cm Pb, 10 uCi", "137Cs, 10 uCi @ 1 m 2 cm Pb", "Cs137 at 1 m 2 cm Pb, 10 uCi", "137Cs, 10 uCi Distance=1 m 2 cm Pb",
                                   "137Cs, 10 uCi, Distance=5 ft 3 in steel", "137Cs @ 1 m 50 cm water, 10 uCi", "Distance=1 m 2 cm Pb, 137Cs, 10 uCi",
                                   "137Cs, 10 uCi Distance=1m2cm Pb", "137Cs @ 1m2cm Pb, 10 uCi", "137Cs, 10 uCi, Distance=1 m 2 cm carbon steel" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text << "' has a part that was not read: '" << (src->unread.empty() ? string() : src->unread[0]) << "'" );
  }

  const string dist25 = PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm );
  for( const pair<string,string> &title : vector<pair<string,string>>{ { "Cs137 @ 1 m 2 cm Pb", "Cs137 @ " + dist25 + " 2 cm Pb" },
                                                                       { "Cs137 @ 1m2cm Pb", "Cs137 @ " + dist25 + " 2cm Pb" },
                                                                       { "Cs137 @ 1 m 50 cm Co60", "Cs137 @ " + dist25 + " Co60" } } )
  {
    MakeDrfCalc::CalFileInput input;
    input.samples.emplace_back();
    input.samples.back().spectrum = make_spectrum( title.first, 600.0f, 610.0f, 3 );
    input.samples.back().titleDistance = 25.0 * PhysicalUnits::cm;
    shared_ptr<SpecMeas> file;
    BOOST_REQUIRE_NO_THROW( file = MakeDrfCalc::assembleCalFile( input ) );
    BOOST_REQUIRE( file && (file->num_measurements() == 1) );
    BOOST_CHECK_EQUAL( file->measurements()[0]->title(), title.second );
  }
}//BOOST_AUTO_TEST_CASE( title_with_shield_after_distance )


// What people, and other programs, put in the title of a spectrum, or in a "Source:" remark
BOOST_AUTO_TEST_CASE( source_from_title )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const u232 = nuclide( "U232" );
  const double uCi = PhysicalUnits::microCi, cm = PhysicalUnits::cm, g_cm2 = PhysicalUnits::gram / PhysicalUnits::cm2;

  const auto read = []( const string &text, const SandiaDecay::Nuclide *nuc, const bool is_remark ) -> MakeDrfCalc::TitleSource {
    const std::optional<MakeDrfCalc::TitleSource> answer = MakeDrfCalc::sourceFromTitle( text, nuc, is_remark );
    BOOST_REQUIRE_MESSAGE( answer.has_value(), "'" << text << "' was not read" );
    BOOST_CHECK( answer->spec.nuclide == nuc );
    return *answer;
  };//read

  // Shielding, down to the shortest there can be
  const vector<tuple<string,double,double>> shieldings{ { "{6,5}", 6.0, 5.0 }, { "{8,3}", 8.0, 3.0 }, { "{26,5}", 26.0, 5.0 },
                                        { "{6,10}", 6.0, 10.0 }, { "{6.000000,5.000000}", 6.0, 5.0 }, { "{ 26, 0.5 }", 26.0, 0.5 } };
  for( const tuple<string,double,double> &shield : shieldings )
  {
    const MakeDrfCalc::TitleSource src = read( "137Cs,100uCi" + get<0>(shield), cs137, true );
    BOOST_CHECK_CLOSE( src.spec.shieldAtomicNumber, get<1>(shield), 1.0E-4 );
    BOOST_CHECK_CLOSE( src.spec.shieldArealDensity, get<2>(shield)*g_cm2, 1.0E-4 );
    BOOST_CHECK_CLOSE( src.spec.activity, 100.0*uCi, 1.0E-6 );
    BOOST_CHECK( src.unread.empty() );
  }

  // Activities, also as GADRAS abbreviates curie, and with other text after them
  const vector<pair<string,double>> activities{ { "137Cs,100uC{26,10}", 100.0 }, { "137Cs,3.2mC", 3200.0 }, { "137Cs,100uC on shelf", 100.0 },
    { "137Cs,100uC Distance=25 cm", 100.0 }, { "137Cs, 100 uCi", 100.0 }, { "137Cs,100\xC2\xB5""Ci, red", 100.0 }, { "137Cs,3.7E+6 Bq @ 25 cm", 100.0 },
    { "137Cs,100uCi Becky's source", 100.0 }, { "Cs137,58.599uCi @ 100cm H=83.5cm", 58.599 }, { "137Cs,100 uC on shelf", 100.0 },
    { "137Cs,100 micro-curies on shelf", 100.0 }, { "137Cs, 100, 10 uCi", 10.0 }, { "137Cs, run 12,10uCi", 10.0 }, { "137Cs @ 1 m, 10 uCi", 10.0 } };
  for( const pair<string,double> &act : activities )
  {
    const MakeDrfCalc::TitleSource src = read( act.first, cs137, true );
    BOOST_CHECK_MESSAGE( fabs(src.spec.activity - act.second*uCi) < 1.0E-6*act.second*uCi,
                         "'" << act.first << "' gave " << src.spec.activity/uCi << " uCi" );
    BOOST_CHECK( src.unread.empty() );
  }

  // A count rate, a temperature, other words, and numbers of which only the end was read
  for( const char * const text : { "137Cs, 100 c/s", "137Cs, 25 C", "137Cs, 25 C chamber", "137Cs, 5 Cubicle", "137Cs, 5 Cu filters", "137Cs, 5 g Cu",
                                   "137Cs,1,50 uCi", "137Cs,1,5000 uCi", "137Cs,1'500 uCi" } )
  {
    BOOST_CHECK_MESSAGE( read( text, cs137, false ).spec.activity == 0.0, "'" << text << "' gave an activity" );
    BOOST_CHECK_MESSAGE( read( text, cs137, true ).unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
  }

  // Ages: the whole of the unit is read
  const double sec = PhysicalUnits::second, year = PhysicalUnits::year;
  const vector<pair<string,double>> ages{ { "Age=2 months", 2.0*PhysicalUnits::month }, { "Age=5 ms", 0.005*sec },
    { "Age=2 half-lives", 2.0*u232->halfLife }, { "Age=1.5 hl", 1.5*u232->halfLife }, { "Age=20y", 20.0*year },
    { "Age= 13y 5d 3s something something", 13.0*year + 5.0*PhysicalUnits::day + 3.0*sec }, { "Age=2 y, on the bench", 2.0*year },
    { "age = 2.50 y Distance=25 cm", 2.5*year }, { "Age=P1Y", year }, { "Age=2 m", 2.0*PhysicalUnits::minute },
    { "Age=                2 y", 2.0*year }, { "Age=0", 0.0 }, { "Age=36 hr", 36.0*PhysicalUnits::hour }, { "Age=36hr. Red", 36.0*PhysicalUnits::hour },
    { "Age=30 mins", 30.0*PhysicalUnits::minute }, { "Age=30 secs", 30.0*sec }, { "Age=2 yrs old", 2.0*year } };
  for( const pair<string,double> &age : ages )
  {
    const MakeDrfCalc::TitleSource src = read( "232U,10uCi{26,10} " + age.first, u232, true );
    BOOST_CHECK_MESSAGE( fabs(src.spec.ageAtReference - age.second) <= 1.0E-6*age.second, "'" << age.first << "' gave "
                         << src.spec.ageAtReference/sec << " s, rather than " << age.second/sec << " s" );
    BOOST_CHECK_CLOSE( src.spec.activity, 10.0*uCi, 1.0E-6 );
    BOOST_CHECK( src.unread.empty() );
  }
  BOOST_CHECK_CLOSE( read( "U232 Age=2 y", u232, false ).spec.ageAtReference, 2.0*year, 1.0E-6 );

  // Distances
  const vector<pair<string,double>> distances{ { "Distance=25 cm", 25.0 }, { "Dist=1m 50cm, shelf 2", 150.0 }, { "distance = 25cm", 25.0 },
    { "Distance=25 cm DistanceUncert=1 mm", 25.0 }, { "DistanceUncert=1 mm", -1.0 }, { "H=100 cm", -1.0 }, { "Distance=2 meters", 200.0 },
    { "Distance=2 metres, red", 200.0 }, { "Dist=1 meter", 100.0 }, { "Distance=25cms", 25.0 }, { "Distance=50 cm 5 mm Pb", 50.0 } };
  for( const pair<string,double> &dist : distances )
  {
    const MakeDrfCalc::TitleSource src = read( "137Cs,10uCi " + dist.first, cs137, true );
    const double expected = (dist.second > 0.0) ? dist.second*cm : -1.0;
    BOOST_CHECK_MESSAGE( fabs(src.spec.distance - expected) < 1.0E-6*cm, "'" << dist.first << "' gave " << src.spec.distance/cm << " cm" );
    BOOST_CHECK( src.unread.empty() );
  }

  // The "m" of a distance does not make it the metastable state of the nuclide, if it has one
  const vector<tuple<string,string,double,double>> meters{ { "Eu152", "152Eu,10.0 uCi Age=20.00 y Distance=1.00 m", 10.0, 100.0 },
    { "Am241", "241Am,10.0 uCi{26,10} Age=20.00 y Distance=1.00 m", 10.0, 100.0 }, { "Eu152", "Eu152,10uCi @ 1 m, Age=20 y", 10.0, -1.0 },
    { "Eu152", "152EU_A1 @ 1 m, Age=20 y", 0.0, -1.0 }, { "Eu152", "Eu152 @ 1 m, Age=20 y", 0.0, -1.0 },
    { "Eu152", "Eu152 Age=20 y Distance=1 m", 0.0, 100.0 }, { "Ho166m", "Ho166m,10uCi Age=20 y Distance=1 m", 10.0, 100.0 },
    { "Ho166m", "Ho 166 m Age=20 y Distance=1 m", 0.0, 100.0 }, { "Ho166m", "Ho166 m,10uCi Age=20 y", 10.0, -1.0 },
    // With no comma, "@", or "_" after the nuclide; "at" and "cm" are also the symbols of astatine and curium
    { "Eu152", "Eu152 1 m, Age=20 y", 0.0, -1.0 }, { "Eu152", "Eu152 at 1 m, Age=20 y", 0.0, -1.0 }, { "U232", "U232 at 1 m, Age=20 y", 0.0, -1.0 },
    { "Co60", "Co60 at 1 m, 10 uCi, Age=20 y", 10.0, -1.0 }, { "Ba133", "Ba133 at 25 cm, Age=20 y", 0.0, -1.0 },
    { "Ba133", "Ba-133 25cm Age=20 y", 0.0, -1.0 }, { "Ba133", "Ba133 H=100 cm, Age=20 y", 0.0, -1.0 },
    { "Eu152", "Eu152 Age=20 y at 1 m", 0.0, -1.0 }, { "Eu152", "152Eu at 1 m Age=20 y", 0.0, -1.0 },
    { "Eu152", "152Eu Age=20.00 y Distance=1.00 m DistanceUncert=1.00 cm", 0.0, 100.0 },
    { "Cs137", "Button source, cesium 137 at 25 cm, Age=20 y", 0.0, -1.0 },
    // Other ways to write nuclides
    { "Tc99m", "99mTc at 25 cm, Age=20 y", 0.0, -1.0 }, { "Tc99m", "Tc-99m,10uCi Age=20 y", 10.0, -1.0 }, { "Am241", "Am_241,10uCi Age=20 y", 10.0, -1.0 },
    { "Hf178m2", "Hf178m2 at 1 m, Age=20 y", 0.0, -1.0 }, { "Ho166m", "metastable Ho166 @ 1 m, Age=20 y", 0.0, -1.0 },
    { "Cs137", "Cs source 137, 10uCi, Age=20 y", 10.0, -1.0 } };
  for( const tuple<string,string,double,double> &text : meters )
  {
    const MakeDrfCalc::TitleSource src = read( get<1>(text), nuclide( get<0>(text) ), true );
    BOOST_CHECK_CLOSE( src.spec.ageAtReference, 20.0*year, 1.0E-6 );
    BOOST_CHECK_CLOSE( src.spec.activity + uCi, (get<2>(text) + 1.0)*uCi, 1.0E-6 );
    BOOST_CHECK_CLOSE( src.spec.distance, (get<3>(text) > 0.0) ? get<3>(text)*cm : -1.0, 1.0E-6 );
    BOOST_CHECK( src.unread.empty() );
  }
  BOOST_CHECK_EQUAL( read( "152EU_A1 @ 1 m", nuclide("Eu152"), false ).libraryName, "152EU_A1" );
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "Ho166 m,10uCi", nuclide("Ho166"), true ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "Eu152 at 1 m, Age=20 y", nuclide("Eu152m"), true ) );

  // With several nuclides, the age is of each, but which of them the activity and shielding are of is not known
  for( const char * const symbol : { "Cs137", "Co60" } )
  {
    const MakeDrfCalc::TitleSource src = read( "Cs137 and Co60 at 1 m, 10 uCi{26,10}, Age=20 y", nuclide(symbol), true );
    BOOST_CHECK_CLOSE( src.spec.ageAtReference, 20.0*year, 1.0E-6 );
    BOOST_CHECK_EQUAL( src.spec.activity, 0.0 );
    BOOST_CHECK_EQUAL( src.spec.shieldAtomicNumber, 0.0 );
  }
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "232U,10uC{26,10}+137Cs,3.2mC{13,5}", cs137, true ) );
  BOOST_CHECK_CLOSE( read( "232U,10uC{26,10}+137Cs,3.2mC{13,5}", u232, true ).spec.activity, 10.0*uCi, 1.0E-6 );

  // What is there, but can not be read, is said to be
  const vector<pair<string,string>> unreadable{ { "137Cs,100 foo", "100 foo" }, { "137Cs,100 foo, red", "100 foo" }, { "137Cs,0 uCi", "0 uCi" },
    { "137Cs,1E400 uCi", "1E400 uCi" }, { "137Cs,1,00 uCi", "1,00 uCi" }, { "137Cs,1,00uC{26,10}", "1,00uC" }, { "137Cs,1,50 uCi, red", "1,50 uCi" },
    { "137Cs,100", "100" }, { "137Cs,100, red", "100" }, { "137Cs, .5", ".5" }, { "137Cs,100 c/s", "100 c/s" },
    { "137Cs,10uCi Age=2 fortnights", "Age=2 fortnights" }, { "137Cs,10uCi Age=0.5", "Age=0.5" }, { "137Cs,10uCi Age=-2 y", "Age=-2 y" },
    { "137Cs,10uCi Distance=0.5", "Distance=0.5" }, { "137Cs,10uCi Distance=2 millimeters", "Distance=2 millimeters" }, { "137Cs,10uCi Dist=25 foo, red", "Dist=25 foo" }, { "137Cs,10uCi{260,5}", "{260,5}" },
    { "137Cs,10uCi{Fe}", "{Fe}" } };
  for( const pair<string,string> &text : unreadable )
  {
    const MakeDrfCalc::TitleSource src = read( text.first, cs137, true );
    BOOST_REQUIRE_MESSAGE( src.unread.size() == 1, "'" << text.first << "' has " << src.unread.size() << " unread parts" );
    BOOST_CHECK_EQUAL( src.unread[0], text.second );
  }

  // A title may have other things after the comma, and a remark other text; no shielding is not a problem either
  BOOST_CHECK( read( "137Cs, 25 cm, 300 s", cs137, false ).unread.empty() );
  BOOST_CHECK( read( "137Cs, 100", cs137, false ).unread.empty() );
  BOOST_CHECK_EQUAL( read( "137Cs, 1,50 uCi", cs137, false ).unread.size(), 1 );  //but this can only be the activity
  BOOST_CHECK( read( "137Cs, button source", cs137, true ).unread.empty() );
  BOOST_CHECK( read( "137Cs,10uCi{0,0}", cs137, true ).unread.empty() );

  // The name of a source in a Source.lib file
  BOOST_CHECK_EQUAL( read( "137CS_A12 @ 25 cm", cs137, false ).libraryName, "137CS_A12" );
  BOOST_CHECK_EQUAL( read( "137Cs,10uCi", cs137, false ).libraryName, "" );

  // Another nuclide, or none
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "137Cs,10uCi", u232, true ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "Background, 300 s", cs137, true ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "", cs137, true ) );

  // Odd texts: these made the match for the age or distance give up with an exception
  for( const size_t num_spaces : { 16, 80, 20000 } )
  {
    const string spaces( num_spaces, ' ' );
    for( const string &text : { "Cs137,10uCi Age=" + spaces + "x", "Cs137,10uCi Distance=" + spaces + "x", "Cs137," + spaces + "x",
                                "Cs137,10uCi {" + spaces + "}", "Cs137,1" + spaces + "x" } )
      BOOST_CHECK_NO_THROW( MakeDrfCalc::sourceFromTitle( text, cs137, true ) );
  }
}//BOOST_AUTO_TEST_CASE( source_from_title )


// A metastable source is also read when its "m" is after the element, as GADRAS and gadrasLikeSourceString(...) write it
BOOST_AUTO_TEST_CASE( source_from_title_metastable )
{
  set_data_dir();
  const double uCi = PhysicalUnits::microCi, year = PhysicalUnits::year;

  for( const char * const symbol : { "Ho166m", "Ag110m", "Tc99m", "Am242m", "Hf178m2" } )
  {
    const SandiaDecay::Nuclide * const nuc = nuclide( symbol );
    MakeDrfCalc::SourceRemarkInput written;
    written.nuclide = nuc;
    written.activity = 10.0 * uCi;
    written.hasShielding = true;
    written.shieldAtomicNumber = 26.0;
    written.shieldArealDensity = 10.0 * PhysicalUnits::gram / PhysicalUnits::cm2;
    written.ageText = "2.5 y";
    written.distance = 25.0 * PhysicalUnits::cm;
    const string text = MakeDrfCalc::gadrasLikeSourceString( written );

    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, nuc, is_remark );
      BOOST_CHECK_MESSAGE( src.has_value(), "'" << text << "' was not read" );
      if( !src )
        continue;
      BOOST_CHECK_CLOSE( src->spec.activity, 10.0*uCi, 1.0E-3 );
      BOOST_CHECK_CLOSE( src->spec.ageAtReference, 2.5*year, 1.0E-3 );
      BOOST_CHECK_CLOSE( src->spec.distance, written.distance, 1.0E-3 );
      BOOST_CHECK_CLOSE( src->spec.shieldAtomicNumber, 26.0, 1.0E-3 );
      BOOST_CHECK( src->unread.empty() );
    }
  }//for( loop over metastable nuclides )

  for( const char * const text : { "166Hom,10uCi", "166HOM,10uCi", "166mHo,10uCi" } )
  {
    const std::optional<MakeDrfCalc::SourceSpec> spec = MakeDrfCalc::sourceFromGadrasLikeString( text );
    BOOST_CHECK_MESSAGE( spec && (spec->nuclide == nuclide("Ho166m")), "'" << text << "' was not read" );
  }

  // It is not the ground state, and the "m" of an element is not a metastable state
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "166Hom,10uCi", nuclide("Ho166"), true ) );
  for( const pair<string,string> &text : { make_pair( string("241Am,10uCi"), string("Am241") ), make_pair( string("147Pm,10uCi"), string("Pm147") ),
                                           make_pair( string("244Cm,10uCi"), string("Cm244") ), make_pair( string("170Tm,10uCi"), string("Tm170") ) } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, nuclide(text.second), true );
    BOOST_CHECK_MESSAGE( src && (fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi), "'" << text.first << "' was not read" );
  }
}//BOOST_AUTO_TEST_CASE( source_from_title_metastable )


// Only the end of a number with separators is not an activity, wherever the number is in the text
BOOST_AUTO_TEST_CASE( source_from_title_separators )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs, about 1,50 uCi", "137Cs,+1,50 uCi", "137Cs, ~1,50 uCi", "137Cs (1,50 uCi)", "137Cs, A=1'500 uCi",
                                   "137Cs, run 12, 1,50 uCi", "137Cs @ 1 m, about 1,50 uCi", "137Cs, about 1,234,50 uCi",
                                   "137Cs, about 0,5 uCi", "137Cs, about 1_500 uCi", "137Cs, 10^4 Bq", "137Cs, about 10^4 Bq" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
    }
  }//for( loop over texts )

  // A comma that is not within the number; and other numbers before that of the activity
  for( const char * const text : { "137Cs, run 12, 10 uCi", "137Cs, run 12,10uCi", "137Cs, 100, 10 uCi", "137Cs, about 10 uCi", "137Cs,+10 uCi",
                                   "137Cs, 25 cm, 10 uCi", "137Cs, 25 cm,10 uCi", "137Cs, 300 s, 10 uCi", "Cs137, 2022-08-25, 10 uCi",
                                   "137Cs, 250 cm, 10 uCi", "137Cs, approx. 10 uCi", "137Cs H=1,000 cm, 10 uCi",
                                   // Serial numbers, labels, and times that look like nuclides
                                   "137Cs, SN 123, 10 uCi", "137Cs, SN123, 10 uCi", "137Cs, SN-113, 10 uCi", "137Cs, sn 113, 10 uCi",
                                   "137Cs @ 25 cm, SN 123, 10 uCi", "137Cs SN 123, 10 uCi", "137Cs, room B12, 10 uCi", "137Cs, No 250, 10 uCi",
                                   "137Cs, at 200, 10 uCi", "137Cs, at 211, 10 uCi", "137Cs, at 211 s, 10 uCi", "137Cs, at 25cm, 10 uCi",
                                   "137Cs, SN 1234A, 10 uCi", "137Cs, 30 s, 10 uCi", "137Cs, 35s, 10 uCi", "137Cs, t=30 s, 10 uCi",
                                   "137Cs, live 30s, 10 uCi", "137Cs, live time 35 s, 10 uCi", "137Cs, Cs-137 35 s, 10 uCi",
                                   "Cs-137 35 s, 10 uCi", "Cs-137 s/n 12, 10 uCi", "Cs-137 h=10 cm, 10 uCi",
                                   "137Cs, live 35 s, 10 uCi", "137Cs, at 200 cm, 10 uCi", "137Cs, dist 244 cm, 10 uCi", "Cs137 dist 244 cm, 10 uCi",
                                   "137Cs, hall 22 C, 10 uCi",
                                   // Units in capital letters, and the start of another value
                                   "137CS, LIVE 35 S, 10 UCI", "137CS, DIST 250 CM, 10 UCI", "137CS, DIST 244 CM, 10 UCI",
                                   "137Cs, run 3 H=100 cm, 10 uCi", "137Cs, room 14 C, 10 uCi", "137Cs, at 14 C, 10 uCi" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, true );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK( src->unread.empty() );
  }

  // An activity after what may be another source is not read, which is said, as it is not known which of them it is of
  const vector<pair<string,string>> others{ { "137Cs, Co60, 5 uCi", "Co60, 5 uCi" }, { "137Cs, 60Co, 5 uCi, red", "60Co, 5 uCi" },
    { "137Cs, 25 cm, Co60, 5 uCi", "Co60, 5 uCi" }, { "137Cs, Co60 5 uCi", "Co60 5 uCi" }, { "137Cs, Co60, 25 cm, 5 uCi", "Co60, 25 cm, 5 uCi" },
    { "137Cs, Co60, 1,500 uCi", "Co60, 1,500 uCi" }, { "137Cs, Sn113, 5 uCi", "Sn113, 5 uCi" }, { "137Cs, C14, 10 uCi", "C14, 10 uCi" },
    // The number of a nuclide is not that of a time or serial number
    { "137Cs, Co-60 s/n 1234, 5 uCi", "Co-60 s/n 1234, 5 uCi" }, { "Cs-137 @ 25 cm, Co-60 s/n 12, 5 uCi", "Co-60 s/n 12, 5 uCi" },
    { "Cs-137, Co-60 h=10 cm, 5 uCi", "Co-60 h=10 cm, 5 uCi" }, { "137Cs, Co 60 s/n 1234, 5 uCi", "Co 60 s/n 1234, 5 uCi" },
    { "137Cs, Co60 s/n 1234, 5 uCi", "Co60 s/n 1234, 5 uCi" }, { "137Cs, 60Co s/n 1234, 5 uCi", "60Co s/n 1234, 5 uCi" },
    { "137Cs, Cal_Co-60 s/n 12, 5 uCi", "Cal_Co-60 s/n 12, 5 uCi" }, { "137Cs, Co-60s, 5 uCi", "Co-60s, 5 uCi" },
    { "137Cs, Co60s, 5 uCi", "Co60s, 5 uCi" }, { "137Cs, Hf178m2 s/n 3, 5 uCi", "Hf178m2 s/n 3, 5 uCi" },
    { "137Cs, in 60Co holder, 5 uCi", "in 60Co holder, 5 uCi" }, { "137Cs, SN 12 60Co, 5 uCi", "SN 12 60Co, 5 uCi" },
    // Also if it is before the name, and after a word
    { "137Cs, with 60-Co s/n 1234, 5 uCi", "with 60-Co s/n 1234, 5 uCi" }, { "137Cs, and 60 Co s/n 1234, 5 uCi", "and 60 Co s/n 1234, 5 uCi" },
    { "137Cs, near 60-Co h=10 cm, 5 uCi", "near 60-Co h=10 cm, 5 uCi" }, { "137Cs, with 60-Co, 5 uCi", "with 60-Co, 5 uCi" }, { "137Cs, in 60-Co holder, 5 uCi", "in 60-Co holder, 5 uCi" },
    { "137Cs, 25 cm, and 60 Co, 5 uCi", "and 60 Co, 5 uCi" } };
  for( const pair<string,string> &text : others )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_REQUIRE_MESSAGE( src->unread.size() == 1, "'" << text.first << "' has " << src->unread.size() << " unread parts" );
      BOOST_CHECK_EQUAL( src->unread[0], text.second );
    }
  }//for( loop over texts )

  // Nor is it read if both are before the first comma
  for( const char * const text : { "Cs137 and Co60, 10 uCi", "Cs-137 and Co-60 s/n 1234, 5 uCi", "Cs-137 and Co-60 h=10 cm, 5 uCi",
                                   "Cs-137 and Co 60 s/n 1234, 5 uCi", "137Cs in 60Co holder, 5 uCi", "137Cs at 60Co lab, 5 uCi",
                                   "Cs137 and 60 Co, 10 uCi", "Cs137 with 60-Co, 10 uCi", "137Cs in 60-Co holder, 5 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    }
  }//for( loop over texts )

  // A temperature after other text, and another nuclide without an activity
  for( const char * const text : { "137Cs, 25 cm, 22C", "137Cs, 25 cm, 22 C", "137Cs, Co60, 25 cm", "137Cs, 25 cm, Co60, 22C" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK( src->unread.empty() );
  }
}//BOOST_AUTO_TEST_CASE( source_from_title_separators )


// The nuclide is found with other text directly before it, and the "at" of a distance is not astatine
BOOST_AUTO_TEST_CASE( source_from_title_text_around_nuclide )
{
  set_data_dir();
  const double uCi = PhysicalUnits::microCi, year = PhysicalUnits::year;

  // The text, its nuclide, the activity (zero for none), and the age (negative for none)
  const vector<tuple<string,string,double,double>> texts{
    { "2022-08-25 Cs-137 at 1 m, Age=20 y", "Cs137", 0.0, 20.0 }, { "2022-08-25 Cs-137 @ 1 m, Age=20 y", "Cs137", 0.0, 20.0 },
    { "2022-08-25 Cs-137, 10 uCi", "Cs137", 10.0, -1.0 }, { "12 Cs-137 at 1 m, Age=20 y", "Cs137", 0.0, 20.0 },
    { "2022-08-24 Na-22 at 1 m, Age=20 y", "Na22", 0.0, 20.0 },  //not Na24
    { "Cal_Eu152 at 25 cm, Age=20 y", "Eu152", 0.0, 20.0 }, { "Det1_Eu152_25cm, Age=20 y", "Eu152", 0.0, 20.0 },
    { "Cs137 at 200 cm, 10 uCi", "Cs137", 10.0, -1.0 }, { "Cs137 at 210 mm, 10 uCi, Age=20 y", "Cs137", 10.0, 20.0 },
    { "At-211 at 200 cm, 10 uCi", "At211", 10.0, -1.0 }, { "Cs137 in 125 mm steel, 10 uCi", "Cs137", 10.0, -1.0 },
    { "Cs137 250 cm, 10 uCi", "Cs137", 10.0, -1.0 },
    // The end of a date or time is not a mass number
    { "2022_08_25 Na 22 at 25 cm, Age=2 y", "Na22", 0.0, 2.0 }, { "2022-08-24 Na 22 at 25 cm, Age=2 y", "Na22", 0.0, 2.0 },
    { "08/25/24 Na 22, 10 uCi", "Na22", 10.0, -1.0 }, { "25-Aug-24 Na 22, 10 uCi", "Na22", 10.0, -1.0 }, { "2022-08-25 10:24 Na 22, 10 uCi", "Na22", 10.0, -1.0 },
    { "A1_24 Na 22, Age=2 y", "Na22", 0.0, 2.0 }, { "2022_08_26 Al box, Cs137, Age=2 y", "Cs137", 0.0, 2.0 },
    // These are read already
    { "Cs137 at 100 cm, 10 uCi", "Cs137", 10.0, -1.0 }, { "Cs137 at 200cm, 10 uCi", "Cs137", 10.0, -1.0 }, { "Run 12 Cs-137, 10 uCi", "Cs137", 10.0, -1.0 },
    { "2022-08-25, Cs-137, 10 uCi", "Cs137", 10.0, -1.0 }, { "Cal Eu152 at 25 cm, Age=20 y", "Eu152", 0.0, 20.0 }, { "3 152Eu at 25 cm, Age=20 y", "Eu152", 0.0, 20.0 },
    { "152Eu 154Eu at 1 m, Age=20 y", "Eu152", 0.0, 20.0 }, { "152Eu 154Eu at 1 m, Age=20 y", "Eu154", 0.0, 20.0 },
    { "57Co 60Co at 1 m, Age=20 y", "Co57", 0.0, 20.0 }, { "57Co 60Co at 1 m, Age=20 y", "Co60", 0.0, 20.0 },
    { "152Eu 25 cm, 10 uCi", "Eu152", 10.0, -1.0 }, { "At 211, 10 uCi", "At211", 10.0, -1.0 }, { "60 Co 57 cm, 10 uCi", "Co60", 10.0, -1.0 },
    { "Run 3-57 Co 60 cm, 10 uCi", "Co57", 10.0, -1.0 },
    { "Cs137 and 244Cm, 10 uCi", "Cm244", 0.0, -1.0 }, { "In111 and In 113 m, Age=20 y", "In113m", 0.0, 20.0 } };
  for( const tuple<string,string,double,double> &text : texts )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( get<0>(text), nuclide( get<1>(text) ), false );
    BOOST_CHECK_MESSAGE( src.has_value(), "'" << get<0>(text) << "' is not taken to be of " << get<1>(text) );
    if( !src )
      continue;
    BOOST_CHECK_MESSAGE( fabs( std::max( src->spec.activity, 0.0 ) - get<2>(text)*uCi ) < 1.0E-6*uCi,
                         "'" << get<0>(text) << "' gave " << src->spec.activity/uCi << " uCi" );
    const double age = (src->spec.ageAtReference < 0.0) ? -1.0 : src->spec.ageAtReference/year;
    BOOST_CHECK_MESSAGE( fabs( age - get<3>(text) ) < 1.0E-6, "'" << get<0>(text) << "' gave an age of " << age << " y" );
  }

  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "2022-08-24 Na-22 at 1 m, Age=20 y", nuclide("Na24"), false ) );
  BOOST_CHECK( !MakeDrfCalc::sourceFromTitle( "2022-08-24 Na 22 at 1 m, Age=20 y", nuclide("Na24"), false ) );
}//BOOST_AUTO_TEST_CASE( source_from_title_text_around_nuclide )


// The activity is also found after another number without a comma between them
BOOST_AUTO_TEST_CASE( source_from_title_activity_after_number )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs, run 12 10 uCi", "137Cs, 25 cm 10 uCi", "137Cs, 300 s 10 uCi", "137Cs, SN 1234 10 uCi",
                                   "137Cs, 2022-08-25 10 uCi", "137Cs, 25 cm (10 uCi)", "137Cs, 300 s, 25 cm 10 uCi",
                                   "137Cs, 08/25/2022 10 uCi", "137Cs, 10:24 10 uCi", "137Cs, SN 12-34 10 uCi", "137Cs, run 12/10 uCi",
                                   "137Cs, run 12,10 uCi", "137Cs, 2022-08-25,10 uCi", "137Cs, 25 cm at 10 uCi", "137Cs, 5 mm Pb 10 uCi",
                                   "137Cs, 22 \xC2\xB0""C 10 uCi", "137Cs, 10:24 AM 10 uCi", "137Cs, #3 (10 uCi)", "137Cs, run 12: 10 uCi", "137Cs, (3) 10 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text << "' is said to be unread" );
    }
  }//for( loop over texts )

  // But not if the numbers are of the same value, so the last one alone is not the activity; nor after another nuclide
  for( const char * const text : { "137Cs, 1 500 uCi", "137Cs, 12 500 uCi", "137Cs, 10 +- 1 uCi", "137Cs, 10 +/- 1 uCi", "137Cs, 10 - 20 uCi",
                                   "137Cs, 10-20 uCi", "137Cs, 10 to 20 uCi", "137Cs, 3 x 10 uCi", "137Cs, 25 cm Co60 5 uCi", "137Cs, 5 cm 22 C" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, true );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
  }

  // The comma may be a decimal one, and an unknown word or dots may make the two numbers one value
  for( const char * const text : { "137Cs, 25 cm 2,5 uCi", "137Cs, 25 cm (2,5 uCi)", "137Cs, 2022-08-25 2,5 uCi", "137Cs, 300 s 37,5 kBq", "137Cs, 2,5 uCi",
                                   "137Cs, run 3 2,5 uCi", "137Cs, 25 cm 0,5 uCi", "137Cs, 10 err 0.5 uCi", "137Cs, about 10 err 0.5 uCi",
                                   "137Cs, 10 ... 20 uCi", "137Cs, 10\xE2\x80\xA6 20 uCi", "137Cs, 10 bis 20 uCi", "137Cs, 25 cm 10 (0.5 uCi)",
                                   "137Cs, 1\xC2\xA0""500 uCi", "137Cs, 10\xC2\xA0\xC2\xB1\xC2\xA0""0.5 uCi" } )  //with no-break spaces
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
    }
  }//for( loop over texts )

  // In a title too, only if there is an activity; and with other text before the numbers
  for( const char * const text : { "137Cs, 1 500 uCi", "137Cs, 1 000 uCi", "137Cs, about 1 000 uCi", "137Cs, run 12 500 uCi", "137Cs, 12 10 uCi",
                                   "137Cs, 25 cm 1,50 uCi", "137Cs, 10 - 20 uCi", "137Cs, 25 cm Co60 5 uCi", "137Cs, Co60: 5 uCi" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
  }
  const std::optional<MakeDrfCalc::TitleSource> no_activity = MakeDrfCalc::sourceFromTitle( "137Cs, 25 cm 300 s 22 C", cs137, false );
  BOOST_REQUIRE( no_activity );
  BOOST_CHECK_EQUAL( no_activity->spec.activity, 0.0 );
  BOOST_CHECK( no_activity->unread.empty() );
}//BOOST_AUTO_TEST_CASE( source_from_title_activity_after_number )


// The uncertainty of an activity is not taken as the activity
BOOST_AUTO_TEST_CASE( source_from_title_activity_uncertainty )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs,10\xC2\xB1""0.5 uCi", "137Cs, 10\xC2\xB1""1 uCi", "137Cs, 10+-0.5 uCi", "137Cs, 10+/-0.5 uCi",
                                   "137Cs, 10 uCi \xC2\xB1 0.5 uCi", "137Cs, 10 uCi +- 5%" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      // Either it is read, or the user is told that it was not
      const bool is_read = (fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi);
      BOOST_CHECK_MESSAGE( is_read || ((src->spec.activity <= 0.0) && !src->unread.empty()),
                           "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    }
  }//for( loop over texts )

  // Nor is the end of a range, product, or other number
  for( const char * const text : { "137Cs, 10~20 uCi", "137Cs, 10\xE2\x80\x93""20 uCi", "137Cs, 10/20 uCi", "137Cs, 10..20 uCi", "137Cs, 3*10 uCi",
                                   "137Cs, 3.7\xC3\x97""10 kBq", "137Cs, 1.5.2 uCi" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
  }
}//BOOST_AUTO_TEST_CASE( source_from_title_activity_uncertainty )


// An underscore before the first comma does not always make the text the name of a source in a Source.lib file
BOOST_AUTO_TEST_CASE( source_from_title_activity_after_underscore )
{
  set_data_dir();
  const double uCi = PhysicalUnits::microCi;

  const vector<pair<string,string>> texts{ { "Cal_Eu152, 10 uCi", "Eu152" }, { "Am_241,10uCi", "Am241" }, { "Am_241, 10 uCi", "Am241" },
    { "Run_12 137Cs, 10 uCi", "Cs137" }, { "2022_08_25 Cs137, 10 uCi", "Cs137" }, { "Cs137 shelf_2, 10 uCi", "Cs137" }, { "137CS_A12, 10 uCi", "Cs137" },
    { "137CS_A12,10 uCi", "Cs137" }, { "Cs137_SN123, 10 uCi", "Cs137" }, { "Cs137_HPGe at 200 cm, 10 uCi", "Cs137" },
    { "Cs137_A12 @ 250 CM, 10 uCi", "Cs137" }, { "Cs137_A12 @ 1 m 35S, 10 uCi", "Cs137" }, { "Cs137 @ 250CM_run 2, 10 uCi", "Cs137" },
    // Without an underscore, a distance, time, or temperature after an "@" is not another nuclide either
    { "Cs137 @ 250 CM, 10 uCi", "Cs137" }, { "Cs-137 @ 250 CM, 10 uCi", "Cs137" }, { "CS137 @ 250CM, 10 UCI", "Cs137" }, { "CS137 @ 240CM, 10 UCI", "Cs137" },
    { "Cs137 @ 35 S, 10 uCi", "Cs137" }, { "Cs137 @ 1 m 35S, 10 uCi", "Cs137" }, { "Cs137 @ 14 C, 10 uCi", "Cs137" }, { "Cs137 @ +14 C, 10 uCi", "Cs137" },
    { "Cs137 @ 3H, 10 uCi", "Cs137" }, { "Cs137 @ 90 Y, 10 uCi", "Cs137" }, { "Cs137 @ 111 in, 10 uCi", "Cs137" }, { "Cs137 @ 25 CM 35 S, 10 uCi", "Cs137" },
    { "Cm244 @ 250 CM, 10 uCi", "Cm244" } };
  for( const pair<string,string> &text : texts )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, nuclide(text.second), is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK( src->unread.empty() );
    }
  }//for( loop over texts )

  // Of which source the activity is, is not known if another one is before the comma
  const vector<pair<string,string>> two_sources{ { "Cs137_Co60, 10 uCi", "Cs137" }, { "Cs137_60Co mix, 10 uCi", "Cs137" }, { "137CS_A12 + Co60, 10 uCi", "Cs137" },
    { "Eu152_Cs137, 10 uCi", "Eu152" }, { "Cs137 @ 1 m with Co60, 10 uCi", "Cs137" }, { "Cs137 Co60, 10 uCi", "Cs137" },
    { "Cs137 @ 1 m with 244Cm, 10 uCi", "Cs137" }, { "Cs137 @ 250 CM + Co60, 10 uCi", "Cs137" }, { "Cs137_Co60 @ 250 CM, 10 uCi", "Cs137" },
    { "Cs137 @ 1 m_Co60, 10 uCi", "Cs137" } };
  for( const pair<string,string> &text : two_sources )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, nuclide(text.second), false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
  }

  // It may still be the name of one
  std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( "137CS_A12, 10 uCi", nuclide("Cs137"), false );
  BOOST_REQUIRE( src );
  BOOST_CHECK( SpecUtils::istarts_with( src->libraryName, "137CS_A12" ) );
  src = MakeDrfCalc::sourceFromTitle( "137CS_A12, 25 cm", nuclide("Cs137"), false );
  BOOST_REQUIRE( src );
  BOOST_CHECK_EQUAL( src->spec.activity, 0.0 );
  BOOST_CHECK( src->unread.empty() );
  src = MakeDrfCalc::sourceFromTitle( "137CS_A12, 25 cm", nuclide("Cs137"), true );
  BOOST_REQUIRE( src );
  BOOST_CHECK( src->unread.empty() );
  src = MakeDrfCalc::sourceFromTitle( "137CS_A12,100 uCi", nuclide("Cs137"), true );  //not "12,100"
  BOOST_REQUIRE( src );
  BOOST_CHECK_CLOSE( src->spec.activity, 100.0*uCi, 1.0E-6 );

  // The activity that can not be read is not needed if there is a source with the name, so it is known which text it is
  src = MakeDrfCalc::sourceFromTitle( "137CS_A12, 1,50 uCi, Age=2 fortnights", nuclide("Cs137"), false );
  BOOST_REQUIRE( src );
  BOOST_CHECK_EQUAL( src->unread.size(), 2 );
  BOOST_CHECK_EQUAL( src->unreadActivity, "1,50 uCi" );
}//BOOST_AUTO_TEST_CASE( source_from_title_activity_after_underscore )


// After an "@", the number of a nuclide written like "Co-60" is not that of a time or distance, whose unit is the letter after it, while
//  the number of "250-cm" or "3-h" is not a mass number
BOOST_AUTO_TEST_CASE( source_from_title_dash_after_at )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  // Of which of the two sources the activity is, is not known
  for( const char * const text : { "Cs137 @ 1 m with Co-60 s/n 12, 10 uCi", "Cs137 @ 1 m with Co-60 in holder, 10 uCi",
                                   "Cs137 @ 1 m with Co-60 H=100 cm, 10 uCi", "Cs137 @ 1 m with Co 60 in pig, 10 uCi",
                                   "Cs137_A12 @ 25 cm with Co-60 s/n 12, 10 uCi", "Cs137 @ 1 m with Eu_152 in box, 10 uCi",
                                   "Cs137 @ 1 m with 244-Cm, 10 uCi",
                                   // The "m" is a distance, and not of a metastable state
                                   "Cs137 @ 1 m Co-60, 10 uCi", "Cs137 @ 1 m Co-60 in holder, 10 uCi", "Cs137 1 m Co-60, 10 uCi",
                                   "Cs137 1 m Co 60, 10 uCi", "Cs137 1 m Co 60 in pig, 10 uCi",
                                   // But here it is of a metastable state, and the word before the number is not part of the name
                                   "Cs137 1 m with 166m Ho, 10 uCi", "Cs137 1 m and 110m Ag, 10 uCi", "Cs137 1 m and 99m Tc, 10 uCi",
                                   "Cs137 1 m with 110m-Ag, 10 uCi", "Cs137 @ 1 m near 166m Ho, 10 uCi", "Cs137 @ 1 m with 166m Ho, 10 uCi",
                                   "Cs137 with 166m Ho, 10 uCi", "cs137 1 m with 166m ho, 10 uci", "cs137 1 m with 60 co, 10 uci",
                                   "Cs137 1 m In 111 in pig, 10 uCi",
                                   // These are read already
                                   "Cs137 1 m Co60, 10 uCi", "Cs137 with 166mHo, 10 uCi",
                                   "Cs137 @ 1 m with Co60 s/n 12, 10 uCi", "Cs137 @ 1 m with Co-60, 10 uCi", "Cs137 with Co-60 s/n 12, 10 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    }
  }//for( loop over texts )

  // There is only one source
  for( const char * const text : { "Cs137 @ 250-cm, 10 uCi", "Cs137 @ 1 m 3-h count, 10 uCi", "Cs137 @ 1 m 35-s count, 10 uCi", "Cs137_A12 @ 250-cm, 10 uCi",
                                   "Cs137 @ 14-c, 10 uCi", "Cs137 3-h count, 10 uCi", "Cs137 35-s count, 10 uCi", "Cs137 250-cm, 10 uCi",
                                   "Cs137, 3-h count, 10 uCi", "Cs137, 250-cm, 10 uCi",
                                   // A height, voltage, or thickness is not tritium, astatine, or iron
                                   "Cs137 1 m h 3 cm, 10 uCi", "Cs137 1 m H 3 cm, 10 uCi", "Cs137 at 1 m h 3 cm, 10 uCi", "Cs137 1 m h 3.5 in, 10 uCi",
                                   "Cs137 @ 1 m h 3.5 cm, 10 uCi", "Cs137 1 m at 211 V, 10 uCi", "Cs137 1 m Fe 55 mm, 10 uCi",
                                   // These are read already
                                   "Cs137 1 m Cs-137, 10 uCi", "Cs137 1 m Al-27 box, 10 uCi", "Cs137 @ H 3 cm, 10 uCi",
                                   "Cs137 @ 25-cm, 10 uCi", "Cs137 @ 250 cm, 10 uCi", "Cs137 @ 1 m 3 h count, 10 uCi", "Cs-137 @ 1 m in holder, 10 uCi",
                                   "Cs137 @ 1 m, Cs-137 s/n 12, 10 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    }
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( source_from_title_dash_after_at )


// Before the nuclide there may be a distance, serial number, label, time, or temperature that looks like a nuclide
BOOST_AUTO_TEST_CASE( source_from_title_label_before_nuclide )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi, year = PhysicalUnits::year;

  for( const char * const text : { "HPGe at 200 cm, Cs137, 10 uCi, Age=20 y", "SN 123, 137Cs, 10 uCi, Age=20 y", "2022-08-12 C hall, Cs137, 10 uCi, Age=20 y",
                                   "HPGe 250 cm, Cs137, 10 uCi, Age=20 y", "Room B12, 137Cs, 10 uCi, Age=20 y", "30 s, Cs137, 10 uCi, Age=20 y",
                                   "Live 35 s, Cs137, 10 uCi, Age=20 y", "22 C, Cs137, 10 uCi, Age=20 y",
                                   "Det B12 @ 25 cm Cs137, 10 uCi, Age=20 y", "C12_run Cs137, 10 uCi, Age=20 y",
                                   // These are read already
                                   "HPGe at 25 cm, Cs137, 10 uCi, Age=20 y", "SN 1234, 137Cs, 10 uCi, Age=20 y", "300 s, Cs137, 10 uCi, Age=20 y",
                                   "HPGe at 200 cm Cs137, 10 uCi, Age=20 y" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_CHECK_MESSAGE( src.has_value(), "'" << text << "' is not taken to be of Cs137" );
    if( !src )
      continue;
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_CLOSE( src->spec.ageAtReference, 20.0*year, 1.0E-6 );
  }//for( loop over texts )

  // If the nuclide is the source, it is found, also if it could be something else
  const vector<pair<string,string>> sources{ { "At 211, 10 uCi", "At211" }, { "SN 113, 10 uCi", "Sn113" }, { "SN113, 10 uCi", "Sn113" },
                                             { "C14, 10 uCi", "C14" }, { "35 S, 10 uCi", "S35" } };
  for( const pair<string,string> &text : sources )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, nuclide(text.second), false );
    BOOST_REQUIRE_MESSAGE( src.has_value(), "'" << text.first << "' is not taken to be of " << text.second );
    BOOST_CHECK_CLOSE( src->spec.activity, 10.0*uCi, 1.0E-6 );
  }

  // The first of two sources is not one of these, so the second does not get the activity
  const std::optional<MakeDrfCalc::TitleSource> second = MakeDrfCalc::sourceFromTitle( "Co60, Cs137, 10 uCi", cs137, false );
  BOOST_CHECK( !second || (second->spec.activity <= 0.0) );
}//BOOST_AUTO_TEST_CASE( source_from_title_label_before_nuclide )


// The first comma of the text may be the decimal one of the activity, and not one that is after the nuclide
BOOST_AUTO_TEST_CASE( source_from_title_first_comma_is_decimal )
{
  set_data_dir();
  const double uCi = PhysicalUnits::microCi;

  // The digits after the comma are not the activity, which is said, as it is for "137Cs, 2,5 uCi"
  for( const char * const text : { "137Cs 2,5 uCi", "137Cs 25 cm 2,5 uCi", "137Cs 2,55 uCi", "137Cs 37,5 kBq", "Cs137 2,5 uCi", "Cs-137 2,5 uCi",
                                   "Cs 137 2,5 uCi", "Cs137: 2,5 uCi", "137Cs (2,5 uCi)", "137Cs A=2,5 uCi", "137Cs @ 25 cm 2,5 uCi",
                                   "137Cs at 1 m 2,5 uCi", "137Cs 300 s 2,5 uCi", "137Cs 2,5uCi{26,10}", "137Cs 2,5 uCi Age=2 y",
                                   "137Cs 2,5 uCi, 25 cm", "137Cs 25,10 uCi", "137Cs 10 +- 2,5 uCi", "137CS_A12 2,5 uCi",
                                   "2,5 uCi 137Cs", "2,5 uCi Cs-137, 25 cm", "1,50 uCi 137Cs", "137Cs 1.250,5 uCi",
                                   // After a word that does not need a number, the comma may be either
                                   "137Cs about 2,5 uCi", "137Cs, about 2,5 uCi", "137Cs ca. 2,5 uCi", "137Cs source 2,5 uCi", "137Cs at 210,5 kBq", "137Cs, ca 40,5 kBq",
                                   "137Cs act-1,5 uCi", "137Cs ACT-1,5 uCi", "137CS ACT-125,5 KBQ", "137Cs source-2,5 uCi", "137Cs HPGe det 2,5 uCi",
                                   "137Cs 3x3 NaI detector 2,5 uCi", "137Cs 2x2,5 uCi", "137Cs sources 2x2,5 uCi", "137Cs AB-1234 2,5 uCi",
                                   // The word before the dash is the unit of a value, and not of a serial number
                                   "137Cs, 25 cm-125,5 kBq", "137Cs, 1 m-125,5 kBq", "137Cs, 300 s-125,5 kBq", "137Cs, 25 mm-125,5 kBq", "137Cs, 5 g-125,5 kBq",
                                   "137Cs, 662 keV-125,5 kBq", "137Cs, 25 CM-2,5 uCi", "137Cs, 1 M-2,5 uCi", "137Cs, 22 C-2,5 uCi", "137Cs 25 cm-125,5 kBq",
                                   "Cs137-25 cm-125,5 kBq", "137Cs @ 25 cm-125,5 kBq", "137Cs, 25cm-125,5 kBq", "137CS, 25 CM-125,5 KBQ", "137Cs, 22 deg C-125,5 kBq",
                                   "137Cs, 5 uR/h-125,5 kBq", "137Cs, 5 g/cm2-125,5 kBq", "137Cs 10 uCi-125,5 kBq", "137Cs, pos 25cm-125,5 kBq", "137Cs, det 25 cm-125,5 kBq",
                                   "137Cs 2022_08_25_25 cm-125,5 kBq",
                                   // Or it is of what the value is of
                                   "137Cs, 2 mm Pb-125,5 kBq", "137Cs, 25 cm away-125,5 kBq", "137Cs, Aug 25 cm away-125,5 kBq", "137Cs, 2022-08-25 12:30 pm 25 cm away-125,5 kBq",
                                   // The nuclide is only found from the whole text
                                   "Cs (137) 2,5 uCi", "Cs source 137 2,5 uCi", "Cesium source 137 2,5 uCi", "Cs source 137 1,50 uCi",
                                   "Cs source 137 @ 25 cm 2,5 uCi", "Cs source 137 @ 200 cm 2,5 uCi", "2,5 uCi Cs source 137",
                                   // These are not read already
                                   "137Cs 0,5 uCi", "137Cs 1,50 uCi", "137Cs 25 cm 1,50 uCi", "137Cs, 2,5 uCi", "137Cs,2,5 uCi", "137Cs @ 1 m, 2,5 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, nuclide("Cs137"), is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << text << "' is not taken to be of Cs137" );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
      BOOST_CHECK_MESSAGE( !src->unreadActivity.empty(), "The activity of '" << text << "' is not the unread text" );
    }
  }//for( loop over texts )

  // The comma is after the nuclide, a name, a date, or another value; these are read already
  const vector<tuple<string,string,double>> texts{ { "137Cs,5 uCi", "Cs137", 5.0 }, { "137Cs, 5 uCi", "Cs137", 5.0 }, { "Cs137,5 uCi", "Cs137", 5.0 },
    { "Cs-137,5 uCi", "Cs137", 5.0 }, { "Cs 137,5 uCi", "Cs137", 5.0 }, { "Cs_137,5 uCi", "Cs137", 5.0 }, { "cesium 137,5 uCi", "Cs137", 5.0 },
    { "cesium 137,500 uCi", "Cs137", 500.0 }, { "Cs source 137,5 uCi", "Cs137", 5.0 }, { "Hf178m2,5 uCi", "Hf178m2", 5.0 }, { "Ho166m,5 uCi", "Ho166m", 5.0 },
    { "Run 2 137Cs,5 uCi", "Cs137", 5.0 }, { "Run 12 Cs137,5 uCi", "Cs137", 5.0 }, { "2022-08-25 Cs-137,5 uCi", "Cs137", 5.0 },
    { "137Cs 25 cm,10 uCi", "Cs137", 10.0 }, { "137Cs @ 25 cm,10 uCi", "Cs137", 10.0 }, { "137Cs run 12,10 uCi", "Cs137", 10.0 }, { "137Cs SN 12,10 uCi", "Cs137", 10.0 },
    { "137Cs 2022-08-25,10 uCi", "Cs137", 10.0 }, { "137Cs 10:24,10 uCi", "Cs137", 10.0 }, { "137Cs #3,5 uCi", "Cs137", 5.0 }, { "137Cs A3,5 uCi", "Cs137", 5.0 },
    { "137CS_A12,5 uCi", "Cs137", 5.0 }, { "Cs137_3,5 uCi", "Cs137", 5.0 }, { "137Cs 25, 10 uCi", "Cs137", 10.0 }, { "137Cs run 12, 10 uCi", "Cs137", 10.0 },
    { "137Cs 25,5 cm, 10 uCi", "Cs137", 10.0 }, { "137Cs @ 25,5 cm, 10 uCi", "Cs137", 10.0 }, { "137Cs 2,5 mm Pb, 10 uCi", "Cs137", 10.0 },
    { "run 12,137Cs,5 uCi", "Cs137", 5.0 }, { "det 3,137Cs,5 uCi", "Cs137", 5.0 }, { "run 12,100 uCi 137Cs", "Cs137", 100.0 }, { "HPGe, Cs-137,10 uCi", "Cs137", 10.0 },
    { "137Cs @ 25 cm run 12,10 uCi", "Cs137", 10.0 }, { "137Cs, 25 cm run 12,10 uCi", "Cs137", 10.0 }, { "137Cs shelf 3,10 uCi", "Cs137", 10.0 },
    { "137Cs S/N 12A34,10 uCi", "Cs137", 10.0 }, { "137Cs 25 Aug 2022,10 uCi", "Cs137", 10.0 }, { "137Cs Aug. 25,10 uCi", "Cs137", 10.0 },
    { "137Cs 25.5,10 uCi", "Cs137", 10.0 }, { "137Cs 25,2.5 uCi", "Cs137", 2.5 },
    // A serial number with a dash
    { "137Cs AB-1234,10 uCi", "Cs137", 10.0 }, { "137Cs ABC-123,10 uCi", "Cs137", 10.0 }, { "137Cs, AB-1234,10 uCi", "Cs137", 10.0 }, { "137Cs AB-12,10 uCi", "Cs137", 10.0 },
    { "137Cs ab-1234,10 uCi", "Cs137", 10.0 }, { "137CS AB-1234,10 UCI", "Cs137", 10.0 }, { "137CS_A-12,10 uCi", "Cs137", 10.0 }, { "137Cs, 25 cm AB-1234,10 uCi", "Cs137", 10.0 },
    { "137Cs run 12 AB-1234,10 uCi", "Cs137", 10.0 }, { "137Cs run 12 ab-1234,10 uCi", "Cs137", 10.0 }, { "137Cs, 25 cm-AB-1234,10 uCi", "Cs137", 10.0 },
    { "137Cs, S-1234,10 uCi", "Cs137", 10.0 }, { "137Cs 25 cm C-1234,10 uCi", "Cs137", 10.0 }, { "137Cs 2022-08-25 S-1234,10 uCi", "Cs137", 10.0 },
    { "137Cs SN 12C-34,10 uCi", "Cs137", 10.0 }, { "137CS 25 CM AB-1234,10 UCI", "Cs137", 10.0 },
    // The word is the nuclide, and not a unit
    { "HPGe, 25 C-14,5 uCi", "C14", 5.0 }, { "HPGe, run 12 H-3,5 uCi", "H3", 5.0 },
    // The number, or size, of a detector
    { "137Cs det 3,10 uCi", "Cs137", 10.0 }, { "137Cs detector 3,10 uCi", "Cs137", 10.0 }, { "det 3,10 uCi 137Cs", "Cs137", 10.0 }, { "137Cs, det 3,10 uCi", "Cs137", 10.0 },
    { "137Cs 25 cm det 3,10 uCi", "Cs137", 10.0 }, { "137Cs NaI 3x3,10 uCi", "Cs137", 10.0 }, { "137Cs NaI(Tl) 3 x 3,10 uCi", "Cs137", 10.0 }, { "137Cs, NaI 3x3,10 uCi", "Cs137", 10.0 },
    { "137Cs NaI 2x4x16,10 uCi", "Cs137", 10.0 }, { "137Cs 2x4x16,10 uCi", "Cs137", 10.0 },
    // The nuclide is only found from the whole text
    { "HPGe, Cs source 137,10 uCi", "Cs137", 10.0 }, { "Cs source (137),5 uCi", "Cs137", 5.0 }, { "Cs source 137 run 12,10 uCi", "Cs137", 10.0 }, { "Hf source 178m2,5 uCi", "Hf178m2", 5.0 } };
  for( const tuple<string,string,double> &text : texts )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( get<0>(text), nuclide(get<1>(text)), is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << get<0>(text) << "' is not taken to be of " << get<1>(text) );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - get<2>(text)*uCi) < 1.0E-6*uCi, "'" << get<0>(text) << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << get<0>(text) << "' is said to be unread" );
    }
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( source_from_title_first_comma_is_decimal )


// A comma that separates thousands is part of the number, as a title is from a file, where the language of the user does not matter
BOOST_AUTO_TEST_CASE( source_from_title_thousands_separator )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi, cm = PhysicalUnits::cm;

  const vector<pair<string,double>> activities{ { "137Cs, 1,500 uCi", 1500.0 }, { "137Cs,1,500 uCi", 1500.0 }, { "137Cs 1,500 uCi", 1500.0 },
    { "Cs-137 1,500 uCi", 1500.0 }, { "137Cs (1,500 uCi)", 1500.0 }, { "137Cs, about 1,500 uCi", 1500.0 }, { "137Cs, ~1,500 uCi", 1500.0 },
    { "137Cs,+1,500 uCi", 1500.0 }, { "137Cs, 12,500.5 uCi", 12500.5 }, { "137Cs, 1,234,567 uCi", 1234567.0 }, { "137Cs, 37,000 kBq", 1000.0 },
    { "137Cs, 25 cm, 1,500 uCi", 1500.0 }, { "137Cs, 25 cm 1,500 uCi", 1500.0 }, { "137Cs 25 cm 1,500 uCi", 1500.0 },
    { "137Cs @ 1 m, about 1,500 uCi", 1500.0 }, { "137Cs, run 12, 1,500 uCi", 1500.0 }, { "137Cs,1,000uC{26,10}", 1000.0 },
    { "137Cs, 1,500 uCi, red", 1500.0 }, { "1,500 uCi 137Cs", 1500.0 }, { "137Cs, 1,000 s, 1,500 uCi", 1500.0 } };
  for( const pair<string,double> &text : activities )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, cs137, is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << text.first << "' is not taken to be of Cs137" );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - text.second*uCi) < 1.0E-6*text.second*uCi, "'" << text.first << "' gave "
                           << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text.first << "' is said to be unread" );
    }
  }//for( loop over texts )

  // The same goes for the distance and age
  std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( "137Cs,10uCi Age=1,000 d Distance=1,500 cm", cs137, true );
  BOOST_REQUIRE( src );
  BOOST_CHECK_CLOSE( src->spec.activity, 10.0*uCi, 1.0E-6 );
  BOOST_CHECK_CLOSE( src->spec.distance, 1500.0*cm, 1.0E-6 );
  BOOST_CHECK_CLOSE( src->spec.ageAtReference, 1000.0*PhysicalUnits::day, 1.0E-6 );
  BOOST_CHECK( src->unread.empty() );
  BOOST_CHECK_CLOSE( MakeDrfCalc::distanceFromSpectrumTitle( "Cs137 @ 1,500 cm, 300 s" ), 1500.0*cm, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( source_from_title_thousands_separator )


// But the comma does not separate thousands if the number before it may be of something else, like a run or serial number; nor if the
//  digits are not in groups of three
BOOST_AUTO_TEST_CASE( source_from_title_comma_may_not_be_thousands )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi, cm = PhysicalUnits::cm;

  for( const char * const text : { // 100 uCi of run 12, or 12100 uCi
                                   "137Cs run 12,100 uCi", "137Cs, run 12,100 uCi", "137Cs, run 1,500 uCi", "137Cs SN 12,500 uCi", "137Cs, shelf 3,500 uCi",
                                   "137Cs det 3,500 uCi", "137Cs B12,100 uCi", "137Cs NaI 3x3,100 uCi", "137Cs Aug 25,100 uCi", "137Cs, 2022-08-25,100 uCi",
                                   // Only the comma, and only in groups of three
                                   "137Cs, 2,5 uCi", "137Cs, 1,50 uCi", "137Cs, 0,500 uCi", "137Cs, 01,500 uCi", "137Cs, 1,5000 uCi", "137Cs, 1,500,5 uCi",
                                   "137Cs, 1'500 uCi", "137Cs, 1_500 uCi", "137Cs, 1 500 uCi",
                                   // A range, an uncertainty, and after another nuclide
                                   "137Cs, 10 - 1,500 uCi", "137Cs, 1,500 +- 10 uCi", "137Cs, 2 x 1,500 uCi", "137Cs, Co60, 1,500 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << text << "' is not taken to be of Cs137" );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
    }
  }//for( loop over texts )

  // Here it is clear that the comma separates two values
  const vector<pair<string,double>> separate{ { "Cs137,500 uCi", 500.0 }, { "Cs 137,500 uCi", 500.0 }, { "137Cs 25 cm,100 uCi", 100.0 }, { "137Cs, 25 cm,100 uCi", 100.0 },
    { "137Cs, SN 1234,500 uCi", 500.0 }, { "137CS_A12,100 uCi", 100.0 }, { "137Cs, 100, 10 uCi", 10.0 }, { "137Cs, 12, 100 uCi", 100.0 }, { "run 12,100 uCi 137Cs", 100.0 } };
  for( const pair<string,double> &text : separate )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - text.second*uCi) < 1.0E-6*uCi, "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
  }

  for( const char * const value : { "Distance=2,5 cm", "Distance=1,50 cm", "Distance=0,500 cm", "Age=2,5 y", "Age=1,5000 d" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( string("137Cs,10uCi ") + value, cs137, true );
    BOOST_REQUIRE( src );
    BOOST_CHECK_CLOSE( src->spec.activity, 10.0*uCi, 1.0E-6 );
    BOOST_CHECK_MESSAGE( (src->spec.distance < 0.0) && (src->spec.ageAtReference < 0.0) && (src->unread.size() == 1), "'" << value << "' was read" );
  }
  BOOST_CHECK_CLOSE( MakeDrfCalc::distanceFromSpectrumTitle( "Cs137 @ 25 cm,100 s" ), 25.0*cm, 1.0E-6 );
  BOOST_CHECK_EQUAL( MakeDrfCalc::distanceFromSpectrumTitle( "Cs137 @ 25,5 cm" ), -1.0 );
}//BOOST_AUTO_TEST_CASE( source_from_title_comma_may_not_be_thousands )


// If the number before the comma follows a value and a dash or underscore, the comma may be a decimal one, whatever the unit of the value is
BOOST_AUTO_TEST_CASE( source_from_title_dash_after_any_unit )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs, 25_cm-125,5 kBq", "137Cs, 300_s-125,5 kBq", "137Cs, 22_C-2,5 uCi", "137Cs_25_cm-125,5 kBq", "137Cs_@_25_cm-125,5 kBq",
                                   "137Cs, 5 \xC2\xB5""Sv/h-125,5 kBq", "137Cs, 5 \xCE\xBC""Sv/h-125,5 kBq", "137Cs, 5 \xC2\xB5""R/h-125,5 kBq",
                                   "137Cs, 3000 V-125,5 kBq", "137Cs 3000 V-125,5 kBq", "137Cs, 3 kV-125,5 kBq", "137Cs, 3000 volts-125,5 kBq", "137Cs, 77 K-125,5 kBq",
                                   "137Cs, 5 kcps-125,5 kBq", "137Cs, 500 mL-125,5 kBq", "137Cs, 1 L-125,5 kBq", "137Cs, 5 oz-125,5 kBq", "137Cs, 5 grams-125,5 kBq",
                                   "137Cs, 5 mGy-125,5 kBq", "137Cs, 5 ms-125,5 kBq", "137Cs, 5 percent-125,5 kBq", "137Cs, 4096 ch-125,5 kBq", "137Cs, 2 yd-125,5 kBq",
                                   // Not in any list so far
                                   "137Cs, 5 psi-125,5 kBq", "137Cs, 60 Hz-125,5 kBq", "137Cs, 5 torr-125,5 kBq", "137Cs, 20 kohm-125,5 kBq", "137Cs, 5 pcs-125,5 kBq",
                                   "137Cs, HV 3000 V-12,5 kBq", "137Cs, 3000-V-125,5 kBq", "137Cs, run 12, 3000 V-125,5 kBq",
                                   // An underscore instead of the dash
                                   "137Cs, 25 cm_125,5 kBq", "137Cs, 3000 V_125,5 kBq",
                                   // Another word after the unit
                                   "137Cs, 25_cm away-125,5 kBq", "137Cs, 25_cm_away-125,5 kBq", "137Cs, 25_cm_away_125,5 kBq", "137Cs, 25 cm away_125,5 kBq",
                                   "137Cs, 2_mm Pb-125,5 kBq", "137Cs, 3000 V bias-125,5 kBq", "137Cs, 3 kV bias-125,5 kBq", "137Cs, 5 kcps bkg-125,5 kBq",
                                   "137Cs, 500 mL beaker-125,5 kBq", "137Cs, 5 oz lead-125,5 kBq", "137Cs, 5 \xC2\xB5""Sv/h bkg-125,5 kBq",
                                   "137Cs, 5 percent dead time-125,5 kBq", "137Cs, 5 half lives-125,5 kBq", "137Cs, run 12, 3000 V bias-125,5 kBq",
                                   "137Cs, run 12 cm away-125,5 kBq", "137Cs, 2022-08-25 3000 V bias-125,5 kBq",
                                   // These numbers may be of a ratio, or a value, instead of a time
                                   "137Cs, 1:10 dilution-125,5 kBq", "137Cs, 2022-08-25 1500 psi-125,5 kBq",
                                   "137Cs_20220825_1200s_125,5 kBq", "Cs137_20220825_1200s_12,5 kBq", "137Cs_2022-08-25_1200_s_125,5 kBq", "137Cs_25-Aug-2022_1200s_125,5 kBq",
                                   "137Cs_20220825_1800_s-125,5 kBq", "137Cs_20220825_1500V_125,5 kBq", "137Cs_2022-08-25_1500_V_125,5 kBq", "137Cs_20220825_2500V_125,5 kBq",
                                   "137Cs_20220825_1000mm_125,5 kBq", "137Cs, 2022-08-25_1500 psi-125,5 kBq", "137Cs_20220825_600s_125,5 kBq", "137Cs_20220825_100cm_125,5 kBq",
                                   "137Cs_20220825_1500V_bias_125,5 kBq", "137Cs_20220825_1500_V_bias_125,5 kBq", "137Cs_20220825_1200_sec_125,5 kBq",
                                   "137Cs_20220825_1200_sec_live_125,5 kBq", "137Cs_20220825_1200_SEC_125,5 kBq", "137Cs_20220825_120000s_125,5 kBq",
                                   "137Cs_20220825_1200_\xC2\xB5""R/h_125,5 kBq", "137Cs_20220825_1000_mL_beaker_125,5 kBq", "137CS_20220825_1200S_125,5 KBQ",
                                   "HPGe, 137Cs_20220825_1500V_125,5 kBq",
                                   // Or instead of the day or year after a month
                                   "137Cs_Aug_25cm_125,5 kBq", "137Cs, Aug 25 psi-125,5 kBq", "137Cs_25Aug_2000V_125,5 kBq", "137Cs, 25 Aug 2000 V bias-125,5 kBq",
                                   "137Cs_08_25_1200s_125,5 kBq",
                                   // The unit is not a month
                                   "137Cs_300_sec_125,5 kBq", "137Cs, 300-sec-125,5 kBq", "137Cs_3000_volts_12,5 kBq", "137Cs_25_inch_125,5 kBq", "137Cs_2_disks_125,5 kBq" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << text << "' is not taken to be of Cs137" );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
    }
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( source_from_title_dash_after_any_unit )


// A serial number after a value, label, or date is still not the start of the activity; and a comma directly after a value still separates it
BOOST_AUTO_TEST_CASE( source_from_title_serial_number_after_value )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "137Cs, 25 cm AB-1234,10 uCi", "137Cs, 25_cm AB-1234,10 uCi", "137Cs, 25 cm, AB-1234,10 uCi", "137Cs run 12 AB-1234,10 uCi",
                                   "137Cs, SN 12 AB-1234,10 uCi", "137Cs, room 3 AB-1234,10 uCi", "137Cs 2022-08-25 S-1234,10 uCi", "137CS_A12_B-1234,10 uCi",
                                   "137Cs, 3000 V, 10 uCi", "137Cs, 3000 V,10 uCi", "137Cs, 25_cm,10 uCi", "137Cs, 5 \xC2\xB5""Sv/h,10 uCi", "137Cs, 5 psi,10 uCi",
                                   "137Cs, 25_cm, 10 uCi",
                                   // Dates in words, or with a time
                                   "137Cs, 25 Aug 2022 AB-1234,10 uCi", "137Cs, Aug 25 2022 AB-1234,10 uCi", "137Cs, Aug 25 AB-1234,10 uCi",
                                   "137Cs, Aug. 25 AB-1234,10 uCi", "137Cs, August 2022 AB-1234,10 uCi", "137Cs, 20220825 AB-1234,10 uCi",
                                   "137Cs, 20220825_123015 AB-1234,10 uCi", "137Cs, 2022-08-25 12:30 AB-1234,10 uCi", "137Cs, 2022-08-25 12:30:15 AB-1234,10 uCi",
                                   "137Cs, 2022-08-25T12:30:15 AB-1234,10 uCi", "137Cs, 2022-08-25_12-30-15 AB-1234,10 uCi", "137Cs, 8/25/22 9:30 AB-1234,10 uCi",
                                   "137Cs, 12:30 AB-1234,10 uCi", "137Cs, 2022-08-25 12:30 ab-1234,10 uCi", "137Cs, 25 cm, 25 Aug 2022 AB-1234,10 uCi",
                                   "137Cs_20220825_1230 AB-1234,10 uCi", "137Cs_20220825_1230_S-1234,10 uCi", "137Cs_20220825_S_12,10 uCi", "137Cs_20220825_1230_disk_12,10 uCi",
                                   "137Cs_20220825_1230_ab-1234,10 uCi", "137Cs_20220825_0930am_12,10 uCi", "137Cs_20220825T1230Z_disk_12,10 uCi",
                                   "137Cs, 2022-08-25 V-1234,10 uCi", "137Cs, Aug 25th disk_12,10 uCi", "137Cs, 25-Okt-22 disk_12,10 uCi", "137Cs 25-Okt-2022,10 uCi",
                                   "137Cs, 2022-08-25 12:30:15.123 disk_12,10 uCi",
                                   // What is after a date or time may look like a unit
                                   "137Cs 8/25/2022 2:05 PM disk_12,10 uCi", "137Cs 8/25/2022 2:05:33 PM Eckert-1234,10 uCi", "137Cs, 2022-08-25 12:30pm disk_12,10 uCi",
                                   "137Cs, Aug 25 2022 2:05 PM Falcon_12,10 uCi", "137Cs_20220825_0930am_disk_12,10 uCi", "137Cs, 2022-08-25 in holder_3,10 uCi",
                                   "137Cs, 2022-08-25 12:30 in holder_3,10 uCi", "137Cs, 2022-08-25 F disk_12,10 uCi",
                                   // A value before the serial number
                                   "137Cs_20220825_1200s_AB-1234,10 uCi", "137Cs_20220825_1200s,10 uCi", "137Cs_20220825_1500V_run_3,10 uCi",
                                   // The number is of the nuclide
                                   "HPGe, Cs-137 AB-1234,10 uCi", "HPGe, Cs-137 ab-1234,10 uCi", "HPGe, Cs-137_AB-1234,10 uCi",
                                   "HPGe, Cs-137 disk_12,10 uCi", "HPGe, 137Cs disk_12,10 uCi", "HPGe, 137Cs_Falcon_12,10 uCi", "HPGe, 137Cs Eckert-1234,10 uCi",
                                   "HPGe, 137Cs ab-1234,10 uCi", "HPGe, 137-Cs disk_12,10 uCi", "HPGe, 137 Cs disk_12,10 uCi", "2022-08-25, 137Cs disk_12,10 uCi",
                                   "run 5, 137Cs disk_12,10 uCi", "137Cs disk_12,10 uCi", "foo, 137Cs_12,10 uCi", "137Cs_12,10 uCi", "foo, Cs-137_12,10 uCi",
                                   "HPGe @ 25 cm, 137Cs_12,10 uCi", "HPGe_20220825_1500V, 137Cs_12,10 uCi",
                                   // The word is a label
                                   "137Cs, 25_cm_run_3,10 uCi", "137Cs, 1230 run-5,10 uCi", "137Cs, day 2 shelf_3,10 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE_MESSAGE( src, "'" << text << "' is not taken to be of Cs137" );
      BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text << "' is said to be unread" );
    }
  }//for( loop over texts )

  // Other nuclides with the mass number first; the letters of some may also be a unit, or have an "m" with them
  const vector<pair<string,string>> others{ { "foo, 60Co Disk-1234,10 uCi", "Co60" }, { "foo, 60Co_3,10 uCi", "Co60" }, { "foo, 152Eu disk_12,10 uCi", "Eu152" },
    { "foo, 110mAg disk_12,10 uCi", "Ag110m" }, { "foo, Ag-110m disk_12,10 uCi", "Ag110m" }, { "foo, 14C disk_12,10 uCi", "C14" }, { "foo, 35S_12,10 uCi", "S35" } };
  for( const pair<string,string> &text : others )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, nuclide(text.second), false );
    BOOST_REQUIRE_MESSAGE( src, "'" << text.first << "' is not taken to be of " << text.second );
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text.first << "' is said to be unread" );
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( source_from_title_serial_number_after_value )


// Before the nuclide, "22C" is a temperature, wherever the first comma is
BOOST_AUTO_TEST_CASE( source_from_title_temperature_before_nuclide )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi, Ci = PhysicalUnits::curie;

  const vector<pair<string,double>> texts{ { "HPGe at 25 cm, 22C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, 22C, Cs137, 10 uCi", 10.0*uCi },
    { "HPGe @ 25 cm, 22C, Cs137, 10 uCi", 10.0*uCi }, { "2022-08-25, 22C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, 22.5C, Cs137, 10 uCi", 10.0*uCi },
    { "HPGe, at 22C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, T=22C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, -5C, Cs137, 10 uCi", 10.0*uCi },
    { "HPGe, 22C Cs137, 10 uCi", 10.0*uCi }, { "HPGe, 22c, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, 22C, Cs137", 0.0 }, { "HPGe, 22C Cs137", 0.0 },
    // These are read already: other ways to write a temperature,
    { "HPGe at 25 cm, 22 C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe 22C, Cs137, 10 uCi", 10.0*uCi }, { "22C, Cs137, 10 uCi", 10.0*uCi },
    { "HPGe, 25 cm, 22C, Cs137, 10 uCi", 10.0*uCi }, { "HPGe, 72F, Cs137, 10 uCi", 10.0*uCi },
    // an activity before the nuclide, whose unit can not be a temperature,
    { "HPGe, 10 uCi, Cs137", 10.0*uCi }, { "HPGe, 100uC, Cs137", 100.0*uCi }, { "HPGe, 22mC, Cs137", 0.022*Ci }, { "HPGe, 22Ci, Cs137", 22.0*Ci },
    // and directly after the nuclide, where "C" is curie, as GADRAS writes it
    { "137Cs,1C{26,10}", 1.0*Ci }, { "137Cs,1.5C", 1.5*Ci }, { "Cs137, 22C", 22.0*Ci }, { "137Cs,1C, 60Co, 5 uCi", 1.0*Ci },
    { "137Cs,1C{26,10}+60Co,5uC{13,5}", 1.0*Ci }, { "137Cs,14C{26,10}", 14.0*Ci }, { "137Cs, 14C, 25 cm", 14.0*Ci },
    // But not if there is an activity too
    { "137Cs, 22C, 10 uCi", 10.0*uCi }, { "137Cs, 13C, 10 uCi", 10.0*uCi }, { "137Cs, 22C 10 uCi", 10.0*uCi }, { "137Cs @ 25 cm, 22C, 10 uCi", 10.0*uCi }, { "137Cs, at 22C, 10 uCi", 10.0*uCi } };
  for( const pair<string,double> &text : texts )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text.first, cs137, false );
    BOOST_REQUIRE_MESSAGE( src, "'" << text.first << "' is not taken to be of Cs137" );
    BOOST_CHECK_MESSAGE( fabs( std::max( src->spec.activity, 0.0 ) - text.second ) <= 1.0E-6*text.second,
                         "'" << text.first << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.empty(), "'" << text.first << "' is said to be unread" );
  }//for( loop over texts )

  // "14C" is also a nuclide, and "64Cu" too, so it is not known what the activity after it is of, which is said, as it is for "14 C"
  for( const char * const text : { "137Cs, 14C, 10 uCi", "137Cs, 14C 10 uCi", "137Cs, 14C, 25 cm, 10 uCi", "137Cs, 14C hall, 10 uCi", "137Cs, 14C, 1,500 uCi",
                                   "137Cs @ 25 cm, 14C, 10 uCi", "137Cs, 64Cu, 10 uCi", "137Cs, 14 C, 10 uCi" } )
  {
    for( const bool is_remark : { true, false } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, is_remark );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
      BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
    }
  }//for( loop over texts )

  // After something else it is not known which it is, which is said
  for( const char * const text : { "137Cs @ 25 cm, 22C", "137Cs at 1 m, 22C", "137Cs, at 22C", "137Cs, T=22C", "137Cs, -5C", "137Cs, 22C, 1,50 uCi" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    BOOST_CHECK_MESSAGE( src->unread.size() == 1, "The activity of '" << text << "' is not said to be unread" );
  }//for( loop over texts )
}//BOOST_AUTO_TEST_CASE( source_from_title_temperature_before_nuclide )


// Neither is a distance in capital letters another nuclide
BOOST_AUTO_TEST_CASE( source_from_title_capital_distance )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const double uCi = PhysicalUnits::microCi;

  for( const char * const text : { "CS137 250 CM, 10 uCi", "CS137 250 CM, 10 UCI", "CS-137 250 CM, 10 UCI", "137CS 250 CM, 10 UCI", "CS137 240 CM, 10 UCI",
                                   "CS137 H=250 CM, 10 UCI", "HPGE 250 CM, CS137, 10 UCI",
                                   // Nor is a time
                                   "CS137 35 S, 10 UCI", "CS137 3 H, 10 UCI", "CS137 90 Y, 10 UCI", "137CS, 35 S, 10 UCI",
                                   // These are read already
                                   "Cs137 250 cm, 10 uCi", "CS137 25 CM, 10 UCI", "CS137 AT 250 CM, 10 UCI", "CS137 DIST 250 CM, 10 UCI" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, cs137, false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( fabs(src->spec.activity - 10.0*uCi) < 1.0E-6*uCi, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
  }

  // Curium is, and so are other nuclides
  for( const char * const text : { "SR 90 Y 90, 10 UCI", "SR90/90 Y, 10 UCI" } )
  {
    const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, nuclide("Sr90"), false );
    BOOST_REQUIRE( src );
    BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
  }
  for( const char * const text : { "Cs137 and 244Cm, 10 uCi", "CS137 AND 244CM, 10 UCI", "CS137 + CM244, 10 UCI" } )
  {
    for( const SandiaDecay::Nuclide * const nuc : { cs137, nuclide("Cm244") } )
    {
      const std::optional<MakeDrfCalc::TitleSource> src = MakeDrfCalc::sourceFromTitle( text, nuc, false );
      BOOST_REQUIRE( src );
      BOOST_CHECK_MESSAGE( src->spec.activity <= 0.0, "'" << text << "' gave " << src->spec.activity/uCi << " uCi" );
    }
  }
  const std::optional<MakeDrfCalc::TitleSource> curium = MakeDrfCalc::sourceFromTitle( "244 CM, 10 UCI", nuclide("Cm244"), false );
  BOOST_REQUIRE( curium );
  BOOST_CHECK_CLOSE( curium->spec.activity, 10.0*uCi, 1.0E-6 );
}//BOOST_AUTO_TEST_CASE( source_from_title_capital_distance )


// The distance in the title of a spectrum that is saved to a characterization file
BOOST_AUTO_TEST_CASE( cal_file_title_distance )
{
  const string dist25 = PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm );
  const string spaces( 40, ' ' );

  const vector<pair<string,string>> titles{
    { "Cs137 @ 10 cm H=100 cm", "Cs137 @ " + dist25 + " H=100 cm" },
    { "Cs137@1m 50cm", "Cs137 @ " + dist25 },
    { "Cs137 @ 10 cm 30 min", "Cs137 @ " + dist25 + " 30 min" },
    { "Cs137", "Cs137 @ " + dist25 },
    { "Cs137 @ the bench", "Cs137 @ the bench" },  //not a distance, so left alone
    { "Cs137 @" + spaces + "x", "Cs137 @" + spaces + "x" }  //this threw an exception, and no file was made
  };

  for( const pair<string,string> &title : titles )
  {
    MakeDrfCalc::CalFileInput input;
    input.samples.emplace_back();
    input.samples.back().spectrum = make_spectrum( title.first, 600.0f, 610.0f, 3 );
    input.samples.back().titleDistance = 25.0 * PhysicalUnits::cm;

    shared_ptr<SpecMeas> file;
    BOOST_REQUIRE_NO_THROW( file = MakeDrfCalc::assembleCalFile( input ) );
    BOOST_REQUIRE( file && (file->num_measurements() == 1) );
    BOOST_CHECK_EQUAL( file->measurements()[0]->title(), title.second );
  }
}//BOOST_AUTO_TEST_CASE( cal_file_title_distance )


BOOST_AUTO_TEST_CASE( cal_file_sources )
{
  set_data_dir();
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );

  // A source as a certificate gives it...
  MakeDrfCalc::CalFileSource cs;
  cs.spec.nuclide = cs137;
  cs.spec.activity = 370.3E3 * PhysicalUnits::bq;
  cs.spec.activityUncert = 0.012;  //"1.2 %", at k=2
  cs.spec.activityUncertIsFraction = true;
  cs.spec.coverageFactor = 2.0;
  cs.spec.referenceTime = SpecUtils::time_from_string( "2012-05-18" );
  cs.spec.referenceHasTimeOfDay = false;
  cs.spec.distance = 20.5 * PhysicalUnits::cm;
  cs.spec.distanceUncert = 1.0 * PhysicalUnits::mm;
  cs.spec.note = "CMI certificate 1035-SE-40001/12 <EG3> & \"quotes\"";
  cs.activityAtMeasurement = 287.1E3 * PhysicalUnits::bq;
  cs.peaksNotFitTo = { 32.19, 661.657 };

  // ...and one told other ways
  MakeDrfCalc::CalFileSource co;
  co.spec.nuclide = co60;
  co.spec.activity = 1.234567 * PhysicalUnits::microCi;
  co.spec.activityUncert = 2.0E3 * PhysicalUnits::bq;
  co.spec.coverageFactor = 1.0;
  co.spec.referenceTime = SpecUtils::time_from_string( "2020-08-01T12:00:00" );
  co.spec.referenceHasTimeOfDay = true;
  co.spec.ageAtReference = 0.25 * PhysicalUnits::year;
  co.spec.distance = 10.5 * PhysicalUnits::cm;
  co.spec.shieldMaterial = "Al";
  co.spec.shieldThickness = 1.5 * PhysicalUnits::mm;

  MakeDrfCalc::CalFileSource soil = cs;
  soil.spec.distance = 25.43 * PhysicalUnits::cm;  //not what it was, to the last bit, once written in meters
  soil.spec.shieldMaterial = "Dry soil (5% H2O)";
  soil.spec.shieldThickness = 2.0 * PhysicalUnits::cm;
  soil.peaksNotFitTo.clear();

  MakeDrfCalc::CalFileSource generic = cs;
  generic.spec.distance = 10.5 * PhysicalUnits::cm;
  generic.spec.shieldAtomicNumber = 26.0;
  generic.spec.shieldArealDensity = 0.75 * PhysicalUnits::gram / PhysicalUnits::cm2;
  generic.peaksNotFitTo.clear();

  MakeDrfCalc::CalFileInput input;
  input.airAttenuation = false;

  MakeDrfCalc::CalFileSample far;
  far.spectrum = make_spectrum( "Cs137 far", 600.0f, 610.0f, 1 );
  far.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 ), false );
  far.sources = { cs };
  far.background = 2;
  input.samples.push_back( far );

  MakeDrfCalc::CalFileSample near;
  near.spectrum = make_spectrum( "Cs137 and Co60 near", 300.0f, 305.0f, 2 );
  near.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 9.0E4, 300.0 ), true );
  near.peaks.emplace_back( make_peak( co60, 1332.5, 1.6, 1.8E4, 140.0 ), true );
  MakeDrfCalc::CalFileSource cs_near = cs;
  cs_near.spec.distance = 10.5 * PhysicalUnits::cm;
  cs_near.peaksNotFitTo.clear();
  near.sources = { cs_near, co };
  input.samples.push_back( near );

  MakeDrfCalc::CalFileSample back;
  back.spectrum = make_spectrum( "Background", 3600.0f, 3600.0f, 3 );
  back.isBackground = true;
  back.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 400.0, 40.0 ), true );
  input.samples.push_back( back );

  MakeDrfCalc::CalFileSample shielded;
  shielded.spectrum = make_spectrum( "Cs137 shielded", 300.0f, 305.0f, 4 );
  shielded.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 7.0E4, 300.0 ), true );
  shielded.sources = { generic };
  input.samples.push_back( shielded );

  MakeDrfCalc::CalFileSample in_soil;
  in_soil.spectrum = make_spectrum( "Cs137 in soil", 300.0f, 305.0f, 5 );
  in_soil.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 3.0E4, 300.0 ), false );
  in_soil.sources = { soil };
  in_soil.inFit = false;
  input.samples.push_back( in_soil );

  const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( input );
  BOOST_REQUIRE( file );

  // The Cs137 source is one item where it was described the same: far and near; each of the
  //  shielded ones is another
  BOOST_CHECK_EQUAL( file->radItems().size(), 4u );
  BOOST_CHECK_EQUAL( file->radItemStates( 1 ).size(), 1u );
  BOOST_CHECK_EQUAL( file->radItemStates( 2 ).size(), 2u );
  BOOST_CHECK_EQUAL( file->radItemStates( 3 ).size(), 0u );
  BOOST_CHECK_EQUAL( file->radItemStates( 4 ).size(), 1u );
  BOOST_CHECK_EQUAL( file->radItemStates( 5 ).size(), 1u );
  BOOST_CHECK_EQUAL( file->radItemStates( 1 ).at(0).itemId, file->radItemStates( 2 ).at(0).itemId );
  BOOST_CHECK_NE( file->radItemStates( 1 ).at(0).itemId, file->radItemStates( 4 ).at(0).itemId );

  std::stringstream strm;
  BOOST_REQUIRE( file->write_2012_N42( strm ) );
  const string n42 = strm.str();

  // In the standard's own elements, and units
  BOOST_CHECK( n42.find( "<RadItemQuantityValue>370300</RadItemQuantityValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<RadItemQuantityUncertaintyValue>2221.8</RadItemQuantityUncertaintyValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<RadItemQuantityUnits>Bq</RadItemQuantityUnits>" ) != string::npos );
  BOOST_CHECK( n42.find( "<DistanceValue units=\"m\">0.205</DistanceValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "radItemInformationReference=\"Source1_Cs137\"" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicValue>2012-05-18</CharacteristicValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicValue>2020-08-01T12:00:00</CharacteristicValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicValueDataClassCode>dateTime</CharacteristicValueDataClassCode>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicValue>32.19,661.657</CharacteristicValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<RadItemDescription>Co60 calibration source</RadItemDescription>" ) != string::npos );

  // A source's note is free text, so is the item's description rather than a characteristic,
  //  whose value the standard restricts
  BOOST_CHECK( n42.find( "<RadItemDescription>CMI certificate 1035-SE-40001/12 &lt;EG3&gt; &amp; &quot;quotes&quot;</RadItemDescription>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicName>Note</CharacteristicName>" ) == string::npos );

  // The items come after the detectors, and before the spectra, as the standard has them
  const size_t item_pos = n42.find( "<RadItemInformation " );
  BOOST_REQUIRE( item_pos != string::npos );
  BOOST_CHECK_LT( n42.rfind( "<RadDetectorInformation", item_pos ), item_pos );
  BOOST_CHECK_GT( n42.find( "<RadMeasurement " ), item_pos );
  BOOST_CHECK_GT( n42.find( "<EnergyCalibration" ), item_pos );

  // A value the standard would not take as it is has no-break spaces for its spaces
  BOOST_CHECK( n42.find( "<CharacteristicValue>Dry\xC2\xA0soil\xC2\xA0(5%\xC2\xA0H2O)</CharacteristicValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicValue>Al</CharacteristicValue>" ) != string::npos );
  BOOST_CHECK( n42.find( "<CharacteristicName>SpectrumInEfficiencyFit</CharacteristicName>" ) != string::npos );

  // No efficiency tables for a file with no detector response made from its own points
  BOOST_CHECK( n42.find( "EfficiencyCalibration" ) == string::npos );

  SpecMeas reread;
  BOOST_REQUIRE( reread.load_from_N42( strm ) );
  BOOST_CHECK( reread.radItems() == file->radItems() );
  BOOST_REQUIRE_EQUAL( reread.radItemStates().size(), file->radItemStates().size() );
  for( const pair<const int,vector<SpecMeas::RadItemState>> &sample_states : file->radItemStates() )
  {
    const vector<SpecMeas::RadItemState> &read_states = reread.radItemStates( sample_states.first );
    BOOST_REQUIRE_EQUAL( read_states.size(), sample_states.second.size() );
    for( size_t i = 0; i < read_states.size(); ++i )
    {
      SpecMeas::RadItemState read_state = read_states[i];
      BOOST_CHECK_CLOSE( read_state.distance, sample_states.second[i].distance, 1.0E-12 );
      read_state.distance = sample_states.second[i].distance;
      BOOST_CHECK( read_state == sample_states.second[i] );
    }
  }//for( loop over the samples with states )

  const MakeDrfCalc::CalFileContents contents = MakeDrfCalc::parseCalFile( reread );
  BOOST_CHECK( contents.sourcesFromItems );
  BOOST_CHECK_MESSAGE( contents.warnings.empty(), (contents.warnings.empty() ? string() : contents.warnings.front()) );
  BOOST_REQUIRE( contents.airAttenuation.has_value() );
  BOOST_CHECK( !(*contents.airAttenuation) );
  BOOST_REQUIRE_EQUAL( contents.samples.size(), 5u );
  BOOST_CHECK( contents.samples[0].inFit && contents.samples[1].inFit && contents.samples[3].inFit );
  BOOST_CHECK( !contents.samples[4].inFit );

  BOOST_CHECK( !contents.samples[0].isBackground );
  BOOST_CHECK( contents.samples[2].isBackground );
  BOOST_CHECK_EQUAL( contents.samples[0].background, 2 );
  BOOST_CHECK_EQUAL( contents.samples[1].background, -1 );
  BOOST_CHECK_EQUAL( contents.samples[1].peaks.size(), 2u );
  BOOST_CHECK( contents.samples[2].sources.empty() );

  const auto check_source = []( const MakeDrfCalc::CalFileSource &read, const MakeDrfCalc::CalFileSource &given ){
    BOOST_CHECK( read.spec.nuclide == given.spec.nuclide );
    BOOST_CHECK_EQUAL( read.spec.activity, given.spec.activity );
    BOOST_CHECK_CLOSE( read.spec.activityUncert + 1.0, given.spec.activityUncert + 1.0, 1.0E-12 );
    BOOST_CHECK_EQUAL( read.spec.activityUncertIsFraction, given.spec.activityUncertIsFraction );
    BOOST_CHECK_EQUAL( read.spec.coverageFactor, given.spec.coverageFactor );
    BOOST_CHECK( read.spec.referenceTime == given.spec.referenceTime );
    BOOST_CHECK_EQUAL( read.spec.referenceHasTimeOfDay, given.spec.referenceHasTimeOfDay );
    BOOST_CHECK_EQUAL( read.spec.ageAtReference, given.spec.ageAtReference );
    BOOST_CHECK_CLOSE( read.spec.distance, given.spec.distance, 1.0E-12 );
    BOOST_CHECK_CLOSE( read.spec.distanceUncert + 1.0, given.spec.distanceUncert + 1.0, 1.0E-12 );
    BOOST_CHECK_EQUAL( read.spec.shieldMaterial, given.spec.shieldMaterial );
    BOOST_CHECK_CLOSE( read.spec.shieldThickness + 1.0, given.spec.shieldThickness + 1.0, 1.0E-12 );
    BOOST_CHECK_EQUAL( read.spec.shieldAtomicNumber, given.spec.shieldAtomicNumber );
    BOOST_CHECK_CLOSE( read.spec.shieldArealDensity + 1.0, given.spec.shieldArealDensity + 1.0, 1.0E-12 );
    BOOST_CHECK_EQUAL( read.spec.note, given.spec.note );
    BOOST_CHECK_CLOSE( read.spec.fracActivityUncert() + 1.0, given.spec.fracActivityUncert() + 1.0, 1.0E-10 );
    BOOST_REQUIRE_EQUAL( read.peaksNotFitTo.size(), given.peaksNotFitTo.size() );
    for( size_t i = 0; i < given.peaksNotFitTo.size(); ++i )
      BOOST_CHECK_CLOSE( read.peaksNotFitTo[i], given.peaksNotFitTo[i], 1.0E-5 );
  };//check_source lambda

  BOOST_REQUIRE_EQUAL( contents.samples[0].sources.size(), 1u );
  check_source( contents.samples[0].sources[0], cs );
  BOOST_REQUIRE_EQUAL( contents.samples[1].sources.size(), 2u );
  check_source( contents.samples[1].sources[0], cs_near );
  check_source( contents.samples[1].sources[1], co );
  BOOST_REQUIRE_EQUAL( contents.samples[3].sources.size(), 1u );
  check_source( contents.samples[3].sources[0], generic );
  BOOST_REQUIRE_EQUAL( contents.samples[4].sources.size(), 1u );
  check_source( contents.samples[4].sources[0], soil );

  // What Make Detector Response asks for: the sources of a set of samples
  BOOST_CHECK_EQUAL( MakeDrfCalc::calFileSources( reread, {1, 2} ).size(), 3u );
  BOOST_CHECK( MakeDrfCalc::calFileSources( reread, {3} ).empty() );

  // Written again, the file says the same of its sources: nothing is added to or changed
  std::stringstream again;
  BOOST_REQUIRE( reread.write_2012_N42( again ) );
  const auto item_text = []( const string &xml ) -> string {
    string answer;
    for( const char * const name : { "RadItemInformation", "RadItemState" } )
    {
      size_t pos = 0;
      const string open = string("<") + name, close = string("</") + name + ">";
      while( (pos = xml.find( open, pos )) != string::npos )
      {
        const size_t end_pos = xml.find( close, pos );
        if( end_pos == string::npos )
          break;
        answer += xml.substr( pos, end_pos + close.size() - pos ) + "\n";
        pos = end_pos;
      }
    }
    return answer;
  };//item_text lambda
  BOOST_CHECK( !item_text( n42 ).empty() );
  BOOST_CHECK_EQUAL( item_text( again.str() ), item_text( n42 ) );

  // A copy of the file has them too
  SpecMeas copy;
  copy.uniqueCopyContents( reread );
  BOOST_CHECK( copy.radItems() == reread.radItems() );
  BOOST_CHECK( copy.radItemStates() == reread.radItemStates() );

  // The states follow their samples when those are renumbered...
  const string far_item = reread.radItemStates( 1 ).at(0).itemId;
  const string soil_item = reread.radItemStates( 5 ).at(0).itemId;
  copy.change_sample_numbers( { {1, 11}, {5, 1} } );
  BOOST_CHECK_EQUAL( copy.radItemStates( 11 ).size(), 1u );
  BOOST_CHECK_EQUAL( copy.radItemStates( 11 ).at(0).itemId, far_item );
  BOOST_REQUIRE_EQUAL( copy.radItemStates( 1 ).size(), 1u );
  BOOST_CHECK_EQUAL( copy.radItemStates( 1 ).at(0).itemId, soil_item );
  BOOST_CHECK( copy.radItemStates( 5 ).empty() );
  BOOST_CHECK_EQUAL( copy.radItemStates( 2 ).size(), 2u );

  // ...as does the background a spectrum is of, which is known by its sample number
  BOOST_CHECK_EQUAL( file->radItemStates( 1 ).at(0).backgroundSample, 3 );
  BOOST_CHECK_EQUAL( reread.radItemStates( 1 ).at(0).backgroundSample, 3 );
  BOOST_CHECK( !reread.radItemStates( 1 ).at(0).characteristic( "BackgroundSampleNumber" ) );
  BOOST_CHECK_EQUAL( reread.radItemStates( 2 ).at(0).backgroundSample, -1 );
  BOOST_CHECK_EQUAL( copy.radItemStates( 11 ).at(0).backgroundSample, 3 );
  copy.change_sample_numbers( { {3, 7}, {2, 3} } );
  BOOST_CHECK_EQUAL( copy.radItemStates( 11 ).at(0).backgroundSample, 7 );
  {
    const MakeDrfCalc::CalFileContents renumbered = MakeDrfCalc::parseCalFile( copy );
    BOOST_CHECK_MESSAGE( renumbered.warnings.empty(), (renumbered.warnings.empty() ? string() : renumbered.warnings.front()) );
    bool found = false;
    for( const MakeDrfCalc::CalFileContents::Sample &sample : renumbered.samples )
    {
      if( sample.sampleNumber != 11 )
        continue;
      found = true;
      BOOST_REQUIRE( (sample.background >= 0) && (static_cast<size_t>(sample.background) < renumbered.samples.size()) );
      BOOST_CHECK_EQUAL( renumbered.samples[sample.background].sampleNumber, 7 );
      BOOST_CHECK( renumbered.samples[sample.background].isBackground );
    }
    BOOST_CHECK( found );
  }

  // ...and go with a sample that is removed, as does an item then in no sample
  SpecMeas pruned;
  pruned.uniqueCopyContents( reread );
  vector<shared_ptr<const SpecUtils::Measurement>> to_remove;
  for( const shared_ptr<const SpecUtils::Measurement> &m : pruned.measurements() )
  {
    if( m->sample_number() >= 4 )
      to_remove.push_back( m );
  }
  BOOST_REQUIRE_EQUAL( to_remove.size(), 2u );
  pruned.remove_measurements( to_remove );
  pruned.cleanup_orphaned_info();
  BOOST_CHECK( pruned.radItemStates( 4 ).empty() && pruned.radItemStates( 5 ).empty() );
  BOOST_CHECK_EQUAL( pruned.radItemStates( 1 ).size(), 1u );
  BOOST_CHECK_EQUAL( pruned.radItems().size(), 2u );  //the Cs137 and Co60 sources of samples 1 and 2
  BOOST_CHECK( !pruned.radItem( soil_item ) );

  // A background that is removed is no longer one of the spectrum it was of
  BOOST_CHECK_EQUAL( pruned.radItemStates( 1 ).at(0).backgroundSample, 3 );
  to_remove.clear();
  for( const shared_ptr<const SpecUtils::Measurement> &m : pruned.measurements() )
  {
    if( m->sample_number() == 3 )
      to_remove.push_back( m );
  }
  BOOST_REQUIRE_EQUAL( to_remove.size(), 1u );
  pruned.remove_measurements( to_remove );
  pruned.cleanup_orphaned_info();
  BOOST_REQUIRE_EQUAL( pruned.radItemStates( 1 ).size(), 1u );
  BOOST_CHECK_EQUAL( pruned.radItemStates( 1 ).at(0).backgroundSample, -1 );

  // A sample whose detectors are written as measurements of their own (their times differ) has
  //  its states once, however many times the file is written and read
  {
    const shared_ptr<SpecMeas> two_det = make_shared<SpecMeas>();
    const shared_ptr<SpecUtils::Measurement> det_a = make_spectrum( "Cs137", 600.0f, 610.0f, 1, "Aa1" );
    const shared_ptr<SpecUtils::Measurement> det_b = make_spectrum( "Cs137", 580.0f, 640.0f, 1, "Ba1" );
    two_det->add_measurement( det_a, false );
    two_det->add_measurement( det_b, false );
    two_det->cleanup_after_load( 0x0 );
    BOOST_REQUIRE_EQUAL( two_det->sample_numbers().size(), 1u );

    SpecMeas::RadItemInfo item;
    item.id = "Source1_Cs137";
    item.quantity = 370300.0;
    item.quantityUnits = "Bq";
    SpecMeas::RadItemState state;
    state.itemId = item.id;
    state.distance = 25.0 * PhysicalUnits::cm;
    two_det->setRadItems( { item }, { { *begin(two_det->sample_numbers()), { state } } } );

    string text;
    shared_ptr<SpecMeas> current = two_det;
    for( int pass = 0; pass < 3; ++pass )
    {
      std::stringstream out;
      BOOST_REQUIRE( current->write_2012_N42( out ) );
      text = out.str();
      const shared_ptr<SpecMeas> next = make_shared<SpecMeas>();
      BOOST_REQUIRE( next->load_from_N42( out ) );
      BOOST_REQUIRE_EQUAL( next->radItemStates().size(), 1u );
      BOOST_CHECK_EQUAL( begin(next->radItemStates())->second.size(), 1u );
      current = next;
    }
    size_t num_states = 0;
    for( size_t pos = text.find( "<RadItemState" ); pos != string::npos; pos = text.find( "<RadItemState", pos + 1 ) )
      ++num_states;
    BOOST_CHECK_EQUAL( num_states, 1u );
  }

  // A fixed-geometry characterization has no distances, and no air to correct for
  MakeDrfCalc::CalFileInput fixed = input;
  fixed.fixedGeometry = true;
  const shared_ptr<SpecMeas> fixed_file = MakeDrfCalc::assembleCalFile( fixed );
  BOOST_REQUIRE( fixed_file );
  for( const pair<const int,vector<SpecMeas::RadItemState>> &states : fixed_file->radItemStates() )
  {
    for( const SpecMeas::RadItemState &state : states.second )
      BOOST_CHECK_LT( state.distance, 0.0 );
  }
  BOOST_CHECK( !MakeDrfCalc::parseCalFile( *fixed_file ).airAttenuation.has_value() );


  // A file of before sources were recorded as items: its remarks, and the distance of its title
  MakeDrfCalc::CalFileInput old_input;
  MakeDrfCalc::CalFileSample old_sample;
  old_sample.spectrum = make_spectrum( "Cs137", 600.0f, 610.0f, 1 );
  old_sample.peaks.emplace_back( make_peak( cs137, 661.66, 1.2, 5.0E4, 250.0 ), true );
  old_sample.sourceRemarks = { "Source: 137Cs,10.0 uCi{26,0.5} Age=2.5 y", "Source: gibberish" };
  old_sample.titleDistance = 25.0 * PhysicalUnits::cm;
  old_input.samples.push_back( old_sample );
  const shared_ptr<SpecMeas> old_file = MakeDrfCalc::assembleCalFile( old_input );
  BOOST_REQUIRE( old_file );
  BOOST_CHECK( old_file->radItems().empty() );

  std::stringstream old_strm;
  BOOST_REQUIRE( old_file->write_2012_N42( old_strm ) );
  BOOST_CHECK( old_strm.str().find( "RadItemInformation" ) == string::npos );
  BOOST_CHECK( old_strm.str().find( "EfficiencyCalibration" ) == string::npos );
  SpecMeas old_reread;
  BOOST_REQUIRE( old_reread.load_from_N42( old_strm ) );

  const MakeDrfCalc::CalFileContents old_contents = MakeDrfCalc::parseCalFile( old_reread );
  BOOST_CHECK( !old_contents.sourcesFromItems );
  BOOST_CHECK( !old_contents.airAttenuation.has_value() );
  BOOST_CHECK_EQUAL( old_contents.warnings.size(), 1u );  //the remark that is not a source
  BOOST_REQUIRE_EQUAL( old_contents.samples.size(), 1u );
  BOOST_REQUIRE_EQUAL( old_contents.samples[0].sources.size(), 1u );
  const MakeDrfCalc::SourceSpec &old_spec = old_contents.samples[0].sources[0].spec;
  BOOST_CHECK( old_spec.nuclide == cs137 );
  BOOST_CHECK_CLOSE( old_spec.activity, 10.0*PhysicalUnits::microCi, 1.0E-6 );
  BOOST_CHECK_CLOSE( old_spec.distance, 25.0*PhysicalUnits::cm, 1.0E-6 );
  BOOST_CHECK_CLOSE( old_spec.shieldAtomicNumber, 26.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( old_spec.ageAtReference, 2.5*PhysicalUnits::year, 1.0E-6 );
  BOOST_CHECK( !old_spec.referenceTime );
}//BOOST_AUTO_TEST_CASE( cal_file_sources )


BOOST_AUTO_TEST_CASE( csv_summary )
{
  set_data_dir();

  const double diameter = 6.0 * PhysicalUnits::cm;
  const double distance = 25.0 * PhysicalUnits::cm;
  const vector<float> truth{ -1.6f, -0.9f, -0.1f };

  vector<MeasuredEffPoint> measured;
  vector<MakeDrfCalc::EffDataPoint> data;
  for( const double energy : { 59.5, 121.8, 344.3, 661.7, 1173.2, 1332.5 } )
    add_point( energy, truth, diameter, distance, "Cs137#0", measured, data );

  MeasuredSourceInfo source;
  source.sourceKey = "Cs137#0";
  source.nuclide = "Cs137";
  source.activity = 370.3E3 * PhysicalUnits::bq;
  source.fracActivityUncert = 0.006f;
  source.age = 11.0 * PhysicalUnits::year;
  source.distance = static_cast<float>( distance );
  source.distanceUncert = static_cast<float>( 1.0*PhysicalUnits::mm );
  source.shieldMaterial = "Fe (iron)";
  source.assayInfo = "Assay 2012-05-18: 370.3 kBq; spectrum 2023-06-14";

  MakeDrfCalc::CsvSummaryInput input;
  input.name = "Test DRF";
  input.description = "Line one\nline two";
  input.dataPoints = data;
  BOOST_REQUIRE_NO_THROW( input.measured.setPoints( measured ) );
  input.measured.setSources( { source } );
  input.diameter = diameter;

  MakeDrfCalc::GeometryChoice geom;
  geom.diameter = diameter;
  const vector<MakeDrfFit::EffFitPoint> fit_points = MakeDrfCalc::intrinsicFitPoints( input.measured, geom, true );
  BOOST_REQUIRE_EQUAL( fit_points.size(), measured.size() );
  BOOST_REQUIRE_NO_THROW( input.fit.eff = MakeDrfFit::performEfficiencyFit( fit_points, 3 ) );
  BOOST_REQUIRE_EQUAL( input.fit.eff.coefs.size(), 3u );
  input.fit.effInMeV = true;
  input.fit.lowerEnergy = 59.5f;
  input.fit.upperEnergy = 1332.5f;
  input.fit.fwhm.coefs = { 1.0f, 0.25f, 0.5f };
  input.fit.fwhm.uncerts = { 0.1f, 0.01f, 0.02f };
  input.fit.fwhm.chi2 = 4.5;
  input.fit.fwhmForm = DetectorPeakResponse::kGadrasResolutionFcn;

  input.drf = MakeDrfCalc::assembleDrf( "Test DRF", "", input.measured, geom, input.fit, nullptr );
  BOOST_REQUIRE( input.drf );

  input.now = std::chrono::time_point_cast<std::chrono::system_clock::duration>(
                                   SpecUtils::time_from_string( "2026-11-17T12:30:00" ) );

  std::ostringstream strm;
  BOOST_REQUIRE_NO_THROW( MakeDrfCalc::writeCsvSummary( strm, input ) );
  const string csv = strm.str();

  // CRLF line endings throughout, and the time it says it was written - UTC with no offset
  BOOST_CHECK_GT( std::count( begin(csv), end(csv), '\n' ), 100 );
  BOOST_CHECK_EQUAL( std::count( begin(csv), end(csv), '\n' ), std::count( begin(csv), end(csv), '\r' ) );
  BOOST_CHECK( SpecUtils::starts_with( csv, "# Detector Response Function generated by InterSpec 20261117T123000 UTC\r\n" ) );

  // Line endings in the description are taken out
  BOOST_CHECK( has_line( csv, "# Name,Test DRF" ) );
  BOOST_CHECK( has_line( csv, "# Description,Line one line two" ) );

  BOOST_CHECK( csv.find( "where x is energy in MeV" ) != string::npos );
  BOOST_CHECK( csv.find( "\r\nTest DRF Intrinsic," ) != string::npos );
  BOOST_CHECK( csv.find( "\r\nTest DRF Absolute," ) != string::npos );
  BOOST_CHECK( csv.find( ",FarField\r\n" ) != string::npos );
  BOOST_CHECK( has_line( csv, "Detector diameter = 6 cm." ) );
  BOOST_CHECK( csv.find( "Detector setback" ) == string::npos );
  BOOST_CHECK( has_line( csv, "Valid energy range: 59.5 keV to 1332.5 keV." ) );
  BOOST_CHECK( csv.find( "GadrasEqn" ) != string::npos );
  BOOST_CHECK( csv.find( "# Coefficient covariance matrix (row-major, c0..c2)" ) != string::npos );
  BOOST_CHECK( csv.find( "# Cov row 2," ) != string::npos );
  // The FWHM degrees of freedom are of the points given: six, less three coefficients
  BOOST_CHECK( csv.find( "# Chi2 / DOF = 4.5 / 3 = 1.5" ) != string::npos );

  // A row per peak, with its provenance, and the sources table
  BOOST_CHECK( csv.find( ",Cs137  a source," ) != string::npos );  //commas taken out of the description
  BOOST_CHECK( csv.find( ",Cs137#0," ) != string::npos );
  BOOST_CHECK( csv.find( ",\"cal, file.n42\",\"1-3,5\",1,1,1\r\n" ) != string::npos );  //not summing corrected
  BOOST_CHECK( csv.find( "# Sources used to create DRF" ) != string::npos );
  BOOST_CHECK( csv.find( "Cs137#0,Cs137,370300," ) != string::npos );
  BOOST_CHECK( csv.find( ",Fe (iron),Assay 2012-05-18: 370.3 kBq; spectrum 2023-06-14\r\n" ) != string::npos );

  // The efficiency and FWHM table, every 25 keV to 3 MeV
  BOOST_CHECK( csv.find( "\r\n25," ) != string::npos );
  BOOST_CHECK( csv.find( "\r\n3000," ) != string::npos );

  // Reading the file back as a DRF gives the fit
  {
    std::istringstream instrm( csv );
    const shared_ptr<DetectorPeakResponse> reread = DetectorPeakResponse::parseInterSpecRelEffCsv( instrm );
    BOOST_REQUIRE( reread );
    BOOST_REQUIRE( reread->isValid() );
    BOOST_CHECK_CLOSE( reread->detectorDiameter(), static_cast<float>(diameter), 1.0E-3 );
    for( const float energy : { 100.0f, 661.7f, 1332.5f } )
      BOOST_CHECK_CLOSE( reread->farFieldIntrinsicEfficiency( energy ), input.drf->farFieldIntrinsicEfficiency( energy ), 1.0E-3 );
    BOOST_CHECK_CLOSE( reread->lowerEnergy(), 59.5, 1.0E-3 );
    BOOST_CHECK_CLOSE( reread->upperEnergy(), 1332.5, 1.0E-3 );

    // It is not a table with a detector on each row, although the rows of coefficients look like that
    instrm.clear();
    instrm.seekg( 0 );
    vector<string> credits;
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( instrm, credits, drfs );
    BOOST_CHECK( drfs.empty() );

    // Also not when a spreadsheet program has saved it again, which pads all rows to the width of the widest one
    vector<string> lines;
    SpecUtils::split_no_delim_compress( lines, csv, "\n" );
    string padded;
    for( string line : lines )
    {
      SpecUtils::trim( line );
      const size_t ncells = 1 + std::count( begin(line), end(line), ',' );
      padded += line + string( (ncells < 24) ? (24 - ncells) : size_t(0), ',' ) + "\r\n";
    }
    std::istringstream padded_strm( padded );
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( padded_strm, credits, drfs );
    BOOST_CHECK( drfs.empty() );

    padded_strm.clear();
    padded_strm.seekg( 0 );
    const shared_ptr<DetectorPeakResponse> padded_drf = DetectorPeakResponse::parseInterSpecRelEffCsv( padded_strm );
    BOOST_REQUIRE( padded_drf );
    BOOST_CHECK_CLOSE( padded_drf->farFieldIntrinsicEfficiency( 661.7f ), input.drf->farFieldIntrinsicEfficiency( 661.7f ), 1.0E-3 );
    BOOST_CHECK_EQUAL( padded_drf->resolutionFcnCoefficients().size(), 3u );
    BOOST_CHECK_CLOSE( padded_drf->upperEnergy(), 1332.5, 1.0E-3 );
  }

  // Rounding the covariance of an equation in keV would change the uncertainty of the efficiency a lot
  {
    MakeDrfCalc::CsvSummaryInput in_keV = input;
    const vector<MakeDrfFit::EffFitPoint> keV_points = MakeDrfCalc::intrinsicFitPoints( input.measured, geom, false );
    BOOST_REQUIRE_NO_THROW( in_keV.fit.eff = MakeDrfFit::performEfficiencyFit( keV_points, 5, 1000.0 ) );
    in_keV.fit.effInMeV = false;
    in_keV.drf = MakeDrfCalc::assembleDrf( "Test DRF", "", input.measured, geom, in_keV.fit, nullptr );
    std::ostringstream keV_strm;
    MakeDrfCalc::writeCsvSummary( keV_strm, in_keV );

    std::istringstream instrm( keV_strm.str() );
    const shared_ptr<DetectorPeakResponse> reread = DetectorPeakResponse::parseInterSpecRelEffCsv( instrm );
    BOOST_REQUIRE( reread && in_keV.drf );
    const vector<double> energies{ 60.0, 122.0, 344.0, 661.7, 1332.5 };
    const vector<double> expected = in_keV.drf->efficiencyCurve()->fracUncertainties( energies );
    const vector<double> uncerts = reread->efficiencyCurve()->fracUncertainties( energies );
    BOOST_REQUIRE_EQUAL( expected.size(), energies.size() );
    BOOST_REQUIRE_EQUAL( uncerts.size(), energies.size() );
    for( size_t i = 0; i < energies.size(); ++i )
    {
      BOOST_CHECK_GT( expected[i], 0.0 );
      BOOST_CHECK_CLOSE( uncerts[i], expected[i], 0.1 );
    }
  }

  // The name and description fields are quoted where a CSV needs it
  {
    MakeDrfCalc::CsvSummaryInput quoted = input;
    quoted.name = "Test, \"DRF\"";
    quoted.description = "With, a comma";
    std::ostringstream quoted_strm;
    MakeDrfCalc::writeCsvSummary( quoted_strm, quoted );
    BOOST_CHECK( has_line( quoted_strm.str(), "# Name,\"Test, \"\"DRF\"\"\"" ) );
    BOOST_CHECK( has_line( quoted_strm.str(), "# Description,\"With, a comma\"" ) );
  }

  // ...so the file can be read back, whatever the name is
  for( const string name : { "HPGe 40%, shielded", "2\" NaI", "3\"x3\" NaI", "Test, \"DRF\"", "a\tb", "\"", "plain" } )
  {
    MakeDrfCalc::CsvSummaryInput named = input;
    named.name = name;
    std::ostringstream named_strm;
    MakeDrfCalc::writeCsvSummary( named_strm, named );
    const string named_csv = named_strm.str();

    // Previous versions did not quote the name on the rows with the coefficients
    string prev_csv = named_csv;
    for( const string row : { " Intrinsic", " Absolute" } )
    {
      const size_t pos = prev_csv.find( row + "\"," );
      if( pos == string::npos )
        continue;
      const size_t start = prev_csv.rfind( '\n', pos ) + 1;
      prev_csv.replace( start, pos + row.size() + 1 - start, name + row );
    }
    BOOST_CHECK( prev_csv.find( "\r\n" + name + " Intrinsic," ) != string::npos );

    for( const string &text : { named_csv, prev_csv } )
    {
      std::istringstream instrm( text );
      const shared_ptr<DetectorPeakResponse> reread = DetectorPeakResponse::parseInterSpecRelEffCsv( instrm );
      BOOST_REQUIRE_MESSAGE( reread && reread->isValid(), "The file for '" << name << "' was not read" );
      BOOST_CHECK_EQUAL( reread->name(), name );
      BOOST_CHECK_CLOSE( reread->farFieldIntrinsicEfficiency( 661.7f ), input.drf->farFieldIntrinsicEfficiency( 661.7f ), 1.0E-3 );

      instrm.clear();
      instrm.seekg( 0 );
      vector<string> credits;
      vector<shared_ptr<DetectorPeakResponse>> drfs;
      DetectorPeakResponse::parseMultipleRelEffDrfCsv( instrm, credits, drfs );
      BOOST_CHECK( drfs.empty() );
    }
  }//for( loop over names )

  // A user's time zone offset is applied, and then the time is not called UTC
  {
    MakeDrfCalc::CsvSummaryInput offset = input;
    offset.tzOffset = std::chrono::minutes( -420 );
    std::ostringstream offset_strm;
    MakeDrfCalc::writeCsvSummary( offset_strm, offset );
    BOOST_CHECK( SpecUtils::starts_with( offset_strm.str(), "# Detector Response Function generated by InterSpec 20261117T053000\r\n" ) );
    // ...and nothing else differs
    BOOST_CHECK_EQUAL( offset_strm.str().substr( offset_strm.str().find( "\r\n" ) ), csv.substr( csv.find( "\r\n" ) ) );
  }

  // An efficiency multiple is folded into the constant term, and said
  {
    MakeDrfCalc::CsvSummaryInput multiple = input;
    multiple.efficiencyMultiple = 2.0;
    std::ostringstream multiple_strm;
    MakeDrfCalc::writeCsvSummary( multiple_strm, multiple );
    const string mcsv = multiple_strm.str();
    BOOST_CHECK( mcsv.find( "# Efficiency scalar multiple 2 " ) != string::npos );
    std::istringstream instrm( mcsv );
    const shared_ptr<DetectorPeakResponse> reread = DetectorPeakResponse::parseInterSpecRelEffCsv( instrm );
    BOOST_REQUIRE( reread && reread->isValid() );
    BOOST_CHECK_CLOSE( reread->farFieldIntrinsicEfficiency( 661.7f ), 2.0f*input.drf->farFieldIntrinsicEfficiency( 661.7f ), 1.0E-3 );
  }

  // The relative efficiency is the DRF's, by IEEE 325: here of a flat disk, which is said
  BOOST_REQUIRE_GT( input.drf->relativeEfficiencyIeee325(), 0.0 );
  const string rel_eff = SpecUtils::printCompact( input.drf->relativeEfficiencyIeee325(), 4 ) + "%";
  BOOST_CHECK( csv.find( "\r\nTest DRF Intrinsic," + rel_eff + ",," ) != string::npos );
  BOOST_CHECK( csv.find( "\r\nTest DRF Absolute," + rel_eff + ",," ) != string::npos );
  BOOST_CHECK( csv.find( "(estimated with the flat-disk model" ) != string::npos );
  BOOST_CHECK( csv.find( "# Detector geometry (CeeLo XML)" ) == string::npos );

  // The absolute equation is the intrinsic one with the solid angle at 25 cm in its constant term
  {
    const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( diameter, 25.0*PhysicalUnits::cm );
    const auto first_coef = [&csv]( const string &row_start ) -> double {
      const size_t row = csv.find( "\r\n" + row_start );
      BOOST_REQUIRE( row != string::npos );
      vector<string> fields;
      SpecUtils::split_no_delim_compress( fields, csv.substr( row + 2, csv.find( "\r\n", row + 2 ) - row - 2 ), "," );
      BOOST_REQUIRE_GT( fields.size(), 4u );
      return std::stod( fields[3] );
    };
    BOOST_CHECK_CLOSE( first_coef( "Test DRF Absolute," ) - first_coef( "Test DRF Intrinsic," ), std::log( solid_angle ), 1.0E-3 );
  }

  // With no DRF given, the relative efficiency is left blank; the rest is as it was
  {
    MakeDrfCalc::CsvSummaryInput no_drf = input;
    no_drf.drf.reset();
    std::ostringstream no_drf_strm;
    MakeDrfCalc::writeCsvSummary( no_drf_strm, no_drf );
    BOOST_CHECK( no_drf_strm.str().find( "\r\nTest DRF Intrinsic,,," ) != string::npos );
    BOOST_CHECK( no_drf_strm.str().find( "(estimated with the flat-disk model" ) == string::npos );
  }

  // The setback and the full geometry are given when there are any
  {
    MakeDrfCalc::CsvSummaryInput setback = input;
    setback.setback = 0.5 * PhysicalUnits::cm;

    BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
    DetectorGeometryState state;
    state.shape = 0;
    const vector<string> &crystals = CeeLoUtils::crystalMaterialNames();
    state.crystalMaterial = static_cast<int>( std::find( begin(crystals), end(crystals), "HPGe" ) - begin(crystals) );
    state.dim1 = "6 cm";
    state.dim2 = "5 cm";
    setback.geometry = make_shared<const ceelo::GeometryDescriptor>( DetectorGeometryCalc::toDescriptor( state ) );

    std::ostringstream setback_strm;
    MakeDrfCalc::writeCsvSummary( setback_strm, setback );
    const string with_geom = setback_strm.str();
    BOOST_CHECK( has_line( with_geom, "Detector setback = 0.5 cm." ) );

    // The geometry is on one line, however its XML is laid out
    const size_t geom_pos = with_geom.find( "# Detector geometry (CeeLo XML): <" );
    BOOST_REQUIRE( geom_pos != string::npos );
    const string geom_line = with_geom.substr( geom_pos, with_geom.find( "\r\n", geom_pos ) - geom_pos );
    BOOST_CHECK( geom_line.find( "CeeLoGeometry" ) != string::npos );
    BOOST_CHECK( geom_line.find( '\n' ) == string::npos );
    BOOST_CHECK_GT( geom_line.size(), 200u );
  }

  // No diameter: for a far-field DRF that is all there is to say
  {
    MakeDrfCalc::CsvSummaryInput bad = input;
    bad.diameter = 0.0;
    bad.diameterError = "not a distance";
    std::ostringstream bad_strm;
    MakeDrfCalc::writeCsvSummary( bad_strm, bad );
    BOOST_CHECK_EQUAL( bad_strm.str(), "Invalid detector diameter: not a distance\r\n" );

    // ...but a fixed-geometry DRF has no diameter to begin with
    bad.fit.geometryType = DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;
    std::ostringstream fixed_strm;
    MakeDrfCalc::writeCsvSummary( fixed_strm, bad );
    BOOST_CHECK( fixed_strm.str().find( "# This is a DRF for a fixed geometry." ) != string::npos );
    BOOST_CHECK( fixed_strm.str().find( ",FixedTotalAct\r\n" ) != string::npos );
    BOOST_CHECK( fixed_strm.str().find( "Fixed Geometry DRF - total activity" ) != string::npos );
    BOOST_CHECK( fixed_strm.str().find( "Absolute Efficiency Coefficients" ) == string::npos );
  }

  // No fit: the problems are listed instead
  {
    MakeDrfCalc::CsvSummaryInput nofit = input;
    nofit.fit.eff = MakeDrfFit::EffFitResult();
    nofit.problems = { "First problem", "Second problem" };
    std::ostringstream nofit_strm;
    MakeDrfCalc::writeCsvSummary( nofit_strm, nofit );
    BOOST_CHECK_EQUAL( nofit_strm.str(), "Detector response function not valid\r\nFirst problem\r\nSecond problem\r\n" );
  }
}//BOOST_AUTO_TEST_CASE( csv_summary )


BOOST_AUTO_TEST_CASE( more_points_than_covariance_nodes )
{
  set_data_dir();

  // A characterization with sources of many lines has more points than the points' own
  //  covariance may have nodes; the DRF is made of it all the same, with every point kept.
  const double diameter = 6.0 * PhysicalUnits::cm;
  const double distance = 25.0 * PhysicalUnits::cm;
  const vector<float> truth{ -1.6f, -0.9f, -0.1f };

  vector<MeasuredEffPoint> measured;
  vector<MakeDrfCalc::EffDataPoint> data;
  const size_t num_points = 2*DetectorEfficiencyUncert::sm_maxCovarianceNodes + 7;
  for( size_t i = 0; i < num_points; ++i )
    add_point( 60.0 + 8.0*i, truth, diameter, distance, (i % 2) ? "Eu152#0" : "Ba133#1", measured, data );

  MeasuredDrfPoints points;
  points.setPoints( measured );

  std::shared_ptr<DetectorEfficiencyUncert> uncert;
  BOOST_REQUIRE_NO_THROW( uncert = points.toEfficiencyUncert() );
  BOOST_REQUIRE( uncert );
  BOOST_CHECK( !uncert->isEmpty() );

  MakeDrfCalc::GeometryChoice geom;
  geom.diameter = diameter;
  const vector<MakeDrfFit::EffFitPoint> fit_points = MakeDrfCalc::intrinsicFitPoints( points, geom, true );
  BOOST_REQUIRE_EQUAL( fit_points.size(), num_points );

  MakeDrfCalc::FitResults fit;
  fit.eff = MakeDrfFit::performEfficiencyFit( fit_points, 3 );
  fit.effInMeV = true;
  fit.lowerEnergy = 60.0f;
  fit.upperEnergy = static_cast<float>( 60.0 + 8.0*(num_points - 1) );

  std::shared_ptr<DetectorPeakResponse> drf;
  BOOST_REQUIRE_NO_THROW( drf = MakeDrfCalc::assembleDrf( "Many points", "", points, geom, fit, nullptr ) );
  BOOST_REQUIRE( drf && drf->isValid() );
  BOOST_REQUIRE( drf->measuredPoints() );
  BOOST_CHECK_EQUAL( drf->measuredPoints()->points().size(), num_points );
  BOOST_CHECK_CLOSE( drf->intrinsicEfficiencyEval( 661.7f ).value,
                     DetectorPeakResponse::expOfLogPowerSeriesEfficiency( 0.6617f, truth ), 1.0 );

  // ...and it is written and read
  rapidxml::xml_document<char> doc;
  BOOST_REQUIRE_NO_THROW( drf->toXml( &doc, &doc ) );
  DetectorPeakResponse reread;
  BOOST_REQUIRE_NO_THROW( reread.fromXml( doc.first_node() ) );
  BOOST_CHECK( reread.isValid() );
}//BOOST_AUTO_TEST_CASE( more_points_than_covariance_nodes )


// A zero in the title of a spectrum that is saved to a characterization file: it is a distance with or without a unit, but not if
//  it is a number of something else
BOOST_AUTO_TEST_CASE( cal_file_title_zero )
{
  const string dist25 = PhysicalUnits::printToBestLengthUnits( 25.0*PhysicalUnits::cm );
  const vector<pair<string,string>> titles{
    { "Cs137 @ 0 cm", "Cs137 @ " + dist25 }, { "Cs137 @ 0cm", "Cs137 @ " + dist25 }, { "Cs137 @ 0 in", "Cs137 @ " + dist25 },
    { "Cs137 @ 0", "Cs137 @ " + dist25 }, { "Cs137 @ 0 cm 30 min", "Cs137 @ " + dist25 + " 30 min" },
    { "Cs137 @ 90 deg", "Cs137 @ 90 deg" }, { "Cs137 @ 0 deg", "Cs137 @ 0 deg" }, { "Cs137 @ 0 degrees, shelf 2", "Cs137 @ 0 degrees, shelf 2" },
    { "Cs137 @ 0 deg @ 50 cm", "Cs137 @ 0 deg @ " + dist25 }, { "Cs137 @ 0 H=100 cm", "Cs137 @ " + dist25 + " H=100 cm" } };

  for( const pair<string,string> &title : titles )
  {
    MakeDrfCalc::CalFileInput input;
    input.samples.emplace_back();
    input.samples.back().spectrum = make_spectrum( title.first, 600.0f, 610.0f, 3 );
    input.samples.back().titleDistance = 25.0 * PhysicalUnits::cm;

    const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( input );
    BOOST_REQUIRE( file && (file->num_measurements() == 1) );
    BOOST_CHECK_EQUAL( file->measurements()[0]->title(), title.second );
  }
}//BOOST_AUTO_TEST_CASE( cal_file_title_zero )
