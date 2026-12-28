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

/* Tests MakeDrfWorkspace: a detector characterization put together one calibration spectrum at a
 time - a source brought from its certificate to the measurement, the entries and their backgrounds,
 the fit (with points left out of it still compared with the curve), and the fit of a background's
 peaks at the energies and shapes of the source peaks.  No Wt session is needed.
 */

#include "InterSpec_config.h"

#include <set>
#include <cmath>
#include <regex>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <sstream>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE test_MakeDrfWorkspace_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/MakeDrfWorkspace.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DetectorGeometryState.h"
#include "InterSpec/NuclideAgeSensitivity.h"

using namespace std;
using Workspace = MakeDrfWorkspace;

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


/** A Gaussian peak assigned to `nuc`'s line nearest `energy` (and centered on it). */
shared_ptr<const PeakDef> make_peak( const SandiaDecay::Nuclide *nuc, const double energy,
                                     const double sigma, const double area )
{
  shared_ptr<PeakDef> peak = make_shared<PeakDef>( energy, sigma, area );
  peak->setAmplitudeUncert( sqrt( std::max( area, 1.0 ) ) );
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


/** A spectrum of 0.5 keV channels from 0 keV: `continuum` counts in each, plus Gaussian peaks
 (mean, sigma, area) - the expected counts, with no statistical scatter. */
shared_ptr<SpecUtils::Measurement> make_spectrum( const float live_time, const double continuum,
                                                  const vector<vector<double>> &peaks = {} )
{
  const size_t nchannel = 4096;
  const double width = 0.5;

  shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(continuum) );
  for( const vector<double> &peak : peaks )
  {
    const double mean = peak.at(0), sigma = peak.at(1), area = peak.at(2);
    for( size_t i = 0; i < nchannel; ++i )
    {
      const double lower = i*width, upper = (i + 1)*width;
      const double frac = 0.5*( std::erf( (upper - mean)/(sqrt(2.0)*sigma) )
                                - std::erf( (lower - mean)/(sqrt(2.0)*sigma) ) );
      (*counts)[i] += static_cast<float>( area * frac );
    }
  }//for( const vector<double> &peak : peaks )

  shared_ptr<SpecUtils::Measurement> m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( counts, live_time, live_time );
  shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, static_cast<float>(width) }, {} );
  m->set_energy_calibration( cal );
  m->set_start_time( when( "2023-06-16T13:35:36" ) );

  return m;
}//make_spectrum(...)


/** A source-spectrum peak with a ROI and a linear continuum, as a fit one has. */
shared_ptr<PeakDef> make_roi_peak( const SandiaDecay::Nuclide *nuc, const double energy, const double sigma,
                                   const double area, const double roi_lower, const double roi_upper,
                                   const shared_ptr<const SpecUtils::Measurement> &spectrum )
{
  const shared_ptr<PeakDef> peak = make_shared<PeakDef>( *make_peak( nuc, energy, sigma, area ) );
  peak->continuum()->calc_linear_continuum_eqn( spectrum, peak->mean(), roi_lower, roi_upper, 2, 2 );
  BOOST_REQUIRE( peak->continuum()->energyRangeDefined() );
  return peak;
}//make_roi_peak(...)


const vector<float> sm_truth_coefs{ -1.6f, -0.9f, -0.1f };  //of the efficiency equation, in MeV
const double sm_diameter = 6.0 * PhysicalUnits::cm;
const double sm_live_time = 1000.0;


double truth_intrinsic_eff( const double energy_kev )
{
  return DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy_kev/1000.0), sm_truth_coefs );
}


Workspace::SourceSpec make_source( const string &nuc, const double distance )
{
  Workspace::SourceSpec spec;
  spec.nuclide = nuclide( nuc );
  spec.activity = 370.3E3 * PhysicalUnits::bq;
  spec.activityUncert = 0.006 * spec.activity * 2.0;  //0.6% at k=1, stated at k=2
  spec.coverageFactor = 2.0;
  spec.referenceTime = when( "2012-05-18T00:00:00" );
  spec.referenceHasTimeOfDay = false;
  spec.distance = distance;
  spec.distanceUncert = 1.0 * PhysicalUnits::mm;
  spec.note = "test certificate";
  return spec;
}//make_source(...)


/** An entry with Cs137, Co60, and Eu152 sources at `distance`, and a peak for each of several of
 their lines; the areas are placeholders until #set_truth_areas. */
Workspace::Entry make_entry( const string &key, const double distance )
{
  Workspace::Entry entry;
  entry.key = key;
  entry.fileName = key + ".n42";
  entry.sampleNumbers = "1";
  entry.spectrum = make_spectrum( static_cast<float>(sm_live_time), 10.0 );
  entry.liveTime = sm_live_time;
  entry.realTime = sm_live_time;
  entry.startTime = when( "2023-06-16T13:35:36" );

  for( const char * const nuc : { "Cs137", "Co60", "Eu152" } )
    entry.sources.push_back( make_source( nuc, distance ) );

  entry.peaks.push_back( make_peak( nuclide("Cs137"), 661.66, 0.8, 1000.0 ) );
  entry.peaks.push_back( make_peak( nuclide("Co60"), 1173.23, 1.0, 1000.0 ) );
  entry.peaks.push_back( make_peak( nuclide("Co60"), 1332.49, 1.05, 1000.0 ) );
  for( const double energy : { 121.78, 244.70, 344.28, 778.90, 964.06, 1112.08, 1408.01 } )
    entry.peaks.push_back( make_peak( nuclide("Eu152"), energy, 0.6 + 0.0003*energy, 1000.0 ) );

  // A peak of something that was not declared: it takes no part
  entry.peaks.push_back( make_peak( nuclide("K40"), 1460.82, 1.1, 500.0 ) );

  return entry;
}//make_entry(...)


/** Gives the source peaks of entry `id` the areas the truth efficiency, a flat disk of #sm_diameter,
 and their sources give. */
void set_truth_areas( Workspace &ws, const int id )
{
  const Workspace::Entry * const original = ws.entry( id );
  BOOST_REQUIRE( original );
  Workspace::Entry entry = *original;

  const Workspace::Computed computed = ws.compute( false );
  size_t nset = 0;
  for( const Workspace::Point &point : computed.points )
  {
    if( point.entry != id )
      continue;

    BOOST_REQUIRE( point.point.status == MakeDrfCalc::PeakPoint::Status::Used );
    const double distance = entry.sources.at( point.source ).distance;
    const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( sm_diameter, distance );
    const double area = truth_intrinsic_eff( point.point.energy ) * solid_angle
                        * point.point.sourceRate * entry.liveTime;
    BOOST_REQUIRE_GT( area, 0.0 );

    shared_ptr<PeakDef> peak = make_shared<PeakDef>( *entry.peaks.at( point.peak ) );
    peak->setAmplitude( area );
    peak->setAmplitudeUncert( sqrt( area ) );
    entry.peaks.at( point.peak ) = peak;
    ++nset;
  }//for( loop over points )
  BOOST_REQUIRE_EQUAL( nset, 10u );

  bool replaced = false;
  BOOST_CHECK_EQUAL( ws.addOrReplaceEntry( entry, &replaced ), id );
  BOOST_CHECK( replaced );
}//set_truth_areas(...)


Workspace::Geometry disk_geometry()
{
  Workspace::Geometry geom;
  geom.diameter = sm_diameter;
  return geom;
}


/** A 6 cm by 5.5 cm HPGe cylinder, 5 mm behind a 1 mm aluminum endcap. */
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


/** The characterization file of `ws`, written as N42-2012 (to `n42`, if not null) and read back. */
shared_ptr<SpecMeas> characterization_file( Workspace &ws, const shared_ptr<DetectorPeakResponse> &drf,
                                            string *n42 = nullptr )
{
  const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( ws.calFileInput( drf ) );
  BOOST_REQUIRE( file );

  std::stringstream strm;
  BOOST_REQUIRE( file->write_2012_N42( strm ) );
  if( n42 )
    *n42 = strm.str();

  const shared_ptr<SpecMeas> reread = make_shared<SpecMeas>();
  BOOST_REQUIRE( reread->load_from_N42( strm ) );

  return reread;
}//characterization_file(...)


/** Every `<name ...>...</name>` element of `xml`, in order. */
vector<string> xml_elements( const string &xml, const string &name )
{
  vector<string> answer;
  const std::regex expr( "<" + name + "[ >][\\s\\S]*?</" + name + ">" );
  for( std::sregex_iterator iter( begin(xml), end(xml), expr ); iter != std::sregex_iterator(); ++iter )
    answer.push_back( iter->str() );
  return answer;
}//xml_elements(...)
}//namespace


BOOST_AUTO_TEST_CASE( source_at_measurement )
{
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );
  const SpecUtils::time_point_t start = when( "2023-06-16T13:35:36" );

  Workspace::SourceSpec spec;
  spec.nuclide = co60;
  spec.activity = 386.1E3 * PhysicalUnits::bq;
  spec.activityUncert = 0.008 * spec.activity;  //0.8% at k=2
  spec.coverageFactor = 2.0;
  spec.referenceTime = when( "2012-05-18T00:00:00" );
  spec.distance = 20.5 * PhysicalUnits::cm;
  spec.distanceUncert = 1.0 * PhysicalUnits::mm;

  BOOST_CHECK_CLOSE( spec.fracActivityUncert(), 0.004, 1.0E-9 );

  // Stated as a percentage, it is that of whatever the activity is; as an activity, it is not
  {
    Workspace::SourceSpec pct = spec;
    pct.activityUncert = 0.008;
    pct.activityUncertIsFraction = true;
    BOOST_CHECK_CLOSE( pct.fracActivityUncert(), 0.004, 1.0E-9 );
    pct.activity *= 2.0;
    BOOST_CHECK_CLOSE( pct.fracActivityUncert(), 0.004, 1.0E-9 );
    string pct_error;
    const Workspace::SourceAtMeasurement pct_at = Workspace::sourceAtMeasurement( pct, when( "2023-06-16T13:35:36" ), &pct_error );
    BOOST_CHECK_CLOSE( pct_at.source.fracActivityUncert, 0.004, 1.0E-9 );
    BOOST_CHECK_MESSAGE( pct_at.assayInfo.find( "0.8%" ) != string::npos, pct_at.assayInfo );

    Workspace::SourceSpec abs_uncert = spec;
    abs_uncert.activity *= 2.0;
    BOOST_CHECK_CLOSE( abs_uncert.fracActivityUncert(), 0.002, 1.0E-9 );
  }

  // A date with no time of day: whole days, as Make Detector Response counts them
  string error = "unset";
  Workspace::SourceAtMeasurement at = Workspace::sourceAtMeasurement( spec, start, &error );
  BOOST_CHECK( error.empty() );
  BOOST_CHECK( at.source.usable );
  BOOST_CHECK( at.wholeDays );
  BOOST_CHECK_CLOSE( at.elapsedSeconds, 4046.0*86400.0, 1.0E-9 );
  const double expected = spec.activity * std::exp( -std::log(2.0) * 4046.0*86400.0 / co60->halfLife );
  BOOST_CHECK_CLOSE( at.source.activity, expected, 1.0E-6 );
  BOOST_CHECK_CLOSE( at.source.fracActivityUncert, 0.004, 1.0E-9 );
  BOOST_CHECK_CLOSE( at.source.distance, spec.distance, 1.0E-12 );
  BOOST_CHECK_CLOSE( at.source.distanceUncert, spec.distanceUncert, 1.0E-12 );
  BOOST_CHECK( at.source.nuclide == co60 );
  BOOST_CHECK( at.assayInfo.find( "2012-05-18" ) != string::npos );
  BOOST_CHECK( at.assayInfo.find( "k=2" ) != string::npos );

  // With a time of day: the time elapsed
  spec.referenceTime = when( "2012-05-18T12:00:00" );
  spec.referenceHasTimeOfDay = true;
  at = Workspace::sourceAtMeasurement( spec, start, &error );
  BOOST_CHECK( !at.wholeDays );
  BOOST_CHECK_CLOSE( at.elapsedSeconds, 4046.0*86400.0 + (13.0 - 12.0)*3600.0 + 35.0*60.0 + 36.0, 1.0E-9 );
  BOOST_CHECK_LT( at.source.activity, expected );

  // No reference date: the activity is as of the measurement
  spec.referenceTime.reset();
  spec.referenceHasTimeOfDay = false;
  at = Workspace::sourceAtMeasurement( spec, start, &error );
  BOOST_CHECK( at.source.usable );
  BOOST_CHECK_CLOSE( at.source.activity, spec.activity, 1.0E-12 );
  BOOST_CHECK_EQUAL( at.elapsedSeconds, 0.0 );

  // A reference date after the measurement, or no start time to decay to
  spec.referenceTime = when( "2024-01-01T00:00:00" );
  at = Workspace::sourceAtMeasurement( spec, start, &error );
  BOOST_CHECK( !at.source.usable );
  BOOST_CHECK( error.find( "after" ) != string::npos );

  spec.referenceTime = when( "2012-05-18T00:00:00" );
  at = Workspace::sourceAtMeasurement( spec, SpecUtils::time_point_t{}, &error );
  BOOST_CHECK( !at.source.usable );
  BOOST_CHECK( error.find( "start time" ) != string::npos );

  // What a source needs
  Workspace::SourceSpec bad = spec;
  bad.activity = 0.0;
  BOOST_CHECK( !Workspace::sourceAtMeasurement( bad, start, &error ).source.usable );
  bad = spec;
  bad.distance = 0.0;
  BOOST_CHECK( !Workspace::sourceAtMeasurement( bad, start, &error ).source.usable );
  BOOST_CHECK( error.find( "distance" ) != string::npos );

  // Shielding: a material by name, or an atomic number and areal density
  Workspace::SourceSpec shielded = spec;
  shielded.shieldMaterial = "Fe (iron)";
  shielded.shieldThickness = 2.0 * PhysicalUnits::mm;
  at = Workspace::sourceAtMeasurement( shielded, start, &error );
  BOOST_REQUIRE( at.source.usable );
  BOOST_REQUIRE( at.source.shieldMaterial );
  BOOST_CHECK_CLOSE( at.source.shieldThickness, 2.0*PhysicalUnits::mm, 1.0E-12 );

  shielded.shieldMaterial = "Unobtainium";
  at = Workspace::sourceAtMeasurement( shielded, start, &error );
  BOOST_CHECK( !at.source.usable );
  BOOST_CHECK( error.find( "Unobtainium" ) != string::npos );

  shielded.shieldMaterial.clear();
  shielded.shieldAtomicNumber = 13.0;
  shielded.shieldArealDensity = 0.27 * PhysicalUnits::gram / PhysicalUnits::cm2;
  at = Workspace::sourceAtMeasurement( shielded, start, &error );
  BOOST_REQUIRE( at.source.usable );
  BOOST_CHECK( !at.source.shieldMaterial );
  BOOST_CHECK_CLOSE( at.source.shieldAtomicNumber, 13.0, 1.0E-12 );
  BOOST_CHECK_CLOSE( at.source.shieldArealDensity, shielded.shieldArealDensity, 1.0E-12 );

  shielded.shieldAtomicNumber = 0.5;
  BOOST_CHECK( !Workspace::sourceAtMeasurement( shielded, start, &error ).source.usable );


  // Age.  A nuclide whose spectrum does not change with age takes the usual age, whatever is said
  const SandiaDecay::Nuclide * const eu152 = nuclide( "Eu152" );
  BOOST_REQUIRE( PeakDef::ageSetNotAllowed( eu152 ) );
  Workspace::SourceSpec eu = spec;
  eu.nuclide = eu152;
  eu.ageAtReference = 1.0 * PhysicalUnits::year;
  at = Workspace::sourceAtMeasurement( eu, start, &error );
  BOOST_CHECK_CLOSE( at.source.age, AgeSensitivity::fixed_age( eu152 ), 1.0E-9 );
  BOOST_CHECK( !at.ageAssumed );

  // One whose progeny grow in: the age given, plus the time since
  const SandiaDecay::Nuclide * const th228 = nuclide( "Th228" );
  BOOST_REQUIRE( !PeakDef::ageSetNotAllowed( th228 ) );
  Workspace::SourceSpec th = spec;
  th.nuclide = th228;
  th.ageAtReference = 30.0 * PhysicalUnits::day;
  at = Workspace::sourceAtMeasurement( th, start, &error );
  BOOST_REQUIRE( at.source.usable );
  BOOST_CHECK_CLOSE( at.source.age, 30.0*PhysicalUnits::day + 4046.0*86400.0*PhysicalUnits::second, 1.0E-9 );
  BOOST_CHECK( !at.ageAssumed );

  // ...and if no age was given, a typical one is used, and said to be assumed
  th.ageAtReference = -1.0;
  at = Workspace::sourceAtMeasurement( th, start, &error );
  BOOST_CHECK( at.ageAssumed );
  BOOST_CHECK_GT( at.source.age, 4046.0*86400.0*PhysicalUnits::second );

  th.referenceTime.reset();
  at = Workspace::sourceAtMeasurement( th, start, &error );
  BOOST_CHECK( at.ageAssumed );
  BOOST_CHECK_CLOSE( at.source.age, PeakDef::defaultDecayTime( th228, nullptr ), 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( source_at_measurement )


BOOST_AUTO_TEST_CASE( entries_and_backgrounds )
{
  set_data_dir();

  const string key_a = Workspace::spectrumKey( "uuid-a", {1}, {"Aa1"} );
  BOOST_CHECK_EQUAL( key_a, Workspace::spectrumKey( "uuid-a", {1}, {"Aa1"} ) );
  BOOST_CHECK_NE( key_a, Workspace::spectrumKey( "uuid-a", {1,2}, {"Aa1"} ) );
  BOOST_CHECK_NE( key_a, Workspace::spectrumKey( "uuid-b", {1}, {"Aa1"} ) );
  BOOST_CHECK_NE( key_a, Workspace::spectrumKey( "uuid-a", {1}, {"Aa1","Ba1"} ) );
  BOOST_CHECK_EQUAL( Workspace::spectrumKey( "u", {1}, {"Ba1","Aa1"} ), Workspace::spectrumKey( "u", {1}, {"Aa1","Ba1"} ) );

  Workspace ws;
  const std::uint64_t epoch = ws.epoch();
  BOOST_CHECK( ws.entries().empty() );
  BOOST_CHECK( !ws.geometry().defined() );
  BOOST_CHECK_THROW( ws.geometryChoice(), std::exception );
  BOOST_CHECK_THROW( ws.fit( Workspace::FitOptions() ), std::exception );

  // A background shared by two entries is kept once, and goes when nothing uses it
  Workspace::Background back;
  back.key = "background-key";
  back.fileName = "background.n42";
  back.spectrum = make_spectrum( 3600.0f, 5.0 );
  back.liveTime = 3600.0;
  const int back_id = ws.addBackground( back );

  // The same background again is the one already there
  Workspace::Background again = back;
  again.fileName = "another name.n42";
  BOOST_CHECK_EQUAL( ws.addBackground( again ), back_id );
  BOOST_REQUIRE_EQUAL( ws.backgrounds().size(), 1u );
  BOOST_REQUIRE( ws.background( back_id ) );
  BOOST_CHECK_EQUAL( ws.background( back_id )->fileName, "background.n42" );

  Workspace::Background other = back;
  other.key = "another background";
  const int other_id = ws.addBackground( other );
  BOOST_CHECK_NE( other_id, back_id );
  BOOST_CHECK_EQUAL( ws.backgrounds().size(), 2u );

  Workspace::Entry first = make_entry( "first", 20.0*PhysicalUnits::cm );
  first.backgroundId = back_id;
  bool replaced = true;
  const int first_id = ws.addOrReplaceEntry( first, &replaced );
  BOOST_CHECK( !replaced );

  Workspace::Entry second = make_entry( "second", 10.0*PhysicalUnits::cm );
  second.backgroundId = back_id;
  const int second_id = ws.addOrReplaceEntry( second, &replaced );
  BOOST_CHECK( !replaced );
  BOOST_CHECK_NE( first_id, second_id );
  BOOST_CHECK_EQUAL( ws.entries().size(), 2u );
  BOOST_REQUIRE( ws.entry( first_id ) && ws.entry( second_id ) );
  BOOST_CHECK( ws.entryForKey( "second" ) == ws.entry( second_id ) );
  BOOST_CHECK( !ws.entry( 99 ) );
  BOOST_CHECK( !ws.entryForKey( "third" ) );

  // Adding the same spectrum again replaces its entry, and keeps its id
  Workspace::Entry first_again = make_entry( "first", 25.0*PhysicalUnits::cm );
  first_again.backgroundId = back_id;
  BOOST_CHECK_EQUAL( ws.addOrReplaceEntry( first_again, &replaced ), first_id );
  BOOST_CHECK( replaced );
  BOOST_CHECK_EQUAL( ws.entries().size(), 2u );
  BOOST_CHECK_CLOSE( ws.entry( first_id )->sources.at(0).distance, 25.0*PhysicalUnits::cm, 1.0E-12 );

  // The sources can be replaced, without the spectrum
  vector<Workspace::SourceSpec> sources = ws.entry( second_id )->sources;
  sources[0].distance = 11.0 * PhysicalUnits::cm;
  BOOST_CHECK( ws.setSources( second_id, sources ) );
  BOOST_CHECK_CLOSE( ws.entry( second_id )->sources.at(0).distance, 11.0*PhysicalUnits::cm, 1.0E-12 );
  BOOST_CHECK( !ws.setSources( 99, sources ) );

  // A background no entry uses is not kept
  BOOST_CHECK_EQUAL( ws.backgrounds().size(), 1u );
  BOOST_CHECK( !ws.background( other_id ) );

  BOOST_CHECK( !ws.removeEntry( 99 ) );
  BOOST_CHECK( ws.removeEntry( first_id ) );
  BOOST_CHECK_EQUAL( ws.backgrounds().size(), 1u );  //the second entry still uses it
  BOOST_CHECK( ws.removeEntry( second_id ) );
  BOOST_CHECK( ws.backgrounds().empty() );
  BOOST_CHECK( ws.entries().empty() );
  BOOST_CHECK_EQUAL( ws.epoch(), epoch );

  // Clearing is a new workspace, as far as anything waiting on the old one can tell
  ws.setGeometry( disk_geometry() );
  ws.clear();
  BOOST_CHECK_NE( ws.epoch(), epoch );
  BOOST_CHECK( !ws.geometry().defined() );

  // ...and no two workspaces are taken for each other (one session's for the next one's, say)
  Workspace another;
  BOOST_CHECK_NE( another.epoch(), ws.epoch() );
  BOOST_CHECK_NE( another.epoch(), epoch );

  // Which entries a fit is of
  Workspace::FitOptions selection;
  BOOST_CHECK( selection.entryInFit( 1 ) && selection.entryInFit( 7 ) );
  selection.excludedEntries = { 7 };
  BOOST_CHECK( selection.entryInFit( 1 ) && !selection.entryInFit( 7 ) );
  selection.onlyEntries = set<int>{ 1, 7 };
  BOOST_CHECK( selection.entryInFit( 1 ) && !selection.entryInFit( 7 ) && !selection.entryInFit( 2 ) );
}//BOOST_AUTO_TEST_CASE( entries_and_backgrounds )


BOOST_AUTO_TEST_CASE( fit_recovers_the_curve )
{
  set_data_dir();

  Workspace ws;
  ws.setGeometry( disk_geometry() );
  const int id = ws.addOrReplaceEntry( make_entry( "at 20 cm", 20.0*PhysicalUnits::cm ) );
  set_truth_areas( ws, id );

  BOOST_CHECK( !ws.lastFit() );

  Workspace::FitOptions options;
  options.efficiencyTerms = 3;
  options.airAttenuation = false;
  const Workspace::Fit &fit = ws.fit( options );
  BOOST_CHECK( ws.lastFit() == &fit );

  BOOST_CHECK_EQUAL( fit.numFitPoints, 10u );
  BOOST_CHECK_EQUAL( fit.numOtherPoints, 0u );
  BOOST_REQUIRE_EQUAL( fit.results.eff.coefs.size(), 3u );
  for( size_t i = 0; i < 3; ++i )
    BOOST_CHECK_SMALL( fit.results.eff.coefs[i] - sm_truth_coefs[i], 2.0E-3f );
  BOOST_CHECK( fit.results.effInMeV );
  BOOST_CHECK_CLOSE( fit.results.lowerEnergy, 121.78f, 0.01 );
  BOOST_CHECK_CLOSE( fit.results.upperEnergy, 1408.01f, 0.01 );
  BOOST_CHECK_SMALL( fit.results.eff.chi2, 1.0E-2 );

  // The FWHM is fit to the same peaks
  BOOST_CHECK( !fit.results.fwhm.coefs.empty() );
  BOOST_CHECK( fit.results.fwhmForm == DetectorPeakResponse::kGadrasResolutionFcn );

  // Every source peak gave a point on the curve; the undeclared K40 peak gave none
  BOOST_REQUIRE_EQUAL( fit.computed.points.size(), 10u );
  set<string> source_keys;
  for( const Workspace::Point &point : fit.computed.points )
  {
    BOOST_CHECK( point.inFit );
    BOOST_CHECK( point.data.used_in_fit );
    BOOST_REQUIRE( point.data.residual.valid() );
    BOOST_CHECK_SMALL( point.data.residual.relative, 1.0E-3 );
    BOOST_CHECK_CLOSE( point.data.residual.measured, truth_intrinsic_eff( point.point.energy ), 0.01 );
    BOOST_CHECK_EQUAL( point.point.measured.fileName, "at 20 cm.n42" );
    source_keys.insert( point.point.measured.sourceKey );
  }
  BOOST_CHECK_EQUAL( source_keys.size(), 3u );  //one for each source of the entry

  // The sources were decayed from their certificates, and are recorded with the points
  BOOST_REQUIRE_EQUAL( fit.computed.sources.size(), 1u );
  BOOST_REQUIRE_EQUAL( fit.computed.sources[0].size(), 3u );
  for( const Workspace::EntrySource &src : fit.computed.sources[0] )
  {
    BOOST_CHECK( src.error.empty() );
    BOOST_CHECK_LT( src.atMeasurement.source.activity, 370.3E3*PhysicalUnits::bq );
    BOOST_CHECK_CLOSE( src.atMeasurement.source.fracActivityUncert, 0.006, 1.0E-6 );
  }
  BOOST_CHECK_EQUAL( fit.measured.points().size(), 10u );
  BOOST_CHECK_EQUAL( fit.measured.sources().size(), 3u );

  // The DRF gives back what was measured, at the distance it was measured at
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "Test", "a test" );
  BOOST_REQUIRE( drf && drf->isValid() );
  BOOST_CHECK_CLOSE( drf->detectorDiameter(), static_cast<float>(sm_diameter), 1.0E-4 );
  for( const Workspace::Point &point : fit.computed.points )
  {
    const MeasuredEffPoint &measured = point.point.measured;
    const DetectorPeakResponse::EffEval eval = drf->efficiencyEval( measured.energy, measured.distance );
    BOOST_CHECK_CLOSE( eval.value, measured.efficiency, 0.2 );
  }

  // The fit is the Make Detector Response calculation, on the same points: by hand, the same
  //  coefficients, to the bit
  {
    const Workspace::Entry * const entry = ws.entry( id );
    BOOST_REQUIRE( entry );

    MakeDrfCalc::SampleInput input;
    input.liveTime = entry->liveTime;
    input.realTime = entry->realTime;
    for( const Workspace::SourceSpec &spec : entry->sources )
      input.sources.push_back( Workspace::sourceAtMeasurement( spec, entry->startTime ).source );
    for( const shared_ptr<const PeakDef> &peak : entry->peaks )
    {
      MakeDrfCalc::SamplePeak sp;
      sp.peak = peak;
      for( size_t i = 0; (sp.source < 0) && (i < entry->sources.size()); ++i )
      {
        if( peak->parentNuclide() == entry->sources[i].nuclide )
          sp.source = static_cast<int>( i );
      }
      input.peaks.push_back( sp );
    }//for( loop over peaks )

    const MakeDrfCalc::SampleResult sample = MakeDrfCalc::samplePoints( input, {}, false );
    vector<MeasuredEffPoint> measured;
    vector<string> keys( entry->sources.size() );
    size_t num_keys = 0;
    for( const MakeDrfCalc::PeakPoint &pt : sample.points )
    {
      BOOST_REQUIRE( pt.status == MakeDrfCalc::PeakPoint::Status::Used );
      const size_t src = static_cast<size_t>( input.peaks.at( pt.peak ).source );
      if( keys.at( src ).empty() )
        keys[src] = entry->sources[src].nuclide->symbol + "#" + std::to_string( num_keys++ );
      MeasuredEffPoint m = pt.measured;
      m.sourceKey = keys[src];
      measured.push_back( m );
    }//for( loop over points )
    BOOST_REQUIRE_EQUAL( measured.size(), 10u );

    MeasuredDrfPoints by_hand;
    by_hand.setPoints( measured );
    MakeDrfCalc::GeometryChoice choice;
    choice.diameter = sm_diameter;
    const vector<MakeDrfFit::EffFitPoint> fit_points = MakeDrfCalc::intrinsicFitPoints( by_hand, choice, true );
    const MakeDrfFit::EffFitResult hand_fit = MakeDrfFit::performEfficiencyFit( fit_points, 3 );

    BOOST_REQUIRE_EQUAL( hand_fit.coefs.size(), fit.results.eff.coefs.size() );
    for( size_t i = 0; i < hand_fit.coefs.size(); ++i )
    {
      BOOST_CHECK_EQUAL( hand_fit.coefs[i], fit.results.eff.coefs[i] );
      BOOST_CHECK_EQUAL( hand_fit.uncerts[i], fit.results.eff.uncerts[i] );
    }
    BOOST_CHECK_EQUAL( hand_fit.chi2, fit.results.eff.chi2 );
  }

  // How the peaks were fit goes with the fit, for the DRF to record
  BOOST_CHECK( !fit.results.peakFitPrefs );
  {
    Workspace::Entry with_prefs = *ws.entry( id );
    const shared_ptr<const PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
    with_prefs.peakFitPrefs = prefs;
    ws.addOrReplaceEntry( with_prefs );
    BOOST_CHECK( !ws.lastFit() );
    BOOST_CHECK( ws.fit( options ).results.peakFitPrefs == prefs );
  }
  const Workspace::Fit * const good_fit = ws.lastFit();
  BOOST_REQUIRE( good_fit );

  // Too many terms for the points, or more than the equation takes: the fit that was there, and
  //  what it was asked, stay
  options.efficiencyTerms = 11;
  BOOST_CHECK_THROW( ws.fit( options ), std::exception );
  BOOST_CHECK( ws.lastFit() == good_fit );
  BOOST_CHECK_EQUAL( ws.fitOptions().efficiencyTerms, 3 );

  // The default leaves two degrees of freedom, at most seven terms
  options.efficiencyTerms = 0;
  BOOST_CHECK_EQUAL( ws.fit( options ).results.eff.coefs.size(), 7u );

  // In keV, the same curve
  options.efficiencyTerms = 3;
  options.efficiencyInMeV = false;
  const Workspace::Fit &kev_fit = ws.fit( options );
  BOOST_CHECK( !kev_fit.results.effInMeV );
  for( const double energy : { 150.0, 661.66, 1300.0 } )
    BOOST_CHECK_CLOSE( DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy), kev_fit.results.eff.coefs ),
                       truth_intrinsic_eff( energy ), 0.1 );
}//BOOST_AUTO_TEST_CASE( fit_recovers_the_curve )


/** The number of terms that is chosen by default must follow the number of different energies: more points at the same
 energies, from the same source at other distances, do not say more about the shape of the curve between them. */
BOOST_AUTO_TEST_CASE( default_terms_for_repeated_energies )
{
  set_data_dir();

  struct Calibration{ vector<pair<const char *,double>> lines; vector<double> between; };
  const vector<Calibration> calibrations = {
    { { {"Ba133",80.998}, {"Ba133",276.40}, {"Ba133",302.85}, {"Ba133",356.01}, {"Ba133",383.85}, {"Cs137",661.66} }, { 100.0, 122.0, 186.0, 500.0 } },
    { { {"Cs137",661.66}, {"Co60",1173.23}, {"Co60",1332.49} }, { 800.0, 900.0, 1000.0 } }
  };

  for( const Calibration &calib : calibrations )
  {
    BOOST_TEST_CONTEXT( calib.lines.size() << " lines, from " << calib.lines.front().first )
    {
      Workspace ws;
      ws.setGeometry( disk_geometry() );

      for( const double distance : { 15.0, 20.0, 25.0 } )
      {
        Workspace::Entry entry = make_entry( "at " + std::to_string(distance) + " cm", distance*PhysicalUnits::cm );
        entry.sources.clear();
        entry.peaks.clear();
        for( const pair<const char *,double> &line : calib.lines )
        {
          if( entry.peaks.empty() || (line.first != string(calib.lines[entry.peaks.size()-1].first)) )
            entry.sources.push_back( make_source( line.first, distance*PhysicalUnits::cm ) );
          entry.peaks.push_back( make_peak( nuclide(line.first), line.second, 0.6 + 0.0003*line.second, 1000.0 ) );
        }
        const int id = ws.addOrReplaceEntry( entry );

        // Areas from the truth, with a scatter of up to 3%, and an uncertainty of 2%
        for( const Workspace::Point &point : ws.compute( false ).points )
        {
          if( point.entry != id )
            continue;
          BOOST_REQUIRE( point.point.status == MakeDrfCalc::PeakPoint::Status::Used );
          const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( sm_diameter, distance*PhysicalUnits::cm );
          const double scatter = 0.01 * ((7*point.peak + 3*static_cast<int>(distance)) % 7 - 3.0);
          const double area = truth_intrinsic_eff( point.point.energy ) * solid_angle * point.point.sourceRate
                              * entry.liveTime * (1.0 + scatter * ((point.peak % 2) ? 1.0 : -1.0));
          shared_ptr<PeakDef> peak = make_shared<PeakDef>( *entry.peaks.at( point.peak ) );
          peak->setAmplitude( area );
          peak->setAmplitudeUncert( 0.02 * area );
          entry.peaks.at( point.peak ) = peak;
        }//for( loop over points )
        BOOST_CHECK_EQUAL( ws.addOrReplaceEntry( entry ), id );
      }//for( const double distance : { 15.0, 20.0, 25.0 } )

      Workspace::FitOptions options;
      options.efficiencyTerms = 0;  //by default
      options.airAttenuation = false;
      const Workspace::Fit &fit = ws.fit( options );
      BOOST_CHECK_EQUAL( fit.numFitPoints, 3*calib.lines.size() );
      BOOST_CHECK_MESSAGE( fit.results.eff.coefs.size() < calib.lines.size(),
                           "The efficiency has " << fit.results.eff.coefs.size() << " terms" );

      for( const double energy : calib.between )
      {
        const double eff = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy/1000.0),
                                                                                fit.results.eff.coefs );
        const double truth = truth_intrinsic_eff( energy );
        BOOST_CHECK_MESSAGE( (eff > 0.5*truth) && (eff < 2.0*truth),
                             "The efficiency at " << energy << " keV is " << eff << ", but should be " << truth );
      }
    }//BOOST_TEST_CONTEXT
  }//for( const Calibration &calib : calibrations )
}//BOOST_AUTO_TEST_CASE( default_terms_for_repeated_energies )


BOOST_AUTO_TEST_CASE( points_left_out_are_still_compared )
{
  set_data_dir();

  Workspace ws;
  ws.setGeometry( disk_geometry() );
  const int far_id = ws.addOrReplaceEntry( make_entry( "at 20 cm", 20.0*PhysicalUnits::cm ) );
  const int near_id = ws.addOrReplaceEntry( make_entry( "at 10 cm", 10.0*PhysicalUnits::cm ) );
  set_truth_areas( ws, far_id );
  set_truth_areas( ws, near_id );

  // The near spectrum reads 3% high (a source closer than was written down, say)
  {
    Workspace::Entry near_entry = *ws.entry( near_id );
    for( shared_ptr<const PeakDef> &p : near_entry.peaks )
    {
      shared_ptr<PeakDef> high = make_shared<PeakDef>( *p );
      high->setAmplitude( 1.03 * p->amplitude() );
      p = high;
    }
    ws.addOrReplaceEntry( near_entry );
  }

  Workspace::FitOptions options;
  options.efficiencyTerms = 3;
  options.airAttenuation = false;
  options.excludedEntries = { near_id };
  Workspace::FitOptions::ExcludedPoint excluded;
  excluded.entry = far_id;
  excluded.energy = 1408.2;  //within half a keV of the point's
  options.excludedPoints.push_back( excluded );
  excluded.energy = 1500.0;  //no point's
  options.excludedPoints.push_back( excluded );

  const Workspace::Fit &fit = ws.fit( options );
  BOOST_CHECK_EQUAL( fit.numFitPoints, 9u );
  BOOST_CHECK_EQUAL( fit.numOtherPoints, 11u );
  BOOST_REQUIRE_EQUAL( fit.unmatchedExclusions.size(), 1u );
  BOOST_CHECK_EQUAL( fit.unmatchedExclusions[0].energy, 1500.0 );

  // The curve is the far spectrum's - the truth - and the near one is seen to be 3% above it
  for( size_t i = 0; i < 3; ++i )
    BOOST_CHECK_SMALL( fit.results.eff.coefs[i] - sm_truth_coefs[i], 2.0E-3f );
  BOOST_CHECK_CLOSE( fit.results.upperEnergy, 1332.49f, 0.01 );  //of the points fit to

  size_t num_near = 0;
  for( const Workspace::Point &point : fit.computed.points )
  {
    BOOST_REQUIRE( point.data.residual.valid() );
    if( point.entry == near_id )
    {
      ++num_near;
      BOOST_CHECK( !point.inFit );
      BOOST_CHECK( !point.data.used_in_fit );
      BOOST_CHECK( !point.data.residual.usedInFit );
      BOOST_CHECK_EQUAL( point.excludedWhy, "entry not in fit" );
      BOOST_CHECK_CLOSE( point.data.residual.relative, 0.03, 3.0 );
      BOOST_CHECK( std::isfinite( point.data.residual.pull ) );
      BOOST_CHECK_GT( point.data.residual.pull, 0.0 );
    }else if( fabs( point.point.energy - 1408.01 ) < 0.1 )
    {
      BOOST_CHECK( !point.inFit );
      BOOST_CHECK_EQUAL( point.excludedWhy, "point excluded" );
      BOOST_CHECK_SMALL( point.data.residual.relative, 2.0E-3 );
    }else
    {
      BOOST_CHECK( point.inFit );
      BOOST_CHECK_SMALL( point.data.residual.relative, 1.0E-3 );
    }
  }//for( loop over points )
  BOOST_CHECK_EQUAL( num_near, 10u );

  // Only what the curve was fit to goes into the DRF's record
  BOOST_CHECK_EQUAL( fit.measured.points().size(), 9u );
  BOOST_CHECK_EQUAL( fit.measured.sources().size(), 3u );
  for( const MeasuredEffPoint &p : fit.measured.points() )
    BOOST_CHECK_EQUAL( p.fileName, "at 20 cm.n42" );

  // A change makes the fit out of date; asking for the current one fits again, as it was asked
  vector<Workspace::SourceSpec> sources = ws.entry( far_id )->sources;
  sources[0].activity *= 2.0;
  BOOST_CHECK( ws.setSources( far_id, sources ) );
  BOOST_CHECK( !ws.lastFit() );
  bool refit = false;
  const Workspace::Fit &current = ws.currentFit( &refit );
  BOOST_CHECK( refit );
  BOOST_CHECK_EQUAL( current.numFitPoints, 9u );
  BOOST_CHECK( current.options.excludedEntries.count( near_id ) );
  ws.currentFit( &refit );
  BOOST_CHECK( !refit );

  // The Cs137 point now sits well below what the others say it should (the curve gives a little)
  for( const Workspace::Point &point : current.computed.points )
  {
    if( (point.entry == far_id) && (fabs( point.point.energy - 661.66 ) < 0.1) )
      BOOST_CHECK_LT( point.data.residual.relative, -0.15 );
  }

  // Everything left out: nothing to fit
  options.excludedEntries = { near_id, far_id };
  BOOST_CHECK_THROW( ws.fit( options ), std::exception );

  // Fit to named entries only: one added afterwards is compared with the curve, not fit to
  options.excludedEntries.clear();
  options.excludedPoints.clear();
  options.onlyEntries = set<int>{ far_id };
  BOOST_CHECK_EQUAL( ws.fit( options ).numFitPoints, 10u );

  const int later_id = ws.addOrReplaceEntry( make_entry( "at 15 cm", 15.0*PhysicalUnits::cm ) );
  set_truth_areas( ws, later_id );
  const Workspace::Fit &with_later = ws.currentFit( &refit );
  BOOST_CHECK( refit );
  BOOST_CHECK_EQUAL( with_later.numFitPoints, 10u );
  BOOST_CHECK_EQUAL( with_later.numOtherPoints, 20u );
  for( const Workspace::Point &point : with_later.computed.points )
    BOOST_CHECK_EQUAL( point.inFit, (point.entry == far_id) );
}//BOOST_AUTO_TEST_CASE( points_left_out_are_still_compared )


BOOST_AUTO_TEST_CASE( full_geometry_fit )
{
  set_data_dir();

  const Workspace::Geometry geom = hpge_geometry();
  BOOST_REQUIRE( geom.defined() );

  Workspace ws;
  ws.setGeometry( geom );

  const MakeDrfCalc::GeometryChoice choice = ws.geometryChoice();
  BOOST_CHECK( choice.geometry == geom.descriptor );
  // The active crystal face - not the endcap's width, which is what this used to state: the
  //  crystal less its side dead layer, 6 mm of endcap layers plus the 0.7 mm front dead layer back
  BOOST_CHECK_CLOSE( choice.setback, 6.7*PhysicalUnits::mm, 1.0E-6 );
  BOOST_CHECK_CLOSE( choice.diameter, 6.0*PhysicalUnits::cm, 1.0E-6 );  //no side dead layer given
  BOOST_CHECK_LT( choice.diameter, 2.0*geom.descriptor->transverse_half_extent()*PhysicalUnits::cm );

  // ...and with a side dead layer, the crystal less twice it
  {
    ceelo::GeometryDescriptor with_side = *geom.descriptor;
    with_side.dead_layer = ceelo::DeadLayerConfig{ 0.07, 0.09, 0.0 };
    Workspace::Geometry side_geom;
    side_geom.descriptor = make_shared<const ceelo::GeometryDescriptor>( with_side );
    Workspace side_ws;
    side_ws.setGeometry( side_geom );
    const MakeDrfCalc::GeometryChoice side_choice = side_ws.geometryChoice();
    BOOST_CHECK_CLOSE( side_choice.diameter, (6.0 - 2.0*0.09)*PhysicalUnits::cm, 1.0E-6 );
    BOOST_CHECK_CLOSE( side_choice.setback, 6.7*PhysicalUnits::mm, 1.0E-6 );
  }

  // The areas are a smooth curve's, whatever they would be for this detector: the fit puts each
  //  point on the geometry's footing, and the DRF made of it must give each back at its distance.
  const int far_id = ws.addOrReplaceEntry( make_entry( "at 20 cm", 20.0*PhysicalUnits::cm ) );
  const int near_id = ws.addOrReplaceEntry( make_entry( "at 5 cm", 5.0*PhysicalUnits::cm ) );
  set_truth_areas( ws, far_id );
  set_truth_areas( ws, near_id );

  Workspace::FitOptions options;
  options.efficiencyTerms = 4;
  options.onlyEntries = set<int>{ far_id };
  const Workspace::Fit &fit = ws.fit( options );
  BOOST_CHECK_EQUAL( fit.numFitPoints, 10u );
  BOOST_CHECK_EQUAL( fit.numOtherPoints, 10u );
  BOOST_CHECK( fit.geometry.geometry == geom.descriptor );

  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "Full geometry", "a test" );
  BOOST_REQUIRE( drf && drf->isValid() );
  BOOST_CHECK( drf->monteCarloGeometry() );

  for( const Workspace::Point &point : fit.computed.points )
  {
    BOOST_REQUIRE( point.data.residual.valid() );
    const MeasuredEffPoint &measured = point.point.measured;
    const DetectorPeakResponse::EffEval eval = drf->efficiencyEval( measured.energy, measured.distance );
    BOOST_REQUIRE_GT( eval.value, 0.0 );

    // What the DRF gives at the point's distance is the curve there, so the two ways of
    //  comparing a point with the fit agree - for the points fit to, and those that were not
    const double measured_over_drf = measured.efficiency / eval.value;
    BOOST_CHECK_CLOSE( measured_over_drf, 1.0 + point.data.residual.relative, 0.3 );
    if( point.entry == far_id )
      BOOST_CHECK_CLOSE( measured_over_drf, 1.0, 1.0 );
  }//for( loop over points )
}//BOOST_AUTO_TEST_CASE( full_geometry_fit )


BOOST_AUTO_TEST_CASE( unusable_sources )
{
  set_data_dir();

  Workspace ws;
  ws.setGeometry( disk_geometry() );
  Workspace::Entry entry = make_entry( "an entry", 20.0*PhysicalUnits::cm );
  entry.sources[1].referenceTime = when( "2030-01-01T00:00:00" );  //Co60: after the measurement
  const int id = ws.addOrReplaceEntry( entry );

  const Workspace::Computed computed = ws.compute( true );
  BOOST_REQUIRE_EQUAL( computed.sources.size(), 1u );
  BOOST_CHECK( computed.sources[0].at(0).error.empty() );
  BOOST_CHECK( !computed.sources[0].at(1).error.empty() );
  BOOST_CHECK( computed.sources[0].at(1).sourceKey.empty() );

  // Its peaks give no points; the other sources' still do
  size_t num_used = 0;
  for( const Workspace::Point &point : computed.points )
  {
    BOOST_CHECK_EQUAL( point.entry, id );
    BOOST_CHECK_NE( point.source, 1u );
    num_used += (point.point.status == MakeDrfCalc::PeakPoint::Status::Used);
  }
  BOOST_CHECK_EQUAL( num_used, 8u );
}//BOOST_AUTO_TEST_CASE( unusable_sources )


BOOST_AUTO_TEST_CASE( background_peak_fit )
{
  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" );
  const SandiaDecay::Nuclide * const co60 = nuclide( "Co60" );
  const PeakFitUtils::CoarseResolutionType high_res = PeakFitUtils::CoarseResolutionType::High;

  // The source spectrum: strong peaks, whose shapes the background fit holds
  const shared_ptr<SpecUtils::Measurement> fore
           = make_spectrum( 600.0f, 50.0, { {661.66, 0.8, 5.0E4}, {1173.23, 1.0, 2.0E4}, {1332.49, 1.05, 1.8E4} } );
  const shared_ptr<PeakDef> cs_peak = make_roi_peak( cs137, 661.66, 0.8, 5.0E4, 654.0, 670.0, fore );
  const shared_ptr<PeakDef> co_peak = make_roi_peak( co60, 1173.23, 1.0, 2.0E4, 1165.0, 1182.0, fore );
  const vector<shared_ptr<const PeakDef>> source_peaks{ cs_peak, co_peak };

  // A background with a Cs137 peak (contamination, say), and nothing at 1173 keV
  const shared_ptr<SpecUtils::Measurement> back = make_spectrum( 3600.0f, 20.0, { {661.66, 0.8, 800.0} } );

  vector<Workspace::BackgroundPeakFit> fits
                   = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, back, high_res, 2.0 );
  BOOST_REQUIRE_EQUAL( fits.size(), 2u );

  BOOST_CHECK_CLOSE( fits[0].energy, cs_peak->gammaParticleEnergy(), 1.0E-6 );
  BOOST_CHECK_EQUAL( fits[0].nuclide, "Cs137" );
  BOOST_CHECK_MESSAGE( fits[0].error.empty(), fits[0].error );
  BOOST_REQUIRE( fits[0].peak );
  BOOST_CHECK_CLOSE( fits[0].area, 800.0, 2.0 );
  BOOST_CHECK_GT( fits[0].areaUncert, 0.0 );
  BOOST_CHECK_GT( fits[0].significance, 10.0 );
  BOOST_CHECK( fits[0].kept );
  // The peak has the source peak's shape and assignment, and the background's area.  It is a
  //  clear one, so its position was fit: where the source peak is.
  BOOST_CHECK_SMALL( fits[0].peak->mean() - cs_peak->mean(), 0.02 );
  BOOST_CHECK_SMALL( fits[0].meanShift, 0.02 );
  BOOST_CHECK_CLOSE( fits[0].peak->sigma(), cs_peak->sigma(), 1.0E-9 );
  BOOST_CHECK( fits[0].peak->parentNuclide() == cs137 );
  BOOST_CHECK( fits[0].peak->nuclearTransition() == cs_peak->nuclearTransition() );
  BOOST_CHECK( fits[0].peak->continuum() != cs_peak->continuum() );
  BOOST_CHECK_EQUAL( fits[0].peak->fitFor( PeakDef::Mean ), cs_peak->fitFor( PeakDef::Mean ) );

  BOOST_CHECK_EQUAL( fits[1].nuclide, "Co60" );
  BOOST_CHECK_MESSAGE( fits[1].error.empty(), fits[1].error );
  BOOST_REQUIRE( fits[1].peak );
  BOOST_CHECK_SMALL( fits[1].area, 15.0 );
  BOOST_CHECK_LT( fits[1].significance, 2.0 );
  BOOST_CHECK( !fits[1].kept );

  // The source peaks themselves are untouched
  BOOST_CHECK_CLOSE( cs_peak->amplitude(), 5.0E4, 1.0E-9 );

  BOOST_CHECK_EQUAL( fits[1].meanShift, 0.0 );  //not a clear peak: left where the source peak is

  // A higher bar for subtracting
  fits = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, back, high_res, 1000.0 );
  BOOST_CHECK( !fits[0].kept );
  BOOST_CHECK_CLOSE( fits[0].area, 800.0, 2.0 );

  // A background taken with a calibration that had drifted: its peak is 0.3 keV (three eighths of
  //  a sigma) from the source's.  Held there the shape would cut into it; it is found instead.
  {
    const shared_ptr<SpecUtils::Measurement> shifted = make_spectrum( 3600.0f, 20.0, { {661.96, 0.8, 800.0} } );
    const vector<Workspace::BackgroundPeakFit> shifted_fits
                   = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, shifted, high_res, 2.0 );
    BOOST_REQUIRE_EQUAL( shifted_fits.size(), 2u );
    BOOST_REQUIRE( shifted_fits[0].peak );
    BOOST_CHECK( shifted_fits[0].kept );
    BOOST_CHECK_CLOSE( shifted_fits[0].area, 800.0, 2.0 );
    BOOST_CHECK_CLOSE( shifted_fits[0].meanShift, 0.3, 10.0 );
    BOOST_CHECK_CLOSE( shifted_fits[0].peak->sigma(), cs_peak->sigma(), 1.0E-6 );
    BOOST_CHECK_EQUAL( shifted_fits[0].peak->fitFor( PeakDef::Mean ), cs_peak->fitFor( PeakDef::Mean ) );
    BOOST_CHECK_CLOSE( shifted_fits[0].energy, cs_peak->gammaParticleEnergy(), 1.0E-6 );
  }

  // Two source peaks that share a ROI are fit together; a neighbor that is no source's is held too
  const shared_ptr<SpecUtils::Measurement> doublet_fore
        = make_spectrum( 600.0f, 50.0, { {1173.23, 1.0, 2.0E4}, {1178.0, 1.0, 1.0E4}, {1185.0, 1.0, 5.0E3} } );
  const shared_ptr<PeakDef> first = make_roi_peak( co60, 1173.23, 1.0, 2.0E4, 1165.0, 1194.0, doublet_fore );
  const shared_ptr<PeakDef> second = make_shared<PeakDef>( 1178.0, 1.0, 1.0E4 );
  second->setContinuum( first->continuum() );
  const shared_ptr<PeakDef> neighbor = make_shared<PeakDef>( 1185.0, 1.0, 5.0E3 );
  neighbor->setContinuum( first->continuum() );

  const shared_ptr<SpecUtils::Measurement> doublet_back
        = make_spectrum( 3600.0f, 20.0, { {1173.23, 1.0, 600.0}, {1178.0, 1.0, 300.0}, {1185.0, 1.0, 900.0} } );
  fits = Workspace::fitBackgroundPeaks( { first, second }, { first, second, neighbor }, doublet_back, high_res, 2.0 );
  BOOST_REQUIRE_EQUAL( fits.size(), 2u );
  BOOST_CHECK_MESSAGE( fits[0].error.empty(), fits[0].error );
  BOOST_CHECK_MESSAGE( fits[1].error.empty(), fits[1].error );
  BOOST_CHECK_CLOSE( fits[0].area, 600.0, 4.0 );
  BOOST_CHECK_CLOSE( fits[1].area, 300.0, 6.0 );
  BOOST_CHECK( fits[0].kept && fits[1].kept );
  BOOST_REQUIRE( fits[0].peak && fits[1].peak );
  BOOST_CHECK( fits[0].peak->continuum() == fits[1].peak->continuum() );

  // A background with fewer counts than a channel each: still a sensible answer
  const shared_ptr<SpecUtils::Measurement> sparse = make_spectrum( 600.0f, 0.05 );
  fits = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, sparse, high_res, 2.0 );
  BOOST_REQUIRE_EQUAL( fits.size(), 2u );
  for( const Workspace::BackgroundPeakFit &fit : fits )
  {
    BOOST_CHECK( !fit.kept );
    BOOST_CHECK_SMALL( fit.area, 5.0 );
  }

  // Nothing to fit in, or with
  fits = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, nullptr, high_res, 2.0 );
  BOOST_REQUIRE_EQUAL( fits.size(), 2u );
  BOOST_CHECK( !fits[0].peak && !fits[0].kept && !fits[0].error.empty() );
  BOOST_CHECK( Workspace::fitBackgroundPeaks( {}, source_peaks, back, high_res, 2.0 ).empty() );

  // A source peak with no ROI can not be placed
  const shared_ptr<const PeakDef> no_roi = make_peak( cs137, 661.66, 0.8, 5.0E4 );
  fits = Workspace::fitBackgroundPeaks( { no_roi }, { no_roi }, back, high_res, 2.0 );
  BOOST_REQUIRE_EQUAL( fits.size(), 1u );
  BOOST_CHECK( !fits[0].peak && !fits[0].kept );
  BOOST_CHECK( !fits[0].error.empty() );


  // In the workspace: a kept background peak is subtracted from the source peak, at the rate of
  //  its spectrum; one that was not kept is not
  Workspace ws;
  ws.setGeometry( disk_geometry() );

  Workspace::Background background;
  background.key = "background";
  background.spectrum = back;
  background.liveTime = 3600.0;
  const int back_id = ws.addBackground( background );

  Workspace::Entry entry;
  entry.key = "source";
  entry.fileName = "source.n42";
  entry.spectrum = fore;
  entry.liveTime = entry.realTime = 600.0;
  entry.startTime = when( "2023-06-16T13:35:36" );
  entry.peaks = { cs_peak, co_peak };
  entry.sources = { make_source( "Cs137", 20.0*PhysicalUnits::cm ), make_source( "Co60", 20.0*PhysicalUnits::cm ) };
  entry.backgroundId = back_id;
  entry.backgroundFits = Workspace::fitBackgroundPeaks( source_peaks, source_peaks, back, high_res, 2.0 );
  const int id = ws.addOrReplaceEntry( entry );

  // Another entry with the same background and its own Cs137 peak, for which the bar for
  //  subtracting was set higher than the background peak clears: what was fit for one entry is
  //  that entry's - the first still has its background taken out, and this one does not.
  const shared_ptr<PeakDef> other_cs_peak = make_roi_peak( cs137, 661.66, 0.8, 3.0E4, 654.0, 670.0, fore );
  Workspace::Entry other_entry = entry;
  other_entry.key = "another source";
  other_entry.fileName = "another.n42";
  other_entry.peaks = { other_cs_peak };
  other_entry.sources = { make_source( "Cs137", 10.0*PhysicalUnits::cm ) };
  other_entry.backgroundFits = Workspace::fitBackgroundPeaks( { other_cs_peak }, { other_cs_peak }, back, high_res, 1000.0 );
  BOOST_REQUIRE_EQUAL( other_entry.backgroundFits.size(), 1u );
  BOOST_CHECK( !other_entry.backgroundFits[0].kept );
  const int other_id = ws.addOrReplaceEntry( other_entry );
  BOOST_CHECK_EQUAL( ws.backgrounds().size(), 1u );
  BOOST_CHECK_EQUAL( ws.entry( id )->backgroundFits.size(), 2u );
  BOOST_CHECK_EQUAL( ws.entry( other_id )->backgroundFits.size(), 1u );

  Workspace::Computed computed = ws.compute( false );
  BOOST_REQUIRE_EQUAL( computed.points.size(), 3u );
  for( const Workspace::Point &point : computed.points )
  {
    BOOST_REQUIRE( point.point.status == MakeDrfCalc::PeakPoint::Status::Used );
    if( point.entry == other_id )
    {
      BOOST_CHECK_CLOSE( point.point.energy, 661.66, 0.01 );
      BOOST_CHECK_CLOSE( point.point.peakArea, 3.0E4, 1.0E-6 );
      BOOST_CHECK_EQUAL( point.point.bkgLiveTime, 0.0 );
    }else if( fabs( point.point.energy - 661.66 ) < 0.1 )
    {
      BOOST_CHECK_EQUAL( point.entry, id );
      BOOST_CHECK_CLOSE( point.point.peakArea, 5.0E4 - 800.0*600.0/3600.0, 0.02 );
      BOOST_CHECK_CLOSE( point.point.bkgLiveTime, 3600.0, 1.0E-9 );
      BOOST_CHECK_CLOSE( point.point.bkgArea, 800.0, 2.0 );
    }else
    {
      BOOST_CHECK_CLOSE( point.point.peakArea, 2.0E4, 1.0E-6 );
      BOOST_CHECK_EQUAL( point.point.bkgLiveTime, 0.0 );
    }
  }//for( loop over points )

  // The first entry added again with its 661 keV peak no longer a source's (assigned to
  //  something else, say): what was fit in the background for it went with the entry it was for
  const shared_ptr<PeakDef> unassigned = make_shared<PeakDef>( 661.66, 0.8, 5.0E4 );
  Workspace::Entry reassigned = entry;
  reassigned.peaks = { unassigned, co_peak };
  reassigned.sources = { make_source( "Co60", 20.0*PhysicalUnits::cm ) };
  reassigned.backgroundFits = Workspace::fitBackgroundPeaks( { co_peak }, { co_peak }, back, high_res, 2.0 );
  BOOST_CHECK_EQUAL( ws.addOrReplaceEntry( reassigned ), id );
  computed = ws.compute( false );
  BOOST_REQUIRE_EQUAL( computed.points.size(), 2u );
  for( const Workspace::Point &point : computed.points )
  {
    BOOST_CHECK_CLOSE( point.point.energy, (point.entry == id) ? 1173.23 : 661.66, 0.01 );
    BOOST_CHECK_EQUAL( point.point.bkgLiveTime, 0.0 );
  }

  BOOST_CHECK( ws.removeEntry( other_id ) );
  ws.addOrReplaceEntry( entry );
  computed = ws.compute( false );
  BOOST_REQUIRE_EQUAL( computed.points.size(), 2u );

  // With no background, nothing is subtracted
  entry.backgroundId = -1;
  ws.addOrReplaceEntry( entry );
  BOOST_CHECK( ws.backgrounds().empty() );  //nothing uses it any more
  computed = ws.compute( false );
  for( const Workspace::Point &point : computed.points )
    BOOST_CHECK_CLOSE( point.point.peakArea, entry.peaks.at( point.peak )->amplitude(), 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( background_peak_fit )


BOOST_AUTO_TEST_CASE( save_and_load )
{
  set_data_dir();

  for( const bool full_geometry : { false, true } )
  {
    BOOST_TEST_CONTEXT( (full_geometry ? "full geometry" : "diameter only") )
    {
      Workspace ws;
      ws.setGeometry( full_geometry ? hpge_geometry() : disk_geometry() );

      const int far_id = ws.addOrReplaceEntry( make_entry( "at 20 cm", 20.0*PhysicalUnits::cm ) );
      const int near_id = ws.addOrReplaceEntry( make_entry( "at 5 cm", 5.0*PhysicalUnits::cm ) );
      set_truth_areas( ws, far_id );
      set_truth_areas( ws, near_id );

      // The near spectrum has a background, with Cs137 in it; and one source is told another way
      {
        Workspace::Entry near_entry = *ws.entry( near_id );
        near_entry.sources[1].activityUncert = 0.03;  //"3 %"
        near_entry.sources[1].activityUncertIsFraction = true;
        near_entry.sources[1].referenceTime = when( "2012-05-18T12:30:00" );
        near_entry.sources[1].referenceHasTimeOfDay = true;
        near_entry.sources[1].shieldMaterial = "Al";
        near_entry.sources[1].shieldThickness = 1.5*PhysicalUnits::mm;
        near_entry.sources[2].ageAtReference = 2.5*PhysicalUnits::year;
        near_entry.sources[2].shieldAtomicNumber = 26.0;
        near_entry.sources[2].shieldArealDensity = 0.75*PhysicalUnits::gram/PhysicalUnits::cm2;

        Workspace::Background background;
        background.key = "the background";
        background.fileName = "background.n42";
        background.sampleNumbers = "1";
        background.spectrum = make_spectrum( 2000.0f, 5.0, { {661.66, 0.8, 400.0} } );
        background.liveTime = 2000.0;

        Workspace::BackgroundPeakFit bkg_fit;
        bkg_fit.energy = 661.657;
        bkg_fit.nuclide = "Cs137";
        bkg_fit.area = 400.0;
        bkg_fit.areaUncert = 25.0;
        bkg_fit.significance = 16.0;
        bkg_fit.kept = true;
        const shared_ptr<PeakDef> bkg_peak = make_shared<PeakDef>( *make_peak( nuclide("Cs137"), 661.66, 0.8, 400.0 ) );
        bkg_peak->setAmplitudeUncert( 25.0 );
        bkg_fit.peak = bkg_peak;

        near_entry.backgroundId = ws.addBackground( background );
        near_entry.backgroundFits = { bkg_fit };
        ws.addOrReplaceEntry( near_entry );
      }

      Workspace::FitOptions options;
      options.efficiencyTerms = 4;
      options.efficiencyInMeV = false;
      options.airAttenuation = false;
      options.fwhmForm = DetectorPeakResponse::kSqrtPolynomial;
      options.sqrtTerms = 2;
      options.excludedPoints.push_back( { far_id, 121.78 } );
      options.excludedPoints.push_back( { near_id, 1408.01 } );

      const Workspace::Fit before = ws.fit( options );
      BOOST_CHECK_EQUAL( before.numFitPoints, 18u );
      BOOST_CHECK_EQUAL( before.numOtherPoints, 2u );

      const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "Round trip", "a test" );
      BOOST_REQUIRE( drf && drf->isValid() );

      string n42;
      const shared_ptr<SpecMeas> file = characterization_file( ws, drf, &n42 );

      // The Cs137 source was described the same for both spectra, so is one item; the other two
      //  were not, so are two each.  Each spectrum has the state of its three.
      BOOST_CHECK_EQUAL( file->radItems().size(), 5u );
      BOOST_CHECK_EQUAL( file->radItemStates().size(), 2u );
      for( const pair<const int,vector<SpecMeas::RadItemState>> &sample_states : file->radItemStates() )
        BOOST_CHECK_EQUAL( sample_states.second.size(), 3u );
      BOOST_CHECK_EQUAL( xml_elements( n42, "RadItemInformation" ).size(), 5u );
      BOOST_CHECK_EQUAL( xml_elements( n42, "RadItemState" ).size(), 6u );
      BOOST_CHECK( n42.find( "<IntrinsicFullEnergyPeakEfficiencyCalibration" ) != string::npos );
      BOOST_CHECK( n42.find( "<FWHMCalibration" ) != string::npos );

      const MakeDrfCalc::CalFileContents contents = MakeDrfCalc::parseCalFile( *file );
      BOOST_CHECK( contents.sourcesFromItems );
      BOOST_CHECK( contents.warnings.empty() );
      BOOST_REQUIRE( contents.airAttenuation.has_value() );
      BOOST_CHECK( !(*contents.airAttenuation) );
      BOOST_REQUIRE_EQUAL( contents.samples.size(), 3u );
      BOOST_REQUIRE( contents.drf );

      Workspace loaded;
      loaded.setGeometry( disk_geometry() );  //replaced below; loading leaves the geometry to the caller
      const std::uint64_t epoch_before = loaded.epoch();
      const vector<string> warnings = loaded.loadCalFile( contents, "file-uuid", "saved.n42" );
      BOOST_CHECK_MESSAGE( warnings.empty(), "Unexpected warning: " << (warnings.empty() ? string() : warnings.front()) );
      BOOST_CHECK_NE( loaded.epoch(), epoch_before );
      BOOST_CHECK( !loaded.geometry().defined() );

      Workspace::Geometry geom;
      geom.descriptor = contents.drf->monteCarloGeometry();
      BOOST_CHECK_EQUAL( static_cast<bool>(geom.descriptor), full_geometry );
      if( !geom.descriptor )
      {
        geom.diameter = contents.drf->detectorDiameter();
        geom.setback = contents.drf->detectorSetback();
      }
      geom.efficiencyMultiple = contents.drf->efficiencyMultiple();
      loaded.setGeometry( geom );

      // The entries, with their sources as they were given
      BOOST_REQUIRE_EQUAL( loaded.entries().size(), 2u );
      BOOST_REQUIRE_EQUAL( loaded.backgrounds().size(), 1u );
      for( size_t i = 0; i < 2; ++i )
      {
        const Workspace::Entry &was = ws.entries()[i], &is = loaded.entries()[i];
        BOOST_CHECK_EQUAL( is.fileName, "saved.n42" );
        BOOST_CHECK_CLOSE( is.liveTime, was.liveTime, 1.0E-5 );
        BOOST_CHECK( is.startTime == was.startTime );
        BOOST_CHECK_EQUAL( is.peaks.size(), was.peaks.size() );
        BOOST_CHECK_EQUAL( (is.backgroundId >= 0), (was.backgroundId >= 0) );
        BOOST_CHECK_EQUAL( is.backgroundFits.size(), was.backgroundFits.size() );
        BOOST_REQUIRE_EQUAL( is.sources.size(), was.sources.size() );
        for( size_t j = 0; j < was.sources.size(); ++j )
        {
          const Workspace::SourceSpec &a = was.sources[j], &b = is.sources[j];
          BOOST_CHECK( a.nuclide == b.nuclide );
          BOOST_CHECK_EQUAL( a.activity, b.activity );
          BOOST_CHECK_CLOSE( a.activityUncert, b.activityUncert, 1.0E-12 );
          BOOST_CHECK_EQUAL( a.activityUncertIsFraction, b.activityUncertIsFraction );
          BOOST_CHECK_EQUAL( a.coverageFactor, b.coverageFactor );
          BOOST_CHECK( a.referenceTime == b.referenceTime );
          BOOST_CHECK_EQUAL( a.referenceHasTimeOfDay, b.referenceHasTimeOfDay );
          BOOST_CHECK_EQUAL( a.ageAtReference, b.ageAtReference );
          BOOST_CHECK_CLOSE( a.distance, b.distance, 1.0E-12 );
          BOOST_CHECK_CLOSE( a.distanceUncert, b.distanceUncert, 1.0E-12 );
          BOOST_CHECK_EQUAL( a.shieldMaterial, b.shieldMaterial );
          BOOST_CHECK_CLOSE( a.shieldThickness + 1.0, b.shieldThickness + 1.0, 1.0E-12 );
          BOOST_CHECK_EQUAL( a.shieldAtomicNumber, b.shieldAtomicNumber );
          BOOST_CHECK_CLOSE( a.shieldArealDensity + 1.0, b.shieldArealDensity + 1.0, 1.0E-12 );
          BOOST_CHECK_EQUAL( a.note, b.note );
        }//for( loop over sources )
      }//for( loop over entries )

      // The fit options, and with them the same fit
      const Workspace::FitOptions &restored = loaded.fitOptions();
      BOOST_CHECK_EQUAL( restored.efficiencyTerms, 4 );
      BOOST_CHECK( !restored.efficiencyInMeV );
      BOOST_CHECK( !restored.airAttenuation );
      BOOST_CHECK( restored.fwhmForm == DetectorPeakResponse::kSqrtPolynomial );
      BOOST_CHECK_EQUAL( restored.sqrtTerms, 2 );
      BOOST_CHECK( restored.excludedEntries.empty() );
      BOOST_CHECK_EQUAL( restored.excludedPoints.size(), 2u );

      bool refit = false;
      const Workspace::Fit &after = loaded.currentFit( &refit );
      BOOST_CHECK( refit );
      BOOST_CHECK_EQUAL( after.numFitPoints, before.numFitPoints );
      BOOST_CHECK_EQUAL( after.numOtherPoints, before.numOtherPoints );
      BOOST_REQUIRE_EQUAL( after.results.eff.coefs.size(), before.results.eff.coefs.size() );
      for( const double energy : { 100.0, 250.0, 661.66, 1000.0, 1400.0 } )
      {
        const double was = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy), before.results.eff.coefs );
        const double is = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy), after.results.eff.coefs );
        BOOST_CHECK_CLOSE( is, was, 1.0E-4 );  //1E-6, as a fraction
      }
      BOOST_CHECK_CLOSE( after.results.eff.chi2 + 1.0, before.results.eff.chi2 + 1.0, 1.0E-3 );
      BOOST_REQUIRE_EQUAL( after.results.fwhm.coefs.size(), before.results.fwhm.coefs.size() );
      for( size_t i = 0; i < before.results.fwhm.coefs.size(); ++i )
        BOOST_CHECK_CLOSE( after.results.fwhm.coefs[i], before.results.fwhm.coefs[i], 1.0E-2 );

      // Saved again, the record of the sources is the same, text for text
      const shared_ptr<DetectorPeakResponse> drf_again = loaded.assembleDrf( "Round trip", "a test" );
      string n42_again;
      characterization_file( loaded, drf_again, &n42_again );
      BOOST_CHECK( xml_elements( n42_again, "RadItemInformation" ) == xml_elements( n42, "RadItemInformation" ) );
      BOOST_CHECK( xml_elements( n42_again, "RadItemState" ) == xml_elements( n42, "RadItemState" ) );

      // ...as it is when the file itself is written again (what SpecUtils reads of where an item
      //  was, and writes back, does not add to it)
      std::stringstream rewritten;
      BOOST_REQUIRE( file->write_2012_N42( rewritten ) );
      BOOST_CHECK( xml_elements( rewritten.str(), "RadItemInformation" ) == xml_elements( n42, "RadItemInformation" ) );
      BOOST_CHECK( xml_elements( rewritten.str(), "RadItemState" ) == xml_elements( n42, "RadItemState" ) );

      // An entry with every point left out comes back as left out
      Workspace::FitOptions only_far;
      only_far.efficiencyTerms = 4;
      only_far.excludedEntries = { near_id };
      ws.fit( only_far );
      const shared_ptr<SpecMeas> far_file = characterization_file( ws, ws.assembleDrf( "Far only", "" ) );
      Workspace far_loaded;
      far_loaded.loadCalFile( MakeDrfCalc::parseCalFile( *far_file ), "far-uuid", "far.n42" );
      BOOST_REQUIRE_EQUAL( far_loaded.entries().size(), 2u );
      BOOST_CHECK_EQUAL( far_loaded.fitOptions().excludedEntries.size(), 1u );
      BOOST_CHECK( far_loaded.fitOptions().excludedPoints.empty() );
      BOOST_CHECK( far_loaded.fitOptions().airAttenuation );
      far_loaded.setGeometry( geom );
      BOOST_CHECK_EQUAL( far_loaded.currentFit().numFitPoints, 10u );
      BOOST_CHECK_EQUAL( far_loaded.currentFit().numOtherPoints, 10u );
    }//BOOST_TEST_CONTEXT
  }//for( const bool full_geometry : { false, true } )

  // A source that can not be used as it is described - and a spectrum with no start time of its
  //  own, given one - come back as they were: its peaks are candidates still, and give their
  //  points once the source is corrected.
  {
    Workspace ws;
    ws.setGeometry( disk_geometry() );
    const int id = ws.addOrReplaceEntry( make_entry( "with a problem", 20.0*PhysicalUnits::cm ) );
    set_truth_areas( ws, id );

    Workspace::Entry entry = *ws.entry( id );
    const SpecUtils::time_point_t given_start = entry.startTime;
    const shared_ptr<SpecUtils::Measurement> undated = make_shared<SpecUtils::Measurement>( *entry.spectrum );
    undated->set_start_time( SpecUtils::time_point_t{} );
    entry.spectrum = undated;
    entry.sources[1].referenceTime = when( "2030-01-01T00:00:00" );  //Co60: after the measurement
    ws.addOrReplaceEntry( entry );

    Workspace::FitOptions options;
    options.efficiencyTerms = 3;
    const Workspace::Fit before = ws.fit( options );
    BOOST_CHECK_EQUAL( before.numFitPoints, 8u );  //the Co60 peaks give none

    const shared_ptr<SpecMeas> file = characterization_file( ws, ws.assembleDrf( "With a problem", "" ) );
    BOOST_REQUIRE_EQUAL( file->num_measurements(), 1u );
    BOOST_CHECK( file->measurements()[0]->start_time() == given_start );

    Workspace loaded;
    const vector<string> warnings = loaded.loadCalFile( MakeDrfCalc::parseCalFile( *file ), "uuid", "problem.n42" );
    BOOST_CHECK( warnings.empty() );
    loaded.setGeometry( disk_geometry() );
    BOOST_REQUIRE_EQUAL( loaded.entries().size(), 1u );
    BOOST_CHECK( loaded.entries()[0].startTime == given_start );
    BOOST_CHECK( loaded.fitOptions().excludedPoints.empty() );
    BOOST_CHECK_EQUAL( loaded.currentFit().numFitPoints, 8u );
    BOOST_CHECK( !loaded.currentFit().computed.sources.at(0).at(1).error.empty() );

    // Corrected, the source's peaks give their points
    vector<Workspace::SourceSpec> sources = loaded.entries()[0].sources;
    sources[1].referenceTime = when( "2012-05-18T00:00:00" );
    BOOST_REQUIRE( loaded.setSources( loaded.entries()[0].id, sources ) );
    BOOST_CHECK_EQUAL( loaded.currentFit().numFitPoints, 10u );
  }

  // The background peaks of a doublet - near enough each other to be taken for one - are both kept,
  //  and each is subtracted once when the file is loaded again.
  {
    const SandiaDecay::Nuclide * const ba133 = nuclide( "Ba133" );
    Workspace ws;
    ws.setGeometry( disk_geometry() );

    Workspace::Entry entry;
    entry.key = "doublet";
    entry.fileName = "doublet.n42";
    entry.sampleNumbers = "1";
    entry.spectrum = make_spectrum( static_cast<float>(sm_live_time), 10.0 );
    entry.liveTime = entry.realTime = sm_live_time;
    entry.startTime = when( "2023-06-16T13:35:36" );
    entry.sources.push_back( make_source( "Ba133", 20.0*PhysicalUnits::cm ) );
    for( const double energy : { 79.61, 81.00, 276.40, 302.85, 356.01, 383.85 } )
      entry.peaks.push_back( make_peak( ba133, energy, 3.0, 5.0E4 ) );  //a low resolution detector

    Workspace::Background background;
    background.key = "doublet background";
    background.fileName = "background.n42";
    background.sampleNumbers = "1";
    background.spectrum = make_spectrum( 2000.0f, 5.0 );
    background.liveTime = 2000.0;
    for( size_t i = 0; i < 2; ++i )
    {
      Workspace::BackgroundPeakFit bkg_fit;
      bkg_fit.energy = entry.peaks[i]->gammaParticleEnergy();
      bkg_fit.nuclide = "Ba133";
      bkg_fit.area = (i ? 900.0 : 400.0);
      bkg_fit.areaUncert = 40.0;
      bkg_fit.significance = bkg_fit.area / bkg_fit.areaUncert;
      bkg_fit.kept = true;
      const shared_ptr<PeakDef> bkg_peak = make_shared<PeakDef>( *entry.peaks[i] );
      bkg_peak->setAmplitude( bkg_fit.area );
      bkg_peak->setAmplitudeUncert( bkg_fit.areaUncert );
      bkg_fit.peak = bkg_peak;
      entry.backgroundFits.push_back( bkg_fit );
    }
    entry.backgroundId = ws.addBackground( background );
    ws.addOrReplaceEntry( entry );

    Workspace::FitOptions options;
    options.efficiencyTerms = 3;
    const Workspace::Fit before = ws.fit( options );

    string n42;
    const shared_ptr<SpecMeas> file = characterization_file( ws, ws.assembleDrf( "Doublet", "" ), &n42 );
    Workspace loaded;
    loaded.loadCalFile( MakeDrfCalc::parseCalFile( *file ), "uuid", "doublet.n42" );
    loaded.setGeometry( disk_geometry() );
    BOOST_REQUIRE_EQUAL( loaded.entries().size(), 1u );
    BOOST_REQUIRE_EQUAL( loaded.entries()[0].backgroundFits.size(), 2u );
    BOOST_CHECK_CLOSE( loaded.entries()[0].backgroundFits[0].area + loaded.entries()[0].backgroundFits[1].area, 1300.0, 1.0E-3 );

    const Workspace::Fit &after = loaded.currentFit();
    BOOST_REQUIRE_EQUAL( after.computed.points.size(), before.computed.points.size() );
    for( size_t i = 0; i < before.computed.points.size(); ++i )
    {
      BOOST_CHECK_CLOSE( after.computed.points[i].point.bkgArea, before.computed.points[i].point.bkgArea, 1.0E-3 );
      BOOST_CHECK_CLOSE( after.computed.points[i].point.measured.efficiency,
                         before.computed.points[i].point.measured.efficiency, 1.0E-4 );
    }
  }

  // A file that is not a characterization leaves the workspace as it was
  Workspace ws;
  ws.setGeometry( disk_geometry() );
  ws.addOrReplaceEntry( make_entry( "kept", 20.0*PhysicalUnits::cm ) );
  const std::uint64_t epoch = ws.epoch();
  MakeDrfCalc::CalFileContents nothing;
  BOOST_CHECK_THROW( ws.loadCalFile( nothing, "uuid", "empty.n42" ), std::runtime_error );
  BOOST_CHECK_EQUAL( ws.entries().size(), 1u );
  BOOST_CHECK_EQUAL( ws.epoch(), epoch );
  BOOST_CHECK( ws.geometry().defined() );
}//BOOST_AUTO_TEST_CASE( save_and_load )


BOOST_AUTO_TEST_CASE( held_sources )
{
  set_data_dir();

  // A file as Make Detector Response saves it when an impurity peak was assigned a nuclide, but
  //  not used: the default source it made for that nuclide is recorded, though its fit left it
  //  out.  Here an Eu152m source, of an activity never entered (a thousand times the others), whose
  //  121.8, 344.3 and 963.4 keV lines would add to the Eu152 peaks, were it fit with.
  const SandiaDecay::Nuclide * const eu152m = nuclide( "Eu152m" );
  const double distance = 20.0*PhysicalUnits::cm;

  Workspace ws;
  ws.setGeometry( disk_geometry() );
  const int id = ws.addOrReplaceEntry( make_entry( "with an impurity", distance ) );
  set_truth_areas( ws, id );
  const shared_ptr<PeakDef> impurity = make_shared<PeakDef>( *make_peak( eu152m, 841.6, 0.85, 300.0 ) );
  impurity->setUseForDrfIntrinsicEffFit( false );
  const double impurity_energy = MakeDrfCalc::peakGammaEnergy( *impurity );
  {
    Workspace::Entry entry = *ws.entry( id );
    entry.peaks.push_back( impurity );
    ws.addOrReplaceEntry( entry );
  }

  Workspace::FitOptions options;
  options.efficiencyTerms = 3;
  const Workspace::Fit before = ws.fit( options );
  BOOST_REQUIRE_EQUAL( before.numFitPoints, 10u );

  Workspace::SourceSpec placeholder;
  placeholder.nuclide = eu152m;
  placeholder.activity = 1000.0 * 370.3E3 * PhysicalUnits::bq;  //no date: the activity at the measurement
  placeholder.distance = distance;

  MakeDrfCalc::CalFileInput input = ws.calFileInput( ws.assembleDrf( "Impurity", "" ) );
  BOOST_REQUIRE_EQUAL( input.samples.size(), 1u );
  {
    MakeDrfCalc::CalFileSource source;
    source.spec = placeholder;
    source.peaksNotFitTo = { impurity_energy };
    input.samples[0].sources.push_back( source );
  }

  const auto reread = []( const MakeDrfCalc::CalFileInput &in ) -> shared_ptr<SpecMeas> {
    const shared_ptr<SpecMeas> file = MakeDrfCalc::assembleCalFile( in );
    BOOST_REQUIRE( file );
    std::stringstream strm;
    BOOST_REQUIRE( file->write_2012_N42( strm ) );
    const shared_ptr<SpecMeas> answer = make_shared<SpecMeas>();
    BOOST_REQUIRE( answer->load_from_N42( strm ) );
    return answer;
  };

  // Loaded, the source is held, with a warning, and the fit is the one it was saved with
  Workspace loaded;
  const vector<string> warnings = loaded.loadCalFile( MakeDrfCalc::parseCalFile( *reread( input ) ), "uuid", "impurity.n42" );
  loaded.setGeometry( disk_geometry() );
  BOOST_REQUIRE_EQUAL( warnings.size(), 1u );
  BOOST_CHECK( warnings[0].find( "Eu152m" ) != string::npos );
  BOOST_REQUIRE_EQUAL( loaded.entries().size(), 1u );
  const Workspace::Entry &entry = loaded.entries()[0];
  BOOST_CHECK_EQUAL( entry.sources.size(), 3u );
  BOOST_REQUIRE_EQUAL( entry.heldSources.size(), 1u );
  BOOST_CHECK( entry.heldSources[0].spec.nuclide == eu152m );
  BOOST_CHECK_CLOSE( entry.heldSources[0].spec.activity, placeholder.activity, 1.0E-6 );
  BOOST_CHECK( loaded.fitOptions().excludedPoints.empty() );

  const Workspace::Fit &after = loaded.currentFit();
  BOOST_CHECK_EQUAL( after.numFitPoints, before.numFitPoints );
  BOOST_CHECK_EQUAL( after.numOtherPoints, before.numOtherPoints );
  BOOST_CHECK_CLOSE( after.results.eff.chi2 + 1.0, before.results.eff.chi2 + 1.0, 1.0E-3 );
  for( const double energy : { 121.78, 344.28, 964.06 } )
  {
    const double was = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy), before.results.eff.coefs );
    const double is = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( static_cast<float>(energy), after.results.eff.coefs );
    BOOST_CHECK_CLOSE( is, was, 1.0E-3 );  //1E-5, as a fraction: the file's float precision
  }

  // Saved again, it is in the file as it was; loaded again, it is held again
  const MakeDrfCalc::CalFileInput again = loaded.calFileInput( loaded.assembleDrf( "Impurity", "" ) );
  BOOST_REQUIRE_EQUAL( again.samples.size(), 1u );
  BOOST_REQUIRE_EQUAL( again.samples[0].sources.size(), 4u );
  const MakeDrfCalc::CalFileSource &kept = again.samples[0].sources[3];
  BOOST_CHECK( kept.spec.nuclide == eu152m );
  BOOST_CHECK_CLOSE( kept.spec.activity, placeholder.activity, 1.0E-6 );
  BOOST_REQUIRE_EQUAL( kept.peaksNotFitTo.size(), 1u );
  BOOST_CHECK_CLOSE( kept.peaksNotFitTo[0], impurity_energy, 1.0E-6 );

  const MakeDrfCalc::CalFileContents contents = MakeDrfCalc::parseCalFile( *reread( again ) );
  BOOST_REQUIRE_EQUAL( contents.samples.size(), 1u );
  BOOST_CHECK_EQUAL( contents.samples[0].sources.size(), 4u );
  Workspace reloaded;
  BOOST_CHECK_EQUAL( reloaded.loadCalFile( contents, "uuid2", "again.n42" ).size(), 1u );
  BOOST_REQUIRE_EQUAL( reloaded.entries().size(), 1u );
  BOOST_CHECK_EQUAL( reloaded.entries()[0].heldSources.size(), 1u );

  // Unusable as recorded (its activity dated after the measurement), it is held all the same - loaded,
  //  it would leave out the Eu152 peaks its lines would add to - and the warning says so
  {
    MakeDrfCalc::CalFileInput unusable = input;
    unusable.samples[0].sources.back().spec.referenceTime = when( "2030-01-01T00:00:00" );
    Workspace unusable_ws;
    const vector<string> why = unusable_ws.loadCalFile( MakeDrfCalc::parseCalFile( *reread( unusable ) ),
                                                        "uuid3", "unusable.n42" );
    unusable_ws.setGeometry( disk_geometry() );
    BOOST_REQUIRE_EQUAL( why.size(), 1u );
    BOOST_CHECK( why[0].find( "can not be used as recorded" ) != string::npos );
    BOOST_REQUIRE_EQUAL( unusable_ws.entries().size(), 1u );
    BOOST_CHECK_EQUAL( unusable_ws.entries()[0].sources.size(), 3u );
    BOOST_CHECK_EQUAL( unusable_ws.entries()[0].heldSources.size(), 1u );
    BOOST_CHECK_EQUAL( unusable_ws.currentFit().numFitPoints, before.numFitPoints );
  }

  // Given as a source of the spectrum, it replaces the held one - and, at that activity, its lines
  //  take from the Eu152 peaks
  vector<Workspace::SourceSpec> sources = entry.sources;
  sources.push_back( placeholder );
  BOOST_REQUIRE( loaded.setSources( entry.id, sources ) );
  BOOST_CHECK( loaded.entries()[0].heldSources.empty() );
  BOOST_CHECK_EQUAL( loaded.calFileInput( loaded.assembleDrf( "With it", "" ) ).samples.at(0).sources.size(), 4u );

  const Workspace::Fit &with_it = loaded.currentFit();
  BOOST_CHECK_GT( with_it.results.eff.chi2, 100.0*(before.results.eff.chi2 + 1.0) );
}//BOOST_AUTO_TEST_CASE( held_sources )


BOOST_AUTO_TEST_CASE( peak_shape )
{
  set_data_dir();

  // Spectra whose peaks have a low-energy exponential tail (GaussExp), fit as plain Gaussians: two
  //  strong-peaked ones, and one whose only peak is too weak to say anything of its own shape.
  const double truth_skew = 1.3;
  const double flat = 60.0;
  const auto skewed_spectrum = [truth_skew, flat]( const vector<vector<double>> &peaks ) -> shared_ptr<SpecUtils::Measurement> {
    const shared_ptr<SpecUtils::Measurement> m = make_spectrum( static_cast<float>(sm_live_time), flat );
    const shared_ptr<const vector<float>> energies = m->channel_energies();
    BOOST_REQUIRE( energies && (energies->size() > m->num_gamma_channels()) );
    vector<double> added( m->num_gamma_channels(), 0.0 );
    for( const vector<double> &peak : peaks )
    {
      PeakDef shape( peak.at(0), peak.at(1), peak.at(2) );
      shape.setSkewType( PeakDef::GaussExp );
      shape.set_coefficient( truth_skew, PeakDef::SkewPar0 );
      shape.gauss_integral( &((*energies)[0]), &(added[0]), added.size() );
    }

    const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *m->gamma_counts() );
    for( size_t i = 0; i < added.size(); ++i )
      (*counts)[i] += static_cast<float>( added[i] );
    m->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );
    return m;
  };//skewed_spectrum lambda

  // A peak as a Gaussian fit of the skewed data has it: a ROI with room below for the tail
  const auto gaussian_fit = []( const SandiaDecay::Nuclide * const nuc, const double energy, const double sigma,
                                const double area, const shared_ptr<const SpecUtils::Measurement> &spectrum ){
    return make_roi_peak( nuc, energy, sigma, area, energy - 9.0*sigma, energy + 5.0*sigma, spectrum );
  };

  Workspace ws;
  ws.setGeometry( disk_geometry() );

  const SandiaDecay::Nuclide * const cs137 = nuclide( "Cs137" ), * const co60 = nuclide( "Co60" ), * const eu152 = nuclide( "Eu152" );

  Workspace::Entry strong_a;
  strong_a.key = "strong a";
  strong_a.fileName = "a.n42";
  strong_a.sampleNumbers = "1";
  strong_a.spectrum = skewed_spectrum( { {661.657, 0.8, 4.0E5}, {1173.228, 1.0, 2.0E5}, {1332.492, 1.05, 1.8E5} } );
  strong_a.liveTime = strong_a.realTime = sm_live_time;
  strong_a.startTime = when( "2023-06-16T13:35:36" );
  strong_a.sources = { make_source( "Cs137", 20.0*PhysicalUnits::cm ), make_source( "Co60", 20.0*PhysicalUnits::cm ) };
  strong_a.peaks = { gaussian_fit( cs137, 661.657, 0.8, 4.0E5, strong_a.spectrum ),
                     gaussian_fit( co60, 1173.228, 1.0, 2.0E5, strong_a.spectrum ),
                     gaussian_fit( co60, 1332.492, 1.05, 1.8E5, strong_a.spectrum ) };

  Workspace::Entry strong_b = strong_a;
  strong_b.key = "strong b";
  strong_b.fileName = "b.n42";
  strong_b.spectrum = skewed_spectrum( { {121.7817, 0.65, 5.0E5}, {344.2785, 0.72, 3.0E5}, {1408.006, 1.08, 1.5E5} } );
  strong_b.sources = { make_source( "Eu152", 20.0*PhysicalUnits::cm ) };
  strong_b.peaks = { gaussian_fit( eu152, 121.7817, 0.65, 5.0E5, strong_b.spectrum ),
                     gaussian_fit( eu152, 344.2785, 0.72, 3.0E5, strong_b.spectrum ),
                     gaussian_fit( eu152, 1408.006, 1.08, 1.5E5, strong_b.spectrum ) };

  Workspace::Entry weak = strong_a;
  weak.key = "weak";
  weak.fileName = "c.n42";
  weak.spectrum = skewed_spectrum( { {661.657, 0.8, 900.0} } );
  weak.sources = { make_source( "Cs137", 20.0*PhysicalUnits::cm ) };
  weak.peaks = { gaussian_fit( cs137, 661.657, 0.8, 900.0, weak.spectrum ) };

  const int id_a = ws.addOrReplaceEntry( strong_a );
  const int id_b = ws.addOrReplaceEntry( strong_b );
  const int id_weak = ws.addOrReplaceEntry( weak );
  BOOST_CHECK( !ws.peakShapePrefs() );

  // There has to be something to fit to
  BOOST_CHECK_THROW( Workspace().peakShapeJob( PeakDef::GaussExp, true, std::nullopt ), std::exception );

  // The shape is fit to the two strong spectra; every peak, the weak one's too, is refit with it
  const Workspace::PeakShapeJob job = ws.peakShapeJob( PeakDef::GaussExp, true, set<int>{ id_a, id_b } );
  BOOST_REQUIRE_EQUAL( job.spectra.size(), 3u );
  BOOST_CHECK_EQUAL( job.spectra[0].fitPeaks.size(), 3u );
  BOOST_CHECK_EQUAL( job.spectra[1].fitPeaks.size(), 3u );
  BOOST_CHECK( job.spectra[2].fitPeaks.empty() );

  BOOST_CHECK_EQUAL( job.numCandidateRois, 6u );

  // Only so many ROIs are fit to: the ones with the strongest peaks, wherever they are
  {
    const Workspace::PeakShapeJob few = ws.peakShapeJob( PeakDef::GaussExp, true, std::nullopt, 2 );
    BOOST_CHECK_EQUAL( few.numCandidateRois, 7u );
    size_t num_fit = 0;
    for( const MakeDrfCalc::SkewFitSpectrum &spectrum : few.spectra )
      num_fit += spectrum.fitPeaks.size();
    BOOST_CHECK_EQUAL( num_fit, 2u );
    BOOST_CHECK( few.spectra[2].fitPeaks.empty() );  //not the weak one
    BOOST_REQUIRE_EQUAL( few.spectra[1].fitPeaks.size(), 1u );
    BOOST_CHECK_CLOSE( few.spectra[1].fitPeaks[0]->mean(), 121.7817, 0.1 );  //the strongest of all
  }

  const MakeDrfCalc::SkewFit fit = MakeDrfCalc::fitSharedSkew( job.spectra, job.skewType, job.startPrefs );
  BOOST_REQUIRE_MESSAGE( fit.error.empty(), fit.error );
  BOOST_REQUIRE( fit.prefs );
  BOOST_CHECK( fit.prefs->m_peak_skew_type == PeakDef::GaussExp );
  BOOST_CHECK( !fit.prefs->m_roi_independent_skew );
  BOOST_CHECK_EQUAL( fit.numSpectraFit, 2u );
  BOOST_CHECK_EQUAL( fit.numRoisFit, 6u );
  BOOST_CHECK_EQUAL( fit.numPeaksFit, 6u );
  BOOST_CHECK_EQUAL( fit.notRefit.size(), 0u );
  BOOST_CHECK_LT( fit.chi2DofAfter, 0.2*fit.chi2DofBefore );

  // The tail that was put in the data is found, at both ends of the spectrum
  BOOST_REQUIRE( fit.prefs->m_lower_energy_skew[0].has_value() && fit.prefs->m_upper_energy_skew[0].has_value() );
  BOOST_CHECK_CLOSE( *fit.prefs->m_lower_energy_skew[0], truth_skew, 4.0 );
  BOOST_CHECK_CLOSE( *fit.prefs->m_upper_energy_skew[0], truth_skew, 4.0 );
  BOOST_CHECK( !fit.prefs->m_lower_energy_skew[1].has_value() );

  const vector<Workspace::PeakShapeChange> changes = ws.applyPeakShape( job, fit );
  BOOST_REQUIRE_EQUAL( changes.size(), 3u );
  BOOST_CHECK_EQUAL( changes[0].entry, id_a );
  BOOST_CHECK_EQUAL( changes[0].numSourcePeaks, 3u );

  // The areas are now the ones the data was made with: the Gaussian fit had not all of the tail
  const vector<double> truth_a{ 4.0E5, 2.0E5, 1.8E5 };
  const Workspace::Entry * const now_a = ws.entry( id_a );
  BOOST_REQUIRE( now_a && (now_a->peaks.size() == 3) );
  for( size_t i = 0; i < 3; ++i )
  {
    BOOST_CHECK( now_a->peaks[i]->skewType() == PeakDef::GaussExp );
    BOOST_CHECK( !now_a->peaks[i]->fitFor( PeakDef::SkewPar0 ) );
    BOOST_CHECK_CLOSE( now_a->peaks[i]->coefficient( PeakDef::SkewPar0 ), truth_skew, 4.0 );
    BOOST_CHECK_CLOSE( now_a->peaks[i]->amplitude(), truth_a[i], 0.5 );
    BOOST_CHECK( now_a->peaks[i]->parentNuclide() == strong_a.peaks[i]->parentNuclide() );
  }

  // The weak peak has the shape the strong ones showed, though none was fit to it
  const Workspace::Entry * const now_weak = ws.entry( id_weak );
  BOOST_REQUIRE( now_weak && (now_weak->peaks.size() == 1) );
  BOOST_CHECK( now_weak->peaks[0]->skewType() == PeakDef::GaussExp );
  BOOST_CHECK_CLOSE( now_weak->peaks[0]->coefficient( PeakDef::SkewPar0 ), truth_skew, 4.0 );
  BOOST_CHECK_CLOSE( now_weak->peaks[0]->amplitude(), 900.0, 12.0 );

  // Every entry has the preferences, and the DRF made of them does: peaks fit with it get the shape
  for( const Workspace::Entry &entry : ws.entries() )
  {
    BOOST_CHECK( entry.peakFitPrefs == fit.prefs );
    BOOST_CHECK( !entry.ownPeakShape );
    BOOST_CHECK( Workspace::peaksHaveShape( entry.peaks, entry.spectrum, *fit.prefs ) );
  }
  BOOST_CHECK( ws.peakShapePrefs() == fit.prefs );
  BOOST_CHECK( fit.converged );
  BOOST_CHECK( !fit.energyRangesDiffer );

  // A shape for one spectrum alone - one taken at a high count rate, say - is its own: the other
  //  spectra, and the detector's shape, are as they were
  {
    const Workspace::PeakShapeJob own = ws.peakShapeJob( PeakDef::ExpGaussExp, true, set<int>{ id_b },
                                                        Workspace::sm_defaultPeakShapeRois, set<int>{ id_b } );
    BOOST_CHECK( !own.forAllEntries );
    const MakeDrfCalc::SkewFit own_fit = MakeDrfCalc::fitSharedSkew( own.spectra, own.skewType, own.startPrefs );
    BOOST_REQUIRE_MESSAGE( own_fit.error.empty(), own_fit.error );
    const vector<Workspace::PeakShapeChange> own_changes = ws.applyPeakShape( own, own_fit );
    BOOST_REQUIRE_EQUAL( own_changes.size(), 1u );
    BOOST_CHECK_EQUAL( own_changes[0].entry, id_b );
    for( const shared_ptr<const PeakDef> &peak : ws.entry( id_b )->peaks )
      BOOST_CHECK( peak->skewType() == PeakDef::ExpGaussExp );
    for( const shared_ptr<const PeakDef> &peak : ws.entry( id_a )->peaks )
      BOOST_CHECK( peak->skewType() == PeakDef::GaussExp );

    // (its preferences are what the DRF records of the detector: they stay the detector's)
    BOOST_CHECK( ws.entry( id_b )->ownPeakShape );
    BOOST_CHECK( !ws.entry( id_a )->ownPeakShape );
    BOOST_CHECK( ws.entry( id_b )->peakFitPrefs == fit.prefs );
    BOOST_CHECK( ws.entry( id_a )->peakFitPrefs == fit.prefs );
    BOOST_CHECK( ws.peakShapePrefs() == fit.prefs );
    BOOST_CHECK( !Workspace::peaksHaveShape( ws.entry( id_b )->peaks, ws.entry( id_b )->spectrum, *fit.prefs ) );
  }

  Workspace::FitOptions options;
  options.efficiencyTerms = 2;
  ws.fit( options );
  const shared_ptr<DetectorPeakResponse> drf = ws.assembleDrf( "Skewed", "" );
  BOOST_REQUIRE( drf && drf->peakFitDetPrefs() );
  BOOST_CHECK( drf->peakFitDetPrefs()->m_peak_skew_type == PeakDef::GaussExp );
  BOOST_CHECK_CLOSE( *drf->peakFitDetPrefs()->m_lower_energy_skew[0], *fit.prefs->m_lower_energy_skew[0], 1.0E-6 );

  // ...and the file that records the characterization gives the peaks, and the shape, back
  const shared_ptr<SpecMeas> file = characterization_file( ws, drf );
  Workspace loaded;
  loaded.loadCalFile( MakeDrfCalc::parseCalFile( *file ), "uuid", "skewed.n42" );
  BOOST_REQUIRE_EQUAL( loaded.entries().size(), 3u );
  BOOST_REQUIRE( loaded.peakShapePrefs() );
  BOOST_CHECK( loaded.peakShapePrefs()->m_peak_skew_type == PeakDef::GaussExp );
  BOOST_CHECK_CLOSE( *loaded.peakShapePrefs()->m_upper_energy_skew[0], *fit.prefs->m_upper_energy_skew[0], 1.0E-4 );
  for( const Workspace::Entry &entry : loaded.entries() )
  {
    // (each peak with the shape it was fit with: the second spectrum's own, the others' the detector's)
    for( const shared_ptr<const PeakDef> &peak : entry.peaks )
      BOOST_CHECK( peak->skewType() == ((entry.id == loaded.entries()[1].id) ? PeakDef::ExpGaussExp : PeakDef::GaussExp) );

    // (the file has one set of preferences; that a spectrum's peaks are not of them is seen in the peaks)
    BOOST_CHECK_EQUAL( entry.ownPeakShape, (entry.id == loaded.entries()[1].id) );
  }

  // A job is of the entries as they were when it was made: it is not applied to others
  const Workspace::PeakShapeJob stale = ws.peakShapeJob( PeakDef::NoSkew, true, std::nullopt );
  const MakeDrfCalc::SkewFit stale_fit = MakeDrfCalc::fitSharedSkew( stale.spectra, stale.skewType, stale.startPrefs );
  BOOST_REQUIRE_MESSAGE( stale_fit.error.empty(), stale_fit.error );
  BOOST_CHECK( ws.removeEntry( id_weak ) );
  BOOST_CHECK_THROW( ws.applyPeakShape( stale, stale_fit ), std::exception );
  BOOST_CHECK( ws.entry( id_a )->peaks[0]->skewType() == PeakDef::GaussExp );  //as they were

  // NoSkew puts the peaks back to Gaussians, and the preferences to none
  const Workspace::PeakShapeJob plain = ws.peakShapeJob( PeakDef::NoSkew, true, std::nullopt );
  const MakeDrfCalc::SkewFit plain_fit = MakeDrfCalc::fitSharedSkew( plain.spectra, plain.skewType, plain.startPrefs );
  BOOST_REQUIRE_MESSAGE( plain_fit.error.empty(), plain_fit.error );
  ws.applyPeakShape( plain, plain_fit );
  BOOST_CHECK( !ws.peakShapePrefs() );
  BOOST_CHECK( ws.entry( id_a )->peaks[0]->skewType() == PeakDef::NoSkew );
  BOOST_CHECK_LT( ws.entry( id_a )->peaks[0]->amplitude(), 4.0E5 );

  // A fit that failed changes nothing
  MakeDrfCalc::SkewFit failed;
  failed.error = "no good";
  BOOST_CHECK_THROW( ws.applyPeakShape( plain, failed ), std::exception );

  // A shape for one spectrum alone is not the detector's, even when the detector has none: the DRF
  //  does not record it
  {
    const Workspace::PeakShapeJob own = ws.peakShapeJob( PeakDef::GaussExp, true, set<int>{ id_b },
                                                        Workspace::sm_defaultPeakShapeRois, set<int>{ id_b } );
    const MakeDrfCalc::SkewFit own_fit = MakeDrfCalc::fitSharedSkew( own.spectra, own.skewType, own.startPrefs );
    BOOST_REQUIRE_MESSAGE( own_fit.error.empty(), own_fit.error );
    ws.applyPeakShape( own, own_fit );
    BOOST_CHECK( ws.entry( id_b )->ownPeakShape );
    BOOST_CHECK( ws.entry( id_b )->peaks[0]->skewType() == PeakDef::GaussExp );
    BOOST_CHECK( !ws.peakShapePrefs() );

    Workspace::FitOptions only_b;
    only_b.efficiencyTerms = 2;
    only_b.onlyEntries = set<int>{ id_b };
    ws.fit( only_b );
    const shared_ptr<DetectorPeakResponse> plain_drf = ws.assembleDrf( "Plain", "" );
    BOOST_REQUIRE( plain_drf );
    BOOST_CHECK( !plain_drf->peakFitDetPrefs() || (plain_drf->peakFitDetPrefs()->m_peak_skew_type == PeakDef::NoSkew) );
  }
}//BOOST_AUTO_TEST_CASE( peak_shape )


BOOST_AUTO_TEST_CASE( peak_shape_energy_dependent )
{
  set_data_dir();

  // A tail that shortens steeply with energy, seen only by peaks in the low fifth of the spectrum:
  //  its value at the top of the spectrum is far from any the peaks have.  The fit is a refinement,
  //  made again from where it got to, so each time it has to go on from the dependence it has.
  const double truth_lower = 2.4, truth_upper = 0.3, top_energy = 2048.0;
  const auto truth = [=]( const double energy ) -> double {
    return truth_lower + (truth_upper - truth_lower)*energy/top_energy;
  };

  const vector<vector<double>> lines{ {81.0, 0.60, 6.0E5}, {276.40, 0.68, 2.0E5}, {302.85, 0.69, 4.0E5},
                                      {356.01, 0.71, 8.0E5}, {383.85, 0.72, 2.0E5} };

  const shared_ptr<SpecUtils::Measurement> spectrum = make_spectrum( static_cast<float>(sm_live_time), 60.0 );
  const shared_ptr<const vector<float>> energies = spectrum->channel_energies();
  BOOST_REQUIRE( energies && (energies->size() > spectrum->num_gamma_channels()) );
  vector<double> added( spectrum->num_gamma_channels(), 0.0 );
  for( const vector<double> &line : lines )
  {
    PeakDef shape( line[0], line[1], line[2] );
    shape.setSkewType( PeakDef::GaussExp );
    shape.set_coefficient( truth( line[0] ), PeakDef::SkewPar0 );
    shape.gauss_integral( &((*energies)[0]), &(added[0]), added.size() );
  }

  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *spectrum->gamma_counts() );
  for( size_t i = 0; i < added.size(); ++i )
    (*counts)[i] += static_cast<float>( added[i] );
  spectrum->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );

  const SandiaDecay::Nuclide * const ba133 = nuclide( "Ba133" );
  MakeDrfCalc::SkewFitSpectrum input;
  input.spectrum = spectrum;
  for( const vector<double> &line : lines )
    input.peaks.push_back( make_roi_peak( ba133, line[0], line[1], line[2],
                                          line[0] - 9.0*line[1], line[0] + 5.0*line[1], spectrum ) );
  input.fitPeaks = input.peaks;

  const MakeDrfCalc::SkewFit fit = MakeDrfCalc::fitSharedSkew( { input }, PeakDef::GaussExp, nullptr );
  BOOST_REQUIRE_MESSAGE( fit.error.empty(), fit.error );
  BOOST_REQUIRE( fit.prefs && (fit.peaks.size() == 1) && (fit.peaks[0].size() == lines.size()) );
  BOOST_CHECK( fit.converged );
  BOOST_CHECK_EQUAL( fit.notRefit.size(), 0u );

  for( size_t i = 0; i < lines.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = fit.peaks[0][i];
    BOOST_REQUIRE( peak );
    BOOST_CHECK( peak->skewType() == PeakDef::GaussExp );
    BOOST_CHECK_CLOSE( peak->coefficient( PeakDef::SkewPar0 ), truth( lines[i][0] ), 3.0 );
    BOOST_CHECK_CLOSE( peak->amplitude(), lines[i][2], 0.5 );
  }

  // (a start of one value at both ends of the spectrum, each time, leaves the far end short of this)
  BOOST_REQUIRE( fit.prefs->m_lower_energy_skew[0].has_value() && fit.prefs->m_upper_energy_skew[0].has_value() );
  BOOST_CHECK_CLOSE( *fit.prefs->m_lower_energy_skew[0], truth_lower, 5.0 );
  BOOST_CHECK_SMALL( *fit.prefs->m_upper_energy_skew[0] - truth_upper, 0.35 );
}//BOOST_AUTO_TEST_CASE( peak_shape_energy_dependent )


BOOST_AUTO_TEST_CASE( peak_shape_location_not_at_maximum )
{
  set_data_dir();

  // The density of a unit-area peak's shape at `x`
  const auto density = []( const PeakDef &peak, const double x ) -> double {
    const double h = 1.0E-3*peak.sigma();
    return peak.gauss_integral( x - 0.5*h, x + 0.5*h ) / (h*peak.amplitude());
  };

  // An ExGauss shape (exponential tail convolved with the Gaussian) has its maximum below its mean,
  //  and is wider at half maximum than its Gaussian: moved to the half-maximum points of a Gaussian,
  //  its mean goes up, and its width down.
  {
    const PeakDef gaussian( 356.0, 0.7, 1.0E5 );
    PeakDef exgauss( gaussian );
    exgauss.setSkewType( PeakDef::Bortel );
    exgauss.set_coefficient( 0.7, PeakDef::SkewPar0 );  //tau, in keV: one sigma
    BOOST_REQUIRE( keep_peak_half_max_points( exgauss, gaussian ) );
    BOOST_CHECK_GT( exgauss.mean() - gaussian.mean(), 0.6*gaussian.sigma() );
    BOOST_CHECK_LT( exgauss.sigma(), 0.85*gaussian.sigma() );

    double max_density = 0.0;
    for( double x = gaussian.mean() - 5.0*gaussian.sigma(); x < gaussian.mean() + 5.0*gaussian.sigma(); x += 0.001 )
      max_density = std::max( max_density, density( exgauss, x ) );

    const double half_width = sqrt( 2.0*log( 2.0 ) ) * gaussian.sigma();
    BOOST_CHECK_CLOSE( density( exgauss, gaussian.mean() - half_width ), 0.5*max_density, 0.1 );
    BOOST_CHECK_CLOSE( density( exgauss, gaussian.mean() + half_width ), 0.5*max_density, 0.1 );

    // Only a mean that is fit is moved
    PeakDef held_mean( gaussian );
    held_mean.setSkewType( PeakDef::Bortel );
    held_mean.set_coefficient( 0.7, PeakDef::SkewPar0 );
    held_mean.setFitFor( PeakDef::Mean, false );
    BOOST_REQUIRE( keep_peak_half_max_points( held_mean, gaussian ) );
    BOOST_CHECK_EQUAL( held_mean.mean(), gaussian.mean() );
    BOOST_CHECK_CLOSE( held_mean.sigma(), exgauss.sigma(), 1.0E-6 );
  }

  // A Gaussian core reaching past half maximum keeps the mean and width (GaussExp: the tail starts
  //  1.5 sigma below the mean)
  {
    const PeakDef gaussian( 356.0, 0.7, 1.0E5 );
    PeakDef gauss_exp( gaussian );
    gauss_exp.setSkewType( PeakDef::GaussExp );
    gauss_exp.set_coefficient( 1.5, PeakDef::SkewPar0 );
    BOOST_CHECK( !keep_peak_half_max_points( gauss_exp, gaussian ) );
    BOOST_CHECK_EQUAL( gauss_exp.mean(), gaussian.mean() );
    BOOST_CHECK_EQUAL( gauss_exp.sigma(), gaussian.sigma() );
  }

  // Make DRF's skew fit, of ExGauss peaks that were fit as Gaussians: each peak is refit, with the
  //  shared skew held, from its Gaussian fit - a small refinement, which must start where the new
  //  shape needs, to get to the peak.
  const double tau = 0.6;  //keV, about one sigma
  const vector<vector<double>> lines{ {81.0, 0.60, 6.0E5}, {276.40, 0.68, 2.0E5}, {302.85, 0.69, 4.0E5},
                                      {356.01, 0.71, 8.0E5}, {383.85, 0.72, 2.0E5} };

  const shared_ptr<SpecUtils::Measurement> spectrum = make_spectrum( static_cast<float>(sm_live_time), 60.0 );
  const shared_ptr<const vector<float>> energies = spectrum->channel_energies();
  BOOST_REQUIRE( energies && (energies->size() > spectrum->num_gamma_channels()) );
  vector<double> added( spectrum->num_gamma_channels(), 0.0 );
  for( const vector<double> &line : lines )
  {
    PeakDef shape( line[0], line[1], line[2] );
    shape.setSkewType( PeakDef::Bortel );
    shape.set_coefficient( tau, PeakDef::SkewPar0 );
    shape.gauss_integral( &((*energies)[0]), &(added[0]), added.size() );
  }

  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *spectrum->gamma_counts() );
  for( size_t i = 0; i < added.size(); ++i )
    (*counts)[i] += static_cast<float>( added[i] );
  spectrum->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );

  // The peaks, as Gaussian fits to the data
  MakeDrfCalc::SkewFitSpectrum input;
  input.spectrum = spectrum;
  for( const vector<double> &line : lines )
  {
    const shared_ptr<const PeakDef> start = make_roi_peak( nullptr, line[0], line[1], line[2],
                                                           line[0] - 9.0*line[1], line[0] + 5.0*line[1], spectrum );
    const vector<shared_ptr<const PeakDef>> gaussian
                      = PeakFitLM::fit_peaks_in_roi_LM( { start }, spectrum, PeakFitUtils::CoarseResolutionType::High );
    BOOST_REQUIRE( (gaussian.size() == 1) && gaussian[0] && (gaussian[0]->skewType() == PeakDef::NoSkew) );

    // (the Gaussian is below the mean, and wider, by more than a small refinement could make up)
    BOOST_REQUIRE_GT( line[0] - gaussian[0]->mean(), 0.3*line[1] );
    BOOST_REQUIRE_GT( gaussian[0]->sigma(), 1.15*line[1] );
    input.peaks.push_back( gaussian[0] );
  }
  input.fitPeaks = input.peaks;

  const MakeDrfCalc::SkewFit fit = MakeDrfCalc::fitSharedSkew( { input }, PeakDef::Bortel, nullptr );
  BOOST_REQUIRE_MESSAGE( fit.error.empty(), fit.error );
  BOOST_REQUIRE( fit.prefs && (fit.peaks.size() == 1) && (fit.peaks[0].size() == lines.size()) );
  BOOST_CHECK_EQUAL( fit.notRefit.size(), 0u );
  BOOST_CHECK_LT( fit.chi2DofAfter, 0.1 );  //(the data has no statistical scatter)

  for( size_t i = 0; i < lines.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = fit.peaks[0][i];
    BOOST_REQUIRE( peak );
    BOOST_CHECK( peak->skewType() == PeakDef::Bortel );
    BOOST_CHECK_CLOSE( peak->coefficient( PeakDef::SkewPar0 ), tau, 2.0 );
    BOOST_CHECK_SMALL( peak->mean() - lines[i][0], 0.02*lines[i][1] );
    BOOST_CHECK_CLOSE( peak->sigma(), lines[i][1], 1.0 );
    BOOST_CHECK_CLOSE( peak->amplitude(), lines[i][2], 0.5 );
  }

  // The two steps of the "Fit Skew Parameters" tool, from the same Gaussian fits.  Its "Fit" button: the
  //  shared skew, with the peaks going along with their tails
  const double lower_energy = spectrum->gamma_channel_lower( 0 );
  const double upper_energy = spectrum->gamma_channel_upper( spectrum->num_gamma_channels() - 1 );
  PeakFitLM::SpectrumPeaks to_fit;
  to_fit.data = spectrum;
  to_fit.peaks = input.peaks;
  const PeakFitLM::SharedSkewFitResults shared = PeakFitLM::fit_shared_skew_LM( { to_fit },
                 PeakFitUtils::CoarseResolutionType::High, PeakDef::Bortel, lower_energy, upper_energy );
  BOOST_REQUIRE_MESSAGE( shared.fit.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
                         shared.fit.error_message );
  BOOST_CHECK( shared.converged );
  BOOST_CHECK( shared.skew_type == PeakDef::Bortel );
  BOOST_REQUIRE( (shared.skew_values.size() == 1) && shared.skew_values[0].has_value() );
  const pair<double,double> tau_fit = *shared.skew_values[0];
  const auto tau_at = [&]( const double energy ) -> double {
    return tau_fit.first + (tau_fit.second - tau_fit.first)*(energy - lower_energy)/(upper_energy - lower_energy);
  };
  BOOST_CHECK_CLOSE( tau_at( lines.front()[0] ), tau, 2.0 );
  BOOST_CHECK_CLOSE( tau_at( lines.back()[0] ), tau, 2.0 );

  // Its "Accept" button: the peaks, as they were, refit with that skew
  const NewSkewRefit refit = refitPeaksWithNewSkew( spectrum, nullptr, input.peaks, [&]( PeakDef &peak ){
    peak.setSkewType( PeakDef::Bortel );
    peak.set_coefficient( tau_at( peak.mean() ), PeakDef::SkewPar0 );
  }, PeakFitUtils::CoarseResolutionType::High );
  BOOST_REQUIRE( (refit.refit.size() == lines.size()) && (refit.start.size() == lines.size()) );
  for( size_t i = 0; i < lines.size(); ++i )
  {
    BOOST_REQUIRE( refit.refit[i] && refit.start[i] );
    BOOST_CHECK_SMALL( refit.refit[i]->mean() - lines[i][0], 0.02*lines[i][1] );
    BOOST_CHECK_CLOSE( refit.refit[i]->sigma(), lines[i][1], 1.0 );
    BOOST_CHECK_CLOSE( refit.refit[i]->amplitude(), lines[i][2], 0.5 );
  }

  // And back again: taking the skew off those peaks gives the Gaussian fits they came from
  const NewSkewRefit gauss_refit = refitPeaksWithNewSkew( spectrum, nullptr, refit.refit,
                                       []( PeakDef &peak ){ peak.setSkewType( PeakDef::NoSkew ); },
                                       PeakFitUtils::CoarseResolutionType::High );
  BOOST_REQUIRE( gauss_refit.refit.size() == lines.size() );
  for( size_t i = 0; i < lines.size(); ++i )
  {
    BOOST_REQUIRE( gauss_refit.refit[i] );
    BOOST_CHECK( gauss_refit.refit[i]->skewType() == PeakDef::NoSkew );
    BOOST_CHECK_SMALL( gauss_refit.refit[i]->mean() - input.peaks[i]->mean(), 0.02*lines[i][1] );
    BOOST_CHECK_CLOSE( gauss_refit.refit[i]->sigma(), input.peaks[i]->sigma(), 1.0 );
    BOOST_CHECK_CLOSE( gauss_refit.refit[i]->amplitude(), input.peaks[i]->amplitude(), 0.5 );
  }
}//BOOST_AUTO_TEST_CASE( peak_shape_location_not_at_maximum )


BOOST_AUTO_TEST_CASE( new_skew_refit_keeps_a_better_start )
{
  // Two peaks of one ROI, with very different widths.  Moved to keep their half-maximum points, they
  //  already describe the data; the refit from there ties the widths together, so does much worse, and is
  //  not used.  The refit from where the peaks were - pinned at its bounds - must not be used instead.
  const double tau = 0.6;
  const vector<vector<double>> lines{ {300.0, 0.50, 3.0E5}, {306.0, 0.85, 3.0E5} };

  const shared_ptr<SpecUtils::Measurement> spectrum = make_spectrum( static_cast<float>(sm_live_time), 60.0 );
  const shared_ptr<const vector<float>> energies = spectrum->channel_energies();
  BOOST_REQUIRE( energies && (energies->size() > spectrum->num_gamma_channels()) );
  vector<double> added( spectrum->num_gamma_channels(), 0.0 );
  const auto set_skew = [tau]( PeakDef &peak ){
    peak.setSkewType( PeakDef::Bortel );
    peak.set_coefficient( tau, PeakDef::SkewPar0 );
    peak.setFitFor( PeakDef::SkewPar0, false );
  };

  shared_ptr<PeakContinuum> continuum;
  vector<shared_ptr<const PeakDef>> start;
  for( const vector<double> &line : lines )
  {
    PeakDef shape( line[0], line[1], line[2] );
    set_skew( shape );
    shape.gauss_integral( &((*energies)[0]), &(added[0]), added.size() );

    const shared_ptr<PeakDef> peak = make_shared<PeakDef>(
                  *make_roi_peak( nullptr, line[0], line[1], line[2], 293.0, 311.0, spectrum ) );
    if( continuum )
      peak->setContinuum( continuum );
    else
      continuum = peak->continuum();
    start.push_back( peak );
  }//for( const vector<double> &line : lines )

  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *spectrum->gamma_counts() );
  for( size_t i = 0; i < added.size(); ++i )
    (*counts)[i] += static_cast<float>( added[i] );
  spectrum->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );

  const PeakFitUtils::CoarseResolutionType hpge = PeakFitUtils::CoarseResolutionType::High;
  const vector<shared_ptr<const PeakDef>> gaussian
              = PeakFitLM::fit_peaks_in_roi_LM( start, spectrum, hpge, PeakFitLM::AllPeakFwhmIndependent );
  BOOST_REQUIRE_EQUAL( gaussian.size(), lines.size() );

  vector<shared_ptr<const PeakDef>> unmoved, moved;
  for( const shared_ptr<const PeakDef> &peak : gaussian )
  {
    const shared_ptr<PeakDef> skewed = make_shared<PeakDef>( *peak );
    set_skew( *skewed );
    unmoved.push_back( skewed );
    const shared_ptr<PeakDef> moved_peak = make_shared<PeakDef>( *skewed );
    BOOST_REQUIRE( keep_peak_half_max_points( *moved_peak, *peak ) );
    moved.push_back( moved_peak );
  }

  // The case this is about: one refit fails, and the other is worse than where the failed one started
  const double moved_stat = PeakFitLM::roi_fit_statistic( moved, spectrum, false );
  BOOST_REQUIRE( refitPeaksThatShareROI( spectrum, nullptr, moved, hpge, PeakFitLM::SmallRefinementOnly ).empty() );
  const vector<shared_ptr<const PeakDef>> pinned
              = refitPeaksThatShareROI( spectrum, nullptr, unmoved, hpge, PeakFitLM::SmallRefinementOnly );
  BOOST_REQUIRE_EQUAL( pinned.size(), lines.size() );
  BOOST_REQUIRE_GT( PeakFitLM::roi_fit_statistic( pinned, spectrum, false ), 1.5*moved_stat );

  const NewSkewRefit refit = refitPeaksWithNewSkew( spectrum, nullptr, gaussian, set_skew, hpge );
  BOOST_REQUIRE_EQUAL( refit.refit.size(), lines.size() );
  for( size_t i = 0; i < lines.size(); ++i )
  {
    BOOST_REQUIRE( refit.refit[i] );
    BOOST_CHECK_SMALL( refit.refit[i]->mean() - lines[i][0], 0.2*lines[i][1] );
    BOOST_CHECK_CLOSE( refit.refit[i]->amplitude(), lines[i][2], 5.0 );  //(the areas of the Gaussian fits)
  }
  BOOST_CHECK_LE( PeakFitLM::roi_fit_statistic( refit.refit, spectrum, false ), 1.1*moved_stat );
}//BOOST_AUTO_TEST_CASE( new_skew_refit_keeps_a_better_start )


BOOST_AUTO_TEST_CASE( peak_shape_czt_from_gaussian_fits )
{
  set_data_dir();

  // A GADRAS CZT shape at low energy is a narrow core on a broad base: a Gaussian fit follows the body,
  //  so its width is about the shape's, though the shape is narrower at half maximum.  Moving the
  //  peaks to the Gaussians' half-maximum points would widen them past what the refit can take back;
  //  the refit from the peaks as they were must win.  (Noise-free spectrum, 1 keV channels.)
  const vector<double> truth_skew{ 35.8, 16.0, 0.0, 0.693, 6.57, 1.92 };
  const vector<double> energies{ 32.0, 59.5, 81.0, 122.1, 356.0, 662.0 };
  const auto sigma_at = []( const double e ){ return 0.025*sqrt( 662.0*e )/2.355 + 0.3; };
  const size_t nchannel = 3000;

  vector<float> edges( nchannel + 1 );
  for( size_t i = 0; i <= nchannel; ++i )
    edges[i] = static_cast<float>( i );
  vector<double> expected( nchannel, 20.0 );
  vector<PeakDef> truths;
  for( const double e : energies )
  {
    PeakDef peak( e, sigma_at( e ), 2.0E5 );
    peak.setSkewType( PeakDef::GadrasCZT );
    for( size_t p = 0; p < truth_skew.size(); ++p )
      peak.set_coefficient( truth_skew[p], PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) );
    peak.gauss_integral( &(edges[0]), &(expected[0]), nchannel );
    truths.push_back( peak );
  }

  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( expected.begin(), expected.end() );
  const shared_ptr<SpecUtils::Measurement> spectrum = make_shared<SpecUtils::Measurement>();
  spectrum->set_gamma_counts( counts, 1000.0f, 1000.0f );
  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 1.0f }, {} );
  spectrum->set_energy_calibration( cal );

  MakeDrfCalc::SkewFitSpectrum input;
  input.spectrum = spectrum;
  for( const PeakDef &truth : truths )
  {
    const double e = truth.mean(), sigma = truth.sigma();
    const shared_ptr<PeakDef> start = make_shared<PeakDef>( e, sigma, truth.amplitude() );
    start->continuum()->calc_linear_continuum_eqn( spectrum, e, std::max( 2.0, e - 5.0*sigma ), e + 4.0*sigma, 2, 2 );
    const vector<shared_ptr<const PeakDef>> gaussian
                      = PeakFitLM::fit_peaks_in_roi_LM( { start }, spectrum, PeakFitUtils::CoarseResolutionType::CZT );
    BOOST_REQUIRE( (gaussian.size() == 1) && gaussian[0] && (gaussian[0]->skewType() == PeakDef::NoSkew) );
    input.peaks.push_back( gaussian[0] );
  }
  input.fitPeaks = input.peaks;

  // (the fit starts from the true shape)
  const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = PeakFitUtils::CoarseResolutionType::CZT;
  prefs->m_peak_skew_type = PeakDef::GadrasCZT;
  for( size_t p = 0; p < truth_skew.size(); ++p )
  {
    prefs->m_lower_energy_skew[p] = truth_skew[p];
    if( PeakDef::is_energy_dependent( PeakDef::GadrasCZT, PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) ) )
      prefs->m_upper_energy_skew[p] = truth_skew[p];
  }

  const MakeDrfCalc::SkewFit fit = MakeDrfCalc::fitSharedSkew( { input }, PeakDef::GadrasCZT, prefs );
  BOOST_REQUIRE_MESSAGE( fit.error.empty(), fit.error );
  BOOST_REQUIRE( (fit.peaks.size() == 1) && (fit.peaks[0].size() == truths.size()) );
  BOOST_CHECK_LT( fit.chi2DofAfter, 1.0 );

  for( size_t i = 0; i < truths.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = fit.peaks[0][i];
    BOOST_REQUIRE( peak );
    BOOST_CHECK_CLOSE( peak->sigma(), truths[i].sigma(), 2.0 );
    BOOST_CHECK_CLOSE( peak->amplitude(), truths[i].amplitude(), 4.0 );
  }
}//BOOST_AUTO_TEST_CASE( peak_shape_czt_from_gaussian_fits )


BOOST_AUTO_TEST_CASE( peak_shape_gadras_fit_all )
{
  set_data_dir();

  // GADRAS tails whose extent is far from the default: by default only the amplitudes, and (as the
  //  peaks span the spectrum) the powers are fit; asked to, the extents are fit too.
  const vector<double> truth{ 6.0, 1.5, 0.8, 0.4, 4.0, -2.0 };
  const vector<vector<double>> lines{ {121.78, 0.62, 8.0E5}, {244.70, 0.68, 2.0E5}, {344.28, 0.72, 6.0E5},
                                      {778.90, 0.86, 2.0E5}, {964.06, 0.92, 2.0E5}, {1408.01, 1.05, 3.0E5} };

  const shared_ptr<SpecUtils::Measurement> spectrum = make_spectrum( static_cast<float>(sm_live_time), 60.0 );
  const shared_ptr<const vector<float>> energies = spectrum->channel_energies();
  BOOST_REQUIRE( energies && (energies->size() > spectrum->num_gamma_channels()) );
  vector<double> added( spectrum->num_gamma_channels(), 0.0 );
  for( const vector<double> &line : lines )
  {
    PeakDef shape( line[0], line[1], line[2] );
    shape.setSkewType( PeakDef::GadrasGeneric );
    for( size_t p = 0; p < truth.size(); ++p )
      shape.set_coefficient( truth[p], PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) );
    shape.gauss_integral( &((*energies)[0]), &(added[0]), added.size() );
  }

  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( *spectrum->gamma_counts() );
  for( size_t i = 0; i < added.size(); ++i )
    (*counts)[i] += static_cast<float>( added[i] );
  spectrum->set_gamma_counts( counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );

  const SandiaDecay::Nuclide * const eu152 = nuclide( "Eu152" );
  MakeDrfCalc::SkewFitSpectrum input;
  input.spectrum = spectrum;
  for( const vector<double> &line : lines )
    input.peaks.push_back( make_roi_peak( eu152, line[0], line[1], line[2],
                                          line[0] - 9.0*line[1], line[0] + 5.0*line[1], spectrum ) );
  input.fitPeaks = input.peaks;

  const MakeDrfCalc::SkewFit held = MakeDrfCalc::fitSharedSkew( { input }, PeakDef::GadrasGeneric, nullptr );
  BOOST_REQUIRE_MESSAGE( held.error.empty(), held.error );
  BOOST_CHECK( held.parametersFit == vector<bool>({ true, true, true, true, false, false }) );
  BOOST_REQUIRE( held.prefs && held.prefs->m_lower_energy_skew[4].has_value() );
  BOOST_CHECK_SMALL( *held.prefs->m_lower_energy_skew[4], 1.0E-9 );

  MakeDrfCalc::SkewFitOptions options;
  options.fitAllParameters = true;
  const MakeDrfCalc::SkewFit all = MakeDrfCalc::fitSharedSkew( { input }, PeakDef::GadrasGeneric, nullptr, options );
  BOOST_REQUIRE_MESSAGE( all.error.empty(), all.error );
  BOOST_CHECK( all.parametersFit == vector<bool>( truth.size(), true ) );
  BOOST_REQUIRE( all.prefs && (all.peaks.size() == 1) && (all.peaks[0].size() == lines.size()) );
  BOOST_CHECK_EQUAL( all.notRefit.size(), 0u );
  BOOST_CHECK_LT( all.chi2DofAfter, held.chi2DofAfter );
  BOOST_REQUIRE( all.prefs->m_lower_energy_skew[4].has_value() );
  BOOST_CHECK_SMALL( *all.prefs->m_lower_energy_skew[4] - truth[4], 1.0 );

  for( size_t i = 0; i < lines.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = all.peaks[0][i];
    BOOST_REQUIRE( peak && (peak->skewType() == PeakDef::GadrasGeneric) );
    BOOST_CHECK_CLOSE( peak->amplitude(), lines[i][2], 0.5 );
  }

  // One strong line with a longer low-energy tail than the others (as at a higher count rate): with
  //  the tail amplitudes fit for each ROI, it gets its own, and its area comes out right.
  const size_t odd_line = 2;
  vector<double> odd_truth = truth;
  odd_truth[0] = 15.0;
  vector<double> odd_added( spectrum->num_gamma_channels(), 0.0 );
  for( size_t i = 0; i < lines.size(); ++i )
  {
    PeakDef shape( lines[i][0], lines[i][1], lines[i][2] );
    shape.setSkewType( PeakDef::GadrasGeneric );
    for( size_t p = 0; p < truth.size(); ++p )
      shape.set_coefficient( ((i == odd_line) ? odd_truth : truth)[p], PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) );
    shape.gauss_integral( &((*energies)[0]), &(odd_added[0]), odd_added.size() );
  }

  const shared_ptr<SpecUtils::Measurement> odd_spectrum = make_spectrum( static_cast<float>(sm_live_time), 60.0 );
  const shared_ptr<vector<float>> odd_counts = make_shared<vector<float>>( *odd_spectrum->gamma_counts() );
  for( size_t i = 0; i < odd_added.size(); ++i )
    (*odd_counts)[i] += static_cast<float>( odd_added[i] );
  odd_spectrum->set_gamma_counts( odd_counts, static_cast<float>(sm_live_time), static_cast<float>(sm_live_time) );

  MakeDrfCalc::SkewFitSpectrum odd_input;
  odd_input.spectrum = odd_spectrum;
  for( const vector<double> &line : lines )
    odd_input.peaks.push_back( make_roi_peak( eu152, line[0], line[1], line[2],
                                              line[0] - 9.0*line[1], line[0] + 5.0*line[1], odd_spectrum ) );
  odd_input.fitPeaks = odd_input.peaks;

  const MakeDrfCalc::SkewFit shared = MakeDrfCalc::fitSharedSkew( { odd_input }, PeakDef::GadrasGeneric, nullptr, options );
  options.fitForEachRoi = { true, true, false, false, false, false };
  const MakeDrfCalc::SkewFit capped = MakeDrfCalc::fitSharedSkew( { odd_input }, PeakDef::GadrasGeneric, nullptr, options );
  options.eachRoiMaxAreaChange = 0.10;
  const MakeDrfCalc::SkewFit each = MakeDrfCalc::fitSharedSkew( { odd_input }, PeakDef::GadrasGeneric, nullptr, options );
  BOOST_REQUIRE_MESSAGE( shared.error.empty() && each.error.empty() && capped.error.empty(), shared.error + each.error + capped.error );
  BOOST_REQUIRE( (shared.peaks.size() == 1) && (each.peaks.size() == 1) && (capped.peaks.size() == 1) );
  BOOST_REQUIRE( (shared.peaks[0].size() == lines.size()) && (each.peaks[0].size() == lines.size())
                 && (capped.peaks[0].size() == lines.size()) );

  // (the odd line's area has to move by more than the default 3 % for it: that is not let happen)
  BOOST_REQUIRE( capped.peaks[0][odd_line] && shared.peaks[0][odd_line] );
  BOOST_CHECK_CLOSE( capped.peaks[0][odd_line]->amplitude(), shared.peaks[0][odd_line]->amplitude(), 1.0E-6 );
  BOOST_CHECK_EQUAL( shared.numRoisWithOwnValues, 0u );
  BOOST_CHECK_GE( each.numRoisWithOwnValues, 1u );

  // (the preferences keep the shared values)
  BOOST_REQUIRE( each.prefs && each.prefs->m_lower_energy_skew[0].has_value() && shared.prefs->m_lower_energy_skew[0].has_value() );
  BOOST_CHECK_CLOSE( *each.prefs->m_lower_energy_skew[0], *shared.prefs->m_lower_energy_skew[0], 1.0E-6 );

  const shared_ptr<const PeakDef> &odd_shared = shared.peaks[0][odd_line], &odd_each = each.peaks[0][odd_line];
  BOOST_REQUIRE( odd_shared && odd_each );
  BOOST_CHECK_GT( odd_each->coefficient( PeakDef::SkewPar0 ), odd_shared->coefficient( PeakDef::SkewPar0 ) );
  BOOST_TEST_MESSAGE( "odd line area: shared values " << odd_shared->amplitude() << " (Skew0 " << odd_shared->coefficient( PeakDef::SkewPar0 )
                      << "), its own " << odd_each->amplitude() << " (Skew0 " << odd_each->coefficient( PeakDef::SkewPar0 ) << ")" );
  BOOST_CHECK_CLOSE( odd_each->amplitude(), lines[odd_line][2], 1.5 );
  BOOST_CHECK_LT( fabs( odd_each->amplitude() - lines[odd_line][2] ), fabs( odd_shared->amplitude() - lines[odd_line][2] ) );
}//BOOST_AUTO_TEST_CASE( peak_shape_gadras_fit_all )


BOOST_AUTO_TEST_CASE( monte_carlo_response_is_of_its_geometry )
{
  set_data_dir();

  Workspace ws;
  const Workspace::Geometry geom = hpge_geometry();
  ws.setGeometry( geom );
  BOOST_CHECK( !ws.mcResponse() );

  // A response has to be there, and of the workspace's geometry
  BOOST_CHECK_THROW( ws.setMcResponse( Workspace::McResponse() ), std::runtime_error );

  const shared_ptr<ceelo::DetectorResponse> response = make_shared<ceelo::DetectorResponse>();
  response->descriptor = *geom.descriptor;
  Workspace::McResponse mc;
  mc.response = response;
  mc.madeWith = "a test";
  BOOST_CHECK_NO_THROW( ws.setMcResponse( mc ) );
  BOOST_REQUIRE( ws.mcResponse() );
  BOOST_CHECK_EQUAL( ws.mcResponse()->madeWith, "a test" );

  // The same geometry given again keeps it; changes to the entries do too
  ws.setGeometry( hpge_geometry() );
  BOOST_CHECK( ws.mcResponse() );
  const int id = ws.addOrReplaceEntry( make_entry( "an entry", 20.0*PhysicalUnits::cm ) );
  BOOST_CHECK( ws.mcResponse() );
  ws.removeEntry( id );
  BOOST_CHECK( ws.mcResponse() );

  // Another geometry does not: nor does just a diameter, nor clearing
  DetectorGeometryState state = DetectorGeometryCalc::fromDescriptor( *geom.descriptor, 6 );
  state.dim2 = "50 mm";
  Workspace::Geometry shorter;
  shorter.descriptor = make_shared<const ceelo::GeometryDescriptor>( DetectorGeometryCalc::toDescriptor( state ) );
  ws.setGeometry( shorter );
  BOOST_CHECK( !ws.mcResponse() );
  BOOST_CHECK_THROW( ws.setMcResponse( mc ), std::runtime_error );  //it is of the geometry before

  ws.setGeometry( geom );
  ws.setMcResponse( mc );
  ws.setGeometry( disk_geometry() );
  BOOST_CHECK( !ws.mcResponse() );
  BOOST_CHECK_THROW( ws.setMcResponse( mc ), std::runtime_error );

  ws.setGeometry( geom );
  ws.setMcResponse( mc );
  ws.clear();
  BOOST_CHECK( !ws.mcResponse() );
}//BOOST_AUTO_TEST_CASE( monte_carlo_response_is_of_its_geometry )
