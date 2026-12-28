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
#include <atomic>
#include <chrono>
#include <memory>
#include <random>
#include <string>
#include <thread>
#include <vector>
#include <stdexcept>
#include <algorithm>
#include <functional>

#define BOOST_TEST_MODULE SceneFit_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/SceneFit.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/JointPeakPlanner.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/MassAttenuationTool.h"

using namespace std;

namespace
{
const PeakFitUtils::CoarseResolutionType nai = PeakFitUtils::CoarseResolutionType::Low;

void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  string datadir;
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }
  SpecUtils::ireplace_all( datadir, "%20", " " );
  if( datadir.empty() )
  {
    for( const char *d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
      {
        datadir = d;
        break;
      }
    }
  }
  if( datadir.empty() )
    throw runtime_error( "Could not find data directory" );
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( datadir, "sandia.decay.xml" ) );
  if( !DecayDataBaseServer::database() )
    throw runtime_error( "Failed to load decay database" );
  InterSpec::setStaticDataDirectory( datadir );
}//set_data_dir()


RelActCalcAuto::SrcVariant source( const string &name )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( const SandiaDecay::Nuclide * const nuclide = db->nuclide( name ) )
    return RelActCalcAuto::SrcVariant( nuclide );
  const SandiaDecay::Element * const element = db->element( name );
  BOOST_REQUIRE( element );
  return RelActCalcAuto::SrcVariant( element );
}

struct Emitter
{
  string name;
  double area;    // of its strongest line above 100 keV (or at all, if it has none there)
  double lead = 0.0;   // g/cm2 around it
};//struct Emitter

/** About a 3x3 inch NaI's full-energy efficiency. */
double efficiency( const double energy )
{
  return std::min( 1.0, 150.0/energy );
}

/** Energies of an emitter's lines, and their peaks' areas. */
vector<pair<double,double>> peak_areas( const Emitter &emitter )
{
  vector<pair<double,double>> answer;
  double strongest = 0.0, strongest_low = 0.0;
  for( const SceneFit::detail::Photon &p : SceneFit::detail::make_source( source( emitter.name ) ).photons )
  {
    const double mu = MassAttenuation::massAttenuationCoefficientElement( 82, p.energy ) * PhysicalUnits::g / PhysicalUnits::cm2;
    answer.emplace_back( p.energy, p.yield * std::exp( -emitter.lead * mu ) * efficiency( p.energy ) );
    double &which = (p.energy > 100.0) ? strongest : strongest_low;
    which = std::max( which, answer.back().second );
  }
  if( strongest < 0.01*strongest_low )
    strongest = strongest_low;
  for( pair<double,double> &p : answer )
    p.second *= emitter.area / strongest;
  return answer;
}//peak_areas(...)

double nai_fwhm( const double energy )
{
  return FitPeaksForNuclides::detail::class_shape_fwhm( nai, energy );
}

/** Counts of an NaI-like spectrum: each source's lines on a falling continuum, plus `flat` counts per keV; Poisson
 fluctuated with a fixed seed.  `resolution` scales the peak widths `fwhm`. */
shared_ptr<SpecUtils::Measurement> spectrum( const vector<Emitter> &emitters, const double flat, const size_t num_channel = 1024,
                                             const unsigned seed = 1, const double gain = 1.0,
                                             const double resolution = 1.0,
                                             const std::function<double(double)> &fwhm = nai_fwhm )
{
  set_data_dir();
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, { 0.0f, static_cast<float>( gain*3000.0/num_channel ) }, {} );
  const vector<float> &edges = *cal->channel_energies();
  vector<double> mean( num_channel, 0.0 );
  for( size_t i = 0; i < num_channel; ++i )
  {
    const double e = 0.5*(edges[i] + edges[i+1]);
    if( e > 25.0 )
      mean[i] += flat * (1.0 + 4.0*std::exp( -e/200.0 )) * (edges[i+1] - edges[i]);
  }
  for( const Emitter &emitter : emitters )
  {
    for( const pair<double,double> &p : peak_areas( emitter ) )
    {
      const double energy = p.first, area = p.second;
      if( (energy < 26.0) || (area < 0.1) )
        continue;
      const PeakDef line( energy, resolution*fwhm( energy )/2.35482, area );
      const double edge = energy / (1.0 + 511.0/(2.0*energy));
      for( size_t i = 0; i < num_channel; ++i )
      {
        mean[i] += line.gauss_integral( edges[i], edges[i+1] );
        // About as many Compton events as counts in the peak
        if( (edges[i] > 25.0) && (edges[i] < edge) )
          mean[i] += area * (edges[i+1] - edges[i]) / edge;
      }
    }
  }
  auto counts = make_shared<vector<float>>( num_channel, 0.0f );
  mt19937 generator( seed );
  for( size_t i = 0; i < num_channel; ++i )
    (*counts)[i] = static_cast<float>( (mean[i] > 0.0) ? poisson_distribution<int>( mean[i] )( generator ) : 0 );
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( counts, 300.0f, 300.0f );
  meas->set_energy_calibration( cal );
  return meas;
}//spectrum(...)

/** Gives a spectrum a curved energy scale: what is at an energy shows at `seen_at( energy )`. */
void bend_scale( SpecUtils::Measurement &meas, const std::function<double(double)> &seen_at )
{
  vector<float> edges( *meas.channel_energies() );
  for( float &e : edges )
    e = static_cast<float>( seen_at( std::max( e, 1.0f ) ) );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_lower_channel_energy( meas.num_gamma_channels(), std::move( edges ) );
  meas.set_energy_calibration( cal );
}//bend_scale(...)

vector<shared_ptr<const PeakDef>> search( const shared_ptr<const SpecUtils::Measurement> &fg,
                                          const PeakFitUtils::CoarseResolutionType det_type = nai )
{
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
  return ExperimentalAutomatedPeakSearch::search_for_peaks( fg, nullptr, nullptr, true, prefs );
}

/** With the automated search's peaks, except for channels so coarse that the search refuses them. */
JointPeakPlanner::Result fit( const shared_ptr<const SpecUtils::Measurement> &fg, const vector<string> &names,
                              const shared_ptr<const SpecUtils::Measurement> &bg = nullptr,
                              const SceneFit::Options &options = SceneFit::Options(),
                              const PeakFitUtils::CoarseResolutionType det_type = nai )
{
  vector<RelActCalcAuto::SrcVariant> sources;
  for( const string &name : names )
    sources.push_back( source( name ) );
  const vector<shared_ptr<const PeakDef>> found = (fg->num_gamma_channels() < 128) ? vector<shared_ptr<const PeakDef>>() : search( fg, det_type );
  return SceneFit::fit( fg, bg, sources, found, det_type, nullptr, options );
}

const PeakDef *peak_at( const vector<PeakDef> &peaks, const double energy )
{
  for( const PeakDef &p : peaks )
  {
    if( std::fabs( p.mean() - energy ) < 0.5*p.fwhm() )
      return &p;
  }
  return nullptr;
}

size_t num_peaks_of( const vector<PeakDef> &peaks, const string &name )
{
  const SandiaDecay::Nuclide * const nuclide = RelActCalcAuto::nuclide( source( name ) );
  return std::count_if( begin(peaks), end(peaks), [nuclide]( const PeakDef &p ){ return p.parentNuclide() == nuclide; } );
}
}//namespace


// The solution must satisfy the optimality conditions, with columns that duplicate each other and free variables
BOOST_AUTO_TEST_CASE( nonnegative_solver_is_optimal )
{
  mt19937 generator( 7 );
  normal_distribution<double> normal;
  for( int trial = 0; trial < 50; ++trial )
  {
    const size_t n = 12, m = 20;
    vector<vector<double>> X( n, vector<double>( m ) );
    for( vector<double> &column : X )
    {
      for( double &x : column )
        x = std::fabs( normal( generator ) );
    }
    X[5] = X[4];
    vector<double> y( m ), A( n*n, 0.0 ), b( n, 0.0 );
    for( double &v : y )
      v = 3.0*normal( generator );
    for( size_t i = 0; i < n; ++i )
    {
      for( size_t k = 0; k < m; ++k )
      {
        b[i] += X[i][k]*y[k];
        for( size_t j = 0; j < n; ++j )
          A[i*n + j] += X[i][k]*X[j][k];
      }
    }
    vector<bool> nonneg( n, true );
    nonneg[0] = nonneg[7] = false;
    const vector<double> x = SceneFit::detail::solve_nonneg( A, b, nonneg );
    BOOST_REQUIRE_EQUAL( x.size(), n );
    for( size_t i = 0; i < n; ++i )
    {
      double gradient = -b[i];
      for( size_t j = 0; j < n; ++j )
        gradient += A[i*n + j]*x[j];
      const double tolerance = 1.0E-5*(1.0 + std::fabs( b[i] ));
      if( nonneg[i] )
      {
        BOOST_CHECK_GE( x[i], 0.0 );
        BOOST_CHECK_GE( gradient, -tolerance );
      }
      if( !nonneg[i] || (x[i] > 1.0E-6) )
        BOOST_CHECK_SMALL( gradient, tolerance );
    }
  }//for( trials )
}


BOOST_AUTO_TEST_CASE( source_lines )
{
  const SceneFit::detail::Source cs137 = SceneFit::detail::make_source( source( "Cs137" ) );
  BOOST_CHECK_EQUAL( cs137.atomic_number, 55 );
  BOOST_CHECK( !cs137.is_element );
  double gamma = 0.0, xray = 0.0;
  for( const SceneFit::detail::Photon &p : cs137.photons )
  {
    if( std::fabs( p.energy - 661.66 ) < 0.1 )
      gamma += p.xray ? 0.0 : p.yield;
    if( (p.energy > 31.0) && (p.energy < 38.0) )
      xray += p.xray ? p.yield : 0.0;
  }
  BOOST_CHECK_CLOSE( gamma, 0.85, 2.0 );
  BOOST_CHECK_CLOSE( xray, 0.07, 15.0 );

  const SceneFit::detail::Source lead = SceneFit::detail::make_source( source( "Pb" ) );
  BOOST_CHECK( lead.is_element );
  BOOST_REQUIRE( !lead.photons.empty() );
  BOOST_CHECK( lead.photons.front().xray );

  BOOST_CHECK_GT( SceneFit::detail::nuclide_library().size(), 80 );
  for( const SceneFit::detail::Source &s : SceneFit::detail::nuclide_library() )
    BOOST_CHECK_MESSAGE( !s.photons.empty(), s.name << " has no photons" );
}


BOOST_AUTO_TEST_CASE( finds_the_lines_and_their_areas )
{
  const double area = 5000.0;
  const JointPeakPlanner::Result result = fit( spectrum( { { "Cs137", area }, { "Co60", area } }, 5.0 ), { "Cs137", "Co60" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  for( const double energy : { 661.66, 1173.2, 1332.5 } )
  {
    const PeakDef * const p = peak_at( result.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p, energy << " keV not found" );
    const double expected = (energy == 1332.5) ? area*efficiency( 1332.5 )/efficiency( 1173.2 ) : area;
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - expected ) < 0.1*expected, energy << " keV: " << p->amplitude() << " counts, not " << expected );
    BOOST_CHECK_GT( p->amplitudeUncert(), 0.5*std::sqrt( expected ) );
    BOOST_CHECK_LT( p->amplitudeUncert(), 6.0*std::sqrt( expected ) );
    BOOST_CHECK_SMALL( p->fwhm() / FitPeaksForNuclides::detail::class_shape_fwhm( nai, energy ) - 1.0, 0.1 );
  }
  // Peaks are in order, and of the sources asked for
  for( size_t i = 0; i < result.peaks.size(); ++i )
  {
    BOOST_CHECK( result.peaks[i].parentNuclide() );
    BOOST_CHECK( !i || (result.peaks[i-1].mean() <= result.peaks[i].mean()) );
  }
}


// Counts do not depend on how fine the channels are, down to about one per FWHM
BOOST_AUTO_TEST_CASE( coarse_channels )
{
  const double area = 5000.0;
  for( const size_t num_channel : { size_t(4096), size_t(256), size_t(64) } )
  {
    const JointPeakPlanner::Result result = fit( spectrum( { { "Cs137", area } }, 5.0, num_channel ), { "Cs137" } );
    BOOST_REQUIRE_MESSAGE( result.ok, result.error );
    const PeakDef * const p = peak_at( result.peaks, 661.66 );
    BOOST_REQUIRE_MESSAGE( p, "not found with " << num_channel << " channels" );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - area ) < 0.12*area, num_channel << " channels: " << p->amplitude() << " counts" );
  }
}


// The first thing an I125 spectrum shows is its x-ray peak: not the detector's turn-on, nor scatter, however coarse
// the channels
BOOST_AUTO_TEST_CASE( a_lone_xray_peak )
{
  for( const size_t num_channel : { size_t(1024), size_t(256) } )
  {
    const JointPeakPlanner::Result result = fit( spectrum( { { "I125", 50000.0 } }, 1.0, num_channel ), { "I125" } );
    BOOST_REQUIRE_MESSAGE( result.ok, result.error );
    double area = 0.0;
    for( const PeakDef &p : result.peaks )
      area += (p.mean() < 40.0) ? p.amplitude() : 0.0;
    BOOST_CHECK_MESSAGE( area > 50000.0, num_channel << " channels: " << area << " counts" );
  }
}


// A detector twice as good as its class: the strong search peaks say so
BOOST_AUTO_TEST_CASE( much_better_resolution_than_the_class )
{
  const double area = 10000.0;
  const JointPeakPlanner::Result result = fit( spectrum( { { "Co57", area } }, 5.0, 2048, 1, 1.0, 0.45 ), { "Co57" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  const PeakDef * const p = peak_at( result.peaks, 122.1 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->fwhm()/FitPeaksForNuclides::detail::class_shape_fwhm( nai, 122.1 ) - 0.45, 0.07 );
  BOOST_CHECK_SMALL( p->amplitude() - area, 0.15*area );
}



// An H3D CZT's peaks, as measured: several times narrower than the CZT class's at low energy, and wider at 2.6 MeV
BOOST_AUTO_TEST_CASE( widths_that_do_not_grow_like_the_class )
{
  const PeakFitUtils::CoarseResolutionType czt = PeakFitUtils::CoarseResolutionType::CZT;
  const auto fwhm_through = []( const vector<pair<double,double>> &seen, const double energy ) -> double {
    size_t i = 1;
    while( ((i + 1) < seen.size()) && (energy > seen[i].first) )
      ++i;
    const double t = std::log( std::max( energy, 150.0 )/seen[i-1].first ) / std::log( seen[i].first/seen[i-1].first );
    return seen[i-1].second * std::pow( seen[i].second/seen[i-1].second, t );
  };
  const auto h3d_fwhm = [&fwhm_through]( const double energy ) -> double {
    return fwhm_through( { { 150.0, 2.6 }, { 580.0, 4.4 }, { 766.0, 6.0 }, { 1001.0, 8.6 }, { 2614.0, 50.0 } }, energy );
  };
  const auto class_fwhm = [czt]( const double energy ){ return FitPeaksForNuclides::detail::class_shape_fwhm( czt, energy ); };
  const auto is_wider = []( const JointPeakPlanner::Result &result ) -> bool {
    return std::any_of( begin(result.trace), end(result.trace), []( const string &t ){ return t.find( "peaks are wider than usual" ) != string::npos; } );
  };
  const vector<Emitter> emitters{ { "Pu238", 100000.0, 4.0 }, { "U232", 15000.0, 4.0 } };
  const vector<string> names{ "Pu238", "U232" };

  const JointPeakPlanner::Result usual = fit( spectrum( emitters, 50.0, 3000, 1, 1.0, 1.0, class_fwhm ), names, nullptr, {}, czt );
  BOOST_REQUIRE_MESSAGE( usual.ok, usual.error );
  BOOST_CHECK( !is_wider( usual ) );

  const JointPeakPlanner::Result result = fit( spectrum( emitters, 50.0, 3000, 1, 1.0, 1.0, h3d_fwhm ), names, nullptr, {}, czt );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( is_wider( result ) );
  for( const pair<size_t,double> &line : { pair<size_t,double>( 0, 152.7 ), { 0, 766.4 }, { 0, 1001.0 }, { 1, 583.2 }, { 1, 2614.5 } } )
  {
    const Emitter &emitter = emitters[line.first];
    const double energy = line.second;
    double area = 0.0;
    for( const pair<double,double> &p : peak_areas( emitter ) )
      area += (std::fabs( p.first - energy ) < 1.0) ? p.second : 0.0;
    const PeakDef * const p = peak_at( result.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p, "no peak at " << energy << " keV, of " << area << " counts" );
    BOOST_CHECK_EQUAL( p->parentNuclide()->symbol, emitter.name );
    BOOST_CHECK_MESSAGE( std::fabs( p->fwhm()/h3d_fwhm( energy ) - 1.0 ) < 0.25, energy << " keV: " << p->fwhm() << " keV wide, not " << h3d_fwhm( energy ) );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - area ) < 0.2*area, energy << " keV: " << p->amplitude() << " counts, not " << area );
  }

  // The widest peak may be off its line as well (an H3D showed it at 2635 keV), by more than twice the width the fit
  //  first expects there: it must be recognized all the same, as only it tells how wide such peaks are
  const auto other_h3d_fwhm = [&fwhm_through]( const double energy ) -> double {
    return fwhm_through( { { 150.0, 2.6 }, { 580.0, 4.6 }, { 766.0, 6.9 }, { 1001.0, 8.0 }, { 2614.0, 40.0 } }, energy );
  };
  const auto seen_at = []( const double e ) -> double {
    return e * (1.0 + 0.012*std::clamp( std::log( e/1000.0 )/std::log( 2614.5/1000.0 ), 0.0, 1.0 ));
  };
  const shared_ptr<SpecUtils::Measurement> straight = spectrum( emitters, 50.0, 3000, 1, 1.0, 1.0, other_h3d_fwhm );
  const shared_ptr<SpecUtils::Measurement> bent = spectrum( emitters, 50.0, 3000, 1, 1.0, 1.0, other_h3d_fwhm );
  bend_scale( *bent, seen_at );
  const JointPeakPlanner::Result expected = fit( straight, names, nullptr, {}, czt ), off = fit( bent, names, nullptr, {}, czt );
  BOOST_REQUIRE_MESSAGE( expected.ok, expected.error );
  BOOST_REQUIRE_MESSAGE( off.ok, off.error );
  for( const double energy : { 766.4, 1001.0, 2614.5 } )
  {
    const PeakDef * const p = peak_at( off.peaks, seen_at( energy ) ), * const q = peak_at( expected.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p && q, "no peak for " << energy << " keV" );
    BOOST_CHECK_SMALL( p->mean() - seen_at( energy ), 0.1*p->fwhm() );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - q->amplitude() ) < 0.1*q->amplitude(),
                         energy << " keV: " << p->amplitude() << " counts, not " << q->amplitude() );
  }
}

BOOST_AUTO_TEST_CASE( an_absent_nuclide_gets_no_peaks )
{
  const JointPeakPlanner::Result result = fit( spectrum( { { "Cs137", 5000.0 } }, 5.0 ), { "Cs137", "Ba133", "Co60", "Eu152" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( peak_at( result.peaks, 661.66 ) );
  for( const char * const name : { "Ba133", "Co60", "Eu152" } )
    BOOST_CHECK_MESSAGE( !num_peaks_of( result.peaks, name ), name << " has a peak" );
}


// A strong nuclide nobody listed: named, never reported, and it does not spoil what was asked for
BOOST_AUTO_TEST_CASE( a_hidden_nuclide_is_found )
{
  const double area = 2000.0;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", area }, { "Ba133", 20000.0 } }, 5.0 );
  const JointPeakPlanner::Result result = fit( fg, { "Cs137" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK_MESSAGE( std::any_of( begin(result.trace), end(result.trace), []( const string &t ){ return t.find( "Ba133" ) != string::npos; } ),
                       "Ba133 was not found" );
  const PeakDef * const p = peak_at( result.peaks, 661.66 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->amplitude() - area, 0.15*area );
  BOOST_CHECK_EQUAL( num_peaks_of( result.peaks, "Cs137" ), result.peaks.size() );
}


// A background record on other channels and with another live time: its line under the peak is part of the peak
BOOST_AUTO_TEST_CASE( background_record )
{
  const double area = 5000.0;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", area }, { "K40", 1500.0 } }, 5.0 );
  const shared_ptr<SpecUtils::Measurement> bg = spectrum( { { "K40", 4500.0 } }, 15.0, 1000, 2, 1.01 );
  bg->set_gamma_counts( bg->gamma_counts(), 900.0f, 900.0f );
  const JointPeakPlanner::Result result = fit( fg, { "Cs137", "Co60" }, bg );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  const PeakDef * const p = peak_at( result.peaks, 661.66 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->amplitude() - area, 0.1*area );
  BOOST_CHECK( !num_peaks_of( result.peaks, "Co60" ) );
}


// Without a background record nothing tells a source's line from the same line of the background: the source takes it
BOOST_AUTO_TEST_CASE( without_a_record_the_source_takes_the_peak )
{
  const JointPeakPlanner::Result na22 = fit( spectrum( { { "Na22", 5000.0 }, { "K40", 500.0 } }, 5.0 ), { "Na22" } );
  BOOST_REQUIRE_MESSAGE( na22.ok, na22.error );
  BOOST_CHECK( peak_at( na22.peaks, 511.0 ) );
  BOOST_CHECK( peak_at( na22.peaks, 1274.5 ) );

  const JointPeakPlanner::Result th228 = fit( spectrum( { { "Th228", 5000.0 }, { "Cs137", 5000.0 } }, 5.0 ), { "Cs137", "Th228" } );
  BOOST_REQUIRE_MESSAGE( th228.ok, th228.error );
  for( const double energy : { 238.6, 583.2, 2614.5 } )
  {
    const PeakDef * const p = peak_at( th228.peaks, energy );
    BOOST_CHECK_MESSAGE( p && (p->parentNuclide() == RelActCalcAuto::nuclide( source( "Th228" ) )), energy << " keV is not Th228's" );
  }
}


// The end channels may hold everything beyond the detector's range
BOOST_AUTO_TEST_CASE( overflow_channels_are_not_fit )
{
  const double area = 5000.0;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", area } }, 5.0 );
  auto counts = make_shared<vector<float>>( *fg->gamma_counts() );
  counts->front() = counts->back() = 1.0E6f;
  fg->set_gamma_counts( counts, 300.0f, 300.0f );
  const JointPeakPlanner::Result result = fit( fg, { "Cs137" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  const PeakDef * const p = peak_at( result.peaks, 661.66 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->amplitude() - area, 0.1*area );
}


// The energy scale is off by about a sixth of a FWHM: the lines move together
BOOST_AUTO_TEST_CASE( shifted_energy_scale )
{
  const double area = 5000.0, gain = 1.01;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", area }, { "Co60", area } }, 5.0, 1024, 1, 1.0 );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, { 0.0f, static_cast<float>( gain*3000.0/1024 ) }, {} );
  fg->set_energy_calibration( cal );
  const JointPeakPlanner::Result result = fit( fg, { "Cs137", "Co60" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  const PeakDef * const p = peak_at( result.peaks, 1332.5*gain );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->mean() - 1332.5*gain, 0.1*p->fwhm() );

  // ... unless told not to
  SceneFit::Options held;
  held.fit_energy_scale = false;
  const JointPeakPlanner::Result fixed = fit( fg, { "Cs137", "Co60" }, nullptr, held );
  BOOST_REQUIRE_MESSAGE( fixed.ok, fixed.error );
  const PeakDef * const q = peak_at( fixed.peaks, 1332.5 );
  BOOST_REQUIRE( q );
  BOOST_CHECK_SMALL( q->mean() - 1332.5, 0.1 );
}


// A detector whose energy scale is right up to 700 keV and reads 3 % high at 2614 keV (0.6 FWHM), as real ones can: the
//  peak there is the source's, not another's
BOOST_AUTO_TEST_CASE( curved_energy_scale )
{
  const auto seen_at = []( const double e ) -> double {
    return e * (1.0 + 0.03*std::clamp( std::log( e/700.0 )/std::log( 2614.5/700.0 ), 0.0, 1.0 ));
  };
  const auto is_curved = []( const JointPeakPlanner::Result &result ) -> bool {
    return std::any_of( begin(result.trace), end(result.trace), []( const string &t ){ return t.find( "scale is curved" ) != string::npos; } );
  };
  const vector<Emitter> emitters{ { "Th228", 20000.0 } };
  const shared_ptr<SpecUtils::Measurement> straight = spectrum( emitters, 2.0 ), bent = spectrum( emitters, 2.0 );
  bend_scale( *bent, seen_at );

  const JointPeakPlanner::Result expected = fit( straight, { "Th228" } ), result = fit( bent, { "Th228" } );
  BOOST_REQUIRE_MESSAGE( expected.ok, expected.error );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( !is_curved( expected ) );
  BOOST_CHECK( is_curved( result ) );
  BOOST_CHECK( expected.notes.empty() );
  BOOST_CHECK( std::any_of( begin(result.notes), end(result.notes), []( const string &t ){ return t.find( "calibration appears curved" ) != string::npos; } ) );
  BOOST_CHECK_EQUAL( num_peaks_of( result.peaks, "Th228" ), result.peaks.size() );
  for( const double energy : { 238.6, 583.2, 860.6, 2614.5 } )
  {
    const PeakDef * const p = peak_at( result.peaks, seen_at( energy ) ), * const q = peak_at( expected.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p && q, "no peak for " << energy << " keV" );
    BOOST_CHECK_SMALL( p->mean() - seen_at( energy ), 0.1*p->fwhm() );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - q->amplitude() ) < 0.1*q->amplitude(),
                         energy << " keV: " << p->amplitude() << " counts, not " << q->amplitude() );
  }

  // ... unless told to keep the scale
  SceneFit::Options held;
  held.fit_energy_scale = false;
  const JointPeakPlanner::Result fixed = fit( bent, { "Th228" }, nullptr, held );
  BOOST_REQUIRE_MESSAGE( fixed.ok, fixed.error );
  BOOST_CHECK( !is_curved( fixed ) );
}


/** A copy with other counts, live time or channels. */
shared_ptr<SpecUtils::Measurement> changed( const shared_ptr<const SpecUtils::Measurement> &meas, const vector<float> &counts,
                                            const float live_time = 300.0f )
{
  auto answer = make_shared<SpecUtils::Measurement>( *meas );
  answer->set_gamma_counts( make_shared<vector<float>>( counts ), live_time, live_time );
  return answer;
}

bool has_note( const JointPeakPlanner::Result &result, const string &part )
{
  return std::any_of( begin(result.notes), end(result.notes), [&part]( const string &n ){ return n.find( part ) != string::npos; } );
}

/** Checks the areas and widths of some lines of an NaI-like spectrum(). */
void check_lines( const JointPeakPlanner::Result &result, const Emitter &emitter, const vector<double> &energies, const string &what )
{
  BOOST_REQUIRE_MESSAGE( result.ok, what << ": " << result.error );
  for( const double energy : energies )
  {
    double area = 0.0;    // with what is under the same peak
    for( const pair<double,double> &p : peak_areas( emitter ) )
      area += (std::fabs( p.first - energy ) < 0.5*nai_fwhm( energy )) ? p.second : 0.0;
    const PeakDef * const p = peak_at( result.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p, what << ": no peak at " << energy << " keV" );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - area ) < 0.2*area, what << ", " << energy << " keV: " << p->amplitude() << " counts, not " << area );
    BOOST_CHECK_MESSAGE( std::fabs( p->fwhm()/nai_fwhm( energy ) - 1.0 ) < 0.15, what << ", " << energy << " keV: "
                         << p->fwhm()/nai_fwhm( energy ) << " times the right width" );
  }
}


// Nothing below a threshold: that is not a spectrum without counts there
BOOST_AUTO_TEST_CASE( a_high_threshold )
{
  const Emitter ra226{ "Ra226", 20000.0 };
  const shared_ptr<SpecUtils::Measurement> whole = spectrum( { ra226 }, 5.0 );
  for( const double threshold : { 100.0, 160.0, 230.0, 320.0 } )
  {
    vector<float> counts( *whole->gamma_counts() );
    for( size_t i = 0; (i < counts.size()) && (whole->gamma_channel_lower( i ) < threshold); ++i )
      counts[i] = 0.0f;
    vector<double> energies{ 295.2, 351.9, 609.3, 1120.3, 1764.5 };
    energies.erase( begin(energies), std::upper_bound( begin(energies), end(energies), threshold + 60.0 ) );
    check_lines( fit( changed( whole, counts ), { "Ra226" } ), ra226, energies, "threshold at " + std::to_string( threshold ) );
  }
}


// All counts below the range may be in the first channel
BOOST_AUTO_TEST_CASE( underflow_in_the_first_channel )
{
  const Emitter co60{ "Co60", 3000.0 };
  for( const size_t num_channel : { size_t(256), size_t(512), size_t(1024) } )
  {
    const shared_ptr<SpecUtils::Measurement> clean = spectrum( { co60 }, 5.0, num_channel );
    for( const float underflow : { 0.0f, 1.0E4f, 1.0E6f } )
    {
      vector<float> counts( *clean->gamma_counts() );
      counts[0] = underflow;
      check_lines( fit( changed( clean, counts ), { "Co60" } ), co60, { 1173.2, 1332.5 },
                   std::to_string( num_channel ) + " channels, " + std::to_string( underflow ) + " counts in the first" );
    }
  }
}


// More K40 than the background record has: the record's own line can not take it all, not without a price
BOOST_AUTO_TEST_CASE( more_of_a_nuclide_than_in_the_background )
{
  for( const pair<double,float> &c : { pair<double,float>( 1500.0, 300.0f ), { 2000.0, 60.0f }, { 1000.0, 1200.0f } } )
  {
    // (the record is of 1000 counts per 300 s in every case)
    const double in_record = 1000.0*c.second/300.0;
    const shared_ptr<SpecUtils::Measurement> one = spectrum( { { "K40", in_record } }, 5.0*c.second/300.0, 1024, 2 );
    const JointPeakPlanner::Result result = fit( spectrum( { { "Cs137", 5000.0 }, { "K40", c.first } }, 5.0 ), { "K40", "Cs137" },
                                                 changed( one, *one->gamma_counts(), c.second ) );
    BOOST_REQUIRE_MESSAGE( result.ok, result.error );
    BOOST_CHECK_EQUAL( num_peaks_of( result.peaks, "Cs137" ) > 0, true );
    // Not when it is only the background's, whatever the record's live time
    const bool more = (c.first > 1001.0);
    BOOST_CHECK_MESSAGE( (num_peaks_of( result.peaks, "K40" ) == 1) == more, num_peaks_of( result.peaks, "K40" ) << " K40 peaks for " << c.first
                         << " counts, with a background record of " << c.second << " s" );
    BOOST_CHECK_EQUAL( result.absent_sources.size(), more ? 0 : 1 );
  }
}


// CeBr3 has no La138
BOOST_AUTO_TEST_CASE( only_lanthanum_detectors_show_la138 )
{
  const PeakFitUtils::CoarseResolutionType cebr = PeakFitUtils::CoarseResolutionType::MedRes;
  const auto fwhm = [cebr]( const double energy ){ return FitPeaksForNuclides::detail::class_shape_fwhm( cebr, energy ); };
  for( const unsigned seed : { 1u, 2u, 3u, 4u, 5u, 6u } )
  {
    const JointPeakPlanner::Result result = fit( spectrum( { { "Cs137", 5000.0 }, { "K40", 600.0 } }, 2.0, 1024, seed, 1.0, 1.0, fwhm ),
                                                 { "Cs137", "K40" }, nullptr, {}, cebr );
    BOOST_REQUIRE_MESSAGE( result.ok, result.error );
    const PeakDef * const p = peak_at( result.peaks, 1460.8 );
    BOOST_REQUIRE_MESSAGE( p, "no K40 peak, seed " << seed );
    BOOST_CHECK_SMALL( p->amplitude() - 600.0, 150.0 );
    BOOST_CHECK_LT( p->amplitudeUncert(), 100.0 );
    BOOST_CHECK( !has_note( result, "La138" ) );
  }
}


// A spectrum that starts or ends between the lines: no peaks where there are no data, and no word on them
BOOST_AUTO_TEST_CASE( lines_outside_the_spectrum )
{
  const shared_ptr<SpecUtils::Measurement> whole = spectrum( { { "U235", 20000.0 } }, 5.0 );
  const size_t first = whole->find_gamma_channel( 199.0f );
  const vector<float> &energies = *whole->channel_energies(), &counts = *whole->gamma_counts();
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_lower_channel_energy( counts.size() - first, vector<float>( begin(energies) + first, end(energies) ) );
  auto part = make_shared<SpecUtils::Measurement>();
  part->set_gamma_counts( make_shared<vector<float>>( begin(counts) + first, end(counts) ), 300.0f, 300.0f );
  part->set_energy_calibration( cal );
  const JointPeakPlanner::Result cut = fit( part, { "U235" } );
  BOOST_REQUIRE_MESSAGE( cut.ok, cut.error );
  for( const PeakDef &p : cut.peaks )
  {
    BOOST_CHECK_MESSAGE( p.mean() > energies[first], "a peak at " << p.mean() << " keV, data from " << energies[first] << " keV" );
    BOOST_CHECK_GE( p.continuum()->lowerEnergy(), energies[first] );
  }

  // LaBr3's own peak near 1460 keV matters only if the spectrum gets there
  const PeakFitUtils::CoarseResolutionType labr = PeakFitUtils::CoarseResolutionType::LaBr;
  const JointPeakPlanner::Result low = fit( spectrum( { { "Cs137", 5000.0 } }, 5.0, 1024, 1, 1.0/3.0 ), { "Cs137", "K40" }, nullptr, {}, labr );
  BOOST_REQUIRE_MESSAGE( low.ok, low.error );
  BOOST_CHECK( !has_note( low, "La138" ) );
}


BOOST_AUTO_TEST_CASE( what_was_left_out_is_said )
{
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", 5000.0 }, { "Eu152", 5000.0 } }, 5.0 );
  const JointPeakPlanner::Result result = fit( fg, { "Cs137", "Eu152", "Co60", "Ir192" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( result.absent_sources == (vector<string>{ "Co60", "Ir192" }) );

  const JointPeakPlanner::Result no_time = fit( changed( fg, *fg->gamma_counts(), 0.0f ), { "Cs137", "Eu152" }, spectrum( {}, 5.0, 1024, 2 ) );
  BOOST_REQUIRE_MESSAGE( no_time.ok, no_time.error );
  BOOST_CHECK( has_note( no_time, "background spectrum was not used" ) );
}


// A peak of a nuclide that is not listed, 0.4 FWHM from a line of a listed one that is weak: no reason to bend the scale
BOOST_AUTO_TEST_CASE( an_unlisted_peak_does_not_bend_the_scale )
{
  // Ra226's 1764.5 keV beside Y88's 1836.1 keV; Y88's 898 keV peak says how strong that is
  const JointPeakPlanner::Result result = fit( spectrum( { { "Y88", 2000.0 }, { "Ra226", 40000.0 } }, 2.0 ), { "Y88" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( std::none_of( begin(result.trace), end(result.trace), []( const string &t ){ return t.find( "scale is curved" ) != string::npos; } ) );
  BOOST_CHECK( peak_at( result.peaks, 898.0 ) );
}


BOOST_AUTO_TEST_CASE( bad_input_fails_without_throwing )
{
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", 5000.0 } }, 5.0 );
  const vector<shared_ptr<const PeakDef>> none;
  const vector<RelActCalcAuto::SrcVariant> cs137{ source( "Cs137" ) };
  BOOST_CHECK( !SceneFit::fit( nullptr, nullptr, cs137, none, nai, nullptr, {} ).ok );
  BOOST_CHECK( !SceneFit::fit( fg, nullptr, {}, none, nai, nullptr, {} ).ok );
  BOOST_CHECK( !SceneFit::fit( fg, nullptr, cs137, none, PeakFitUtils::CoarseResolutionType::High, nullptr, {} ).ok );

  const shared_ptr<SpecUtils::Measurement> empty = spectrum( {}, 0.0 );
  BOOST_CHECK( !SceneFit::fit( empty, nullptr, cs137, none, nai, nullptr, {} ).ok );

  // All of it above the tables' 3 MeV
  auto high = make_shared<SpecUtils::EnergyCalibration>();
  high->set_polynomial( 1024, { 3500.0f, 5.0f }, {} );
  const shared_ptr<SpecUtils::Measurement> alpha = spectrum( { { "Cs137", 5000.0 } }, 5.0 );
  alpha->set_energy_calibration( high );
  BOOST_CHECK( !SceneFit::fit( alpha, nullptr, cs137, none, nai, nullptr, {} ).ok );

  SceneFit::Options cancelled;
  cancelled.cancel_flag = make_shared<atomic_bool>( true );
  const JointPeakPlanner::Result result = SceneFit::fit( fg, nullptr, cs137, none, nai, nullptr, cancelled );
  BOOST_CHECK( !result.ok );
  BOOST_CHECK_EQUAL( result.error, "cancelled" );
}


// Cancelled from another thread, the app's entry point stops soon, says so, and gives no peaks
BOOST_AUTO_TEST_CASE( cancelled_while_fitting )
{
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Eu152", 20000.0 } }, 20.0 );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  config.use_scene_fit = true;
  vector<RelActCalcAuto::NucInputInfo> sources;
  for( const char * const name : { "Eu152", "Eu154", "Ra226", "Th232", "Pu239", "Pu240", "U235", "U238", "Ba133", "Ir192" } )
  {
    sources.emplace_back();
    sources.back().source = source( name );
  }
  const vector<shared_ptr<const PeakDef>> found = search( fg );
  const auto cancel = make_shared<atomic_bool>( false );
  thread canceller( [cancel](){
    this_thread::sleep_for( chrono::milliseconds( 100 ) );
    cancel->store( true );
  } );
  const FitPeaksForNuclides::PeakFitResult result = FitPeaksForNuclides::fit_peaks_for_nuclides( found, fg, sources, {}, nullptr,
                              nullptr, Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs, cancel );
  canceller.join();
  BOOST_CHECK( result.status == RelActCalcAuto::RelActAutoSolution::Status::UserCanceled );
  BOOST_CHECK( result.observable_peaks.empty() );
}


// What the scene fit can not do, the planner does
BOOST_AUTO_TEST_CASE( the_planner_takes_over_above_3_MeV )
{
  // Carbon's 1262, 3684 and 4945 keV capture lines
  set_data_dir();
  const ReactionGamma * const reactions = ReactionGammaServer::database();
  BOOST_REQUIRE( reactions );
  vector<const ReactionGamma::Reaction *> of_carbon;
  reactions->reactions( DecayDataBaseServer::database()->element( "C" ), of_carbon );
  const ReactionGamma::Reaction *capture = nullptr;
  for( const ReactionGamma::Reaction * const r : of_carbon )
  {
    if( r->name() == "C(n,g)" )
      capture = r;
  }
  BOOST_REQUIRE( capture );

  const size_t num_channel = 1024;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, { 0.0f, 6.0f }, {} );
  auto counts = make_shared<vector<float>>( num_channel, 20.0f );
  const vector<float> &edges = *cal->channel_energies();
  for( const pair<double,double> &line : { pair<double,double>{ 1261.8, 3000.0 }, { 3683.9, 2000.0 }, { 4945.3, 3000.0 } } )
  {
    const PeakDef peak( line.first, FitPeaksForNuclides::detail::class_shape_fwhm( nai, line.first )/2.35482, line.second );
    for( size_t i = 0; i < num_channel; ++i )
      (*counts)[i] += static_cast<float>( peak.gauss_integral( edges[i], edges[i+1] ) );
  }
  auto fg = make_shared<SpecUtils::Measurement>();
  fg->set_gamma_counts( counts, 300.0f, 300.0f );
  fg->set_energy_calibration( cal );

  const JointPeakPlanner::Result alone = SceneFit::fit( fg, nullptr, { RelActCalcAuto::SrcVariant( capture ) }, search( fg ), nai, nullptr, {} );
  BOOST_CHECK( !alone.ok );
  BOOST_CHECK_MESSAGE( alone.error.find( "3 MeV" ) != string::npos, alone.error );

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  vector<RelActCalcAuto::NucInputInfo> sources( 1 );
  sources[0].source = capture;
  vector<FitPeaksForNuclides::PeakFitResult> results;
  for( const bool use_scene_fit : { false, true } )
  {
    config.use_scene_fit = use_scene_fit;
    results.push_back( FitPeaksForNuclides::fit_peaks_for_nuclides( search( fg ), fg, sources, {}, nullptr, nullptr,
                                          Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs ) );
    BOOST_REQUIRE_MESSAGE( results.back().status == RelActCalcAuto::RelActAutoSolution::Status::Success, results.back().error_message );
  }
  BOOST_CHECK( !results[0].observable_peaks.empty() );
  BOOST_REQUIRE_EQUAL( results[0].observable_peaks.size(), results[1].observable_peaks.size() );
  for( size_t i = 0; i < results[0].observable_peaks.size(); ++i )
    BOOST_CHECK_CLOSE( results[0].observable_peaks[i].amplitude(), results[1].observable_peaks[i].amplitude(), 1.0E-6 );
}


// A nearly empty spectrum is no reason to fail, or to report anything
BOOST_AUTO_TEST_CASE( few_counts )
{
  const JointPeakPlanner::Result result = fit( spectrum( {}, 0.02 ), { "Cs137", "Co60" } );
  BOOST_CHECK_MESSAGE( result.ok, result.error );
  BOOST_CHECK( result.peaks.empty() );
}


// The detector's own 662 keV peak, beside a line that is asked for: the background record shows it, and wider than the
// generic curve; neither the fit nor the refit of the ROI may give its counts to the line, or move the line over
BOOST_AUTO_TEST_CASE( a_background_peak_beside_a_line )
{
  const double area = 3000.0;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Nb94", area }, { "Cs137", 7000.0 } }, 5.0, 1024, 1, 1.0, 1.15 );
  const shared_ptr<SpecUtils::Measurement> bg = spectrum( { { "Cs137", 7000.0 } }, 5.0, 1024, 2, 1.0, 1.15 );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  config.use_scene_fit = true;
  vector<RelActCalcAuto::NucInputInfo> sources( 1 );
  sources[0].source = source( "Nb94" );
  const FitPeaksForNuclides::PeakFitResult result = FitPeaksForNuclides::fit_peaks_for_nuclides( search( fg ), fg, sources,
                                    {}, bg, nullptr, Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef *nb94 = nullptr;
  for( const PeakDef &p : result.observable_peaks )
  {
    if( p.parentNuclide() && (std::fabs( p.mean() - 702.6 ) < 0.5*p.fwhm()) )
      nb94 = &p;
    // Handed over with its values held, but the user gets an ordinary peak
    BOOST_CHECK( p.fitFor( PeakDef::Mean ) && p.fitFor( PeakDef::GaussAmplitude ) );
  }
  BOOST_REQUIRE( nb94 );
  BOOST_CHECK_SMALL( nb94->mean() - 702.6, 0.15*nb94->fwhm() );
  BOOST_CHECK_SMALL( nb94->amplitude() - area, 0.15*area );
}


/** The peaks the app would get for these sources. */
static vector<PeakDef> delivered( const shared_ptr<const SpecUtils::Measurement> &fg, const vector<string> &names,
                                  const shared_ptr<const SpecUtils::Measurement> &bg )
{
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  config.use_scene_fit = true;
  vector<RelActCalcAuto::NucInputInfo> sources;
  for( const string &name : names )
  {
    sources.emplace_back();
    sources.back().source = source( name );
  }
  const FitPeaksForNuclides::PeakFitResult result = FitPeaksForNuclides::fit_peaks_for_nuclides( search( fg ), fg, sources,
                                    {}, bg, nullptr, Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  return result.observable_peaks;
}


// A broad hump of the background record, under a line that is asked for, is no peak beside it: the search only saw the line
BOOST_AUTO_TEST_CASE( a_background_hump_takes_no_counts )
{
  const double area = 50000.0;
  const vector<PeakDef> humps{ PeakDef( 113.0, 32.0/2.35482, 9000.0 ), PeakDef( 147.0, 37.0/2.35482, 9000.0 ) };
  shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Eu152", area } }, 20.0 ), bg = spectrum( {}, 20.0, 1024, 2 );
  for( const shared_ptr<SpecUtils::Measurement> &m : { fg, bg } )
  {
    auto counts = make_shared<vector<float>>( *m->gamma_counts() );
    for( const PeakDef &hump : humps )
    {
      for( size_t i = 0; i < counts->size(); ++i )
        (*counts)[i] += static_cast<float>( std::round( hump.gauss_integral( m->gamma_channel_lower( i ), m->gamma_channel_upper( i ) ) ) );
    }
    m->set_gamma_counts( counts, 300.0f, 300.0f );
  }
  const SandiaDecay::Nuclide * const eu152 = RelActCalcAuto::nuclide( source( "Eu152" ) );
  double of_source = 0.0, of_others = 0.0;
  for( const PeakDef &p : delivered( fg, { "Eu152" }, bg ) )
  {
    if( std::fabs( p.mean() - 121.8 ) < p.fwhm() )
      ((p.parentNuclide() == eu152) ? of_source : of_others) += p.amplitude();
  }
  BOOST_CHECK_CLOSE( of_source, area, 20.0 );
  BOOST_CHECK_LT( of_others, 0.02*area );
}


// A peak that is mostly one of the background record's is not given to a source with a weak line there; one with a strong
// line there keeps it, as the detector's own source may be what is asked for
BOOST_AUTO_TEST_CASE( a_check_source_in_the_background_record )
{
  const shared_ptr<SpecUtils::Measurement> bg = spectrum( { { "Cs137", 8000.0 } }, 5.0, 1024, 2 );
  // Am241's 662 keV line is a weak one, though it shows behind lead
  const JointPeakPlanner::Result other = fit( spectrum( { { "Am241", 3000.0, 4.0 }, { "Cs137", 8000.0 } }, 5.0 ), { "Am241" }, bg );
  BOOST_REQUIRE_MESSAGE( other.ok, other.error );
  const PeakDef * const p = peak_at( other.peaks, 661.66 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_MESSAGE( !p->parentNuclide(), p->mean() << " keV given to " << p->parentNuclide()->symbol );
  BOOST_CHECK_EQUAL( p->userLabel(), "background" );
  BOOST_CHECK( num_peaks_of( other.peaks, "Am241" ) );

  const JointPeakPlanner::Result own = fit( spectrum( { { "Cs137", 11000.0 } }, 5.0 ), { "Cs137" }, bg );
  BOOST_REQUIRE_MESSAGE( own.ok, own.error );
  const PeakDef * const q = peak_at( own.peaks, 661.66 );
  BOOST_REQUIRE( q );
  BOOST_CHECK( q->parentNuclide() );
  BOOST_CHECK_CLOSE( q->amplitude(), 11000.0, 10.0 );
}


// The 375 keV line of Pu239 and the 370 keV ones of Am241 are one peak on NaI, of whichever has more counts in it
BOOST_AUTO_TEST_CASE( two_sources_in_one_place_are_one_peak )
{
  const vector<string> names{ "Pu239", "Am241" };
  for( const double am241 : { 15000.0, 90000.0 } )
  {
    const JointPeakPlanner::Result result = fit( spectrum( { { "Pu239", 60000.0, 4.0 }, { "Am241", am241, 4.0 } }, 5.0 ), names );
    BOOST_REQUIRE_MESSAGE( result.ok, result.error );
    BOOST_CHECK( num_peaks_of( result.peaks, "Pu239" ) && num_peaks_of( result.peaks, "Am241" ) );
    for( size_t i = 1; i < result.peaks.size(); ++i )
    {
      const PeakDef &a = result.peaks[i-1], &b = result.peaks[i];
      BOOST_CHECK_MESSAGE( (b.mean() - a.mean()) > 0.45*b.fwhm(), "peaks at " << a.mean() << " and " << b.mean() << " keV" );
    }
  }
}


/** Counts of a LaBr3-like spectrum: K40, and the crystal's own La138, 36 % of it at 1440 keV and 64 % at 1472 keV, on a falling
 continuum; with an unshielded low-energy source whose peak is `low_area` counts. */
static shared_ptr<SpecUtils::Measurement> labr_spectrum( const double k40_area, const double crystal_area, const double low_area,
                                                         const unsigned seed )
{
  const size_t num_channel = 1024;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, { 0.0f, 3.0f }, {} );
  const vector<float> &edges = *cal->channel_energies();
  auto counts = make_shared<vector<float>>( num_channel, 0.0f );
  mt19937 generator( seed );
  for( size_t i = 0; i < num_channel; ++i )
  {
    double mean = (edges[i] > 15.0) ? 3.0*(0.3 + 8.0*std::exp( -edges[i]/250.0 )) : 0.0;
    for( const pair<double,double> &line : { pair<double,double>{ 1440.3, 0.36*crystal_area }, { 1472.0, 0.64*crystal_area },
                                             { 1460.8, k40_area }, { 661.7, 5000.0 }, { 88.0, low_area } } )
    {
      const double sigma = FitPeaksForNuclides::detail::class_shape_fwhm( PeakFitUtils::CoarseResolutionType::LaBr, line.first )/2.35482;
      mean += PeakDef( line.first, sigma, line.second ).gauss_integral( edges[i], edges[i+1] );
      const double edge = line.first / (1.0 + 511.0/(2.0*line.first));
      if( (line.first > 100.0) && (edges[i] > 15.0) && (edges[i] < edge) )   // (lower ones are absorbed)
        mean += line.second * (edges[i+1] - edges[i]) / edge;
    }
    (*counts)[i] = static_cast<float>( (mean > 0.0) ? poisson_distribution<int>( mean )( generator ) : 0 );
  }
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( counts, 300.0f, 300.0f );
  meas->set_energy_calibration( cal );
  return meas;
}//labr_spectrum(...)


// LaBr3's own La138 makes a peak where K40 has one, a third wider: K40 gets none for it, and the user is told why.  Real K40
// on top of it is found; how much of the peak it is, is uncertain, and must say so.
BOOST_AUTO_TEST_CASE( k40_and_the_labr3_crystal )
{
  const PeakFitUtils::CoarseResolutionType labr = PeakFitUtils::CoarseResolutionType::LaBr;
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = labr;
  const vector<RelActCalcAuto::SrcVariant> sources{ source( "Cs137" ), source( "K40" ) };
  const auto fit_labr = [&]( const shared_ptr<SpecUtils::Measurement> &fg ) -> JointPeakPlanner::Result {
    return SceneFit::fit( fg, nullptr, sources, ExperimentalAutomatedPeakSearch::search_for_peaks( fg, nullptr, nullptr, true, prefs ),
                          labr, nullptr, SceneFit::Options() );
  };
  const auto explained = []( const JointPeakPlanner::Result &result ) -> bool {
    return std::any_of( begin(result.notes), end(result.notes), []( const string &t ){ return t.find( "No peak is given for K40" ) != string::npos; } );
  };
  for( const unsigned seed : { 1u, 2u, 3u, 4u, 5u, 6u } )
  {
    const JointPeakPlanner::Result without = fit_labr( labr_spectrum( 0.0, 1000.0, 0.0, seed ) );
    BOOST_REQUIRE_MESSAGE( without.ok, without.error );
    BOOST_CHECK( num_peaks_of( without.peaks, "Cs137" ) );
    BOOST_CHECK_MESSAGE( !num_peaks_of( without.peaks, "K40" ), "K40 given the crystal's peak, seed " << seed );
    BOOST_CHECK( explained( without ) );
  }

  // A strong peak elsewhere that is not described well must not water the evidence for K40 down
  for( const double low_area : { 0.0, 300000.0 } )
  {
    const double area = 2000.0;
    const JointPeakPlanner::Result with = fit_labr( labr_spectrum( area, 1000.0, low_area, 7 ) );
    BOOST_REQUIRE_MESSAGE( with.ok, with.error );
    BOOST_CHECK( !explained( with ) );
    const SandiaDecay::Nuclide * const k40 = RelActCalcAuto::nuclide( source( "K40" ) ), * const la138 = RelActCalcAuto::nuclide( source( "La138" ) );
    double of_k40 = 0.0, uncertainty = 0.0, of_crystal = 0.0;
    for( const PeakDef &p : with.peaks )
    {
      if( p.parentNuclide() == k40 )
      {
        of_k40 += p.amplitude();
        uncertainty = p.amplitudeUncert();
      }else if( p.parentNuclide() == la138 )
      {
        of_crystal += p.amplitude();
        BOOST_CHECK_EQUAL( p.userLabel(), "background" );
      }
    }
    BOOST_CHECK_CLOSE( of_k40 + of_crystal, area + 1000.0, 12.0 );
    BOOST_CHECK_MESSAGE( std::fabs( of_k40 - area ) < 3.0*uncertainty, of_k40 << " +- " << uncertainty << " counts for K40, not " << area );
    BOOST_CHECK_LT( uncertainty, 0.4*area );
  }
}


// Behind 9 cm of lead a radiography source's weak 885 and 1062 keV lines are among its strongest, and nobody else's
BOOST_AUTO_TEST_CASE( a_thick_shield )
{
  const JointPeakPlanner::Result result = fit( spectrum( { { "Ir192", 9000.0, 100.0 } }, 1.0 ), { "Ir192" } );
  BOOST_REQUIRE_MESSAGE( result.ok, result.error );
  BOOST_CHECK( std::none_of( begin(result.trace), end(result.trace), []( const string &t ){ return t.find( "unrequested source" ) != string::npos; } ) );
  for( const double energy : { 604.4, 884.5, 1061.5 } )
  {
    const PeakDef * const p = peak_at( result.peaks, energy );
    BOOST_REQUIRE_MESSAGE( p, "no peak at " << energy << " keV" );
    BOOST_CHECK_MESSAGE( p->parentNuclide(), energy << " keV is not given to Ir192" );
  }
}


// With a background, what is asked for is what the source adds to it (FitNormBkgrndPeaks is for the background's own)
BOOST_AUTO_TEST_CASE( a_nuclide_at_background_level )
{
  const shared_ptr<SpecUtils::Measurement> bg = spectrum( { { "K40", 2000.0 } }, 5.0, 1024, 2 );
  const JointPeakPlanner::Result same = fit( spectrum( { { "K40", 2000.0 }, { "Cs137", 5000.0 } }, 5.0 ), { "K40", "Cs137" }, bg );
  BOOST_REQUIRE_MESSAGE( same.ok, same.error );
  BOOST_CHECK( !num_peaks_of( same.peaks, "K40" ) );
  BOOST_CHECK( peak_at( same.peaks, 661.66 ) );

  // More than in the background: the peak, all of it
  const JointPeakPlanner::Result more = fit( spectrum( { { "K40", 3500.0 }, { "Cs137", 5000.0 } }, 5.0 ), { "K40", "Cs137" }, bg );
  BOOST_REQUIRE_MESSAGE( more.ok, more.error );
  const PeakDef * const k40 = peak_at( more.peaks, 1460.8 );
  BOOST_REQUIRE( k40 );
  BOOST_CHECK_SMALL( k40->amplitude() - 3500.0, 350.0 );
}


BOOST_AUTO_TEST_CASE( default_for_the_detector_types )
{
  using FitPeaksForNuclides::PeakFitForNuclideConfig;
  using T = PeakFitUtils::CoarseResolutionType;
  for( const T type : { T::Low, T::LaBr, T::CZT, T::MedRes, T::LowOrMedRes, T::Unknown, T::High } )
  {
    const bool expected = (type != T::CZT) && (type != T::Unknown) && (type != T::High);
    BOOST_CHECK_EQUAL( PeakFitForNuclideConfig::scene_fit_is_default( type ), expected );
    BOOST_CHECK_EQUAL( PeakFitForNuclideConfig::default_config( type ).use_scene_fit, expected );
  }

  // Nothing else may differ between the scintillator defaults: `PeakRoiPolicy` takes its values from them
  PeakFitForNuclideConfig low = PeakFitForNuclideConfig::default_config( T::Low );
  low.use_scene_fit = false;
  for( const string &name : PeakFitForNuclideConfig::field_names() )
    BOOST_CHECK_EQUAL( low.get_field( name ), PeakFitForNuclideConfig::default_config( T::CZT ).get_field( name ) );
}


// As the app calls it: ordinary ROIs come back, and nothing of the whole-spectrum model's own continuum
BOOST_AUTO_TEST_CASE( through_fit_peaks_for_nuclides )
{
  const double area = 5000.0;
  const shared_ptr<SpecUtils::Measurement> fg = spectrum( { { "Cs137", area }, { "Ba133", 5000.0 } }, 5.0 );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  BOOST_REQUIRE( config.use_scene_fit && config.use_joint_planner );
  vector<RelActCalcAuto::NucInputInfo> sources( 2 );
  sources[0].source = source( "Cs137" );
  sources[1].source = source( "Ba133" );
  const FitPeaksForNuclides::PeakFitResult result = FitPeaksForNuclides::fit_peaks_for_nuclides( search( fg ), fg, sources,
                                    {}, nullptr, nullptr, Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  BOOST_CHECK( std::any_of( begin(result.roi_plan_trace), end(result.roi_plan_trace), []( const string &t ){
    return t.find( "scene fit" ) != string::npos;
  } ) );
  const PeakDef * const p = peak_at( result.observable_peaks, 661.66 );
  BOOST_REQUIRE( p );
  BOOST_CHECK_SMALL( p->amplitude() - area, 0.15*area );
  BOOST_CHECK( peak_at( result.observable_peaks, 356.0 ) );
  for( const PeakDef &peak : result.observable_peaks )
    BOOST_CHECK( peak.continuum() && (peak.continuum()->type() != PeakContinuum::OffsetType::External) );
}


/** How far the drawn peaks and continuum of a region are off the counts within half a FWHM of any of its peaks, sigma. */
static double worst_core_misfit( const vector<shared_ptr<const PeakDef>> &peaks, const shared_ptr<const SpecUtils::Measurement> &data )
{
  const shared_ptr<const PeakContinuum> continuum = peaks.front()->continuum();
  const vector<float> &energies = *data->channel_energies(), &counts = *data->gamma_counts();
  const size_t first = data->find_gamma_channel( static_cast<float>( continuum->lowerEnergy() ) );
  const size_t last = data->find_gamma_channel( static_cast<float>( continuum->upperEnergy() ) );
  vector<double> model( last - first + 1, 0.0 );
  continuum->offset_integral( &energies[first], &model[0], model.size(), data, peaks );
  for( const shared_ptr<const PeakDef> &p : peaks )
    p->gauss_integral( &energies[first], &model[0], model.size() );
  double worst = 0.0;
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    double drawn = 0.0, seen = 0.0;
    for( size_t i = 0; i < model.size(); ++i )
    {
      const bool in_core = std::fabs( 0.5*(energies[first+i] + energies[first+i+1]) - p->mean() ) < 0.5*p->fwhm();
      drawn += in_core ? model[i] : 0.0;
      seen += in_core ? counts[first+i] : 0.0;
    }
    worst = std::max( worst, std::fabs( drawn - seen ) / std::sqrt( std::max( seen, 1.0 ) ) );
  }
  return worst;
}


// A shielded La140 on NaI, without a background: K40 and Tl208 of the background beside two of its peaks, a Compton edge under
// another, and a steep continuum under the 329 keV one.  The delivered regions must describe the data
// (they once held the areas of the whole-spectrum fit, 7 sigma off the data), and near enough have the true areas.
BOOST_AUTO_TEST_CASE( delivered_regions_follow_the_data )
{
  set_data_dir();
  string path = InterSpec::staticDataDirectory();
  for( const char * const part : { "reference_spectra", "Common_Field_Nuclides", "IdentiFINDER-R500-NaI", "La140_Shielded.txt" } )
    path = SpecUtils::append_path( path, part );
  SpecUtils::SpecFile file;
  BOOST_REQUIRE_MESSAGE( file.load_file( path, SpecUtils::ParserType::Auto, "" ), "could not read " + path );
  BOOST_REQUIRE_EQUAL( file.num_measurements(), 1 );
  const shared_ptr<SpecUtils::Measurement> fg = make_shared<SpecUtils::Measurement>( *file.measurements().front() );

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  config.use_scene_fit = true;
  vector<RelActCalcAuto::NucInputInfo> sources( 1 );
  sources[0].source = source( "La140" );
  const FitPeaksForNuclides::PeakFitResult result = FitPeaksForNuclides::fit_peaks_for_nuclides( search( fg ), fg, sources,
                                    {}, nullptr, nullptr, Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );

  std::map<const PeakContinuum *,vector<shared_ptr<const PeakDef>>> regions;
  for( const PeakDef &p : result.observable_peaks )
    regions[p.continuum().get()].push_back( make_shared<PeakDef>( p ) );
  BOOST_CHECK_GE( regions.size(), 4 );
  for( const auto &region : regions )
  {
    const double misfit = worst_core_misfit( region.second, fg );
    BOOST_CHECK_MESSAGE( misfit < 3.0, "the region of the " << region.second.front()->mean() << " keV peak is " << misfit << " sigma off" );
  }

  // The areas the simulation put there: its lines within half a FWHM
  const vector<pair<double,double>> truth{ { 328.8, 5753.0 }, { 487.0, 10117.0 }, { 815.8, 3638.0 }, { 1596.2, 10673.0 } };
  for( const pair<double,double> &line : truth )
  {
    const PeakDef * const p = peak_at( result.observable_peaks, line.first );
    BOOST_REQUIRE_MESSAGE( p, "no peak at " << line.first << " keV" );
    BOOST_CHECK_MESSAGE( std::fabs( p->amplitude() - line.second ) < 0.25*line.second,
                         line.first << " keV: " << p->amplitude() << " counts, not " << line.second );
    BOOST_CHECK_LT( std::fabs( p->amplitude() - line.second ), 4.0*p->amplitudeUncert() );
  }

  // Peaks nobody asked for are named, and explained
  for( const PeakDef &p : result.observable_peaks )
  {
    if( p.parentNuclide() && (p.parentNuclide()->symbol == "La140") )
      continue;
    BOOST_CHECK_MESSAGE( p.parentNuclide(), "an unnamed peak at " << p.mean() << " keV" );
    BOOST_CHECK_EQUAL( p.userLabel(), "background" );
    BOOST_CHECK( std::any_of( begin(result.warnings), end(result.warnings), []( const string &w ){ return w.find( "background at" ) != string::npos; } ) );
  }
  const PeakDef * const k40 = peak_at( result.observable_peaks, 1460.8 );
  if( k40 )
    BOOST_CHECK( (k40->amplitude() > 0.4*1138.0) && (k40->amplitude() < 1.4*1138.0) );
}
