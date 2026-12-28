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

#include <array>
#include <cmath>
#include <string>
#include <memory>
#include <functional>
#include <random>
#include <vector>
#include <stdexcept>

#define BOOST_TEST_MODULE JointPeakPlanner_suite
#include <boost/test/included/unit_test.hpp>
#include <boost/test/data/test_case.hpp>
#include <boost/test/data/monomorphic.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarpedSplineFit.h"
#include "InterSpec/JointPeakPlanner.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;

namespace
{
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


// A 1024 channel, 0-3000 keV spectrum: only its calibration matters to the pre-pass
shared_ptr<SpecUtils::Measurement> flat_spectrum( const SpecUtils::EnergyCalType type )
{
  const size_t nchannel = 1024;
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( make_shared<vector<float>>( nchannel, 100.0f ), 300.0f, 300.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  if( type == SpecUtils::EnergyCalType::FullRangeFraction )
    cal->set_full_range_fraction( nchannel, { 0.0f, 3000.0f, 20.0f }, {} );
  else
    cal->set_polynomial( nchannel, { 0.0f, 3000.0f / nchannel, 1.0E-5f }, {} );
  meas->set_energy_calibration( cal );
  return meas;
}


// Search peaks where a miscalibrated NaI detector shows lines: measured = offset + (1 + gain) true
vector<shared_ptr<const PeakDef>> peaks_at( const vector<double> &true_energies, const double offset, const double gain )
{
  vector<shared_ptr<const PeakDef>> peaks;
  for( const double e : true_energies )
  {
    const double measured = offset + (1.0 + gain) * e;
    const double fwhm = 0.07 * 661.7 * std::sqrt( e / 661.7 );
    auto p = make_shared<PeakDef>( measured, fwhm / 2.35482, 5000.0 );
    p->setAmplitudeUncert( 100.0 );
    peaks.push_back( p );
  }
  return peaks;
}

vector<RelActCalcAuto::SrcVariant> cs137()
{
  const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( "Cs137" );
  BOOST_REQUIRE( nuc );
  return { RelActCalcAuto::SrcVariant( nuc ) };
}

const PeakFitUtils::CoarseResolutionType nai = PeakFitUtils::CoarseResolutionType::Low;


const double cs137_energy = 661.66, cs137_area = 20000.0;

// flat_spectrum() with a Cs137 line (7 % FWHM, NaI-like) on its continuum
shared_ptr<SpecUtils::Measurement> cs137_spectrum()
{
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  const vector<float> &edges = *fg->channel_energies();
  auto counts = make_shared<vector<float>>( *fg->gamma_counts() );
  const PeakDef line( cs137_energy, 0.07 * cs137_energy / 2.35482, cs137_area );
  for( size_t i = 0; i < counts->size(); ++i )
    (*counts)[i] += static_cast<float>( line.gauss_integral( edges[i], edges[i+1] ) );
  fg->set_gamma_counts( counts, 300.0f, 300.0f );
  return fg;
}


// The tests of the whole fit are for the standard one and for the whole-nuclide one, NaI's default
const auto both_fits = boost::unit_test::data::make( { false, true } );

// FitPeaksForNuclides::fit_peaks_for_nuclides for Cs137 on a NaI, as the GUI calls it (the joint path)
FitPeaksForNuclides::PeakFitResult fit_cs137( const bool scene_fit,
                                              const shared_ptr<const SpecUtils::Measurement> &fg,
                                              const vector<shared_ptr<const PeakDef>> &search_peaks,
                                              const vector<shared_ptr<const PeakDef>> &user_peaks = {},
                                              const shared_ptr<const SpecUtils::Measurement> &background = nullptr,
                                              const shared_ptr<const DetectorPeakResponse> &drf = nullptr )
{
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  BOOST_REQUIRE( config.use_joint_planner );
  config.use_scene_fit = scene_fit;
  return FitPeaksForNuclides::fit_peaks_for_nuclides( search_peaks, fg, cs137(), user_peaks, background, drf,
                                                      Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions>(), config, prefs );
}


vector<shared_ptr<const PeakDef>> search( const shared_ptr<const SpecUtils::Measurement> &fg )
{
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  return ExperimentalAutomatedPeakSearch::search_for_peaks( fg, nullptr, nullptr, true, prefs );
}


// The delivered peak nearest Cs137's line; null if none within a FWHM
const PeakDef *cs137_peak( const FitPeaksForNuclides::PeakFitResult &result )
{
  const PeakDef *best = nullptr;
  for( const PeakDef &p : result.observable_peaks )
  {
    if( (std::fabs( p.mean() - cs137_energy ) < p.fwhm())
        && (!best || (std::fabs( p.mean() - cs137_energy ) < std::fabs( best->mean() - cs137_energy ))) )
      best = &p;
  }
  return best;
}
}//namespace


BOOST_AUTO_TEST_CASE( prepass_finds_a_gain_error )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  for( const double gain : { 0.03, 0.05, -0.05, 0.07 } )
  {
    const JointPeakPlanner::CalibrationCorrection c = JointPeakPlanner::calibration_prepass( fg, cs137(),
                                      peaks_at( { 609.31, 661.66, 1460.82, 2614.51 }, 0.0, gain ), nai, nullptr );
    BOOST_CHECK_MESSAGE( c.applied, "gain " << gain << " not found" );
    BOOST_CHECK_SMALL( c.gain - gain, 0.002 );
    BOOST_CHECK_SMALL( c.offset, 2.0 );
    BOOST_CHECK_EQUAL( c.num_anchors, 4 );
  }
}


BOOST_AUTO_TEST_CASE( prepass_finds_an_offset_and_gain )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  const JointPeakPlanner::CalibrationCorrection c = JointPeakPlanner::calibration_prepass( fg, cs137(),
                                      peaks_at( { 661.66, 1460.82, 2614.51 }, 8.0, 0.02 ), nai, nullptr );
  BOOST_CHECK( c.applied );
  BOOST_CHECK_SMALL( c.gain - 0.02, 0.002 );
  BOOST_CHECK_SMALL( c.offset - 8.0, 1.0 );
}


BOOST_AUTO_TEST_CASE( prepass_leaves_a_good_calibration )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  // Right on, and errors too small to move a line a quarter FWHM: the planner's own shifts take those
  for( const double gain : { 0.0, 0.005, -0.005 } )
  {
    const JointPeakPlanner::CalibrationCorrection c = JointPeakPlanner::calibration_prepass( fg, cs137(),
                                      peaks_at( { 609.31, 661.66, 1460.82, 2614.51 }, 0.0, gain ), nai, nullptr );
    BOOST_CHECK_MESSAGE( !c.applied, "gain " << gain << " corrected" );
  }
}


BOOST_AUTO_TEST_CASE( prepass_needs_two_anchors )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  // One line, 5 % off: it could as well be another line, so nothing is changed
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, cs137(), peaks_at( { 661.66 }, 0.0, 0.05 ), nai, nullptr ).applied );
  // Two peaks on no line of the source or the background
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, cs137(), peaks_at( { 380.0, 1900.0 }, 0.0, 0.0 ), nai, nullptr ).applied );
}


// Peaks that blended or weak lines explain as calibrated are no reason to move it (false fires seen on CZT and LaBr3)
BOOST_AUTO_TEST_CASE( prepass_ignores_blends_and_weak_lines )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  const auto source = []( const char *name ) -> vector<RelActCalcAuto::SrcVariant> {
    const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( name );
    BOOST_REQUIRE( nuc );
    return { RelActCalcAuto::SrcVariant( nuc ) };
  };
  const PeakFitUtils::CoarseResolutionType czt = PeakFitUtils::CoarseResolutionType::CZT;
  const PeakFitUtils::CoarseResolutionType labr = PeakFitUtils::CoarseResolutionType::LaBr;

  // I123's own 529 keV line is not a 2.9 %-off 511 keV
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, source( "I123" ), peaks_at( { 158.2, 528.5 }, 0.0, 0.0 ),
                                                       czt, nullptr ).applied );
  // Tl201's Hg K x-ray cluster, measured low on a CZT, does not set the gain
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, source( "Tl201" ), peaks_at( { 61.7, 165.8 }, 0.0, 0.0 ),
                                                       czt, nullptr ).applied );
  // On a LaBr3, K40's 1461 keV among La138's lines, with a Ba K x-ray, is no anchor
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, source( "K40" ), peaks_at( { 36.0, 1459.5 }, 0.0, 0.0 ),
                                                       labr, nullptr ).applied );
  // A shielded Co57's weak 692 keV line is not background Cs137 at +4 % gain
  BOOST_CHECK( !JointPeakPlanner::calibration_prepass( fg, source( "Co57" ), peaks_at( { 123.3, 692.0 }, 0.0, 0.0 ),
                                                       labr, nullptr ).applied );
  // ... but a real gain error there is still found from the resolved lines
  const JointPeakPlanner::CalibrationCorrection c = JointPeakPlanner::calibration_prepass( fg, cs137(),
                                      peaks_at( { 661.66, 1460.82, 2614.51 }, 0.0, 0.04 ), labr, nullptr );
  BOOST_CHECK( c.applied );
  BOOST_CHECK_SMALL( c.gain - 0.04, 0.002 );
}


// The strong search peaks { keV, FWHM, area / its uncertainty } of a simulated, well-calibrated spectrum
struct MeasuredCase
{
  const char *name;
  vector<const char *> sources;
  PeakFitUtils::CoarseResolutionType type;
  bool decisive;   // enough lines to show an error of 4 % or more
  vector<array<double,3>> peaks;
};

// What the pre-pass makes of them when measured = offset + (1 + gain) true
JointPeakPlanner::CalibrationCorrection prepass_of( const MeasuredCase &c, const double offset, const double gain )
{
  vector<RelActCalcAuto::SrcVariant> sources;
  for( const char * const name : c.sources )
  {
    sources.push_back( RelActCalcAuto::source_from_string( name ) );
    BOOST_REQUIRE( !RelActCalcAuto::is_null( sources.back() ) );
  }
  vector<shared_ptr<const PeakDef>> peaks;
  for( const array<double,3> &p : c.peaks )
  {
    auto peak = make_shared<PeakDef>( offset + (1.0 + gain)*p[0], (1.0 + gain)*p[1]/2.35482, 1000.0*p[2] );
    peak->setAmplitudeUncert( 1000.0 );
    peaks.push_back( peak );
  }
  return JointPeakPlanner::calibration_prepass( flat_spectrum( SpecUtils::EnergyCalType::Polynomial ), sources, peaks,
                                                c.type, nullptr );
}


// Spectra the pre-pass once moved by 5 to 9 keV or 2 to 8 %, for a couple of peaks some such move puts on lines
const vector<MeasuredCase> &fooling_cases()
{
  const PeakFitUtils::CoarseResolutionType czt = PeakFitUtils::CoarseResolutionType::CZT;
  static const vector<MeasuredCase> cases{
    // A pixelated CZT, three times sharper than its class, and shielded: the source's own weak lines are its plainest
    { "Am241 behind lead", { "Am241", "Pb" }, czt, true, { { 98.9, 3.2, 19 }, { 102.8, 2.6, 24 }, { 125.2, 2.8, 40 },
      { 146.7, 2.7, 13 }, { 369.0, 11.9, 13 }, { 662.2, 5.8, 28 }, { 722.1, 5.2, 15 } } },
    { "Se75 behind lead", { "Se75", "Pb" }, czt, false, { { 572.1, 5.5, 36 }, { 617.8, 4.1, 12 }, { 820.6, 8.4, 7 } } },
    { "Co57 behind lead", { "Co57", "Pb" }, czt, true, { { 122.1, 2.4, 260 }, { 136.6, 2.5, 133 }, { 692.1, 7.3, 23 } } },
    // The Ba x-rays of the instrument's own Cs137
    { "U235", { "U", "U232", "U234", "U235", "U238" }, nai, false, { { 31.4, 5.8, 13 }, { 95.5, 34.0, 16 }, { 666.8, 49.8, 77 } } },
    { "Eu152 behind lead", { "Eu152", "Pb" }, nai, true, { { 31.2, 5.4, 11 }, { 345.1, 32.8, 5 }, { 667.6, 48.2, 21 },
      { 1113.2, 70.2, 10 }, { 1426.4, 81.3, 20 } } },
    // Scatter in a phantom moves the 93 keV peak; blends (177 + 198, 885 + 938 keV) sit between their lines
    { "Ga67 in a phantom", { "Ga67" }, nai, false, { { 83.1, 37.4, 140 }, { 600.3, 46.6, 8 }, { 913.0, 62.0, 6 },
      { 1460.3, 75.2, 25 }, { 2609.1, 105.5, 12 } } },
    { "Yb169 behind lead", { "Yb169", "Pb" }, nai, false, { { 188.1, 46.4, 104 }, { 310.3, 26.6, 51 }, { 1459.1, 85.3, 18 } } },
    { "Ag110m", { "Ag110m" }, nai, false, { { 659.6, 57.8, 27 }, { 901.4, 78.8, 19 }, { 1396.4, 72.5, 6 } } },
  };
  return cases;
}


BOOST_AUTO_TEST_CASE( prepass_is_not_fooled_by_chance_matches )
{
  set_data_dir();
  for( const MeasuredCase &c : fooling_cases() )
  {
    const JointPeakPlanner::CalibrationCorrection r = prepass_of( c, 0.0, 0.0 );
    BOOST_CHECK_MESSAGE( !r.applied, c.name << " moved by " << r.offset << " keV and " << 100.0*r.gain << " %" );
  }
}


// ... while a real error of several percent in the same spectra is found if they have the lines to show it, and none is
//  made worse
BOOST_AUTO_TEST_CASE( prepass_corrects_the_same_spectra_when_off )
{
  set_data_dir();
  for( const MeasuredCase &c : fooling_cases() )
  {
    for( const double gain : { 0.04, -0.04, 0.07, -0.07 } )
    {
      const JointPeakPlanner::CalibrationCorrection r = prepass_of( c, 0.0, gain );
      const string label = string(c.name) + " at " + std::to_string( 100.0*gain ) + " % gain";
      // How far off the peaks are left, in their FWHM, by the correction or without one
      double before = 0.0, after = 0.0;
      for( const array<double,3> &p : c.peaks )
      {
        const double corrected = r.applied ? (((1.0 + gain)*p[0] - r.offset)/(1.0 + r.gain)) : ((1.0 + gain)*p[0]);
        before = std::max( before, std::fabs( gain*p[0] )/p[1] );
        after = std::max( after, std::fabs( corrected - p[0] )/p[1] );
      }
      BOOST_CHECK_MESSAGE( r.applied || !c.decisive, label << " not corrected" );
      BOOST_CHECK_MESSAGE( !r.applied || (after < 0.35*before), label << ": " << before << " FWHM off, left " << after );
    }
  }
}


// A plain peak of the source, with a weak one of the background: found, though the weak one alone would say nothing
BOOST_AUTO_TEST_CASE( prepass_uses_weaker_peaks_as_well )
{
  set_data_dir();
  const MeasuredCase c{ "Cs137", { "Cs137" }, nai, true, { { 661.7, 47.0, 120 }, { 1460.8, 80.0, 6 } } };
  for( const double gain : { 0.05, -0.05 } )
  {
    const JointPeakPlanner::CalibrationCorrection r = prepass_of( c, 0.0, gain );
    BOOST_CHECK_MESSAGE( r.applied, "gain " << gain << " not found" );
    BOOST_CHECK_SMALL( r.gain - gain, 0.01 );
  }
  // A lone peak says nothing
  const MeasuredCase one{ "Cs137", { "Cs137" }, nai, false, { { 661.7, 47.0, 120 } } };
  BOOST_CHECK( !prepass_of( one, 0.0, 0.05 ).applied );
}


// A list that does not name what is in the spectrum: some offset and gain puts a few of the many peaks on its lines
BOOST_AUTO_TEST_CASE( prepass_survives_a_wrong_source_list )
{
  set_data_dir();
  size_t num_moved = 0, num_tried = 0;
  for( MeasuredCase c : fooling_cases() )
  {
    for( const char * const other : { "Lu177m", "Ba133", "Ra226", "Ir192" } )
    {
      c.sources = { other };
      const JointPeakPlanner::CalibrationCorrection r = prepass_of( c, 0.0, 0.0 );
      if( r.applied )
        BOOST_TEST_MESSAGE( c.name << " as " << other << " moved by " << r.offset << " keV and " << 100.0*r.gain << " %" );
      num_moved += r.applied ? 1 : 0;
      num_tried += 1;
    }
  }
  // Not none: on a detector this sharp, some of these lists do have three lines at one common shift from the peaks
  BOOST_CHECK_MESSAGE( 8*num_moved <= num_tried, num_moved << " of " << num_tried << " moved" );
}


// Duplicate columns make the normal matrix singular: the solution must still be feasible and fit the data
BOOST_AUTO_TEST_CASE( nnls_handles_duplicate_columns )
{
  const size_t nrow = 60, ncol = 4;
  vector<vector<double>> cols( ncol, vector<double>( nrow, 0.0 ) );
  for( size_t r = 0; r < nrow; ++r )
  {
    const double t = static_cast<double>( r );
    cols[0][r] = std::exp( -0.5*std::pow( (t - 20.0)/3.0, 2.0 ) );
    cols[1][r] = cols[0][r];                                       // a duplicate
    cols[2][r] = std::exp( -0.5*std::pow( (t - 40.0)/3.0, 2.0 ) );
    cols[3][r] = 1.0;                                              // a free offset
  }
  vector<double> y( nrow );
  for( size_t r = 0; r < nrow; ++r )
    y[r] = 2.0*cols[0][r] + 3.0*cols[2][r] - 0.5*cols[3][r];
  vector<double> A( ncol*ncol, 0.0 ), b( ncol, 0.0 );
  for( size_t i = 0; i < ncol; ++i )
  {
    for( size_t r = 0; r < nrow; ++r )
      b[i] += cols[i][r] * y[r];
    for( size_t j = 0; j < ncol; ++j )
      for( size_t r = 0; r < nrow; ++r )
        A[i*ncol + j] += cols[i][r] * cols[j][r];
  }
  vector<bool> passive;
  const vector<double> x = WarpedSplineFit::nnls_bpp( A, b, { true, true, true, false }, passive );
  BOOST_REQUIRE_EQUAL( x.size(), ncol );
  for( size_t i = 0; i < 3; ++i )
    BOOST_CHECK_GE( x[i], 0.0 );
  BOOST_CHECK_SMALL( x[0] + x[1] - 2.0, 1.0E-4 );
  BOOST_CHECK_SMALL( x[2] - 3.0, 1.0E-4 );
  BOOST_CHECK_SMALL( x[3] + 0.5, 1.0E-4 );
}


BOOST_AUTO_TEST_CASE( recalibrated_undoes_the_correction )
{
  for( const SpecUtils::EnergyCalType type : { SpecUtils::EnergyCalType::Polynomial, SpecUtils::EnergyCalType::FullRangeFraction } )
  {
    const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( type );
    const double offset = 6.0, gain = 0.045;
    const shared_ptr<const SpecUtils::Measurement> fixed = JointPeakPlanner::recalibrated( fg, offset, gain );
    BOOST_REQUIRE( fixed && (fixed != fg) );
    BOOST_CHECK( fixed->energy_calibration()->type() == type );
    for( const double channel : { 10.0, 300.5, 1000.0 } )
    {
      const double measured = fg->energy_calibration()->energy_for_channel( channel );
      const double corrected = fixed->energy_calibration()->energy_for_channel( channel );
      BOOST_CHECK_CLOSE( corrected, (measured - offset) / (1.0 + gain), 1.0E-3 );
    }
  }
}


BOOST_AUTO_TEST_CASE( planner_stops_when_cancelled )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();

  JointPeakPlanner::Options opt;
  opt.cancel_flag = make_shared<std::atomic_bool>( false );
  const JointPeakPlanner::Result done = JointPeakPlanner::fit( fg, nullptr, cs137(), peaks_at( { 661.66 }, 0.0, 0.0 ),
                                                                nai, nullptr, opt );
  BOOST_CHECK_MESSAGE( done.ok, "planner failed: " + done.error );
  const bool planned_cs137 = std::any_of( begin(done.peaks), end(done.peaks), []( const PeakDef &p ){
    return std::fabs( p.mean() - cs137_energy ) < 0.5*p.fwhm();
  } );
  BOOST_CHECK( planned_cs137 );

  opt.cancel_flag->store( true );
  const JointPeakPlanner::Result stopped = JointPeakPlanner::fit( fg, nullptr, cs137(), peaks_at( { 661.66 }, 0.0, 0.0 ),
                                                                   nai, nullptr, opt );
  BOOST_CHECK( !stopped.ok );
  BOOST_CHECK_EQUAL( stopped.error, "cancelled" );
}//planner_stops_when_cancelled


const std::function<bool(const PeakDef &)> all_known = []( const PeakDef & ){ return true; };

// Planned areas that are known (from SceneFit) guide a ROI's fit, but no peak is drawn that the data do not have
BOOST_AUTO_TEST_CASE( refit_of_known_areas )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();   // nothing but a flat continuum at 730 keV
  const auto refit = [&fg]( const double uncertainty, const bool known ) -> vector<shared_ptr<const PeakDef>> {
    const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( "Cs137" );
    PeakDef there( cs137_energy, 0.07*cs137_energy/2.35482, cs137_area ), not_there( 730.0, 0.07*730.0/2.35482, 3000.0 );
    there.setAmplitudeUncert( 150.0 );
    not_there.setAmplitudeUncert( uncertainty );
    for( PeakDef * const p : { &there, &not_there } )
      p->setNuclearTransition( nuc, nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = nai;
    vector<string> trace;
    return JointPeakPlanner::refit_in_policy_rois( { there, not_there }, fg, {}, prefs, nai, 0.0, nullptr, trace, {}, known ? all_known : nullptr );
  };
  const auto area_near = []( const vector<shared_ptr<const PeakDef>> &peaks, const double energy ) -> double {
    double area = 0.0;
    for( const shared_ptr<const PeakDef> &p : peaks )
      area += (std::fabs( p->mean() - energy ) < 0.3*p->fwhm()) ? p->amplitude() : 0.0;
    return area;
  };

  const vector<shared_ptr<const PeakDef>> sure = refit( 100.0, true ), weak = refit( 700.0, true ), unknown = refit( 100.0, false );
  BOOST_CHECK_LT( area_near( sure, 730.0 ), 1000.0 );
  BOOST_CHECK_CLOSE( area_near( sure, cs137_energy ), cs137_area, 5.0 );
  for( const shared_ptr<const PeakDef> &p : sure )
    BOOST_CHECK( p->fitFor( PeakDef::Mean ) && p->fitFor( PeakDef::GaussAmplitude ) );
  BOOST_CHECK_SMALL( area_near( weak, 730.0 ), 1.0E-6 );
  BOOST_CHECK_CLOSE( area_near( weak, cs137_energy ), cs137_area, 5.0 );
  BOOST_CHECK_LT( area_near( unknown, 730.0 ), 1000.0 );
}


// ... also when it is the only one of its ROI
BOOST_AUTO_TEST_CASE( a_lone_peak_the_data_refute )
{
  set_data_dir();
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, { 0.0f, 3.0f }, {} );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  for( const unsigned seed : { 1u, 2u, 3u, 4u, 5u, 6u, 7u, 8u, 9u, 10u } )
  {
    auto counts = make_shared<vector<float>>( 1024, 0.0f );
    mt19937 generator( seed );
    for( float &c : *counts )
      c = static_cast<float>( poisson_distribution<int>( 500.0 )( generator ) );
    auto fg = make_shared<SpecUtils::Measurement>();
    fg->set_gamma_counts( counts, 300.0f, 300.0f );
    fg->set_energy_calibration( cal );
    PeakDef not_there( 730.0, 0.07*730.0/2.35482, 3000.0 );
    not_there.setAmplitudeUncert( 700.0 );
    vector<string> trace;
    const vector<shared_ptr<const PeakDef>> fit = JointPeakPlanner::refit_in_policy_rois( { not_there }, fg, {}, prefs, nai, 0.0,
                                                                                          nullptr, trace, {}, all_known );
    for( const shared_ptr<const PeakDef> &p : fit )
      BOOST_ERROR( "seed " << seed << ": a peak of " << p->amplitude() << " counts, on nothing" );
  }
}


// A peak held for this fit (the background's) goes out free, wherever its mean ends up, and does not hold its neighbor.  And the
// user's own peak in one ROI does not change how another is fit.
BOOST_AUTO_TEST_CASE( refit_frees_what_was_held )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  const double sigma = 0.07*cs137_energy/2.35482;
  PeakDef source( cs137_energy + 0.15*2.35482*sigma, sigma, 0.9*cs137_area ), held( cs137_energy - 0.6*2.35482*sigma, sigma, 0.1*cs137_area );
  held.setFitFor( PeakDef::Mean, false );
  held.setFitFor( PeakDef::GaussAmplitude, false );
  held.setUserLabel( "background" );
  source.setAmplitudeUncert( 0.02*cs137_area );
  held.setAmplitudeUncert( 0.01*cs137_area );
  const PeakDef users( 1500.0, 0.05*1500.0/2.35482, 500.0 );

  vector<string> trace;
  const vector<shared_ptr<const PeakDef>> fit = JointPeakPlanner::refit_in_policy_rois( { source, held }, fg, {}, prefs, nai, 0.0,
                                                                                        nullptr, trace, {}, all_known );
  BOOST_REQUIRE( !fit.empty() );
  for( const shared_ptr<const PeakDef> &p : fit )
  {
    BOOST_CHECK_MESSAGE( p->fitFor( PeakDef::Mean ) && p->fitFor( PeakDef::GaussAmplitude ) && p->fitFor( PeakDef::Sigma ),
                         "the peak at " << p->mean() << " keV is held" );
  }

  const auto all_but_the_users = [&users]( const PeakDef &p ){ return p.mean() != users.mean(); };
  const vector<shared_ptr<const PeakDef>> beside = JointPeakPlanner::refit_in_policy_rois( { source, held, users }, fg, {}, prefs, nai, 0.0,
                                                                                           nullptr, trace, {}, all_but_the_users );
  BOOST_REQUIRE_GE( beside.size(), fit.size() );
  for( size_t i = 0; i < fit.size(); ++i )
    BOOST_CHECK_CLOSE( beside[i]->amplitude(), fit[i]->amplitude(), 1.0E-4 );
}


// Overlapping peaks of two sources, planned 0.3 FWHM too low: the refit moves them, and one can pass the other.  The strong
// one's source must keep the strong peak, on whichever side the weak one ends up.
BOOST_AUTO_TEST_CASE( refit_keeps_the_strong_peaks_source )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const weak = db->nuclide( "U235" ), * const strong = db->nuclide( "Ra226" );
  const PeakFitUtils::CoarseResolutionType czt = PeakFitUtils::CoarseResolutionType::CZT;
  const double energy = 352.7, fwhm = 11.8, area = 240000.0;
  const size_t num_channel = 1024;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, { 0.0f, 2.9f }, {} );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = czt;

  // In FWHM: how far the weak peak is below the strong one, the strong one's width, how far below it the weak one is
  //  planned, and how far off both are planned; the weak peak's share of the strong one's area, and the planned one
  struct Case { double apart, width, planned_apart, planned_off, share, planned_share; };
  for( const Case &c : { Case{ 0.4, 1.0, 0.55, -0.3, 0.05, 0.1 }, Case{ 0.4, 1.0, 0.55, -0.3, 0.15, 0.1 },
                         Case{ 0.4, 1.0, 0.55, -0.3, 0.15, 0.5 }, Case{ 0.4, 0.7, 0.55, -0.3, 0.05, 0.5 },
                         Case{ 0.4, 0.85, 0.3, 0.0, 0.15, 0.1 }, Case{ 0.4, 0.85, 0.15, 0.0, 0.05, 0.5 },
                         Case{ 1.0, 0.7, 0.15, 0.0, 0.05, 0.1 } } )
  {
    const PeakDef low( energy - c.apart*fwhm, fwhm/2.35482, c.share*area ), high( energy, c.width*fwhm/2.35482, area );
    auto counts = make_shared<vector<float>>( num_channel, 0.0f );
    for( size_t i = 0; i < num_channel; ++i )
    {
      const double x0 = cal->energy_for_channel( i ), x1 = cal->energy_for_channel( i + 1 );
      (*counts)[i] = static_cast<float>( std::round( 8000.0 + low.gauss_integral( x0, x1 ) + high.gauss_integral( x0, x1 ) ) );
    }
    auto fg = make_shared<SpecUtils::Measurement>();
    fg->set_gamma_counts( counts, 300.0f, 300.0f );
    fg->set_energy_calibration( cal );

    PeakDef first( energy + (c.planned_off - c.planned_apart)*fwhm, fwhm/2.35482, c.planned_share*area );
    PeakDef second( energy + c.planned_off*fwhm, fwhm/2.35482, area );
    first.setAmplitudeUncert( 3000.0 );
    second.setAmplitudeUncert( 3800.0 );
    first.setNuclearTransition( weak, nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
    second.setNuclearTransition( strong, nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
    vector<string> trace;
    const vector<shared_ptr<const PeakDef>> fit = JointPeakPlanner::refit_in_policy_rois( { first, second }, fg, {}, prefs, czt,
                                                                                          0.0, nullptr, trace, {}, all_known );
    double of_weak = 0.0, of_strong = 0.0;
    for( const shared_ptr<const PeakDef> &p : fit )
      ((p->parentNuclide() == strong) ? of_strong : of_weak) += p->amplitude();
    BOOST_CHECK_MESSAGE( of_strong > 0.7*area, "planned " << c.planned_apart << " FWHM apart, share " << c.share << ": " << of_strong
                         << " counts for Ra226, " << of_weak << " for U235" );
  }
}


// The 1001 keV peak of a uranium spectrum of an H3D CZT: its tails leave a Gaussian on a simple continuum free to trade width
// and area with the continuum's bend: a known width may not be given up for that.
BOOST_AUTO_TEST_CASE( refit_of_a_known_width )
{
  set_data_dir();
  const PeakFitUtils::CoarseResolutionType czt = PeakFitUtils::CoarseResolutionType::CZT;
  const double energy = 1001.4, fwhm = 9.0, area = 13500.0;
  // (channels of 1.02 keV from 992.4 keV up)
  const vector<int> seen{ 543, 592, 681, 740, 870, 1065, 1337, 1605, 1812, 1801, 1499, 1260, 994, 784, 706, 657, 527, 460, 418 };
  const size_t num_channel = 2000, first = 972;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channel, { static_cast<float>( 992.4 - 1.0215*first ), 1.0215f }, {} );
  auto counts = make_shared<vector<float>>( num_channel, 0.0f );
  for( size_t i = 0; i < num_channel; ++i )
    (*counts)[i] = (i < first) ? std::max( 300.0f, 543.0f - 25.0f*(first - i) ) : (((i - first) < seen.size()) ? seen[i-first] : 250.0f);
  auto fg = make_shared<SpecUtils::Measurement>();
  fg->set_gamma_counts( counts, 900.0f, 900.0f );
  fg->set_energy_calibration( cal );
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = czt;

  PeakDef planned( energy, fwhm/2.35482, 12400.0 );
  planned.setAmplitudeUncert( 250.0 );
  planned.setNuclearTransition( DecayDataBaseServer::database()->nuclide( "U238" ), nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
  vector<string> trace;
  const vector<shared_ptr<const PeakDef>> fit = JointPeakPlanner::refit_in_policy_rois( { planned }, fg, {}, prefs, czt, 0.0, nullptr,
                                                                                        trace, {}, all_known, true );
  BOOST_REQUIRE_EQUAL( fit.size(), 1 );
  const PeakDef &p = *fit.front();
  BOOST_CHECK_MESSAGE( std::fabs( p.fwhm()/fwhm - 1.0 ) < 0.25, "the peak is " << p.fwhm() << " keV wide, not " << fwhm );
  BOOST_CHECK_MESSAGE( std::fabs( p.amplitude() - area ) < 0.25*area, p.amplitude() << " counts, not " << area );
}


BOOST_DATA_TEST_CASE( joint_fit_delivers_the_line, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ) );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_CLOSE( peak->amplitude(), cs137_area, 5.0 );
  // The width was held for the refit only: a later refit of the ROI fits it
  BOOST_CHECK( peak->fitFor( PeakDef::Sigma ) );
}


BOOST_DATA_TEST_CASE( joint_fit_ignores_search_peak_order, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  vector<shared_ptr<const PeakDef>> peaks = search( fg );
  // Two more search peaks, so an order can be wrong
  for( const double e : { 300.0, 1100.0 } )
  {
    auto p = make_shared<PeakDef>( e, 0.07 * std::sqrt( e * cs137_energy ) / 2.35482, 300.0 );
    p->setAmplitudeUncert( 60.0 );
    peaks.push_back( p );
  }
  vector<shared_ptr<const PeakDef>> reversed( rbegin(peaks), rend(peaks) );
  const FitPeaksForNuclides::PeakFitResult a = fit_cs137( scene_fit, fg, peaks ), b = fit_cs137( scene_fit, fg, reversed );
  BOOST_REQUIRE_EQUAL( a.observable_peaks.size(), b.observable_peaks.size() );
  for( size_t i = 0; i < a.observable_peaks.size(); ++i )
  {
    BOOST_CHECK_EQUAL( a.observable_peaks[i].mean(), b.observable_peaks[i].mean() );
    BOOST_CHECK_EQUAL( a.observable_peaks[i].amplitude(), b.observable_peaks[i].amplitude() );
  }
}


BOOST_DATA_TEST_CASE( joint_fit_keeps_clear_of_a_kept_roi, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  // A user ROI of no requested source just below the line is kept, and the new ROI stops short of it
  auto user = make_shared<PeakDef>( 570.0, 15.0, 500.0 );
  user->continuum()->setType( PeakContinuum::OffsetType::Linear );
  user->continuum()->setRange( 540.0, 615.0 );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ), { user } );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak && peak->continuum() );
  BOOST_CHECK_GE( peak->continuum()->lowerEnergy(), 615.0 );
  BOOST_CHECK( std::find( begin(result.original_peaks_to_remove), end(result.original_peaks_to_remove), user )
               == end(result.original_peaks_to_remove) );
}


BOOST_DATA_TEST_CASE( joint_fit_replaces_a_user_roi_of_the_source, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( "Cs137" );
  auto user = make_shared<PeakDef>( 655.0, 20.0, 15000.0 );
  user->setNuclearTransition( nuc, nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
  user->continuum()->setType( PeakContinuum::OffsetType::Linear );
  user->continuum()->setRange( 610.0, 710.0 );
  BOOST_REQUIRE( user->parentNuclide() == nuc );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ), { user } );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  BOOST_CHECK( cs137_peak( result ) );
  BOOST_CHECK( std::find( begin(result.original_peaks_to_remove), end(result.original_peaks_to_remove), user )
               != end(result.original_peaks_to_remove) );
  for( const string &w : result.warnings )
    BOOST_CHECK_MESSAGE( !SpecUtils::icontains( w, "delivered no peak" ), "unexpected warning: " + w );
}


BOOST_DATA_TEST_CASE( joint_fit_with_a_zero_width_drf, both_fits, scene_fit )
{
  set_data_dir();
  // A response whose resolution curve is zero (as a fitted polynomial can be outside its range) must not
  //  stall the planner; the detector class' width stands in
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  auto drf = make_shared<DetectorPeakResponse>( "zero width", "" );
  drf->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setFwhmCoefficients( { 0.0f, 0.0f }, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ), {}, nullptr, drf );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_GT( peak->fwhm(), 0.5 * 0.07 * cs137_energy );
}


BOOST_DATA_TEST_CASE( joint_fit_rebins_a_background_on_another_calibration, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  // A flat background 10x the live time, calibrated 2 % differently
  auto bg = make_shared<SpecUtils::Measurement>();
  bg->set_gamma_counts( make_shared<vector<float>>( fg->num_gamma_channels(), 1000.0f ), 3000.0f, 3000.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( fg->num_gamma_channels(), { 0.0f, 1.02f * 3000.0f / fg->num_gamma_channels() }, {} );
  bg->set_energy_calibration( cal );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ), {}, bg );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const bool rebinned = std::any_of( begin(result.roi_plan_trace), end(result.roi_plan_trace), []( const string &t ){
    return SpecUtils::icontains( t, "background: rebinned" );
  } );
  BOOST_CHECK( rebinned );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_CLOSE( peak->amplitude(), cs137_area, 10.0 );
}


BOOST_DATA_TEST_CASE( joint_fit_of_an_empty_spectrum, both_fits, scene_fit )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  fg->set_gamma_counts( make_shared<vector<float>>( fg->num_gamma_channels(), 0.0f ), 300.0f, 300.0f );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( scene_fit, fg, search( fg ) );
  BOOST_CHECK( !cs137_peak( result ) );
}


BOOST_AUTO_TEST_CASE( weak_lines_cannot_take_a_peak_their_siblings_deny )
{
  set_data_dir();
  // A big line at 1436 keV (a LaBr3's La138) and nothing at 1001 keV: U238's Pa234m lines at 1434 keV (1 % of
  //  its 1001 keV line) cannot be it, however the efficiency curve is drawn
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  const vector<float> &edges = *fg->channel_energies();
  auto counts = make_shared<vector<float>>( *fg->gamma_counts() );
  const PeakDef line( 1435.8, 0.07 * std::sqrt( 1435.8 * 661.66 ) / 2.35482, 20000.0 );
  for( size_t i = 0; i < counts->size(); ++i )
    (*counts)[i] += static_cast<float>( line.gauss_integral( edges[i], edges[i+1] ) );
  fg->set_gamma_counts( counts, 300.0f, 300.0f );

  const SandiaDecay::Nuclide * const u238 = DecayDataBaseServer::database()->nuclide( "U238" );
  BOOST_REQUIRE( u238 );
  JointPeakPlanner::Options opt;
  const JointPeakPlanner::Result result = JointPeakPlanner::fit( fg, nullptr, { RelActCalcAuto::SrcVariant( u238 ) },
                                                                  peaks_at( { 1435.8 }, 0.0, 0.0 ), nai, nullptr, opt );
  BOOST_REQUIRE_MESSAGE( result.ok, "planner failed: " + result.error );
  for( const PeakDef &p : result.peaks )
    BOOST_CHECK_MESSAGE( (p.parentNuclide() != u238) || (std::fabs( p.mean() - 1435.8 ) > p.fwhm()),
                         "U238 took the " << p.mean() << " keV peak" );
  const bool vetoed = std::any_of( begin(result.trace), end(result.trace), []( const string &t ){
    return SpecUtils::icontains( t, "SIBLINGS" );
  } );
  BOOST_CHECK( vetoed );
}


BOOST_AUTO_TEST_CASE( a_shielded_source_keeps_a_line_nothing_else_explains )
{
  set_data_dir();
  // Am241 behind a thick shield: its 123-125 keV lines (0.005 %) strong, its 59.5 keV line (36 %) nearly gone.
  //  Far more shield than the sibling veto's transmission bound allows, but nothing else can make a line at
  //  124 keV, so the source keeps it
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  const vector<float> &edges = *fg->channel_energies();
  auto counts = make_shared<vector<float>>( *fg->gamma_counts() );
  for( const pair<double,double> &e_a : { pair<double,double>( 59.54, 300.0 ), pair<double,double>( 124.85, 20000.0 ) } )
  {
    const PeakDef line( e_a.first, 0.07 * std::sqrt( e_a.first * 661.66 ) / 2.35482, e_a.second );
    for( size_t i = 0; i < counts->size(); ++i )
      (*counts)[i] += static_cast<float>( line.gauss_integral( edges[i], edges[i+1] ) );
  }
  fg->set_gamma_counts( counts, 300.0f, 300.0f );

  const SandiaDecay::Nuclide * const am241 = DecayDataBaseServer::database()->nuclide( "Am241" );
  BOOST_REQUIRE( am241 );
  JointPeakPlanner::Options opt;
  const JointPeakPlanner::Result result = JointPeakPlanner::fit( fg, nullptr, { RelActCalcAuto::SrcVariant( am241 ) },
                                                                  peaks_at( { 59.54, 124.85 }, 0.0, 0.0 ), nai, nullptr, opt );
  BOOST_REQUIRE_MESSAGE( result.ok, "planner failed: " + result.error );
  const bool kept = std::any_of( begin(result.peaks), end(result.peaks), [am241]( const PeakDef &p ){
    return (p.parentNuclide() == am241) && (std::fabs( p.mean() - 124.85 ) < p.fwhm()) && (p.amplitude() > 10000.0);
  } );
  BOOST_CHECK_MESSAGE( kept, "Am241 did not get the 124 keV line" );
  const bool vetoed = std::any_of( begin(result.trace), end(result.trace), []( const string &t ){
    return SpecUtils::icontains( t, "SIBLINGS" );
  } );
  BOOST_CHECK( !vetoed );
  if( !kept || vetoed )
  {
    for( const string &t : result.trace )
      BOOST_TEST_MESSAGE( t );
  }
}
