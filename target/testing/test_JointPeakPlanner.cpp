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

#include <cmath>
#include <string>
#include <memory>
#include <vector>
#include <stdexcept>

#define BOOST_TEST_MODULE JointPeakPlanner_suite
#include <boost/test/included/unit_test.hpp>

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


// FitPeaksForNuclides::fit_peaks_for_nuclides for Cs137 on a NaI, as the GUI calls it (the joint path)
FitPeaksForNuclides::PeakFitResult fit_cs137( const shared_ptr<const SpecUtils::Measurement> &fg,
                                              const vector<shared_ptr<const PeakDef>> &search_peaks,
                                              const vector<shared_ptr<const PeakDef>> &user_peaks = {},
                                              const shared_ptr<const SpecUtils::Measurement> &background = nullptr,
                                              const shared_ptr<const DetectorPeakResponse> &drf = nullptr )
{
  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = nai;
  const FitPeaksForNuclides::PeakFitForNuclideConfig config = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( nai );
  BOOST_REQUIRE( config.use_joint_planner );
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


BOOST_AUTO_TEST_CASE( joint_fit_delivers_the_line )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ) );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_CLOSE( peak->amplitude(), cs137_area, 5.0 );
  // The width was held for the refit only: a later refit of the ROI fits it
  BOOST_CHECK( peak->fitFor( PeakDef::Sigma ) );
}


BOOST_AUTO_TEST_CASE( joint_fit_ignores_search_peak_order )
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
  const FitPeaksForNuclides::PeakFitResult a = fit_cs137( fg, peaks ), b = fit_cs137( fg, reversed );
  BOOST_REQUIRE_EQUAL( a.observable_peaks.size(), b.observable_peaks.size() );
  for( size_t i = 0; i < a.observable_peaks.size(); ++i )
  {
    BOOST_CHECK_EQUAL( a.observable_peaks[i].mean(), b.observable_peaks[i].mean() );
    BOOST_CHECK_EQUAL( a.observable_peaks[i].amplitude(), b.observable_peaks[i].amplitude() );
  }
}


BOOST_AUTO_TEST_CASE( joint_fit_keeps_clear_of_a_kept_roi )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  // A user ROI of no requested source just below the line is kept, and the new ROI stops short of it
  auto user = make_shared<PeakDef>( 570.0, 15.0, 500.0 );
  user->continuum()->setType( PeakContinuum::OffsetType::Linear );
  user->continuum()->setRange( 540.0, 615.0 );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ), { user } );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak && peak->continuum() );
  BOOST_CHECK_GE( peak->continuum()->lowerEnergy(), 615.0 );
  BOOST_CHECK( std::find( begin(result.original_peaks_to_remove), end(result.original_peaks_to_remove), user )
               == end(result.original_peaks_to_remove) );
}


BOOST_AUTO_TEST_CASE( joint_fit_replaces_a_user_roi_of_the_source )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  const SandiaDecay::Nuclide * const nuc = DecayDataBaseServer::database()->nuclide( "Cs137" );
  auto user = make_shared<PeakDef>( 655.0, 20.0, 15000.0 );
  user->setNuclearTransition( nuc, nullptr, -1, PeakDef::SourceGammaType::NormalGamma );
  user->continuum()->setType( PeakContinuum::OffsetType::Linear );
  user->continuum()->setRange( 610.0, 710.0 );
  BOOST_REQUIRE( user->parentNuclide() == nuc );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ), { user } );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  BOOST_CHECK( cs137_peak( result ) );
  BOOST_CHECK( std::find( begin(result.original_peaks_to_remove), end(result.original_peaks_to_remove), user )
               != end(result.original_peaks_to_remove) );
  for( const string &w : result.warnings )
    BOOST_CHECK_MESSAGE( !SpecUtils::icontains( w, "delivered no peak" ), "unexpected warning: " + w );
}


BOOST_AUTO_TEST_CASE( joint_fit_with_a_zero_width_drf )
{
  set_data_dir();
  // A response whose resolution curve is zero (as a fitted polynomial can be outside its range) must not
  //  stall the planner; the detector class' width stands in
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  auto drf = make_shared<DetectorPeakResponse>( "zero width", "" );
  drf->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                      DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setFwhmCoefficients( { 0.0f, 0.0f }, DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ), {}, nullptr, drf );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_GT( peak->fwhm(), 0.5 * 0.07 * cs137_energy );
}


BOOST_AUTO_TEST_CASE( joint_fit_rebins_a_background_on_another_calibration )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = cs137_spectrum();
  // A flat background 10x the live time, calibrated 2 % differently
  auto bg = make_shared<SpecUtils::Measurement>();
  bg->set_gamma_counts( make_shared<vector<float>>( fg->num_gamma_channels(), 1000.0f ), 3000.0f, 3000.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( fg->num_gamma_channels(), { 0.0f, 1.02f * 3000.0f / fg->num_gamma_channels() }, {} );
  bg->set_energy_calibration( cal );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ), {}, bg );
  BOOST_REQUIRE_MESSAGE( result.status == RelActCalcAuto::RelActAutoSolution::Status::Success, result.error_message );
  const bool rebinned = std::any_of( begin(result.roi_plan_trace), end(result.roi_plan_trace), []( const string &t ){
    return SpecUtils::icontains( t, "background: rebinned" );
  } );
  BOOST_CHECK( rebinned );
  const PeakDef * const peak = cs137_peak( result );
  BOOST_REQUIRE( peak );
  BOOST_CHECK_CLOSE( peak->amplitude(), cs137_area, 10.0 );
}


BOOST_AUTO_TEST_CASE( joint_fit_of_an_empty_spectrum )
{
  set_data_dir();
  const shared_ptr<SpecUtils::Measurement> fg = flat_spectrum( SpecUtils::EnergyCalType::Polynomial );
  fg->set_gamma_counts( make_shared<vector<float>>( fg->num_gamma_channels(), 0.0f ), 300.0f, 300.0f );
  const FitPeaksForNuclides::PeakFitResult result = fit_cs137( fg, search( fg ) );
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
