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
#include <tuple>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <iostream>

#define BOOST_TEST_MODULE PeakRoiPolicy_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/PeakFitDetPrefs.h"

using namespace std;

/* Tests of the ROI policy shared by every peak fit (`PeakRoiPolicy`), on noiseless synthetic HPGe
 spectra (0.25 keV channels): the continuum type it picks, the join/separate rule, and that a new ROI
 holds its lines and stays clear of its neighbours.
 */
namespace
{
  const double sm_fwhm = 1.6;     // keV, near 662 keV
  const double sm_sigma = sm_fwhm / 2.35482;

  struct Line
  {
    double mean;
    double area;
    double step;  // counts/channel the continuum is higher below the peak than above it
  };

  /** Expected counts: a continuum of `continuum` counts/channel (plus `slope` per keV), with Gaussian
   peaks, each optionally on a step. */
  shared_ptr<const SpecUtils::Measurement> make_spectrum( const vector<Line> &lines,
                                                          const double continuum,
                                                          const double slope = 0.0 )
  {
    const size_t nchannel = 8192;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( nchannel, {0.0f, 0.25f}, {} );

    auto counts = make_shared<vector<float>>( nchannel, 0.0f );
    for( size_t ch = 0; ch < nchannel; ++ch )
    {
      const double lo = cal->energy_for_channel( ch ), hi = cal->energy_for_channel( ch + 1 );
      const double mid = 0.5*(lo + hi);
      double c = std::max( 0.0, continuum + slope*(mid - 662.0) );
      for( const Line &l : lines )
      {
        const double cdf_lo = 0.5*std::erfc( -(lo - l.mean) / (sm_sigma*std::sqrt(2.0)) );
        const double cdf_hi = 0.5*std::erfc( -(hi - l.mean) / (sm_sigma*std::sqrt(2.0)) );
        c += l.area * (cdf_hi - cdf_lo);
        c += l.step * (1.0 - 0.5*(cdf_lo + cdf_hi));
      }
      (*counts)[ch] = static_cast<float>( c );
    }//for( size_t ch = 0; ch < nchannel; ++ch )

    auto meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( counts, 300.0f, 300.0f );
    meas->set_energy_calibration( cal );
    return meas;
  }//make_spectrum(...)


  shared_ptr<const PeakFitDetPrefs> hpge_prefs()
  {
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = PeakFitUtils::CoarseResolutionType::High;
    return prefs;
  }


  bool is_step( const PeakContinuum::OffsetType type )
  {
    switch( type )
    {
      case PeakContinuum::FlatStep:     case PeakContinuum::LinearStep:     case PeakContinuum::BiLinearStep:
      case PeakContinuum::FlatStepCDF:  case PeakContinuum::LinearStepCDF:  case PeakContinuum::BiLinearStepCDF:
        return true;
      default:
        return false;
    }
  }//is_step(...)


  /** An existing peak with its own ROI of +-`half_width_fwhm` FWHM. */
  shared_ptr<const PeakDef> existing_peak( const double mean, const double area, const double half_width_fwhm )
  {
    auto p = make_shared<PeakDef>( mean, sm_sigma, area );
    p->continuum()->setType( PeakContinuum::Linear );
    p->continuum()->setRange( mean - half_width_fwhm*sm_fwhm, mean + half_width_fwhm*sm_fwhm );
    return p;
  }
}//namespace


BOOST_AUTO_TEST_CASE( StrongPeakOnComptonStep )
{
  // A strong peak whose continuum is 40% higher below it than above: a step continuum.
  const auto meas = make_spectrum( { {662.0, 2.0E5, 80.0} }, 200.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );

  const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { {662.0, 2.0E5} } );
  BOOST_TEST_MESSAGE( "Step peak: " << choice.reason );
  BOOST_REQUIRE( choice.valid );
  BOOST_CHECK( is_step( choice.continuum ) );
  BOOST_CHECK( (choice.lower < 662.0 - sm_fwhm) && (choice.upper > 662.0 + sm_fwhm) );
}


BOOST_AUTO_TEST_CASE( StrongPeakOnFlatContinuum )
{
  // The same peak with no step: a polynomial continuum, and a ROI of a few FWHM.
  const auto meas = make_spectrum( { {662.0, 2.0E5, 0.0} }, 200.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );

  const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { {662.0, 2.0E5} } );
  BOOST_TEST_MESSAGE( "Flat peak: " << choice.reason );
  BOOST_REQUIRE( choice.valid );
  BOOST_CHECK( !is_step( choice.continuum ) );
  const double width_fwhm = (choice.upper - choice.lower) / sm_fwhm;
  BOOST_CHECK_GE( width_fwhm, 2.5 );
  BOOST_CHECK_LE( width_fwhm, 16.0 );
  BOOST_CHECK( (choice.lower < 662.0 - sm_fwhm) && (choice.upper > 662.0 + sm_fwhm) );

  // `choose_continuum` for the chosen range agrees with `choose_new_roi`.
  BOOST_CHECK_EQUAL( policy.choose_continuum( choice.lower, choice.upper, { {662.0, 2.0E5} } ), choice.continuum );

  // The estimated line is close to the true area (+-1 FWHM net counts, corrected to the whole peak).
  const PeakRoiPolicy::Line est = policy.line_at( 662.0 );
  BOOST_CHECK_CLOSE( est.amplitude, 2.0E5, 10.0 );
}


BOOST_AUTO_TEST_CASE( SparseContinuumIsConstant )
{
  // A small peak on a sparse continuum: the sidebands cannot measure a slope.
  const auto meas = make_spectrum( { {662.0, 40.0, 0.0} }, 0.2 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );

  const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { {662.0, 40.0} } );
  BOOST_TEST_MESSAGE( "Sparse peak: " << choice.reason );
  BOOST_REQUIRE( choice.valid );
  BOOST_CHECK_EQUAL( choice.continuum, PeakContinuum::Constant );
}


BOOST_AUTO_TEST_CASE( JoinOrSeparate )
{
  // The existing ROI is only +-1.2 FWHM, so every line is outside it and the share-or-separate rule
  //  decides: HPGe shares below `share_always` (3 FWHM) and separates above `separate_always` (4 FWHM);
  //  in between it looks for a clean continuum window (logged, not checked).
  const double e0 = 662.0, a0 = 1.0E5;
  for( const double sep_fwhm : { 1.5, 2.5, 3.5, 5.0, 8.0 } )
  {
    const double e1 = e0 + sep_fwhm*sm_fwhm, a1 = 2.0E4;
    const auto meas = make_spectrum( { {e0, a0, 0.0}, {e1, a1, 0.0} }, 100.0 );
    PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, e0, sm_fwhm );

    const vector<shared_ptr<const PeakDef>> roi{ existing_peak( e0, a0, 1.2 ) };
    string why;
    const bool join = policy.should_join( { {e1, a1} }, roi, &why );
    BOOST_TEST_MESSAGE( "Separation " << sep_fwhm << " FWHM: " << (join ? "join" : "separate") << " - " << why );
    if( sep_fwhm < 3.0 )
      BOOST_CHECK_MESSAGE( join, "a line " << sep_fwhm << " FWHM from a ROI's peak should join it" );
    else if( sep_fwhm > 4.0 )
      BOOST_CHECK_MESSAGE( !join, "a line " << sep_fwhm << " FWHM from a ROI's peak should not join it" );
  }//for( separations )
}


BOOST_AUTO_TEST_CASE( LineInsideRoiJoins )
{
  // A line within an existing ROI's range always joins it, however weak.
  const auto meas = make_spectrum( { {662.0, 1.0E5, 0.0}, {665.0, 50.0, 0.0} }, 100.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );
  const vector<shared_ptr<const PeakDef>> roi{ existing_peak( 662.0, 1.0E5, 3.0 ) };
  BOOST_CHECK( policy.should_join( { {665.0, 50.0} }, roi ) );
}


BOOST_AUTO_TEST_CASE( NewRoiRespectsNeighbours )
{
  // A neighbouring ROI ends 3 FWHM below the line: the new ROI must not reach into it.
  const auto meas = make_spectrum( { {650.0, 1.0E5, 0.0}, {662.0, 5.0E4, 0.0} }, 100.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );
  policy.set_obstacles( { existing_peak( 650.0, 1.0E5, 2.5 ) } );

  const double limit = 662.0 - 3.0*sm_fwhm;
  const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { {662.0, 5.0E4} }, limit );
  BOOST_TEST_MESSAGE( "Bounded ROI: " << choice.reason );
  BOOST_REQUIRE( choice.valid );
  BOOST_CHECK_GE( choice.lower, limit );
  BOOST_CHECK( (choice.lower < 662.0) && (choice.upper > 662.0) );

  // A neighbour that leaves less than the minimum sideband: no room, the line must join it.
  const PeakRoiPolicy::RoiChoice cramped = policy.choose_new_roi( { {662.0, 5.0E4} }, 662.0 - 0.3*sm_fwhm );
  BOOST_TEST_MESSAGE( "Cramped ROI: " << cramped.reason );
  BOOST_CHECK( !cramped.valid );
}


BOOST_AUTO_TEST_CASE( UnfitDataPeakIsObstacle )
{
  // A strong peak 3.2 FWHM above the line, that no one has fit: the ROI stops short of it, as it would
  //  for an existing peak.
  const double e1 = 662.0 + 3.2*sm_fwhm;
  const auto meas = make_spectrum( { {662.0, 1.0E5, 0.0}, {e1, 5.0E4, 0.0} }, 100.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );

  const PeakRoiPolicy::RoiChoice choice = policy.choose_new_roi( { {662.0, 1.0E5} } );
  BOOST_TEST_MESSAGE( "Beside an unfit peak: " << choice.reason );
  BOOST_REQUIRE( choice.valid );
  BOOST_CHECK_LE( choice.upper, e1 - sm_fwhm );
  BOOST_CHECK( (choice.lower < 662.0 - sm_fwhm) && (choice.upper > 662.0 + 0.5*sm_fwhm) );
}


BOOST_AUTO_TEST_CASE( CoverRangeIsTakenIn )
{
  // A cover range a little wider than the ROI the line gets on its own is taken in whole ...
  const auto meas = make_spectrum( { {662.0, 1.0E5, 0.0} }, 100.0 );
  PeakRoiPolicy policy( meas, hpge_prefs(), nullptr, 662.0, sm_fwhm );
  const double inf = std::numeric_limits<double>::infinity();
  const PeakRoiPolicy::RoiChoice own = policy.choose_new_roi( { {662.0, 1.0E5} } );
  BOOST_REQUIRE( own.valid );
  const double cover_lo = own.lower - 0.5*sm_fwhm, cover_hi = own.upper + 0.5*sm_fwhm;
  const PeakRoiPolicy::RoiChoice wide = policy.choose_new_roi( { {662.0, 1.0E5} }, -inf, inf, cover_lo, cover_hi );
  BOOST_TEST_MESSAGE( "Covered ROI: " << wide.reason );
  BOOST_REQUIRE( wide.valid );
  BOOST_CHECK_LE( wide.lower, cover_lo );
  BOOST_CHECK_GE( wide.upper, cover_hi );

  // ... a much wider one only about a FWHM past it (plus channel alignment) ...
  const PeakRoiPolicy::RoiChoice capped = policy.choose_new_roi( { {662.0, 1.0E5} }, -inf, inf, 600.0, 720.0 );
  BOOST_TEST_MESSAGE( "Capped cover: " << capped.reason );
  BOOST_REQUIRE( capped.valid );
  BOOST_CHECK_GE( capped.lower, own.lower - 1.5*sm_fwhm );
  BOOST_CHECK_LE( capped.upper, own.upper + 1.5*sm_fwhm );

  // ... and not past a neighbouring peak.
  const auto meas2 = make_spectrum( { {662.0, 1.0E5, 0.0}, {672.0, 5.0E4, 0.0} }, 100.0 );
  PeakRoiPolicy policy2( meas2, hpge_prefs(), nullptr, 662.0, sm_fwhm );
  policy2.set_obstacles( { existing_peak( 672.0, 5.0E4, 2.5 ) } );
  const PeakRoiPolicy::RoiChoice clipped = policy2.choose_new_roi( { {662.0, 1.0E5} }, -inf, inf, 650.0, 680.0 );
  BOOST_TEST_MESSAGE( "Covered ROI beside a peak: " << clipped.reason );
  BOOST_REQUIRE( clipped.valid );
  BOOST_CHECK_LE( clipped.upper, 672.0 - sm_fwhm );
}


BOOST_AUTO_TEST_CASE( FwhmFromPeaks )
{
  // Peaks at 1.2 times the generic HPGe width give a model near that width; a hump five times wider than
  //  any line does not vote.
  const PeakFitUtils::CoarseResolutionType hpge = PeakFitUtils::CoarseResolutionType::High;
  vector<Line> truth;
  vector<shared_ptr<const PeakDef>> peaks;
  for( const double e : { 122.0, 344.0, 662.0, 779.0, 964.0, 1112.0, 1408.0 } )
  {
    const double fwhm = 1.2 * PeakFitUtils::hpge_fwhm_fcn( static_cast<float>(e) );
    truth.push_back( {e, 5.0E4, 0.0} );
    peaks.push_back( make_shared<PeakDef>( e, fwhm / 2.35482, 5.0E4 ) );
  }
  const auto meas = make_spectrum( truth, 100.0 );

  const double expected = 1.2 * PeakFitUtils::hpge_fwhm_fcn( 800.0f );
  const double from_lines = PeakRoiPolicy::fwhm_from_peaks( meas, hpge, peaks, 800.0 );
  BOOST_CHECK_CLOSE( from_lines, expected, 10.0 );

  peaks.push_back( make_shared<PeakDef>( 800.0, 5.0*expected / 2.35482, 1.0E5 ) );
  const double with_hump = PeakRoiPolicy::fwhm_from_peaks( meas, hpge, peaks, 800.0 );
  BOOST_CHECK_CLOSE( with_hump, from_lines, 1.0 );

  BOOST_CHECK_EQUAL( PeakRoiPolicy::fwhm_from_peaks( meas, hpge, {}, 800.0 ), 0.0 );
}


BOOST_AUTO_TEST_CASE( SecondDerivativeCandidateSigma )
{
  // A NaI-like spectrum (1024 channels to 3 MeV, so an 11-channel smoothing window above ~200 keV): the
  //  second-derivative candidate reads a peak wider than it is, by a lot for a narrow one.  The width with
  //  the smoothing taken out is close to the truth, and a peak narrow enough to sit on the window's own
  //  width is reported as unrecoverable (0).
  const size_t nchannel = 1024;
  const double kev_per_channel = 3000.0 / nchannel;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, {0.0f, static_cast<float>(kev_per_channel)}, {} );

  struct TruePeak{ double mean, sigma, area; };
  const vector<TruePeak> truth{ {500.0, 1.2*kev_per_channel, 2.0E4},     // narrow: at the window's floor
                                {1200.0, 6.0*kev_per_channel, 4.0E4},
                                {2000.0, 9.0*kev_per_channel, 4.0E4} };

  auto counts = make_shared<vector<float>>( nchannel, 0.0f );
  for( size_t ch = 0; ch < nchannel; ++ch )
  {
    const double lo = cal->energy_for_channel( ch ), hi = cal->energy_for_channel( ch + 1 );
    double c = 50.0;
    for( const TruePeak &p : truth )
      c += p.area * 0.5 * (std::erf( (hi - p.mean) / (p.sigma*std::sqrt(2.0)) ) - std::erf( (lo - p.mean) / (p.sigma*std::sqrt(2.0)) ));
    (*counts)[ch] = static_cast<float>( c );
  }
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( counts, 300.0f, 300.0f );
  meas->set_energy_calibration( cal );

  auto prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = PeakFitUtils::CoarseResolutionType::Low;

  const size_t start_channel = 100;  // above the low-energy region, which uses a narrower window
  vector<tuple<float,float,float>> candidates;
  secondDerivativePeakCanidates( meas, prefs, start_channel, nchannel - 2, candidates );

  for( const TruePeak &p : truth )
  {
    const tuple<float,float,float> *cand = nullptr;
    for( const tuple<float,float,float> &c : candidates )
    {
      if( std::fabs( std::get<0>(c) - p.mean ) < p.sigma )
        cand = &c;
    }
    BOOST_REQUIRE_MESSAGE( cand, "No candidate for the " << p.mean << " keV peak" );

    const double measured = std::get<1>( *cand );
    const double recovered = secondDerivativeCandidateSigma( meas, prefs, start_channel, std::get<0>(*cand), measured );
    BOOST_TEST_MESSAGE( p.mean << " keV: true sigma " << p.sigma << ", candidate " << measured << ", recovered " << recovered );
    BOOST_CHECK_GT( measured, 1.05*p.sigma );
    if( p.sigma < 2.0*kev_per_channel )
    {
      BOOST_CHECK_EQUAL( recovered, 0.0 );
    }else
    {
      BOOST_CHECK_CLOSE( recovered, p.sigma, 10.0 );
    }
  }//for( const TruePeak &p : truth )
}


BOOST_AUTO_TEST_CASE( FindPeaksInUserRangeContinuum )
{
  // Four peaks over 100 channels (a Ctrl-drag, or "Add peak to ROI")
  const vector<Line> truth{ {650.0, 2.0E4, 0.0}, {655.0, 2.0E4, 0.0}, {660.0, 2.0E4, 0.0}, {665.0, 2.0E4, 0.0} };
  const auto meas = make_spectrum( truth, 100.0 );
  const double x0 = 645.0, x1 = 670.0;

  vector<shared_ptr<PeakDef>> answer;
  double chi2 = 0.0;

  // An explicit continuum type is always used.
  findPeaksInUserRange( x0, x1, 4, UniformInitialGuess, meas, nullptr, hpge_prefs(), answer, chi2,
                        PeakContinuum::Linear );
  BOOST_REQUIRE_EQUAL( answer.size(), 4 );
  BOOST_CHECK_EQUAL( answer.front()->continuum()->type(), PeakContinuum::Linear );

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  // The legacy rules: Quadratic for more than three peaks over more than 20 channels.
  auto legacy_prefs = make_shared<PeakFitDetPrefs>( *hpge_prefs() );
  legacy_prefs->m_legacy_roi_rules = true;
  findPeaksInUserRange( x0, x1, 4, UniformInitialGuess, meas, nullptr, legacy_prefs, answer, chi2, std::nullopt );
  BOOST_REQUIRE_EQUAL( answer.size(), 4 );
  BOOST_CHECK_EQUAL( answer.front()->continuum()->type(), PeakContinuum::Quadratic );
#endif

  // A continuum the user fixed (here, a pinned quadratic term) keeps its type and the pin, when fit
  //  from the input peaks.
  auto continuum = make_shared<PeakContinuum>();
  continuum->setType( PeakContinuum::Quadratic );
  continuum->setRange( x0, x1 );
  continuum->setParameters( 0.5*(x0 + x1), { 100.0, 0.0, 0.0 }, {} );
  BOOST_REQUIRE( continuum->setPolynomialCoefFitFor( 2, false ) );

  vector<shared_ptr<PeakDef>> input;
  for( const Line &l : truth )
  {
    auto p = make_shared<PeakDef>( l.mean, sm_sigma, l.area );
    p->setContinuum( continuum );
    input.push_back( p );
  }

  answer = input;
  findPeaksInUserRange( x0, x1, 4, FromInputPeaks, meas, nullptr, hpge_prefs(), answer, chi2, std::nullopt );
  BOOST_REQUIRE_EQUAL( answer.size(), 4 );
  const shared_ptr<const PeakContinuum> fit_continuum = answer.front()->continuum();
  BOOST_CHECK_EQUAL( fit_continuum->type(), PeakContinuum::Quadratic );
  BOOST_REQUIRE_EQUAL( fit_continuum->fitForParameter().size(), 3 );
  BOOST_CHECK( !fit_continuum->fitForParameter()[2] );
  BOOST_CHECK( continuum.get() != fit_continuum.get() );  // the input peaks' continuum is not modified
}//FindPeaksInUserRangeContinuum
