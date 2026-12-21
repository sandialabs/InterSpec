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

/** Tests of `PeakSkewDetect`, the detection of a spectrum's peak skew from its strong peaks, on
 synthetic HPGe-like spectra: Gaussian peaks must give no skew (also when the largest peaks have a weak
 unresolved neighbour on their low side, which looks like a tail), tailed peaks must be detected with
 about the right tail.  The tuning against real and GADRAS-simulated spectra is done by
 target/peak_fit_improve_ai/harness/skew_detect_study.cpp; these are the correctness checks.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <iostream>
#include <functional>

#define BOOST_TEST_MODULE PeakSkewDetect_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakSkewDetect.h"
#include "InterSpec/PeakFitDetPrefs.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
typedef std::function<void(PeakDef &)> SkewSetter;

const PeakFitUtils::CoarseResolutionType sm_hpge = PeakFitUtils::CoarseResolutionType::High;


void set_data_dir()
{
  static bool s_set = false;
  if( s_set )
    return;
  s_set = true;

  string data_dir;
  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      data_dir = arg.substr( 10 );
  }

  if( data_dir.empty() || !SpecUtils::is_file( SpecUtils::append_path( data_dir, "sandia.decay.xml" ) ) )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
      {
        data_dir = d;
        break;
      }
    }
  }

  if( !data_dir.empty() )
    InterSpec::setStaticDataDirectory( data_dir );
}//set_data_dir()


/** Portable Poisson deviate: Knuth's product method for small means, a rounded normal for large ones. */
double poisson_deviate( const double mean, mt19937 &rng )
{
  if( !(mean > 0.0) )
    return 0.0;

  const auto uniform = [&rng]() -> double { return (static_cast<double>( rng() ) + 0.5) / 4294967296.0; };

  if( mean < 30.0 )
  {
    const double limit = std::exp( -mean );
    double product = 1.0;
    int count = 0;
    for( ; count < 1000; ++count )
    {
      product *= uniform();
      if( product <= limit )
        break;
    }
    return count;
  }

  const double normal = std::sqrt( -2.0*std::log( uniform() ) ) * std::cos( 2.0*M_PI*uniform() );
  return std::max( 0.0, std::round( mean + std::sqrt( mean )*normal ) );
}//poisson_deviate(...)


// Multiplies the HPGe-like resolution below; a CZT test sets it (and puts it back).
double sm_fwhm_scale = 1.0;

double fwhm_at( const double energy )
{
  return sm_fwhm_scale * std::sqrt( 1.0 + 0.0022*energy );
}


struct SynthPeak
{
  double energy, area;
  bool in_hint_search;  // false for an unresolved neighbour the hint search would not have found
};


/** An HPGe-like line list: well separated strong lines from 186 to 2614 keV. */
vector<SynthPeak> line_list( const double scale )
{
  vector<SynthPeak> peaks;
  for( const double energy : { 186.2, 238.6, 351.9, 583.2, 609.3, 661.7, 794.9, 911.2, 1001.0,
                               1120.3, 1173.2, 1332.5, 1460.8, 1764.5, 2204.1, 2614.5 } )
    peaks.push_back( SynthPeak{ energy, scale*30000.0*std::pow( 662.0/energy, 0.3 ), true } );
  return peaks;
}


shared_ptr<PeakDef> make_peak( const SynthPeak &p, const SkewSetter &set_skew )
{
  const shared_ptr<PeakDef> peak = make_shared<PeakDef>( p.energy, fwhm_at( p.energy )/2.35482, p.area );
  if( set_skew )
    set_skew( *peak );
  return peak;
}


/** The spectrum of the peaks on a falling continuum; noise-free if `seed` is negative. */
shared_ptr<const SpecUtils::Measurement> make_spectrum( const vector<SynthPeak> &peaks,
                                                        const SkewSetter &set_skew, const int seed )
{
  const size_t nchannel = 8192;
  const auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, 3000.0f/nchannel }, {} );
  const vector<float> &energies = *cal->channel_energies();

  // Continuum of 40 + 1500*exp(-E/300) counts per keV
  vector<double> expected( nchannel, 0.0 );
  for( size_t i = 0; i < nchannel; ++i )
  {
    const double e0 = energies[i], e1 = energies[i+1];
    expected[i] = 40.0*(e1 - e0) + 1500.0*300.0*(std::exp( -e0/300.0 ) - std::exp( -e1/300.0 ));
  }

  for( const SynthPeak &p : peaks )
    make_peak( p, set_skew )->gauss_integral( energies.data(), expected.data(), nchannel );

  vector<float> counts( nchannel );
  mt19937 rng( static_cast<unsigned int>( std::max( seed, 0 ) ) );
  for( size_t i = 0; i < nchannel; ++i )
    counts[i] = static_cast<float>( (seed < 0) ? expected[i] : poisson_deviate( expected[i], rng ) );

  const auto data = make_shared<SpecUtils::Measurement>();
  data->set_gamma_counts( make_shared<const vector<float>>( counts ), 3600.0f, 3600.0f );
  data->set_energy_calibration( cal );
  return data;
}//make_spectrum(...)


/** The hint peaks a search would give: a no-skew fit of each line the search would find, in its own ROI. */
vector<shared_ptr<const PeakDef>> hint_peaks( const vector<SynthPeak> &peaks,
                                              const shared_ptr<const SpecUtils::Measurement> &data )
{
  vector<shared_ptr<const PeakDef>> answer;
  for( const SynthPeak &p : peaks )
  {
    if( !p.in_hint_search )
      continue;

    const double fwhm = fwhm_at( p.energy );
    const shared_ptr<PeakDef> peak = make_peak( p, nullptr );
    const shared_ptr<PeakContinuum> continuum = peak->getContinuum();
    continuum->setType( PeakContinuum::OffsetType::Linear );
    continuum->setRange( p.energy - 4.0*fwhm, p.energy + 3.5*fwhm );
    continuum->calc_linear_continuum_eqn( data, p.energy, p.energy - 4.0*fwhm, p.energy + 3.5*fwhm, 2, 2 );

    const vector<shared_ptr<const PeakDef>> fit = PeakFitLM::fit_peaks_in_roi_LM( { peak }, data, sm_hpge );
    BOOST_REQUIRE( fit.size() == 1 );
    answer.push_back( fit.front() );
  }
  return answer;
}//hint_peaks(...)


/** The fraction of the peak's area more than 2 sigma below its mean, less a Gaussian's. */
double low_tail_fraction( const PeakDef &peak )
{
  const double m = peak.mean(), s = peak.sigma();
  return peak.gauss_integral( m - 25.0*s, m - 2.0*s ) / peak.amplitude() - 0.022750131948179195;
}


/** A peak at `energy` with the skew of `prefs`, as fits will start (and hold) it. */
PeakDef peak_with_prefs( const double energy, const PeakFitDetPrefs &prefs,
                         const shared_ptr<const SpecUtils::Measurement> &data )
{
  PeakDef peak( energy, fwhm_at( energy )/2.35482, 1000.0 );
  apply_prefs_skew_to_peak( peak, prefs, data, nullptr );
  return peak;
}


PeakSkewDetect::SkewDetectResult detect( const shared_ptr<const SpecUtils::Measurement> &data,
                                         const vector<shared_ptr<const PeakDef>> &hints,
                                         const string &label,
                                         const PeakSkewDetect::SkewDetectOptions &options = {} )
{
  const PeakSkewDetect::SkewDetectResult result
                                 = PeakSkewDetect::detect_skew( data, hints, sm_hpge, nullptr, options );
  BOOST_TEST_MESSAGE( label << ": " << result.summary << " (" << result.rois.size() << " ROIs, "
                      << result.cpu_seconds << " s)" );
  cout << label << ": " << result.summary << " (" << result.rois.size() << " ROIs, "
       << result.cpu_seconds << " s)" << endl;
  for( const PeakSkewDetect::ShapeResult &shape : result.shapes )
    cout << "    " << PeakDef::to_string( shape.type ) << ": votes " << shape.num_for << "/"
         << shape.num_voting << ", held-out " << shape.heldout_gain << ", area change "
         << shape.median_area_change << (shape.passed ? ", passed" : (", " + shape.reason))
         << (shape.extrapolation_limit.empty() ? "" : (" (" + shape.extrapolation_limit + ")")) << endl;

  if( getenv( "SKEW_DETECT_VERBOSE" ) )
  {
    for( const PeakSkewDetect::ShapeResult &shape : result.shapes )
    {
      cout << "  " << PeakDef::to_string( shape.type ) << " (vote threshold " << shape.vote_threshold << "):" << endl;
      for( size_t r = 0; r < shape.roi_fits.size(); ++r )
      {
        const PeakSkewDetect::RoiShapeFit &rf = shape.roi_fits[r];
        cout << "    " << result.rois[r].energy << " keV: valid=" << rf.valid << " gain=" << rf.gain
             << " nbr=" << result.rois[r].neighbour_low_gain << "/" << result.rois[r].neighbour_high_gain
             << " heldout=" << shape.heldout_roi_gains[r] << " expected=" << shape.expected_roi_gains[r]
             << " vote=" << shape.votes_for[r]
             << " ambiguous=" << shape.ambiguous[r] << " outlier=" << shape.outlier[r]
             << " low tail=" << rf.low_tail_fraction << " high tail=" << rf.high_tail_fraction
             << " edge share=" << rf.edge_tail_share << " outside=" << rf.outside_fraction << " values=";
        for( const double v : rf.skew_values )
          cout << v << ",";
        cout << " bound=" << rf.at_bound << endl;
      }
    }
  }//if( verbose )
  return result;
}//detect(...)


/** Whether any candidate shape passed every test - with `always_run_full_evidence`, what the decision
 would have been without the quick screen.
 */
bool any_shape_passed( const PeakSkewDetect::SkewDetectResult &result, string &which )
{
  which.clear();
  for( const PeakSkewDetect::ShapeResult &shape : result.shapes )
  {
    if( shape.passed )
      which += string( which.empty() ? "" : ", " ) + PeakDef::to_string( shape.type );
  }
  return !which.empty();
}


PeakSkewDetect::SkewDetectOptions full_evidence_options()
{
  PeakSkewDetect::SkewDetectOptions options;
  options.always_run_full_evidence = true;
  return options;
}


const SkewSetter sm_gauss_exp = []( PeakDef &p ){
  // A moderate HPGe tail, smaller (larger k) at higher energy: about 3% more area beyond 2 sigma
  //  below the mean than a Gaussian has at 662 keV, 1% at 2614 keV.
  p.setSkewType( PeakDef::SkewType::GaussExp );
  p.set_coefficient( 1.1 + 0.0003*p.mean(), PeakDef::SkewPar0 );
};

const SkewSetter sm_gadras = []( PeakDef &p ){
  // A low-side-only GADRAS tail of 8% at 661 keV.
  p.setSkewType( PeakDef::SkewType::GadrasGeneric );
  const double values[6] = { 8.0, 0.0, 0.3, 0.0, 0.0, 0.0 };
  for( size_t i = 0; i < 6; ++i )
    p.set_coefficient( values[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
};

const SkewSetter sm_exp_gauss_exp = []( PeakDef &p ){
  p.setSkewType( PeakDef::SkewType::ExpGaussExp );
  p.set_coefficient( 1.2, PeakDef::SkewPar0 );
  p.set_coefficient( 1.5, PeakDef::SkewPar1 );
};

const SkewSetter sm_gadras_moderate = []( PeakDef &p ){
  // A low-side-only GADRAS tail of 3% at 661 keV, about what real HPGe spectra give.
  p.setSkewType( PeakDef::SkewType::GadrasGeneric );
  const double values[6] = { 3.0, 0.0, 0.3, 0.0, 0.0, 0.0 };
  for( size_t i = 0; i < 6; ++i )
    p.set_coefficient( values[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
};

const SkewSetter sm_long_gauss_exp = []( PeakDef &p ){
  // A longer GaussExp tail, as HPGe tails from incomplete charge collection are.
  p.setSkewType( PeakDef::SkewType::GaussExp );
  p.set_coefficient( 0.8, PeakDef::SkewPar0 );
};
}//namespace


BOOST_AUTO_TEST_CASE( eligibility )
{
  using CRT = PeakFitUtils::CoarseResolutionType;
  BOOST_CHECK( PeakSkewDetect::is_eligible( nullptr, CRT::High ) );
  BOOST_CHECK( PeakSkewDetect::is_eligible( nullptr, CRT::CZT ) );
  BOOST_CHECK( !PeakSkewDetect::is_eligible( nullptr, CRT::LaBr ) );
  BOOST_CHECK( !PeakSkewDetect::is_eligible( nullptr, CRT::Low ) );
  BOOST_CHECK( !PeakSkewDetect::is_eligible( nullptr, CRT::Unknown ) );

  PeakFitDetPrefs prefs;
  prefs.m_det_type = CRT::High;
  prefs.m_peak_skew_type = PeakDef::SkewType::NoSkew;
  for( const PeakFitDetPrefs::LoadingSource source : { PeakFitDetPrefs::LoadingSource::Default,
         PeakFitDetPrefs::LoadingSource::DefaultForDetectorType, PeakFitDetPrefs::LoadingSource::FromSpectralData } )
  {
    prefs.m_source = source;
    BOOST_CHECK( PeakSkewDetect::is_eligible( &prefs, CRT::Unknown ) );  // the prefs' type is used
    BOOST_CHECK( PeakSkewDetect::is_eligible( &prefs, CRT::High ) );
    BOOST_CHECK( !PeakSkewDetect::is_eligible( &prefs, CRT::Low ) );
  }

  // Set by the user or a DRF: never replaced, even when it says no skew.
  for( const PeakFitDetPrefs::LoadingSource source : { PeakFitDetPrefs::LoadingSource::UserInputInGui,
                                                        PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse } )
  {
    prefs.m_source = source;
    BOOST_CHECK( !PeakSkewDetect::is_eligible( &prefs, CRT::High ) );
  }

  // A skew detected from the spectrum is detected again (from other samples); one from anywhere else
  //  (the file's own, a DRF, the user) is not.
  prefs.m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
  prefs.m_peak_skew_type = PeakDef::SkewType::GaussExp;
  BOOST_CHECK( PeakSkewDetect::is_eligible( &prefs, CRT::High ) );
  BOOST_CHECK( PeakSkewDetect::is_redetection( &prefs ) );
  for( const PeakFitDetPrefs::LoadingSource source : { PeakFitDetPrefs::LoadingSource::Default,
         PeakFitDetPrefs::LoadingSource::DefaultForDetectorType, PeakFitDetPrefs::LoadingSource::UserInputInGui,
         PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse } )
  {
    prefs.m_source = source;
    BOOST_CHECK( !PeakSkewDetect::is_eligible( &prefs, CRT::High ) );
    BOOST_CHECK( !PeakSkewDetect::is_redetection( &prefs ) );
  }
  prefs.m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
  prefs.m_peak_skew_type = PeakDef::SkewType::NoSkew;
  BOOST_CHECK( !PeakSkewDetect::is_redetection( &prefs ) );
  BOOST_CHECK( !PeakSkewDetect::is_redetection( nullptr ) );
}//eligibility


BOOST_AUTO_TEST_CASE( detected_skew_merged_into_prefs )
{
  using CRT = PeakFitUtils::CoarseResolutionType;

  PeakFitDetPrefs detected;
  detected.m_det_type = CRT::CZT;
  detected.m_peak_skew_type = PeakDef::SkewType::GaussExp;
  detected.m_lower_energy_skew[0] = 1.5;
  detected.m_upper_energy_skew[0] = 2.5;
  detected.m_roi_independent_skew = false;

  // The current prefs' other settings are kept, their skew replaced; a known detector type is kept
  PeakFitDetPrefs current;
  current.m_det_type = CRT::High;
  current.m_fwhm_method = PeakFitDetPrefs::FwhmMethod::DetPlusRefine;
  current.m_roi_independent_skew = true;
  current.m_lower_energy_skew[2] = 7.0;   // a stale value of another shape
  current.m_source = PeakFitDetPrefs::LoadingSource::DefaultForDetectorType;

  const std::shared_ptr<PeakFitDetPrefs> merged = PeakSkewDetect::with_detected_skew( &current, detected );
  BOOST_REQUIRE( merged );
  BOOST_CHECK( merged->m_det_type == CRT::High );
  BOOST_CHECK( merged->m_fwhm_method == PeakFitDetPrefs::FwhmMethod::DetPlusRefine );
  BOOST_CHECK( merged->m_peak_skew_type == PeakDef::SkewType::GaussExp );
  BOOST_CHECK( merged->m_lower_energy_skew[0].has_value() && (*merged->m_lower_energy_skew[0] == 1.5) );
  BOOST_CHECK( merged->m_upper_energy_skew[0].has_value() && (*merged->m_upper_energy_skew[0] == 2.5) );
  BOOST_CHECK( !merged->m_lower_energy_skew[2].has_value() );
  BOOST_CHECK( !merged->m_roi_independent_skew );
  BOOST_CHECK( merged->m_source == PeakFitDetPrefs::LoadingSource::FromSpectralData );

  // An unknown detector type takes the detected one; no current prefs means the defaults
  current.m_det_type = CRT::Unknown;
  BOOST_CHECK( PeakSkewDetect::with_detected_skew( &current, detected )->m_det_type == CRT::CZT );
  const std::shared_ptr<PeakFitDetPrefs> from_defaults = PeakSkewDetect::with_detected_skew( nullptr, detected );
  BOOST_CHECK( from_defaults->m_det_type == CRT::CZT );
  BOOST_CHECK( from_defaults->m_peak_skew_type == PeakDef::SkewType::GaussExp );

  // Once merged, the prefs are a re-detection: detected again when other samples are displayed
  BOOST_CHECK( PeakSkewDetect::is_redetection( merged.get() ) );
  BOOST_CHECK( PeakSkewDetect::is_eligible( merged.get(), CRT::Unknown ) );
}//detected_skew_merged_into_prefs


BOOST_AUTO_TEST_CASE( screen_metrics )
{
  // On noise-free spectra the screen's half-width ratios are a Gaussian's (1) without skew, and
  //  wider only on the side of the tail with it.
  set_data_dir();
  const vector<SynthPeak> lines = line_list( 1.0 );

  {
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, nullptr, -1 );
    PeakSkewDetect::SkewDetectOptions options;
    options.always_run_full_evidence = false;
    const PeakSkewDetect::SkewDetectResult result = detect( data, hint_peaks( lines, data ), "gauss, noise-free", options );
    BOOST_CHECK( !result.prefs );
    BOOST_CHECK( result.rois.size() >= 10 );
    for( const PeakSkewDetect::RoiScreen &roi : result.rois )
    {
      // (Interpolating the crossings between channels a few to a FWHM is good to a few percent.)
      BOOST_CHECK_MESSAGE( fabs( roi.low_hwtm_ratio - 1.0 ) < 0.04 && fabs( roi.high_hwtm_ratio - 1.0 ) < 0.04,
                           "Gaussian at " << roi.energy << " keV: tenth-max half-width ratios "
                           << roi.low_hwtm_ratio << " (low), " << roi.high_hwtm_ratio << " (high)" );
      BOOST_CHECK_MESSAGE( fabs( roi.low_hw50_ratio - 1.0 ) < 0.04 && fabs( roi.high_hw50_ratio - 1.0 ) < 0.04,
                           "Gaussian at " << roi.energy << " keV: 1/50-max half-width ratios "
                           << roi.low_hw50_ratio << " (low), " << roi.high_hw50_ratio << " (high)" );
      BOOST_CHECK_MESSAGE( (fabs( roi.low_side_z ) < 1.0) && (fabs( roi.high_side_z ) < 1.0)
                           && (fabs( roi.low_far_z ) < 1.0) && (fabs( roi.high_far_z ) < 1.0),
                           "Gaussian at " << roi.energy << " keV: side z " << roi.low_side_z << ", "
                           << roi.high_side_z << ", far " << roi.low_far_z << ", " << roi.high_far_z );
      BOOST_CHECK( !roi.low_tail && !roi.high_tail );
    }
  }

  {
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, sm_gauss_exp, -1 );
    const PeakSkewDetect::SkewDetectResult result = detect( data, hint_peaks( lines, data ), "GaussExp, noise-free" );
    BOOST_CHECK( result.screen_low_tail );
    for( const PeakSkewDetect::RoiScreen &roi : result.rois )
    {
      BOOST_CHECK_MESSAGE( roi.low_tail, "GaussExp at " << roi.energy << " keV: no low tail seen (side z "
                           << roi.low_side_z << ", far z " << roi.low_far_z << ", tenth-max ratio "
                           << roi.low_hwtm_ratio << ", 1/50-max ratio " << roi.low_hw50_ratio << ")" );
      BOOST_CHECK_MESSAGE( fabs( roi.high_hwtm_ratio - 1.0 ) < 0.05,
                           "GaussExp at " << roi.energy << " keV: high tenth-max ratio " << roi.high_hwtm_ratio );
    }
  }
}//screen_metrics


BOOST_AUTO_TEST_CASE( gaussian_peaks_give_no_skew )
{
  // Also without the quick screen: the per-ROI evidence must reject every shape on its own.
  set_data_dir();
  for( const double scale : { 0.1, 0.3, 1.0, 3.0 } )
  {
    const vector<SynthPeak> lines = line_list( scale );
    for( int seed = 1; seed <= 3; ++seed )
    {
      const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, nullptr, seed );
      const string label = "gauss, scale " + std::to_string(scale) + ", seed " + std::to_string(seed);
      const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
      const PeakSkewDetect::SkewDetectResult result = detect( data, hints, label );
      BOOST_CHECK_MESSAGE( !result.prefs && (result.skew_type == PeakDef::SkewType::NoSkew),
                           "Gaussian peaks (scale " << scale << ", seed " << seed << "): " << result.summary );

      string passed;
      const PeakSkewDetect::SkewDetectResult full = detect( data, hints, label + ", full", full_evidence_options() );
      BOOST_CHECK_MESSAGE( !any_shape_passed( full, passed ), "Gaussian peaks (scale " << scale << ", seed "
                           << seed << "), without the screen, passed: " << passed );
    }
  }
}//gaussian_peaks_give_no_skew


BOOST_AUTO_TEST_CASE( big_peaks_with_neighbours_give_no_skew )
{
  // The two largest peaks have a weak, unresolved line on their low side - which, fit as one peak
  //  without skew, looks like a tail.  The decision must not rest on them.
  set_data_dir();
  for( const size_t num_with_neighbours : { size_t(1), size_t(2) } )
  {
    for( const double offset : { 0.6, 1.0, 1.4 } )
    {
      for( const double fraction : { 0.05, 0.2 } )
      {
        vector<SynthPeak> lines = line_list( 1.0 );
        const size_t big[2] = { 5, 11 };  // 662 and 1332 keV
        for( size_t i = 0; i < 2; ++i )
          lines[big[i]].area *= 5.0;
        for( size_t i = 0; i < num_with_neighbours; ++i )
        {
          const SynthPeak &main = lines[big[i]];
          lines.push_back( SynthPeak{ main.energy - offset*fwhm_at( main.energy ), fraction*main.area, false } );
        }

        const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, nullptr, 7 );
        const string label = std::to_string(num_with_neighbours) + " neighbours, " + std::to_string(offset)
                             + " FWHM, " + std::to_string(fraction);
        const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
        const PeakSkewDetect::SkewDetectResult result = detect( data, hints, label );
        BOOST_CHECK_MESSAGE( !result.prefs, label << ": " << result.summary );

        string passed;
        const PeakSkewDetect::SkewDetectResult full = detect( data, hints, label + ", full", full_evidence_options() );
        BOOST_CHECK_MESSAGE( !any_shape_passed( full, passed ), label << ", without the screen, passed: " << passed );
      }
    }
  }
}//big_peaks_with_neighbours_give_no_skew


BOOST_AUTO_TEST_CASE( tailed_peaks_are_detected )
{
  set_data_dir();
  struct Truth{ string label; SkewSetter setter; PeakDef::SkewType type; };
  const vector<Truth> truths{ { "GaussExp", sm_gauss_exp, PeakDef::SkewType::GaussExp },
                              { "GADRAS", sm_gadras, PeakDef::SkewType::GadrasGeneric },
                              { "ExpGaussExp", sm_exp_gauss_exp, PeakDef::SkewType::ExpGaussExp } };

  for( const Truth &truth : truths )
  {
    const vector<SynthPeak> lines = line_list( 1.0 );
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, truth.setter, 3 );
    const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
    const PeakSkewDetect::SkewDetectResult result = detect( data, hints, truth.label );

    BOOST_REQUIRE_MESSAGE( result.prefs, truth.label << " tail not detected: " << result.summary );
    BOOST_CHECK( result.prefs->m_source == PeakFitDetPrefs::LoadingSource::FromSpectralData );
    BOOST_CHECK( result.prefs->m_peak_skew_type == result.skew_type );
    BOOST_CHECK( !result.prefs->m_roi_independent_skew );
    BOOST_CHECK( PeakSkewDetect::has_low_tail( result.skew_type ) );

    // Refitting with the detected skew moves the areas toward the truth
    const vector<shared_ptr<const PeakDef>> refit = PeakSkewDetect::refit_with_skew( data, hints, *result.prefs, sm_hpge );
    BOOST_REQUIRE( refit.size() == hints.size() );
    double noskew_bias = 0.0, skew_bias = 0.0;
    for( size_t i = 0; i < lines.size(); ++i )
    {
      noskew_bias += fabs( hints[i]->peakArea()/lines[i].area - 1.0 );
      skew_bias += fabs( refit[i]->peakArea()/lines[i].area - 1.0 );
      BOOST_CHECK( refit[i]->skewType() == result.skew_type );
    }
    BOOST_CHECK_MESSAGE( skew_bias < 0.6*noskew_bias, truth.label << ": mean |area bias| " << skew_bias/lines.size()
                         << " with the skew, vs " << noskew_bias/lines.size() << " without" );

    // The detected values give about the true low tail, over the energies of the ROIs - when the true
    //  shape is the one detected (the fraction of the area in the tail is not the same for different
    //  shapes that fit the same data), so with only the true shape tried if it is not one the defaults try.
    PeakSkewDetect::SkewDetectResult own = result;
    if( result.skew_type != truth.type )
    {
      PeakSkewDetect::SkewDetectOptions options;
      options.candidates = { truth.type };
      own = detect( data, hints, truth.label + ", only its own shape tried", options );
      BOOST_REQUIRE_MESSAGE( own.prefs, truth.label << " tail not detected by its own shape: " << own.summary );
    }

    for( const double energy : { 352.0, 662.0, 1332.0, 2000.0 } )
    {
      const shared_ptr<PeakDef> truth_peak = make_peak( SynthPeak{ energy, 1000.0, true }, truth.setter );
      const double true_tail = low_tail_fraction( *truth_peak );
      const double found_tail = low_tail_fraction( peak_with_prefs( energy, *own.prefs, data ) );
      BOOST_CHECK_MESSAGE( fabs( found_tail - true_tail ) < std::max( 0.3*true_tail, 0.005 ),
                           truth.label << " at " << energy << " keV: tail fraction " << found_tail
                           << " (" << PeakDef::to_string( own.skew_type ) << ") vs truth " << true_tail );
    }
  }//for( loop over truths )
}//tailed_peaks_are_detected


BOOST_AUTO_TEST_CASE( weak_spectrum_gives_no_decision )
{
  // Too few counts to see a tail: no decision, whatever the truth.
  set_data_dir();
  const vector<SynthPeak> lines = line_list( 0.002 );
  const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, sm_gauss_exp, 5 );
  vector<shared_ptr<const PeakDef>> hints;
  for( const shared_ptr<const PeakDef> &p : hint_peaks( lines, data ) )
    hints.push_back( p );
  const PeakSkewDetect::SkewDetectResult result = detect( data, hints, "weak GaussExp" );
  BOOST_CHECK( !result.prefs );
}//weak_spectrum_gives_no_decision


BOOST_AUTO_TEST_CASE( with_the_automated_search )
{
  // The load-time flow: the hint peaks of the automated search, without skew.
  set_data_dir();
  const vector<SynthPeak> lines = line_list( 1.0 );

  for( const bool tailed : { false, true } )
  {
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, tailed ? sm_gauss_exp : nullptr, 11 );
    const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = sm_hpge;
    const vector<shared_ptr<const PeakDef>> found
                    = ExperimentalAutomatedPeakSearch::search_for_peaks( data, nullptr, nullptr, true, prefs );
    BOOST_REQUIRE( found.size() >= lines.size() );

    const PeakSkewDetect::SkewDetectResult result = detect( data, found, tailed ? "search, GaussExp" : "search, gauss" );
    BOOST_CHECK_MESSAGE( static_cast<bool>( result.prefs ) == tailed, (tailed ? "GaussExp" : "Gaussian")
                         << " peaks with the automated search: " << result.summary );
  }
}//with_the_automated_search


BOOST_AUTO_TEST_CASE( narrow_energy_span_does_not_extrapolate )
{
  // Tailed lines only from 276 to 384 keV (a Ba-133 source): a skew linear in energy, fit over that
  //  span, may not run off to an outsized tail at the spectrum's ends.
  set_data_dir();
  vector<SynthPeak> lines;
  for( const double energy : { 276.4, 302.9, 356.0, 383.8 } )
    lines.push_back( SynthPeak{ energy, 300000.0, true } );

  const PeakSkewDetect::SkewDetectOptions options;
  for( const int seed : { 3, 4 } )
  {
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, sm_gauss_exp, seed );
    const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
    const PeakSkewDetect::SkewDetectResult result = detect( data, hints, "Ba-133 lines, seed " + std::to_string(seed) );
    BOOST_REQUIRE_MESSAGE( result.prefs, "tail over a narrow span not detected: " << result.summary );

    double max_in_range = 0.0;
    for( const SynthPeak &line : lines )
      max_in_range = std::max( max_in_range, low_tail_fraction( peak_with_prefs( line.energy, *result.prefs, data ) ) );

    for( const double energy : { 40.0, 2990.0 } )
    {
      const double tail = low_tail_fraction( peak_with_prefs( energy, *result.prefs, data ) );
      // (The limit is set with the fit's values at the lines; the limited ends move them a little.)
      BOOST_CHECK_MESSAGE( tail <= (options.max_end_tail_factor*max_in_range + options.end_tail_allowance + 0.01),
                           "tail fraction " << tail << " at " << energy << " keV, vs at most " << max_in_range
                           << " at the lines (" << result.summary << ")" );
    }
  }//for( loop over seeds )
}//narrow_energy_span_does_not_extrapolate


BOOST_AUTO_TEST_CASE( shape_from_strong_peaks_must_not_harm_others )
{
  // Strong, tailed, lines below 700 keV and two moderately strong Gaussian lines at 1461 and 2614 keV:
  //  a shape fit mostly to the strong lines must not be adopted if held it fits the Gaussian lines
  //  clearly worse than no skew does.
  set_data_dir();
  const SkewSetter low_energy_tail = []( PeakDef &p ){
    if( p.mean() < 700.0 )
    {
      p.setSkewType( PeakDef::SkewType::GaussExp );
      p.set_coefficient( 0.9, PeakDef::SkewPar0 );
    }
  };

  vector<SynthPeak> lines;
  for( const double energy : { 186.2, 238.6, 295.2, 351.9, 463.0, 583.2, 609.3, 661.7 } )
    lines.push_back( SynthPeak{ energy, 200000.0, true } );
  for( const double energy : { 1460.8, 2614.5 } )
    lines.push_back( SynthPeak{ energy, 40000.0, true } );

  const PeakSkewDetect::SkewDetectOptions options;
  const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, low_energy_tail, 5 );
  const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
  const PeakSkewDetect::SkewDetectResult result = detect( data, hints, "tails below 700 keV only" );

  for( const PeakSkewDetect::ShapeResult &shape : result.shapes )
  {
    if( shape.passed )
      BOOST_CHECK_MESSAGE( shape.worst_harm <= options.max_roi_harm, PeakDef::to_string( shape.type )
                           << " passed, harming a ROI by " << shape.worst_harm );
  }

  if( !result.prefs )
    return;

  // Whatever was adopted keeps the Gaussian lines' areas (within 3 sigma of the counting statistics)
  const vector<shared_ptr<const PeakDef>> refit = PeakSkewDetect::refit_with_skew( data, hints, *result.prefs, sm_hpge );
  BOOST_REQUIRE( refit.size() == hints.size() );
  for( size_t i = 0; i < lines.size(); ++i )
  {
    if( lines[i].energy < 1000.0 )
      continue;
    const double area = refit[i]->peakArea();
    BOOST_CHECK_MESSAGE( fabs( area - lines[i].area ) < 3.0*std::sqrt( lines[i].area ) + 0.01*lines[i].area,
                         "area at " << lines[i].energy << " keV is " << area << " with "
                         << PeakDef::to_string( result.skew_type ) << ", truth " << lines[i].area );
  }
}//shape_from_strong_peaks_must_not_harm_others


namespace
{
/** Whether the detected shape is constant in energy: every energy-dependent coefficient has the same
 value at both ends (the others have only the lower-energy value). */
bool skew_is_constant( const PeakFitDetPrefs &prefs )
{
  for( size_t i = 0; i < 6; ++i )
  {
    const std::optional<double> &lower = prefs.m_lower_energy_skew[i], &upper = prefs.m_upper_energy_skew[i];
    const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
    if( !PeakDef::is_energy_dependent( prefs.m_peak_skew_type, coef ) )
      continue;
    if( !lower.has_value() || !upper.has_value()
        || (fabs( *lower - *upper ) > 1.0E-9*std::max( 1.0, fabs( *lower ) )) )
      return false;
  }
  return true;
}//skew_is_constant(...)
}//namespace


/** The hint peaks the app would have: its automated (multi-threaded) search, without skew. */
vector<shared_ptr<const PeakDef>> search_hints( const shared_ptr<const SpecUtils::Measurement> &data,
                                                const PeakFitUtils::CoarseResolutionType det_type = sm_hpge )
{
  const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
  prefs->m_det_type = det_type;
  return ExperimentalAutomatedPeakSearch::search_for_peaks( data, nullptr, nullptr, false, prefs );
}


BOOST_AUTO_TEST_CASE( few_strong_peaks_are_detected )
{
  // A Cs-137 or Co-60 like source - one or two strong lines with a tail - is decided by the few-ROI
  //  rules, the shape is used constant in energy, and refit areas move toward the truth.  The hint
  //  peaks come from the automated search, as at load time, and the tails are about the size real HPGe
  //  spectra show.
  set_data_dir();
  struct Source{ string label; vector<SynthPeak> lines; };
  const vector<Source> sources{
    { "Cs137-like", { SynthPeak{ 661.7, 300000.0, true } } },
    { "Co60-like", { SynthPeak{ 1173.2, 200000.0, true }, SynthPeak{ 1332.5, 180000.0, true } } } };
  struct Truth{ string label; SkewSetter setter; };
  const vector<Truth> truths{ { "GADRAS", sm_gadras_moderate }, { "long GaussExp", sm_long_gauss_exp } };

  for( const Source &source : sources )
  {
    for( const Truth &truth : truths )
    {
      for( const int seed : { 1, 2, 3 } )
      {
        const string label = source.label + ", " + truth.label + ", seed " + std::to_string(seed);
        const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( source.lines, truth.setter, seed );
        const vector<shared_ptr<const PeakDef>> hints = search_hints( data );
        const PeakSkewDetect::SkewDetectResult result = detect( data, hints, label );

        BOOST_CHECK( result.few_rois );
        BOOST_REQUIRE_MESSAGE( result.prefs, label << ": tail not detected: " << result.summary );
        BOOST_CHECK( PeakSkewDetect::has_low_tail( result.skew_type ) );
        BOOST_CHECK_MESSAGE( skew_is_constant( *result.prefs ), label << ": skew not constant in energy" );

        const vector<shared_ptr<const PeakDef>> refit = PeakSkewDetect::refit_with_skew( data, hints, *result.prefs, sm_hpge );
        BOOST_REQUIRE( refit.size() == hints.size() );
        for( const SynthPeak &line : source.lines )
        {
          size_t index = hints.size();
          for( size_t i = 0; i < hints.size(); ++i )
          {
            if( (fabs( hints[i]->mean() - line.energy ) < fwhm_at( line.energy ))
                && ((index == hints.size()) || (hints[i]->peakArea() > hints[index]->peakArea())) )
              index = i;
          }
          BOOST_REQUIRE_MESSAGE( index < hints.size(), label << ": no hint peak at " << line.energy << " keV" );

          const double noskew_bias = fabs( hints[index]->peakArea()/line.area - 1.0 );
          const double skew_bias = fabs( refit[index]->peakArea()/line.area - 1.0 );
          // A tail of a few percent moves the area by less than its counting uncertainty: then only check
          //  the skew does no harm.
          BOOST_CHECK_MESSAGE( skew_bias < std::max( 0.6*noskew_bias, 0.01 ), label << " at " << line.energy
                               << " keV: area bias " << skew_bias << " with the skew, vs " << noskew_bias << " without" );
        }
      }//for( loop over seeds )
    }//for( loop over truths )
  }//for( loop over sources )
}//few_strong_peaks_are_detected


BOOST_AUTO_TEST_CASE( few_gaussian_peaks_give_no_skew )
{
  // One or two strong Gaussian lines, from moderate to very high statistics: no skew - also when the
  //  line has a weak, unresolved neighbour on its low side, which fit as one peak looks like a tail.
  set_data_dir();
  for( const double area : { 30000.0, 300000.0, 3000000.0 } )
  {
    for( const int seed : { 1, 2, 3 } )
    {
      const vector<vector<SynthPeak>> sources{
        { SynthPeak{ 661.7, area, true } },
        { SynthPeak{ 1173.2, area, true }, SynthPeak{ 1332.5, 0.9*area, true } } };
      for( const vector<SynthPeak> &lines : sources )
      {
        const string label = std::to_string( lines.size() ) + " Gaussian line(s), area " + std::to_string( area )
                             + ", seed " + std::to_string( seed );
        const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, nullptr, seed );
        const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
        const PeakSkewDetect::SkewDetectResult result = detect( data, hints, label );
        BOOST_CHECK_MESSAGE( !result.prefs, label << ": " << result.summary );

        string passed;
        const PeakSkewDetect::SkewDetectResult full = detect( data, hints, label + ", full", full_evidence_options() );
        BOOST_CHECK_MESSAGE( !any_shape_passed( full, passed ), label << ", without the screen, passed: " << passed );
      }
    }//for( loop over seeds )
  }//for( loop over areas )

  for( const double offset : { 0.6, 1.0, 1.4 } )
  {
    for( const double fraction : { 0.03, 0.1 } )
    {
      const vector<SynthPeak> lines{ SynthPeak{ 661.7, 300000.0, true },
                         SynthPeak{ 661.7 - offset*fwhm_at( 661.7 ), fraction*300000.0, false } };
      const string label = "Gaussian line with a neighbour " + std::to_string( offset ) + " FWHM below, "
                           + std::to_string( fraction );
      const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( lines, nullptr, 7 );
      const vector<shared_ptr<const PeakDef>> hints = hint_peaks( lines, data );
      const PeakSkewDetect::SkewDetectResult result = detect( data, hints, label );
      BOOST_CHECK_MESSAGE( !result.prefs, label << ": " << result.summary );
    }
  }
}//few_gaussian_peaks_give_no_skew


BOOST_AUTO_TEST_CASE( czt_tail_with_extents )
{
  // A CZT Cs-137 like spectrum (~1.9 % FWHM at 662 keV) whose peak has a large GADRAS (CZT/CdTe) tail
  //  that falls off slower than the default extent of 0 gives (low extent 3).  With one line the
  //  few-ROI rules decide, and a tail this long sometimes runs past the search's ROI (then nothing is
  //  adopted - the safe outcome), so most, not all, replicas must detect it.  Where detected, the refit
  //  moves the area toward the truth; with only the GADRAS CZT shape tried, fitting the extents
  //  (gadras_fit_extents = 2, the default) recovers a positive low extent and fits the area at least
  //  as well as holding them at 0.
  set_data_dir();
  using CRT = PeakFitUtils::CoarseResolutionType;
  struct ScaleGuard{ ScaleGuard(){ sm_fwhm_scale = 8.0; } ~ScaleGuard(){ sm_fwhm_scale = 1.0; } } guard;

  const SkewSetter czt_tail = []( PeakDef &p ){
    p.setSkewType( PeakDef::SkewType::GadrasCZT );
    const double values[6] = { 20.0, 8.0, 0.0, 0.0, 3.0, 0.0 };
    for( size_t i = 0; i < 6; ++i )
      p.set_coefficient( values[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
  };

  const SynthPeak line{ 661.7, 200000.0, true };
  const int num_seeds = 6;
  int num_detected = 0;
  for( int seed = 1; seed <= num_seeds; ++seed )
  {
    const string label = "CZT Cs137-like, seed " + std::to_string( seed );
    const shared_ptr<const SpecUtils::Measurement> data = make_spectrum( { line }, czt_tail, seed );
    const vector<shared_ptr<const PeakDef>> hints = search_hints( data, CRT::CZT );

    size_t index = hints.size();
    for( size_t i = 0; i < hints.size(); ++i )
    {
      if( (fabs( hints[i]->mean() - line.energy ) < 2.0*fwhm_at( line.energy ))
          && ((index == hints.size()) || (hints[i]->peakArea() > hints[index]->peakArea())) )
        index = i;
    }
    BOOST_REQUIRE_MESSAGE( index < hints.size(), label << ": no hint peak near 662 keV" );
    const double noskew_bias = fabs( hints[index]->peakArea()/line.area - 1.0 );

    const auto area_bias = [&]( const PeakFitDetPrefs &prefs ) -> double {
      const vector<shared_ptr<const PeakDef>> refit = PeakSkewDetect::refit_with_skew( data, hints, prefs, CRT::CZT );
      BOOST_REQUIRE( refit.size() == hints.size() );
      return fabs( refit[index]->peakArea()/line.area - 1.0 );
    };

    const PeakSkewDetect::SkewDetectResult result = PeakSkewDetect::detect_skew( data, hints, CRT::CZT, nullptr, {} );
    cout << label << ": " << result.summary << endl;
    if( !result.prefs )
      continue;
    num_detected += 1;
    BOOST_CHECK( PeakSkewDetect::has_low_tail( result.skew_type ) );
    const double detected_bias = area_bias( *result.prefs );
    BOOST_CHECK_MESSAGE( detected_bias < 0.5*noskew_bias, label << ": area bias " << detected_bias
                         << " with the detected skew, vs " << noskew_bias << " without" );

    // Only the GADRAS CZT shape: fitting the extents must recover the low one; holding them at 0 may
    //  not pass at all (the held shape can leave the tail to a neighbouring peak), and if it does, it
    //  must not fit the area better.
    PeakSkewDetect::SkewDetectOptions options;
    options.candidates = { PeakDef::SkewType::GadrasCZT };
    const PeakSkewDetect::SkewDetectResult fitted = PeakSkewDetect::detect_skew( data, hints, CRT::CZT, nullptr, options );
    BOOST_REQUIRE_MESSAGE( fitted.prefs, label << ", extents fit: not detected: " << fitted.summary );
    const double low_extent = fitted.prefs->m_lower_energy_skew[4].value_or( 0.0 );
    BOOST_CHECK_MESSAGE( (low_extent > 1.0) && (low_extent < 6.0), label << ": low extent " << low_extent << " vs truth 3" );
    const double fitted_bias = area_bias( *fitted.prefs );
    BOOST_CHECK_MESSAGE( fitted_bias < 0.5*noskew_bias, label << ": area bias " << fitted_bias
                         << " fitting the extents, vs " << noskew_bias << " without skew" );

    options.gadras_fit_extents = 0;
    const PeakSkewDetect::SkewDetectResult held = PeakSkewDetect::detect_skew( data, hints, CRT::CZT, nullptr, options );
    cout << label << ", extents held: " << held.summary << endl;
    if( held.prefs )
    {
      BOOST_CHECK( held.prefs->m_lower_energy_skew[4].value_or( 0.0 ) == 0.0 );
      const double held_bias = area_bias( *held.prefs );
      BOOST_CHECK_MESSAGE( fitted_bias <= held_bias + 0.005, label << ": area bias " << fitted_bias
                           << " fitting the extents, vs " << held_bias << " holding them" );
    }
  }//for( loop over seeds )

  BOOST_CHECK_MESSAGE( 2*num_detected > num_seeds, "CZT tail detected in only " << num_detected
                       << " of " << num_seeds << " replicas" );
}//czt_tail_with_extents

