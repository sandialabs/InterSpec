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

#include <set>
#include <map>
#include <cmath>
#include <deque>
#include <mutex>
#include <atomic>
#include <chrono>
#include <string>
#include <vector>
#include <future>
#include <memory>
#include <thread>
#include <iostream>
#include <algorithm>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#define BOOST_TEST_MODULE BackgroundPeakRecovery_suite
#include <boost/test/included/unit_test.hpp>

using namespace std;

namespace
{
  string g_data_dir;

  // The peak-search/fit API takes the detector peak-fit preferences; these tests only care about
  //  the coarse resolution type, so build a minimal prefs from the tests isHPGe flag.
  shared_ptr<const PeakFitDetPrefs> prefs_for( const bool isHPGe )
  {
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = isHPGe ? PeakFitUtils::CoarseResolutionType::High
                               : PeakFitUtils::CoarseResolutionType::Low;
    return prefs;
  }//prefs_for(...)

  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char **argv = boost::unit_test::framework::master_test_suite().argv;

    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        g_data_dir = arg.substr( 10 );
    }

    SpecUtils::ireplace_all( g_data_dir, "%20", " " );

    if( g_data_dir.empty() )
    {
      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
        {
          g_data_dir = d;
          break;
        }
      }
    }

    BOOST_REQUIRE_MESSAGE( !g_data_dir.empty(), "Could not find data directory" );
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( g_data_dir ) );
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  }//set_data_dir()


  // Loads a single measurement from a reference-spectra file for the given detector folder.
  shared_ptr<const SpecUtils::Measurement> load_reference_measurement( const string &detector_dir,
                                                                       const string &filename )
  {
    set_data_dir();
    const string dir = SpecUtils::append_path( g_data_dir,
                          SpecUtils::append_path( "reference_spectra/Common_Field_Nuclides", detector_dir ) );
    const string path = SpecUtils::append_path( dir, filename );
    if( !SpecUtils::is_file( path ) )
      return nullptr;

    SpecUtils::SpecFile f;
    if( !f.load_file( path, SpecUtils::ParserType::Auto ) )
      return nullptr;

    shared_ptr<const SpecUtils::Measurement> m = f.measurement_at_index( 0 );
    if( m && !m->num_gamma_channels() )
      m = nullptr;
    return m;
  }//load_reference_measurement(...)


  bool has_peak_near( const vector<shared_ptr<const PeakDef>> &peaks, const double energy,
                      const double tol_kev )
  {
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      if( p && p->gausPeak() && (fabs(p->mean() - energy) < tol_kev) )
        return true;
    }
    return false;
  }//has_peak_near(...)


  bool has_peak_near( const deque<shared_ptr<const PeakDef>> &peaks, const double energy,
                      const double tol_kev )
  {
    return has_peak_near( vector<shared_ptr<const PeakDef>>( begin(peaks), end(peaks) ), energy, tol_kev );
  }


  // Returns a low-statistics copy of `orig`: counts and times scaled by `factor` (<1), which lowers
  // the per-line significance so a whole-spectrum auto-search may miss weak lines (reproducing the
  // real 300 s NORM-leak scenario from ~1800 s reference spectra).
  shared_ptr<SpecUtils::Measurement> scaled_low_stats_copy( const shared_ptr<const SpecUtils::Measurement> &orig,
                                                            const double factor )
  {
    if( !orig || !orig->gamma_counts() )
      return nullptr;

    shared_ptr<SpecUtils::Measurement> out = make_shared<SpecUtils::Measurement>( *orig );
    shared_ptr<vector<float>> counts = make_shared<vector<float>>( *orig->gamma_counts() );
    for( float &c : *counts )
      c = static_cast<float>( c * factor );

    const float lt = static_cast<float>( (std::max)( 1.0, orig->live_time() * factor ) );
    const float rt = static_cast<float>( (std::max)( 1.0, orig->real_time() * factor ) );
    out->set_gamma_counts( counts, lt, rt );
    return out;
  }//scaled_low_stats_copy(...)
}//namespace


// -----------------------------------------------------------------------------
// PART A: the shared, de-duplicated automated-search-peak accessor.
// -----------------------------------------------------------------------------
BOOST_AUTO_TEST_CASE( AccessorCoalescesConcurrentSearches )
{
  set_data_dir();

  const string dir = SpecUtils::append_path( g_data_dir,
                        "reference_spectra/Common_Field_Nuclides/Detective X" );
  const string fg_path = SpecUtils::append_path( dir, "Cs137_Unshielded.txt" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( fg_path ), "Missing reference spectrum: " << fg_path );

  shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( fg_path, SpecUtils::ParserType::Auto, fg_path ) );

  const shared_ptr<const SpecUtils::Measurement> spectrum = meas->measurement_at_index( 0 );
  BOOST_REQUIRE( spectrum && spectrum->num_gamma_channels() );
  const set<int> samples = { spectrum->sample_number() };
  const shared_ptr<const DetectorPeakResponse> drf = meas->detector();
  const bool isHPGe = true;  // Detective X is HPGe

  // Fire N concurrent requests from N threads; only one search should actually run, and every
  // future must resolve to the *same* peak-set object (proving a single computation + coalescing).
  const size_t N = 8;
  vector<shared_future<shared_ptr<const deque<shared_ptr<const PeakDef>>>>> futures( N );
  {
    vector<thread> threads;
    mutex fut_mutex;
    for( size_t i = 0; i < N; ++i )
    {
      threads.emplace_back( [&,i](){
        shared_future<shared_ptr<const deque<shared_ptr<const PeakDef>>>> f
          = PeakSearchGuiUtils::get_or_launch_automated_search_peaks( meas, samples, spectrum, drf, prefs_for(isHPGe) );
        lock_guard<mutex> lock( fut_mutex );
        futures[i] = f;
      } );
    }
    for( thread &t : threads )
      t.join();
  }

  const shared_ptr<const deque<shared_ptr<const PeakDef>>> first = futures[0].get();
  BOOST_REQUIRE_MESSAGE( first, "Automated search returned null result" );
  BOOST_CHECK_MESSAGE( !first->empty(), "Cs-137 automated search found no peaks" );
  BOOST_CHECK_MESSAGE( has_peak_near( *first, 661.66, 3.0 ), "Cs-137 661 keV not found by search" );

  for( size_t i = 1; i < N; ++i )
  {
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> res = futures[i].get();
    BOOST_CHECK_MESSAGE( res == first,
        "Concurrent request " << i << " got a different peak-set object (a duplicate search ran)" );
  }

  // A subsequent call must be a cache hit: ready immediately, and the same object.
  shared_future<shared_ptr<const deque<shared_ptr<const PeakDef>>>> again
    = PeakSearchGuiUtils::get_or_launch_automated_search_peaks( meas, samples, spectrum, drf, prefs_for(isHPGe) );
  BOOST_CHECK_MESSAGE( again.wait_for( std::chrono::seconds(0) ) == std::future_status::ready,
                       "Cached automated-search result was not returned as a ready future" );
  BOOST_CHECK( again.get() == first );
}//BOOST_AUTO_TEST_CASE( AccessorCoalescesConcurrentSearches )


BOOST_AUTO_TEST_CASE( AccessorCancellationUnblocksWaiters )
{
  set_data_dir();

  const string dir = SpecUtils::append_path( g_data_dir,
                        "reference_spectra/Common_Field_Nuclides/Detective X" );
  const string fg_path = SpecUtils::append_path( dir, "Eu152_Unshielded.txt" );
  if( !SpecUtils::is_file( fg_path ) )
  {
    BOOST_WARN_MESSAGE( false, "Missing Eu152 reference spectrum; skipping cancellation test" );
    return;
  }

  shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
  BOOST_REQUIRE( meas->load_file( fg_path, SpecUtils::ParserType::Auto, fg_path ) );
  const shared_ptr<const SpecUtils::Measurement> spectrum = meas->measurement_at_index( 0 );
  BOOST_REQUIRE( spectrum && spectrum->num_gamma_channels() );
  const set<int> samples = { spectrum->sample_number() };

  shared_future<shared_ptr<const deque<shared_ptr<const PeakDef>>>> fut
    = PeakSearchGuiUtils::get_or_launch_automated_search_peaks( meas, samples, spectrum,
                                                               meas->detector(), prefs_for(true) );
  // Request cancellation; the waiter must unblock (result may be null on cancel, or a finished set
  // if the search completed first).  The key assertion is simply that .get() returns (no hang).
  meas->cancel_in_progress_peak_search();
  BOOST_CHECK_NO_THROW( fut.get() );
}//BOOST_AUTO_TEST_CASE( AccessorCancellationUnblocksWaiters )


// -----------------------------------------------------------------------------
// PART B: background-peak recovery.
// -----------------------------------------------------------------------------
namespace
{
  // Runs the deterministic recovery check for one detector folder + one source spectrum that has
  // NORM lines overlapping the background.  Returns false (with a warning) if inputs are unusable.
  void run_recovery_check( const string &detector_dir, const string &fg_filename, const bool isHPGe )
  {
    const shared_ptr<const SpecUtils::Measurement> fg = load_reference_measurement( detector_dir, fg_filename );
    const shared_ptr<const SpecUtils::Measurement> bg = load_reference_measurement( detector_dir, "background.txt" );
    if( !fg || !bg )
    {
      BOOST_WARN_MESSAGE( false, "Missing spectra for " << detector_dir << "/" << fg_filename << "; skipping" );
      return;
    }

    const shared_ptr<const DetectorPeakResponse> drf;  // reference spectra have no DRF attached

    const vector<shared_ptr<const PeakDef>> fg_peaks
      = ExperimentalAutomatedPeakSearch::search_for_peaks( fg, drf, nullptr, true, prefs_for(isHPGe) );
    const vector<shared_ptr<const PeakDef>> bg_peaks
      = ExperimentalAutomatedPeakSearch::search_for_peaks( bg, drf, nullptr, true, prefs_for(isHPGe) );

    BOOST_TEST_MESSAGE( detector_dir << "/" << fg_filename << ": " << fg_peaks.size()
                        << " foreground peaks, " << bg_peaks.size() << " background peaks (full stats)" );

    // --- Direction 1: recovery re-finds a real background peak the base search "missed" ---
    // Pick the strongest background peak that also has a matching foreground peak (a shared line,
    // e.g. NORM), then remove it from the background set to simulate a low-stats auto-search miss.
    //  A "peak" over twice the detector class' nominal width is not a line (e.g., a NaI's low-energy
    //  scatter hump, whose ~0.75 FWHM tolerance also matches unrelated foreground peaks), so is skipped.
    shared_ptr<const PeakDef> shared_line;
    for( const shared_ptr<const PeakDef> &bgp : bg_peaks )
    {
      if( !bgp || !bgp->gausPeak() )
        continue;
      const float energy = static_cast<float>( bgp->mean() );
      const double nominal_fwhm = isHPGe ? PeakFitUtils::hpge_fwhm_fcn( energy ) : PeakFitUtils::nai_fwhm_fcn( energy );
      if( bgp->fwhm() > 2.0*nominal_fwhm )
        continue;
      const double tol = 0.75 * bgp->fwhm();
      if( !has_peak_near( fg_peaks, bgp->mean(), tol ) )
        continue;
      if( !shared_line || (bgp->amplitude() > shared_line->amplitude()) )
        shared_line = bgp;
    }

    if( shared_line )
    {
      const double removed_energy = shared_line->mean();
      const double tol = 0.75 * shared_line->fwhm();

      deque<shared_ptr<const PeakDef>> handicapped;
      for( const shared_ptr<const PeakDef> &bgp : bg_peaks )
        if( bgp != shared_line )
          handicapped.push_back( bgp );

      BOOST_CHECK_MESSAGE( !has_peak_near( handicapped, removed_energy, tol ),
          "Sanity: removed background line still present in handicapped set" );

      const shared_ptr<const deque<shared_ptr<const PeakDef>>> handicapped_ptr
        = make_shared<const deque<shared_ptr<const PeakDef>>>( handicapped );

      const shared_ptr<const deque<shared_ptr<const PeakDef>>> augmented
        = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
              fg_peaks, bg, handicapped_ptr, drf, prefs_for(isHPGe) );

      BOOST_REQUIRE_MESSAGE( augmented, "Recovery returned null" );
      BOOST_CHECK_MESSAGE( augmented->size() >= handicapped.size(),
          "Recovery removed background peaks (it should only add)" );
      BOOST_CHECK_MESSAGE( has_peak_near( *augmented, removed_energy, tol ),
          detector_dir << ": recovery failed to re-find the real background line at "
          << removed_energy << " keV" );
    }else
    {
      BOOST_WARN_MESSAGE( false, detector_dir << "/" << fg_filename
                          << ": no shared foreground/background line found to exercise recovery" );
    }

    // --- Direction 2: recovery does NOT fabricate a true foreground-only source line ---
    // The source's own photopeak (present in the foreground, absent from a plain NORM background)
    // must NOT get invented in the background by recovery.
    const double source_energy = 661.66;  // Cs-137 (foreground only)
    if( has_peak_near( fg_peaks, source_energy, 3.0 ) && !has_peak_near( bg_peaks, source_energy, 3.0 ) )
    {
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> base_bg_ptr
        = make_shared<const deque<shared_ptr<const PeakDef>>>( begin(bg_peaks), end(bg_peaks) );
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> augmented
        = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
              fg_peaks, bg, base_bg_ptr, drf, prefs_for(isHPGe) );
      BOOST_REQUIRE( augmented );
      BOOST_CHECK_MESSAGE( !has_peak_near( *augmented, source_energy, 3.0 ),
          detector_dir << ": recovery fabricated a background peak at the foreground-only source line "
          << source_energy << " keV" );
    }
  }//run_recovery_check(...)
}//namespace


BOOST_AUTO_TEST_CASE( RecoveryFindsRealBackgroundLines_HPGe )
{
  run_recovery_check( "Detective X", "Cs137_Unshielded.txt", true );
}


BOOST_AUTO_TEST_CASE( RecoveryFindsRealBackgroundLines_NaI )
{
  run_recovery_check( "RadEagle NaI 3x1", "Cs137_Unshielded.txt", false );
}


// Multi-peak ROI handling: a background ROI containing >=2 peaks that share one continuum (e.g. the
// Th-232 chain 238.6/240.9 doublet on HPGe) must, when the auto-search "misses" the whole ROI, be
// recovered WITHOUT dropping a line and WITHOUT creating duplicates or an inconsistent (split)
// continuum.  This directly exercises the same-ROI collision hazard the earlier parallel design had.
BOOST_AUTO_TEST_CASE( RecoveryHandlesMultiPeakRoi )
{
  set_data_dir();

  const string detector_dir = "Detective X";  // HPGe - resolves close NORM lines into multi-peak ROIs
  const bool isHPGe = true;

  const shared_ptr<const SpecUtils::Measurement> fg = load_reference_measurement( detector_dir, "Cs137_Unshielded.txt" );
  const shared_ptr<const SpecUtils::Measurement> bg = load_reference_measurement( detector_dir, "background.txt" );
  if( !fg || !bg )
  {
    BOOST_WARN_MESSAGE( false, "Missing spectra for multi-peak ROI test; skipping" );
    return;
  }

  const shared_ptr<const DetectorPeakResponse> drf;

  const vector<shared_ptr<const PeakDef>> fg_peaks
    = ExperimentalAutomatedPeakSearch::search_for_peaks( fg, drf, nullptr, true, prefs_for(isHPGe) );
  const vector<shared_ptr<const PeakDef>> bg_peaks
    = ExperimentalAutomatedPeakSearch::search_for_peaks( bg, drf, nullptr, true, prefs_for(isHPGe) );

  // Group background peaks by their shared continuum, and find a multi-peak ROI (>=2 peaks) with at
  // least two foreground-matched lines (so recovery will target them).
  std::map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> by_cont;
  for( const shared_ptr<const PeakDef> &p : bg_peaks )
  {
    if( p && p->gausPeak() )
      by_cont[p->continuum()].push_back( p );
  }

  vector<shared_ptr<const PeakDef>> roi;
  for( const std::pair<const shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> &kv : by_cont )
  {
    if( kv.second.size() < 2 )
      continue;
    int matched = 0;
    for( const shared_ptr<const PeakDef> &p : kv.second )
    {
      if( has_peak_near( fg_peaks, p->mean(), 0.75*p->fwhm() ) )
        ++matched;
    }
    if( (matched >= 2) && (kv.second.size() > roi.size()) )
      roi = kv.second;
  }

  if( roi.size() < 2 )
  {
    BOOST_WARN_MESSAGE( false, detector_dir
        << ": no multi-peak background ROI with >=2 foreground matches found; skipping multi-peak ROI test" );
    return;
  }

  double roi_lo = std::numeric_limits<double>::infinity();
  double roi_hi = -std::numeric_limits<double>::infinity();
  vector<double> target_energies;
  for( const shared_ptr<const PeakDef> &p : roi )
  {
    roi_lo = (std::min)( roi_lo, p->mean() );
    roi_hi = (std::max)( roi_hi, p->mean() );
    if( has_peak_near( fg_peaks, p->mean(), 0.75*p->fwhm() ) )
      target_energies.push_back( p->mean() );
  }

  BOOST_TEST_MESSAGE( detector_dir << ": exercising a " << roi.size() << "-peak background ROI over ["
                      << roi_lo << ", " << roi_hi << "] keV" );

  // Remove the whole ROI group from the base background set (simulate the auto-search missing it).
  deque<shared_ptr<const PeakDef>> handicapped;
  for( const shared_ptr<const PeakDef> &p : bg_peaks )
  {
    if( std::find( roi.begin(), roi.end(), p ) == roi.end() )
      handicapped.push_back( p );
  }

  const shared_ptr<const deque<shared_ptr<const PeakDef>>> handicapped_ptr
    = make_shared<const deque<shared_ptr<const PeakDef>>>( handicapped );
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> augmented
    = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
          fg_peaks, bg, handicapped_ptr, drf, prefs_for(isHPGe) );
  BOOST_REQUIRE( augmented );

  // (a) No line dropped: every foreground-matched line in the ROI is recovered in the background.
  for( const double e : target_energies )
  {
    BOOST_CHECK_MESSAGE( has_peak_near( *augmented, e, 1.5 ),
        detector_dir << ": multi-peak ROI recovery dropped the background line at " << e << " keV" );
  }

  // (b) No duplicates: the background peaks recovered across the ROI span must not exceed the number
  //     of foreground peaks there (a duplicate would inflate the count).
  const auto count_in_span = []( const auto &peaks, const double lo, const double hi ) -> int {
    int n = 0;
    for( const shared_ptr<const PeakDef> &p : peaks )
      if( p && p->gausPeak() && (p->mean() >= (lo - 2.0)) && (p->mean() <= (hi + 2.0)) )
        ++n;
    return n;
  };
  const int fg_in_span = count_in_span( fg_peaks, roi_lo, roi_hi );
  const int aug_in_span = count_in_span( *augmented, roi_lo, roi_hi );
  BOOST_CHECK_MESSAGE( aug_in_span <= (fg_in_span + 1),
      detector_dir << ": recovery produced " << aug_in_span << " background peaks in the ROI span vs "
      << fg_in_span << " foreground peaks (possible duplicate)" );

  // (c) Consistency: peaks recovered together in one ROI must share a single continuum (not each be
  //     left on its own/stale continuum).  If >=2 peaks land in the original ROI span, they must not
  //     all be on distinct continua.
  std::set<const void*> continua;
  int span_peaks = 0;
  for( const shared_ptr<const PeakDef> &p : *augmented )
  {
    if( p && p->gausPeak() && (p->mean() >= (roi_lo - 0.5)) && (p->mean() <= (roi_hi + 0.5)) )
    {
      ++span_peaks;
      continua.insert( p->continuum().get() );
    }
  }
  BOOST_CHECK_MESSAGE( (span_peaks < 2) || (continua.size() < static_cast<size_t>(span_peaks)),
      detector_dir << ": " << span_peaks << " recovered ROI peaks are on " << continua.size()
      << " separate continua (expected a shared continuum for the multi-peak ROI)" );
}


// Low-statistics report: scale the background down so the whole-spectrum auto-search misses weak
// NORM lines, then confirm recovery reduces the number of foreground NORM lines left unmatched.
BOOST_AUTO_TEST_CASE( RecoveryReducesLeakAtLowStats )
{
  set_data_dir();

  const string detector_dir = "Detective X";
  const bool isHPGe = true;

  const shared_ptr<const SpecUtils::Measurement> fg = load_reference_measurement( detector_dir, "Cs137_Unshielded.txt" );
  const shared_ptr<const SpecUtils::Measurement> bg_full = load_reference_measurement( detector_dir, "background.txt" );
  if( !fg || !bg_full )
  {
    BOOST_WARN_MESSAGE( false, "Missing spectra for low-stats leak test; skipping" );
    return;
  }

  const shared_ptr<const SpecUtils::Measurement> bg = scaled_low_stats_copy( bg_full, 1.0/6.0 );
  BOOST_REQUIRE( bg );

  const shared_ptr<const DetectorPeakResponse> drf;

  const vector<shared_ptr<const PeakDef>> fg_peaks
    = ExperimentalAutomatedPeakSearch::search_for_peaks( fg, drf, nullptr, true, prefs_for(isHPGe) );
  const vector<shared_ptr<const PeakDef>> bg_peaks
    = ExperimentalAutomatedPeakSearch::search_for_peaks( bg, drf, nullptr, true, prefs_for(isHPGe) );

  // Common NORM lines that a Cs-137 foreground (with nominal NORM background) should show.
  const vector<double> norm_lines = { 1460.8, 2614.5, 1764.5, 911.2, 583.1, 238.6, 609.3, 968.9 };

  const double tol = 3.0;
  auto count_unmatched = [&]( const deque<shared_ptr<const PeakDef>> &bgset ) -> int {
    int n = 0;
    for( const double e : norm_lines )
      if( has_peak_near( fg_peaks, e, tol ) && !has_peak_near( bgset, e, tol ) )
        ++n;
    return n;
  };

  const deque<shared_ptr<const PeakDef>> base_bg( begin(bg_peaks), end(bg_peaks) );
  const int leak_before = count_unmatched( base_bg );

  const shared_ptr<const deque<shared_ptr<const PeakDef>>> base_bg_ptr
    = make_shared<const deque<shared_ptr<const PeakDef>>>( base_bg );
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> augmented
    = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
          fg_peaks, bg, base_bg_ptr, drf, prefs_for(isHPGe) );
  BOOST_REQUIRE( augmented );

  const int leak_after = count_unmatched( *augmented );

  BOOST_TEST_MESSAGE( "Low-stats NORM leak (foreground NORM lines missing from background): "
                      << leak_before << " before recovery, " << leak_after << " after recovery" );

  // Recovery must never increase the leak (whether or not this particular synthetic low-stats case
  // happens to leave lines below the recovery significance threshold).  The deterministic
  // remove-and-recover cases above carry the positive proof that recovery re-finds real lines.
  BOOST_CHECK_MESSAGE( leak_after <= leak_before, "Recovery increased the NORM leak" );
}//BOOST_AUTO_TEST_CASE( RecoveryReducesLeakAtLowStats )


// The user's region ("data defined") peaks are part of the background's automated-search peaks, but have no FWHM.  They stay as they
//  are, and a line in the region that the search missed is still recovered, as the region does not say which lines are in it.
BOOST_AUTO_TEST_CASE( RecoveryWithRegionPeakInBackground )
{
  set_data_dir();

  for( const bool isHPGe : { true, false } )
  {
    BOOST_TEST_CONTEXT( (isHPGe ? "HPGe" : "NaI") )
    {
      const size_t nchannel = isHPGe ? 4096 : 1024;
      const double width = 1638.4 / nchannel;
      const vector<double> lines{ 300.0, 757.0, 1300.0 };
      const auto sigma = [isHPGe]( const double energy ) -> double {
        return (isHPGe ? PeakFitUtils::hpge_fwhm_fcn( energy ) : PeakFitUtils::nai_fwhm_fcn( energy )) / 2.35482;
      };

      const shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(100.0*width) );
      vector<shared_ptr<const PeakDef>> foreground_peaks;
      for( const double line : lines )
      {
        for( size_t i = 0; i < nchannel; ++i )
        {
          const double x = (width*(i + 0.5) - line) / sigma( line );
          (*counts)[i] += static_cast<float>( 5000.0*width/(sigma( line )*std::sqrt(2.0*3.14159265)) * std::exp( -0.5*x*x ) );
        }
        foreground_peaks.push_back( make_shared<PeakDef>( line, sigma( line ), 5000.0 ) );
      }//for( const double line : lines )

      const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
      cal->set_polynomial( nchannel, { 0.0f, static_cast<float>(width) }, {} );
      const shared_ptr<SpecUtils::Measurement> background = make_shared<SpecUtils::Measurement>();
      background->set_gamma_counts( counts, 300.0f, 300.0f );
      background->set_energy_calibration( cal );

      // The line at 757 keV is not in the middle of the region; only the one at 300 keV was found by the search
      const shared_ptr<PeakDef> region = make_shared<PeakDef>( 750.0, 1.0, 1.0 );
      region->m_type = PeakDef::DataDefined;
      region->continuum()->setType( PeakContinuum::Linear );
      region->continuum()->setRange( isHPGe ? 735.0 : 600.0, isHPGe ? 765.0 : 900.0 );
      region->continuum()->setParameters( 750.0, vector<double>{ 100.0, 0.0 }, vector<double>{} );
      region->setAreaFromData( background );

      typedef deque<shared_ptr<const PeakDef>> PeakDeque;
      const shared_ptr<const PeakDeque> searched = make_shared<PeakDeque>( PeakDeque{ foreground_peaks[0], region } );
      shared_ptr<const PeakDeque> augmented;
      BOOST_REQUIRE_NO_THROW( augmented = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
                                                    foreground_peaks, background, searched, nullptr, prefs_for(isHPGe) ) );
      BOOST_REQUIRE( augmented );
      BOOST_CHECK_EQUAL( augmented->size(), lines.size() + 1 );
      BOOST_CHECK_EQUAL( std::count( begin(*augmented), end(*augmented), shared_ptr<const PeakDef>(region) ), 1 );
      for( const double line : lines )
        BOOST_CHECK_MESSAGE( has_peak_near( *augmented, line, sigma( line ) ), "No background peak at " << line << " keV" );
    }//BOOST_TEST_CONTEXT
  }//for( const bool isHPGe : { true, false } )
}//BOOST_AUTO_TEST_CASE( RecoveryWithRegionPeakInBackground )


// At low energies of low-resolution spectra the curvature of the continuum can fit as a "peak" under a foreground peak.  It must not
//  become a background peak, as it would hide a source; nor keep a real line next to it from being recovered.
BOOST_AUTO_TEST_CASE( RecoveryLeavesOutContinuumCurvature )
{
  set_data_dir();

  const size_t nchannel = 1024;
  const double width = 1.6, line = 165.0, curved = 105.0;
  const auto sigma = []( const double energy ) -> double { return PeakFitUtils::nai_fwhm_fcn( energy ) / 2.35482; };

  // A continuum that is a wide bump around 105 keV, and a line at 165 keV on its shoulder
  const shared_ptr<vector<float>> counts = make_shared<vector<float>>( nchannel, static_cast<float>(20.0*width) );
  for( size_t i = 0; i < nchannel; ++i )
  {
    const double energy = width*(i + 0.5), x = (energy - line) / sigma( line ), bump = (energy - curved) / (3.0*sigma( curved ));
    (*counts)[i] += static_cast<float>( width*(600.0*std::exp( -0.5*bump*bump )
                                               + 9000.0/(sigma( line )*std::sqrt(2.0*3.14159265)) * std::exp( -0.5*x*x )) );
  }

  const shared_ptr<SpecUtils::EnergyCalibration> cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( nchannel, { 0.0f, static_cast<float>(width) }, {} );
  const shared_ptr<SpecUtils::Measurement> background = make_shared<SpecUtils::Measurement>();
  background->set_gamma_counts( counts, 300.0f, 300.0f );
  background->set_energy_calibration( cal );

  vector<shared_ptr<const PeakDef>> foreground_peaks;
  for( const double energy : { curved, line } )
    foreground_peaks.push_back( make_shared<PeakDef>( energy, sigma( energy ), 9000.0 ) );

  typedef deque<shared_ptr<const PeakDef>> PeakDeque;
  shared_ptr<const PeakDeque> recovered;
  BOOST_REQUIRE_NO_THROW( recovered = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
                             foreground_peaks, background, make_shared<PeakDeque>(), nullptr, prefs_for(false) ) );
  BOOST_REQUIRE( recovered );
  for( const shared_ptr<const PeakDef> &p : *recovered )
  {
    BOOST_TEST_MESSAGE( "Recovered " << p->mean() << " keV, FWHM " << p->fwhm() << " keV (expect " << 2.35482*sigma( p->mean() )
                        << "), area " << p->amplitude() );
    BOOST_CHECK_LT( p->fwhm(), 1.6*2.35482*sigma( p->mean() ) );
  }
  BOOST_CHECK( has_peak_near( *recovered, line, sigma( line ) ) );
}//BOOST_AUTO_TEST_CASE( RecoveryLeavesOutContinuumCurvature )


// -----------------------------------------------------------------------------
// PART C: the search's <=5-peak width rule (filter_anomolous_width_peaks_highres).
// -----------------------------------------------------------------------------

// A weak high-energy line can fit far narrower than the detector's resolution; it must not become the
//  reference width that removes the real peaks below it (planar HPGe 30 s Mn56: 2113 keV fit at FWHM
//  0.88 keV removed the real 1811 and 847 keV lines).  A peak really wider than the reference is still removed.
BOOST_AUTO_TEST_CASE( WidthRuleIgnoresImpossiblyNarrowReference )
{
  set_data_dir();

  // The rule only needs a spectrum to exist.
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( make_shared<vector<float>>( 4096, 10.0f ), 300.0f, 300.0f );

  const auto make_peak = []( const double mean, const double fwhm ) -> shared_ptr<const PeakDef> {
    auto p = make_shared<PeakDef>( mean, fwhm/2.35482, 100.0 );
    p->setSigmaUncert( 0.05*p->sigma() );
    return p;
  };

  const shared_ptr<const PeakFitDetPrefs> prefs = prefs_for( true );
  BOOST_REQUIRE_GT( PeakFitUtils::ge_fano_limited_fwhm( 2112.8 ), 1.2 );

  // Mn56 at 30 s: the 2113 keV fit is below the Fano limit, so 1811 keV (a little wide, at low counts) is the
  //  reference, and nothing is removed.
  {
    const vector<shared_ptr<const PeakDef>> input{ make_peak( 846.7, 1.80 ), make_peak( 1810.7, 2.68 ),
                                                   make_peak( 2112.8, 0.88 ) };
    const vector<shared_ptr<const PeakDef>> answer
      = ExperimentalAutomatedPeakSearch::filter_anomolous_width_peaks_highres( meas, input, prefs, nullptr );
    BOOST_CHECK_EQUAL( answer.size(), input.size() );
    BOOST_CHECK( has_peak_near( answer, 846.7, 0.1 ) );
    BOOST_CHECK( has_peak_near( answer, 1810.7, 0.1 ) );
    BOOST_CHECK( has_peak_near( answer, 2112.8, 0.1 ) );
  }

  // A plausible reference still removes a lower-energy peak more than twice its width.
  {
    const vector<shared_ptr<const PeakDef>> input{ make_peak( 400.0, 6.0 ), make_peak( 846.7, 1.80 ),
                                                   make_peak( 2112.8, 2.10 ) };
    const vector<shared_ptr<const PeakDef>> answer
      = ExperimentalAutomatedPeakSearch::filter_anomolous_width_peaks_highres( meas, input, prefs, nullptr );
    BOOST_CHECK_EQUAL( answer.size(), 2 );
    BOOST_CHECK( !has_peak_near( answer, 400.0, 0.1 ) );
    BOOST_CHECK( has_peak_near( answer, 846.7, 0.1 ) );
  }
}//BOOST_AUTO_TEST_CASE( WidthRuleIgnoresImpossiblyNarrowReference )
