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
#include <deque>
#include <string>
#include <vector>
#include <memory>
#include <iostream>
#include <algorithm>

#if( defined(WIN32) )
#undef min
#undef max
#endif

#define BOOST_TEST_MODULE PeakFitLM_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/PeakDists.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
using namespace boost::unit_test;

std::string g_test_file_dir;

void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;

  s_have_set = true;

  int argc = boost::unit_test::framework::master_test_suite().argc;
  char **argv = boost::unit_test::framework::master_test_suite().argv;

  string datadir;

  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );

    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

  if( datadir.empty() )
  {
    for( const auto &d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path( d, "sandia.decay.xml" ) ) )
      {
        datadir = d;
        break;
      }
    }
  }

  if( g_test_file_dir.empty() )
  {
    for( const auto &d : { "test_data", "../test_data", "../../test_data", "../../../test_data",
                            "../../target/testing/test_data", "../../../target/testing/test_data" } )
    {
      if( SpecUtils::is_directory( d ) )
      {
        g_test_file_dir = d;
        break;
      }
    }
  }

  const string sandia_decay_file = SpecUtils::append_path( datadir, "sandia.decay.xml" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( sandia_decay_file ),
    "Could not find 'sandia.decay.xml' at '" << sandia_decay_file << "'" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE_MESSAGE( db, "Error initing SandiaDecayDataBase" );
  BOOST_REQUIRE_MESSAGE( db->nuclide( "U238" ), "SandiaDecayDataBase empty?" );
}//void set_data_dir()


/// Describes a test spectrum file and its expected characteristics.
struct TestFileConfig
{
  /// Filename relative to the `analysis_tests` directory (sibling of test_data)
  string filename;

  /// Expected detector resolution type
  PeakFitUtils::CoarseResolutionType resolution_type;

  /// Minimum number of peaks expected in the file
  size_t min_expected_peaks;

  /// Energy ranges to exclude from tight tolerance checks.  These are typically multi-peak ROIs
  /// where peaks are very close together and refitting can cause large deviations or peak loss.
  /// Peaks whose reference mean falls in any of these ranges are still printed but not included
  /// in the deviation statistics.
  vector<pair<double,double>> exclude_energy_ranges;
};


/// Returns true if `energy` falls within any of the exclude ranges.
bool is_excluded_energy( const double energy, const vector<pair<double,double>> &ranges )
{
  for( const pair<double,double> &r : ranges )
  {
    if( energy >= r.first && energy <= r.second )
      return true;
  }
  return false;
}


/// The list of test files to run all tests over.
static const vector<TestFileConfig> g_test_files = {
  //{ "u238_u235_1kg.n42",
  //  PeakFitUtils::CoarseResolutionType::High, 5,
  //  { {178.0, 190.0} } // 2-peak ROI at ~183/185 keV: refitting makes one peak vanish
  //},
  { "AEGIS_Eu152_surface_contamination.n42_20230622T113239.276178.n42",
    PeakFitUtils::CoarseResolutionType::High, 5,
    // The stored (2023) fits of these 2-peak ROIs are not at the current fitter's minimum - the
    //  refit has lower chi2, with areas ~1 sigma of the stored uncertainties away; `check_roi_chi2`
    //  still guards their fit quality.
    { {44.0, 48.0},      // 2-peak ROI at ~45/46 keV
      {1083.0, 1092.0} } // 2-peak ROI at ~1085/1089 keV
  },
};


/// Loaded spectrum data for a test file.  Cached to avoid reloading.
struct SpectrumTestData
{
  shared_ptr<SpecMeas> meas;
  shared_ptr<const SpecUtils::Measurement> foreground;
  vector<shared_ptr<const PeakDef>> original_peaks;
  string label; // short name for log output

  void load( const string &filename )
  {
    set_data_dir();

    const string spec_path = SpecUtils::append_path( g_test_file_dir,
      "../analysis_tests/" + filename );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( spec_path ),
      "Could not find test file: '" << spec_path << "'" );

    meas = make_shared<SpecMeas>();
    BOOST_REQUIRE_MESSAGE( meas->load_N42_file( spec_path ),
      "Failed to open required file: '" << spec_path << "'" );

    BOOST_REQUIRE( meas->num_measurements() >= 1 );

    // Get the foreground measurement
    foreground = meas->measurements()[0];
    BOOST_REQUIRE( foreground );
    BOOST_REQUIRE( foreground->num_gamma_channels() > 64 );

    // Get peaks
    const set<int> sample_nums = { foreground->sample_number() };
    shared_ptr<const deque<shared_ptr<const PeakDef>>> allpeaks = meas->peaks( sample_nums );
    BOOST_REQUIRE_MESSAGE( allpeaks && !allpeaks->empty(),
      "No peaks in test spectrum '" << filename << "'" );

    original_peaks.assign( allpeaks->begin(), allpeaks->end() );

    // Extract a short label from the filename (up to first '.' or 30 chars)
    const size_t dot = filename.find( '.' );
    label = filename.substr( 0, std::min( dot, size_t(30) ) );
  }
};//struct SpectrumTestData


/// Cache of loaded test data, keyed by filename.
static map<string, SpectrumTestData> g_loaded_data;

SpectrumTestData &get_test_data( const TestFileConfig &config )
{
  auto it = g_loaded_data.find( config.filename );
  if( it != g_loaded_data.end() )
    return it->second;

  SpectrumTestData &data = g_loaded_data[config.filename];
  data.load( config.filename );

  BOOST_REQUIRE_MESSAGE( data.original_peaks.size() >= config.min_expected_peaks,
    "File '" << config.filename << "' has " << data.original_peaks.size()
    << " peaks, expected at least " << config.min_expected_peaks );

  cout << "Loaded " << data.original_peaks.size() << " peaks from '"
       << config.filename << "'." << endl;

  return data;
}//SpectrumTestData &get_test_data(...)


/// Helper to group peaks by shared continuum (ROI).
map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>>
group_peaks_by_roi( const vector<shared_ptr<const PeakDef>> &peaks )
{
  map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> result;
  for( const shared_ptr<const PeakDef> &p : peaks )
    result[p->continuum()].push_back( p );
  return result;
}


/// 1-to-1 matching of reference peaks to test peaks using greedy nearest-neighbor.
/// Returns a vector of pairs (ref_index, test_index) for each matched pair.
/// Unmatched reference peaks are returned in `unmatched_ref`.
vector<pair<size_t,size_t>> match_peaks_1to1(
  const vector<shared_ptr<const PeakDef>> &ref_peaks,
  const vector<shared_ptr<const PeakDef>> &test_peaks,
  vector<size_t> &unmatched_ref,
  const double max_sigma_dist = 5.0 )
{
  vector<pair<size_t,size_t>> matches;
  vector<bool> test_used( test_peaks.size(), false );
  unmatched_ref.clear();

  // Build list of ref Gaussian peak indices sorted by amplitude (match strongest first)
  vector<size_t> ref_indices;
  for( size_t i = 0; i < ref_peaks.size(); ++i )
  {
    if( ref_peaks[i]->gausPeak() )
      ref_indices.push_back( i );
  }
  std::sort( ref_indices.begin(), ref_indices.end(), [&]( size_t a, size_t b ){
    return ref_peaks[a]->amplitude() > ref_peaks[b]->amplitude();
  } );

  for( const size_t ri : ref_indices )
  {
    const shared_ptr<const PeakDef> &ref = ref_peaks[ri];
    double best_diff = std::numeric_limits<double>::max();
    size_t best_ti = test_peaks.size();

    for( size_t ti = 0; ti < test_peaks.size(); ++ti )
    {
      if( test_used[ti] )
        continue;
      const double diff = fabs( test_peaks[ti]->mean() - ref->mean() );
      if( diff < best_diff )
      {
        best_diff = diff;
        best_ti = ti;
      }
    }

    if( (best_ti < test_peaks.size()) && (best_diff <= max_sigma_dist * ref->sigma()) )
    {
      matches.push_back( { ri, best_ti } );
      test_used[best_ti] = true;
    }
    else
    {
      unmatched_ref.push_back( ri );
    }
  }

  return matches;
}


struct DeviationStats
{
  double max_area_pct = 0.0;
  double max_fwhm_pct = 0.0;
  double max_mean_pct = 0.0;
  double max_area_peak_mean = 0.0;
  double max_fwhm_peak_mean = 0.0;
  size_t num_matched = 0;
  size_t num_unmatched = 0;

  /// All per-peak area deviations, sorted ascending
  vector<double> sorted_area_pcts;
  /// All per-peak FWHM deviations, sorted ascending
  vector<double> sorted_fwhm_pcts;

  /// Returns the Nth-from-worst area deviation (0 = worst, 1 = second worst, etc.)
  /// Returns 0.0 if n >= num_matched.
  double nth_worst_area( const size_t n ) const
  {
    if( n >= sorted_area_pcts.size() )
      return 0.0;
    return sorted_area_pcts[sorted_area_pcts.size() - 1 - n];
  }
  double nth_worst_fwhm( const size_t n ) const
  {
    if( n >= sorted_fwhm_pcts.size() )
      return 0.0;
    return sorted_fwhm_pcts[sorted_fwhm_pcts.size() - 1 - n];
  }
};

DeviationStats compute_deviations(
  const vector<shared_ptr<const PeakDef>> &ref_peaks,
  const vector<shared_ptr<const PeakDef>> &test_peaks,
  const string &label,
  const vector<pair<double,double>> &exclude_ranges = {} )
{
  DeviationStats stats;
  vector<size_t> unmatched;
  const vector<pair<size_t,size_t>> matches = match_peaks_1to1( ref_peaks, test_peaks, unmatched );

  size_t num_excluded = 0;

  cout << label << " per-peak deviations:" << endl;
  for( const auto &m : matches )
  {
    const shared_ptr<const PeakDef> &ref = ref_peaks[m.first];
    const shared_ptr<const PeakDef> &fit = test_peaks[m.second];

    const double area_pct = 100.0 * fabs( fit->amplitude() - ref->amplitude() )
                            / std::max( 1.0, fabs( ref->amplitude() ) );
    const double fwhm_pct = 100.0 * fabs( fit->fwhm() - ref->fwhm() )
                            / std::max( 0.01, ref->fwhm() );
    const double mean_pct = 100.0 * fabs( fit->mean() - ref->mean() )
                            / std::max( 0.01, ref->mean() );

    const bool excluded = is_excluded_energy( ref->mean(), exclude_ranges );

    cout << "  " << ref->mean() << " keV: area=" << area_pct
         << "%, fwhm=" << fwhm_pct << "%, mean=" << mean_pct << "%"
         << ", Chi2/dof(ref->fit): " << ref->chi2dof() << " --> " << fit->chi2dof()
         << (excluded ? "  [EXCLUDED from stats]" : "")
         << endl;

    // The maximums include excluded peaks, so the outlier limits still apply to them.
    if( area_pct > stats.max_area_pct )
    {
      stats.max_area_pct = area_pct;
      stats.max_area_peak_mean = ref->mean();
    }
    if( fwhm_pct > stats.max_fwhm_pct )
    {
      stats.max_fwhm_pct = fwhm_pct;
      stats.max_fwhm_peak_mean = ref->mean();
    }
    if( mean_pct > stats.max_mean_pct )
      stats.max_mean_pct = mean_pct;

    if( excluded )
    {
      ++num_excluded;
      continue;
    }

    stats.sorted_area_pcts.push_back( area_pct );
    stats.sorted_fwhm_pcts.push_back( fwhm_pct );
  }//for( const auto &m : matches )

  for( const size_t ui : unmatched )
  {
    const bool excluded = is_excluded_energy( ref_peaks[ui]->mean(), exclude_ranges );
    if( excluded )
      ++num_excluded;
    cout << "  " << ref_peaks[ui]->mean() << " keV: UNMATCHED"
         << (excluded ? "  [EXCLUDED]" : "") << endl;
  }

  stats.num_matched = stats.sorted_area_pcts.size();
  stats.num_unmatched = unmatched.size();

  std::sort( stats.sorted_area_pcts.begin(), stats.sorted_area_pcts.end() );
  std::sort( stats.sorted_fwhm_pcts.begin(), stats.sorted_fwhm_pcts.end() );

  cout << label << " summary (matched=" << stats.num_matched
       << ", unmatched=" << stats.num_unmatched
       << ", excluded=" << num_excluded << "):"
       << "\n  max area%=" << stats.max_area_pct << " (at " << stats.max_area_peak_mean << " keV)"
       << "\n  max fwhm%=" << stats.max_fwhm_pct << " (at " << stats.max_fwhm_peak_mean << " keV)"
       << "\n  max mean%=" << stats.max_mean_pct;
  if( stats.sorted_area_pcts.size() >= 3 )
    cout << "\n  3rd worst area%=" << stats.nth_worst_area( 2 )
         << ", 3rd worst fwhm%=" << stats.nth_worst_fwhm( 2 );
  cout << endl;

  return stats;
}


/// Checks each ROI's refit chi2 is not much worse than the reference peaks' chi2 over the same
///  channels, so a bad refit can't hide behind an excluded energy range.
void check_roi_chi2( const vector<shared_ptr<const PeakDef>> &ref_peaks,
                     const vector<shared_ptr<const PeakDef>> &fit_peaks,
                     const shared_ptr<const SpecUtils::Measurement> &data,
                     const string &prefix )
{
  typedef map<shared_ptr<const PeakContinuum>, vector<shared_ptr<const PeakDef>>> RoiMap;
  const RoiMap ref_rois = group_peaks_by_roi( ref_peaks );
  const RoiMap fit_rois = group_peaks_by_roi( fit_peaks );

  for( const RoiMap::value_type &ref_roi : ref_rois )
  {
    const double lower = ref_roi.first->lowerEnergy();
    const double upper = ref_roi.first->upperEnergy();

    vector<shared_ptr<const PeakDef>> fit_roi;
    for( const RoiMap::value_type &roi : fit_rois )
    {
      if( (fabs( roi.first->lowerEnergy() - lower ) < 1.0E-3)
         && (fabs( roi.first->upperEnergy() - upper ) < 1.0E-3) )
        fit_roi = roi.second;
    }

    BOOST_CHECK_MESSAGE( !fit_roi.empty(), prefix << "No refit ROI for [" << lower << ", " << upper << "]" );
    if( fit_roi.empty() )
      continue;

    const double ref_chi2 = chi2_for_region( ref_roi.second, data, 0, 0 );
    const double fit_chi2 = chi2_for_region( fit_roi, data, 0, 0 );
    const double max_chi2 = ref_chi2 + (std::max)( 3.0, 0.25*ref_chi2 );

    cout << prefix << "ROI [" << lower << ", " << upper << "] chi2 ref=" << ref_chi2
         << ", fit=" << fit_chi2 << " (limit " << max_chi2 << ")" << endl;

    BOOST_CHECK_MESSAGE( fit_chi2 <= max_chi2, prefix << "ROI [" << lower << ", " << upper
                         << "] refit chi2 " << fit_chi2 << " exceeds limit " << max_chi2
                         << " (reference chi2 " << ref_chi2 << ")" );
  }//for( const RoiMap::value_type &ref_roi : ref_rois )
}//check_roi_chi2(...)


BOOST_AUTO_TEST_CASE( test_refit_all_peaks_no_skew )
{
  for( const TestFileConfig &config : g_test_files )
  {
    SpectrumTestData &td = get_test_data( config );
    const string prefix = "[" + td.label + " NoSkew] ";

    cout << prefix << "Refitting " << td.original_peaks.size() << " peaks..." << endl;

    const PeakFitLM::FitPeaksResults result = PeakFitLM::fit_peaks_in_spectrum_LM(
      td.original_peaks, td.foreground, 0.0, 0.0,
      config.resolution_type,
      std::nullopt, {} );

    BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
      prefix << "fit failed: " << result.error_message );

    const size_t num_gauss_orig = static_cast<size_t>(
      count_if( td.original_peaks.begin(), td.original_peaks.end(),
                []( const shared_ptr<const PeakDef> &p ){ return p->gausPeak(); } ) );

    cout << prefix << "Original Gaussian peaks: " << num_gauss_orig
         << ", fit peaks: " << result.fit_peaks.size()
         << ", lost peaks: " << result.lost_peaks.size() << endl;

    // Allow losing up to 2 peaks (multi-peak ROI significance culling)
    BOOST_CHECK_MESSAGE( result.fit_peaks.size() >= num_gauss_orig - 2,
      prefix << "Expected >= " << (num_gauss_orig - 2) << " fit peaks, got " << result.fit_peaks.size() );

    const DeviationStats stats = compute_deviations( td.original_peaks, result.fit_peaks,
      prefix + "refit", config.exclude_energy_ranges );

    check_roi_chi2( td.original_peaks, result.fit_peaks, td.foreground, prefix );

    // Peaks in multi-peak ROIs can shift significantly (esp. when one peak is borderline-significant),
    // so we check the 3rd-worst deviation against a tight tolerance, and the overall max against a
    // wider one.  Most peaks (single-peak ROIs) should refit almost exactly.
    BOOST_CHECK_MESSAGE( stats.nth_worst_area( 2 ) < 1.0,
      prefix << "3rd-worst area deviation " << stats.nth_worst_area( 2 ) << "% exceeds 1%" );
    BOOST_CHECK_MESSAGE( stats.nth_worst_fwhm( 2 ) < 5.0,
      prefix << "3rd-worst FWHM deviation " << stats.nth_worst_fwhm( 2 ) << "% exceeds 5%" );
    BOOST_CHECK_MESSAGE( stats.max_area_pct < 75.0,
      prefix << "Max area deviation " << stats.max_area_pct << "% exceeds 75% (even for outlier peaks)" );
    BOOST_CHECK_MESSAGE( stats.num_unmatched <= 2,
      prefix << "More than 2 peaks unmatched (" << stats.num_unmatched << ")" );

    // Verify values are not exactly the same (fitting actually ran)
    BOOST_CHECK_MESSAGE( stats.num_matched > 0 && stats.max_area_pct > 0.001,
      prefix << "All peak values are identical to input - fitting may not have run" );

    // No skew relation expected for nullopt skew
    BOOST_CHECK( !result.skew_relation.has_value() );
  }
}//test_refit_all_peaks_no_skew


BOOST_AUTO_TEST_CASE( test_refit_per_roi_matches_all_at_once )
{
  for( const TestFileConfig &config : g_test_files )
  {
    SpectrumTestData &td = get_test_data( config );
    const string prefix = "[" + td.label + " PerROI] ";

    // First: fit all peaks at once (baseline)
    const PeakFitLM::FitPeaksResults all_at_once = PeakFitLM::fit_peaks_in_spectrum_LM(
      td.original_peaks, td.foreground, 0.0, 0.0,
      config.resolution_type,
      std::nullopt, {} );

    BOOST_REQUIRE( all_at_once.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );

    // Second: fit each ROI independently
    const auto roi_groups = group_peaks_by_roi( td.original_peaks );
    vector<shared_ptr<const PeakDef>> per_roi_peaks;

    for( const auto &kv : roi_groups )
    {
      const PeakFitLM::FitPeaksResults roi_result = PeakFitLM::fit_peaks_in_spectrum_LM(
        kv.second, td.foreground, 0.0, 0.0,
        config.resolution_type,
        std::nullopt, {} );

      BOOST_REQUIRE_MESSAGE( roi_result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
        prefix << "Per-ROI fit failed: " << roi_result.error_message );

      per_roi_peaks.insert( end(per_roi_peaks), begin(roi_result.fit_peaks), end(roi_result.fit_peaks) );
    }

    BOOST_CHECK_MESSAGE( per_roi_peaks.size() == all_at_once.fit_peaks.size(),
      prefix << "Per-ROI fit returned " << per_roi_peaks.size() << " peaks vs "
      << all_at_once.fit_peaks.size() << " from all-at-once" );

    // Compare: per-ROI results should be very close to all-at-once (since with null skew,
    //  fit_peaks_in_spectrum_LM fits each ROI independently anyway)
    const DeviationStats stats = compute_deviations( all_at_once.fit_peaks, per_roi_peaks,
      prefix + "vs all-at-once" );

    const double tolerance_pct = 0.1;
    BOOST_CHECK_MESSAGE( stats.max_area_pct < tolerance_pct,
      prefix << "Max area deviation " << stats.max_area_pct << "% exceeds " << tolerance_pct << "%" );
    BOOST_CHECK_MESSAGE( stats.max_fwhm_pct < tolerance_pct,
      prefix << "Max FWHM deviation " << stats.max_fwhm_pct << "% exceeds " << tolerance_pct << "%" );
    BOOST_CHECK_MESSAGE( stats.max_mean_pct < tolerance_pct,
      prefix << "Max mean deviation " << stats.max_mean_pct << "% exceeds " << tolerance_pct << "%" );
  }
}//test_refit_per_roi_matches_all_at_once


void test_skew_type_helper( const PeakDef::SkewType skew_type,
                            const string &skew_name,
                            const double area_tolerance_pct,
                            const double fwhm_tolerance_pct,
                            const Wt::WFlags<PeakFitLM::PeakFitLMOptions> extra_options = {} )
{
  for( const TestFileConfig &config : g_test_files )
  {
    SpectrumTestData &td = get_test_data( config );
    const string prefix = "[" + td.label + " " + skew_name + "] ";

    cout << prefix << "Fitting " << td.original_peaks.size() << " peaks..." << endl;

    PeakFitLM::FitPeaksResults result;
    BOOST_REQUIRE_NO_THROW(
      result = PeakFitLM::fit_peaks_in_spectrum_LM(
        td.original_peaks, td.foreground, 0.0, 0.0,
        config.resolution_type,
        skew_type, extra_options )
    );

    cout << prefix << "fit completed." << endl;

    BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
      prefix << "fit failed: " << result.error_message );

    const size_t num_gauss_orig = static_cast<size_t>(
      count_if( td.original_peaks.begin(), td.original_peaks.end(),
                []( const shared_ptr<const PeakDef> &p ){ return p->gausPeak(); } ) );

    cout << prefix << "original Gaussian peaks: " << num_gauss_orig
         << ", fit peaks: " << result.fit_peaks.size()
         << ", lost peaks: " << result.lost_peaks.size() << endl;

    // All (or nearly all) original peaks should be in the output
    BOOST_CHECK_MESSAGE( result.fit_peaks.size() >= num_gauss_orig - 2,
      prefix << "Expected >= " << (num_gauss_orig - 2) << " fit peaks, got " << result.fit_peaks.size() );

    const DeviationStats stats = compute_deviations( td.original_peaks, result.fit_peaks,
      prefix, config.exclude_energy_ranges );

    check_roi_chi2( td.original_peaks, result.fit_peaks, td.foreground, prefix );

    // Multi-peak ROI peaks can shift significantly when changing skew type, so check 3rd-worst
    // deviation against the tight tolerance, and overall max against a wider one.
    BOOST_CHECK_MESSAGE( stats.nth_worst_area( 2 ) < area_tolerance_pct,
      prefix << "3rd-worst area deviation " << stats.nth_worst_area( 2 )
      << "% exceeds " << area_tolerance_pct << "%" );
    BOOST_CHECK_MESSAGE( stats.nth_worst_fwhm( 2 ) < fwhm_tolerance_pct,
      prefix << "3rd-worst FWHM deviation " << stats.nth_worst_fwhm( 2 )
      << "% exceeds " << fwhm_tolerance_pct << "%" );
    BOOST_CHECK_MESSAGE( stats.max_area_pct < 75.0,
      prefix << "Max area deviation " << stats.max_area_pct
      << "% exceeds 75% (even for outlier peaks)" );
    BOOST_CHECK_MESSAGE( stats.num_unmatched <= 2,
      prefix << "More than 2 peaks unmatched (" << stats.num_unmatched << ")" );

    // Check all fit peaks have the expected skew type (or VoigtPlusBortel exception)
    for( const shared_ptr<const PeakDef> &p : result.fit_peaks )
    {
      if( !p->gausPeak() )
        continue;
      const bool ok = (p->skewType() == skew_type)
        || (p->skewType() == PeakDef::SkewType::VoigtPlusBortel
            && (skew_type == PeakDef::SkewType::Bortel || skew_type == PeakDef::SkewType::GaussPlusBortel));
      BOOST_CHECK_MESSAGE( ok,
        prefix << "Peak at " << p->mean() << " keV has unexpected skew type "
        << static_cast<int>(p->skewType()) );
    }

    // If multi-ROI and not IndependentSkewValues, check skew_relation
    const auto roi_groups = group_peaks_by_roi( result.fit_peaks );
    const bool is_independent = extra_options.test( PeakFitLM::PeakFitLMOptions::IndependentSkewValues );

    if( roi_groups.size() > 1 && !is_independent
       && (PeakDef::num_skew_parameters( skew_type ) > 0) )
    {
      BOOST_CHECK_MESSAGE( result.skew_relation.has_value(),
        prefix << "Expected skew_relation for multi-ROI fit" );

      if( result.skew_relation.has_value() )
      {
        BOOST_CHECK( result.skew_relation->skew_type == skew_type );
        BOOST_CHECK( result.skew_relation->energy_range.has_value() );

        if( result.skew_relation->energy_range.has_value() )
        {
          cout << prefix << "skew_relation energy_range: ["
               << result.skew_relation->energy_range->first << ", "
               << result.skew_relation->energy_range->second << "]" << endl;
        }
      }
    }
  }//for( const TestFileConfig &config : g_test_files )
}//test_skew_type_helper


BOOST_AUTO_TEST_CASE( test_fit_bortel_skew )
{
  // Bortel is a mild single-param skew; 3rd-worst peaks should stay < 5% area, < 7% FWHM
  test_skew_type_helper( PeakDef::SkewType::Bortel, "Bortel", 5.0, 7.0 );
}

BOOST_AUTO_TEST_CASE( test_fit_gaussexp_skew )
{
  // GaussExp adds an exponential tail - a more aggressive model change, so wider tolerances
  test_skew_type_helper( PeakDef::SkewType::GaussExp, "GaussExp", 15.0, 15.0 );
}

BOOST_AUTO_TEST_CASE( test_fit_double_bortel_skew )
{
  // DoubleBortel is similar to Bortel in effect
  test_skew_type_helper( PeakDef::SkewType::DoubleBortel, "DoubleBortel", 5.0, 5.0 );
}

BOOST_AUTO_TEST_CASE( test_bortel_independent_skew )
{
  // Independent skew per ROI allows each ROI to converge to different solutions, so wider tolerance
  test_skew_type_helper( PeakDef::SkewType::Bortel, "Bortel+Independent",
    10.0, 20.0,
    Wt::WFlags<PeakFitLM::PeakFitLMOptions>( PeakFitLM::PeakFitLMOptions::IndependentSkewValues ) );
}



namespace
{
  /** A noise-free synthetic HPGe-like spectrum of GADRAS-shaped peaks on a sloped background.
   `skew` is the six GADRAS skew parameters the peaks are drawn with; `means` the peak energies, and
   `full_scale_kev` the upper energy of the spectrum.
   */
  struct GadrasSyntheticSpectrum
  {
    shared_ptr<SpecUtils::Measurement> data;
    vector<double> means, sigmas, amps;
  };

  GadrasSyntheticSpectrum make_gadras_spectrum( const double skew[6],
                                                const vector<double> &means = { 186.21, 351.93, 661.66, 1173.23, 1764.49 },
                                                const float full_scale_kev = 3000.0f )
  {
    GadrasSyntheticSpectrum answer;

    const size_t num_channels = 8192;
    const float gain = full_scale_kev / num_channels;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( num_channels, {0.0f, gain}, {} );

    const shared_ptr<const vector<float>> energies = cal->channel_energies();
    vector<double> counts( num_channels, 0.0 );
    for( size_t ch = 0; ch < num_channels; ++ch )
      counts[ch] = 40.0 - 0.01*(*energies)[ch];

    answer.means = means;
    for( const double mean : answer.means )
    {
      const double sigma = (1.0 + 0.0012*mean) / 2.35482;
      const double amp = 4.0E4;
      answer.sigmas.push_back( sigma );
      answer.amps.push_back( amp );
      PeakDists::gadras_integral<double>( mean, sigma, amp, skew, PeakDists::GadrasMaterial::Generic,
                                          energies->data(), counts.data(), num_channels );
    }

    auto fcounts = make_shared<vector<float>>( counts.begin(), counts.end() );
    answer.data = make_shared<SpecUtils::Measurement>();
    answer.data->set_gamma_counts( fcounts, 600.0f, 600.0f );
    answer.data->set_energy_calibration( cal );

    return answer;
  }//make_gadras_spectrum(...)


  /** Starting peaks for `spec`: off the true amplitude/FWHM, GADRAS skew starting at `start_skew`,
   with each skew parameter fit if `fit_skew[i]`. */
  vector<shared_ptr<const PeakDef>> gadras_start_peaks( const GadrasSyntheticSpectrum &spec,
                                                        const PeakDef::SkewType skew_type,
                                                        const double start_skew[6],
                                                        const bool fit_skew[6] )
  {
    vector<shared_ptr<const PeakDef>> peaks;
    for( size_t i = 0; i < spec.means.size(); ++i )
    {
      const double mean = spec.means[i], sigma = spec.sigmas[i];
      auto cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::Linear );
      cont->setRange( mean - 15.0*sigma, mean + 8.0*sigma );

      auto peak = make_shared<PeakDef>( mean + 0.1*sigma, 1.05*sigma, 0.8*spec.amps[i] );
      peak->setContinuum( cont );
      peak->setSkewType( skew_type );
      for( size_t k = 0; k < 6; ++k )
      {
        const auto ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + k );
        peak->set_coefficient( start_skew[k], ct );
        peak->setFitFor( ct, fit_skew[k] );
      }
      peaks.push_back( peak );
    }
    return peaks;
  }//gadras_start_peaks(...)
}//namespace


// Fitting GADRAS skew across the spectrum (what the "Fit Skew Parameters" tool does) has to actually
//  move the skew parameters: the shape used to be built in `double`, so the autodiff gradient w.r.t.
//  every skew parameter was zero, the fit left them at their starting values, and reported a zero
//  uncertainty.
BOOST_AUTO_TEST_CASE( test_fit_gadras_skew_synthetic )
{
  const double truth[6] = { 8.0, 2.0, 0.3, 0.0, 0.0, 0.0 };
  const GadrasSyntheticSpectrum spec = make_gadras_spectrum( truth );
  const PeakFitUtils::CoarseResolutionType res_type = PeakFitUtils::CoarseResolutionType::High;
  const PeakDef::SkewType skew_type = PeakDef::SkewType::GadrasGeneric;

  // The tail amplitudes, from a wrong start, and from zero (where the shape has zero derivative)
  for( const double start_amp : { 3.0, 0.0 } )
  {
    const double start[6] = { start_amp, 0.5*start_amp, truth[2], truth[3], truth[4], truth[5] };
    const bool fit[6] = { true, true, false, false, false, false };

    PeakFitLM::FitPeaksResults result;
    BOOST_REQUIRE_NO_THROW( result = PeakFitLM::fit_peaks_in_spectrum_LM(
                              gadras_start_peaks( spec, skew_type, start, fit ), spec.data,
                              0.0, 0.0, res_type, skew_type ) );
    BOOST_TEST_INFO( "start_amp=" << start_amp << " " << result.error_message );
    BOOST_REQUIRE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
    BOOST_REQUIRE( result.skew_relation.has_value() );
    BOOST_REQUIRE_EQUAL( result.fit_peaks.size(), spec.means.size() );

    const PeakFitLM::FitPeaksResults::SkewRelation &sr = *result.skew_relation;
    for( size_t k = 0; k < 6; ++k )
    {
      BOOST_TEST_INFO( "start_amp=" << start_amp << " k=" << k );
      BOOST_REQUIRE( sr.non_energy_dependent_skew_pars[k].has_value() );
      BOOST_CHECK( !sr.energy_dependent_skew_pars[k].has_value() );
    }

    BOOST_TEST_INFO( "start_amp=" << start_amp << " low=" << sr.non_energy_dependent_skew_pars[0]->first );
    BOOST_CHECK_CLOSE( sr.non_energy_dependent_skew_pars[0]->first, truth[0], 2.0 );
    BOOST_TEST_INFO( "start_amp=" << start_amp << " high=" << sr.non_energy_dependent_skew_pars[1]->first );
    BOOST_CHECK_CLOSE( sr.non_energy_dependent_skew_pars[1]->first, truth[1], 5.0 );
    BOOST_CHECK( sr.non_energy_dependent_skew_pars[0]->second > 0.0 );
    BOOST_CHECK( sr.non_energy_dependent_skew_pars[1]->second > 0.0 );

    // The fixed detector characteristics are untouched
    for( size_t k = 2; k < 6; ++k )
      BOOST_CHECK_EQUAL( sr.non_energy_dependent_skew_pars[k]->first, truth[k] );

    for( size_t i = 0; i < result.fit_peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &p = result.fit_peaks[i];
      BOOST_CHECK( p->skewType() == skew_type );
      BOOST_CHECK_CLOSE( p->peakArea(), spec.amps[i], 1.0 );
    }
  }//for( start amplitudes )

  // Fitting the low-tail power (the GADRAS energy dependence) too, starting from zero
  {
    const double start[6] = { 3.0, 1.0, 0.0, truth[3], truth[4], truth[5] };
    const bool fit[6] = { true, true, true, false, false, false };

    PeakFitLM::FitPeaksResults result;
    BOOST_REQUIRE_NO_THROW( result = PeakFitLM::fit_peaks_in_spectrum_LM(
                              gadras_start_peaks( spec, skew_type, start, fit ), spec.data,
                              0.0, 0.0, res_type, skew_type ) );
    BOOST_REQUIRE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
    BOOST_REQUIRE( result.skew_relation.has_value() );
    const PeakFitLM::FitPeaksResults::SkewRelation &sr = *result.skew_relation;
    BOOST_REQUIRE( sr.non_energy_dependent_skew_pars[2].has_value() );
    BOOST_TEST_INFO( "low power=" << sr.non_energy_dependent_skew_pars[2]->first );
    BOOST_CHECK_SMALL( sr.non_energy_dependent_skew_pars[2]->first - truth[2], 0.03 );
    BOOST_CHECK_CLOSE( sr.non_energy_dependent_skew_pars[0]->first, truth[0], 3.0 );
  }

  // The fit uses a fixed value as given, and one outside the allowed range moved to the nearest
  //  limit (both used to be replaced by the default starting value, the Kromek GR1 Detector.dat's
  //  11.5 extent included).  The skew relation carries the values the model used.
  {
    double lower, upper, starting, step;
    BOOST_REQUIRE( PeakDef::skew_parameter_range( skew_type, PeakDef::SkewPar5, lower, upper, starting, step ) );

    const double start[6] = { 8.0, 2.0, 0.3, 0.0, 11.5, upper + 10.0 };
    const bool fit[6] = { true, true, false, false, false, false };

    PeakFitLM::FitPeaksResults result;
    BOOST_REQUIRE_NO_THROW( result = PeakFitLM::fit_peaks_in_spectrum_LM(
                              gadras_start_peaks( spec, skew_type, start, fit ), spec.data,
                              0.0, 0.0, res_type, skew_type ) );
    BOOST_REQUIRE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
    BOOST_REQUIRE( result.skew_relation.has_value() );
    const PeakFitLM::FitPeaksResults::SkewRelation &sr = *result.skew_relation;
    BOOST_REQUIRE( sr.non_energy_dependent_skew_pars[4].has_value() && sr.non_energy_dependent_skew_pars[5].has_value() );
    BOOST_CHECK_EQUAL( sr.non_energy_dependent_skew_pars[4]->first, 11.5 );
    BOOST_CHECK_EQUAL( sr.non_energy_dependent_skew_pars[5]->first, upper );
    for( const shared_ptr<const PeakDef> &p : result.fit_peaks )
      BOOST_CHECK_EQUAL( p->coefficient( PeakDef::SkewPar4 ), 11.5 );
  }

  // A fitted negative extent with restricted refinement bounds, per-ROI, must give Ceres a feasible
  //  start (the window was a multiple of the starting value, so inverted for negative values).
  {
    const double start[6] = { 8.0, 2.0, 0.3, 0.0, -4.0, 0.0 };
    const bool fit[6] = { true, true, false, false, true, false };
    const Wt::WFlags<PeakFitLM::PeakFitLMOptions> options
             = Wt::WFlags<PeakFitLM::PeakFitLMOptions>( PeakFitLM::PeakFitLMOptions::IndependentSkewValues )
               | PeakFitLM::PeakFitLMOptions::SmallRefinementOnly;

    PeakFitLM::FitPeaksResults result;
    BOOST_REQUIRE_NO_THROW( result = PeakFitLM::fit_peaks_in_spectrum_LM(
                              gadras_start_peaks( spec, skew_type, start, fit ), spec.data,
                              0.0, 0.0, res_type, skew_type, options ) );
    BOOST_TEST_INFO( result.error_message );
    BOOST_REQUIRE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
    BOOST_CHECK_EQUAL( result.fit_peaks.size(), spec.means.size() );
  }
}//test_fit_gadras_skew_synthetic


namespace
{
  /** A noise-free synthetic spectrum of Bortel-skewed peaks at `means`, on a flat background, with the
   Bortel skew linear in energy: `skew_at_0 + skew_slope*energy`.
   */
  shared_ptr<SpecUtils::Measurement> make_bortel_spectrum( const vector<double> &means,
                                                           const float full_scale_kev,
                                                           const double skew_at_0, const double skew_slope )
  {
    const size_t num_channels = 8192;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( num_channels, {0.0f, full_scale_kev / num_channels}, {} );

    const shared_ptr<const vector<float>> energies = cal->channel_energies();
    vector<double> counts( num_channels, 20.0 );
    for( const double mean : means )
    {
      PeakDef peak( mean, (1.0 + 0.0012*mean) / 2.35482, 5.0E4 );
      peak.setSkewType( PeakDef::SkewType::Bortel );
      peak.set_coefficient( skew_at_0 + skew_slope*mean, PeakDef::SkewPar0 );
      peak.gauss_integral( energies->data(), counts.data(), num_channels );
    }

    auto fcounts = make_shared<vector<float>>( counts.begin(), counts.end() );
    auto data = make_shared<SpecUtils::Measurement>();
    data->set_gamma_counts( fcounts, 600.0f, 600.0f );
    data->set_energy_calibration( cal );
    return data;
  }//make_bortel_spectrum(...)


  /** Starting peaks for `make_bortel_spectrum(...)`: each in its own ROI symmetric about the peak (so the
   ROI center, where the fit evaluates the skew, is the peak mean), off the true amplitude and FWHM.
   */
  vector<shared_ptr<const PeakDef>> bortel_start_peaks( const vector<double> &means )
  {
    vector<shared_ptr<const PeakDef>> peaks;
    for( const double mean : means )
    {
      const double sigma = (1.0 + 0.0012*mean) / 2.35482;
      auto cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::Linear );
      cont->setRange( mean - 15.0*sigma, mean + 15.0*sigma );

      auto peak = make_shared<PeakDef>( mean + 0.1*sigma, 1.05*sigma, 4.0E4 );
      peak->setContinuum( cont );
      peaks.push_back( peak );
    }
    return peaks;
  }//bortel_start_peaks(...)
}//namespace


// One spectrum through `fit_peaks_in_spectra_LM` gives what `fit_peaks_in_spectrum_LM` does.
BOOST_AUTO_TEST_CASE( test_fit_spectra_single_matches_spectrum )
{
  const double truth[6] = { 8.0, 2.0, 0.3, 0.0, 0.0, 0.0 };
  const GadrasSyntheticSpectrum spec = make_gadras_spectrum( truth );
  const double start[6] = { 3.0, 1.0, 0.3, 0.0, 0.0, 0.0 };
  const bool fit[6] = { true, true, false, false, false, false };
  const vector<shared_ptr<const PeakDef>> peaks = gadras_start_peaks( spec, PeakDef::SkewType::GadrasGeneric, start, fit );

  const PeakFitLM::FitPeaksResults single = PeakFitLM::fit_peaks_in_spectrum_LM( peaks, spec.data, 0.0, 0.0,
                                PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::GadrasGeneric );
  const PeakFitLM::MultiSpectrumFitResults joint = PeakFitLM::fit_peaks_in_spectra_LM( { {spec.data, peaks} },
                                0.0, 0.0, PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::GadrasGeneric );

  BOOST_REQUIRE( single.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
  BOOST_REQUIRE_MESSAGE( joint.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, joint.error_message );
  BOOST_REQUIRE_EQUAL( joint.spectra.size(), 1 );
  BOOST_REQUIRE( single.skew_relation.has_value() && joint.skew_relation.has_value() );
  BOOST_CHECK( !joint.spectra[0].skew_relation.has_value() );

  const vector<shared_ptr<const PeakDef>> &joint_peaks = joint.spectra[0].fit_peaks;
  BOOST_REQUIRE_EQUAL( joint_peaks.size(), single.fit_peaks.size() );
  for( size_t i = 0; i < joint_peaks.size(); ++i )
  {
    BOOST_CHECK_EQUAL( joint_peaks[i]->mean(), single.fit_peaks[i]->mean() );
    BOOST_CHECK_EQUAL( joint_peaks[i]->sigma(), single.fit_peaks[i]->sigma() );
    BOOST_CHECK_EQUAL( joint_peaks[i]->amplitude(), single.fit_peaks[i]->amplitude() );
    BOOST_CHECK_EQUAL( joint_peaks[i]->chi2dof(), single.fit_peaks[i]->chi2dof() );
  }

  for( size_t k = 0; k < 6; ++k )
  {
    BOOST_REQUIRE( joint.skew_relation->non_energy_dependent_skew_pars[k].has_value() );
    BOOST_CHECK_EQUAL( joint.skew_relation->non_energy_dependent_skew_pars[k]->first,
                       single.skew_relation->non_energy_dependent_skew_pars[k]->first );
  }
}//test_fit_spectra_single_matches_spectrum


// GADRAS skew fit across two spectra (different energy calibrations), each with some of the lines: the
//  six GADRAS values are shared (they have no linear energy dependence - the shape's own power terms
//  give it), and each spectrum's peaks come back with its own results.
BOOST_AUTO_TEST_CASE( test_fit_spectra_gadras_two_spectra )
{
  const double truth[6] = { 8.0, 2.0, 0.3, 0.0, 0.0, 0.0 };
  const GadrasSyntheticSpectrum spec_a = make_gadras_spectrum( truth, { 186.21, 661.66, 1764.49 }, 3000.0f );
  const GadrasSyntheticSpectrum spec_b = make_gadras_spectrum( truth, { 351.93, 1173.23 }, 2000.0f );
  const PeakDef::SkewType skew_type = PeakDef::SkewType::GadrasGeneric;

  // The tail amplitudes, and the low-tail power (the GADRAS energy dependence), from a wrong start
  const double start[6] = { 3.0, 1.0, 0.0, truth[3], truth[4], truth[5] };
  const bool fit[6] = { true, true, true, false, false, false };

  const vector<PeakFitLM::SpectrumPeaks> spectra = {
    { spec_a.data, gadras_start_peaks( spec_a, skew_type, start, fit ) },
    { spec_b.data, gadras_start_peaks( spec_b, skew_type, start, fit ) }
  };

  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( spectra, 0.0, 0.0,
                                                PeakFitUtils::CoarseResolutionType::High, skew_type );
  BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, result.error_message );
  BOOST_REQUIRE_EQUAL( result.spectra.size(), 2 );
  BOOST_REQUIRE( result.skew_relation.has_value() );

  const PeakFitLM::FitPeaksResults::SkewRelation &sr = *result.skew_relation;
  BOOST_REQUIRE( sr.energy_range.has_value() );
  BOOST_CHECK_SMALL( sr.energy_range->first, 1.0E-6 );
  BOOST_CHECK_CLOSE( sr.energy_range->second, 3000.0, 1.0E-4 );

  for( size_t k = 0; k < 6; ++k )
  {
    BOOST_TEST_INFO( "k=" << k );
    BOOST_REQUIRE( sr.non_energy_dependent_skew_pars[k].has_value() );
    BOOST_CHECK( !sr.energy_dependent_skew_pars[k].has_value() );
  }

  BOOST_TEST_INFO( "low=" << sr.non_energy_dependent_skew_pars[0]->first );
  BOOST_CHECK_CLOSE( sr.non_energy_dependent_skew_pars[0]->first, truth[0], 3.0 );
  BOOST_TEST_INFO( "high=" << sr.non_energy_dependent_skew_pars[1]->first );
  BOOST_CHECK_CLOSE( sr.non_energy_dependent_skew_pars[1]->first, truth[1], 5.0 );
  BOOST_TEST_INFO( "low power=" << sr.non_energy_dependent_skew_pars[2]->first );
  BOOST_CHECK_SMALL( sr.non_energy_dependent_skew_pars[2]->first - truth[2], 0.03 );

  const GadrasSyntheticSpectrum * const specs[2] = { &spec_a, &spec_b };
  for( size_t s = 0; s < 2; ++s )
  {
    const PeakFitLM::FitPeaksResults &spec_result = result.spectra[s];
    BOOST_CHECK( spec_result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
    BOOST_CHECK( !spec_result.skew_relation.has_value() );
    BOOST_REQUIRE_EQUAL( spec_result.fit_peaks.size(), specs[s]->means.size() );
    for( size_t i = 0; i < spec_result.fit_peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &p = spec_result.fit_peaks[i];
      BOOST_TEST_INFO( "spectrum " << s << ", peak " << i );
      BOOST_CHECK( p->skewType() == skew_type );
      BOOST_CHECK_SMALL( p->mean() - specs[s]->means[i], 0.05 );
      BOOST_CHECK_CLOSE( p->peakArea(), specs[s]->amps[i], 1.0 );
      BOOST_CHECK_EQUAL( p->coefficient( PeakDef::SkewPar0 ), sr.non_energy_dependent_skew_pars[0]->first );
    }
  }//for( loop over spectra )
}//test_fit_spectra_gadras_two_spectra


// The same spectrum, with the very same peak objects (so continua), given twice: nothing is merged, or
//  culled as a "duplicate", across spectra, and the fit is the single-spectrum one.
BOOST_AUTO_TEST_CASE( test_fit_spectra_same_peaks_twice )
{
  const double truth[6] = { 8.0, 2.0, 0.3, 0.0, 0.0, 0.0 };
  const GadrasSyntheticSpectrum spec = make_gadras_spectrum( truth );
  const PeakDef::SkewType skew_type = PeakDef::SkewType::GadrasGeneric;
  const double start[6] = { 3.0, 1.0, 0.3, 0.0, 0.0, 0.0 };
  const bool fit[6] = { true, true, false, false, false, false };
  const vector<shared_ptr<const PeakDef>> peaks = gadras_start_peaks( spec, skew_type, start, fit );

  const PeakFitLM::MultiSpectrumFitResults single = PeakFitLM::fit_peaks_in_spectra_LM( { {spec.data, peaks} },
                                0.0, 0.0, PeakFitUtils::CoarseResolutionType::High, skew_type );
  const PeakFitLM::MultiSpectrumFitResults twice = PeakFitLM::fit_peaks_in_spectra_LM(
                                { {spec.data, peaks}, {spec.data, peaks} },
                                0.0, 0.0, PeakFitUtils::CoarseResolutionType::High, skew_type );

  BOOST_REQUIRE( single.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
  BOOST_REQUIRE_MESSAGE( twice.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, twice.error_message );
  BOOST_REQUIRE_EQUAL( twice.spectra.size(), 2 );
  BOOST_REQUIRE( single.skew_relation.has_value() && twice.skew_relation.has_value() );

  for( size_t k = 0; k < 2; ++k )
    BOOST_CHECK_CLOSE( twice.skew_relation->non_energy_dependent_skew_pars[k]->first,
                       single.skew_relation->non_energy_dependent_skew_pars[k]->first, 0.1 );

  for( const PeakFitLM::FitPeaksResults &spec_result : twice.spectra )
  {
    BOOST_REQUIRE_EQUAL( spec_result.fit_peaks.size(), peaks.size() );
    BOOST_CHECK( spec_result.lost_peaks.empty() );
    for( size_t i = 0; i < peaks.size(); ++i )
      BOOST_CHECK_CLOSE( spec_result.fit_peaks[i]->peakArea(), single.spectra[0].fit_peaks[i]->peakArea(), 0.1 );
  }

  // The input peaks are untouched, and the spectra's results are distinct ROIs
  BOOST_CHECK( twice.spectra[0].fit_peaks[0]->continuum() != twice.spectra[1].fit_peaks[0]->continuum() );
  BOOST_CHECK( twice.spectra[0].fit_peaks[0]->continuum() != peaks[0]->continuum() );
}//test_fit_spectra_same_peaks_twice


// An energy-dependent (Bortel) skew, where each spectrum alone spans too little energy (< 100 keV) to fit
//  the energy dependence, but the two together do.
BOOST_AUTO_TEST_CASE( test_fit_spectra_energy_dependence_across_spectra )
{
  const double skew_at_0 = 0.3, skew_slope = 0.0006;  // Bortel skew of 0.36 at 100 keV, 0.9 at 1000 keV
  const vector<double> means_a = { 100.0, 140.0, 185.0 }, means_b = { 900.0, 950.0, 1000.0 };
  const shared_ptr<SpecUtils::Measurement> data_a = make_bortel_spectrum( means_a, 400.0f, skew_at_0, skew_slope );
  const shared_ptr<SpecUtils::Measurement> data_b = make_bortel_spectrum( means_b, 3000.0f, skew_at_0, skew_slope );
  const PeakDef::SkewType skew_type = PeakDef::SkewType::Bortel;
  const PeakFitUtils::CoarseResolutionType res_type = PeakFitUtils::CoarseResolutionType::High;

  // Alone, a spectrum's ROIs share one skew value
  const PeakFitLM::MultiSpectrumFitResults only_a = PeakFitLM::fit_peaks_in_spectra_LM(
                                  { {data_a, bortel_start_peaks( means_a )} }, 0.0, 0.0, res_type, skew_type );
  BOOST_REQUIRE_MESSAGE( only_a.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, only_a.error_message );
  BOOST_REQUIRE( only_a.skew_relation.has_value() );
  BOOST_CHECK( !only_a.skew_relation->energy_dependent_skew_pars[0].has_value() );
  BOOST_CHECK( only_a.skew_relation->non_energy_dependent_skew_pars[0].has_value() );

  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM(
                                  { {data_a, bortel_start_peaks( means_a )}, {data_b, bortel_start_peaks( means_b )} },
                                  0.0, 0.0, res_type, skew_type );
  BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, result.error_message );
  BOOST_REQUIRE( result.skew_relation.has_value() );

  const PeakFitLM::FitPeaksResults::SkewRelation &sr = *result.skew_relation;
  BOOST_REQUIRE( sr.energy_dependent_skew_pars[0].has_value() );
  BOOST_REQUIRE( sr.energy_range.has_value() );
  BOOST_CHECK_SMALL( sr.energy_range->first, 1.0E-6 );
  BOOST_CHECK_CLOSE( sr.energy_range->second, 3000.0, 1.0E-4 );

  for( const double energy : { 100.0, 185.0, 900.0, 1000.0 } )
  {
    const optional<double> value = sr.value_at( 0, energy );
    BOOST_REQUIRE( value.has_value() );
    BOOST_TEST_INFO( "energy=" << energy << ", fit skew=" << *value );
    BOOST_CHECK_CLOSE( *value, skew_at_0 + skew_slope*energy, 3.0 );
  }

  const vector<double> * const means[2] = { &means_a, &means_b };
  for( size_t s = 0; s < 2; ++s )
  {
    BOOST_REQUIRE_EQUAL( result.spectra[s].fit_peaks.size(), means[s]->size() );
    for( size_t i = 0; i < means[s]->size(); ++i )
    {
      const shared_ptr<const PeakDef> &p = result.spectra[s].fit_peaks[i];
      BOOST_TEST_INFO( "spectrum " << s << ", peak at " << (*means[s])[i] );
      BOOST_CHECK_SMALL( p->mean() - (*means[s])[i], 0.05 );
      BOOST_CHECK_CLOSE( p->peakArea(), 5.0E4, 1.0 );
    }
  }//for( loop over spectra )
}//test_fit_spectra_energy_dependence_across_spectra


// A joint fit whose energy-dependent skew is exactly degenerate: one peak, given in two spectra with ROIs
//  of the same center, so its skew anchors are determined only in the one combination that gives the
//  skew there (the ROIs span over 100 keV, so the dependence is fit).  The fit still succeeds with
//  finite uncertainties, and the two copies of the peak agree.  (This is the covariance's null-space
//  case; developer-check builds also compare that covariance to Ceres' dense SVD.)
BOOST_AUTO_TEST_CASE( test_fit_spectra_degenerate_skew_anchors )
{
  const double mean = 661.66, sigma = (1.0 + 0.0012*mean) / 2.35482;
  const double skew_at_0 = 0.3, skew_slope = 0.0006;
  const shared_ptr<SpecUtils::Measurement> data = make_bortel_spectrum( { mean }, 3000.0f, skew_at_0, skew_slope );

  vector<PeakFitLM::SpectrumPeaks> spectra;
  for( const double half_width : { 60.0, 20.0 } )
  {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::OffsetType::Linear );
    cont->setRange( mean - half_width, mean + half_width );
    auto peak = make_shared<PeakDef>( mean + 0.1*sigma, 1.05*sigma, 4.0E4 );
    peak->setContinuum( cont );
    spectra.push_back( { data, { peak } } );
  }

  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( spectra, 0.0, 0.0,
                                   PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::Bortel );
  BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, result.error_message );
  BOOST_REQUIRE( result.skew_relation.has_value() );
  BOOST_REQUIRE( result.skew_relation->energy_dependent_skew_pars[0].has_value() );
  BOOST_REQUIRE_EQUAL( result.spectra.size(), 2 );

  const optional<double> skew = result.skew_relation->value_at( 0, mean );
  BOOST_REQUIRE( skew.has_value() );
  BOOST_CHECK_CLOSE( *skew, skew_at_0 + skew_slope*mean, 3.0 );

  for( const PeakFitLM::FitPeaksResults &spec_result : result.spectra )
  {
    BOOST_REQUIRE_EQUAL( spec_result.fit_peaks.size(), 1 );
    const shared_ptr<const PeakDef> &p = spec_result.fit_peaks[0];
    BOOST_CHECK_SMALL( p->mean() - mean, 0.05 );
    BOOST_CHECK_CLOSE( p->peakArea(), 5.0E4, 1.0 );
    BOOST_CHECK_CLOSE( p->coefficient( PeakDef::SkewPar0 ), *skew, 1.0E-6 );

    // The skew at the peak is determined, though its anchors are not
    const double skew_uncert = p->uncertainty( PeakDef::SkewPar0 );
    BOOST_CHECK( std::isfinite( skew_uncert ) && (skew_uncert > 0.0) && (skew_uncert < 0.1*(*skew)) );
    BOOST_CHECK( std::isfinite( p->amplitudeUncert() ) && (p->amplitudeUncert() > 0.0)
                 && (p->amplitudeUncert() < 0.05*p->amplitude()) );
    BOOST_CHECK( std::isfinite( p->meanUncert() ) && (p->meanUncert() > 0.0) && (p->meanUncert() < sigma) );
  }//for( loop over spectra )
}//test_fit_spectra_degenerate_skew_anchors


namespace
{
  /** A noise-free synthetic spectrum of peaks of `skew_type` (one skew value, linear in energy:
   `skew_at_0 + skew_slope*energy`), 5E4 counts each, on a flat background of 20 counts a channel. */
  shared_ptr<SpecUtils::Measurement> make_skewed_spectrum( const vector<double> &means,
                                                           const PeakDef::SkewType skew_type,
                                                           const double skew_at_0, const double skew_slope )
  {
    const size_t num_channels = 8192;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( num_channels, {0.0f, 3000.0f / num_channels}, {} );

    const shared_ptr<const vector<float>> energies = cal->channel_energies();
    vector<double> counts( num_channels, 20.0 );
    for( const double mean : means )
    {
      PeakDef peak( mean, (1.0 + 0.0012*mean) / 2.35482, 5.0E4 );
      peak.setSkewType( skew_type );
      peak.set_coefficient( skew_at_0 + skew_slope*mean, PeakDef::SkewPar0 );
      peak.gauss_integral( energies->data(), counts.data(), num_channels );
    }

    auto data = make_shared<SpecUtils::Measurement>();
    data->set_gamma_counts( make_shared<vector<float>>( counts.begin(), counts.end() ), 600.0f, 600.0f );
    data->set_energy_calibration( cal );
    return data;
  }//make_skewed_spectrum(...)


  /** Starting peaks, one ROI each (+-6 FWHM), off the truth by 0.1 sigma in mean, 5 % in width, and 20 %
   in area, of `skew_type` with its first skew value at `skew_start`, fit. */
  vector<shared_ptr<const PeakDef>> skewed_start_peaks( const vector<double> &means,
                                                        const PeakDef::SkewType skew_type, const double skew_start )
  {
    vector<shared_ptr<const PeakDef>> peaks;
    for( const double mean : means )
    {
      const double sigma = (1.0 + 0.0012*mean) / 2.35482;
      auto cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::Linear );
      cont->setRange( mean - 6.0*2.35482*sigma, mean + 6.0*2.35482*sigma );

      auto peak = make_shared<PeakDef>( mean + 0.1*sigma, 1.05*sigma, 6.0E4 );
      peak->setContinuum( cont );
      peak->setSkewType( skew_type );
      peak->set_coefficient( skew_start, PeakDef::SkewPar0 );
      peak->setFitFor( PeakDef::SkewPar0, true );
      peaks.push_back( peak );
    }
    return peaks;
  }//skewed_start_peaks(...)
}//namespace


// A joint refinement (`SmallRefinementOnly`, as Make Detector Response and the skew tool fit) whose shared
//  skew starts on the limit of its range, far from the truth: the skew is not confined to a window
//  about its start, and the parameter pressed against its bound does not stall the fit.  (With the
//  skew windowed, and without the active set, this fit ended at 1.02/1.11, its peaks' chi2/dof
//  summing to ~170.)
BOOST_AUTO_TEST_CASE( test_fit_spectra_skew_starting_on_its_limit )
{
  const vector<double> means{ 122.06, 344.28, 778.9, 1408.0, 2614.5 };
  const double skew_at_0 = 1.2, skew_slope = 0.0004;
  const shared_ptr<SpecUtils::Measurement> data
                  = make_skewed_spectrum( means, PeakDef::SkewType::GaussExp, skew_at_0, skew_slope );

  double lower = 0.0, upper = 0.0, start = 0.0, step = 0.0;
  BOOST_REQUIRE( PeakDef::skew_parameter_range( PeakDef::SkewType::GaussExp, PeakDef::SkewPar0, lower, upper, start, step ) );

  const vector<PeakFitLM::SpectrumPeaks> spectra{ { data, skewed_start_peaks( means, PeakDef::SkewType::GaussExp, lower ) } };
  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( spectra, 0.0, 0.0,
                                   PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::GaussExp,
                                   PeakFitLM::SmallRefinementOnly );
  BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, result.error_message );
  BOOST_REQUIRE( result.skew_relation.has_value() );
  BOOST_REQUIRE_EQUAL( result.spectra.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.spectra[0].fit_peaks.size(), means.size() );

  for( size_t i = 0; i < means.size(); ++i )
  {
    const shared_ptr<const PeakDef> &p = result.spectra[0].fit_peaks[i];
    const optional<double> skew = result.skew_relation->value_at( 0, p->mean() );
    BOOST_REQUIRE( skew.has_value() );
    BOOST_CHECK_CLOSE( *skew, skew_at_0 + skew_slope*means[i], 3.0 );
    BOOST_CHECK_CLOSE( p->peakArea(), 5.0E4, 1.0 );
    BOOST_CHECK_SMALL( p->mean() - means[i], 0.02 );
    BOOST_CHECK_LT( p->chi2dof(), 0.5 );
  }//for( loop over peaks )
}//test_fit_spectra_skew_starting_on_its_limit


namespace
{
  /** The skew values, of a shape with ExGauss tails, that `make_exgauss_spectrum(...)` gives a peak: the
   tails are as many sigma long at all energies (so are linear in energy, as sigma is).
   */
  vector<double> exgauss_skew( const PeakDef::SkewType type, const double mean )
  {
    const double sigma = (1.0 + 0.0012*mean) / 2.35482;
    switch( type )
    {
      case PeakDef::Bortel:          return { 1.0*sigma };
      case PeakDef::GaussPlusBortel: return { 0.6, 1.2*sigma };
      case PeakDef::DoubleBortel:    return { 0.3*sigma, 1.2*sigma, 0.3 };
      default: break;
    }
    BOOST_REQUIRE( false );
    return {};
  }//exgauss_skew(...)


  /** Noise-free, like `make_skewed_spectrum(...)`, but with the skew of `exgauss_skew(...)`. */
  shared_ptr<SpecUtils::Measurement> make_exgauss_spectrum( const vector<double> &means, const PeakDef::SkewType type )
  {
    const shared_ptr<SpecUtils::Measurement> data = make_skewed_spectrum( {}, PeakDef::NoSkew, 0.0, 0.0 );
    vector<double> counts( begin(*data->gamma_counts()), end(*data->gamma_counts()) );
    for( const double mean : means )
    {
      PeakDef peak( mean, (1.0 + 0.0012*mean) / 2.35482, 5.0E4 );
      peak.setSkewType( type );
      const vector<double> skew = exgauss_skew( type, mean );
      for( size_t i = 0; i < skew.size(); ++i )
        peak.set_coefficient( skew[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
      peak.gauss_integral( data->channel_energies()->data(), counts.data(), counts.size() );
    }
    data->set_gamma_counts( make_shared<vector<float>>( begin(counts), end(counts) ), 600.0f, 600.0f );
    return data;
  }//make_exgauss_spectrum(...)


  /** The peaks of `make_exgauss_spectrum(...)`, fit as Gaussians; those closer than 10 keV share a ROI. */
  vector<shared_ptr<const PeakDef>> gaussian_fits( const vector<double> &means,
                                                   const shared_ptr<SpecUtils::Measurement> &data )
  {
    vector<shared_ptr<const PeakDef>> answer;
    for( size_t i = 0; i < means.size(); )
    {
      size_t last = i;
      while( ((last + 1) < means.size()) && ((means[last + 1] - means[last]) < 10.0) )
        ++last;

      auto cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::Linear );
      cont->setRange( means[i] - 6.0*(1.0 + 0.0012*means[i]), means[last] + 3.0*(1.0 + 0.0012*means[last]) );

      vector<shared_ptr<const PeakDef>> roi;
      for( ; i <= last; ++i )
      {
        auto peak = make_shared<PeakDef>( means[i], (1.0 + 0.0012*means[i]) / 2.35482, 5.0E4 );
        peak->setContinuum( cont );
        peak->setUserLabel( std::to_string( means[i] ) );
        roi.push_back( peak );
      }

      const vector<shared_ptr<const PeakDef>> fit
               = PeakFitLM::fit_peaks_in_roi_LM( roi, data, PeakFitUtils::CoarseResolutionType::High );
      BOOST_REQUIRE_EQUAL( fit.size(), roi.size() );
      answer.insert( end(answer), begin(fit), end(fit) );
    }//for( loop over ROIs )

    return answer;
  }//gaussian_fits(...)
}//namespace


// One shared skew fit to peaks that were fit as Gaussians gets all the way to an ExGauss tail, though the
//  peaks' means have about a sigma to go, and are only refined: what is refined is where the peaks are
//  seen to be.
BOOST_AUTO_TEST_CASE( test_shared_skew_exgauss_from_gaussian_fits )
{
  const vector<double> means{ 122.06, 344.28, 778.9, 1112.0, 1115.6, 1408.0, 2614.5 };
  const PeakFitUtils::CoarseResolutionType hpge = PeakFitUtils::CoarseResolutionType::High;

  for( const PeakDef::SkewType type : { PeakDef::Bortel, PeakDef::GaussPlusBortel, PeakDef::DoubleBortel } )
  {
    BOOST_TEST_CONTEXT( PeakDef::to_string( type ) )
    {
      const shared_ptr<SpecUtils::Measurement> data = make_exgauss_spectrum( means, type );
      const vector<shared_ptr<const PeakDef>> start = gaussian_fits( means, data );

      const PeakFitLM::SharedSkewFitResults result
                  = PeakFitLM::fit_shared_skew_LM( { { data, start } }, hpge, type, means.front(), means.back() );
      BOOST_REQUIRE_MESSAGE( result.fit.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
                             result.fit.error_message );
      BOOST_CHECK( result.converged );

      const size_t num_skew = PeakDef::num_skew_parameters( type );
      const vector<double> lower_skew = exgauss_skew( type, means.front() );
      const vector<double> upper_skew = exgauss_skew( type, means.back() );
      BOOST_REQUIRE_EQUAL( result.skew_values.size(), num_skew );
      for( size_t i = 0; i < num_skew; ++i )
      {
        BOOST_REQUIRE( result.skew_values[i].has_value() );
        BOOST_CHECK_CLOSE( result.skew_values[i]->first, lower_skew[i], 3.0 );
        BOOST_CHECK_CLOSE( result.skew_values[i]->second, upper_skew[i], 3.0 );
      }

      BOOST_REQUIRE_EQUAL( result.fit.spectra.size(), 1 );
      const vector<shared_ptr<const PeakDef>> &peaks = result.fit.spectra[0].fit_peaks;
      BOOST_REQUIRE_EQUAL( peaks.size(), means.size() );
      for( size_t i = 0; i < means.size(); ++i )
      {
        const double sigma = (1.0 + 0.0012*means[i]) / 2.35482;
        BOOST_CHECK_SMALL( peaks[i]->mean() - means[i], 0.02*sigma );
        BOOST_CHECK_CLOSE( peaks[i]->sigma(), sigma, 1.5 );
        BOOST_CHECK_CLOSE( peaks[i]->amplitude(), 5.0E4, 1.0 );
        BOOST_CHECK_EQUAL( peaks[i]->userLabel(), std::to_string( means[i] ) );
      }

      // The uncertainties are those of the fit that has the means as its parameters
      const PeakFitLM::MultiSpectrumFitResults by_mean
          = PeakFitLM::fit_peaks_in_spectra_LM( { { data, peaks } }, 0.0, 0.0, hpge, type );
      BOOST_REQUIRE( by_mean.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
      BOOST_REQUIRE_EQUAL( by_mean.spectra[0].fit_peaks.size(), means.size() );
      for( size_t i = 0; i < means.size(); ++i )
      {
        const PeakDef &expected = *by_mean.spectra[0].fit_peaks[i];
        BOOST_CHECK_GT( expected.meanUncert(), 0.0 );
        BOOST_CHECK_CLOSE( peaks[i]->meanUncert(), expected.meanUncert(), 2.0 );
        BOOST_CHECK_CLOSE( peaks[i]->sigmaUncert(), expected.sigmaUncert(), 2.0 );
        BOOST_CHECK_CLOSE( peaks[i]->amplitudeUncert(), expected.amplitudeUncert(), 2.0 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over the types with ExGauss tails )
}//test_shared_skew_exgauss_from_gaussian_fits


// The means of two peaks of a ROI move by more than half the distance between them, as the peaks are given a
//  long tail; each still ends up with its own label (and source, etc), not the other's.
BOOST_AUTO_TEST_CASE( test_shared_skew_close_peaks_keep_identity )
{
  const vector<double> means{ 344.28, 1112.0, 1114.4, 2614.5 };
  const PeakDef::SkewType type = PeakDef::Bortel;
  const double tail_at_0 = 3.0/2.35482, tail_slope = 3.0*0.0012/2.35482;  //three sigma
  const shared_ptr<SpecUtils::Measurement> data = make_skewed_spectrum( means, type, tail_at_0, tail_slope );

  // Gaussians where the peaks are seen to be
  vector<shared_ptr<const PeakDef>> start;
  shared_ptr<PeakContinuum> cont;
  for( size_t i = 0; i < means.size(); ++i )
  {
    const double sigma = (1.0 + 0.0012*means[i]) / 2.35482, tail = tail_at_0 + tail_slope*means[i];
    if( !i || ((means[i] - means[i-1]) > 10.0) )
    {
      cont = make_shared<PeakContinuum>();
      cont->setType( PeakContinuum::OffsetType::Linear );
      cont->setRange( means[i] - 20.0*sigma, means[i] + 10.0*sigma );
    }
    auto peak = make_shared<PeakDef>( means[i] - PeakDists::half_max_mean_offset( type, &tail, sigma ),
                                      1.5*sigma, 5.0E4 );
    peak->setContinuum( cont );
    peak->setUserLabel( std::to_string( means[i] ) );
    start.push_back( peak );
  }//for( loop over peaks )

  // (the fit starts from a 0.5 keV tail, so the means are already that much of the way)
  BOOST_REQUIRE_GT( means[1] - start[1]->mean() - 0.5, 0.5*(means[2] - means[1]) );

  const PeakFitLM::SharedSkewFitResults result = PeakFitLM::fit_shared_skew_LM( { { data, start } },
                              PeakFitUtils::CoarseResolutionType::High, type, means.front(), means.back() );
  BOOST_REQUIRE_EQUAL( result.fit.spectra.size(), 1 );
  const vector<shared_ptr<const PeakDef>> &peaks = result.fit.spectra[0].fit_peaks;
  BOOST_REQUIRE_EQUAL( peaks.size(), means.size() );
  for( size_t i = 0; i < means.size(); ++i )
  {
    BOOST_CHECK_SMALL( peaks[i]->mean() - means[i], 0.02 );
    BOOST_CHECK_CLOSE( peaks[i]->amplitude(), 5.0E4, 1.0 );
    BOOST_CHECK_EQUAL( peaks[i]->userLabel(), std::to_string( means[i] ) );
  }
}//test_shared_skew_close_peaks_keep_identity


// DoubleBortel's shape does not change with the second tail's extra length, nor with its share of the area,
//  where both are zero (so neither do the - correct - derivatives); a joint fit must not end up there.
//  Starting with the tails longer than they are, it used to.
BOOST_AUTO_TEST_CASE( test_shared_skew_second_tail_does_not_vanish )
{
  const vector<double> means{ 122.06, 344.28, 778.9, 1112.0, 1408.0, 2614.5 };
  const PeakDef::SkewType type = PeakDef::DoubleBortel;
  const shared_ptr<SpecUtils::Measurement> data = make_exgauss_spectrum( means, type );
  const vector<shared_ptr<const PeakDef>> gaussian = gaussian_fits( means, data );

  for( const vector<double> &skew : vector<vector<double>>{ {1.0, 2.0, 0.8}, {0.3, 0.3, 0.3}, {0.5, 0.0, 0.0} } )
  {
    BOOST_TEST_CONTEXT( "Starting skew " << skew[0] << ", " << skew[1] << ", " << skew[2] )
    {
      vector<shared_ptr<const PeakDef>> start;
      for( const shared_ptr<const PeakDef> &orig : gaussian )
      {
        auto peak = make_shared<PeakDef>( *orig );
        peak->setSkewType( type );
        for( size_t i = 0; i < skew.size(); ++i )
        {
          peak->set_coefficient( skew[i], PeakDef::CoefficientType( PeakDef::SkewPar0 + i ) );
          peak->setFitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + i ), true );
        }
        PeakFitLM::keep_half_max_location( *peak, *orig );
        start.push_back( peak );
      }//for( loop over peaks )

      const PeakFitLM::SharedSkewFitResults result = PeakFitLM::fit_shared_skew_LM( { { data, start } },
                                  PeakFitUtils::CoarseResolutionType::High, type, means.front(), means.back() );
      BOOST_REQUIRE_EQUAL( result.skew_values.size(), skew.size() );
      const vector<double> lower_skew = exgauss_skew( type, means.front() );
      const vector<double> upper_skew = exgauss_skew( type, means.back() );
      for( size_t i = 0; i < skew.size(); ++i )
      {
        BOOST_REQUIRE( result.skew_values[i].has_value() );
        BOOST_CHECK_CLOSE( result.skew_values[i]->first, lower_skew[i], 3.0 );
        BOOST_CHECK_CLOSE( result.skew_values[i]->second, upper_skew[i], 3.0 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( loop over starting skews )
}//test_shared_skew_second_tail_does_not_vanish


// The skew of a single ROI is only refined by a fit, so it takes more than one to get to a long tail.
BOOST_AUTO_TEST_CASE( test_shared_skew_single_roi )
{
  const vector<double> means{ 2614.5 };
  const double tail = 2.0*(1.0 + 0.0012*means[0])/2.35482;  //two sigma, 3.5 keV
  const shared_ptr<SpecUtils::Measurement> data = make_skewed_spectrum( means, PeakDef::Bortel, tail, 0.0 );

  const PeakFitLM::SharedSkewFitResults result
      = PeakFitLM::fit_shared_skew_LM( { { data, gaussian_fits( means, data ) } },
                                       PeakFitUtils::CoarseResolutionType::High, PeakDef::Bortel, 0.0, 3000.0 );
  BOOST_CHECK( result.converged );
  BOOST_REQUIRE_EQUAL( result.skew_values.size(), 1 );
  BOOST_REQUIRE( result.skew_values[0].has_value() );
  BOOST_CHECK_CLOSE( result.skew_values[0]->first, tail, 3.0 );
  BOOST_REQUIRE_EQUAL( result.fit.spectra.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.fit.spectra[0].fit_peaks.size(), 1 );
  BOOST_CHECK_CLOSE( result.fit.spectra[0].fit_peaks[0]->amplitude(), 5.0E4, 1.0 );
}//test_shared_skew_single_roi


// Peaks that come with a much longer tail than they should have are too narrow, by more than one refinement
//  can make up for.  The same goes for removing the tail: the plain Gaussians, that a skew is compared to,
//  should not depend on having fit a tail first.
BOOST_AUTO_TEST_CASE( test_shared_skew_from_too_long_tail )
{
  const vector<double> means{ 122.06, 344.28, 778.9, 1112.0, 1408.0, 2614.5 };
  const PeakFitUtils::CoarseResolutionType hpge = PeakFitUtils::CoarseResolutionType::High;
  const auto tail_of = []( const double num_sigma, const double mean ) -> double {
    return num_sigma*(1.0 + 0.0012*mean)/2.35482;
  };

  // A tail of 0.3 sigma, but the peaks were fit with one of 1.5 sigma
  const shared_ptr<SpecUtils::Measurement> short_tail
                          = make_skewed_spectrum( means, PeakDef::Bortel, tail_of( 0.3, 0.0 ), 0.3*0.0012/2.35482 );
  vector<shared_ptr<const PeakDef>> start;
  for( const shared_ptr<const PeakDef> &orig : gaussian_fits( means, short_tail ) )
  {
    auto peak = make_shared<PeakDef>( *orig );
    peak->setSkewType( PeakDef::Bortel );
    peak->set_coefficient( tail_of( 1.5, orig->mean() ), PeakDef::SkewPar0 );
    peak->setFitFor( PeakDef::SkewPar0, false );
    const vector<shared_ptr<const PeakDef>> fit = PeakFitLM::fit_peaks_in_roi_LM( { peak }, short_tail, hpge );
    BOOST_REQUIRE_EQUAL( fit.size(), 1 );
    BOOST_REQUIRE_LT( 1.2*fit[0]->sigma(), orig->sigma() );
    peak = make_shared<PeakDef>( *fit[0] );
    peak->setFitFor( PeakDef::SkewPar0, true );
    start.push_back( peak );
  }//for( loop over peaks )

  const PeakFitLM::SharedSkewFitResults result = PeakFitLM::fit_shared_skew_LM( { { short_tail, start } }, hpge,
                                                              PeakDef::Bortel, means.front(), means.back() );
  BOOST_CHECK( result.converged );
  BOOST_REQUIRE_EQUAL( result.skew_values.size(), 1 );
  BOOST_REQUIRE( result.skew_values[0].has_value() );
  BOOST_CHECK_CLOSE( result.skew_values[0]->first, tail_of( 0.3, means.front() ), 5.0 );
  BOOST_CHECK_CLOSE( result.skew_values[0]->second, tail_of( 0.3, means.back() ), 5.0 );

  // Plain Gaussians, from the peaks of an ExGauss fit
  const shared_ptr<SpecUtils::Measurement> long_tail
                          = make_skewed_spectrum( means, PeakDef::Bortel, tail_of( 1.5, 0.0 ), 1.5*0.0012/2.35482 );
  const auto fit_from = [&]( const PeakDef::SkewType type, const vector<shared_ptr<const PeakDef>> &peaks ) {
    const PeakFitLM::SharedSkewFitResults answer
          = PeakFitLM::fit_shared_skew_LM( { { long_tail, peaks } }, hpge, type, means.front(), means.back() );
    BOOST_CHECK( answer.converged );
    BOOST_REQUIRE_EQUAL( answer.fit.spectra.size(), 1 );
    BOOST_REQUIRE_EQUAL( answer.fit.spectra[0].fit_peaks.size(), means.size() );
    return answer.fit.spectra[0].fit_peaks;
  };//fit_from lambda

  const vector<shared_ptr<const PeakDef>> gaussian = gaussian_fits( means, long_tail );
  vector<shared_ptr<const PeakDef>> without_tail;
  for( const shared_ptr<const PeakDef> &with_tail : fit_from( PeakDef::Bortel, gaussian ) )
  {
    auto peak = make_shared<PeakDef>( *with_tail );
    peak->setSkewType( PeakDef::NoSkew );
    PeakFitLM::keep_half_max_location( *peak, *with_tail );
    without_tail.push_back( peak );
  }

  const double expected = chi2_for_region( fit_from( PeakDef::NoSkew, gaussian ), long_tail, 0, 0 );
  BOOST_CHECK_CLOSE( chi2_for_region( fit_from( PeakDef::NoSkew, without_tail ), long_tail, 0, 0 ), expected, 1.0 );
}//test_shared_skew_from_too_long_tail


// A skew value that is held, but differs between the peaks, is fit with as each peak has it - not with one
//  peak's value for all of them.
BOOST_AUTO_TEST_CASE( test_fit_spectra_held_energy_dependent_skew )
{
  const vector<double> means{ 122.06, 344.28, 778.9, 1112.0, 1408.0, 2614.5 };
  const PeakDef::SkewType type = PeakDef::GaussPlusBortel;
  const shared_ptr<SpecUtils::Measurement> data = make_exgauss_spectrum( means, type );

  vector<shared_ptr<const PeakDef>> start;
  for( const shared_ptr<const PeakDef> &peak : skewed_start_peaks( means, type, 0.3 ) )
  {
    // (the skew of a ROI is the one at its center)
    const double energy = 0.5*(peak->continuum()->lowerEnergy() + peak->continuum()->upperEnergy());
    auto held = make_shared<PeakDef>( *peak );
    held->set_coefficient( exgauss_skew( type, energy )[1], PeakDef::SkewPar1 );
    held->setFitFor( PeakDef::SkewPar1, false );
    start.push_back( held );
  }

  for( const bool refine : { false, true } )
  {
    BOOST_TEST_CONTEXT( (refine ? "Small refinement" : "Full fit") )
    {
      Wt::WFlags<PeakFitLM::PeakFitLMOptions> options;
      if( refine )
        options = PeakFitLM::SmallRefinementOnly;

      const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( { { data, start } },
                                        0.0, 0.0, PeakFitUtils::CoarseResolutionType::High, type, options );
      BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success,
                             result.error_message );
      BOOST_REQUIRE_EQUAL( result.spectra.size(), 1 );
      const vector<shared_ptr<const PeakDef>> &peaks = result.spectra[0].fit_peaks;
      BOOST_REQUIRE_EQUAL( peaks.size(), means.size() );
      for( size_t i = 0; i < means.size(); ++i )
      {
        BOOST_CHECK_CLOSE( peaks[i]->coefficient( PeakDef::SkewPar1 ), start[i]->coefficient( PeakDef::SkewPar1 ), 1.0E-6 );
        BOOST_CHECK_CLOSE( peaks[i]->coefficient( PeakDef::SkewPar0 ), exgauss_skew( type, means[i] )[0], 2.0 );
        BOOST_CHECK_CLOSE( peaks[i]->amplitude(), 5.0E4, 1.0 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( const bool refine : { false, true } )
}//test_fit_spectra_held_energy_dependent_skew


// The VoigtPlusBortel exception: in a joint fit with a Bortel skew, an x-ray peak given as VoigtPlusBortel
//  is fit - not just reported - as VoigtPlusBortel, its Lorentzian width and R held, its tail the shared
//  (energy dependent) one.  (Until 2026-11 it was fit as a Bortel peak, then relabelled: its area here
//  came out ~5 % low, and the shape reported was not the one fit.)
BOOST_AUTO_TEST_CASE( test_fit_spectra_voigt_exception )
{
  const vector<double> gamma_means{ 122.06, 344.28, 778.9, 1408.0 };
  const double xray_mean = 98.44, gamma_lor = 0.15, mix_r = 0.2;
  const double tau_at_0 = 0.3, tau_slope = 0.0002;

  shared_ptr<SpecUtils::Measurement> data = make_skewed_spectrum( gamma_means, PeakDef::SkewType::Bortel,
                                                                  tau_at_0, tau_slope );
  {// Add the x-ray
    const shared_ptr<const vector<float>> energies = data->channel_energies();
    vector<double> counts( begin(*data->gamma_counts()), end(*data->gamma_counts()) );
    PeakDef xray( xray_mean, (1.0 + 0.0012*xray_mean) / 2.35482, 5.0E4 );
    xray.setSkewType( PeakDef::SkewType::VoigtPlusBortel );
    xray.set_coefficient( gamma_lor, PeakDef::SkewPar0 );
    xray.set_coefficient( mix_r, PeakDef::SkewPar1 );
    xray.set_coefficient( tau_at_0 + tau_slope*xray_mean, PeakDef::SkewPar2 );
    xray.gauss_integral( energies->data(), counts.data(), counts.size() );
    data->set_gamma_counts( make_shared<vector<float>>( counts.begin(), counts.end() ), 600.0f, 600.0f );
  }

  vector<shared_ptr<const PeakDef>> start = skewed_start_peaks( gamma_means, PeakDef::SkewType::Bortel, 0.5 );
  {
    const shared_ptr<const PeakDef> one = skewed_start_peaks( { xray_mean }, PeakDef::SkewType::Bortel, 0.5 ).front();
    auto xray = make_shared<PeakDef>( *one );
    xray->setSkewType( PeakDef::SkewType::VoigtPlusBortel );
    xray->set_coefficient( gamma_lor, PeakDef::SkewPar0 );
    xray->set_coefficient( mix_r, PeakDef::SkewPar1 );
    xray->set_coefficient( 0.5, PeakDef::SkewPar2 );
    start.insert( begin(start), xray );
  }

  const vector<PeakFitLM::SpectrumPeaks> spectra{ { data, start } };
  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( spectra, 0.0, 0.0,
                                   PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::Bortel );
  BOOST_REQUIRE_MESSAGE( result.status == PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success, result.error_message );
  BOOST_REQUIRE( result.skew_relation.has_value() );
  BOOST_REQUIRE_EQUAL( result.spectra.size(), 1 );
  BOOST_REQUIRE_EQUAL( result.spectra[0].fit_peaks.size(), gamma_means.size() + 1 );

  for( const shared_ptr<const PeakDef> &p : result.spectra[0].fit_peaks )
  {
    BOOST_CHECK_CLOSE( p->peakArea(), 5.0E4, 1.0 );
    BOOST_CHECK_LT( p->chi2dof(), 0.5 );

    const optional<double> tau = result.skew_relation->value_at( 0, p->mean() );
    BOOST_REQUIRE( tau.has_value() );
    BOOST_CHECK_CLOSE( *tau, tau_at_0 + tau_slope*p->mean(), 3.0 );

    if( fabs( p->mean() - xray_mean ) < 1.0 )
    {
      BOOST_REQUIRE( p->skewType() == PeakDef::SkewType::VoigtPlusBortel );
      BOOST_CHECK_CLOSE( p->coefficient( PeakDef::SkewPar0 ), gamma_lor, 1.0E-9 );
      BOOST_CHECK_CLOSE( p->coefficient( PeakDef::SkewPar1 ), mix_r, 1.0E-9 );
      // The tail reported is the shared one at this peak (the ROI's centre), not at the lower end of the
      //  spectrum
      BOOST_CHECK_CLOSE( p->coefficient( PeakDef::SkewPar2 ), *tau, 1.0E-4 );
    }else
    {
      BOOST_CHECK( p->skewType() == PeakDef::SkewType::Bortel );
    }
  }//for( loop over the fit peaks )
}//test_fit_spectra_voigt_exception


// A joint fit that is cancelled before it starts says so, rather than returning peaks.
BOOST_AUTO_TEST_CASE( test_fit_spectra_cancelled )
{
  const vector<double> means{ 344.28, 1408.0 };
  const shared_ptr<SpecUtils::Measurement> data
                  = make_skewed_spectrum( means, PeakDef::SkewType::GaussExp, 1.2, 0.0004 );
  const vector<PeakFitLM::SpectrumPeaks> spectra{ { data, skewed_start_peaks( means, PeakDef::SkewType::GaussExp, 1.0 ) } };

  const auto cancel = make_shared<std::atomic<bool>>( true );
  const PeakFitLM::MultiSpectrumFitResults result = PeakFitLM::fit_peaks_in_spectra_LM( spectra, 0.0, 0.0,
                                   PeakFitUtils::CoarseResolutionType::High, PeakDef::SkewType::GaussExp,
                                   PeakFitLM::SmallRefinementOnly, {}, cancel );
  BOOST_CHECK( result.status != PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success );
  BOOST_CHECK( result.spectra.empty() );
  BOOST_CHECK( !result.skew_relation.has_value() );
}//test_fit_spectra_cancelled


BOOST_AUTO_TEST_CASE( test_skew_relation_value_at )
{
  PeakFitLM::FitPeaksResults::SkewRelation sr;
  sr.skew_type = PeakDef::SkewType::DoubleBortel;
  sr.energy_range = make_pair( 50.0, 2950.0 );
  sr.energy_dependent_skew_pars[0] = make_pair( 0.1, 0.7 );
  sr.non_energy_dependent_skew_pars[1] = make_pair( 2.5, 0.1 );

  // Exact at the anchors, linear between, and beyond
  BOOST_CHECK_EQUAL( sr.value_at( 0, 50.0 ).value(), 0.1 );
  BOOST_CHECK_EQUAL( sr.value_at( 0, 2950.0 ).value(), 0.7 );
  BOOST_CHECK_CLOSE( sr.value_at( 0, 1500.0 ).value(), 0.4, 1.0E-9 );
  BOOST_CHECK_CLOSE( sr.value_at( 0, 5850.0 ).value(), 1.3, 1.0E-9 );

  // Energy-independent values are the same everywhere
  BOOST_CHECK_EQUAL( sr.value_at( 1, 50.0 ).value(), 2.5 );
  BOOST_CHECK_EQUAL( sr.value_at( 1, 1000.0 ).value(), 2.5 );

  // Parameters not fit, or out of range
  BOOST_CHECK( !sr.value_at( 2, 100.0 ).has_value() );
  BOOST_CHECK( !sr.value_at( 6, 100.0 ).has_value() );
}//test_skew_relation_value_at


// A peak that has just been made (e.g., from a click on the spectrum) has no skew values yet: its
//  skew coefficients are all zero, and marked to be fit.  For the Bortel family that is exactly a pure
//  Gaussian.  A fit has to be able to find the tail from there: for Double Bortel the starting values
//  are moved off of zero (where neither second-tail parameter changes the shape), and for Bortel the
//  derivative with respect to tau is not zero at tau = 0.
BOOST_AUTO_TEST_CASE( test_new_peak_fits_skew )
{
  set_data_dir();

  const double true_tau = 1.2;  //keV
  const vector<double> means{ 661.66 };
  const shared_ptr<SpecUtils::Measurement> data = make_bortel_spectrum( means, 3000.0f, true_tau, 0.0 );

  // Every one of these can describe a Bortel-tailed peak.
  for( const PeakDef::SkewType skew_type : { PeakDef::SkewType::Bortel, PeakDef::SkewType::GaussPlusBortel,
                                              PeakDef::SkewType::DoubleBortel, PeakDef::SkewType::VoigtPlusBortel } )
  {
    BOOST_TEST_CONTEXT( "Skew type " << PeakDef::to_string( skew_type ) )
    {
      auto peak = make_shared<PeakDef>( *bortel_start_peaks( means ).front() );
      peak->setSkewType( skew_type );  // coefficients left as a new peak has them: zero, and fit for
      for( size_t i = 0; i < PeakDef::num_skew_parameters( skew_type ); ++i )
      {
        const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::SkewPar0 + i );
        BOOST_REQUIRE_EQUAL( peak->coefficient( ct ), 0.0 );
        BOOST_REQUIRE( peak->fitFor( ct ) );
      }

      vector<shared_ptr<const PeakDef>> fit;
      BOOST_REQUIRE_NO_THROW( fit = PeakFitLM::fit_peaks_in_roi_LM( { peak }, data,
                                               PeakFitUtils::CoarseResolutionType::High, {} ) );
      BOOST_REQUIRE_EQUAL( fit.size(), 1 );

      // The spectrum has no noise, so a fit that finds the tail has a chi2 of about zero; a Gaussian
      //  fit to this peak has a chi2/dof in the hundreds.
      BOOST_CHECK_MESSAGE( fit[0]->chi2dof() < 1.0, "chi2/dof = " << fit[0]->chi2dof()
                           << ", so the tail was not fit (area " << fit[0]->amplitude() << ")" );
      BOOST_CHECK_CLOSE( fit[0]->amplitude(), 5.0E4, 1.0 );

      if( skew_type == PeakDef::SkewType::Bortel )
        BOOST_CHECK_CLOSE( fit[0]->coefficient( PeakDef::SkewPar0 ), true_tau, 2.0 );
    }
  }//for( loop over skew types )


  // And as a click on the spectrum gets fit, with the preferences asking for a Bortel skew
  {
    auto prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = PeakFitUtils::CoarseResolutionType::High;
    prefs->m_peak_skew_type = PeakDef::SkewType::Bortel;

    const double sigma = (1.0 + 0.0012*means[0]) / 2.35482;
    vector<shared_ptr<const PeakDef>> fit;
    PeakFitLM::fit_peak_for_user_click_LM( fit, data, {}, means[0] + 0.1*sigma, 1.05*sigma, 4.0E4,
                                           static_cast<float>( means[0] - 15.0*sigma ),
                                           static_cast<float>( means[0] + 15.0*sigma ),
                                           PeakContinuum::Linear, prefs, nullptr );
    BOOST_REQUIRE_EQUAL( fit.size(), 1 );
    BOOST_CHECK( fit[0]->skewType() == PeakDef::SkewType::Bortel );
    BOOST_CHECK_CLOSE( fit[0]->coefficient( PeakDef::SkewPar0 ), true_tau, 2.0 );
    BOOST_CHECK_CLOSE( fit[0]->amplitude(), 5.0E4, 1.0 );
  }
}//test_new_peak_fits_skew


// No peak amplitude may be negative in a ROI where a peak's mean or width is fit, unless
//  `AllowNegativeAmplitudes` is given; with every shape fixed, amplitudes are plain linear estimates
//  and may be.  A noise-free spectrum with a dip where a second peak is placed shows all three.
BOOST_AUTO_TEST_CASE( test_nonneg_amplitude_gating )
{
  set_data_dir();

  const size_t num_channels = 400;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channels, {500.0f, 0.25f}, {} );
  const shared_ptr<const vector<float>> energies = cal->channel_energies();

  const double sigma = 0.8, dip_mean = 548.0, dip_area = -500.0;
  vector<double> counts( num_channels, 200.0 );
  PeakDef( 540.0, sigma, 2.0E4 ).gauss_integral( energies->data(), counts.data(), num_channels );
  PeakDef( dip_mean, sigma, dip_area ).gauss_integral( energies->data(), counts.data(), num_channels );
  BOOST_REQUIRE( *std::min_element( begin(counts), end(counts) ) > 100.0 );

  auto data = make_shared<SpecUtils::Measurement>();
  data->set_gamma_counts( make_shared<vector<float>>( begin(counts), end(counts) ), 600.0f, 600.0f );
  data->set_energy_calibration( cal );

  // Returns the amplitude fit for the peak at the dip
  const auto dip_amplitude = [&]( const bool fit_shapes, const Wt::WFlags<PeakFitLM::PeakFitLMOptions> options ) -> double {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::OffsetType::Linear );
    cont->setRange( 530.0, 556.0 );

    vector<shared_ptr<const PeakDef>> input;
    for( const pair<double,double> &mean_amp : { pair<double,double>( 540.0, 1.9E4 ), pair<double,double>( dip_mean, 100.0 ) } )
    {
      auto peak = make_shared<PeakDef>( mean_amp.first, sigma, mean_amp.second );
      peak->setContinuum( cont );
      peak->setFitFor( PeakDef::Mean, fit_shapes );
      peak->setFitFor( PeakDef::Sigma, fit_shapes );
      input.push_back( peak );
    }

    const vector<shared_ptr<const PeakDef>> fit
      = PeakFitLM::fit_peaks_in_roi_LM( input, data, PeakFitUtils::CoarseResolutionType::High, options );
    BOOST_REQUIRE_EQUAL( fit.size(), 2 );
    const shared_ptr<const PeakDef> &at_dip = (fabs( fit[0]->mean() - dip_mean ) < fabs( fit[1]->mean() - dip_mean ))
                                              ? fit[0] : fit[1];
    return at_dip->amplitude();
  };//dip_amplitude

  Wt::WFlags<PeakFitLM::PeakFitLMOptions> allow_negative;
  allow_negative |= PeakFitLM::PeakFitLMOptions::AllowNegativeAmplitudes;

  BOOST_CHECK_EQUAL( dip_amplitude( true, {} ), 0.0 );
  BOOST_CHECK_CLOSE( dip_amplitude( true, allow_negative ), dip_area, 2.0 );
  BOOST_CHECK_CLOSE( dip_amplitude( false, {} ), dip_area, 0.1 );
  BOOST_CHECK_CLOSE( dip_amplitude( false, allow_negative ), dip_area, 0.1 );
}//test_nonneg_amplitude_gating


// A continuum whose coefficients are all pinned, stored about a reference energy outside its ROI (as
//  a ROI whose edges moved after it was fit, or one built by hand, can be): the fit moves the reference
//  into the ROI, so it must translate the pinned coefficients with it.  It once evaluated them about the
//  new reference unchanged - a different continuum, many times too high here - and drove every peak to
//  zero area.  Checks the translation itself too, for every type it applies to.
BOOST_AUTO_TEST_CASE( test_pinned_continuum_reference_outside_roi )
{
  set_data_dir();

  const size_t num_channels = 400;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channels, {500.0f, 0.25f}, {} );
  const shared_ptr<const vector<float>> energies = cal->channel_energies();

  const double roi_lower = 530.0, roi_upper = 556.0, center = 543.0, mean = 543.0, sigma = 0.8, area = 2.0E4;

  auto blank = make_shared<SpecUtils::Measurement>();
  blank->set_gamma_counts( make_shared<vector<float>>( num_channels, 0.0f ), 600.0f, 600.0f );
  blank->set_energy_calibration( cal );
  // The channels the fit uses for the ROI
  const size_t lower_channel = blank->find_gamma_channel( static_cast<float>( roi_lower ) );
  const size_t num_roi_channels = blank->find_gamma_channel( static_cast<float>( roi_upper ) ) - lower_channel + 1;

  using OT = PeakContinuum::OffsetType;
  for( const pair<OT,vector<double>> &type_coefs : vector<pair<OT,vector<double>>>{
        { OT::Constant,        { 200.0 } },
        { OT::Linear,          { 200.0, -2.0 } },
        { OT::Quadratic,       { 200.0, -2.0, 0.05 } },
        { OT::Cubic,           { 200.0, -2.0, 0.05, -0.002 } },
        { OT::FlatStepCDF,     { 200.0, 0.005 } },
        { OT::LinearStepCDF,   { 200.0, -2.0, 0.005 } },
        { OT::BiLinearStepCDF, { 200.0, -2.0, 0.005, 1.0E-4 } } } )
  {
    const OT type = type_coefs.first;
    const vector<double> &coefs = type_coefs.second;
    BOOST_TEST_CONTEXT( "Continuum " << PeakContinuum::offset_type_str( type ) )
    {
      // The true continuum, about the ROI's center, and the spectrum it and the peak make
      auto truth_cont = make_shared<PeakContinuum>();
      truth_cont->setType( type );
      truth_cont->setRange( roi_lower, roi_upper );
      truth_cont->setParameters( center, coefs, vector<double>( coefs.size(), 0.0 ) );
      auto truth_peak = make_shared<PeakDef>( mean, sigma, area );
      truth_peak->setContinuum( truth_cont );

      vector<double> truth_cont_counts( num_roi_channels, 0.0 );
      truth_cont->offset_integral( energies->data() + lower_channel, truth_cont_counts.data(), num_roi_channels,
                                   blank, vector<shared_ptr<const PeakDef>>{ truth_peak } );
      vector<double> counts( num_channels, 0.0 );
      for( size_t i = 0; i < num_roi_channels; ++i )
        counts[lower_channel + i] = truth_cont_counts[i];
      truth_peak->gauss_integral( energies->data(), counts.data(), num_channels );
      auto data = make_shared<SpecUtils::Measurement>( *blank );
      data->set_gamma_counts( make_shared<vector<float>>( begin(counts), end(counts) ), 600.0f, 600.0f );

      // The same continuum, about 0 keV: translating must not change it
      const double far_ref = 0.0;
      vector<double> far_coefs( coefs.size(), 0.0 );
      PeakContinuum::translate_offset_polynomial( far_coefs.data(), coefs.data(), type, far_ref, center );
      auto pinned_cont = make_shared<PeakContinuum>( *truth_cont );
      pinned_cont->setParameters( far_ref, far_coefs, vector<double>( coefs.size(), 0.0 ) );
      vector<double> translated_counts( num_roi_channels, 0.0 );
      pinned_cont->offset_integral( energies->data() + lower_channel, translated_counts.data(), num_roi_channels,
                                    blank, vector<shared_ptr<const PeakDef>>{ truth_peak } );
      for( size_t i = 0; i < num_roi_channels; i += 13 )
        BOOST_CHECK_CLOSE( translated_counts[i], truth_cont_counts[i], 1.0E-6 );

      // Fit the peak on that continuum, every coefficient pinned, from a start off in each quantity
      for( size_t i = 0; i < coefs.size(); ++i )
        pinned_cont->setPolynomialCoefFitFor( i, false );
      auto start = make_shared<PeakDef>( mean + 0.3, 1.1*sigma, 0.8*area );
      start->setContinuum( pinned_cont );

      vector<shared_ptr<const PeakDef>> fit;
      BOOST_REQUIRE_NO_THROW( fit = PeakFitLM::fit_peaks_in_roi_LM( { start }, data,
                                               PeakFitUtils::CoarseResolutionType::High, {} ) );
      BOOST_REQUIRE_EQUAL( fit.size(), 1 );
      BOOST_CHECK_CLOSE( fit[0]->amplitude(), area, 0.1 );
      BOOST_CHECK_CLOSE( fit[0]->mean(), mean, 0.001 );
      BOOST_CHECK_CLOSE( fit[0]->sigma(), sigma, 0.1 );

      // and the continuum it hands back is still the true one
      vector<double> fit_cont_counts( num_roi_channels, 0.0 );
      fit[0]->continuum()->offset_integral( energies->data() + lower_channel, fit_cont_counts.data(), num_roi_channels,
                                            data, fit );
      for( size_t i = 0; i < num_roi_channels; i += 13 )
        BOOST_CHECK_CLOSE( fit_cont_counts[i], truth_cont_counts[i], 0.01 );
    }
  }//for( loop over continuum types )
}//test_pinned_continuum_reference_outside_roi


// A continuum with only some coefficients pinned, stored about a reference energy outside its ROI.  Moving the
//  reference adds, to a pinned coefficient, a multiple of the higher-order ones that are being fit, so it would be
//  held at a value that depends on what those started as.  So the fit must then keep the reference energy.
BOOST_AUTO_TEST_CASE( test_partly_pinned_continuum_reference_outside_roi )
{
  set_data_dir();

  const size_t num_channels = 400;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channels, {500.0f, 0.25f}, {} );
  const shared_ptr<const vector<float>> energies = cal->channel_energies();

  const double roi_lower = 530.0, roi_upper = 556.0, mean = 543.0, sigma = 0.8, area = 2.0E4;

  auto blank = make_shared<SpecUtils::Measurement>();
  blank->set_gamma_counts( make_shared<vector<float>>( num_channels, 0.0f ), 600.0f, 600.0f );
  blank->set_energy_calibration( cal );
  const size_t lower_channel = blank->find_gamma_channel( static_cast<float>( roi_lower ) );
  const size_t num_roi_channels = blank->find_gamma_channel( static_cast<float>( roi_upper ) ) - lower_channel + 1;

  using OT = PeakContinuum::OffsetType;
  struct TestCase
  {
    OT type;
    vector<double> coefs;    // about the ROI's lower edge
    vector<bool> fit_for;
    bool reference_moves;    // no pinned coefficient depends on one that is fit
  };

  const vector<TestCase> cases{
    { OT::Linear,          { 300.0, -5.0 },               { false, true },               false },
    { OT::Linear,          { 300.0, -5.0 },               { true, false },               true },
    { OT::Quadratic,       { 300.0, -5.0, 0.05 },         { false, true, true },         false },
    { OT::Quadratic,       { 300.0, -5.0, 0.05 },         { true, false, true },         false },
    { OT::Quadratic,       { 300.0, -5.0, 0.05 },         { true, false, false },        true },
    { OT::Cubic,           { 300.0, -5.0, 0.05, -0.002 }, { false, false, true, false }, false },
    { OT::FlatStepCDF,     { 300.0, -0.005 },             { false, true },               true },
    { OT::LinearStepCDF,   { 300.0, -5.0, -0.003 },       { false, true, true },         false },
    { OT::LinearStepCDF,   { 300.0, -5.0, -0.003 },       { false, false, true },        true },
    { OT::BiLinearStepCDF, { 300.0, -5.0, -0.003, 5.0E-5 }, { false, true, true, true }, false },
    { OT::BiLinearStepCDF, { 300.0, -5.0, -0.003, 5.0E-5 }, { true, true, false, true }, false },
    { OT::BiLinearStepCDF, { 300.0, -5.0, -0.003, 5.0E-5 }, { false, false, true, true }, true }
  };

  for( const TestCase &test : cases )
  {
    auto truth_cont = make_shared<PeakContinuum>();
    truth_cont->setType( test.type );
    truth_cont->setRange( roi_lower, roi_upper );
    truth_cont->setParameters( roi_lower, test.coefs, {} );
    auto truth_peak = make_shared<PeakDef>( mean, sigma, area );
    truth_peak->setContinuum( truth_cont );

    vector<double> truth_cont_counts( num_roi_channels, 0.0 );
    truth_cont->offset_integral( energies->data() + lower_channel, truth_cont_counts.data(), num_roi_channels,
                                 blank, vector<shared_ptr<const PeakDef>>{ truth_peak } );
    vector<double> counts( num_channels, 0.0 );
    for( size_t i = 0; i < num_roi_channels; ++i )
      counts[lower_channel + i] = truth_cont_counts[i];
    truth_peak->gauss_integral( energies->data(), counts.data(), num_channels );
    auto data = make_shared<SpecUtils::Measurement>( *blank );
    data->set_gamma_counts( make_shared<vector<float>>( begin(counts), end(counts) ), 600.0f, 600.0f );

    for( const double reference : { 500.0, 526.0, 560.0 } )
    {
      string fit_for_str;
      for( const bool fit : test.fit_for )
        fit_for_str += fit ? '1' : '0';

      BOOST_TEST_CONTEXT( PeakContinuum::offset_type_str( test.type ) << ", fitting for " << fit_for_str
                          << ", about " << reference << " keV" )
      {
        // The true continuum about `reference`, except the coefficients that are fit start off of their values
        vector<double> start_coefs( test.coefs.size(), 0.0 );
        PeakContinuum::translate_offset_polynomial( start_coefs.data(), test.coefs.data(), test.type,
                                                    reference, roi_lower );
        const vector<double> true_coefs = start_coefs;
        for( size_t i = 0; i < start_coefs.size(); ++i )
          start_coefs[i] *= (test.fit_for[i] ? 0.9 : 1.0);

        auto start_cont = make_shared<PeakContinuum>( *truth_cont );
        start_cont->setParameters( reference, start_coefs, {} );
        for( size_t i = 0; i < start_coefs.size(); ++i )
          start_cont->setPolynomialCoefFitFor( i, test.fit_for[i] );
        auto start = make_shared<PeakDef>( mean + 0.3, 1.1*sigma, 0.8*area );
        start->setContinuum( start_cont );

        vector<shared_ptr<const PeakDef>> fit;
        BOOST_REQUIRE_NO_THROW( fit = PeakFitLM::fit_peaks_in_roi_LM( { start }, data,
                                                 PeakFitUtils::CoarseResolutionType::High, {} ) );
        BOOST_REQUIRE_EQUAL( fit.size(), 1 );
        BOOST_CHECK_CLOSE( fit[0]->amplitude(), area, 0.1 );
        BOOST_CHECK_CLOSE( fit[0]->mean(), mean, 0.001 );
        BOOST_CHECK_CLOSE( fit[0]->sigma(), sigma, 0.1 );

        const shared_ptr<const PeakContinuum> fit_cont = fit[0]->continuum();
        BOOST_CHECK( fit_cont->fitForParameter() == test.fit_for );
        BOOST_CHECK_EQUAL( fit_cont->referenceEnergy(), test.reference_moves ? roi_lower : reference );
        for( size_t i = 0; !test.reference_moves && (i < true_coefs.size()); ++i )
        {
          if( !test.fit_for[i] )
            BOOST_CHECK_CLOSE( fit_cont->parameters()[i], true_coefs[i], 1.0E-9 );
        }

        vector<double> fit_cont_counts( num_roi_channels, 0.0 );
        fit_cont->offset_integral( energies->data() + lower_channel, fit_cont_counts.data(), num_roi_channels,
                                   data, fit );
        for( size_t i = 0; i < num_roi_channels; i += 13 )
          BOOST_CHECK_CLOSE( fit_cont_counts[i], truth_cont_counts[i], 0.1 );
      }//BOOST_TEST_CONTEXT
    }//for( loop over reference energies )
  }//for( const TestCase &test : cases )
}//test_partly_pinned_continuum_reference_outside_roi


// A pinned BiLinearStep continuum: an assert on the number of its coefficients stopped builds that have asserts.
//  Its left and right lines are the same here, so it is that line whatever the step does.
BOOST_AUTO_TEST_CASE( test_pinned_bilinear_step_continuum )
{
  set_data_dir();

  const size_t num_channels = 400;
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channels, {500.0f, 0.25f}, {} );
  const shared_ptr<const vector<float>> energies = cal->channel_energies();
  const double roi_lower = 530.0, roi_upper = 556.0, mean = 543.0, sigma = 0.8, area = 2.0E4;

  vector<double> counts( num_channels, 0.0 );
  for( size_t i = 0; i < num_channels; ++i )
  {
    const double x0 = (*energies)[i] - mean, x1 = (*energies)[i+1] - mean;
    counts[i] = 200.0*(x1 - x0) - 0.5*2.0*(x1*x1 - x0*x0);
  }
  PeakDef( mean, sigma, area ).gauss_integral( energies->data(), counts.data(), num_channels );
  auto data = make_shared<SpecUtils::Measurement>();
  data->set_gamma_counts( make_shared<vector<float>>( begin(counts), end(counts) ), 600.0f, 600.0f );
  data->set_energy_calibration( cal );

  auto cont = make_shared<PeakContinuum>();
  cont->setType( PeakContinuum::OffsetType::BiLinearStep );
  cont->setRange( roi_lower, roi_upper );
  cont->setParameters( mean, vector<double>{ 200.0, -2.0, 200.0, -2.0 }, {} );
  for( size_t i = 0; i < 4; ++i )
    cont->setPolynomialCoefFitFor( i, false );
  auto start = make_shared<PeakDef>( mean + 0.3, 1.1*sigma, 0.8*area );
  start->setContinuum( cont );

  vector<shared_ptr<const PeakDef>> fit;
  BOOST_REQUIRE_NO_THROW( fit = PeakFitLM::fit_peaks_in_roi_LM( { start }, data,
                                           PeakFitUtils::CoarseResolutionType::High, {} ) );
  BOOST_REQUIRE_EQUAL( fit.size(), 1 );
  BOOST_CHECK_CLOSE( fit[0]->amplitude(), area, 0.1 );
  BOOST_CHECK_CLOSE( fit[0]->mean(), mean, 0.001 );
}//test_pinned_bilinear_step_continuum
