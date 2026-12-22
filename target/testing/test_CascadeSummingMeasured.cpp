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

/** Tests `--batch-cascade-factors` against measurements (test_data/gem35_70_summing; see its README):
 certified point sources on the axis of a GEM35-70 HPGe, from the endcap face to 24.8 cm, whose peaks
 were fitted, and whose activities the Activity/Shielding tool fitted with cascade-summing correction.
 With each measurement's peaks given as the windows (assigned line energy and fitted FWHM):
 - each peak's predicted counts are the fit's: the mode evaluates the fit's model;
 - the activities refitted from the peak areas are the fit's, and agree with the certificates to 5%;
 - on the endcap the summing correction is what gets them there: without it the cascade nuclides come
   out 11% to 36% low, while Cs-137 and Am-241 barely change.
 Random summing is outside this mode, so the fit's random-summing loss factor and sum-in counts come
 from the data; decay during the count is applied here, as the fit applies it.
 */

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <string>
#include <vector>
#include <fstream>
#include <optional>
#include <algorithm>

#define BOOST_TEST_MODULE CascadeSummingMeasured_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/BatchCascadeFactors.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
string g_test_data_dir;

void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = framework::master_test_suite().argc;
  char ** const argv = framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_data_dir = arg.substr( 14 );
  }

  SpecUtils::ireplace_all( datadir, "%20", " " );
  SpecUtils::ireplace_all( g_test_data_dir, "%20", " " );

  BOOST_REQUIRE_MESSAGE( !datadir.empty() && !g_test_data_dir.empty(),
                         "Need --datadir=... and --testfiledir=... after the '--'" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//set_data_dir()


string data_path( const string &filename )
{
  return SpecUtils::append_path( SpecUtils::append_path( g_test_data_dir, "gem35_70_summing" ), filename );
}


/** The rows of a CSV file with a header row, keyed by column name. */
vector<map<string,string>> read_csv( const string &filename )
{
  ifstream input( data_path( filename ).c_str() );
  BOOST_REQUIRE_MESSAGE( input.is_open(), "Could not open " << data_path( filename ) );

  vector<string> header;
  vector<map<string,string>> rows;
  string line;
  while( SpecUtils::safe_get_line( input, line ) )
  {
    if( line.empty() )
      continue;

    vector<string> fields;
    SpecUtils::split_no_delim_compress( fields, line, "," );
    if( header.empty() )
    {
      header = fields;
      continue;
    }

    BOOST_REQUIRE_EQUAL( fields.size(), header.size() );
    map<string,string> row;
    for( size_t i = 0; i < fields.size(); ++i )
      row[header[i]] = fields[i];
    rows.push_back( row );
  }//while( loop over lines )

  return rows;
}//read_csv(...)


struct NuclideActivity
{
  string nuclide;
  optional<double> certificate_bq;   //not for an impurity fitted as a separate source
  double fitted_bq = 0.0;            //the Activity/Shielding fit's
};//struct NuclideActivity


struct Peak
{
  double line_keV = 0.0, fwhm_keV = 0.0;
  double counts = 0.0, counts_unc = 0.0;
  double random_loss = 1.0, random_sum_in = 0.0;   //the fit's random summing
  double predicted_counts = 0.0;   //the fit's, at the certificate activities (impurities: fitted)
};//struct Peak


struct Measurement
{
  string name;
  double distance_cm = 0.0, live_time_s = 0.0, real_time_s = 0.0;
  vector<NuclideActivity> nuclides;
  vector<Peak> peaks;

  /** The mode's results, with the peaks as the windows. */
  BatchCascadeFactors::Results results;
};//struct Measurement


/** The measurements, each evaluated once (by the first test that needs them). */
const vector<Measurement> &measurements()
{
  static vector<Measurement> s_measurements;
  if( !s_measurements.empty() )
    return s_measurements;

  set_data_dir();

  for( const map<string,string> &row : read_csv( "measurements.csv" ) )
  {
    if( s_measurements.empty() || (s_measurements.back().name != row.at( "measurement" )) )
    {
      Measurement m;
      m.name = row.at( "measurement" );
      m.distance_cm = stod( row.at( "distance_cm" ) );
      m.live_time_s = stod( row.at( "live_time_s" ) );
      m.real_time_s = stod( row.at( "real_time_s" ) );
      s_measurements.push_back( m );
    }

    NuclideActivity act;
    act.nuclide = row.at( "nuclide" );
    if( !row.at( "certificate_bq" ).empty() )
      act.certificate_bq = stod( row.at( "certificate_bq" ) );
    act.fitted_bq = stod( row.at( "fitted_bq" ) );
    s_measurements.back().nuclides.push_back( act );
  }//for( loop over measurement rows )

  for( const map<string,string> &row : read_csv( "peaks.csv" ) )
  {
    const vector<Measurement>::iterator pos = std::find_if( begin(s_measurements), end(s_measurements),
                    [&row]( const Measurement &m ){ return m.name == row.at( "measurement" ); } );
    BOOST_REQUIRE( pos != end(s_measurements) );

    Peak peak;
    peak.line_keV = stod( row.at( "line_keV" ) );
    peak.fwhm_keV = stod( row.at( "fwhm_keV" ) );
    peak.counts = stod( row.at( "counts" ) );
    peak.counts_unc = stod( row.at( "counts_unc" ) );
    peak.random_loss = stod( row.at( "random_loss_factor" ) );
    peak.random_sum_in = stod( row.at( "random_sum_in_counts" ) );
    peak.predicted_counts = stod( row.at( "predicted_counts" ) );
    pos->peaks.push_back( peak );
  }//for( loop over peak rows )

  BOOST_REQUIRE_EQUAL( s_measurements.size(), 11 );

  for( Measurement &m : s_measurements )
  {
    BOOST_REQUIRE( !m.peaks.empty() );

    vector<string> args = { "--batch-cascade-factors", "--drf-file", data_path( "gem35_70.drf.xml" ),
                            "--distance", std::to_string( m.distance_cm ) + "cm", "--nuclide" };
    for( const NuclideActivity &act : m.nuclides )
      args.push_back( act.nuclide );
    args.push_back( "--window" );
    for( const Peak &peak : m.peaks )
      args.push_back( std::to_string( peak.line_keV ) + "," + std::to_string( peak.fwhm_keV ) );

    BOOST_REQUIRE_NO_THROW( m.results = BatchCascadeFactors::compute( BatchCascadeFactors::parse_arguments( args ) ) );
    BOOST_REQUIRE_EQUAL( m.results.nuclides.size(), m.nuclides.size() );

    // Every peak is at a line, so every window is centred where the fit centres it.
    for( const string &message : m.results.messages )
      BOOST_CHECK_MESSAGE( message.find( " -> " ) == string::npos, m.name << ": " << message );
  }//for( Measurement &m : s_measurements )

  return s_measurements;
}//measurements()


/** The mode's result for a nuclide. */
const BatchCascadeFactors::NuclideResult &nuclide_result( const Measurement &m, const string &nuclide )
{
  for( const BatchCascadeFactors::NuclideResult &nr : m.results.nuclides )
  {
    if( nr.nuclide && (nr.nuclide->symbol == nuclide) )
      return nr;
  }
  throw runtime_error( m.name + ": no result for " + nuclide );
}//nuclide_result(...)


/** Per peak and nuclide, the expected counts per Bq of the nuclide at the start of the count: the mode's
 counts_per_bq_s (divided by summing_net, for `uncorrected`), times the average decay during the count,
 the live time and the random-summing loss.  Pure-sum entries are left out: the fit counts a nuclide's
 pure sums only in a peak marked as a sum peak. */
vector<vector<double>> counts_per_bq( const Measurement &m, const bool uncorrected )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  vector<vector<double>> answer( m.peaks.size(), vector<double>( m.nuclides.size(), 0.0 ) );
  for( size_t j = 0; j < m.nuclides.size(); ++j )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( m.nuclides[j].nuclide );
    BOOST_REQUIRE( nuc );
    const double x = nuc->decayConstant() * m.real_time_s * SandiaDecay::second;
    const double decay_avg = (x > 1.0E-12) ? ((1.0 - std::exp( -x )) / x) : 1.0;

    const BatchCascadeFactors::NuclideResult &nr = nuclide_result( m, m.nuclides[j].nuclide );
    BOOST_REQUIRE_EQUAL( nr.windows.size(), m.peaks.size() );
    for( size_t i = 0; i < m.peaks.size(); ++i )
    {
      const BatchCascadeFactors::WindowResult &w = nr.windows[i];
      BOOST_REQUIRE( w.requested_energy_keV );
      BOOST_REQUIRE_CLOSE( *w.requested_energy_keV, m.peaks[i].line_keV, 1.0E-6 );
      if( w.pure_sum )
        continue;

      BOOST_REQUIRE( w.summing_net && (*w.summing_net > 0.0) );
      const double rate = uncorrected ? (w.counts_per_bq_s / *w.summing_net) : w.counts_per_bq_s;
      answer[i][j] = rate * decay_avg * m.live_time_s * m.peaks[i].random_loss;
    }//for( loop over peaks )
  }//for( loop over nuclides )

  return answer;
}//counts_per_bq(...)


/** The activities (Bq, at the start of the count) of a weighted linear least-squares fit to the peaks'
 counts (less their random sum-in counts), as the Activity/Shielding fit does for activities alone. */
vector<double> fit_activities( const Measurement &m, const bool uncorrected )
{
  const vector<vector<double>> model = counts_per_bq( m, uncorrected );
  const size_t n = m.nuclides.size();

  // The normal equations, augmented with their right-hand side; solved by Gauss-Jordan elimination.
  vector<vector<double>> eqns( n, vector<double>( n + 1, 0.0 ) );
  for( size_t i = 0; i < m.peaks.size(); ++i )
  {
    const double weight = 1.0 / (m.peaks[i].counts_unc * m.peaks[i].counts_unc);
    const double y = m.peaks[i].counts - m.peaks[i].random_sum_in;
    for( size_t j = 0; j < n; ++j )
    {
      for( size_t k = 0; k < n; ++k )
        eqns[j][k] += weight * model[i][j] * model[i][k];
      eqns[j][n] += weight * model[i][j] * y;
    }
  }//for( loop over peaks )

  for( size_t c = 0; c < n; ++c )
  {
    size_t pivot = c;
    for( size_t r = c + 1; r < n; ++r )
    {
      if( fabs( eqns[r][c] ) > fabs( eqns[pivot][c] ) )
        pivot = r;
    }
    std::swap( eqns[c], eqns[pivot] );
    BOOST_REQUIRE( eqns[c][c] != 0.0 );

    for( size_t r = 0; r < n; ++r )
    {
      if( r == c )
        continue;
      const double factor = eqns[r][c] / eqns[c][c];
      for( size_t k = c; k <= n; ++k )
        eqns[r][k] -= factor * eqns[c][k];
    }
  }//for( loop over columns )

  vector<double> answer( n );
  for( size_t j = 0; j < n; ++j )
    answer[j] = eqns[j][n] / eqns[j][j];
  return answer;
}//fit_activities(...)

/** How closely the mode reproduces the fit's numbers.  Rounding in the data is a few 1E-6; this allows
 for small changes to the efficiency or summing model, while catching any of 0.1% or more. */
const double sm_fit_tolerance = 1.0E-3;
}//namespace


BOOST_AUTO_TEST_CASE( PredictedCountsAreTheFits )
{
  for( const Measurement &m : measurements() )
  {
    const vector<vector<double>> model = counts_per_bq( m, false );
    for( size_t i = 0; i < m.peaks.size(); ++i )
    {
      // The fit predicts the certificate nuclides at their certificate activities, impurities at theirs.
      double predicted = m.peaks[i].random_sum_in;
      for( size_t j = 0; j < m.nuclides.size(); ++j )
      {
        const NuclideActivity &act = m.nuclides[j];
        predicted += model[i][j] * (act.certificate_bq ? *act.certificate_bq : act.fitted_bq);
      }

      const double rel_diff = predicted / m.peaks[i].predicted_counts - 1.0;
      BOOST_CHECK_MESSAGE( fabs( rel_diff ) < sm_fit_tolerance,
                           m.name << " " << m.peaks[i].line_keV << " keV: predicted " << predicted
                           << " counts, the fit " << m.peaks[i].predicted_counts << " (" << rel_diff << ")" );
    }//for( loop over peaks )
  }//for( loop over measurements )
}//BOOST_AUTO_TEST_CASE( PredictedCountsAreTheFits )


BOOST_AUTO_TEST_CASE( ActivitiesAreTheFitsAndTheCertificates )
{
  for( const Measurement &m : measurements() )
  {
    const vector<double> activities = fit_activities( m, false );
    for( size_t j = 0; j < m.nuclides.size(); ++j )
    {
      const NuclideActivity &act = m.nuclides[j];
      const double rel_diff = activities[j] / act.fitted_bq - 1.0;
      BOOST_CHECK_MESSAGE( fabs( rel_diff ) < sm_fit_tolerance,
                           m.name << " " << act.nuclide << ": refitted activity " << activities[j]
                           << " Bq, the fit's " << act.fitted_bq << " Bq (" << rel_diff << ")" );

      // The worst at present is Co-57 in the Co-56 source, 4.9% low (Co-60 on the endcap is 4.2% high).
      if( act.certificate_bq )
      {
        const double ratio = activities[j] / *act.certificate_bq;
        BOOST_CHECK_MESSAGE( fabs( ratio - 1.0 ) < 0.05,
                             m.name << " " << act.nuclide << ": activity / certificate = " << ratio );
      }
    }//for( loop over nuclides )
  }//for( loop over measurements )
}//BOOST_AUTO_TEST_CASE( ActivitiesAreTheFitsAndTheCertificates )


BOOST_AUTO_TEST_CASE( SummingCorrectionOnTheEndcap )
{
  // With the source on the endcap, the cascade nuclides' activities without the summing correction are
  //  at least 10% low (Ba-133 11%, Na-22 36%); nuclides with no coincident photons barely change.
  const set<string> cascade = { "Ba133_0.2cm", "Bi207_0.2cm", "Co60_0.2cm", "Eu152_0.2cm", "Eu154_0.2cm",
                                "Na22_0.2cm", "Y88_0.2cm" };
  const set<string> no_cascade = { "Am241_0.2cm", "Cs137_0.2cm" };

  size_t num_checked = 0;
  for( const Measurement &m : measurements() )
  {
    const bool is_cascade = (cascade.count( m.name ) != 0);
    if( !is_cascade && !no_cascade.count( m.name ) )
      continue;
    ++num_checked;

    const NuclideActivity &act = m.nuclides.at( 0 );   //the certificate nuclide
    BOOST_REQUIRE( act.certificate_bq );
    const double corrected = fit_activities( m, false ).at( 0 ) / *act.certificate_bq;
    const double uncorrected = fit_activities( m, true ).at( 0 ) / *act.certificate_bq;

    if( is_cascade )
      BOOST_CHECK_MESSAGE( (uncorrected < 0.90) && (fabs( corrected - 1.0 ) < 0.05),
                           m.name << ": activity / certificate " << corrected << ", without the summing"
                           " correction " << uncorrected );
    else
      BOOST_CHECK_MESSAGE( fabs( uncorrected / corrected - 1.0 ) < 1.0E-3,
                           m.name << ": activity / certificate " << corrected << ", without the summing"
                           " correction " << uncorrected );
  }//for( loop over measurements )

  BOOST_CHECK_EQUAL( num_checked, cascade.size() + no_cascade.size() );
}//BOOST_AUTO_TEST_CASE( SummingCorrectionOnTheEndcap )
