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
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <sstream>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"

#define BOOST_TEST_MODULE PeakSearchNearStrongLine_suite
#include <boost/test/included/unit_test.hpp>

using namespace std;

/* The automated peak search on scintillator spectra finds its candidates from a second derivative
 smoothed for the spectrum's widest peaks, which washed out a clear peak beside a strong line (e.g.,
 Lu-177 208 keV beside Tc-99m 140 keV on a LaBr3 detector).  These tests check such peaks are found
 on shipped reference spectra, and that the strong lines beside them still are.
 */

namespace
{
  string g_data_dir;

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
  }//set_data_dir()


  /** Runs the automated peak search on the first spectrum of a reference-spectra file, with the detector
   type classified from the file, as the app does.
   */
  vector<shared_ptr<const PeakDef>> search_reference_spectrum( const string &detector_dir, const string &filename )
  {
    set_data_dir();
    const string path = SpecUtils::append_path( g_data_dir,
                          SpecUtils::append_path( "reference_spectra/Common_Field_Nuclides",
                                                  SpecUtils::append_path( detector_dir, filename ) ) );
    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( path ), "Missing reference spectrum: " << path );

    const shared_ptr<SpecMeas> spec = make_shared<SpecMeas>();
    BOOST_REQUIRE( spec->load_file( path, SpecUtils::ParserType::Auto, path ) );
    const shared_ptr<const SpecUtils::Measurement> meas = spec->measurement_at_index( 0 );
    BOOST_REQUIRE( meas && (meas->num_gamma_channels() > 16) );

    const shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = PeakFitUtils::coarse_det_type( meas, spec );

    return ExperimentalAutomatedPeakSearch::search_for_peaks( meas, nullptr, nullptr, false, prefs );
  }//search_reference_spectrum(...)


  /** Checks there is a Gaussian peak within half its FWHM of each energy. */
  void check_peaks_at( const vector<shared_ptr<const PeakDef>> &peaks, const vector<double> &energies,
                       const string &label )
  {
    stringstream found;
    for( const shared_ptr<const PeakDef> &p : peaks )
      found << " " << p->mean();

    for( const double energy : energies )
    {
      bool have = false;
      for( const shared_ptr<const PeakDef> &p : peaks )
        have = have || (p->gausPeak() && (fabs( p->mean() - energy ) < 0.5*p->fwhm()));
      BOOST_CHECK_MESSAGE( have, label << ": no peak found at " << energy << " keV; peaks at" << found.str() );
    }
  }//check_peaks_at(...)
}//namespace


BOOST_AUTO_TEST_CASE( NaI_Mo99_181keV_beside_Tc99m )
{
  // Mo-99 181 keV, about 2.3 FWHM above the far stronger 140.5 keV Tc-99m line.
  const vector<shared_ptr<const PeakDef>> peaks = search_reference_spectrum( "2x4x16-NaI", "Mo99_Unshielded.txt" );
  check_peaks_at( peaks, { 181.1 }, "2x4x16-NaI Mo99" );
  check_peaks_at( peaks, { 140.5, 739.5 }, "2x4x16-NaI Mo99" );
}


BOOST_AUTO_TEST_CASE( LaBr_Yb169_261keV_between_strong_lines )
{
  // Yb-169 261 keV, between the stronger 198 and 308 keV lines.
  const vector<shared_ptr<const PeakDef>> peaks = search_reference_spectrum( "RadSeeker-CL-LaBr", "Yb169_Phantom.txt" );
  check_peaks_at( peaks, { 261.1 }, "RadSeeker-CL-LaBr Yb169" );
  check_peaks_at( peaks, { 177.2, 198.0, 307.7 }, "RadSeeker-CL-LaBr Yb169" );
}


BOOST_AUTO_TEST_CASE( CZT_U235_205keV_beside_186keV )
{
  // U-235 205 keV, beside the far stronger 185.7 keV line.
  const vector<shared_ptr<const PeakDef>> peaks = search_reference_spectrum( "CZT_H3D_M400", "U235_Unshielded_9000.txt" );
  check_peaks_at( peaks, { 205.3 }, "CZT_H3D_M400 U235" );
  check_peaks_at( peaks, { 143.8, 163.4, 185.7 }, "CZT_H3D_M400 U235" );
}
