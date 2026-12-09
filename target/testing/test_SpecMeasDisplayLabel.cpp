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
#include <memory>
#include <string>
#include <vector>
#include <utility>

#define BOOST_TEST_MODULE SpecMeasDisplayLabel_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/SpecMeas.h"

using namespace std;
using namespace boost::unit_test;

// Tests the spectrum-legend label rules: SpecMeas::isGenericTitle, ::meaningfulTitle, and ::displayLabel.

namespace
{
/** A record: sample number, detector name, and title. */
struct Rec
{
  int sample;
  string detector;
  string title;
};//struct Rec


/** Builds a file with the given records, each with some gamma counts. */
shared_ptr<SpecMeas> make_file( const string &filename, const vector<Rec> &recs )
{
  auto file = make_shared<SpecMeas>();

  for( const Rec &rec : recs )
  {
    auto m = make_shared<SpecUtils::Measurement>();
    auto counts = make_shared<vector<float>>( 64, 1.0f );
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( counts->size(), {0.0f, 3.0f}, {} );

    m->set_gamma_counts( counts, 10.0f, 10.0f );
    m->set_energy_calibration( cal );
    m->set_sample_number( rec.sample );
    m->set_detector_name( rec.detector );
    m->set_title( rec.title );
    file->add_measurement( m, false );
  }//for( const Rec &rec : recs )

  file->cleanup_after_load( SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                           | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples );
  file->set_filename( filename );

  return file;
}//make_file(...)
}//namespace


BOOST_AUTO_TEST_CASE( GenericTitles )
{
  for( const string title : { "", "   ", "Title", " title ", "SPECTRUM", "Untitled", "No Title", "N/A", "none",
                              "unknown", "---", "...",
                              "\xC2\xA0\xE3\x80\x80\xEF\xBB\xBF\xE2\x80\x8B" /* NBSP, ideographic space, BOM, ZWSP */ } )
  {
    BOOST_CHECK_MESSAGE( SpecMeas::isGenericTitle( title ), "'" << title << "' should be generic" );
  }

  // Spectrum roles are real titles: e.g., a PCF's records are often titled "Background"
  for( const string title : { "Cs137 @ 1m", "Background run 2", "Title of survey", "Ba133", "1", "Ünïcödé",
                              "Foreground", "Background", "Secondary", "Second Foreground",
                              "\xe6\xa0\xb7\xe6\x9c\xac" /* a non-ASCII (Chinese) title */ } )
  {
    BOOST_CHECK_MESSAGE( !SpecMeas::isGenericTitle( title ), "'" << title << "' should not be generic" );
  }
}//BOOST_AUTO_TEST_CASE( GenericTitles )


BOOST_AUTO_TEST_CASE( SingleSample )
{
  // A meaningful title is used as is, and a single-sample file gets no sample numbers
  const shared_ptr<SpecMeas> titled = make_file( "/some/path/cs137.n42", { {1, "Det1", "  Cs137 @ 1m  "} } );
  BOOST_CHECK_EQUAL( titled->meaningfulTitle( {1}, {} ), "Cs137 @ 1m" );
  BOOST_CHECK_EQUAL( titled->displayLabel( {1}, {} ), "Cs137 @ 1m" );
  BOOST_CHECK_EQUAL( titled->displayLabel( {1}, {"Det1"} ), "Cs137 @ 1m" );

  // A generic title gives the leaf file name
  const shared_ptr<SpecMeas> generic = make_file( "/some/path/cs137.n42", { {1, "Det1", "Spectrum"} } );
  BOOST_CHECK_EQUAL( generic->meaningfulTitle( {1}, {} ), "" );
  BOOST_CHECK_EQUAL( generic->displayLabel( {1}, {} ), "cs137.n42" );

  // No title, and no file name, gives nothing (so the legend uses "Foreground", etc)
  const shared_ptr<SpecMeas> nothing = make_file( "", { {1, "Det1", ""} } );
  BOOST_CHECK_EQUAL( nothing->displayLabel( {1}, {} ), "" );
}//BOOST_AUTO_TEST_CASE( SingleSample )


BOOST_AUTO_TEST_CASE( MultipleSamples )
{
  // Untitled multi-sample file: file name and the displayed sample numbers
  const shared_ptr<SpecMeas> untitled = make_file( "survey.n42",
                    { {1, "Det1", ""}, {2, "Det1", ""}, {3, "Det1", ""}, {4, "Det1", ""}, {5, "Det1", ""} } );
  BOOST_CHECK_EQUAL( untitled->displayLabel( {2}, {} ), "survey.n42, 2" );
  BOOST_CHECK_EQUAL( untitled->displayLabel( {1, 2, 3, 4, 5}, {} ), "survey.n42, 1-5" );
  BOOST_CHECK_EQUAL( untitled->displayLabel( {1, 3, 4, 5}, {} ), "survey.n42, 1,3-5" );

  // Each sample has its own title: the title says which sample it is
  const shared_ptr<SpecMeas> distinct = make_file( "lib.pcf",
     { {1, "Det1", "Cs137 @ 1m"}, {2, "Det1", "Co60 @ 1m"}, {3, "Det1", "Background"}, {4, "Det1", "Spectrum"} } );
  BOOST_CHECK_EQUAL( distinct->displayLabel( {1}, {} ), "Cs137 @ 1m" );
  BOOST_CHECK_EQUAL( distinct->displayLabel( {2}, {} ), "Co60 @ 1m" );
  BOOST_CHECK_EQUAL( distinct->displayLabel( {3}, {} ), "Background" );

  // A generic title for the displayed sample gives the file name and sample number
  BOOST_CHECK_EQUAL( distinct->displayLabel( {4}, {} ), "lib.pcf, 4" );

  // Summing differently-titled samples gives the file name and sample numbers
  BOOST_CHECK_EQUAL( distinct->meaningfulTitle( {1, 2}, {} ), "" );
  BOOST_CHECK_EQUAL( distinct->displayLabel( {1, 2}, {} ), "lib.pcf, 1,2" );
  BOOST_CHECK_EQUAL( distinct->displayLabel( {1, 3}, {} ), "lib.pcf, 1,3" );

  // A generic title summed with a meaningful one: the meaningful title is used
  BOOST_CHECK_EQUAL( distinct->displayLabel( {1, 4}, {} ), "Cs137 @ 1m" );

  // A GADRAS-style PCF: foreground and background records, each title used twice
  const shared_ptr<SpecMeas> pcf = make_file( "Ac225_Sh.pcf",
     { {1, "Det1", "Ac225_Sh"}, {2, "Det1", "Background"}, {3, "Det1", "Background"}, {4, "Det1", "Ac225_Sh"} } );
  BOOST_CHECK_EQUAL( pcf->displayLabel( {1}, {} ), "Ac225_Sh" );
  BOOST_CHECK_EQUAL( pcf->displayLabel( {3}, {} ), "Background" );
  BOOST_CHECK_EQUAL( pcf->displayLabel( {2, 3}, {} ), "Background" );

  // A title gets no sample numbers, even when other samples share it (they're in the tooltip)
  const shared_ptr<SpecMeas> shared = make_file( "walk.n42",
                    { {1, "Det1", "Walk survey"}, {2, "Det1", "Walk survey"}, {3, "Det1", "Walk survey"} } );
  BOOST_CHECK_EQUAL( shared->displayLabel( {2}, {} ), "Walk survey" );
  BOOST_CHECK_EQUAL( shared->displayLabel( {2, 3}, {} ), "Walk survey" );
  BOOST_CHECK_EQUAL( shared->displayLabel( {1, 2, 3}, {} ), "Walk survey" );
}//BOOST_AUTO_TEST_CASE( MultipleSamples )


BOOST_AUTO_TEST_CASE( LongSampleLists )
{
  set<int> every_other;
  for( int i = 1; i < 2000; i += 2 )
    every_other.insert( i );

  // Shortened at a comma, and ended with ",…"
  const string brief = SpecMeas::briefSampleNumbers( every_other, 30 );
  BOOST_CHECK_LE( brief.size(), size_t(30 + 4) );
  BOOST_CHECK_EQUAL( brief.substr( 0, 8 ), "1,3,5,7," );
  BOOST_CHECK_EQUAL( brief.substr( brief.size() - 4 ), ",\xE2\x80\xA6" );
  BOOST_CHECK_EQUAL( SpecMeas::briefSampleNumbers( {1, 2, 3, 7}, 30 ), "1-3,7" );

  // The legend label's sample numbers are limited too
  vector<Rec> recs;
  for( int i = 1; i <= 2000; ++i )
    recs.push_back( {i, "Det1", ""} );
  const shared_ptr<SpecMeas> passthrough = make_file( "passthrough.n42", recs );
  const string label = passthrough->displayLabel( every_other, {} );
  BOOST_CHECK_EQUAL( label.substr( 0, 18 ), "passthrough.n42, 1" );
  BOOST_CHECK_LT( label.size(), size_t(100) );
}//BOOST_AUTO_TEST_CASE( LongSampleLists )


BOOST_AUTO_TEST_CASE( Detectors )
{
  // Only the displayed detectors' titles count
  const shared_ptr<SpecMeas> file = make_file( "portal.n42",
                    { {1, "Aa1", "Panel A"}, {1, "Ba1", "Panel B"}, {2, "Aa1", ""}, {2, "Ba1", ""} } );

  BOOST_CHECK_EQUAL( file->meaningfulTitle( {1}, {"Aa1"} ), "Panel A" );
  BOOST_CHECK_EQUAL( file->displayLabel( {1}, {"Aa1"} ), "Panel A" );
  BOOST_CHECK_EQUAL( file->displayLabel( {1}, {"Ba1"} ), "Panel B" );

  // Both detectors (or all, with an empty list): two titles, so the file name
  BOOST_CHECK_EQUAL( file->displayLabel( {1}, {"Aa1", "Ba1"} ), "portal.n42, 1" );
  BOOST_CHECK_EQUAL( file->displayLabel( {1}, {} ), "portal.n42, 1" );

  BOOST_CHECK_EQUAL( file->displayLabel( {2}, {"Aa1"} ), "portal.n42, 2" );
}//BOOST_AUTO_TEST_CASE( Detectors )
