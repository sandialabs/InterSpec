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

/* Tests of `DrfLibrary` - the data behind the Detector Efficiency dialog's Library: the summary of
 each detector, the process-wide cache (reused unless a file or database row changed), merging the
 user's database rows into the detectors found on disk, and the rows the list shows for a filter.
 */

// Must be defined before Windows.h (or any header that includes it) is included
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#define BOOST_TEST_MODULE TestDrfLibrary
#include <boost/test/included/unit_test.hpp>

#include <map>
#include <set>
#include <cmath>
#include <ctime>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <algorithm>
#include <filesystem>

#include <Wt/Dbo/Dbo.h>

#include "rapidxml/rapidxml.hpp"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/DrfLibrary.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace DrfLibrary;

namespace
{
string g_data_dir, g_test_file_dir;

void set_dirs()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      g_data_dir = arg.substr( 10 );
    else if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_file_dir = arg.substr( 14 );
  }
  SpecUtils::ireplace_all( g_data_dir, "%20", " " );
  SpecUtils::ireplace_all( g_test_file_dir, "%20", " " );

  if( g_data_dir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        g_data_dir = d;
        break;
      }
    }
  }//if( g_data_dir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory( SpecUtils::append_path(g_data_dir, "GenericGadrasDetectors") ),
                         "No data dir found; pass --datadir=..." );
  InterSpec::setStaticDataDirectory( g_data_dir );

  if( g_test_file_dir.empty() )
    g_test_file_dir = SpecUtils::append_path( g_data_dir, "../target/testing/test_data" );
}//set_dirs()


string generic_dir( const string &name )
{
  return SpecUtils::append_path( SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" ), name );
}


shared_ptr<DetectorPeakResponse> load_generic( const string &name )
{
  auto drf = make_shared<DetectorPeakResponse>( name, "" );
  drf->fromGadrasDirectory( generic_dir( name ), false );
  return drf;
}


/** A fresh, empty temporary directory. */
string make_temp_dir( const string &tag )
{
  const string base = SpecUtils::temp_dir();
  const string dir = SpecUtils::append_path( base, "DrfLibraryTest_" + tag + "_" + std::to_string( std::time(nullptr) )
                                                   + "_" + std::to_string( rand() ) );
  std::filesystem::remove_all( dir );
  std::filesystem::create_directories( dir );
  return dir;
}


Location folder_location( const string &path, const bool built_in )
{
  Location loc;
  loc.id = loc.path = path;
  loc.isFolder = true;
  loc.builtIn = built_in;
  loc.isAuto = built_in;
  return loc;
}


Location file_location( const string &path, const bool built_in )
{
  Location loc = folder_location( path, built_in );
  loc.isFolder = false;
  return loc;
}


const Entry *find_entry( const vector<Entry> &entries, const string &name )
{
  for( const Entry &e : entries )
    if( e.summary && (e.summary->name == name) )
      return &e;
  return nullptr;
}


/** A synthetic entry for the merge/row tests. */
Entry synthetic( const string &id, const string &name, const uint64_t hash,
                 const uint64_t parent, const Origin origin, const int64_t last_used,
                 const bool geometry = false,
                 const DetectorPeakResponse::DrfSource source = DetectorPeakResponse::DrfSource::UnknownDrfSource,
                 const vector<uint64_t> &aliases = {} )
{
  auto s = make_shared<Summary>();
  s->name = name;
  s->hash = hash;
  s->source = source;
  s->sourceAliasHashes = aliases;
  s->parentHash = parent;
  s->hasEfficiency = true;
  s->hasGeometry = geometry;

  Entry e;
  e.id = id;
  e.origin = origin;
  e.summary = s;
  e.lastUsedUtc = last_used;
  e.knownHashes.push_back( hash );
  e.knownHashes.insert( end(e.knownHashes), begin(aliases), end(aliases) );
  return e;
}


/** The entry names of the detector rows, with "+" before nested copies; "[...]" for headers and
 "(N)"/"(N open)" for copies toggles - a compact picture of the list to compare against.
 */
vector<string> describe( const vector<Entry> &entries, const vector<Row> &rows )
{
  vector<string> answer;
  for( const Row &r : rows )
  {
    switch( r.type )
    {
      case RowType::GroupHeader:
      {
        const char *names[] = { "[Suggested]", "[Recent]", "[Everything]", "[All]" };
        answer.push_back( names[static_cast<int>(r.group)] );
        break;
      }
      case RowType::Detector:
        answer.push_back( string(r.nested ? "+" : "") + (r.copyOfHidden ? "copy:" : "")
                          + entries[r.entry].summary->name );
        break;
      case RowType::CopiesToggle:
        answer.push_back( "(" + std::to_string(r.numCopies) + (r.expanded ? " open)" : ")") );
        break;
    }
  }
  return answer;
}


void check_rows( const vector<string> &got, const vector<string> &expected )
{
  string got_str, exp_str;
  for( const string &s : got )
    got_str += s + ", ";
  for( const string &s : expected )
    exp_str += s + ", ";
  BOOST_CHECK_MESSAGE( got == expected, "Rows were {" << got_str << "} expected {" << exp_str << "}" );
}
}//namespace


BOOST_AUTO_TEST_CASE( ieee325_relative_efficiency )
{
  set_dirs();

  // A 3x3 NaI is the reference of the definition, so its value should be close to 100%; the generic
  //  GADRAS curves are not measured detectors, so allow a fair margin.
  const shared_ptr<DetectorPeakResponse> nai3x3 = load_generic( "NaI 3x3" );
  const double nai = nai3x3->relativeEfficiencyIeee325();
  BOOST_TEST_MESSAGE( "NaI 3x3 IEEE 325 rel. eff. = " << nai << "% (flat-disk model: "
                      << 100.0*nai3x3->flatDiskEfficiency( 1332.49f, 25.0*PhysicalUnits::cm )/1.2E-3 << "%)" );
  BOOST_CHECK_MESSAGE( (nai > 80.0) && (nai < 130.0), "NaI 3x3 rel. eff. " << nai << "% not near 100%" );

  const shared_ptr<DetectorPeakResponse> hpge40 = load_generic( "HPGe 40%" );
  const double hpge = hpge40->relativeEfficiencyIeee325();
  BOOST_TEST_MESSAGE( "HPGe 40% IEEE 325 rel. eff. = " << hpge << "% (flat-disk model: "
                      << 100.0*hpge40->flatDiskEfficiency( 1332.49f, 25.0*PhysicalUnits::cm )/1.2E-3 << "%)" );
  BOOST_CHECK_MESSAGE( (hpge > 25.0) && (hpge < 60.0), "HPGe 40% rel. eff. " << hpge << "% not near 40%" );

  // Bigger crystal, bigger number.
  const shared_ptr<DetectorPeakResponse> nai2x2 = load_generic( "NaI 2x2" );
  BOOST_CHECK_LT( nai2x2->relativeEfficiencyIeee325(), nai );

  // Not meaningful for a fixed-geometry DRF, or one with no efficiency.
  const shared_ptr<DetectorPeakResponse> fixed = nai3x3->reinterpretAsFixedGeom(
                                         DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );
  BOOST_REQUIRE( fixed );
  BOOST_CHECK_LT( fixed->relativeEfficiencyIeee325(), 0.0 );
  BOOST_CHECK_LT( DetectorPeakResponse().relativeEfficiencyIeee325(), 0.0 );
}//ieee325_relative_efficiency


BOOST_AUTO_TEST_CASE( hash_with_other_source )
{
  set_dirs();

  using DrfSource = DetectorPeakResponse::DrfSource;

  const shared_ptr<DetectorPeakResponse> a = load_generic( "NaI 3x3" );
  BOOST_CHECK_EQUAL( a->hashValueWithSource( a->drfSource() ), a->hashValue() );

  auto b = make_shared<DetectorPeakResponse>( *a );
  const DrfSource other = (a->drfSource() == DrfSource::DefaultGadrasDrf) ? DrfSource::UserAddedGadrasDrf
                                                                          : DrfSource::DefaultGadrasDrf;
  b->setDrfSource( other );
  BOOST_CHECK_NE( b->hashValue(), a->hashValue() );
  BOOST_CHECK_EQUAL( a->hashValueWithSource( other ), b->hashValue() );
  BOOST_CHECK_EQUAL( b->hashValueWithSource( a->drfSource() ), a->hashValue() );
}//hash_with_other_source


BOOST_AUTO_TEST_CASE( crystal_name_from_text )
{
  set_dirs();

  BOOST_CHECK_EQUAL( CeeLoUtils::crystalNameFromText( "Generic 3x3 NaI detector" ), "NaI" );
  BOOST_CHECK_EQUAL( CeeLoUtils::crystalNameFromText( "LaBr3 1.5x1.5" ), "LaBr3" );
  BOOST_CHECK_EQUAL( CeeLoUtils::crystalNameFromText( "60% HPGe coax" ), "HPGe" );
  BOOST_CHECK_EQUAL( CeeLoUtils::crystalNameFromText( "Since yesterday" ), "" );  //not "Si"
}//crystal_name_from_text


BOOST_AUTO_TEST_CASE( summaries_of_built_in_detectors )
{
  set_dirs();
  clearCache();

  ScanRequest request;
  Location generic = folder_location( SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" ), true );
  generic.formats = FormatGadras;
  request.locations.push_back( generic );
  request.locations.push_back( file_location( SpecUtils::append_path( g_data_dir, "common_drfs.tsv" ), true ) );

  const Snapshot snap = scan( request );
  BOOST_REQUIRE_EQUAL( snap.locations.size(), 2 );
  BOOST_CHECK( snap.locations[0].found && snap.locations[1].found );
  BOOST_CHECK_GE( snap.locations[0].numDetectors, 10 );
  BOOST_CHECK_GE( snap.locations[1].numDetectors, 20 );
  BOOST_CHECK_EQUAL( snap.entries.size(), snap.locations[0].numDetectors + snap.locations[1].numDetectors );

  for( const Entry &e : snap.entries )
  {
    BOOST_REQUIRE( e.summary );
    BOOST_CHECK( e.origin == Origin::BuiltIn );
    BOOST_CHECK( !e.pending && !e.hidden );
    const DetectorPeakResponse::DrfSource expected = (e.kind == EntryKind::GadrasFolder)
                                        ? DetectorPeakResponse::DrfSource::DefaultGadrasDrf
                                        : DetectorPeakResponse::DrfSource::DefaultRelativeEfficiencyDrf;
    BOOST_CHECK_MESSAGE( e.summary->source == expected, "Wrong source for " << e.summary->name );
  }

  const Entry *nai = find_entry( snap.entries, "NaI 3x3" );
  BOOST_REQUIRE( nai );
  const Summary &s = *nai->summary;
  BOOST_CHECK( nai->kind == EntryKind::GadrasFolder );
  BOOST_CHECK_EQUAL( s.crystal.material, "NaI" );
  BOOST_CHECK( s.hasEfficiency && s.hasFwhm && s.hasGeometry );
  BOOST_CHECK( s.range == Range::NearFieldOk );  // GADRAS detectors get a curve-transfer response
  BOOST_CHECK_GT( s.relEffPercent, 80.0 );
  BOOST_CHECK( !s.nameStatesRelEff );
  BOOST_CHECK_GT( s.fwhmAt662, 20.0f );  //~7% at 662 keV

  const Entry *hpge = find_entry( snap.entries, "HPGe 40%" );
  BOOST_REQUIRE( hpge );
  BOOST_CHECK( hpge->summary->nameStatesRelEff );
  BOOST_CHECK_EQUAL( hpge->summary->crystal.material, "HPGe" );
  BOOST_CHECK_LT( hpge->summary->fwhmAt662, 3.0f );

  // Table rows: far-field coefficient curves.
  size_t num_rows = 0;
  for( const Entry &e : snap.entries )
  {
    if( e.kind != EntryKind::TableRow )
      continue;
    ++num_rows;
    BOOST_CHECK( e.summary->hasEfficiency );
    BOOST_CHECK( e.summary->range != Range::FixedGeometry );
    if( e.summary->efficiencyForm == DetectorPeakResponse::kExpOfLogPowerSeries )
      BOOST_CHECK_GT( e.summary->efficiencyParamCount, 0 );
    BOOST_CHECK_EQUAL( e.summary->sourceAliasHashes.size(), 1 );
    BOOST_CHECK( SpecUtils::istarts_with( e.id, "row:" ) );
  }
  BOOST_CHECK_GE( num_rows, 20 );

  // Every entry's full DRF loads, and is the detector summarized.
  for( const Entry *e : { nai, hpge, &snap.entries.back() } )
  {
    shared_ptr<const DetectorPeakResponse> drf;
    BOOST_REQUIRE_NO_THROW( drf = loadDrf( *e, nullptr ) );
    BOOST_REQUIRE( drf );
    BOOST_CHECK_EQUAL( drf->hashValue(), e->summary->hash );
  }
}//summaries_of_built_in_detectors


BOOST_AUTO_TEST_CASE( cache_reused_until_files_change )
{
  set_dirs();
  clearCache();

  // A user folder: two GADRAS detectors and a relative-efficiency table.
  const string dir = make_temp_dir( "cache" );
  for( const char * const name : { "NaI 3x3", "LaBr 10%" } )
  {
    const string dest = SpecUtils::append_path( dir, name );
    std::filesystem::create_directories( dest );
    for( const char * const file : { "Detector.dat", "Efficiency.csv" } )
      std::filesystem::copy_file( SpecUtils::append_path( generic_dir(name), file ),
                                  SpecUtils::append_path( dest, file ) );
  }

  const string table = SpecUtils::append_path( dir, "site_effs.tsv" );
  {
    ifstream input( SpecUtils::append_path( g_data_dir, "common_drfs.tsv" ).c_str() );
    ofstream output( table.c_str() );
    string line;
    size_t num_data_lines = 0;
    while( std::getline( input, line ) && (num_data_lines < 3) )
    {
      output << line << "\n";
      if( !line.empty() && (line[0] != '#') )
        ++num_data_lines;
    }
  }

  ScanRequest request;
  request.locations.push_back( folder_location( dir, false ) );

  const size_t computed_start = numSummariesComputed();
  const Snapshot first = scan( request );
  const size_t num_detectors = first.entries.size();
  BOOST_CHECK_GE( num_detectors, 4 );  // 2 GADRAS + the table's rows (3 lines, one may be a header)
  BOOST_CHECK_EQUAL( numSummariesComputed() - computed_start, num_detectors );

  for( const Entry &e : first.entries )
  {
    BOOST_REQUIRE( e.summary );
    BOOST_CHECK( e.origin == ((e.kind == EntryKind::GadrasFolder) ? Origin::Gadras : Origin::RelEffTable) );
    BOOST_CHECK( e.summary->source == ((e.kind == EntryKind::GadrasFolder)
                                       ? DetectorPeakResponse::DrfSource::UserAddedGadrasDrf
                                       : DetectorPeakResponse::DrfSource::UserAddedRelativeEfficiencyDrf) );
  }

  // Nothing changed: nothing is read again.
  const Snapshot second = scan( request );
  BOOST_CHECK_EQUAL( second.entries.size(), num_detectors );
  BOOST_CHECK_EQUAL( numSummariesComputed() - computed_start, num_detectors );

  // Change one detector's Efficiency.csv: only that detector is read again.
  {
    ofstream output( SpecUtils::append_path( SpecUtils::append_path( dir, "LaBr 10%" ), "Efficiency.csv" ).c_str(),
                     ios::app );
    output << "\n";
  }
  const Snapshot third = scan( request );
  BOOST_CHECK_EQUAL( third.entries.size(), num_detectors );
  BOOST_CHECK_EQUAL( numSummariesComputed() - computed_start, num_detectors + 1 );

  // A new detector folder appears; it is the only one read.
  {
    const string dest = SpecUtils::append_path( dir, "NaI 2x2" );
    std::filesystem::create_directories( dest );
    for( const char * const file : { "Detector.dat", "Efficiency.csv" } )
      std::filesystem::copy_file( SpecUtils::append_path( generic_dir("NaI 2x2"), file ),
                                  SpecUtils::append_path( dest, file ) );
  }
  const Snapshot fourth = scan( request );
  BOOST_CHECK_EQUAL( fourth.entries.size(), num_detectors + 1 );
  BOOST_CHECK_EQUAL( numSummariesComputed() - computed_start, num_detectors + 2 );

  // A folder holding only a Detector.dat is listed as needing characterization.
  std::filesystem::remove( SpecUtils::append_path( SpecUtils::append_path( dir, "NaI 2x2" ), "Efficiency.csv" ) );
  const Snapshot fifth = scan( request );
  const Entry *geom_only = nullptr;
  for( const Entry &e : fifth.entries )
    if( (e.kind == EntryKind::GadrasFolder) && SpecUtils::iends_with( e.path, "NaI 2x2" ) )
      geom_only = &e;
  BOOST_REQUIRE( geom_only && geom_only->summary );
  BOOST_CHECK( geom_only->summary->range == Range::NeedsCharacterization );
  BOOST_CHECK( !geom_only->summary->hasEfficiency );

  // A pending pass is reported when something needs reading.
  invalidatePath( dir );
  bool saw_progress = false;
  request.progress = [&]( const Snapshot &partial ){
    saw_progress = true;
    bool any_pending = false;
    for( const Entry &e : partial.entries )
      any_pending = any_pending || e.pending;
    BOOST_CHECK( any_pending );
  };
  const Snapshot sixth = scan( request );
  BOOST_CHECK( saw_progress );
  for( const Entry &e : sixth.entries )
    BOOST_CHECK( !e.pending );

  // Cancelling returns promptly with no entries.
  auto cancel = make_shared<std::atomic<bool>>( true );
  request.progress = nullptr;
  request.cancel = cancel;
  invalidatePath( dir );
  BOOST_CHECK( scan( request ).entries.empty() );

  std::filesystem::remove_all( dir );
}//cache_reused_until_files_change


/** A detector that is left out of a table because its row has an invalid number must not just be missing from the list. */
BOOST_AUTO_TEST_CASE( unreadable_rows_of_a_table )
{
  set_dirs();
  clearCache();

  const string titles = "#Name\tRelative Eff\teff.c name\tc0\tc1\tc2\tc3\tc4\tc5\tc6\tc7\tp0\tp1\tp2\tCalib Distance\tRadius (cm)\tG factor\n";
  const auto row = []( const string &name, const string &radius ) -> string {
    return name + "\t\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t" + radius + "\t0\n";
  };

  const string dir = make_temp_dir( "table_rows" );
  const string path = SpecUtils::append_path( dir, "site_effs.tsv" );
  const auto scan_table = [&]( const string &contents ) -> Snapshot {
    {
      ofstream output( path.c_str(), ios::binary );
      output << contents;
    }
    invalidatePath( path );
    ScanRequest request;
    request.locations.push_back( folder_location( dir, false ) );
    return scan( request );
  };//scan_table

  const Snapshot good = scan_table( titles + row( "One", "3.81" ) + row( "Two", "3.81" ) );
  BOOST_CHECK_EQUAL( good.entries.size(), 2u );
  BOOST_REQUIRE_EQUAL( good.locations.size(), 1u );
  BOOST_CHECK_EQUAL( good.locations[0].numUnreadable, 0u );

  const Snapshot partial = scan_table( titles + row( "One", "3.81" ) + row( "Two", "-3.81" ) );
  BOOST_CHECK_EQUAL( partial.entries.size(), 1u );
  BOOST_CHECK( find_entry( partial.entries, "One" ) && !find_entry( partial.entries, "Two" ) );
  BOOST_REQUIRE_EQUAL( partial.locations.size(), 1u );
  BOOST_CHECK_EQUAL( partial.locations[0].numDetectors, 1u );
  BOOST_CHECK_EQUAL( partial.locations[0].numUnreadable, 1u );  //"1 could not be read" is shown next to the folder

  // If none can be read, this already is said
  const Snapshot bad = scan_table( titles + row( "Two", "-3.81" ) );
  BOOST_CHECK( bad.entries.empty() );
  BOOST_REQUIRE_EQUAL( bad.locations.size(), 1u );
  BOOST_CHECK_EQUAL( bad.locations[0].numUnreadable, 1u );
  BOOST_REQUIRE_EQUAL( bad.unreadable.size(), 1u );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( bad.unreadable[0].error, "'Two'" ), bad.unreadable[0].error );

  // If a part of a detector can not be used, it is listed, with the reason
  const Snapshot no_setback = scan_table(
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "# Name,Lab\r\n"
    "# where x is energy in keV\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "Lab Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
    "Detector setback = 2.5 parsec.\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n" );
  BOOST_REQUIRE_EQUAL( no_setback.entries.size(), 1u );
  BOOST_REQUIRE_EQUAL( no_setback.entries[0].notes.size(), 1u );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( no_setback.entries[0].notes[0], "2.5 parsec" ), no_setback.entries[0].notes[0] );
  BOOST_REQUIRE_EQUAL( partial.entries.size(), 1u );
  BOOST_REQUIRE_EQUAL( partial.entries[0].notes.size(), 1u );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( partial.entries[0].notes[0], "'Two'" ), partial.entries[0].notes[0] );
  BOOST_REQUIRE( !good.entries.empty() );
  BOOST_CHECK( good.entries[0].notes.empty() );

  std::filesystem::remove_all( dir );
}//unreadable_rows_of_a_table


BOOST_AUTO_TEST_CASE( isocs_folder_layout )
{
  set_dirs();
  clearCache();

  // Genie 2000 keeps .par grids in DCG sub-folders, and every detector's record in one
  //  PARAMETERS\DETECTOR.txt; .ecc results can be anywhere below isocs\data.
  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path( det_eff, "mock.par" ) ),
                         "No test files found; pass --testfiledir=..." );

  const string root = make_temp_dir( "isocs" );
  const string data = SpecUtils::append_path( SpecUtils::append_path( root, "isocs" ), "data" );
  const string params = SpecUtils::append_path( data, "PARAMETERS" );
  const string dcg = SpecUtils::append_path( data, "DCG" );
  const string det1 = SpecUtils::append_path( dcg, "DET1" ), det2 = SpecUtils::append_path( dcg, "DET2" );
  const string geom = SpecUtils::append_path( SpecUtils::append_path( data, "GEOMETRY" ), "In-Situ" );
  for( const string &d : { params, det1, det2, geom } )
    std::filesystem::create_directories( d );

  const string grid = SpecUtils::append_path( det1, "mock.par" );
  std::filesystem::copy_file( SpecUtils::append_path( det_eff, "mock.par" ), grid );
  // A grid no record names: not listed, as guessing a record would show the wrong crystal.
  std::filesystem::copy_file( SpecUtils::append_path( det_eff, "mock.par" ),
                              SpecUtils::append_path( det2, "orphan.par" ) );
  std::filesystem::copy_file( SpecUtils::append_path( det_eff, "Detective-X_in-situ.ecc" ),
                              SpecUtils::append_path( geom, "Detective-X_in-situ.ecc" ) );

  // The mock record plus another detector's, so the record must be picked by the grid's name.
  const string detector_txt = SpecUtils::append_path( params, "DETECTOR.TXT" );
  {
    ifstream input( SpecUtils::append_path( det_eff, "mock_DETECTOR.txt" ).c_str(), ios::binary );
    ofstream output( detector_txt.c_str(), ios::binary );
    output << input.rdbuf()
           << "\r\nOtherDet,50.0,40.0,0,60.0,120.0,3.0,3.0,26,other.par,4, #\r\n"
              "ge,0.7,5.35, #\r\nal,0.5,2.7, #\r\n";
  }

  Location isocs;
  isocs.id = "ISOCS";
  isocs.path = data;
  isocs.isAuto = true;
  isocs.formats = FormatOther;

  ScanRequest request;
  request.locations.push_back( isocs );

  const Snapshot snap = scan( request );
  BOOST_REQUIRE_EQUAL( snap.locations.size(), 1u );
  BOOST_CHECK( snap.locations[0].found );
  BOOST_CHECK_EQUAL( snap.locations[0].numUnreadable, 1u );  // orphan.par
  BOOST_REQUIRE_EQUAL( snap.entries.size(), 2u );            // mock.par and the .ecc

  const Entry *par_entry = nullptr;
  for( const Entry &e : snap.entries )
  {
    BOOST_CHECK( e.origin == Origin::Isocs );
    if( e.path == grid )
      par_entry = &e;
  }
  BOOST_REQUIRE( par_entry && par_entry->summary );
  BOOST_CHECK_EQUAL( par_entry->companionPath, detector_txt );
  BOOST_CHECK( par_entry->summary->hasGeometry );
  BOOST_CHECK_CLOSE( par_entry->summary->crystal.diameter_cm, 5.0, 1.0E-3 );  // MockAngleCoax, not OtherDet

  // The grid is re-read when the DETECTOR.txt it uses changes.
  const size_t computed = numSummariesComputed();
  scan( request );
  BOOST_CHECK_EQUAL( numSummariesComputed(), computed );
  {
    ofstream output( detector_txt.c_str(), ios::binary | ios::app );
    output << "\r\n";
  }
  scan( request );
  BOOST_CHECK_EQUAL( numSummariesComputed(), computed + 1 );

  // A location of isocs\data\DCG still finds the PARAMETERS folder beside it.
  Location dcg_only = isocs;
  dcg_only.id = dcg_only.path = dcg;
  request.locations = { dcg_only };
  const Snapshot from_dcg = scan( request );
  BOOST_REQUIRE_EQUAL( from_dcg.entries.size(), 1u );
  BOOST_CHECK_EQUAL( from_dcg.entries[0].companionPath, detector_txt );

  std::filesystem::remove_all( root );
}//isocs_folder_layout


/** The database file can only be set once, so the tests that need one share it, each with its own user. */
void use_test_database()
{
  static bool s_have_set = false;
  if( !s_have_set )
    DataBaseUtils::setPreferenceDatabaseFile( SpecUtils::append_path( make_temp_dir( "db" ), "test.db" ) );
  s_have_set = true;
}//use_test_database()


#if( !defined(_WIN32) )
// Folders behind a symbolic link are found, however the link gives the folder; only a link to a folder it is within is skipped.
BOOST_AUTO_TEST_CASE( folders_behind_links )
{
  set_dirs();
  namespace fs = std::filesystem;

  const string work = make_temp_dir( "links" );
  const fs::path my_dets = fs::path( work ) / "Detectors_new", other = fs::path( work ) / "Detectors";
  fs::create_directories( my_dets / "versions" );
  fs::create_directories( other );
  fs::copy( generic_dir( "NaI 3x3" ), my_dets / "versions" / "v2", fs::copy_options::recursive );
  fs::copy( generic_dir( "NaI 2x2" ), other / "NaI 2x2", fs::copy_options::recursive );

  fs::create_directory_symlink( "versions/v2", my_dets / "plain" );  // As from `ln -s versions/v2 plain`
  fs::create_directory_symlink( "./versions/v2", my_dets / "dot" );
  fs::create_directory_symlink( fs::absolute( my_dets ) / "versions" / "v2", my_dets / "absolute" );
  fs::create_directory_symlink( "../Detectors", my_dets / "beside" );  // A name that "Detectors_new" starts with
  fs::create_directory_symlink( "..", my_dets / "parent" );
  fs::create_directory_symlink( ".", my_dets / "self" );

  set<string> names;
  for( const string &dir : SpecUtils::ls_directories_in_directory( my_dets.string() ) )
    names.insert( SpecUtils::filename( dir ) );
  for( const char * const name : { "versions", "dot", "absolute", "plain", "beside" } )
    BOOST_CHECK_MESSAGE( names.count( name ), "'" << name << "' was not listed" );
  for( const char * const name : { "parent", "self" } )
    BOOST_CHECK_MESSAGE( !names.count( name ), "'" << name << "' was listed" );

  // The detector behind the link is in the list of detectors
  clearCache();
  ScanRequest request;
  request.locations.push_back( folder_location( my_dets.string(), false ) );
  const Snapshot snap = scan( request );
  BOOST_CHECK( find_entry( snap.entries, "v2" ) );
  BOOST_CHECK( find_entry( snap.entries, "NaI 2x2" ) );
  clearCache();

  fs::remove_all( work );
}//folders_behind_links
#endif


BOOST_AUTO_TEST_CASE( database_rows_merge_and_cache )
{
  set_dirs();
  clearCache();

  use_test_database();
  auto sql = make_shared<DataBaseUtils::DbSession>();

  long long user_id = -1;
  {
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<InterSpecUser> user = sql->session()->add(
                       std::make_unique<InterSpecUser>( "drf-library-test", InterSpecDeviceType::Desktop ) );
    transaction.commit();
    user_id = user.id();
  }
  BOOST_REQUIRE_GE( user_id, 0 );

  auto add_row = [&]( const DetectorPeakResponse &drf ) -> long long {
    DataBaseUtils::DbTransaction transaction( *sql );
    auto row = std::make_unique<DetectorPeakResponse>( drf );
    row->m_user = static_cast<int>( user_id );
    Wt::Dbo::ptr<DetectorPeakResponse> ptr = sql->session()->add( std::move(row) );
    transaction.commit();
    return ptr.id();
  };

  // The built-in NaI 3x3, as the old GADRAS tab tagged it (UserAddedGadrasDrf) - must still fold into
  //  the built-in entry, which is now tagged DefaultGadrasDrf.
  const shared_ptr<DetectorPeakResponse> nai = load_generic( "NaI 3x3" );
  auto used_nai = make_shared<DetectorPeakResponse>( *nai );
  used_nai->setDrfSource( DetectorPeakResponse::DrfSource::UserAddedGadrasDrf );
  used_nai->updateLastUsedTimeToNow();
  const long long nai_row = add_row( *used_nai );

  // A customized copy of it.
  auto copy = make_shared<DetectorPeakResponse>( *used_nai );
  copy->setName( "NaI 3x3, my FWHM" );
  copy->setParentHashValue( used_nai->hashValue() );
  add_row( *copy );

  // A usage record of the shipped NaI 2x2 from before InterSpec's modeling of it changed (stand-in:
  //  a different description, so its hash matches nothing) - folds into the shipped entry by name.
  auto stale = make_shared<DetectorPeakResponse>( *load_generic( "NaI 2x2" ) );
  stale->setDescription( "as modeled by an older InterSpec" );
  stale->setDrfSource( DetectorPeakResponse::DrfSource::DefaultGadrasDrf );
  const long long stale_row = add_row( *stale );

  // A formula detector.
  auto formula = make_shared<DetectorPeakResponse>( "Bench HPGe", "Entered as a formula" );
  formula->setIntrinsicEfficiencyFormula( "exp(-1.2 - 0.6*log(x/1000))", 6.0*PhysicalUnits::cm,
                                          PhysicalUnits::keV, 0.0f, 0.0f,
                                          DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  formula->setDrfSource( DetectorPeakResponse::DrfSource::UserSpecifiedFormulaDrf );
  const long long formula_row = add_row( *formula );

  ScanRequest request;
  Location generic = folder_location( SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" ), true );
  generic.formats = FormatGadras;
  request.locations.push_back( generic );
  request.sql = sql;
  request.dbUserId = user_id;

  const size_t computed_start = numSummariesComputed();
  const Snapshot snap = scan( request );

  const Entry *nai_entry = find_entry( snap.entries, "NaI 3x3" );
  BOOST_REQUIRE( nai_entry );
  BOOST_CHECK( nai_entry->kind == EntryKind::GadrasFolder );
  BOOST_CHECK_EQUAL( nai_entry->dbId, nai_row );
  BOOST_CHECK_GT( nai_entry->lastUsedUtc, 0 );
  BOOST_CHECK_EQUAL( nai_entry->knownHashes.size(), 2 );

  size_t num_nai = 0;
  for( const Entry &e : snap.entries )
    num_nai += (e.summary && (e.summary->name == "NaI 3x3"));
  BOOST_CHECK_EQUAL( num_nai, 1 );

  const Entry *nai2x2 = find_entry( snap.entries, "NaI 2x2" );
  BOOST_REQUIRE( nai2x2 );
  BOOST_CHECK( nai2x2->kind == EntryKind::GadrasFolder );
  BOOST_CHECK_EQUAL( nai2x2->dbId, stale_row );

  const Entry *copy_entry = find_entry( snap.entries, "NaI 3x3, my FWHM" );
  BOOST_REQUIRE( copy_entry );
  BOOST_CHECK( copy_entry->kind == EntryKind::DbRow );
  BOOST_CHECK( copy_entry->origin == Origin::UserMade );
  const int parent = parentIndex( snap.entries, static_cast<size_t>( copy_entry - &snap.entries[0] ) );
  BOOST_REQUIRE_GE( parent, 0 );
  BOOST_CHECK_EQUAL( snap.entries[static_cast<size_t>(parent)].id, nai_entry->id );

  const Entry *formula_entry = find_entry( snap.entries, "Bench HPGe" );
  BOOST_REQUIRE( formula_entry );
  BOOST_CHECK( formula_entry->origin == Origin::UserMade );
  BOOST_CHECK_EQUAL( formula_entry->dbId, formula_row );

  // The database row loads.
  shared_ptr<const DetectorPeakResponse> loaded;
  BOOST_REQUIRE_NO_THROW( loaded = loadDrf( *formula_entry, sql ) );
  BOOST_REQUIRE( loaded );
  BOOST_CHECK_EQUAL( loaded->hashValue(), formula->hashValue() );

  // Scanning again reads nothing.
  const size_t computed_after_first = numSummariesComputed();
  BOOST_CHECK_GT( computed_after_first, computed_start );
  const Snapshot again = scan( request );
  BOOST_CHECK_EQUAL( again.entries.size(), snap.entries.size() );
  BOOST_CHECK_EQUAL( numSummariesComputed(), computed_after_first );

  // Using a detector updates only its last-used time - no re-read - and it shows.
  {
    DataBaseUtils::DbTransaction transaction( *sql );
    sql->session()->execute( "UPDATE DetectorPeakResponse SET m_lastUsedUtc = ? WHERE id = ?" )
                    .bind( static_cast<long long>(4102444800LL) ).bind( formula_row );
    transaction.commit();
  }
  const Snapshot used = scan( request );
  BOOST_CHECK_EQUAL( numSummariesComputed(), computed_after_first );
  BOOST_CHECK_EQUAL( find_entry( used.entries, "Bench HPGe" )->lastUsedUtc, 4102444800LL );

  // Changing a row's content (here, its appearance-free description) re-reads just that row.
  {
    DataBaseUtils::DbTransaction transaction( *sql );
    Wt::Dbo::ptr<DetectorPeakResponse> row = sql->session()->find<DetectorPeakResponse>()
                                                .where( "id = ?" ).bind( formula_row ).resultValue();
    row.modify()->setDescription( "Now with a longer description than before" );
    transaction.commit();
  }
  const Snapshot changed = scan( request );
  BOOST_CHECK_EQUAL( numSummariesComputed(), computed_after_first + 1 );
  BOOST_CHECK_EQUAL( find_entry( changed.entries, "Bench HPGe" )->summary->description,
                     "Now with a longer description than before" );

  // A suggestion matching a listed detector marks it; one matching nothing is added.
  ScanRequest with_suggestions = request;
  with_suggestions.suggestions.push_back( Suggestion{ nai, SuggestDefaultForType } );
  auto from_file = make_shared<DetectorPeakResponse>( *formula );
  from_file->setName( "Factory efficiency" );
  with_suggestions.suggestions.push_back( Suggestion{ from_file, SuggestInSpectrumFile } );
  const Snapshot suggested = scan( with_suggestions );
  BOOST_CHECK_EQUAL( find_entry( suggested.entries, "NaI 3x3" )->suggestReasons, SuggestDefaultForType );
  const Entry *file_entry = find_entry( suggested.entries, "Factory efficiency" );
  BOOST_REQUIRE( file_entry );
  BOOST_CHECK( file_entry->kind == EntryKind::InMemory );
  BOOST_CHECK( file_entry->origin == Origin::ThisSpectrum );
  BOOST_CHECK_EQUAL( loadDrf( *file_entry, nullptr ).get(), from_file.get() );

  sql.reset();
}//database_rows_merge_and_cache


/** Using a detector writes its database row again, with the new last-used time; what this version of InterSpec could not
 read of the row (e.g., as a later version wrote it) must still be in there. */
BOOST_AUTO_TEST_CASE( unreadable_parts_of_database_rows )
{
  set_dirs();

  use_test_database();

  long long user_id = -1;
  {
    DataBaseUtils::DbSession sql;
    DataBaseUtils::DbTransaction transaction( sql );
    Wt::Dbo::ptr<InterSpecUser> user = sql.session()->add(
                       std::make_unique<InterSpecUser>( "drf-row-test", InterSpecDeviceType::Desktop ) );
    transaction.commit();
    user_id = user.id();
  }
  BOOST_REQUIRE_GE( user_id, 0 );

  DetectorPeakResponse det( "Four elements", "An array" );
  det.fromExpOfLogPowerSeries( { -1.2f, -0.61f, -0.053f }, { 0.01f, 0.02f, 0.003f }, 25.0*PhysicalUnits::cm,
                               5.0f*static_cast<float>(PhysicalUnits::cm), static_cast<float>(PhysicalUnits::MeV),
                               50.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  det.setEfficiencyMultiple( 4.0 );

  // All that matters of a row, straight from the database
  const auto row_content = []( const long long id, const bool with_hash = true ) -> string {
    DataBaseUtils::DbSession sql;
    DataBaseUtils::DbTransaction transaction( sql );
    const string answer = sql.session()->query<string>( string("SELECT ") + (with_hash ? "Hash || ';' || " : "")
          + "m_efficiencyForm || ';' || m_efficiencyEnergyUnits || ';' || m_energyEfficiencies || ';'"
          " || m_efficiencyFormula || ';' || m_expOfLogPowerSeriesCoeffs || ';' || m_expOfLogPowerSeriesUncerts || ';'"
          " || m_drfExtra FROM DetectorPeakResponse" ).where( "id = ?" ).bind( id ).resultValue();
    transaction.commit();
    return answer;
  };//row_content

  // The rows of the user, other than `not_id`
  const auto other_rows = [user_id]( const long long not_id ) -> vector<long long> {
    DataBaseUtils::DbSession sql;
    DataBaseUtils::DbTransaction transaction( sql );
    const auto rows = sql.session()->query<long long>( "SELECT id FROM DetectorPeakResponse" )
                            .where( "InterSpecUser_id = ? AND id <> ?" ).bind( user_id ).bind( not_id ).resultList();
    const vector<long long> answer( rows.begin(), rows.end() );
    transaction.commit();
    return answer;
  };//other_rows

  const string later_response = "<CeeLoResponse version=\"99\"><EfficiencyScale>4</EfficiencyScale>"
                                "<New a=\"1 &lt; 2\">b &amp; c</New></CeeLoResponse>";
  struct Extras{ string xml; bool usable; };
  const vector<Extras> extras = {
    { "<DrfExtra><EfficiencyMultiple>x4</EfficiencyMultiple></DrfExtra>", false },
    { "<DrfExtra><CeeLoResponse version=\"99\"><EfficiencyScale/></CeeLoResponse></DrfExtra>", false },
    { "<DrfExtra>" + later_response + "</DrfExtra>", true },
    { "<DrfExtra><EfficiencyMultiple>4</EfficiencyMultiple><AddedLater>1</AddedLater></DrfExtra>", true },
    { "<DrfExtra><EfficiencyMultiple>4</EfficiencyMultiple><CeeLoGeometry>abc</CeeLoGeometry>"
      "<GeometryDisabled>1</GeometryDisabled></DrfExtra>", true }
  };

  for( const Extras &extra : extras )
  {
    BOOST_TEST_CONTEXT( extra.xml )
    {
      long long id = -1;
      {
        DataBaseUtils::DbSession sql;
        DataBaseUtils::DbTransaction transaction( sql );
        auto new_row = make_unique<DetectorPeakResponse>( det );
        new_row->m_user = static_cast<int>( user_id );
        const Wt::Dbo::ptr<DetectorPeakResponse> row = sql.session()->add( std::move(new_row) );
        row.flush();
        id = row.id();
        sql.session()->execute( "UPDATE DetectorPeakResponse SET m_drfExtra = ? WHERE id = ?" ).bind( extra.xml ).bind( id );
        transaction.commit();
      }

      const string original = row_content( id ), original_no_hash = row_content( id, false );
      BOOST_REQUIRE( SpecUtils::contains( original, extra.xml.c_str() ) );
      BOOST_REQUIRE( SpecUtils::contains( original, "-0.61" ) );

      auto sql = make_shared<DataBaseUtils::DbSession>();
      shared_ptr<DetectorPeakResponse> drf;
      {
        DataBaseUtils::DbTransaction transaction( *sql );
        drf = make_shared<DetectorPeakResponse>( *sql->session()->find<DetectorPeakResponse>()
                                                     .where( "id = ?" ).bind( id ).resultValue() );
        transaction.commit();
      }
      BOOST_CHECK_EQUAL( drf->isValid(), extra.usable );
      BOOST_CHECK_EQUAL( drf->hashValue(), det.hashValue() );
      if( extra.usable )
        BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.7f ), det.farFieldIntrinsicEfficiency( 661.7f ), 1.0E-3 );

      // The row is only marked as used
      BOOST_REQUIRE( DrfSelect::updateLastUsedTimeOrAddToDb( drf, user_id, sql ) );
      BOOST_CHECK_EQUAL( row_content( id ), original );
      BOOST_CHECK( other_rows( id ).empty() );

      // Renaming makes another detector of it.  Its row must not look like one that is fine, if it is not.
      auto renamed = make_shared<DetectorPeakResponse>( *drf );
      renamed->setName( "Renamed" );
      BOOST_REQUIRE( DrfSelect::updateLastUsedTimeOrAddToDb( renamed, user_id, sql ) );
      BOOST_CHECK_EQUAL( row_content( id ), original );
      vector<long long> new_ids = other_rows( id );
      BOOST_REQUIRE_EQUAL( new_ids.size(), 1u );
      if( extra.usable )
        BOOST_CHECK( SpecUtils::contains( row_content( new_ids[0] ), "<EfficiencyMultiple>4</EfficiencyMultiple>" ) );
      else
        BOOST_CHECK_EQUAL( row_content( new_ids[0], false ), original_no_hash );

      // If the row is gone, or it is for another user, it is added with all it had
      {
        DataBaseUtils::DbTransaction transaction( *sql );
        sql->session()->execute( "DELETE FROM DetectorPeakResponse WHERE InterSpecUser_id = ?" ).bind( user_id );
        transaction.commit();
      }
      auto new_sql = make_shared<DataBaseUtils::DbSession>();
      BOOST_REQUIRE( DrfSelect::updateLastUsedTimeOrAddToDb( drf, user_id, new_sql ) );
      new_ids = other_rows( -1 );
      BOOST_REQUIRE_EQUAL( new_ids.size(), 1u );
      BOOST_CHECK_EQUAL( row_content( new_ids[0] ), original );
      {
        DataBaseUtils::DbTransaction transaction( *new_sql );
        new_sql->session()->execute( "DELETE FROM DetectorPeakResponse WHERE InterSpecUser_id = ?" ).bind( user_id );
        transaction.commit();
      }
    }//BOOST_TEST_CONTEXT
  }//for( const Extras &extra : extras )
}//unreadable_parts_of_database_rows


/** The numbers of a detector must come back from the database exactly as they were, as they do from a file (see
 `test_xml_numbers_are_exact` in test_DetectorPeakResponse.cpp); or a detector and its copy have different hashes, once
 they are both renamed. */
BOOST_AUTO_TEST_CASE( database_numbers_are_exact )
{
  set_dirs();

  use_test_database();

  DataBaseUtils::DbSession write_sql, read_sql;
  long long user_id = -1;
  {
    DataBaseUtils::DbTransaction transaction( write_sql );
    Wt::Dbo::ptr<InterSpecUser> user = write_sql.session()->add(
                       std::make_unique<InterSpecUser>( "drf-numbers-test", InterSpecDeviceType::Desktop ) );
    transaction.commit();
    user_id = user.id();
  }
  BOOST_REQUIRE_GE( user_id, 0 );

  size_t num_curves = 0, num_fwhm = 0, num_others = 0, num_hashes = 0;
  const size_t num_detectors = 100;
  for( size_t i = 0; i < num_detectors; ++i )
  {
    const float vary = 1.0f + 0.00123457f*i;
    DetectorPeakResponse drf( "Det", "" );
    if( i % 2 )
    {
      drf.fromExpOfLogPowerSeries( { -1.6789f*vary, -0.65432f*vary, -0.098765f*vary }, { 0.0123457f*vary, 0.0234568f*vary, 0.0345679f*vary },
                                   254.321f*vary, 76.2f*vary, static_cast<float>(PhysicalUnits::MeV), 50.0f, 3000.0f,
                                   DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    }else
    {
      vector<DetectorPeakResponse::EnergyEffPoint> points( 5 );
      for( size_t j = 0; j < points.size(); ++j )
      {
        points[j].energy = (59.541f + 321.987f*j)*vary;
        points[j].efficiency = 0.312345f*vary / (j + 1);
      }
      drf.setEfficiencyPoints( points, 76.2f*vary, 0.0, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    }
    drf.setFwhmCoefficients( { 1.54321f*vary, 0.254321f*vary, 0.512345f*vary }, DetectorPeakResponse::kGadrasResolutionFcn,
                             { 0.0154321f*vary, 0.00254321f*vary, 0.00512345f*vary } );

    long long id = -1;
    {
      DataBaseUtils::DbTransaction transaction( write_sql );
      auto row = make_unique<DetectorPeakResponse>( drf );
      row->m_user = static_cast<int>( user_id );
      const Wt::Dbo::ptr<DetectorPeakResponse> ptr = write_sql.session()->add( std::move(row) );
      transaction.commit();
      id = ptr.id();
    }

    DetectorPeakResponse from_db;
    {
      DataBaseUtils::DbTransaction transaction( read_sql );
      from_db = *read_sql.session()->find<DetectorPeakResponse>().where( "id = ?" ).bind( id ).resultValue();
      transaction.commit();
    }
    BOOST_CHECK_EQUAL( from_db.hashValue(), drf.hashValue() );  //this is saved

    num_curves += !(*from_db.efficiencyCurve() == *drf.efficiencyCurve());
    num_fwhm += ((from_db.resolutionFcnCoefficients() != drf.resolutionFcnCoefficients())
                 || (from_db.resolutionFcnUncertainties() != drf.resolutionFcnUncertainties()));
    num_others += ((from_db.detectorDiameter() != drf.detectorDiameter())
                   || (from_db.absoluteEfficiencyDistance() != drf.absoluteEfficiencyDistance()));

    from_db.setName( "Renamed" );
    drf.setName( "Renamed" );
    num_hashes += (from_db.hashValue() != drf.hashValue());
  }//for( size_t i = 0; i < num_detectors; ++i )

  BOOST_CHECK_MESSAGE( num_curves == 0, num_curves << " of " << num_detectors << " detectors have another efficiency curve after they are read" );
  BOOST_CHECK_MESSAGE( num_fwhm == 0, num_fwhm << " of " << num_detectors << " detectors have another FWHM after they are read" );
  BOOST_CHECK_MESSAGE( num_others == 0, num_others << " of " << num_detectors << " detectors have another diameter or distance after they are read" );
  BOOST_CHECK_MESSAGE( num_hashes == 0, num_hashes << " of " << num_detectors << " detectors have another hash after they are renamed" );
}//database_numbers_are_exact


/** Same, for the distance of an absolute efficiency, and the setback, which are used with the precision of a double. */
BOOST_AUTO_TEST_CASE( database_distances_are_exact )
{
  set_dirs();

  use_test_database();

  DataBaseUtils::DbSession write_sql, read_sql;
  long long user_id = -1;
  {
    DataBaseUtils::DbTransaction transaction( write_sql );
    Wt::Dbo::ptr<InterSpecUser> user = write_sql.session()->add(
                       std::make_unique<InterSpecUser>( "drf-distances-test", InterSpecDeviceType::Desktop ) );
    transaction.commit();
    user_id = user.id();
  }
  BOOST_REQUIRE_GE( user_id, 0 );

  // {distance, setback}, in cm; a distance of zero is for an intrinsic efficiency
  //  (0.44f mm is a float, as read from a row of a released version)
  const vector<pair<double,double>> placements = { { 33.33, 0.0 }, { 0.0, 1.44 }, { 33.33, 1.44 }, { 25.4, 0.35 }, { 25.0, 0.5 },
                                                   { 0.0, 0.044 }, { 33.33, 0.003 }, { 0.0, 0.44f/PhysicalUnits::cm } };
  for( const pair<double,double> &placement : placements )
  {
    BOOST_TEST_CONTEXT( "Distance " << placement.first << " cm, setback " << placement.second << " cm" )
    {
      const DetectorPeakResponse::EffGeometryType geom = (placement.first > 0.0) ? DetectorPeakResponse::EffGeometryType::FarFieldAbsolute
                                                                                : DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
      DetectorPeakResponse drf( "Det", "" );
      drf.fromExpOfLogPowerSeries( { -1.6789f, -0.65432f, -0.098765f }, {}, placement.first*PhysicalUnits::cm, 76.2f,
                                   static_cast<float>(PhysicalUnits::MeV), 50.0f, 3000.0f, geom );
      drf.setDetectorSetback( placement.second*PhysicalUnits::cm );

      long long id = -1;
      {
        DataBaseUtils::DbTransaction transaction( write_sql );
        auto row = make_unique<DetectorPeakResponse>( drf );
        row->m_user = static_cast<int>( user_id );
        const Wt::Dbo::ptr<DetectorPeakResponse> ptr = write_sql.session()->add( std::move(row) );
        transaction.commit();
        id = ptr.id();
      }

      DetectorPeakResponse from_db;
      {
        DataBaseUtils::DbTransaction transaction( read_sql );
        from_db = *read_sql.session()->find<DetectorPeakResponse>().where( "id = ?" ).bind( id ).resultValue();
        transaction.commit();
      }
      BOOST_CHECK_EQUAL( from_db.hashValue(), drf.hashValue() );  //this is saved
      BOOST_CHECK_EQUAL( from_db.absoluteEfficiencyDistance(), drf.absoluteEfficiencyDistance() );
      BOOST_CHECK_EQUAL( from_db.detectorSetback(), drf.detectorSetback() );

      from_db.setName( "Renamed" );
      drf.setName( "Renamed" );
      BOOST_CHECK_EQUAL( from_db.hashValue(), drf.hashValue() );

      // Released versions read these numbers as floats
      string text;
      {
        DataBaseUtils::DbTransaction transaction( read_sql );
        text = read_sql.session()->query<string>( "SELECT m_expOfLogPowerSeriesUncerts FROM DetectorPeakResponse" )
                                  .where( "id = ?" ).bind( id ).resultValue();
        transaction.commit();
      }
      vector<float> values, expected;
      if( placement.first > 0.0 )
        expected.push_back( static_cast<float>( placement.first*PhysicalUnits::cm ) );
      if( placement.second > 0.0 )
        expected.push_back( static_cast<float>( placement.second*PhysicalUnits::cm ) );
      BOOST_CHECK_MESSAGE( SpecUtils::split_to_floats( text, values ), text );
      BOOST_REQUIRE_EQUAL( values.size(), expected.size() );
      for( size_t i = 0; i < values.size(); ++i )
        BOOST_CHECK_CLOSE( values[i], expected[i], 1.0E-4 );

      // And their rows are still read as the floats they were written from
      {
        DataBaseUtils::DbTransaction transaction( write_sql );
        write_sql.session()->execute( "UPDATE DetectorPeakResponse SET m_expOfLogPowerSeriesUncerts = ? WHERE id = ?" )
                           .bind( string("333.3 14.4").substr( (values.size() > 1) ? 0 : 6 ) ).bind( id );
        transaction.commit();
      }
      DetectorPeakResponse old_row;
      {
        DataBaseUtils::DbTransaction transaction( write_sql );
        write_sql.session()->rereadAll();
        old_row = *write_sql.session()->find<DetectorPeakResponse>().where( "id = ?" ).bind( id ).resultValue();
        transaction.commit();
      }
      const double last = (placement.second > 0.0) ? old_row.detectorSetback() : old_row.absoluteEfficiencyDistance();
      BOOST_CHECK_EQUAL( last, static_cast<double>( 14.4f ) );
      if( values.size() > 1 )
        BOOST_CHECK_EQUAL( old_row.absoluteEfficiencyDistance(), static_cast<double>( 333.3f ) );
    }//BOOST_TEST_CONTEXT
  }//for( const pair<double,double> &placement : placements )

  // The zeros at the start of a small number are not digits of it
  for( const double value : { 0.0, 0.44, 0.3, 0.05, 0.001, 1.0E-7, 14.4, 333.3, 1.0E10 } )
  {
    for( const double number : { value, static_cast<double>( static_cast<float>(value) ) } )
    {
      const string text = DetectorPeakResponse::doubleToDbText( number );
      const vector<double> numbers = DetectorPeakResponse::doublesFromDbText( "0.0123456789 " + text );
      BOOST_REQUIRE_EQUAL( numbers.size(), 2u );
      BOOST_CHECK_MESSAGE( numbers[1] == number, text );
    }
  }//for( loop over numbers )
}//database_distances_are_exact


BOOST_AUTO_TEST_CASE( merge_entries )
{
  using DrfSource = DetectorPeakResponse::DrfSource;
  vector<Entry> located{
    synthetic( "gadras:a", "NaI 3x3", 1, 0, Origin::BuiltIn, 0, true, DrfSource::DefaultGadrasDrf, {11} ),
    synthetic( "gadras:b", "HPGe 40%", 2, 0, Origin::BuiltIn, 0, true, DrfSource::DefaultGadrasDrf, {4} )
  };
  vector<Entry> db{
    synthetic( "db:3", "HPGe 40%", 4, 0, Origin::UserMade, 900, false, DrfSource::UserAddedGadrasDrf ), // B, other source
    synthetic( "db:4", "HPGe 40%", 5, 0, Origin::UserMade, 100, false, DrfSource::DefaultGadrasDrf ),   // B, stale
    synthetic( "db:5", "Bench", 6, 0, Origin::UserMade, 50, false, DrfSource::UserSpecifiedFormulaDrf ),
    synthetic( "db:6", "HPGe 40%", 7, 0, Origin::UserMade, 10, false, DrfSource::UserImportedGadrasDrf ) // not B
  };
  db[0].dbId = 3;
  db[1].dbId = 4;
  db[2].dbId = 5;
  db[3].dbId = 6;
  for( Entry &e : located )
    e.kind = EntryKind::GadrasFolder;
  for( Entry &e : db )
    e.kind = EntryKind::DbRow;

  const vector<Entry> merged = mergeEntries( located, db, {} );
  BOOST_REQUIRE_EQUAL( merged.size(), 4 );
  BOOST_CHECK_EQUAL( merged[1].dbId, 3 );            // the newest matching row
  BOOST_CHECK_EQUAL( merged[1].lastUsedUtc, 900 );
  BOOST_CHECK_EQUAL( merged[1].knownHashes.size(), 3 ); // 2, alias 4, stale 5
  BOOST_CHECK_EQUAL( merged[2].summary->name, "Bench" );
  BOOST_CHECK( merged[2].origin == Origin::UserMade );
  BOOST_CHECK_EQUAL( merged[3].dbId, 6 );            // an import is never folded by name
  BOOST_CHECK( merged[3].origin == Origin::UserMade );
}//merge_entries


BOOST_AUTO_TEST_CASE( rows_groups_nesting_and_filters )
{
  vector<Entry> e{
    synthetic( "a", "NaI 3x3", 1, 0, Origin::BuiltIn, 0, true ),          // 0
    synthetic( "b", "HPGe 40%", 2, 0, Origin::BuiltIn, 900, true ),       // 1
    synthetic( "c", "NaI 3x3, my FWHM", 3, 1, Origin::UserMade, 500 ),    // 2: copy of a
    synthetic( "f", "Bench", 6, 0, Origin::UserMade, 0 ),                 // 3
    synthetic( "g", "NaI 3x3, jig", 7, 3, Origin::UserMade, 0 ),          // 4: copy of c
    synthetic( "h", "Zeta", 8, 0, Origin::Isocs, 0, true ),               // 5
    synthetic( "s", "Factory", 9, 0, Origin::ThisSpectrum, 0 )            // 6
  };
  e[6].suggestReasons = SuggestInSpectrumFile;

  Filter all;
  const map<string,bool> none;

  // Default: suggested, recent (family last-used: a's copy was used), then the rest by name.
  //  Both copies (including the copy of a copy) nest under "NaI 3x3", collapsed.
  check_rows( describe( e, buildRows( e, all, none, "", "" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%", "NaI 3x3", "(2)",
                "[Everything]", "Bench", "Zeta" } );

  // Picking a copy (or it being in use) opens its family.
  check_rows( describe( e, buildRows( e, all, none, "c", "" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%", "NaI 3x3", "(2 open)", "+NaI 3x3, jig", "+NaI 3x3, my FWHM",
                "[Everything]", "Bench", "Zeta" } );
  check_rows( describe( e, buildRows( e, all, none, "", "g" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%", "NaI 3x3", "(2 open)", "+NaI 3x3, jig", "+NaI 3x3, my FWHM",
                "[Everything]", "Bench", "Zeta" } );

  // ... unless the user closed it.
  check_rows( describe( e, buildRows( e, all, { {"a", false} }, "c", "" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%", "NaI 3x3", "(2)",
                "[Everything]", "Bench", "Zeta" } );

  // "Made by you": the originals are filtered out, so the copies are listed on their own.
  Filter mine;
  mine.allOrigins = false;
  mine.origin = Origin::UserMade;
  check_rows( describe( e, buildRows( e, mine, none, "", "" ) ),
              { "[Recent]", "copy:NaI 3x3, my FWHM",
                "[Everything]", "Bench", "copy:NaI 3x3, jig" } );

  // "With geometry" combines with the chip.
  Filter geom;
  geom.withGeometry = true;
  check_rows( describe( e, buildRows( e, geom, none, "", "" ) ),
              { "[Recent]", "HPGe 40%", "NaI 3x3", "(2)",
                "[Everything]", "Zeta" } );
  geom.allOrigins = false;
  geom.origin = Origin::Isocs;
  check_rows( describe( e, buildRows( e, geom, none, "", "" ) ), { "[All]", "Zeta" } );

  // Search: every word must match, case-insensitively; extra text (e.g. a translated label) counts.
  Filter search;
  search.query = "nai FWHM";
  check_rows( describe( e, buildRows( e, search, none, "", "" ) ), { "[Recent]", "copy:NaI 3x3, my FWHM" } );
  search.query = "isocs";
  check_rows( describe( e, buildRows( e, search, none, "", "" ) ), {} );
  const ExtraSearchText labels = []( const Entry &entry ) -> string {
    return (entry.origin == Origin::Isocs) ? "ISOCS" : "";
  };
  check_rows( describe( e, buildRows( e, search, none, "", "", labels ) ), { "[All]", "Zeta" } );

  // "Recently used" is capped; the overflow is listed with everything else.
  Filter capped;
  capped.maxRecent = 1;
  check_rows( describe( e, buildRows( e, capped, none, "", "" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%",
                "[Everything]", "Bench", "NaI 3x3", "(2)", "Zeta" } );

  // Hidden entries (a hidden location) are left out, and their copies are listed on their own.
  vector<Entry> hidden = e;
  hidden[0].hidden = true;
  check_rows( describe( hidden, buildRows( hidden, all, none, "", "" ) ),
              { "[Suggested]", "Factory",
                "[Recent]", "HPGe 40%", "copy:NaI 3x3, my FWHM", "(1)",
                "[Everything]", "Bench", "Zeta" } );
}//rows_groups_nesting_and_filters



BOOST_AUTO_TEST_CASE( location_settings_round_trip )
{
  set_dirs();

  const string dir = make_temp_dir( "locs" );
  const string table = SpecUtils::append_path( dir, "site.tsv" );
  { ofstream out( table.c_str() ); out << "#nothing\n"; }

  // Entries as the preference stores them; blanks and repeats are tolerated
  const string pref = dir + ";  !" + table + " ;;gadras:C:\\GADRAS\\Old;@ISOCS=D:\\GENIE2K\\isocs\\data;!@ANGLE;"
                      + dir + ";!@";
  const LocationSettings settings = parseLocationSettings( pref );

  BOOST_REQUIRE_EQUAL( settings.userLocations.size(), 3u );
  BOOST_CHECK_EQUAL( settings.userLocations[0].path, dir );
  BOOST_CHECK( !settings.userLocations[0].hidden );
  BOOST_CHECK_EQUAL( settings.userLocations[0].formats, uint32_t(FormatAll) );
  BOOST_CHECK_EQUAL( settings.userLocations[1].path, table );
  BOOST_CHECK( settings.userLocations[1].hidden );
  BOOST_CHECK_EQUAL( settings.userLocations[2].path, "C:\\GADRAS\\Old" );
  BOOST_CHECK_EQUAL( settings.userLocations[2].formats, uint32_t(FormatGadras) );
  BOOST_CHECK( settings.hiddenStandard == set<string>{ "ANGLE" } );
  BOOST_REQUIRE_EQUAL( settings.standardPaths.size(), 1u );
  BOOST_CHECK_EQUAL( settings.standardPaths.at("ISOCS"), "D:\\GENIE2K\\isocs\\data" );

  // Writing and reading back gives the same settings
  const string written = serializeLocationSettings( settings );
  BOOST_CHECK( parseLocationSettings( written ) == settings );
  BOOST_CHECK( parseLocationSettings( "" ) == LocationSettings() );

  // Applied to standard locations: a hidden one and a located one, then the user's own; a user
  //  location that is a standard one is not listed twice.
  vector<Location> standard( 3 );
  standard[0].id = standard[0].path = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  standard[1].id = "ISOCS";
  standard[1].path = "C:\\GENIE2K\\isocs\\data";
  standard[2].id = "ANGLE";
  standard[2].path = "C:\\Users\\x\\Documents\\ANGLE";
  LocationSettings with_dup = settings;
  Location dup;
  dup.id = dup.path = standard[0].path;
  with_dup.userLocations.push_back( dup );

  const vector<Location> applied = applyLocationSettings( standard, with_dup );
  BOOST_REQUIRE_EQUAL( applied.size(), 3u + 3u );
  BOOST_CHECK( !applied[0].hidden );
  BOOST_CHECK_EQUAL( applied[1].path, "D:\\GENIE2K\\isocs\\data" );
  BOOST_CHECK( applied[2].hidden );
  BOOST_CHECK( applied[3].isFolder );    //dir
  BOOST_CHECK( !applied[4].isFolder );   //site.tsv
  BOOST_CHECK( applied[4].role == LocationRole::User );

  std::filesystem::remove_all( dir );
}//location_settings_round_trip


/** What could not be read of a Detector.dat is said wherever a folder with a detector is loaded: in the Library, and by the batch tools. */
BOOST_AUTO_TEST_CASE( GadrasFolderWithBadValue )
{
  set_dirs();
  clearCache();

  const string root = make_temp_dir( "bad_value" );
  const string dir = SpecUtils::append_path( root, "Odd detector" );
  std::filesystem::create_directories( dir );
  for( const char * const file : { "Detector.dat", "Efficiency.csv" } )
    std::filesystem::copy_file( SpecUtils::append_path( generic_dir("NaI 3x3"), file ), SpecUtils::append_path( dir, file ) );

  ScanRequest request;
  request.locations.push_back( folder_location( root, false ) );
  const auto library_notes = [&request]() -> vector<string> {
    const Snapshot found = scan( request );
    BOOST_REQUIRE_EQUAL( found.unreadable.size(), 0 );
    BOOST_REQUIRE_EQUAL( found.entries.size(), 1 );
    BOOST_CHECK_EQUAL( found.entries.front().error, "" );
    return found.entries.front().notes;
  };//library_notes
  const auto batch_notes = [&dir]() -> vector<string> {
    vector<string> notes;
    shared_ptr<DetectorPeakResponse> drf;
    BOOST_REQUIRE_NO_THROW( drf = BatchActivity::init_drf_from_name( dir, "", &notes ) );
    BOOST_REQUIRE( drf && drf->isValid() );
    return notes;
  };//batch_notes

  BOOST_CHECK( library_notes().empty() );
  BOOST_CHECK( batch_notes().empty() );

  // Parameter 22, "clutter", is not used
  {
    const string path = SpecUtils::append_path( dir, "Detector.dat" );
    string contents;
    {
      ifstream input( path.c_str(), ios::in | ios::binary );
      contents.assign( istreambuf_iterator<char>(input), istreambuf_iterator<char>() );
    }
    const size_t pos = contents.find( "\n 22" );
    BOOST_REQUIRE( pos != string::npos );
    contents.replace( pos + 4, 13, "          NaN" );
    ofstream output( path.c_str(), ios::out | ios::binary | ios::trunc );
    output << contents;
  }
  clearCache();

  for( const vector<string> &notes : { library_notes(), batch_notes() } )
  {
    BOOST_CHECK_EQUAL( notes.size(), 1 );
    BOOST_CHECK_MESSAGE( !notes.empty() && SpecUtils::icontains( notes.front(), "clutter" ), "There is no note that names the field" );
  }

  std::filesystem::remove_all( root );
}//BOOST_AUTO_TEST_CASE( GadrasFolderWithBadValue )
