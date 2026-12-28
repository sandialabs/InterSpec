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

/* Tests of `DrfImport` - identifying detector-efficiency files, pairing a file with its companion
 (Efficiency.csv + Detector.dat, .par + DETECTOR.txt), and building DRFs from the user's choices -
 which is everything the DRF import GUI does except the widgets.
 */

// Must be defined before Windows.h (or any header that includes it) is included
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#define BOOST_TEST_MODULE TestDrfImport
#include <boost/test/included/unit_test.hpp>

#include <cmath>
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <cstring>
#include <fstream>
#include <sstream>
#include <iterator>
#include <algorithm>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "io/DetectorResponse.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfImport.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

#include <Wt/WText.h>
#include <Wt/WLineEdit.h>
#include <Wt/WComboBox.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DrfImportWidget.h"

#include "ParTestUtils.h"

using namespace std;
using DrfImport::FileKind;
using DrfImport::Status;
using DrfImport::Interpretation;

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

  if( g_test_file_dir.empty() )
  {
    for( const char * const d : { "test_data", "../test_data", "../../test_data" } )
    {
      if( SpecUtils::is_directory( SpecUtils::append_path(d, "det_eff") ) )
      {
        g_test_file_dir = d;
        break;
      }
    }
  }//if( g_test_file_dir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(g_data_dir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << g_data_dir << "'; pass --datadir=" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_directory( SpecUtils::append_path(g_test_file_dir, "det_eff") ),
                         "No det_eff in '" << g_test_file_dir << "'; pass --testfiledir=" );

  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( g_data_dir ) );
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( g_data_dir, "sandia.decay.xml" ) );
}//set_dirs()


shared_ptr<const DrfImport::ParsedFile> parse_path( const string &path )
{
  return DrfImport::parseFile( SpecUtils::filename( path ), DrfImport::readFile( path ), false );
}


shared_ptr<const DrfImport::ParsedFile> parse_text( const string &name, const string &contents )
{
  return DrfImport::parseFile( name, make_shared<const string>( contents ), false );
}


bool offers( const DrfImport::Source &src, const Interpretation interp )
{
  return std::find( begin(src.interpretations), end(src.interpretations), interp )
         != end(src.interpretations);
}


/** A comma-separated file as a spreadsheet program saves it again: each row is padded with blank cells to the width of
 the widest one, and a cell with a quote in it is quoted.  Cells of `csv` can not have a comma in them. */
string resave_csv( const string &csv, const string &delim )
{
  vector<string> lines;
  SpecUtils::split_no_delim_compress( lines, csv, "\n" );
  string answer;
  for( string line : lines )
  {
    SpecUtils::trim( line );
    vector<string> cells;
    SpecUtils::split_no_delim_compress( cells, line, "," );
    cells.resize( std::max( cells.size(), size_t(24) ) );  //The table of peaks of a full export has 24 columns
    for( size_t i = 0; i < cells.size(); ++i )
    {
      if( cells[i].find( '"' ) != string::npos )
      {
        SpecUtils::ireplace_all( cells[i], "\"", "\"\"" );
        cells[i] = "\"" + cells[i] + "\"";
      }
      answer += (i ? delim : string()) + cells[i];
    }
    answer += "\r\n";
  }//for( string line : lines )
  return answer;
}//string resave_csv(...)


/** The bytes of a small .par grid (see ParTestUtils::par_file_bytes), and in `par` the grid itself. */
string synthetic_par_bytes( DetEffG2kPar::ParFile &par )
{
  par.emin_keV = 60.0;
  par.emax_keV = 1332.0;
  par.energies_keV = { 60.0, 300.0, 1332.0 };
  par.grids.clear();

  for( size_t e = 0; e < par.energies_keV.size(); ++e )
  {
    DetEffG2kPar::ParGrid g;
    g.ncols = 19;                                    // 0..180 deg in 10 deg steps
    g.nrows = 40;
    g.theta_step_rad = static_cast<float>( 10.0 * 3.14159265358979323846 / 180.0 );
    g.r_step = 0.2f;                                 // ln(mm)
    for( int r = 0; r < g.nrows; ++r )
    {
      for( int c = 0; c < g.ncols; ++c )  // efficiency falls with distance, angle and energy
        g.V.push_back( static_cast<uint16_t>( 2000 + 400*e + 40*r + 15*c ) );
    }
    par.grids.push_back( g );
  }//for( each energy )

  return ParTestUtils::par_file_bytes( par );
}//synthetic_par_bytes(...)


const char * const sm_detector_txt =
  "# 12345 - SYNTHETIC - S/N-TEST-1\r\n"
  "SynthDet,70.0,60.0,0,80.0,150.0,4.0,4.0,26,synth.par,4, #\r\n"
  "ge,0.7,5.35, #\r\n"
  "al,0.5,2.7, #\r\n"
  ",,, #\r\n"
  "ge,0.7,5.35, #\r\n"
  "al,1.0,2.7, #\r\n"
  ",,, #\r\n"
  "ge,0.5,5.35, #\r\n"
  "al,3.0,2.7, #\r\n"
  ",,\r\n";

const char * const sm_two_record_detector_txt =
  "FirstDet,70.0,60.0,0,80.0,150.0,4.0,4.0,26,first.par,4, #\r\n"
  "ge,0.7,5.35, #\r\n"
  "al,0.5,2.7, #\r\n"
  "\r\n"
  "SecondDet,50.0,40.0,0,60.0,120.0,3.0,3.0,26,second.par,4, #\r\n"
  "ge,0.7,5.35, #\r\n"
  "al,0.5,2.7, #\r\n";
}//namespace


BOOST_AUTO_TEST_CASE( IdentifiesTestFiles )
{
  set_dirs();

  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );
  const string gadras_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%" );

  const vector<pair<string,FileKind>> expected{
    { SpecUtils::append_path( det_eff, "Detective-X_in-situ.ecc" ), FileKind::IsocsEcc },
    { SpecUtils::append_path( det_eff, "Angle-example-efficiency.outx" ), FileKind::Angle },
    { SpecUtils::append_path( det_eff, "Angle-detector-only.detx" ), FileKind::Angle },
    { SpecUtils::append_path( det_eff, "example_extractedfromgamanal_gamEff.csv" ), FileKind::EfficiencyCsv },
    { SpecUtils::append_path( det_eff, "Run_effoutput_BIG8_Foil_86mm_110p_Abs-1.csv" ), FileKind::EfficiencyCsv },
    { SpecUtils::append_path( gadras_dir, "Efficiency.csv" ), FileKind::GadrasEfficiencyCsv },
    { SpecUtils::append_path( gadras_dir, "Detector.dat" ), FileKind::GadrasDetectorDat },
    { SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" ), FileKind::GadrasDetectorDat },
    { SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml/Detector.dat" ), FileKind::GadrasDetectorDat },
    { SpecUtils::append_path( g_test_file_dir, "RelActAutoBatch/Eu152/other_det_eff.drf.xml" ), FileKind::DrfXml },
    { SpecUtils::append_path( det_eff, "mock.par" ), FileKind::ParGrid },
    { SpecUtils::append_path( det_eff, "mock_DETECTOR.txt" ), FileKind::ParDetectorTxt },
  };

  for( const pair<string,FileKind> &file : expected )
  {
    BOOST_TEST_CONTEXT( file.first )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_REQUIRE_NO_THROW( parsed = parse_path( file.first ) );
      BOOST_CHECK( parsed->kind == file.second );
    }
  }//for( const pair<string,FileKind> &file : expected )

  // A multi-DRF list offers a choice of detector.  This one's column headings are past the part of
  //  the file an app-wide drop looks at, but the "Import" tab still accepts it.
  const string list_path = SpecUtils::append_path( g_data_dir, "common_drfs.tsv" );
  shared_ptr<const DrfImport::ParsedFile> list_file;
  BOOST_REQUIRE_NO_THROW( list_file = DrfImport::parseFile( "common_drfs.tsv",
                                                    DrfImport::readFile( list_path ), true ) );
  BOOST_CHECK( list_file->kind == FileKind::MultiDrfCsv );
  const DrfImport::Source list = DrfImport::makeSource( list_file, nullptr, 1 );
  BOOST_CHECK( list.status == Status::Ready );
  BOOST_CHECK_GT( list.recordNames.size(), 1 );
  BOOST_CHECK_EQUAL( list.record, 1 );

  // A spectrum file is not a DRF file, and would not open the import dialog.
  {
    const string n42 = SpecUtils::append_path( g_test_file_dir, "AnalystTests/Ba133_Cs137_RandomSummingOnly.n42" );
    const shared_ptr<const string> data = DrfImport::readFile( n42 );
    const size_t len = (std::min)( data->size(), size_t(1024) );
    for( const FileKind kind : DrfImport::candidateKinds( reinterpret_cast<const uint8_t *>( data->data() ),
                                                          len, data->size() ) )
      BOOST_CHECK( DrfImport::isCompleteDrfKind( kind ) );
    BOOST_CHECK_THROW( DrfImport::parseFile( "spec.n42", data, false ), std::exception );
  }

  // Oversized input is refused before any parsing.
  BOOST_CHECK_THROW( DrfImport::parseFile( "big.csv",
                        make_shared<const string>( DrfImport::sm_maxFileBytes + 1, ' ' ), true ),
                     std::exception );
}//BOOST_AUTO_TEST_CASE( IdentifiesTestFiles )


BOOST_AUTO_TEST_CASE( EccInterpretations )
{
  set_dirs();

  const string ecc_path = SpecUtils::append_path( g_test_file_dir, "det_eff/Detective-X_in-situ.ecc" );
  const DrfImport::Source src = DrfImport::makeSource( parse_path( ecc_path ), nullptr, 0 );
  BOOST_REQUIRE( src.status == Status::Ready );
  BOOST_REQUIRE( src.base );
  BOOST_CHECK( src.defaultInterpretation == Interpretation::FixedTotal );
  BOOST_CHECK( offers( src, Interpretation::FixedPerCm2 ) );   //the file states a source area
  BOOST_CHECK( offers( src, Interpretation::FixedPerGram ) );  //and a source mass
  BOOST_CHECK( !offers( src, Interpretation::GenericDetector ) );
  BOOST_CHECK_GE( src.uncertEnergies.size(), 2 );

  const uint64_t base_hash = src.base->hashValue();

  DrfImport::Options options;
  options.interpretation = Interpretation::FixedTotal;
  const DrfImport::Result total = DrfImport::build( src, options );
  BOOST_REQUIRE( total.status == Status::Ready );
  BOOST_CHECK( total.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  options.interpretation = Interpretation::FixedPerCm2;
  const DrfImport::Result per_cm2 = DrfImport::build( src, options );
  BOOST_REQUIRE( per_cm2.status == Status::Ready );
  BOOST_CHECK( per_cm2.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2 );

  options.interpretation = Interpretation::FarFieldIntrinsic;
  BOOST_CHECK( DrfImport::build( src, options ).status == Status::NeedsDiameter );
  options.diameter = 5.0 * PhysicalUnits::cm;
  const DrfImport::Result intrinsic = DrfImport::build( src, options );
  BOOST_REQUIRE( intrinsic.status == Status::Ready );
  BOOST_CHECK( intrinsic.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  options.interpretation = Interpretation::FarFieldAbsolute;
  BOOST_CHECK( DrfImport::build( src, options ).status == Status::NeedsDistance );
  options.distance = 25.0 * PhysicalUnits::cm;
  BOOST_CHECK( DrfImport::build( src, options ).status == Status::Ready );

  options.interpretation = Interpretation::FixedPerGram;
  const DrfImport::Result per_gram = DrfImport::build( src, options );
  BOOST_REQUIRE( per_gram.status == Status::Ready );
  BOOST_CHECK( per_gram.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram );

  // An interpretation the file does not offer falls back to its default.
  options.interpretation = Interpretation::GenericDetector;
  const DrfImport::Result fallback = DrfImport::build( src, options );
  BOOST_REQUIRE( fallback.status == Status::Ready );
  BOOST_CHECK( fallback.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  // Every build is a new object, and none touches the source - the GUI relies on this, since
  //  the DRFs it has already handed out are in use elsewhere.
  options.interpretation = Interpretation::FixedTotal;
  options.name = "Renamed";
  options.setUncert = true;   //with a null uncertainty: clears it
  const DrfImport::Result renamed = DrfImport::build( src, options );
  BOOST_REQUIRE( renamed.status == Status::Ready );
  BOOST_CHECK( renamed.drf != total.drf );
  BOOST_CHECK( renamed.drf.get() != src.base.get() );
  BOOST_CHECK_EQUAL( renamed.drf->name(), "Renamed" );
  BOOST_CHECK( !renamed.drf->efficiencyUncert() );
  BOOST_CHECK_EQUAL( src.base->hashValue(), base_hash );
  BOOST_CHECK( src.base->name() != "Renamed" );
}//BOOST_AUTO_TEST_CASE( EccInterpretations )


BOOST_AUTO_TEST_CASE( GadrasPair )
{
  set_dirs();

  const string dir = SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml" );
  const shared_ptr<const DrfImport::ParsedFile> csv = parse_path( SpecUtils::append_path( dir, "Efficiency.csv" ) );
  const shared_ptr<const DrfImport::ParsedFile> dat = parse_path( SpecUtils::append_path( dir, "Detector.dat" ) );
  BOOST_REQUIRE( DrfImport::areCompanions( csv->kind, dat->kind ) );

  // Efficiency.csv alone: intrinsic, but the diameter is in the Detector.dat
  const DrfImport::Source csv_only = DrfImport::makeSource( csv, nullptr, 0 );
  BOOST_REQUIRE( csv_only.status == Status::Ready );
  BOOST_CHECK( csv_only.defaultInterpretation == Interpretation::FarFieldIntrinsic );
  DrfImport::Options options;
  options.interpretation = Interpretation::FarFieldIntrinsic;
  BOOST_CHECK( DrfImport::build( csv_only, options ).status == Status::NeedsDiameter );

  // Together, in either order, they give the same complete detector - the way GADRAS itself reads
  //  a detector directory.
  const DrfImport::Source ab = DrfImport::makeSource( csv, dat, 0 );
  const DrfImport::Source ba = DrfImport::makeSource( dat, csv, 0 );
  BOOST_REQUIRE_MESSAGE( ab.status == Status::Ready, ab.error );
  BOOST_REQUIRE_MESSAGE( ba.status == Status::Ready, ba.error );
  BOOST_CHECK( ab.interpretations.empty() );
  BOOST_CHECK( ab.nameIsFileStem );

  const DrfImport::Result a = DrfImport::build( ab, DrfImport::Options() );
  const DrfImport::Result b = DrfImport::build( ba, DrfImport::Options() );
  BOOST_REQUIRE( a.drf && b.drf );
  BOOST_CHECK( a.drf->isValid() );
  BOOST_CHECK( a.drf->geometry() );
  BOOST_CHECK( a.drf->drfSource() == DetectorPeakResponse::DrfSource::UserImportedGadrasDrf );
  BOOST_CHECK_GT( a.drf->detectorDiameter(), 0.0f );
  BOOST_CHECK_EQUAL( a.drf->detectorDiameter(), b.drf->detectorDiameter() );
  for( const float energy : { 60.0f, 661.0f, 1332.0f } )
    BOOST_CHECK_CLOSE( a.drf->farFieldIntrinsicEfficiency( energy ), b.drf->farFieldIntrinsicEfficiency( energy ), 1.0E-4 );

  // The reference: the same pair read the way the GADRAS tab does.
  auto reference = make_shared<DetectorPeakResponse>();
  reference->fromGadrasDirectory( dir );
  for( const float energy : { 60.0f, 661.0f, 1332.0f } )
    BOOST_CHECK_CLOSE( a.drf->farFieldIntrinsicEfficiency( energy ), reference->farFieldIntrinsicEfficiency( energy ), 1.0E-4 );

  // A Detector.dat alone: a geometry to characterize, not a usable detector
  const string lone_dat = SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" );
  const DrfImport::Source dat_only = DrfImport::makeSource( parse_path( lone_dat ), nullptr, 0 );
  BOOST_REQUIRE_MESSAGE( dat_only.status == Status::NeedsCharacterization, dat_only.error );
  BOOST_REQUIRE( dat_only.base );
  BOOST_CHECK( dat_only.base->geometry() );
  BOOST_CHECK( !dat_only.base->isValid() );
  BOOST_CHECK( DrfImport::build( dat_only, options ).status == Status::NeedsCharacterization );

  // ... unless it states no usable crystal (these generic ones give a zero length), which is said
  //  rather than offering a characterization that cannot run.
  const string no_geom_dat = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%/Detector.dat" );
  const DrfImport::Source no_geom = DrfImport::makeSource( parse_path( no_geom_dat ), nullptr, 0 );
  BOOST_CHECK( no_geom.status == Status::Error );
  BOOST_CHECK( !no_geom.error.empty() );
  BOOST_CHECK( !no_geom.notes.empty() );

  // Two halves of different pairs, or two of the same half, are not companions.
  BOOST_CHECK( !DrfImport::areCompanions( FileKind::GadrasEfficiencyCsv, FileKind::ParDetectorTxt ) );
  BOOST_CHECK( !DrfImport::areCompanions( FileKind::GadrasDetectorDat, FileKind::GadrasDetectorDat ) );
}//BOOST_AUTO_TEST_CASE( GadrasPair )


// The detector geometry a file describes, as "Import geometry from file..." and tools take it
BOOST_AUTO_TEST_CASE( GeometryFromFile )
{
  set_dirs();

  // A GADRAS Detector.dat that gives the crystal's shape
  const string dat = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 20%/Detector.dat" );
  string from_name = "stale";
  vector<string> notes{ "stale" };
  shared_ptr<const ceelo::GeometryDescriptor> geom;
  BOOST_REQUIRE_NO_THROW( geom = DrfImport::geometryFromFile( dat, "Detector.dat", from_name, notes ) );
  BOOST_REQUIRE( geom );
  BOOST_CHECK( geom->problems().empty() );
  BOOST_CHECK( geom->shape == ceelo::DetectorShape::Cylinder );
  BOOST_CHECK_GT( geom->cylinder_dims().radius_cm, 1.0 );
  BOOST_CHECK_GT( geom->cylinder_dims().full_length_cm, 1.0 );
  BOOST_CHECK( !from_name.empty() && (from_name != "stale") );
  BOOST_CHECK( std::find( begin(notes), end(notes), string("stale") ) == end(notes) );

  // One that does not (its crystal length is zero): no geometry, and the parser's note of why
  const string no_geom_dat = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%/Detector.dat" );
  BOOST_REQUIRE_NO_THROW( geom = DrfImport::geometryFromFile( no_geom_dat, "Detector.dat", from_name, notes ) );
  BOOST_CHECK( !geom );
  BOOST_CHECK( from_name.empty() );
  BOOST_CHECK_MESSAGE( !notes.empty(), "No note of why the file has no geometry" );

  // Not a detector file, or not a file at all
  BOOST_CHECK_THROW( DrfImport::geometryFromFile( SpecUtils::append_path( g_data_dir, "sandia.decay.xml" ),
                                                  "sandia.decay.xml", from_name, notes ), std::exception );
  BOOST_CHECK_THROW( DrfImport::geometryFromFile( SpecUtils::append_path( g_data_dir, "no_such_file.dat" ),
                                                  "no_such_file.dat", from_name, notes ), std::exception );
}//BOOST_AUTO_TEST_CASE( GeometryFromFile )


BOOST_AUTO_TEST_CASE( AngleFiles )
{
  set_dirs();

  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );

  // A file with the detector model and a measured reference curve defaults to a geometry-modeled
  //  detector, with its curve-transfer response already attached.
  size_t num_generic = 0;
  for( const string &path : SpecUtils::recursive_ls( det_eff, ".outx" ) )
  {
    shared_ptr<const DrfImport::ParsedFile> parsed;
    try
    {
      parsed = parse_path( path );
    }catch( std::exception & )
    {
      continue;  //some fixtures are deliberately malformed
    }

    const DrfImport::Source src = DrfImport::makeSource( parsed, nullptr, 0 );
    if( !src.generic )
      continue;

    ++num_generic;
    BOOST_TEST_CONTEXT( path )
    {
      BOOST_CHECK( src.defaultInterpretation == Interpretation::GenericDetector );

      DrfImport::Options options;
      options.interpretation = Interpretation::GenericDetector;
      const DrfImport::Result result = DrfImport::build( src, options );
      BOOST_REQUIRE( result.status == Status::Ready );
      BOOST_CHECK( result.drf->geometry() );
      BOOST_CHECK( result.drf->ceeloResponse() );
      BOOST_CHECK( !result.drf->isFixedGeometry() );
    }
  }//for( each .outx file )
  BOOST_CHECK_GE( num_generic, 1 );

  // A well detector has no geometry model, but its results are still usable, and it says why.
  {
    const DrfImport::Source well = DrfImport::makeSource(
                                parse_path( SpecUtils::append_path( det_eff, "Angle-well.outx" ) ), nullptr, 0 );
    BOOST_CHECK( well.status == Status::Ready );
    BOOST_CHECK( !offers( well, Interpretation::GenericDetector ) );
    BOOST_CHECK( !well.notes.empty() );
  }

  // Geometry only: something to characterize.
  {
    const DrfImport::Source detx = DrfImport::makeSource(
                        parse_path( SpecUtils::append_path( det_eff, "Angle-detector-only.detx" ) ), nullptr, 0 );
    BOOST_CHECK( detx.status == Status::NeedsCharacterization );
    BOOST_REQUIRE( detx.base );
    BOOST_CHECK( detx.base->geometry() );
    BOOST_CHECK_GT( detx.base->detectorDiameter(), 0.0f );
  }
}//BOOST_AUTO_TEST_CASE( AngleFiles )


BOOST_AUTO_TEST_CASE( ParAndDetectorTxt )
{
  set_dirs();

  DetEffG2kPar::ParFile expected;
  const string par_bytes = synthetic_par_bytes( expected );

  // The serializer writes what the reader reads.
  const DetEffG2kPar::ParFile decoded = DetEffG2kPar::parseParFile(
                                          vector<uint8_t>( begin(par_bytes), end(par_bytes) ) );
  BOOST_REQUIRE_EQUAL( decoded.energies_keV.size(), expected.energies_keV.size() );
  for( size_t e = 0; e < decoded.grids.size(); ++e )
    BOOST_CHECK( decoded.grids[e].V == expected.grids[e].V );

  BOOST_CHECK( DetEffG2kPar::isCandidateParFile( reinterpret_cast<const uint8_t *>( par_bytes.data() ),
                                                 (std::min)( par_bytes.size(), size_t(1024) ),
                                                 par_bytes.size() ) );
  BOOST_CHECK( DetEffG2kPar::isCandidateDetectorTxt( sm_detector_txt ) );

  // Neither looks like the other, nor like text that is not a DETECTOR.txt
  BOOST_CHECK( !DetEffG2kPar::isCandidateDetectorTxt( par_bytes.substr( 0, 1024 ) ) );
  BOOST_CHECK( !DetEffG2kPar::isCandidateParFile( reinterpret_cast<const uint8_t *>( sm_detector_txt ),
                                                  strlen( sm_detector_txt ), strlen( sm_detector_txt ) ) );
  const string csv_text = "Energy (keV), Efficiency (%)\n10, 0.0\n20,10.3\n25,28.3\n30,43.6\n";
  BOOST_CHECK( !DetEffG2kPar::isCandidateParFile( reinterpret_cast<const uint8_t *>( csv_text.data() ),
                                                  csv_text.size(), csv_text.size() ) );
  BOOST_CHECK( !DetEffG2kPar::isCandidateDetectorTxt( csv_text ) );

  const shared_ptr<const DrfImport::ParsedFile> par = parse_text( "synth.par", par_bytes );
  const shared_ptr<const DrfImport::ParsedFile> txt = parse_text( "DETECTOR.TXT", sm_detector_txt );
  BOOST_REQUIRE( par->kind == FileKind::ParGrid );
  BOOST_REQUIRE( txt->kind == FileKind::ParDetectorTxt );

  // Each needs the other
  BOOST_CHECK( DrfImport::makeSource( par, nullptr, 0 ).status == Status::NeedsCompanion );
  BOOST_CHECK( DrfImport::makeSource( txt, nullptr, 0 ).status == Status::NeedsCompanion );
  BOOST_CHECK( DrfImport::isSlow( par.get(), txt.get() ) );
  BOOST_CHECK( !DrfImport::isSlow( par.get(), nullptr ) );

  // Building from a grid is slow (tens of seconds in a Debug build), so only two builds: the pair
  //  in reverse order (the .par first is the usual one, and is covered by the record choice below),
  //  and a record chosen from a DETECTOR.txt with several.
  {
    const DrfImport::Source src = DrfImport::makeSource( txt, par, 0 );
    BOOST_REQUIRE_MESSAGE( src.status == Status::Ready, src.error );
    BOOST_CHECK( src.recordNames.empty() );
    BOOST_CHECK_EQUAL( src.name, "SynthDet" );

    const DrfImport::Result result = DrfImport::build( src, DrfImport::Options() );
    BOOST_REQUIRE( result.drf );
    BOOST_CHECK( result.drf->drfSource() == DetectorPeakResponse::DrfSource::CharacterizationParFile );
    BOOST_CHECK( result.drf->ceeloResponse() );
    BOOST_CHECK( result.drf->geometry() );

    // Within the grid's energies and at ordinary distances, nothing is out of range
    for( const float energy : { 60.0f, 300.0f, 661.0f, 1332.0f } )
    {
      for( const double dist_cm : { 5.0, 25.0, 100.0 } )
      {
        const DetectorPeakResponse::EffEval ev = result.drf->efficiencyEval( energy, dist_cm*PhysicalUnits::cm );
        BOOST_CHECK_MESSAGE( ev.flag == DetectorPeakResponse::EffFlag::Ok,
                             energy << " keV at " << dist_cm << " cm flagged "
                             << DetectorPeakResponse::effFlagName( ev.flag ) );
      }
    }

    // Every 10 deg column of the grid's 0-180 deg becomes a node: 10 in front, where the
    //  float-stored step still yields a 90 deg node at exactly cos = 0 (so a source in the face plane
    //  is not "clamped"), and 9 behind, down to exactly cos = -1.
    const shared_ptr<const ceelo::DetectorResponse> resp = result.drf->ceeloResponse();
    BOOST_REQUIRE( resp );
    const vector<double> &cos_thetas = resp->eta_fep.cos_thetas;
    BOOST_CHECK_EQUAL( cos_thetas.size(), 19 );
    BOOST_CHECK_EQUAL( cos_thetas.front(), -1.0 );
    BOOST_CHECK_EQUAL( std::count( begin(cos_thetas), end(cos_thetas), 0.0 ), 1 );
    const ceelo::EffResult side_on = resp->eps_fep_at( 661.0, ceelo::source_position( 30.0, 0.0, 0.0 ) );
    BOOST_CHECK( side_on.flag != ceelo::ResponseFlag::OutOfRangeClamped );
    const ceelo::EffResult behind = resp->eps_fep_at( 661.0, ceelo::source_position( 30.0, -0.5, 0.0 ) );
    BOOST_CHECK( behind.flag != ceelo::ResponseFlag::OutOfRangeClamped );
  }

  // A DETECTOR.txt with several records, none naming this .par: the user picks one.
  const shared_ptr<const DrfImport::ParsedFile> two = parse_text( "DETECTOR.TXT", sm_two_record_detector_txt );
  BOOST_REQUIRE_EQUAL( two->detectorDefs.size(), 2 );
  const DrfImport::Source pick = DrfImport::makeSource( par, two, 1 );
  BOOST_REQUIRE_MESSAGE( pick.status == Status::Ready, pick.error );
  BOOST_CHECK_EQUAL( pick.recordNames.size(), 2 );
  BOOST_CHECK_EQUAL( pick.record, 1 );
  BOOST_CHECK_EQUAL( pick.name, "SecondDet" );
  BOOST_CHECK( !pick.notes.empty() );

  // ... unless one of them names it (case-insensitively), when there is no choice to make
  BOOST_CHECK_EQUAL( DetEffG2kPar::selectDetectorDef( two->detectorDefs, "second.PAR" ).name, "SecondDet" );
  BOOST_CHECK_THROW( DetEffG2kPar::selectDetectorDef( two->detectorDefs, "synth.par" ), std::exception );

  // Comments before the first record do not hide it, however long they are; and do not make another file one
  string banner;
  while( banner.size() < 3000 )
    banner += "# Efficiency characterizations of the energy range from 10 keV to 7 MeV\r\n";
  for( const bool any_text : { true, false } )
  {
    shared_ptr<const DrfImport::ParsedFile> commented;
    for( const string start : { "", "\r\n", "  ", "\xEF\xBB\xBF", "\xEF\xBB\xBF\r\n \t" } )
    {
      BOOST_REQUIRE_NO_THROW( commented = DrfImport::parseFile( "DETECTOR.TXT",
                                      make_shared<const string>( start + banner + sm_detector_txt ), any_text ) );
      BOOST_CHECK( commented->kind == FileKind::ParDetectorTxt );
      BOOST_REQUIRE_EQUAL( commented->detectorDefs.size(), 1 );
      BOOST_CHECK_EQUAL( commented->detectorDefs[0].name, "SynthDet" );
      BOOST_CHECK_EQUAL( commented->detectorDefs[0].serial, txt->detectorDefs[0].serial );
    }//for( const string start : ... )

    // A file of comments only, of blanks only, or of just the byte-order mark is not one
    for( const string not_one : { banner + "synth.par is used\r\n", string("\r\n  \r\n"), string("\xEF\xBB\xBF") } )
      BOOST_CHECK_THROW( DrfImport::parseFile( "notes.txt", make_shared<const string>( not_one ), any_text ),
                         std::exception );
  }//for( const bool any_text : { true, false } )
}//BOOST_AUTO_TEST_CASE( ParAndDetectorTxt )


BOOST_AUTO_TEST_CASE( ParFilesAreNotSpectra )
{
  set_dirs();

  // Dropped on the app, a file is first tried as a spectrum; neither of these may be taken for one.
  DetEffG2kPar::ParFile par;
  const vector<pair<string,string>> files{
    { "synth.par", synthetic_par_bytes( par ) },
    { "DETECTOR.txt", sm_detector_txt }
  };

  for( const pair<string,string> &file : files )
  {
    const string tmpname = SpecUtils::temp_file_name( "drf_import_" + file.first, SpecUtils::temp_dir() );
    {
      ofstream out( tmpname.c_str(), ios::out | ios::binary );
      out.write( file.second.data(), file.second.size() );
      BOOST_REQUIRE( out.good() );
    }
    BOOST_REQUIRE_EQUAL( SpecUtils::file_size( tmpname ), file.second.size() );

    SpecUtils::SpecFile spec;
    const bool loaded = spec.load_file( tmpname, SpecUtils::ParserType::Auto,
                                        SpecUtils::file_extension( file.first ) );
    SpecUtils::remove_file( tmpname );
    BOOST_CHECK_MESSAGE( !loaded, file.first << " was read as a spectrum file" );
  }//for( both files )
}//BOOST_AUTO_TEST_CASE( ParFilesAreNotSpectra )


BOOST_AUTO_TEST_CASE( MakeDrfCsv )
{
  set_dirs();

  // As written by MakeDrf::writeCsvSummary (trimmed): the coefficient line, its uncertainties, and
  //  the geometry type column.
  const string csv =
    "# Detector Response Function generated by InterSpec\n"
    "# Name,SynthMakeDrf\n"
    "# Description,A test detector\n"
    "# Intrinsic Efficiency Coefficients for equation of form Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in MeV\n"
    "#  i.e. equation for probability of gamma that hits the face of the detector being detected in the full energy photopeak.\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\n"
    "SynthMakeDrf Intrinsic,50%,,-1.5,-0.6,-0.05,,,,,,,,,0.0,3.81,0.5,FixedPerGram\n"
    "# 1 sigma Uncertainties,1%,,0.01,0.02,0.003\n"
    "# Chi2 / DOF = 5 / 4 = 1.25\n"
    "Valid energy range: 50 keV to 3000 keV.\n";

  const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "synth.csv", csv );
  BOOST_REQUIRE( parsed->kind == FileKind::MakeDrfCsv );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1 );

  const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.front();
  BOOST_CHECK( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram );
  BOOST_CHECK_CLOSE( drf->lowerEnergy(), 50.0, 1.0E-6 );
  BOOST_CHECK_CLOSE( drf->upperEnergy(), 3000.0, 1.0E-6 );

  const shared_ptr<const DetectorEfficiencyCurve> curve = drf->efficiencyCurve();
  BOOST_REQUIRE( curve );
  const vector<float> &uncerts = curve->expOfLogPowerSeriesUncerts();
  BOOST_REQUIRE_GE( uncerts.size(), 3 );
  BOOST_CHECK_CLOSE( uncerts[0], 0.01f, 1.0E-3 );
  BOOST_CHECK_CLOSE( uncerts[1], 0.02f, 1.0E-3 );
  BOOST_CHECK_CLOSE( uncerts[2], 0.003f, 1.0E-3 );

  // Older exports had a yes/no fixed-geometry column
  string old_csv = csv;
  SpecUtils::ireplace_all( old_csv, "GeometryType", "FixedGeometry" );
  SpecUtils::ireplace_all( old_csv, "FixedPerGram", "yes" );
  const shared_ptr<const DrfImport::ParsedFile> old_parsed = parse_text( "old.csv", old_csv );
  BOOST_REQUIRE( old_parsed->kind == FileKind::MakeDrfCsv );
  BOOST_CHECK( old_parsed->drfs.front()->geometryType()
               == DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );
}//BOOST_AUTO_TEST_CASE( MakeDrfCsv )


BOOST_AUTO_TEST_CASE( MakeDrfCsvFullExport )
{
  set_dirs();

  // A far-field detector with a geometry, to write the geometry line MakeDrf writes.
  const string gadras_dir = SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml" );
  auto gadras = make_shared<DetectorPeakResponse>();
  gadras->fromGadrasDirectory( gadras_dir );
  BOOST_REQUIRE( gadras->geometry() );
  string geometry_xml = gadras->geometry()->to_xml_string();
  SpecUtils::ireplace_all( geometry_xml, "\r", "" );
  SpecUtils::ireplace_all( geometry_xml, "\n", "" );

  // The layout MakeDrf::writeCsvSummary writes for a far-field DRF with an FWHM fit.  The
  //  description mentions "MeV", but the equation is in keV.
  const double c0 = -20.0, c1 = 5.0, c2 = -0.5;
  const string header =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "\r\n"
    "# Name,FullExport\r\n"
    "# Description,Good from 50 keV to 3 MeV\r\n"
    "\r\n"
    "# Intrinsic Efficiency Coefficients for equation of form Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in keV\r\n"
    "#  i.e. equation for probability of gamma that hits the face of the detector being detected in the full energy photopeak.\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "FullExport Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n";
  const string uncerts = "# 1 sigma Uncertainties,1%,,0.1,0.02,0.003\r\n";
  const string rest =
    "# Chi2 / DOF = 5 / 4 = 1.25\r\n"
    "\r\n"
    "# Absolute Efficiency Coefficients (i.e. probability of gamma emitted from source at 25cm being detected in the full energy photopeak) for equation of form Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in keV and at distance of 25 cm\r\n"
    "#  i.e. equation for probability of gamma emitted from source at 25cm being detected in the full energy photopeak.\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor\r\n"
    "FullExport Absolute,50%,,-26,5,-0.5,,,,,,,,,25,3.81,0.0023\r\n"
    "# 1 sigma Uncertainties,1%,,0.1,0.02,0.003\r\n"
    "\r\n";
  const string fwhm =
    "# Full width half maximum (FWHM) follows equation: FWHM = sqrt( A0 + A1*energy + A2/energy )\r\n"
    "# Energy in keV\r\n"
    "# ,A0,A1,A2\r\n"
    "Values,1.5,0.002,3\r\n"
    "Uncertainties,0.1,0.0001,0.5\r\n"
    "# Chi2 / DOF = 3 / 2 = 1.5\r\n"
    "\r\n"
    "Detector diameter = 7.62 cm.\r\n"
    "Detector setback = 2.5 cm.\r\n"
    "# Detector geometry (CeeLo XML): " + geometry_xml + "\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n"
    "\r\n"
    "# Peaks used to create DRF\r\n";

  const auto check_drf = [=]( const shared_ptr<const DetectorPeakResponse> &drf, const bool has_uncerts ){
    BOOST_REQUIRE( drf );
    BOOST_CHECK( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    BOOST_CHECK_CLOSE( drf->detectorDiameter(), 7.62*PhysicalUnits::cm, 1.0E-3 );

    // The equation is in keV, whatever the description says
    const double lnE = std::log( 661.0 );
    const double expected = std::exp( c0 + c1*lnE + c2*lnE*lnE );
    BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.0f ), expected, 1.0E-3 );

    // Everything after the FWHM block used to be skipped
    BOOST_CHECK_CLOSE( drf->lowerEnergy(), 50.0, 1.0E-6 );
    BOOST_CHECK_CLOSE( drf->upperEnergy(), 3000.0, 1.0E-6 );
    BOOST_CHECK_CLOSE( drf->detectorSetback(), 2.5*PhysicalUnits::cm, 1.0E-3 );
    BOOST_CHECK( drf->geometry() );

    BOOST_CHECK( drf->resolutionFcnType() == DetectorPeakResponse::ResolutionFnctForm::kSqrtEnergyPlusInverse );
    BOOST_REQUIRE_EQUAL( drf->resolutionFcnCoefficients().size(), 3 );
    BOOST_CHECK_CLOSE( drf->resolutionFcnCoefficients()[2], 3.0f, 1.0E-4 );
    BOOST_REQUIRE_EQUAL( drf->resolutionFcnUncertainties().size(), 3 );
    BOOST_CHECK_CLOSE( drf->resolutionFcnUncertainties()[2], 0.5f, 1.0E-4 );

    BOOST_CHECK_EQUAL( drf->efficiencyCurve()->expOfLogPowerSeriesUncerts().size(), (has_uncerts ? 3 : 0) );
  };//check_drf

  {
    std::istringstream strm( header + uncerts + rest + fwhm );
    check_drf( DetectorPeakResponse::parseInterSpecRelEffCsv( strm ), true );
  }

  // Without the uncertainties line, the line after the coefficients is still looked at - here,
  //  the start of the FWHM block.
  {
    std::istringstream strm( header + fwhm );
    check_drf( DetectorPeakResponse::parseInterSpecRelEffCsv( strm ), false );
  }

  // The coefficient covariance written after the uncertainties is read back; one that is not a
  //  possible set of errors is left off, without losing the DRF.
  {
    const string cov =
      "# Coefficient covariance matrix (row-major, c0..c2)\r\n"
      "# Cov row 0,0.01,-0.0015,0.0001\r\n"
      "# Cov row 1,-0.0015,0.0004,-0.00003\r\n"
      "# Cov row 2,0.0001,-0.00003,0.000009\r\n";

    std::istringstream strm( header + uncerts + cov + rest + fwhm );
    const shared_ptr<DetectorPeakResponse> drf = DetectorPeakResponse::parseInterSpecRelEffCsv( strm );
    check_drf( drf, true );
    BOOST_REQUIRE( drf->efficiencyUncert() );
    const vector<double> &read_cov = drf->efficiencyUncert()->coefficientCovariance();
    BOOST_REQUIRE_EQUAL( read_cov.size(), 9 );
    BOOST_CHECK_CLOSE( read_cov[1], -0.0015, 1.0E-4 );
    BOOST_CHECK_CLOSE( read_cov[8], 0.000009, 1.0E-4 );

    string impossible = cov;  //a correlation of 1.5 between c0 and c1
    SpecUtils::ireplace_all( impossible, "-0.0015", "0.003" );
    std::istringstream bad_strm( header + uncerts + impossible + rest + fwhm );
    const shared_ptr<DetectorPeakResponse> bad_drf = DetectorPeakResponse::parseInterSpecRelEffCsv( bad_strm );
    check_drf( bad_drf, true );
    BOOST_CHECK( !bad_drf->efficiencyUncert() || bad_drf->efficiencyUncert()->coefficientCovariance().empty() );
  }

  // The detector's name is that of the "# Name" line, not the "<name> Intrinsic" of its coefficients
  {
    std::istringstream strm( header + uncerts + rest + fwhm );
    const shared_ptr<DetectorPeakResponse> drf = DetectorPeakResponse::parseInterSpecRelEffCsv( strm );
    BOOST_REQUIRE( drf );
    BOOST_CHECK_EQUAL( drf->name(), "FullExport" );
  }

  // As a spreadsheet re-saves it: rows are padded with empty cells to the width of the widest one, and
  //  a cell with a quote in it is quoted.
  {
    const string cov =
      "# Coefficient covariance matrix (row-major, c0..c2)\r\n"
      "# Cov row 0,0.01,-0.0015,0.0001\r\n"
      "# Cov row 1,-0.0015,0.0004,-0.00003\r\n"
      "# Cov row 2,0.0001,-0.00003,0.000009\r\n";

    const string resaved = resave_csv( header + uncerts + cov + rest + fwhm, "," );
    const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "resaved.csv", resaved );
    const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
    BOOST_CHECK_EQUAL( drf->name(), "FullExport" );
    BOOST_CHECK_EQUAL( drf->description(), "Good from 50 keV to 3 MeV" );
    BOOST_REQUIRE( drf->efficiencyUncert() );
    BOOST_CHECK_EQUAL( drf->efficiencyUncert()->coefficientCovariance().size(), 9u );
    BOOST_CHECK( parsed->notes.empty() );
    check_drf( drf, true );

    // An FWHM and a covariance that can not be read are left out, and the user is told
    string bad = header + uncerts + cov + rest + fwhm;
    SpecUtils::ireplace_all( bad, "Values,1.5,", "Values,#N/A," );
    SpecUtils::ireplace_all( bad, "# Cov row 1,-0.0015,", "# Cov row 1,#N/A," );
    const shared_ptr<const DrfImport::ParsedFile> bad_parsed = parse_text( "bad.csv", bad );
    BOOST_CHECK( !bad_parsed->drfs.at(0)->hasResolutionInfo() );
    BOOST_CHECK_EQUAL( bad_parsed->notes.size(), 2u );

    // So is a geometry that can not be right
    string bad_geom = header + uncerts + cov + rest + fwhm;
    const size_t thickness_pos = bad_geom.find( "frontThickness=\"" );
    BOOST_REQUIRE( thickness_pos != string::npos );
    bad_geom.insert( thickness_pos + 16, "-" );
    const shared_ptr<const DrfImport::ParsedFile> bad_geom_parsed = parse_text( "bad_geom.csv", bad_geom );
    BOOST_CHECK( !bad_geom_parsed->drfs.at(0)->geometry() );
    BOOST_REQUIRE_EQUAL( bad_geom_parsed->notes.size(), 1u );
    BOOST_CHECK( SpecUtils::icontains( bad_geom_parsed->notes[0], "geometry was not used" ) );
  }

  // An unusable intrinsic table must not fall through to the absolute one after it
  {
    string bad = header + uncerts + rest + fwhm;
    SpecUtils::ireplace_all( bad, "FullExport Intrinsic,50%,,-20,", "FullExport Intrinsic,50%,,abc," );
    std::istringstream strm( bad );
    BOOST_CHECK( !DetectorPeakResponse::parseInterSpecRelEffCsv( strm ) );
  }
}//BOOST_AUTO_TEST_CASE( MakeDrfCsvFullExport )


/** A geometry, in a Make Detector Response CSV, that can be read, but is not possible, is left out; the user must be told. */
BOOST_AUTO_TEST_CASE( MakeDrfCsvImpossibleGeometry )
{
  set_dirs();

  auto gadras = make_shared<DetectorPeakResponse>();
  gadras->fromGadrasDirectory( SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml" ) );
  BOOST_REQUIRE( gadras->geometry() );
  const ceelo::GeometryDescriptor good = *gadras->geometry();
  BOOST_REQUIRE( good.problems().empty() );

  // A rounded front edge with a larger radius than the crystal
  ceelo::GeometryDescriptor impossible = good;
  impossible.bullet_radius_cm = 100.0;
  BOOST_REQUIRE( !impossible.problems().empty() );

  for( const bool possible : { true, false } )
  {
    string xml = (possible ? good : impossible).to_xml_string();
    SpecUtils::ireplace_all( xml, "\r", "" );
    SpecUtils::ireplace_all( xml, "\n", "" );

    const string csv =
      "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
      "# Name,Det\r\n"
      "# where x is energy in keV\r\n"
      "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
      "Det Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
      "# Detector geometry (CeeLo XML): " + xml + "\r\n"
      "Valid energy range: 50 keV to 3000 keV.\r\n";

    const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "det.csv", csv );
    BOOST_CHECK_EQUAL( !!parsed->drfs.at(0)->geometry(), possible );
    BOOST_CHECK_EQUAL( parsed->notes.size(), (possible ? 0u : 1u) );
    BOOST_CHECK( possible || parsed->notes.empty() || SpecUtils::icontains( parsed->notes[0], "geometry" ) );

    // The same in a URL, by itself, and in a table of detectors
    DetectorPeakResponse in_url( "Det", "" );
    in_url.setIntrinsicEfficiencyFormula( "0.1", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                          DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    in_url.setGeometry( make_shared<const ceelo::GeometryDescriptor>( possible ? good : impossible ) );
    const string url = in_url.toAppUrl();
    BOOST_REQUIRE( SpecUtils::contains( url, "DETGEOM" ) );

    vector<string> notes;
    BOOST_CHECK_EQUAL( !!DetectorPeakResponse::parseFromAppUrl( url, &notes )->geometry(), possible );
    BOOST_CHECK_EQUAL( notes.size(), (possible ? 0u : 1u) );

    const shared_ptr<const DrfImport::ParsedFile> table = parse_text( "table.tsv", "#Name\tRelative Eff\nDet\t\tUrlEncoded\t" + url + "\n" );
    BOOST_CHECK_EQUAL( table->drfs.size(), 1 );
    BOOST_CHECK_EQUAL( table->notes.size(), (possible ? 0u : 1u) );
  }//for( const bool possible : { true, false } )
}//BOOST_AUTO_TEST_CASE( MakeDrfCsvImpossibleGeometry )


/** The user is told of the other parts of a Make Detector Response CSV that could not be read. */
BOOST_AUTO_TEST_CASE( MakeDrfCsvUnreadableParts )
{
  set_dirs();

  const string csv =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "# where x is energy in keV\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "Det Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
    "# 1 sigma Uncertainties,1%,,0.1,0.02,0.003\r\n"
    "# Full width half maximum (FWHM) follows equation: FWHM = sqrt( A0 + A1*energy + A2/energy )\r\n"
    "# ,A0,A1,A2\r\n"
    "Values,1.5,0.002,3\r\n"
    "Uncertainties,0.1,0.0001,0.5\r\n"
    "Detector setback = 2.5 cm.\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";
  BOOST_CHECK( parse_text( "det.csv", csv )->notes.empty() );

  // What is changed in the file, and what the note has to mention
  const vector<vector<string>> changes = {
    { "1%,,0.1,", "1%,,#N/A,", "uncertainties of the coefficients" },
    { "Uncertainties,0.1,", "Uncertainties,#N/A,", "uncertainties of the FWHM" },
    { "2.5 cm", "2.5 parsec", "setback" }
  };
  for( const vector<string> &change : changes )
  {
    string text = csv;
    SpecUtils::ireplace_all( text, change[0].c_str(), change[1].c_str() );
    const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "det.csv", text );
    BOOST_CHECK_CLOSE( parsed->drfs.at(0)->upperEnergy(), 3000.0, 1.0E-6 );
    BOOST_CHECK( parsed->drfs.at(0)->resolutionFcnCoefficients().size() == 3 );
    BOOST_REQUIRE_EQUAL( parsed->notes.size(), 1 );
    BOOST_CHECK_MESSAGE( SpecUtils::icontains( parsed->notes[0], change[2] ), parsed->notes[0] );
  }
}//BOOST_AUTO_TEST_CASE( MakeDrfCsvUnreadableParts )


/** The names and descriptions users give can have a backslash, such as of a Windows path. */
BOOST_AUTO_TEST_CASE( BackslashInDrfCsv )
{
  set_dirs();

  const string csv =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "# Name,Lab A\\Det 1\r\n"
    "# Description,\"cal files in C:\\new\\data\\, 2026\"\r\n"
    "# where x is energy in MeV\r\n"
    "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "Lab A\\Det 1 Intrinsic,50%,,-1.5,-0.6,-0.05,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";

  shared_ptr<const DrfImport::ParsedFile> parsed;
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "backslash.csv", csv ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1u );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->name(), "Lab A\\Det 1" );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->description(), "cal files in C:\\new\\data\\, 2026" );
  BOOST_CHECK_CLOSE( parsed->drfs[0]->farFieldIntrinsicEfficiency( 1000.0f ), std::exp(-1.5), 1.0E-3 );

  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "backslash_table.csv",
                 "#Name,Relative Eff\nLab A\\Det 1,,3x3 NaI,-9,-0.6,0,0,0,0,0,0,0,0,0,100,3.81,0\n" ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1u );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->name(), "Lab A\\Det 1" );
}//BOOST_AUTO_TEST_CASE( BackslashInDrfCsv )


/** Files with a detector on each row. */
BOOST_AUTO_TEST_CASE( DrfTableRows )
{
  set_dirs();

  const string header = "#Menu Name\tRelative Eff\teff.c name\tc0\tc1\tc2\tc3\tc4\tc5\tc6\tc7\tp0\tp1\tp2\tCalib Distance\tRadius (cm)\tG factor\n";
  const string good = "Good\t100%\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0.0009\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t5.6E-05\n";

  shared_ptr<const DrfImport::ParsedFile> parsed;

  // Higher order coefficients can be left blank, and a distance of zero means an intrinsic efficiency
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "blank.tsv", header + good
             + "Blank, 2\t100%\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0.0009\t\t \t\t\t\t\t\t100\t3.81\t5.6E-05\n"
             + "Intrinsic\t\t3x3 NaI\t-1.20\t-0.66\t-0.096\t0.0009\t0\t0\t0\t0\t0\t0\t0\t0\t3.81\t0.5\n" ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 3u );
  BOOST_CHECK( parsed->notes.empty() );
  BOOST_CHECK_EQUAL( parsed->drfs[1]->name(), "Blank, 2 (100%)" );
  BOOST_CHECK_EQUAL( parsed->drfs[2]->name(), "Intrinsic" );
  BOOST_CHECK( parsed->drfs[0]->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  BOOST_CHECK( parsed->drfs[1]->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  BOOST_CHECK( parsed->drfs[2]->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  for( const float energy : { 60.0f, 661.7f, 2614.5f } )
  {
    BOOST_CHECK_EQUAL( parsed->drfs[0]->farFieldIntrinsicEfficiency( energy ),
                       parsed->drfs[1]->farFieldIntrinsicEfficiency( energy ) );
    const double x = std::log( 0.001*energy );
    BOOST_CHECK_CLOSE( parsed->drfs[2]->farFieldIntrinsicEfficiency( energy ),
                       std::exp( -1.20 - 0.66*x - 0.096*x*x + 0.0009*x*x*x ), 1.0E-3 );
  }//for( loop over energies )

  // Rows with values that can not be right are left out, and the user is told; other text is not mentioned
  const vector<string> bad_rows = {
    "Bad\t\t\tnan\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\tinf\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t0\n",
    "Bad\t\t\t-9.20\t\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\tabc\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t-3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t100\t0\t0\n",
    "Bad\t\t\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t-100\t3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\tnan\t3.81\t0\n",
    "Bad\t\t\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t\t3.81\t0\n",
    "Bad\t\t\t-9,20\t-0,66\t-0,096\t0,1\t0,1\t-0,0012\t0,1\t0,1\t0\t0\t0\t100\t3,81\t0\n",
    "Bad\t\tUrlEncoded\tDIAM=50&EFFT=E\n"
  };
  for( const string &bad : bad_rows )
  {
    BOOST_TEST_CONTEXT( bad )
    {
      BOOST_REQUIRE_NO_THROW( parsed = parse_text( "bad.tsv", header + header.substr(1) + bad + good ) );
      BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1u );
      BOOST_CHECK_EQUAL( parsed->drfs[0]->name(), "Good (100%)" );
      BOOST_REQUIRE_EQUAL( parsed->notes.size(), 1u );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( parsed->notes[0], "'Bad'" ), parsed->notes[0] );
    }//BOOST_TEST_CONTEXT
  }//for( const string &bad : bad_rows )

  // The row after the titles is not taken to be the intrinsic efficiency of a Make Detector Response CSV
  std::istringstream strm( header + good );
  BOOST_CHECK( !DetectorPeakResponse::parseInterSpecRelEffCsv( strm ) );
  const string path = SpecUtils::temp_file_name( "InterSpec_drf_table", SpecUtils::temp_dir() ) + ".tsv";
  for( const string &row : { good, bad_rows[4] } )
  {
    {
      ofstream output( path.c_str(), ios::binary );
      output << header << row;
    }
    shared_ptr<DetectorPeakResponse> drf;
    string error;
    try{ drf = BatchActivity::init_drf_from_name( path, "" ); }catch( std::exception &e ){ error = e.what(); }
    BOOST_CHECK_EQUAL( drf ? drf->name() : string(), (row == good) ? "Good (100%)" : "" );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( error, "radius" ) == (row != good), error );
    SpecUtils::remove_file( path );
  }//for( a good and a bad row )
}//BOOST_AUTO_TEST_CASE( DrfTableRows )


/** A row of a detector table that ends too early, so has no radius. */
BOOST_AUTO_TEST_CASE( DrfTableShortRows )
{
  set_dirs();

  const string header = "#Menu Name\tRelative Eff\teff.c name\tc0\tc1\tc2\tc3\tc4\tc5\tc6\tc7\tp0\tp1\tp2\tCalib Distance\tRadius (cm)\tG factor\n";
  const string good = "Good\t100%\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0.0009\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t5.6E-05\n";

  // In the second the cells are there, but blank, and in the last there are only the coefficients
  for( const string row : { "Short\t\t\t-9.20\t-0.66\t-0.096\t0.0009\t0\t0\t0\t0\t0\t0\t0\t100\n",
                            "Short\t\t\t-9.20\t-0.66\t-0.096\t0.0009\t0\t0\t0\t0\t0\t0\t0\t100\t\t\n",
                            "Short\t\t\t-9.20\t-0.66\t-0.096\t0.0009\n" } )
  {
    for( const char * const delim : { "\t", "," } )
    {
      string contents = header + row + good;
      SpecUtils::ireplace_all( contents, "\t", delim );
      BOOST_TEST_CONTEXT( contents )
      {
        shared_ptr<const DrfImport::ParsedFile> parsed;
        BOOST_REQUIRE_NO_THROW( parsed = parse_text( "short.csv", contents ) );
        BOOST_CHECK_EQUAL( parsed->drfs.size(), 1u );
        BOOST_CHECK_MESSAGE( (parsed->notes.size() == 1) && SpecUtils::contains( parsed->notes[0], "'Short'" ),
                             "The user is not told that 'Short' was left out (" << parsed->notes.size() << " notes)" );
      }
    }//for( loop over delimiters )
  }//for( loop over short rows )

  // Other text, and short rows without coefficients, are still not mentioned
  shared_ptr<const DrfImport::ParsedFile> parsed;
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "text.tsv", header + "Some text\n\nMeasured\t2026\n" + header.substr(1)
                                               + "Cs137\t662\tSNL\t0.15\t0.01\n1\t2\t3\t-4\t5\n" + good ) );
  BOOST_CHECK_EQUAL( parsed->drfs.size(), 1u );
  BOOST_CHECK_MESSAGE( parsed->notes.empty(), (parsed->notes.empty() ? string() : parsed->notes[0]) );
}//BOOST_AUTO_TEST_CASE( DrfTableShortRows )


/** Rows of a detector table that hold the detector as a URL. */
BOOST_AUTO_TEST_CASE( DrfTableUrlRows )
{
  set_dirs();

  const auto row = []( const string &url ) -> string { return "Det\t\tUrlEncoded\t" + url + "\n"; };
  const string header = "#Name\tRelative Eff\n";

  DetectorPeakResponse formula( "R&D 50% + NaI", "Is a+b = c? See D&D \\ 100%25" );
  formula.setIntrinsicEfficiencyFormula( "exp(-1.2 + 0.5*log(x))/(1+x)", 5.0*PhysicalUnits::cm, PhysicalUnits::MeV,
                                         0.0f, 0.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // More efficiency points, and a longer description, than fit in 2048 characters
  vector<DetectorPeakResponse::EnergyEffPoint> points;
  for( int i = 0; i < 125; ++i )
  {
    DetectorPeakResponse::EnergyEffPoint point;
    point.energy = 45.123f + 21.417f*i;
    point.efficiency = 0.51234f*std::exp( -0.0101f*i );
    points.push_back( point );
  }
  DetectorPeakResponse many_points( "Many points", string(800,'d') );
  many_points.setEfficiencyPoints( points, 5.0*PhysicalUnits::cm, 0.0, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  const string long_url = many_points.toAppUrl();
  BOOST_REQUIRE_GT( long_url.size(), 2048u );

  // The row holds what #toAppUrl gives, or as many of those in common_drfs.tsv, that escaped once more
  const string qr_url = formula.toAppUrlQr();
  const string escaped = qr_url.substr( qr_url.find( "%3F" ) + 3 );

  shared_ptr<const DrfImport::ParsedFile> parsed;
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "urls.tsv", header + row( formula.toAppUrl() ) + row( escaped )
                                                           + row( qr_url ) + row( long_url ) ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 4u );
  for( size_t i = 0; i < 3; ++i )
  {
    const shared_ptr<const DetectorPeakResponse> &drf = parsed->drfs[i];
    BOOST_CHECK_EQUAL( drf->name(), formula.name() );
    BOOST_CHECK_EQUAL( drf->description(), formula.description() );
    BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.7f ), formula.farFieldIntrinsicEfficiency( 661.7f ), 1.0E-4 );
  }

  BOOST_CHECK_EQUAL( parsed->drfs[3]->name(), "Many points" );
  BOOST_REQUIRE( parsed->drfs[3]->efficiencyCurve() );
  BOOST_CHECK_EQUAL( parsed->drfs[3]->efficiencyCurve()->energyEfficiencies().size(), points.size() );

  // A "%20" in the name is only shown as a space: the detector is still the one that its hash in the URL is for
  DetectorPeakResponse escaped_name( formula );
  escaped_name.setName( "NaI%202x4x16" );
  escaped_name.setDescription( "a%20b" );
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "escaped_name.tsv", header + row( escaped_name.toAppUrl() ) ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1u );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->name(), "NaI 2x4x16" );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->description(), "a b" );
  BOOST_CHECK_EQUAL( parsed->drfs[0]->hashValue(), escaped_name.hashValue() );

  // A spreadsheet program adds blank cells, if other rows are longer
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "padded.csv", "#Name,Relative Eff\nDet,,UrlEncoded," + formula.toAppUrl()
                                                              + ",,,,,,,,,,,,,,\n" ) );
  BOOST_CHECK_EQUAL( parsed->drfs.at(0)->name(), formula.name() );
}//BOOST_AUTO_TEST_CASE( DrfTableUrlRows )


/** The rows of coefficients in a Make Detector Response CSV look like those of a table of detectors, but the table's
 are always in MeV, and the table has no FWHM, setback, or energy range. */
BOOST_AUTO_TEST_CASE( MakeDrfCsvIsNotATable )
{
  set_dirs();

  // With eight terms no cell is blank.  Efficiencies are in keV.
  const string coefs = "2,-3,0.7,-0.06,1E-4,1E-5,1E-6,-1E-7";
  const string csv =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "# Name,Eight\r\n"
    "# Intrinsic Efficiency Coefficients for equation of form Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in keV\r\n"
    "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "Eight Intrinsic,,," + coefs + ",,,,0.0,3.81,0.5,FarField\r\n"
    "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor\r\n"
    "Eight Absolute,,," + coefs + ",,,,25,3.81,0.0023\r\n"
    "Detector setback = 2.5 cm.\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";

  // Also not without the first line
  for( const string &contents : { csv, csv.substr( csv.find( "# Name" ) ) } )
  {
    std::istringstream strm( contents );
    vector<string> credits;
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    DetectorPeakResponse::parseMultipleRelEffDrfCsv( strm, credits, drfs );
    BOOST_CHECK( drfs.empty() );
  }

  // A table is still one with a comment line that was copied from such a file
  const string titles = "Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor\n";
  const string first_line = csv.substr( 0, csv.find( '\n' ) + 1 );
  const string unit_line = csv.substr( csv.find( "# Intrinsic" ), csv.find( "# Name,Relative" ) - csv.find( "# Intrinsic" ) );
  const auto table_row = []( const string &name ) -> string {
    return name + ",,3x3 NaI,-9.20,-0.66,-0.096,0.0009,0,0,0,0,0,0,0,100,3.81,5.6E-05\n";
  };
  DetectorPeakResponse url_drf( "From URL", "" );
  url_drf.setIntrinsicEfficiencyFormula( "0.5", 5.0*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                         DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  const vector<pair<string,size_t>> tables = {
    { titles + table_row("A") + table_row("B") + first_line + unit_line + table_row("C"), 3 },
    { titles + table_row("A") + unit_line + "#" + titles + table_row("B"), 2 },
    { first_line + unit_line + titles + table_row("A") + table_row("B") + table_row("C"), 3 },
    { first_line + unit_line + "#" + titles + table_row("A"), 1 },
    { first_line + unit_line + table_row("A"), 1 },
    { resave_csv( first_line + unit_line + titles + table_row("A") + table_row("B"), "," ), 2 },
    { resave_csv( first_line + "\n" + unit_line + "#" + titles + table_row("A"), "\t" ), 1 },
    { unit_line + titles + table_row("A") + "Det,,UrlEncoded," + url_drf.toAppUrl() + "\n", 2 },
    { "# From Make Detector Response, where x is energy in keV; converted to MeV\n" + titles + table_row("A"), 1 },
    { table_row("A") + "# From Make Detector Response, where x is energy in keV; converted to MeV\n", 1 }
  };
  for( const pair<string,size_t> &table : tables )
  {
    BOOST_TEST_CONTEXT( table.first )
    {
      std::istringstream strm( table.first );
      vector<string> credits;
      vector<shared_ptr<DetectorPeakResponse>> drfs;
      DetectorPeakResponse::parseMultipleRelEffDrfCsv( strm, credits, drfs );
      BOOST_CHECK_EQUAL( drfs.size(), table.second );
      for( const shared_ptr<DetectorPeakResponse> &drf : drfs )
      {
        if( drf->name() == url_drf.name() )
          continue;
        BOOST_CHECK( drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
        BOOST_REQUIRE( drf->efficiencyCurve() );
        BOOST_CHECK_CLOSE( drf->efficiencyCurve()->efficiency( 1000.0f ), std::exp(-9.20), 1.0E-3 );
      }

      std::istringstream make_drf_strm( table.first );
      BOOST_CHECK( !DetectorPeakResponse::parseInterSpecRelEffCsv( make_drf_strm ) );

      if( !SpecUtils::contains( table.first, "Relative Eff" ) )
        continue;  //only a file with this title is recognized as a table when it is imported
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_REQUIRE_NO_THROW( parsed = parse_text( "table.csv", table.first ) );
      BOOST_CHECK_EQUAL( parsed->drfs.size(), table.second );
    }//BOOST_TEST_CONTEXT
  }//for( const pair<string,size_t> &table : tables )

  // What batch analysis uses; also for files that a spreadsheet program saved again, which pads the blank and short lines
  //  to the width of a row with a detector.
  const string few_coefs = "-20,5,-0.5,,,,,";
  const string fwhm =
    "\r\n"
    "# Full width half maximum (FWHM) follows equation: FWHM = sqrt( A0 + A1*energy + A2/energy )\r\n"
    "# Energy in keV\r\n"
    "# ,A0,A1,A2\r\n"
    "Values,1.5,0.002,3\r\n"
    "Uncertainties,0.1,0.0001,0.5\r\n"
    "\r\n"
    "Detector diameter = 7.62 cm.\r\n";
  string full_csv = csv;
  SpecUtils::ireplace_all( full_csv, "Detector setback", (fwhm + "Detector setback").c_str() );
  string few_csv = full_csv;
  SpecUtils::ireplace_all( few_csv, coefs.c_str(), few_coefs.c_str() );

  const vector<double> eight = { 2, -3, 0.7, -0.06, 1E-4, 1E-5, 1E-6, -1E-7 }, three = { -20, 5, -0.5 };
  const vector<pair<string,vector<double>>> exports = {
    { csv, eight }, { full_csv, eight }, { few_csv, three },
    { resave_csv( full_csv, "," ), eight }, { resave_csv( full_csv, "\t" ), eight },
    { resave_csv( few_csv, "," ), three }, { resave_csv( few_csv, "\t" ), three }
  };
  for( const pair<string,vector<double>> &file : exports )
  {
    BOOST_TEST_CONTEXT( file.first )
    {
      std::istringstream strm( file.first );
      vector<string> credits;
      vector<shared_ptr<DetectorPeakResponse>> drfs;
      DetectorPeakResponse::parseMultipleRelEffDrfCsv( strm, credits, drfs );
      BOOST_CHECK( drfs.empty() );

      const string path = SpecUtils::temp_file_name( "InterSpec_make_drf", SpecUtils::temp_dir() ) + ".csv";
      {
        ofstream output( path.c_str(), ios::binary );
        output << file.first;
      }
      shared_ptr<DetectorPeakResponse> drf;
      BOOST_CHECK_NO_THROW( drf = BatchActivity::init_drf_from_name( path, "" ) );
      SpecUtils::remove_file( path );
      if( !drf )
        continue;  //already reported

      double exponent = 0.0;
      const double x = std::log( 661.7 );
      for( size_t i = 0; i < file.second.size(); ++i )
        exponent += file.second[i] * std::pow( x, static_cast<double>(i) );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.7f ), std::exp(exponent), 1.0E-2 );
      BOOST_CHECK_EQUAL( drf->name(), "Eight" );
      BOOST_CHECK_CLOSE( drf->detectorDiameter(), 7.62*PhysicalUnits::cm, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->detectorSetback(), 2.5*PhysicalUnits::cm, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->upperEnergy(), 3000.0, 1.0E-6 );
      if( SpecUtils::contains( file.first, "FWHM" ) )
      {
        BOOST_CHECK( drf->resolutionFcnType() == DetectorPeakResponse::ResolutionFnctForm::kSqrtEnergyPlusInverse );
        BOOST_REQUIRE_EQUAL( drf->resolutionFcnCoefficients().size(), 3u );
        BOOST_CHECK_CLOSE( drf->resolutionFcnCoefficients()[2], 3.0f, 1.0E-4 );
      }
    }//BOOST_TEST_CONTEXT
  }//for( const pair<string,vector<double>> &file : exports )
}//BOOST_AUTO_TEST_CASE( MakeDrfCsvIsNotATable )


/** The detector files, and names, batch analysis takes. */
BOOST_AUTO_TEST_CASE( BatchDetectorFiles )
{
  set_dirs();

  // Returns the name of the detector, or if it could not be loaded, "Error: " and the message
  const auto load = []( const string &path, const string &name ) -> string {
    try
    {
      const shared_ptr<DetectorPeakResponse> drf = BatchActivity::init_drf_from_name( path, name );
      BOOST_REQUIRE( drf && drf->isValid() );
      return drf->name();
    }catch( std::exception &e )
    {
      return "Error: " + string( e.what() );
    }
  };//load

  // A GADRAS detector is named by its folder
  const string gadras_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  const string hpge = SpecUtils::append_path( gadras_dir, "HPGe 40%" );
  BOOST_CHECK_EQUAL( load( hpge, "" ), "HPGe 40%" );
  BOOST_CHECK_EQUAL( load( hpge + "/", "" ), "HPGe 40%" );

  // Every kind of file can be loaded
  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );
  const string angle = SpecUtils::append_path( det_eff, "Angle-example-efficiency.outx" );
  const string ecc = SpecUtils::append_path( det_eff, "Detective-X_in-situ.ecc" );
  const string xml = SpecUtils::temp_file_name( "InterSpec_batch_drf", SpecUtils::temp_dir() ) + ".xml";
  {
    DetectorPeakResponse drf( "In XML", "Saved detector" );
    drf.setIntrinsicEfficiencyFormula( "0.1", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                       DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    rapidxml::xml_document<char> doc;
    drf.toXml( &doc, &doc );
    ofstream output( xml.c_str(), ios::binary );
    rapidxml::print( std::ostream_iterator<char>(output), doc );
  }

  for( const string &path : { hpge, angle, ecc, xml } )
  {
    BOOST_TEST_CONTEXT( path )
    {
      const string name = load( path, "" );
      BOOST_REQUIRE_MESSAGE( !name.empty() && !SpecUtils::istarts_with( name, "Error" ), name );

      // The name given has to be that of the detector in the file
      BOOST_CHECK_EQUAL( load( path, name ), name );
      const string wrong_name = load( path, "Another detector" );
      BOOST_CHECK_MESSAGE( SpecUtils::istarts_with( wrong_name, "Error" )
                           && (wrong_name.find( "is named '" + name + "'" ) != string::npos), wrong_name );
    }//BOOST_TEST_CONTEXT
  }//for( loop over files )
  BOOST_CHECK_EQUAL( load( xml, "Saved detector" ), "In XML" );
  SpecUtils::remove_file( xml );

  // A table of detectors: by name, or a description only one of them has
  const string table = SpecUtils::temp_file_name( "InterSpec_batch_drf", SpecUtils::temp_dir() ) + ".tsv";
  {
    const string values = "\t-9.2\t-0.66\t-0.1\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t5.6E-05\n";
    ofstream output( table.c_str(), ios::binary );
    output << "One\t10%\tNaI" << values << "Two\t20%\tHPGe" << values << "Three\t30%\tNaI" << values
           << "HPGe\t40%\tCZT" << values;
  }
  const string names = "'One (10%)', 'Two (20%)', 'Three (30%)', 'HPGe (40%)'";
  BOOST_CHECK_EQUAL( load( table, "Three (30%)" ), "Three (30%)" );
  BOOST_CHECK_EQUAL( load( table, "CZT - from Relative Eff. File" ), "HPGe (40%)" );
  BOOST_CHECK_EQUAL( load( table, "Two" ), "Error: There is no DRF named 'Two' in '" + table + "'; possible DRFs are: " + names );
  const string twice = "NaI - from Relative Eff. File";
  BOOST_CHECK_EQUAL( load( table, twice ), "Error: More than one DRF in '" + table + "' has the description '" + twice
                                           + "'; please give its name instead.  Possible DRFs are: " + names );
  BOOST_CHECK_EQUAL( load( table, "" ), "Error: No DRF name specified; possible DRFs in '" + table + "', are: " + names );

  // The user is told if one of them can not be used
  {
    ofstream output( table.c_str(), ios::binary | ios::app );
    output << "Five\t10%\tNaI\t-9.2\t#N/A\t-0.1\t0\t0\t0\t0\t0\t0\t0\t0\t100\t3.81\t5.6E-05\n";
  }
  std::ostringstream err;
  std::streambuf * const orig_err = cerr.rdbuf( err.rdbuf() );
  const string loaded = load( table, "Three (30%)" );
  cerr.rdbuf( orig_err );
  BOOST_CHECK_EQUAL( loaded, "Three (30%)" );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( err.str(), "'Five' was left out" ), err.str() );
  SpecUtils::remove_file( table );

  // A reader that does not recognize the file leaves it as it was, for the next one to try
  std::istringstream strm( "Some other file\n" );
  vector<string> credits, warnings;
  vector<shared_ptr<DetectorPeakResponse>> drfs;
  DetectorPeakResponse::parseMultipleRelEffDrfCsv( strm, credits, drfs );
  BOOST_CHECK( drfs.empty() && strm.good() && (strm.tellg() == std::streampos(0)) );
  BOOST_CHECK_THROW( DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( strm, drfs, credits, warnings ), std::exception );
  BOOST_CHECK( strm.good() && (strm.tellg() == std::streampos(0)) );
}//BOOST_AUTO_TEST_CASE( BatchDetectorFiles )


/** The detector chosen for a spectrum, from the tables of detectors. */
BOOST_AUTO_TEST_CASE( DetectorOfASpectrum )
{
  set_dirs();

  const auto name_of = []( const SpecUtils::DetectorType type, const string &model ) -> string {
    shared_ptr<DetectorPeakResponse> drf;
    BOOST_CHECK_NO_THROW( drf = DrfSelect::initARelEffDetector( type, "", model ) );
    return drf ? drf->name() : string();
  };

  BOOST_CHECK_EQUAL( name_of( SpecUtils::DetectorType::DetectiveX, "" ), "ORTEC Detective-X_LANL_100cm (59%)" );
  BOOST_CHECK_EQUAL( name_of( SpecUtils::DetectorType::KromekD3S, "" ), "Kromek D3S" );
  BOOST_CHECK_EQUAL( name_of( SpecUtils::DetectorType::Unknown, "Falcon5000" ), "Canberra Falcon5000_LANL_025cm (18%)" );

  // The name of this one has a "%20" in the file
  BOOST_CHECK_EQUAL( name_of( SpecUtils::DetectorType::Unknown, "NaI 2x4x16" ), "NaI 2x4x16" );

  BOOST_CHECK_THROW( DrfSelect::initARelEffDetector( SpecUtils::DetectorType::Unknown, "", "Not a detector" ), std::exception );
}//BOOST_AUTO_TEST_CASE( DetectorOfASpectrum )


/** GammaQuant files have a column for each detector. */
BOOST_AUTO_TEST_CASE( GammaQuantCsv )
{
  set_dirs();

  // `last_comment` is of the last detector; `final_rows` is what comes after coefficient f
  const auto make_file = []( const char delim, const size_t num_dets, const string &last_comment,
                             const vector<pair<string,string>> &final_rows ) -> string {
    vector<pair<string,string>> rows = {
      { "Detector ID", "" }, { "Calibration Geometry", "Point" }, { "Comments", "A comment" },
      { "Far-Field Point Source Eff Cal?", "Yes" }, { "", "" }, { "Detector Radius - a (cm)", "3.2" },
      { "Source to Detector Face - d (cm)", "25" }, { "Source Radius - r (cm)", "0" }, { "Detector Setback (cm)", "0.5" },
      { "Detector Area - (cm2)", "32.2" }, { "Source to Crystal Face - d (cm)", "25.5" }, { "Relative Efficiency (%)", "40" },
      { "", "" }, { "EFFICIENCY CALIBRATION AND CURVE FIT INFORMATION", "" }, { "Lower Energy Cutoff (keV)", "50" },
      { "Upper Energy Cutoff (keV)", "3000" }, { "", "" }, { "y = exp (a + b(lnx) + c(lnx)2)", "" },
      { "keV or MeV", "MeV" }, { "Coefficient a", "-8.5" }, { "Coefficient b", "-0.7" }, { "Coefficient c", "-0.1" },
      { "Coefficient d", "0.01" }, { "Coefficient e", "0" }, { "Coefficient f", "0" }
    };
    rows.insert( end(rows), begin(final_rows), end(final_rows) );

    string answer;
    for( const pair<string,string> &row : rows )
    {
      answer += row.first;
      for( size_t i = 0; i < num_dets; ++i )
      {
        const bool is_last = ((i + 1) == num_dets);
        answer += delim;
        if( row.first == "Detector ID" )
          answer += "Det " + std::to_string( i );
        else
          answer += ((row.first == "Comments") && is_last) ? last_comment : row.second;
      }
      answer += "\r\n";
    }//for( const pair<string,string> &row : rows )
    return answer;
  };//make_file

  const auto check_drfs = []( const string &contents, const size_t num_dets, const double coef_g ) -> vector<string> {
    std::istringstream strm( contents );
    vector<shared_ptr<DetectorPeakResponse>> drfs;
    vector<string> credits, warnings;
    BOOST_CHECK_NO_THROW( DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( strm, drfs, credits, warnings ) );
    BOOST_CHECK_EQUAL( drfs.size(), num_dets );
    const double x = std::log( 0.060 );
    const double expected = std::exp( -8.5 - 0.7*x - 0.1*x*x + 0.01*x*x*x + coef_g*std::pow(x,6.0) );
    for( size_t i = 0; i < drfs.size(); ++i )
    {
      BOOST_CHECK_EQUAL( drfs[i]->name(), "Det " + std::to_string(i) );
      BOOST_REQUIRE( drfs[i]->efficiencyCurve() );
      BOOST_CHECK_CLOSE( drfs[i]->efficiencyCurve()->efficiency( 60.0f ), expected, 1.0E-2 );
      BOOST_CHECK_CLOSE( drfs[i]->detectorSetback(), 0.5*PhysicalUnits::cm, 1.0E-3 );
    }
    return warnings;
  };//check_drfs

  const vector<pair<string,string>> g_and_h = { { "Coefficient g", "1E-4" }, { "Coefficient h", "0" } };
  for( const char delim : { ',', '\t' } )
  {
    BOOST_TEST_CONTEXT( "Separated by '" << delim << "'" )
    {
      // All cells filled in, and with a blank cell for the last detector
      BOOST_CHECK( check_drfs( make_file( delim, 2, "Last", g_and_h ), 2, 1E-4 ).empty() );
      BOOST_CHECK( check_drfs( make_file( delim, 2, "", g_and_h ), 2, 1E-4 ).empty() );

      // The rows for g and h can be missing, but then what follows is not used in their place
      BOOST_CHECK( check_drfs( make_file( delim, 2, "Last", {} ), 2, 0.0 ).empty() );
      BOOST_CHECK( check_drfs( make_file( delim, 2, "Last", { { "", "" }, { "Chi2/DOF", "1.3" } } ), 2, 0.0 ).empty() );
      const vector<string> warnings = check_drfs( make_file( delim, 2, "Last", { { "Chi2/DOF", "1.3" } } ), 2, 0.0 );
      BOOST_REQUIRE_EQUAL( warnings.size(), 1u );
      BOOST_CHECK_MESSAGE( SpecUtils::contains( warnings[0], "Chi2/DOF" ), warnings[0] );
      BOOST_CHECK( check_drfs( make_file( delim, 2, "Last", { { "Coeff. G", "1E-4" } } ), 2, 1E-4 ).empty() );
      BOOST_CHECK( check_drfs( make_file( delim, 2, "Last", { { "g", "1E-4" } } ), 2, 1E-4 ).empty() );

      // The user is told about any row that is not used; the letter in its title can be a unit
      for( const char * const title : { "Crystal mass (g)", "" } )
      {
        const vector<string> notes = check_drfs( make_file( delim, 2, "Last", { { title, "1.3" } } ), 2, 0.0 );
        BOOST_REQUIRE_EQUAL( notes.size(), 1u );
        BOOST_CHECK_MESSAGE( SpecUtils::contains( notes[0], (string("'") + title + "'").c_str() ), notes[0] );
      }

      // With only their titles, the coefficients are not used, but the detectors are
      const string to_f = make_file( delim, 2, "Last", {} ), with_g = make_file( delim, 2, "Last", { g_and_h[0] } );
      const string blank_cells( 2, delim );
      for( const string &blank : { string(), blank_cells } )
      {
        BOOST_CHECK( check_drfs( to_f + "Coefficient g" + blank + "\r\nCoefficient h" + blank + "\r\n", 2, 0.0 ).empty() );
        BOOST_CHECK( check_drfs( with_g + "Coefficient h" + blank + "\r\n", 2, 1E-4 ).empty() );
      }

      // A row that is too short is still refused
      string missing_cell = make_file( delim, 2, "Last", g_and_h );
      SpecUtils::ireplace_all( missing_cell, (string("Coefficient b") + delim + "-0.7").c_str(), "Coefficient b" );
      std::istringstream strm( missing_cell );
      vector<shared_ptr<DetectorPeakResponse>> drfs;
      vector<string> credits, missing_warnings;
      BOOST_CHECK_THROW( DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( strm, drfs, credits, missing_warnings ), std::exception );

      // With this many detectors, the rows are as long as those of files with a detector on each row
      const string many = make_file( delim, 20, "", g_and_h );
      BOOST_CHECK( check_drfs( many, 20, 1E-4 ).empty() );
      std::istringstream many_strm( many );
      DetectorPeakResponse::parseMultipleRelEffDrfCsv( many_strm, credits, drfs );
      BOOST_CHECK( drfs.empty() );
    }//BOOST_TEST_CONTEXT
  }//for( const char delim : { ',', '\t' } )

  // Blank columns before the titles, or after the last detector, as when copied from a spreadsheet
  string shifted;
  vector<string> lines;
  SpecUtils::split( lines, make_file( '\t', 2, "", g_and_h ), "\r\n" );
  for( const string &line : lines )
    shifted += "\t" + line + "\t\r\n";
  BOOST_CHECK( check_drfs( shifted, 2, 1E-4 ).empty() );
}//BOOST_AUTO_TEST_CASE( GammaQuantCsv )


/** Column titles and units of energy/efficiency CSVs. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvColumns )
{
  set_dirs();

  struct TestFile
  {
    const char *title;
    FileKind kind;
    string contents;
  };

  // All of these are 40% at 60 keV, 60% at 122 keV, 30% at 344 keV, 15% at 662 keV, and 8% at 1332 keV
  const vector<TestFile> files = {
    { "fractions, with a percent uncertainty", FileKind::EfficiencyCsv,
      "Energy (keV),Efficiency,Rel. Unc. (%)\n60,0.40,2\n122,0.60,2\n344,0.30,2\n662,0.15,2\n1332,0.08,3\n" },
    { "percents, after an energy uncertainty", FileKind::EfficiencyCsv,
      "Energy (keV),Energy Unc (%),Efficiency (%)\n60,0.1,40\n122,0.2,60\n344,0.1,30\n662,0.1,15\n1332,0.1,8\n" },
    { "percents, with energies in MeV", FileKind::EfficiencyCsv,
      "Energy (MeV),Efficiency (%)\n0.060,40\n0.122,60\n0.344,30\n0.662,15\n1.332,8\n" },
    { "MeV and percent on their own row", FileKind::EfficiencyCsv,
      "Energy,Efficiency\n(MeV),(%)\n0.060,40\n0.122,60\n0.344,30\n0.662,15\n1.332,8\n" },
    { "percents, laid out like a GADRAS file", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "a line before the titles", FileKind::GadrasEfficiencyCsv,
      "My detector\nEnergy (keV),Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "GADRAS", FileKind::GadrasEfficiencyCsv,
      "Energy,Peak,PCOM\n(keV),(%),(%)\n60,40,1\n122,60,1\n344,30,1\n662,15,1\n1332,8,1\n" },
    { "energies above 8 MeV, with no unit", FileKind::GadrasEfficiencyCsv,
      "Energy,Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n10000,1\n" },
    { "a \"Measurement\" column", FileKind::EfficiencyCsv,
      "Measurement,Energy (keV),Efficiency\n1,60,0.40\n2,122,0.60\n3,344,0.30\n4,662,0.15\n5,1332,0.08\n" },
    { "\"Energy Level\" is not in eV", FileKind::EfficiencyCsv,
      "Energy Level,Efficiency\n60,0.40\n122,0.60\n344,0.30\n662,0.15\n1332,0.08\n" },
    { "eV", FileKind::EfficiencyCsv,
      "energy_eV,eff\n60000,0.40\n122000,0.60\n344000,0.30\n662000,0.15\n1332000,0.08\n" },
    { "centroids", FileKind::EfficiencyCsv,
      "Centroid (keV),Eff\n60,0.40\n122,0.60\n344,0.30\n662,0.15\n1332,0.08\n" },
    { "total and peak efficiencies", FileKind::EfficiencyCsv,
      "Energy (keV),Total Eff,Peak Eff\n60,0.5,0.40\n122,0.7,0.60\n344,0.6,0.30\n662,0.5,0.15\n1332,0.4,0.08\n" },
    { "\"Effective energy\"", FileKind::EfficiencyCsv,
      "Effective energy (keV),Eff\n60,0.40\n122,0.60\n344,0.30\n662,0.15\n1332,0.08\n" },
    { "a text column first", FileKind::EfficiencyCsv,
      "Source,Energy (keV),Eff\nAm241,60,0.40\nEu152,122,0.60\nEu152,344,0.30\nCs137,662,0.15\nCo60,1332,0.08\n" },
    { "spaces between columns", FileKind::EfficiencyCsv,
      "Energy(MeV)  Eff\n0.060 0.40\n0.122 0.60\n0.344 0.30\n0.662 0.15\n1.332 0.08\n" },
    { "spaces before units too", FileKind::EfficiencyCsv,
      "Energy (keV)  Eff\n60  0.40\n122  0.60\n344  0.30\n662  0.15\n1332 0.08\n" },
    { "another title for the energy", FileKind::GadrasEfficiencyCsv,
      "E (keV),Eff (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "a source for the energy", FileKind::GadrasEfficiencyCsv,
      "Gamma (keV),Eff (%),Unc (%)\n60,40,1\n122,60,1\n344,30,1\n662,15,1\n1332,8,1\n" },
    { "another title for the energy, in MeV", FileKind::EfficiencyCsv,
      "E (MeV),Eff (%)\n0.060,40\n0.122,60\n0.344,30\n0.662,15\n1.332,8\n" },
    { "titles that are one word", FileKind::EfficiencyCsv,
      "GammaEn_keV,Eff\n60,0.40\n122,0.60\n344,0.30\n662,0.15\n1332,0.08\n" },
    { "an inch sign in the titles", FileKind::EfficiencyCsv,
      "PeakCentroid,Eff @ 5\",Counts\n60,0.40,1\n122,0.60,1\n344,0.30,1\n662,0.15,1\n1332,0.08,1\n" },
    { "a unit only for the efficiency, on its own row", FileKind::GadrasEfficiencyCsv,
      "Energy,Peak,PCOM\n,(%),(%)\n60,40,1\n122,60,1\n344,30,1\n662,15,1\n1332,8,1\n" },
    { "text about the energy and efficiency before the titles", FileKind::GadrasEfficiencyCsv,
      "Efficiency of my detector, versus energy\nEnergy (keV),Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "a peak and a total efficiency", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),Peak (%),Total Eff (%)\n60,40,50\n122,60,70\n344,30,60\n662,15,50\n1332,8,40\n" },
    { "percents, only in the text before the titles", FileKind::GadrasEfficiencyCsv,
      "Efficiencies (%) of my detector\nEnergy (keV),Efficiency\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "a percent before the titles that isn't a unit", FileKind::EfficiencyCsv,
      "Relative efficiency (%): 40\nEnergy (keV),Efficiency\n60,0.40\n122,0.60\n344,0.30\n662,0.15\n1332,0.08\n" },
    { "text with two words before the titles", FileKind::EfficiencyCsv,
      "Detector efficiencies (%)\nEff (%),Energy (keV)\n40,60\n60,122\n30,344\n15,662\n8,1332\n" },
    { "spaces, and a title with two words", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)  Peak Efficiency (%)\n60 40\n122 60\n344 30\n662 15\n1332 8\n" },
    { "spaces, and a title with four words, for rows with commas", FileKind::GadrasEfficiencyCsv,
      "Energy (keV) Full Energy Peak Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "spaces, and text after the last title", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)  Abs. Eff (%) at 25 cm\n60 40\n122 60\n344 30\n662 15\n1332 8\n" },
    { "\"Full Energy Peak Efficiency\" is not the energy", FileKind::GadrasEfficiencyCsv,
      "E (keV),Full Energy Peak Efficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "... with spaces", FileKind::GadrasEfficiencyCsv,
      "E (keV)  Full Energy Peak Efficiency (%)\n60 40\n122 60\n344 30\n662 15\n1332 8\n" },
    { "spaces, and titles without a unit", FileKind::GadrasEfficiencyCsv,
      "Photon Energy  Peak Efficiency (%)\n----------------\n60 40\n122 60\n344 30\n662 15\n1332 8\n" },
    { "spaces, and another title for the energy", FileKind::GadrasEfficiencyCsv,
      "E   Peak Eff (%)  Eff Unc (%)\n60 40 1\n122 60 1\n344 30 1\n662 15 1\n1332 8 1\n" },
    { "spaces, and units on their own row", FileKind::GadrasEfficiencyCsv,
      "Energy  Peak Efficiency\n(keV)   (%)\n60 40\n122 60\n344 30\n662 15\n1332 8\n" },
    { "spaces, and an uncertainty without a title", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)  Peak Efficiency (%)\n60 40 1.2\n122 60 1.2\n344 30 0.9\n662 15 0.5\n1332 8 0.3\n" },
    { "... with two words for the energy", FileKind::GadrasEfficiencyCsv,
      "Photon Energy (keV)  Efficiency (%)\n60 40 1.2\n122 60 1.2\n344 30 0.9\n662 15 0.5\n1332 8 0.3\n" },
    { "... with two columns without a title, and commas", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)  Abs. Peak Eff (%)\n60,40,1.2,3\n122,60,1.2,3\n344,30,0.9,3\n662,15,0.5,3\n1332,8,0.3,3\n" },
    { "spaces, and rows lined up with tabs", FileKind::GadrasEfficiencyCsv,
      "Photon Energy (keV)  Efficiency (%)\n60\t\t40\n122\t\t60\n344\t\t30\n662\t\t15\n1332\t\t8\n" },
    { "spaces, and a text column first", FileKind::EfficiencyCsv,
      "Source  Energy (keV)  Peak Eff (%)\nAm241 60 40\nEu152 122 60\nEu152 344 30\nCs137 662 15\nCo60 1332 8\n" },
    { "titles separated by a comma and a tab", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),\tEfficiency (%)\n60,40\n122,60\n344,30\n662,15\n1332,8\n" },
    { "... with an uncertainty", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),\tEfficiency (%),\tUnc (%)\n60,40,1\n122,60,1\n344,30,1\n662,15,1\n1332,8,1\n" },
    { "... with an FWHM, and rows separated the same way", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),\tEfficiency (%),\tFWHM (keV)\n60,\t40,\t1\n122,\t60\n344,\t30,\t1\n662,\t15,\t1\n1332,\t8,\t2\n" },
    { "a column without a title, between commas and tabs", FileKind::EfficiencyCsv,
      "Energy (keV),\t,\tEfficiency\n60,\t1,\t0.40\n122,\t,\t0.60\n344,,0.30\n662,1,0.15\n1332,\t2,\t0.08\n" },
    { "titles lined up with tabs", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)\t\tEfficiency (%)\n60\t40\n122\t60\n344\t30\n662\t15\n1332\t8\n" },
    { "titles and some rows lined up with tabs", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)\t\tEfficiency (%)\n60\t\t40\n122\t\t60\n344\t\t30\n662\t\t15\n1332\t8\n" },
    { "titles lined up with tabs, and an uncertainty", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)\t\tEff (%)\tUnc (%)\n60\t40\t1\n122\t60\t1\n344\t30\t1\n662\t15\t1\n1332\t8\t1\n" },
    { "titles lined up with tabs, and a comma in the text after them", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)\t\tEfficiency (%), at 25 cm\n60\t40\n122\t60\n344\t30\n662\t15\n1332\t8\n" },
    { "titles and rows lined up with tabs, at different columns", FileKind::GadrasEfficiencyCsv,
      "Energy (keV)\tEff (%)\t\tUnc (%)\n60\t\t40\t\t1\n122\t\t60\t\t1\n344\t\t30\t\t1\n662\t\t15\t\t1\n1332\t8\t\t1\n" },
    { "rows lined up with tabs, with other columns", FileKind::EfficiencyCsv,
      "Energy (keV)\tFWHM\tEff (%)\tUnc (%)\n60\t\t1\t40\t1\n122\t\t1\t60\t1\n344\t\t1\t30\t1\n662\t\t1\t15\t1\n1332\t1\t8\t1\n" },
    { "units lined up with tabs", FileKind::GadrasEfficiencyCsv,
      "Energy\tPeak\n(keV)\t\t(%)\n60\t40\n122\t60\n344\t30\n662\t15\n1332\t8\n" },
    { "a column without a title, between tabs", FileKind::EfficiencyCsv,
      "Energy (keV)\t\tEfficiency\tUnc\n60\tAm241\t0.40\t0.01\n122\tEu152\t0.60\n344\t\t0.30\n662\tCs137\t0.15\n1332\tCo60\t0.08\n" },
    { "an empty column, and percents", FileKind::GadrasEfficiencyCsv,
      "Energy (keV),,Efficiency (%)\n60,,40\n122,,60\n344,,30\n662,,15\n1332,,8\n" },
  };

  for( const TestFile &file : files )
  {
    BOOST_TEST_CONTEXT( file.title )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = DrfImport::parseFile( "eff.csv", make_shared<const string>( file.contents ), true ) );
      if( !parsed )
        continue;

      BOOST_CHECK( parsed->kind == file.kind );
      BOOST_CHECK( parsed->notes.empty() );
      const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 60.0f ), 0.40f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 344.0f ), 0.30f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 1332.0f ), 0.08f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->lowerEnergy(), 60.0, 1.0E-3 );
    }
  }//for( const TestFile &file : files )

  // Titles that can not be matched to the columns are refused, with a message that is about them
  for( const char * const contents : { "Energy Efficiency Eff Unc\n0.060 0.40 0.01\n0.122 0.60 0.01\n0.344 0.30 0.01\n",
                                       "Photon Energy (keV) Area Eff (%)\n60 100 40\n122 200 60\n344 300 30\n",
                                       "Energy (keV) Area Efficiency (%)\n60 50 40\n122 60 60\n344 70 30\n",
                                       "Energy (keV) Peak Efficiency\n60 0.40 0.01\n122 0.60 0.01\n344 0.30 0.01\n",
                                       "Peak Energy (keV) Eff (%)\n1 60 40\n2 80 60\n3 100 50\n",
                                       "Measurement,Eff\n1,0.40\n2,0.60\n3,0.30\n",
                                       "Energy,Atten Coeff\n60,0.40\n122,0.60\n344,0.30\n" } )
  {
    BOOST_CHECK_EXCEPTION( DrfImport::parseFile( "eff.csv", make_shared<const string>( contents ), true ), std::exception,
                           []( const std::exception &e ){ return SpecUtils::icontains( e.what(), "column" ); } );
  }

  // The fractional uncertainty of the 15% efficiency at 662 keV
  const auto frac_uncert = []( const string &contents ) -> double {
    const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "eff.csv", contents );
    BOOST_CHECK_CLOSE( parsed->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
    const shared_ptr<const DetectorEfficiencyUncert> uncert = parsed->drfs.at(0)->efficiencyUncert();
    return uncert ? uncert->fracUncertainties( { 662.0 } ).at( 0 ) : 0.0;
  };
  // ... in percent of an efficiency that is a fraction, or said to be relative
  const string pct_rows = "60,0.40,2\n122,0.60,2\n344,0.30,2\n662,0.15,2\n1332,0.08,2\n";
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Eff,Eff Unc %\n" + pct_rows ), 0.02, 0.1 );
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Eff,Eff Unc (%)\n" + pct_rows ), 0.02, 0.1 );
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Eff,Rel Eff Unc\n60,0.40,0.02\n122,0.60,0.02\n662,0.15,0.02\n" ), 0.02, 0.1 );
  // ... in the units of the efficiency
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Eff,Eff Unc\n60,0.40,0.01\n122,0.60,0.01\n662,0.15,0.003\n" ), 0.02, 0.1 );
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Eff (%),Eff Unc (%)\n60,40,1\n122,60,1\n662,15,0.3\n" ), 0.02, 0.1 );
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),\tEff (%),\tEff Unc (%)\n60,40,1\n122,60,1\n662,15,0.3\n" ), 0.02, 0.1 );
  // ... and not that of another efficiency
  BOOST_CHECK_CLOSE( frac_uncert( "Energy (keV),Total Eff,Total Eff Unc,Eff,Eff Unc\n60,0.5,0.1,0.40,0.01\n"
                                  "122,0.7,0.1,0.60,0.01\n662,0.5,0.1,0.15,0.003\n" ), 0.02, 0.1 );

  // Percents without a '%' in the title: the uncertainties are left out, and the user is told
  const shared_ptr<const DrfImport::ParsedFile> no_pct = parse_text( "eff.csv", "Energy (keV),Eff,Eff Unc\n" + pct_rows );
  BOOST_CHECK_CLOSE( no_pct->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
  BOOST_CHECK( !no_pct->drfs.at(0)->efficiencyUncert() );
  BOOST_CHECK_EQUAL( no_pct->notes.size(), 1u );
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvColumns )


/** Energies without a unit: it is guessed from their values, and the user is told if there can be a doubt. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvWithoutUnits )
{
  set_dirs();

  struct TestFile
  {
    const char *energies;
    double first_keV, last_keV;
    const char *unit_in_note;  //null if there is no note
  };

  const vector<TestFile> files = {
    { "45 662 2614", 45.0, 2614.0, nullptr },
    { "45 662 10000", 45.0, 10000.0, nullptr },
    { "5.9 13.9 59.5", 5.9, 59.5, "keV" },    //a low-energy detector
    { "0.045 0.662 2.614", 45.0, 2614.0, "MeV" },
    { "0.045 0.662 30", 45.0, 30000.0, "MeV" },
    { "1.173 1.332 2.614", 1173.0, 2614.0, "MeV" },
    { "45000 662000 2614000", 45.0, 2614.0, "eV" },
  };

  for( const TestFile &file : files )
  {
    BOOST_TEST_CONTEXT( file.energies )
    {
      vector<string> energies;
      SpecUtils::split( energies, file.energies, " " );
      string contents = "Energy,Efficiency\n";
      for( const string &energy : energies )
        contents += energy + ",0.1\n";

      const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "eff.csv", contents );
      BOOST_CHECK_CLOSE( parsed->drfs.at(0)->lowerEnergy(), file.first_keV, 1.0E-3 );
      BOOST_CHECK_CLOSE( parsed->drfs.at(0)->upperEnergy(), file.last_keV, 1.0E-3 );
      BOOST_REQUIRE_EQUAL( parsed->notes.size(), (file.unit_in_note ? 1u : 0u) );
      if( file.unit_in_note )
        BOOST_CHECK( parsed->notes[0].find( string("in ") + file.unit_in_note ) != string::npos );
    }
  }//for( const TestFile &file : files )

  BOOST_CHECK( parse_text( "eff.csv", "Energy (MeV),Efficiency\n0.045,0.4\n0.662,0.1\n" )->notes.empty() );
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvWithoutUnits )


/** Rows of energy/efficiency CSVs that are not only numbers: they must not shift the columns, nor silently end the curve. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvRows )
{
  set_dirs();

  const vector<pair<const char *,string>> files = {
    { "thousands separators",
      "Energy (keV),Efficiency\r\n60.0,0.40\r\n344.0,0.30\r\n662.0,0.15\r\n\"1,173.0\",0.09\r\n\"1,332.0\",0.08\r\n" },
    { "thousands separators, without decimals for the energies",
      "Energy (keV),Efficiency\n60,0.40\n344,0.30\n662,0.15\n\"1,173\",0.09\n\"1,332\",0.08\n" },
    { "thousands separators, without any decimals",
      "Energy (keV),Efficiency (%)\n60,40\n344,30\n662,15\n\"1,173\",9\n\"1,332\",8\n" },
    { "thousands separators, in eV",
      "Energy (eV),Efficiency (%)\n\"60,000\",40\n\"344,000\",30\n\"662,000\",15\n\"1,173,000\",9\n\"1,332,000\",8\n" },
    { "an uncertainty that is not known",
      "Energy (keV),Efficiency,Eff Unc\n60,0.40,0.01\n344,0.30,N/A\n662,0.15,0.01\n1173,0.09,0.01\n1332,0.08,0.01\n" },
    { "remarks",
      "Energy (keV),Efficiency\n60,0.40\n344,0.30,\"Eu152, weak\"\n662,0.15,C:\\cal\\cs\n1173,0.09\n1332,0.08\n" },
    { "an empty cell before the efficiency",
      "Energy (keV),FWHM,Efficiency,Eff Unc\n60,1.0,0.40,0.01\n344,,0.30,0.015\n662,1.5,0.15,0.01\n1173,1.8,0.09,0.01\n1332,1.9,0.08,0.01\n" },
    { "an empty uncertainty before the efficiency",
      "Energy (keV),Eff Unc,Eff\n60,0.01,0.40\n344,,0.30\n662,0.01,0.15\n1173,0.01,0.09\n1332,0.01,0.08\n" },
    { "an empty column",
      "Energy (keV),,Efficiency\n60,,0.40\n344,,0.30\n662,,0.15\n1173,,0.09\n1332,,0.08\n" },
    { "padded by a spreadsheet, with an empty row",
      "Energy (keV),Efficiency,,\n60,0.40,,\n344,0.30,,\n,,,\n662,0.15,,\n1173,0.09,,\n1332,0.08,,\n" },
    { "lined up with tabs",
      "Energy (keV)\tEfficiency\n60\t\t0.40\n344\t\t0.30\n662\t\t0.15\n1173\t0.09\n1332\t0.08\n" },
    { "titles separated by a comma, and rows by spaces",
      "Energy (keV),Efficiency\n60 0.40\n344 0.30\n662 0.15\n1173 0.09\n1332 0.08\n" },
    { "a last line that is not data",
      "Energy (keV),Efficiency\n60,0.40\n344,0.30\n662,0.15\n1173,0.09\n1332,0.08\nSum,1.02\n" },
  };

  for( const pair<const char *,string> &file : files )
  {
    BOOST_TEST_CONTEXT( file.first )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = parse_text( "eff.csv", file.second ) );
      if( !parsed )
        continue;

      const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 60.0f ), 0.40f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 344.0f ), 0.30f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 1173.0f ), 0.09f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 1332.0f ), 0.08f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->upperEnergy(), 1332.0, 1.0E-3 );
      BOOST_CHECK( parsed->notes.empty() );
    }
  }//for( const pair<const char *,string> &file : files )

  // A point that can not be read is refused, naming its line
  for( const char * const row : { "344,N/A", "344,", "344,0.3x", "N/A,0.30", "3 44,0.30", "344,\"0,30\"" } )
  {
    const string contents = "Energy (keV),Efficiency\n60,0.40\n" + string(row) + "\n662,0.15\n1332,0.08\n";
    BOOST_CHECK_EXCEPTION( parse_text( "eff.csv", contents ), std::exception,
                           []( const std::exception &e ){ return SpecUtils::icontains( e.what(), "line 3" ); } );
  }

  // Energies with decimal commas are not a thousand times larger, and are refused, naming a line that has one
  for( const char * const contents : { "Energy (keV),Efficiency (%)\n\"59,541\",40\n\"122,061\",60\n\"661,657\",15\n",
                                       "Energy (keV),Efficiency (%)\n6,40\n\"13,946\",60\n\"59,541\",15\n",
                                       "Energy (MeV),Efficiency (%)\n\"0,060\",40\n\"0,122\",60\n\"0,662\",15\n",
                                       "Energy (MeV),Efficiency\n0.662,0.15\n\"1,173\",0.09\n\"1,332\",0.08\n",
                                       "Energy (keV)\tEfficiency\n60\t0,40\n122\t0,60\n662\t0,15\n",
                                       "Energy (keV)\tEff\tEff Unc\n60\t0,40\n122\t0,60\n662\t0,15\n" } )
  {
    BOOST_CHECK_EXCEPTION( parse_text( "eff.csv", contents ), std::exception,
                           []( const std::exception &e ){
                             return SpecUtils::icontains( e.what(), "line 2" ) || SpecUtils::icontains( e.what(), "line 3" )
                                    || SpecUtils::icontains( e.what(), "line 4" );
                           } );
  }

  // Another table after the efficiencies is not part of them, which the user is told
  const shared_ptr<const DrfImport::ParsedFile> two_tables = parse_text( "eff.csv",
    "Energy (keV),Efficiency\n60,0.40\n662,0.15\n1332,0.08\n\nEnergy (keV),FWHM\n60,1.1\n662,1.5\n1332,1.9\n" );
  BOOST_CHECK_EQUAL( two_tables->drfs.at(0)->getEnergyEfficiencyPair().size(), 3u );
  BOOST_CHECK_EQUAL( two_tables->notes.size(), 1u );
  BOOST_CHECK( !two_tables->notes.empty() && SpecUtils::icontains( two_tables->notes.front(), "line 6" ) );
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvRows )


/** If the decimal commas of a comma-separated file are not quoted, each number is split in two, and "60,0,40" used to be read as an
 efficiency of zero at 60 keV. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvDecimalCommasNotQuoted )
{
  set_dirs();

  for( const char * const contents : { "Energy (keV),Efficiency\n60,0,40\n344,0,30\n662,0,15\n1332,0,08\n",
                                       "Energy (keV),Efficiency (%)\n60,40,5\n344,30,2\n662,15,1\n1332,8,7\n",
                                       "Energy (keV),Efficiency\n59,5,0,40\n344,3,0,30\n661,7,0,15\n1332,5,0,08\n",
                                       "Energy (keV),Efficiency,Eff Unc\n60,0,40,0,01\n344,0,30,0,01\n662,0,15,0,01\n1332,0,08,0,01\n",
                                       "Energy (keV),Efficiency,Eff Unc\n60,0,40\n344,0,30\n662,0,15\n1332,0,08\n",
                                       "Energy (keV),Efficiency (%)\n60,4,05E+01\n344,3,02E+01\n662,1,51E+01\n1332,8,70E+00\n",
                                       "Energy (keV),Efficiency\n60,1,2E-01\n344,1,02E-01\n662,1,0E-02\n1332,1,1E-03\n",
                                       "Energy (keV),Efficiency (%)\n6E+01,40,5E+00\n3E+02,30,2E+00\n7E+02,15,1E+00\n1E+03,8,7E+00\n",
                                       "Energy (keV),Efficiency,Eff Unc\n60,1,2E-01,3E-02\n344,1,1E-01,2E-02\n662,1,1E-02,1E-03\n",
                                       "Energy (keV)\tEfficiency (%)\tDate\n60\t4,05E+01\n344\t3,02E+01\n662\t1,51E+01\n" } )
  {
    BOOST_TEST_CONTEXT( contents )
    {
      try
      {
        const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "eff.csv", contents );
        BOOST_ERROR( "Was read, with an efficiency at 662 keV of " << parsed->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f )
                     << ", and " << parsed->notes.size() << " notes" );
      }catch( std::exception & )
      {
        // As it should be
      }
    }
  }

  // More cells than titles are fine if they are not the rest of a number
  for( const char * const contents : { "Energy (keV),Efficiency\n60,0.40,Am241\n344,0.30,Eu152\n662,0.15,Cs137\n1332,0.08,Co60\n",
                                       "Energy (keV),Efficiency\n60,0.40,1.0\n344,0.30,1.2\n662,0.15,1.5\n1332,0.08,1.9\n",
                                       "Energy (keV),Efficiency (%)\n60,40,,\n344,30,,\n662,15,,\n1332,8,,\n",
                                       "Energy (keV),Efficiency\n60,4E-1,5E-2\n344,3E-1,4E-2\n662,15E-2,3E-2\n1332,8E-2,2E-2\n",
                                       "Energy (keV)\tEfficiency (%)\n60\t40\t1\n344\t30\t2\n662\t15\t3\n1332\t8\t4\n" } )
  {
    BOOST_TEST_CONTEXT( contents )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = parse_text( "eff.csv", contents ) );
      if( parsed )
        BOOST_CHECK_CLOSE( parsed->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
    }
  }
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvDecimalCommasNotQuoted )


/** Same, but the rows end with text, like the name of the nuclide, so not all of the cells without a title are numbers. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvDecimalCommasBeforeText )
{
  set_dirs();

  for( const char * const contents : { "Energy (keV),Efficiency (%),Nuclide\n60,40,5,Am241\n344,30,2,Eu152\n662,15,1,Cs137\n1332,8,7,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n59,5,40,5,Am241\n344,3,30,2,Eu152\n661,7,15,1,Cs137\n1332,5,8,7,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n60,4,05E+01,Am241\n344,3,02E+01,Eu152\n662,1,51E+01,Cs137\n1332,8,70E+00,Co60\n",
                                       "Energy (keV),Efficiency (%),Eff Unc (%),Nuclide\n60,40,5,1,2,Am241\n344,30,2,1,1,Eu152\n662,15,1,0,9,Cs137\n1332,8,7,0,5,Co60\n",
                                       "Energy (keV),Efficiency (%)\n60,40,5,Am241\n344,30,2,Eu152\n662,15,1,Cs137\n1332,8,7,Co60\n",
                                       "Nuclide,Energy (keV),Efficiency (%),Lab\nAm241,60,40,5,SNL\nEu152,344,30,2,SNL\nCs137,662,15,1,SNL\nCo60,1332,8,7,SNL\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n60,40,Am241\n344,30,Eu152\n662,15,1,Cs137\n1332,8,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n60,40,5,\n344,30,2,\n662,15,1,\n1332,8,7,\n",
                                       "Energy (keV),Efficiency (%),Source\n60,40,5,Am241\n344,30,2,\n662,15,1,\n1332,8,7,\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,5,Am241,\n344,30,2,Eu152,\n662,15,1,Cs137,\n1332,8,7,Co60,\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,5,Am-241\n344,30,2,Eu-152\n662,15,1,Cs-137\n1332,8,7,Co-60\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,5,,\n344,30,2,,\n662,15,1,,\n1332,8,7,,\n",
                                       "Energy (keV),Efficiency (%),Counts,Nuclide\n60,40,1000,Am241\n344,30,2000,Eu152\n662,15,1,3000,Cs137\n1332,8,4000,Co60\n",
                                       "Nuclide,Energy (keV),Efficiency (%)\nAm241,60,40\nEu152,344,30\nCs137,662,15,1,SNL\nCo60,1332,8\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,5,Am 241,\n344,30,2,Eu 152,\n662,15,1,Cs 137,\n1332,8,7,Co 60,\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,5,241 Am,\n344,30,2,152 Eu,\n662,15,1,137 Cs,\n1332,8,7,60 Co,\n",
                                       "Energy (keV),Efficiency (%),Eff Unc (%),Nuclide,Lab,Comment\n60,40,5,0,9,Am241,,\n344,30,2,0,9,Eu152,,\n662,15,1,0,9,Cs137,,\n1332,8,7,0,9,Co60,,\n",
                                       "Energy (keV),Efficiency (%),Isotope,Nuclide\n60,40,5,241,Am241\n344,30,2,152,Eu152\n662,15,1,137,Cs137\n1332,8,7,60,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Parent nuclide\n60,40,5,Am241,Pu241\n344,30,2,Eu152,\n662,15,1,Cs137,\n1332,8,7,Co60,\n" } )
  {
    BOOST_TEST_CONTEXT( contents )
    {
      try
      {
        const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "eff.csv", contents );
        BOOST_ERROR( "Was read, with an efficiency at 662 keV of " << parsed->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f )
                     << ", and " << parsed->notes.size() << " notes" );
      }catch( std::exception & )
      {
        // As it should be
      }
    }
  }

  // The same rows with decimal points, with no decimals, or with the commas in quotes or between tabs, are not ambiguous
  for( const char * const contents : { "Energy (keV),Efficiency (%),Nuclide\n60,40.5,Am241\n344,30.2,Eu152\n662,15.0,Cs137\n1332,8.7,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n60,40,Am241\n344,30,Eu152\n662,15,Cs137\n1332,8,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide\n60,40,Am241,A note\n344,30,Eu152\n662,15,Cs137\n1332,8,Co60\n",
                                       "Energy (keV),Efficiency (%),Eff Unc (%),Nuclide\n60,40,5,Am241\n344,30,2,Eu152\n662,15,1,Cs137\n1332,8,7,Co60\n",
                                       "Energy (keV),Efficiency (%),Eff Unc (%)\n60,40,5,Am241\n344,30,2,Eu152\n662,15,1,Cs137\n1332,8,7,Co60\n",
                                       "Energy (keV),Efficiency (%),Counts\n60,40,1000\n344,30,2000,weak\n662,15,3000\n1332,8,4000\n",
                                       "Energy (keV),Efficiency (%),Counts,Source\n60,40,1000,Am241\n344,30,2000,Eu152,weak\n662,15,3000,Cs137\n1332,8,4000,Co60\n",
                                       "Energy (keV),Efficiency (%)\n60,40\n344,30,2000,weak\n662,15\n1332,8\n",
                                       "Energy (keV),Efficiency (%),Eff Unc (%)\n60,40,5,\n344,30,2,\n662,15,1,\n1332,8,7,\n",
                                       "Energy (keV),Efficiency (%),Counts,Nuclide\n60,40,1000,Am241,\n344,30,2000,Eu152,\n662,15,3000,Cs137,\n1332,8,4000,Co60,\n",
                                       "Energy (keV),Efficiency (%),Counts,Nuclide\n60,40,1000,Am241,weak\n344,30,2000,Eu152,ok\n662,15,3000,Cs137,ok\n1332,8,4000,Co60,ok\n",
                                       "Energy (keV),Efficiency (%),Counts,Nuclide\n60,40,1000,Am241\n344,30,2000,,weak\n662,15,3000,Cs137\n1332,8,4000,Co60\n",
                                       "Energy (keV),Efficiency (%),Nuclide,Comment\n60,40,Am241,,\n344,30,Eu152,2,\n662,15,Cs137,,\n1332,8,Co60,,\n",
                                       "Energy (keV),Efficiency (%),Isotope,Element\n60,40,241,Am,\n344,30,152,Eu,\n662,15,137,Cs,\n1332,8,60,Co,\n",
                                       "Energy (keV),Efficiency (%),Nuclide activity (Bq)\n60,40,1000,\n344,30,2000,\n662,15,3000,\n1332,8,4000,\n",
                                       "Energy (keV),Efficiency (%),Counts,\n60,40,1000,\n344,30,2000,weak\n662,15,3000,\n1332,8,4000,\n",
                                       "Energy (keV),Efficiency (%),Counts,Source,\n60,40,1000,Am241,\n344,30,2000,Eu152,weak\n662,15,3000,Cs137,\n1332,8,4000,Co60,\n",
                                       "Nuclide,Energy (keV),Efficiency (%),Counts,\nAm241,60,40,1000,\nEu152,344,30,2000,weak\nCs137,662,15,3000,\nCo60,1332,8,4000,\n",
                                       "Energy (keV),Efficiency (%),,\n60,40,,\n344,30,2000,weak\n662,15,,\n1332,8,,\n",
                                       "Energy (keV),Efficiency (%),Isotope,Nuclide\n60,40,241,Am241\n344,30,152,Eu152\n662,15,137,Cs137\n1332,8,60,Co60\n",
                                       "Energy (keV),Efficiency (%),Isotope,Nuclide\n60,40,241,Am241,\n344,30,152,Eu152,\n662,15,137,Cs137,\n1332,8,60,Co60,\n",
                                       "Energy (keV),Efficiency (%),Isotope,Nuclide\n60,40,241,Am241\n344,30,152,Eu152,weak\n662,15,137,Cs137\n1332,8,60,Co60\n",
                                       "Energy (keV),Efficiency (%),Number of isotopes,Nuclide\n60,40,1,Am241\n344,30,1,Eu152\n662,15,1,Cs137\n1332,8,1,Co60\n",
                                       "Energy (keV),Efficiency (%),Isotope,Counts,Source\n60,40,241,1000,Am241,\n344,30,152,2000,Eu152,\n662,15,137,3000,Cs137,\n1332,8,60,4000,Co60,\n",
                                       "Energy (keV),Efficiency (%),Counts,Nuclide\n60,40,1000,Am 241,ok\n344,30,2000,Eu 152,ok\n662,15,3000,Cs 137,ok\n1332,8,4000,Co 60,ok\n",
                                       "Element,Energy (keV),Efficiency (%),Isotope,Distance\nAm,60,40,241,25 cm\nEu,344,30,152,25 cm\nCs,662,15,137,25 cm\nCo,1332,8,60,25 cm\n" } )
  {
    BOOST_TEST_CONTEXT( contents )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = parse_text( "eff.csv", contents ) );
      if( parsed )
        BOOST_CHECK_CLOSE( parsed->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
    }
  }
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvDecimalCommasBeforeText )


/** The uncertainties of a file with many points are used as well. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvUncertaintiesOfManyPoints )
{
  set_dirs();

  for( const size_t num_points : { size_t(100), size_t(101), size_t(1000) } )
  {
    BOOST_TEST_CONTEXT( num_points << " points" )
    {
      // From 50 to 3000 keV, with an uncertainty that goes from 10% to 2%
      string contents = "Energy (keV),Efficiency,Eff Unc\n";
      for( size_t i = 0; i < num_points; ++i )
      {
        const double frac = static_cast<double>(i) / (num_points - 1), eff = 0.5*exp( -3.0*frac );
        char line[128];
        snprintf( line, sizeof(line), "%.4f,%.6f,%.8f\n", 50.0*pow( 60.0, frac ), eff, eff*(0.10 - 0.08*frac) );
        contents += line;
      }

      const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "eff.csv", contents );
      BOOST_CHECK_MESSAGE( parsed->notes.empty(), (parsed->notes.empty() ? string() : parsed->notes[0]) );

      const shared_ptr<const DetectorEfficiencyUncert> uncert = parsed->drfs.at(0)->efficiencyUncert();
      BOOST_CHECK( uncert && !uncert->isEmpty() );
      if( uncert && !uncert->isEmpty() )
      {
        const vector<double> values = uncert->fracUncertainties( { 50.0, 387.298, 3000.0 } );
        BOOST_CHECK_CLOSE( values.at(0), 0.10, 1.0 );
        BOOST_CHECK_CLOSE( values.at(1), 0.06, 1.0 );
        BOOST_CHECK_CLOSE( values.at(2), 0.02, 1.0 );
        BOOST_CHECK_LE( uncert->covarianceEnergies().size(), DetectorEfficiencyUncert::sm_maxCovarianceNodes );
      }

      // The efficiencies themselves keep all their points
      BOOST_CHECK_EQUAL( parsed->drfs.at(0)->getEnergyEfficiencyPair().size(), num_points );
    }//BOOST_TEST_CONTEXT
  }//for( loop over number of points )
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvUncertaintiesOfManyPoints )


/** Rows of an ISOCS .ecc file that do not have the numbers their label names. */
BOOST_AUTO_TEST_CASE( EccBadRows )
{
  set_dirs();

  const string path = SpecUtils::append_path( g_test_file_dir, "det_eff/Detective-X_in-situ.ecc" );
  const string good = *DrfImport::readFile( path );
  BOOST_CHECK_CLOSE( parse_text( "good.ecc", good )->drfs.at(0)->farFieldIntrinsicEfficiency( 661.0f ), 1.83227E-7f, 1.0E-3 );

  const auto replaced = [&good]( const string &from, const string &to ) -> string {
    string answer = good;
    const size_t pos = answer.find( from );
    BOOST_REQUIRE( pos != string::npos );
    answer.replace( pos, from.size(), to );
    return answer;
  };

  string decimal_commas = good;
  std::replace( begin(decimal_commas), end(decimal_commas), '.', ',' );

  for( const string &bad : { decimal_commas,
                             replaced( "1.83227e-7", "**********" ),              //the efficiency at 661 keV
                             replaced( "1.43906e-2", "**********" ),              //another column of that row
                             good.substr( 0, good.find( "1.43906e-2" ) + 10 ) } ) //the file ends there
  {
    BOOST_CHECK_EXCEPTION( parse_text( "bad.ecc", bad ), std::exception,
                           []( const std::exception &e ){ return SpecUtils::icontains( e.what(), "7 numbers" ); } );
  }

  // An area that is not a number is unknown, rather than the part of it before the comma
  BOOST_CHECK_EQUAL( parse_text( "area.ecc", replaced( "7.85398e+7", "7,85398e+7" ) )->sourceArea, 0.0 );
}//BOOST_AUTO_TEST_CASE( EccBadRows )


BOOST_AUTO_TEST_CASE( ParFileHeaderGuards )
{
  set_dirs();

  // A record marker at the very start used to wrap the framing arithmetic around, and read before
  //  the buffer; every placement near the start must be rejected cleanly.
  const double marker = 4707532.0;
  for( size_t offset = 0; offset <= 40; ++offset )
  {
    vector<uint8_t> bytes( 64, 0 );
    memcpy( &bytes[offset], &marker, sizeof(marker) );
    BOOST_CHECK_THROW( DetEffG2kPar::parseParFile( bytes ), std::exception );
  }

  // ... and a header whose energy count does not fit before the first record
  DetEffG2kPar::ParFile par;
  string good = synthetic_par_bytes( par );
  good[0x10] = static_cast<char>( 200 );  //claims 200 energies
  BOOST_CHECK_THROW( DetEffG2kPar::parseParFile( vector<uint8_t>( begin(good), end(good) ) ), std::exception );

  // Grids that can not be interpolated: these used to be read, and then be read past their end, or give an out of range index
  const auto check_grid = []( const uint16_t ncols, const uint16_t nrows, const double theta_step, const double r_step,
                              const bool valid ){
    DetEffG2kPar::ParFile grids;
    synthetic_par_bytes( grids );
    for( DetEffG2kPar::ParGrid &g : grids.grids )
    {
      g.ncols = ncols;
      g.nrows = nrows;
      g.theta_step_rad = theta_step;
      g.r_step = r_step;
      g.V.assign( static_cast<size_t>(ncols) * nrows, 2000 );
    }
    const string data = ParTestUtils::par_file_bytes( grids );
    const vector<uint8_t> bytes( begin(data), end(data) );
    BOOST_TEST_CONTEXT( ncols << " by " << nrows << " grid with steps " << theta_step << ", " << r_step )
    {
      if( valid )
        BOOST_CHECK_NO_THROW( DetEffG2kPar::parseParFile( bytes ) );
      else
        BOOST_CHECK_THROW( DetEffG2kPar::parseParFile( bytes ), std::exception );
    }
  };//check_grid

  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  check_grid( 73, 40, 0.0436, 0.2, true );
  check_grid( 2, 2, 3.14, 5.0, true );
  check_grid( 73, 1, 0.0436, 0.2, false );
  check_grid( 1, 73, 0.0436, 0.2, false );
  for( const double bad_step : { nan, inf, 0.0, -0.1, 1.0E-20 } )
  {
    check_grid( 73, 40, bad_step, 0.2, false );
    check_grid( 73, 40, 0.0436, bad_step, false );
  }
}//BOOST_AUTO_TEST_CASE( ParFileHeaderGuards )


BOOST_AUTO_TEST_CASE( MoreImportChoices )
{
  set_dirs();

  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );
  const shared_ptr<const DrfImport::ParsedFile> gameff
                  = parse_path( SpecUtils::append_path( det_eff, "example_extractedfromgamanal_gamEff.csv" ) );
  BOOST_REQUIRE( gameff->kind == FileKind::EfficiencyCsv );

  // A plain efficiency CSV may already be per unit area or mass: relabelled, values unchanged
  const DrfImport::Source csv_only = DrfImport::makeSource( gameff, nullptr, 0 );
  BOOST_REQUIRE( csv_only.status == Status::Ready );
  BOOST_CHECK( offers( csv_only, Interpretation::FixedPerCm2 ) );
  DrfImport::Options options;
  options.interpretation = Interpretation::FixedTotal;
  const DrfImport::Result total = DrfImport::build( csv_only, options );
  options.interpretation = Interpretation::FixedPerCm2;
  const DrfImport::Result per_cm2 = DrfImport::build( csv_only, options );
  BOOST_REQUIRE( total.drf && per_cm2.drf );
  BOOST_CHECK( per_cm2.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2 );
  BOOST_CHECK_CLOSE( per_cm2.drf->efficiencyCurve()->efficiency( 661.0f ),
                     total.drf->efficiencyCurve()->efficiency( 661.0f ), 1.0E-4 );

  // ...which can make them larger than one, but not if they are a fraction of the gammas
  {
    const string csv = "Energy (keV), Efficiency\n60, 0.5\n122, 30.1\n662, 25.2\n1332, 20.1\n";
    const shared_ptr<const DrfImport::ParsedFile> file = DrfImport::parseFile( "soil.csv", make_shared<const string>( csv ), false );
    BOOST_REQUIRE( file->kind == FileKind::EfficiencyCsv );
    const DrfImport::Source source = DrfImport::makeSource( file, nullptr, 0 );

    DrfImport::Options opts;
    opts.diameter = 5.0*PhysicalUnits::cm;
    opts.distance = 25.0*PhysicalUnits::cm;
    for( const Interpretation interp : { Interpretation::FixedPerGram, Interpretation::FixedPerCm2, Interpretation::FixedPerM2 } )
    {
      opts.interpretation = interp;
      const DrfImport::Result result = DrfImport::build( source, opts );
      BOOST_REQUIRE_MESSAGE( result.drf, result.error );
      BOOST_CHECK_CLOSE( result.drf->efficiencyCurve()->efficiency( 662.0f ), 25.2f, 1.0E-3 );
    }

    for( const Interpretation interp : { source.defaultInterpretation, Interpretation::FixedTotal,
                                         Interpretation::FarFieldIntrinsic, Interpretation::FarFieldAbsolute } )
    {
      opts.interpretation = interp;
      const DrfImport::Result result = DrfImport::build( source, opts );
      BOOST_CHECK( !result.drf && (result.status == Status::Error) );
      BOOST_CHECK( SpecUtils::icontains( result.error, "above 1.2" ) );
    }

    // The same for a caller that already knows what the efficiencies are
    using GeomType = DetectorPeakResponse::EffGeometryType;
    for( const GeomType type : { GeomType::FixedGeomActPerGram, GeomType::FixedGeomTotalAct, GeomType::FarFieldIntrinsic } )
    {
      istringstream strm( csv );
      DetectorPeakResponse drf;
      const auto read = [&](){ drf.fromEnergyEfficiencyCsv( strm, 5.0f*PhysicalUnits::cm, 0.0, PhysicalUnits::keV, type ); };
      if( type == GeomType::FixedGeomActPerGram )
        BOOST_CHECK_NO_THROW( read() );
      else
        BOOST_CHECK_THROW( read(), std::exception );
    }
  }

  // With no name given, the suggested one is used (a copy is re-hashed on the way)
  BOOST_CHECK_EQUAL( total.drf->name(), csv_only.name );

  // A GADRAS Detector.dat pairs with any efficiency CSV, as intrinsic efficiencies
  const shared_ptr<const DrfImport::ParsedFile> dat
      = parse_path( SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" ) );
  BOOST_REQUIRE( DrfImport::areCompanions( gameff->kind, dat->kind ) );
  const DrfImport::Source paired = DrfImport::makeSource( dat, gameff, 0 );
  BOOST_REQUIRE_MESSAGE( paired.status == Status::Ready, paired.error );
  BOOST_CHECK( !paired.notes.empty() );
  const DrfImport::Result paired_drf = DrfImport::build( paired, DrfImport::Options() );
  BOOST_REQUIRE( paired_drf.drf );
  BOOST_CHECK( paired_drf.drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_CHECK( paired_drf.drf->geometry() );
  BOOST_CHECK_GT( paired_drf.drf->detectorDiameter(), 0.0f );

  // An ANGLE detector model with no reference curve says why it isn't offered as a generic detector
  const DrfImport::Source no_ref = DrfImport::makeSource(
                        parse_path( SpecUtils::append_path( det_eff, "Angle-no-refcurve.outx" ) ), nullptr, 0 );
  BOOST_CHECK( !offers( no_ref, Interpretation::GenericDetector ) );
  bool explained = false;
  for( const string &note : no_ref.notes )
    explained |= SpecUtils::icontains( note, "reference efficiency curve" );
  BOOST_CHECK( explained );

  // A UTF-8 BOM, or spaces and quotes around CSV column names, don't hide a file's kind
  {
    const shared_ptr<const string> dat_bytes = DrfImport::readFile(
                SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" ) );
    const shared_ptr<const DrfImport::ParsedFile> with_bom
               = DrfImport::parseFile( "Detector.dat", make_shared<const string>( "\xEF\xBB\xBF" + *dat_bytes ), false );
    BOOST_CHECK( with_bom->kind == FileKind::GadrasDetectorDat );

    const string spaced = "\"Energy (keV)\", \"Efficiency (%)\"\n60, 10.5\n122, 20.1\n662, 5.2\n1332, 2.1\n";
    const vector<FileKind> kinds = DrfImport::candidateKinds( reinterpret_cast<const uint8_t *>( spaced.data() ),
                                                              spaced.size(), spaced.size() );
    BOOST_CHECK( std::find( begin(kinds), end(kinds), FileKind::EfficiencyCsv ) != end(kinds) );
  }
}//BOOST_AUTO_TEST_CASE( MoreImportChoices )


BOOST_AUTO_TEST_CASE( GroupFilesOfAFolder )
{
  set_dirs();

  using DrfImport::InputFile;
  using DrfImport::FoundDetector;

  const string det_eff = SpecUtils::append_path( g_test_file_dir, "det_eff" );
  const string generic = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors" );
  const auto file = []( const string &relative, const string &path ) -> InputFile {
    InputFile f;
    f.relativePath = relative;
    f.data = DrfImport::readFile( path );
    return f;
  };

  // A dropped folder: two GADRAS detectors, a geometry-only GADRAS detector, an ISOCS .par grid
  //  with its DETECTOR.txt in the ISOCS layout, an .ecc, a three-row relative-efficiency table,
  //  and two files that are not detectors.
  vector<InputFile> files;
  for( const char *name : { "HPGe 40%", "NaI 3x3" } )
  {
    for( const char *f : { "Detector.dat", "Efficiency.csv" } )
      files.push_back( file( string("Lab/") + name + "/" + f,
                             SpecUtils::append_path( SpecUtils::append_path( generic, name ), f ) ) );
  }
  files.push_back( file( "Lab/Portal NaI/Detector.dat",
                         SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" ) ) );
  files.push_back( file( "Lab/isocs/DCG/DET1/mock.par", SpecUtils::append_path( det_eff, "mock.par" ) ) );
  files.push_back( file( "Lab/isocs/PARAMETERS/DETECTOR.TXT", SpecUtils::append_path( det_eff, "mock_DETECTOR.txt" ) ) );
  files.push_back( file( "Lab/insitu.ecc", SpecUtils::append_path( det_eff, "Detective-X_in-situ.ecc" ) ) );

  {
    // The first three detectors of the shipped table
    ifstream input( SpecUtils::append_path( g_data_dir, "common_drfs.tsv" ).c_str() );
    string line, table;
    size_t num_rows = 0;
    while( std::getline( input, line ) && (num_rows < 3) )
    {
      if( SpecUtils::istarts_with( line, "FLAT" ) )  //a placeholder row with no efficiency
        continue;
      table += line + "\n";
      const string trimmed = SpecUtils::trim_copy( line );  //the file has rows of only tabs
      if( !trimmed.empty() && (trimmed[0] != '#') )
        ++num_rows;
    }
    InputFile f;
    f.relativePath = "Lab/site_effs.tsv";
    f.data = make_shared<string>( table );
    files.push_back( f );
  }

  InputFile notes;
  notes.relativePath = "Lab/README.txt";
  notes.data = make_shared<string>( "These are our detectors.\n" );
  files.push_back( notes );
  InputFile picture;
  picture.relativePath = "Lab/HPGe 40%/photo.jpg";
  picture.data = make_shared<string>( string("\xFF\xD8\xFF\xE0", 4) + string( 200, '\0' ) );
  files.push_back( picture );

  vector<string> skipped;
  const vector<FoundDetector> found = DrfImport::groupFiles( files, &skipped );

  const auto find = [&found]( const string &folder, const FileKind kind ) -> const FoundDetector * {
    for( const FoundDetector &d : found )
    {
      if( (d.folder == folder) && (d.kind == kind) )
        return &d;
    }
    return nullptr;
  };

  BOOST_CHECK_EQUAL( skipped.size(), 2u );

  // GADRAS pairs: one detector each, named for their folders, ready to use
  for( const char *name : { "HPGe 40%", "NaI 3x3" } )
  {
    const string folder = string("Lab/") + name;
    const FoundDetector *d = nullptr;
    for( const FoundDetector &f : found )
    {
      if( f.folder == folder )
        d = &f;
    }
    BOOST_REQUIRE_MESSAGE( d, "No detector found in " << folder );
    BOOST_CHECK_EQUAL( d->files.size(), 2u );
    BOOST_CHECK( d->source.status == Status::Ready );
    BOOST_CHECK( d->drf && d->drf->isValid() );
    BOOST_CHECK_MESSAGE( d->drf && (d->drf->name() == name), "DRF named '" << (d->drf ? d->drf->name() : "") << "'" );
  }

  // The lone Detector.dat needs characterizing
  const FoundDetector * const portal = find( "Lab/Portal NaI", FileKind::GadrasDetectorDat );
  BOOST_REQUIRE( portal );
  BOOST_CHECK( portal->source.status == Status::NeedsCharacterization );
  BOOST_CHECK( !portal->drf );

  // The .par grid found the DETECTOR.txt in the PARAMETERS folder above it
  const FoundDetector * const grid = find( "Lab/isocs/DCG/DET1", FileKind::ParGrid );
  BOOST_REQUIRE( grid );
  BOOST_REQUIRE_EQUAL( grid->files.size(), 2u );
  BOOST_CHECK_EQUAL( grid->files[1], "Lab/isocs/PARAMETERS/DETECTOR.TXT" );
  BOOST_CHECK( grid->source.status == Status::Ready );
  BOOST_CHECK( grid->source.recordNames.empty() );

  BOOST_CHECK( find( "Lab", FileKind::IsocsEcc ) );

  // One detector per row of the table, each with its own name
  size_t num_table_rows = 0;
  for( const FoundDetector &d : found )
  {
    if( (d.folder == "Lab") && (d.files.size() == 1) && (d.files[0] == "Lab/site_effs.tsv") )
    {
      ++num_table_rows;
      BOOST_CHECK( !d.name.empty() && (d.name != "site_effs") );
      BOOST_CHECK( d.drf );
    }
  }
  BOOST_CHECK_EQUAL( num_table_rows, 3u );

  BOOST_CHECK_EQUAL( found.size(), 2u + 1u + 1u + 1u + 3u );
}//BOOST_AUTO_TEST_CASE( GroupFilesOfAFolder )


/** An ANGLE file whose crystal, core and dead layer do not fit together has no usable geometry: like for a well detector,
 its efficiencies can still be used, and the user is told why there is no model of the detector. */
BOOST_AUTO_TEST_CASE( AngleGeometryThatDoesNotFit )
{
  set_dirs();

  const string path = SpecUtils::append_path( g_test_file_dir, "det_eff/Angle-coatings-shield.outx" );
  const string good = *DrfImport::readFile( path );
  const string core = "<core height=\"45\" radius=\"5\"";                          //the crystal has a radius of 30 mm, and is 60 mm long
  const string dead_layer = "<inactiveGe topThickness=\"0.6\" sideThickness=\"0.8\"";
  BOOST_REQUIRE( SpecUtils::contains( good, core.c_str() ) && SpecUtils::contains( good, dead_layer.c_str() ) );

  const auto make_source = []( const string &contents ) -> DrfImport::Source {
    return DrfImport::makeSource( parse_text( "detector.outx", contents ), nullptr, 0 );
  };

  const DrfImport::Source good_src = make_source( good );
  BOOST_CHECK( offers( good_src, Interpretation::GenericDetector ) );
  BOOST_REQUIRE( good_src.generic );
  BOOST_CHECK( good_src.generic->ceeloResponse() );

  struct Change{ string from, to, in_note; };
  const vector<Change> changes = {
    { core, "<core height=\"45\" radius=\"31\"", "bore" },
    { core, "<core height=\"45\" radius=\"30\"", "bore" },
    { core, "<core height=\"45\" radius=\"29.5\"", "bore" },    //wider than what the dead layer leaves
    { core, "<core height=\"61\" radius=\"5\"", "bore" },
    { dead_layer, "<inactiveGe topThickness=\"0.6\" sideThickness=\"30\"", "dead layer" },
    { dead_layer, "<inactiveGe topThickness=\"60\" sideThickness=\"0.8\"", "dead layer" },
  };

  for( const Change &change : changes )
  {
    BOOST_TEST_CONTEXT( change.to )
    {
      string contents = good;
      SpecUtils::ireplace_all( contents, change.from.c_str(), change.to.c_str() );
      const DrfImport::Source src = make_source( contents );
      BOOST_CHECK( src.status == Status::Ready );
      BOOST_CHECK( src.base );
      BOOST_CHECK( !src.generic );
      BOOST_CHECK( !offers( src, Interpretation::GenericDetector ) );
      BOOST_CHECK_MESSAGE( std::any_of( begin(src.notes), end(src.notes), [&change]( const string &note ){
                             return SpecUtils::icontains( note, change.in_note );
                           } ), "No note about the " << change.in_note );
    }//BOOST_TEST_CONTEXT
  }//for( const Change &change : changes )

  // Without efficiencies there is nothing left to use, and the error has the reason
  string detector_only = *DrfImport::readFile( SpecUtils::append_path( g_test_file_dir, "det_eff/Angle-detector-only.detx" ) );
  BOOST_CHECK( make_source( detector_only ).status == Status::NeedsCharacterization );
  const size_t core_pos = detector_only.find( "<core height=\"" );
  BOOST_REQUIRE( core_pos != string::npos );
  detector_only.insert( core_pos + strlen("<core height=\""), "9" );
  const DrfImport::Source no_use = make_source( detector_only );
  BOOST_CHECK( no_use.status == Status::Error );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( no_use.error, "bore depth" ), no_use.error );

  // Also when only the geometry is wanted
  const string temp_path = SpecUtils::temp_file_name( "InterSpec_angle", SpecUtils::temp_dir() ) + ".detx";
  {
    ofstream output( temp_path.c_str(), ios::binary );
    output << detector_only;
  }
  string from_name;
  vector<string> geometry_notes;
  BOOST_CHECK( !DrfImport::geometryFromFile( temp_path, "detector.detx", from_name, geometry_notes ) );
  SpecUtils::remove_file( temp_path );
  BOOST_CHECK( !geometry_notes.empty() && SpecUtils::icontains( geometry_notes.front(), "bore depth" ) );

  // A GADRAS Detector.dat with a dead layer (parameter 51) that is thicker than the crystal
  string dat = *DrfImport::readFile( SpecUtils::append_path( g_test_file_dir, "gadras_detectors/NaI_3x3_text/Detector.dat" ) );
  const size_t dead_pos = dat.find( "\n 51 " );
  BOOST_REQUIRE( dead_pos != string::npos );
  const size_t dead_end = dat.find( '\n', dead_pos + 1 );
  dat.replace( dead_pos, dead_end - dead_pos, "\n 51  9000.0  0  Dead layer" );
  const DrfImport::Source bad_dat = DrfImport::makeSource( parse_text( "Detector.dat", dat ), nullptr, 0 );
  BOOST_CHECK( bad_dat.status == Status::Error );
  BOOST_CHECK_MESSAGE( std::any_of( begin(bad_dat.notes), end(bad_dat.notes), []( const string &note ){
                         return SpecUtils::icontains( note, "dead layer" );
                       } ), "No note about the dead layer" );
}//BOOST_AUTO_TEST_CASE( AngleGeometryThatDoesNotFit )


/** A layer needs a material with a density, and a composition; if it has none, the geometry can not be used: with a density
 of zero the detector was modeled as a flat disk, and with "nan" its efficiency was not a number, both without a message. */
BOOST_AUTO_TEST_CASE( GeometryWithUnusableMaterial )
{
  set_dirs();

  auto gadras = make_shared<DetectorPeakResponse>();
  gadras->fromGadrasDirectory( SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml" ) );
  BOOST_REQUIRE( gadras->geometry() && (gadras->geometry()->materials.size() == 2) );
  BOOST_CHECK( gadras->geometry()->problems().empty() );

  const auto make_csv = []( const ceelo::GeometryDescriptor &geometry ) -> string {
    string xml = geometry.to_xml_string();
    SpecUtils::ireplace_all( xml, "\r", "" );
    SpecUtils::ireplace_all( xml, "\n", "" );
    return "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
           "# Name,Det\r\n"
           "# where x is energy in MeV\r\n"
           "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
           "Det Intrinsic,50%,,-1.5,-0.6,-0.05,,,,,,,,,0.0,3.3,0.5,FarField\r\n"
           "# Detector geometry (CeeLo XML): " + xml + "\r\n"
           "Valid energy range: 50 keV to 3000 keV.\r\n";
  };//make_csv

  const shared_ptr<const DrfImport::ParsedFile> good = parse_text( "good.csv", make_csv( *gadras->geometry() ) );
  BOOST_CHECK( good->drfs.at(0)->geometry() );
  BOOST_CHECK( good->notes.empty() );

  // The spacers for a vacuum have next to no density, and are fine
  {
    ceelo::GeometryDescriptor vacuum = *gadras->geometry();
    vacuum.materials[1].density_g_per_cm3 = 1.0E-25;
    BOOST_CHECK( vacuum.problems().empty() );
    BOOST_CHECK( parse_text( "vacuum.csv", make_csv( vacuum ) )->drfs.at(0)->geometry() );
  }

  const double nan = std::numeric_limits<double>::quiet_NaN(), inf = std::numeric_limits<double>::infinity();
  vector<pair<string,ceelo::GeometryDescriptor>> bad;
  for( const size_t index : { size_t(0), size_t(1) } )
  {
    for( const double density : { 0.0, -2.7, nan, inf } )
    {
      bad.emplace_back( "density " + std::to_string(density) + " of material " + std::to_string(index), *gadras->geometry() );
      bad.back().second.materials[index].density_g_per_cm3 = density;
    }
  }
  bad.emplace_back( "no composition", *gadras->geometry() );
  bad.back().second.materials[1].composition.clear();
  bad.emplace_back( "mass fractions that add up to 0.5", *gadras->geometry() );
  for( ceelo::MaterialComponent &component : bad.back().second.materials[1].composition )
    component.mass_fraction *= 0.5;
  bad.emplace_back( "a mass fraction that is not a number", *gadras->geometry() );
  bad.back().second.materials[1].composition.at(0).mass_fraction = nan;

  for( const pair<string,ceelo::GeometryDescriptor> &geom : bad )
  {
    BOOST_TEST_CONTEXT( geom.first )
    {
      BOOST_CHECK( !geom.second.problems().empty() );

      // From a CSV file: read without its geometry, and the user is told
      const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "bad.csv", make_csv( geom.second ) );
      BOOST_CHECK( !parsed->drfs.at(0)->geometry() );
      BOOST_CHECK_MESSAGE( std::any_of( begin(parsed->notes), end(parsed->notes), []( const string &note ){
                             return SpecUtils::icontains( note, "geometry" );
                           } ), "No note about the geometry" );

      DetectorPeakResponse drf( "Det", "" );
      drf.fromExpOfLogPowerSeries( { -1.5f, -0.6f, -0.05f }, {}, 0.0, 6.6*PhysicalUnits::cm, PhysicalUnits::MeV, 50.0f, 3000.0f,
                                   DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
      drf.setGeometry( make_shared<const ceelo::GeometryDescriptor>( geom.second ) );

      // From a URL: read without its geometry
      DetectorPeakResponse from_url;
      BOOST_REQUIRE_NO_THROW( from_url.fromAppUrl( drf.toAppUrl() ) );
      BOOST_CHECK( !from_url.geometry() );

      // From XML: refused, or read without its geometry
      rapidxml::xml_document<char> doc;
      drf.toXml( &doc, &doc );
      DetectorPeakResponse from_xml;
      bool refused = false;
      try{ from_xml.fromXml( doc.first_node( "DetectorPeakResponse" ) ); }catch( std::exception & ){ refused = true; }
      BOOST_CHECK( refused || !from_xml.geometry() );
    }//BOOST_TEST_CONTEXT
  }//for( const pair<string,ceelo::GeometryDescriptor> &geom : bad )
}//BOOST_AUTO_TEST_CASE( GeometryWithUnusableMaterial )


/** Lengths in detector tables and GammaQuant files are in cm.  One with another unit must not be taken to be in cm: it is
 either converted, or the detector is left out, and the user told. */
BOOST_AUTO_TEST_CASE( UnitsInDetectorTables )
{
  set_dirs();

  const auto table = []( const string &distance, const string &radius ) -> string {
    return "#Name\tRelative Eff\teff.c name\tc0\tc1\tc2\tc3\tc4\tc5\tc6\tc7\tp0\tp1\tp2\tCalib Distance\tRadius (cm)\tG factor\n"
           "Det\t\t3x3 NaI\t-9.20\t-0.66\t-0.096\t0\t0\t0\t0\t0\t0\t0\t0\t" + distance + "\t" + radius + "\t0\n";
  };

  const auto gammaquant = []( const string &distance, const string &radius ) -> string {
    return "Detector ID\tDet\nCalibration Geometry\tPoint\nComments\tA comment\nFar-Field Point Source Eff Cal?\tYes\n\t\n"
           "Detector Radius - a (cm)\t" + radius + "\nSource to Detector Face - d (cm)\t" + distance + "\n"
           "Source Radius - r (cm)\t0\nDetector Setback (cm)\t0\nDetector Area - (cm2)\t45.6\n"
           "Source to Crystal Face - d (cm)\t25\nRelative Efficiency (%)\t40\n\t\nEFFICIENCY CALIBRATION\t\n"
           "Lower Energy Cutoff (keV)\t50\nUpper Energy Cutoff (keV)\t3000\n\t\ny = exp (a + b(lnx) + c(lnx)2)\t\n"
           "keV or MeV\tMeV\nCoefficient a\t-9.20\nCoefficient b\t-0.66\nCoefficient c\t-0.096\nCoefficient d\t0\n"
           "Coefficient e\t0\nCoefficient f\t0\n";
  };

  for( const bool is_table : { true, false } )
  {
    const auto contents = [&]( const string &distance, const string &radius ) -> string {
      return is_table ? table( distance, radius ) : gammaquant( distance, radius );
    };
    const shared_ptr<const DetectorPeakResponse> expected = parse_text( "good.tsv", contents( "25.4", "3.81" ) )->drfs.at( 0 );
    BOOST_CHECK_CLOSE( expected->detectorDiameter(), 7.62*PhysicalUnits::cm, 1.0E-3 );

    const vector<pair<string,string>> lengths = {  //distance and radius
      { "25.4", "1.5 in" }, { "25.4", "1.5\"" }, { "25.4", "38.1 mm" }, { "10 in", "3.81" }, { "0.254 m", "3.81" },
      { "25.4 cm", "3.81 cm" }  //these are fine
    };
    for( const pair<string,string> &length : lengths )
    {
      BOOST_TEST_CONTEXT( (is_table ? "Table" : "GammaQuant") << ", distance '" << length.first << "', radius '" << length.second << "'" )
      {
        shared_ptr<const DrfImport::ParsedFile> parsed;
        try
        {
          parsed = parse_text( "units.tsv", contents( length.first, length.second ) );
        }catch( std::exception & )
        {
          BOOST_CHECK( length.first != "25.4 cm" );
        }

        if( !parsed )
          continue;

        const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
        BOOST_CHECK_CLOSE( drf->detectorDiameter(), expected->detectorDiameter(), 1.0E-2 );
        BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.7f ), expected->farFieldIntrinsicEfficiency( 661.7f ), 1.0E-2 );
      }//BOOST_TEST_CONTEXT
    }//for( const pair<string,string> &length : lengths )

    // A GammaQuant radius of "nan" or zero was accepted, and gave efficiencies that are not a number, or infinite
    for( const char * const radius : { "nan", "0" } )
      BOOST_CHECK_THROW( parse_text( "bad.tsv", contents( "25.4", radius ) ), std::exception );

    // The same for the other numbers: the coefficients, and the setback
    for( const string coef : { "-9.20 +- 0.1", "-0.0.96", "-9,20" } )
    {
      string bad = contents( "25.4", "3.81" );
      SpecUtils::ireplace_all( bad, "-9.20", coef.c_str() );
      BOOST_CHECK_THROW( parse_text( "bad.tsv", bad ), std::exception );
    }

    const string good = contents( "25.4", "3.81" );
    const auto with_setback = [&]( const string &setback, const string &upper_energy ) -> string {
      string answer = good;
      if( is_table )
        answer.insert( answer.size() - 1, "\t\t\t\t\t" + setback + "\t\t50 keV\t" + upper_energy );
      SpecUtils::ireplace_all( answer, "Detector Setback (cm)\t0", ("Detector Setback (cm)\t" + setback).c_str() );
      SpecUtils::ireplace_all( answer, "Cutoff (keV)\t3000", ("Cutoff (keV)\t" + upper_energy).c_str() );
      return answer;
    };//with_setback
    BOOST_CHECK_THROW( parse_text( "bad.tsv", with_setback( "1 in", "3000" ) ), std::exception );
    shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "setback.tsv", with_setback( "2.54 cm", "3000" ) );
    BOOST_CHECK_CLOSE( parsed->drfs.at(0)->detectorSetback(), 2.54*PhysicalUnits::cm, 1.0E-3 );
    BOOST_CHECK_CLOSE( parsed->drfs.at(0)->lowerEnergy(), 50.0, 1.0E-3 );
    BOOST_CHECK_CLOSE( parsed->drfs.at(0)->upperEnergy(), 3000.0, 1.0E-3 );
    const size_t num_notes = parse_text( "good.tsv", good )->notes.size();
    BOOST_CHECK_EQUAL( parsed->notes.size(), num_notes );
    BOOST_CHECK_EQUAL( parse_text( "setback.tsv", with_setback( "N/A", "3000" ) )->drfs.at(0)->detectorSetback(), 0.0 );

    // Without its energy range, a detector can still be used, but the user is told
    parsed = parse_text( "energy.tsv", with_setback( "0", "3 MeV" ) );
    BOOST_CHECK_EQUAL( parsed->drfs.at(0)->upperEnergy(), 0.0 );
    BOOST_REQUIRE_EQUAL( parsed->notes.size(), num_notes + 1 );
    BOOST_CHECK_MESSAGE( SpecUtils::contains( parsed->notes.back(), "3 MeV" ), parsed->notes.back() );
  }//for( const bool is_table : { true, false } )
}//BOOST_AUTO_TEST_CASE( UnitsInDetectorTables )


/** An inch sign in a cell must not change how the other cells of its line are read, and a spreadsheet program doubles it. */
BOOST_AUTO_TEST_CASE( InchSignsInDetectorTables )
{
  set_dirs();

  const auto table = []( const string &name, const string &crystal, const string &radius, const string &last = "3\" crystal" ) -> string {
    return "#Name,Relative Eff\n" + name + ",," + crystal + ",-9.20,-0.66,-0.096,0,0,0,0,0,0,0,0,25.4," + radius + ",0," + last + "\n";
  };

  struct Row{ string line, name, description; };
  const vector<Row> rows = {
    { table( "\"Smith, J\"", "NaI", "3.81" ), "Smith, J", "NaI" },
    { table( " \"Smith, J\"", "\"3\"\" x 3\"\", NaI\"", "3.81" ), "Smith, J", "3\" x 3\", NaI" },
    { table( "\"3\"\" crystal\"", "NaI", "3.81" ), "3\" crystal", "NaI" },
    { table( "\"3\"\" crystal\"", "\"NaI, 3x3\"", "\"3.81\"", "" ), "3\" crystal", "NaI, 3x3" }  //all quotes are paired
  };
  for( const Row &row : rows )
  {
    BOOST_TEST_CONTEXT( row.line )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = parse_text( "inch.csv", row.line ) );
      if( !parsed )
        continue;
      const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
      BOOST_CHECK_EQUAL( drf->name(), row.name );
      BOOST_CHECK_MESSAGE( SpecUtils::istarts_with( drf->description(), row.description ), drf->description() );
      BOOST_CHECK_CLOSE( drf->detectorDiameter(), 7.62*PhysicalUnits::cm, 1.0E-3 );
    }
  }//for( const Row &row : rows )

  // A radius in inches, also as a spreadsheet program writes it
  for( const string radius : { "1.5\"", "\"1.5\"\"\"" } )
  {
    for( const string last : { "3\" crystal", "" } )
      BOOST_CHECK_THROW( parse_text( "inch.csv", table( "Det", "NaI", radius, last ) ), std::exception );
  }

  const string gammaquant = "Detector ID,Det,\nCalibration Geometry,Point,\nComments,\"Point, 25 cm\",3\" crystal\n"
           "Far-Field Point Source Eff Cal?,Yes,\n,,\n"
           "Detector Radius - a (cm),3.81,\nSource to Detector Face - d (cm),25.4,\nSource Radius - r (cm),0,\n"
           "Detector Setback (cm),0,\nDetector Area - (cm2),45.6,\nSource to Crystal Face - d (cm),25,\n"
           "Relative Efficiency (%),40,\n,,\nEFFICIENCY CALIBRATION,,\nLower Energy Cutoff (keV),50,\n"
           "Upper Energy Cutoff (keV),3000,\n,,\ny = exp (a + b(lnx) + c(lnx)2),,\nkeV or MeV,MeV,\n"
           "Coefficient a,-9.20,\nCoefficient b,-0.66,\nCoefficient c,-0.096,\nCoefficient d,0,\nCoefficient e,0,\nCoefficient f,0,\n";
  shared_ptr<const DrfImport::ParsedFile> parsed;
  BOOST_REQUIRE_NO_THROW( parsed = parse_text( "inch.csv", gammaquant ) );
  BOOST_REQUIRE_EQUAL( parsed->drfs.size(), 1u );
  BOOST_CHECK_MESSAGE( SpecUtils::contains( parsed->drfs[0]->description(), "Point, 25 cm" ), parsed->drfs[0]->description() );
}//BOOST_AUTO_TEST_CASE( InchSignsInDetectorTables )


/** A Make Detector Response CSV that was saved again with quotes around all text cells, an option of spreadsheet programs. */
BOOST_AUTO_TEST_CASE( MakeDrfCsvWithQuotedText )
{
  set_dirs();

  auto gadras = make_shared<DetectorPeakResponse>();
  gadras->fromGadrasDirectory( SpecUtils::append_path( g_test_file_dir, "gadras_detectors/Detective_X_xml" ) );
  BOOST_REQUIRE( gadras->geometry() );
  string geometry_xml = gadras->geometry()->to_xml_string();
  SpecUtils::ireplace_all( geometry_xml, "\r", "" );
  SpecUtils::ireplace_all( geometry_xml, "\n", "" );

  const string csv =
    "# Detector Response Function generated by InterSpec 20260930T120000\r\n"
    "\r\n"
    "# Name,Det\r\n"
    "# Intrinsic Efficiency Coefficients for equation of form Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in keV\r\n"
    "# Name,Relative Eff @ 1332 keV,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType\r\n"
    "Det Intrinsic,50%,,-20,5,-0.5,,,,,,,,,0.0,3.81,0.5,FarField\r\n"
    "# 1 sigma Uncertainties,1%,,0.1,0.02,0.003\r\n"
    "# Coefficient covariance matrix (row-major; c0..c2)\r\n"
    "# Cov row 0,0.01,-0.0015,0.0001\r\n"
    "# Cov row 1,-0.0015,0.0004,-0.00003\r\n"
    "# Cov row 2,0.0001,-0.00003,0.000009\r\n"
    "\r\n"
    "# Full width half maximum (FWHM) follows equation: FWHM = sqrt( A0 + A1*energy + A2/energy )\r\n"
    "# Energy in keV\r\n"
    "# ,A0,A1,A2\r\n"
    "Values,1.5,0.002,3\r\n"
    "Uncertainties,0.1,0.0001,0.5\r\n"
    "\r\n"
    "Detector diameter = 7.62 cm.\r\n"
    "Detector setback = 2.5 cm.\r\n"
    "# Detector geometry (CeeLo XML): " + geometry_xml + "\r\n"
    "Valid energy range: 50 keV to 3000 keV.\r\n";

  const auto quote_text = [&csv]( const string &delim, const bool pad ) -> string {
    vector<string> lines;
    SpecUtils::split_no_delim_compress( lines, csv, "\n" );
    string answer;
    for( string line : lines )
    {
      SpecUtils::trim( line );
      vector<string> cells;
      SpecUtils::split_no_delim_compress( cells, line, "," );
      cells.resize( std::max( cells.size(), (pad ? size_t(24) : size_t(0)) ) );
      for( size_t i = 0; i < cells.size(); ++i )
      {
        const bool is_number = !cells[i].empty() && (cells[i].find_first_not_of( "0123456789.+-" ) == string::npos);
        if( !cells[i].empty() && !is_number )
        {
          SpecUtils::ireplace_all( cells[i], "\"", "\"\"" );
          cells[i] = "\"" + cells[i] + "\"";
        }
        answer += (i ? delim : string()) + cells[i];
      }
      answer += "\r\n";
    }//for( string line : lines )
    return answer;
  };//quote_text

  for( const string &contents : { csv, quote_text( ",", false ), quote_text( ",", true ), quote_text( "\t", true ) } )
  {
    BOOST_TEST_CONTEXT( contents.substr( 0, 400 ) )
    {
      const shared_ptr<const DrfImport::ParsedFile> parsed = parse_text( "quoted.csv", contents );
      BOOST_CHECK( parsed->notes.empty() );
      const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
      BOOST_CHECK_EQUAL( drf->name(), "Det" );
      const double x = std::log( 661.0 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 661.0f ), std::exp( -20.0 + 5.0*x - 0.5*x*x ), 1.0E-3 );
      BOOST_CHECK_EQUAL( drf->efficiencyCurve()->expOfLogPowerSeriesUncerts().size(), 3u );

      BOOST_CHECK( drf->efficiencyUncert() && (drf->efficiencyUncert()->coefficientCovariance().size() == 9) );
      BOOST_CHECK( drf->resolutionFcnType() == DetectorPeakResponse::ResolutionFnctForm::kSqrtEnergyPlusInverse );
      BOOST_CHECK_EQUAL( drf->resolutionFcnCoefficients().size(), 3u );
      BOOST_CHECK_EQUAL( drf->resolutionFcnUncertainties().size(), 3u );
      BOOST_CHECK_CLOSE( drf->detectorSetback(), 2.5*PhysicalUnits::cm, 1.0E-3 );
      BOOST_CHECK( drf->geometry() );
      BOOST_CHECK_CLOSE( drf->lowerEnergy(), 50.0, 1.0E-6 );
      BOOST_CHECK_CLOSE( drf->upperEnergy(), 3000.0, 1.0E-6 );
    }//BOOST_TEST_CONTEXT
  }//for( loop over ways to save the file )

  // Without the values of the FWHM, what comes after them is still read
  string no_values = csv;
  SpecUtils::ireplace_all( no_values, "Values,1.5,0.002,3\r\nUncertainties,0.1,0.0001,0.5\r\n", "" );
  const shared_ptr<const DetectorPeakResponse> no_fwhm = parse_text( "no_values.csv", no_values )->drfs.at( 0 );
  BOOST_CHECK( !no_fwhm->hasResolutionInfo() );
  BOOST_CHECK_CLOSE( no_fwhm->detectorSetback(), 2.5*PhysicalUnits::cm, 1.0E-3 );
  BOOST_CHECK_CLOSE( no_fwhm->upperEnergy(), 3000.0, 1.0E-6 );

  // If the coefficients can not be read, the user is told, and not only that the file is not such a file
  for( const pair<const char *,const char *> &change : { make_pair( ",,-20,5,", ",,-20,abc," ), make_pair( "0.0,3.81,", "0.0,1.5 in," ) } )
  {
    string bad = csv;
    SpecUtils::ireplace_all( bad, change.first, change.second );
    BOOST_CHECK_EXCEPTION( parse_text( "bad.csv", bad ), std::exception, [&change]( const std::exception &e ){
      return SpecUtils::contains( e.what(), change.second );
    } );
  }
}//BOOST_AUTO_TEST_CASE( MakeDrfCsvWithQuotedText )


/** The user is told what is wrong with a GammaQuant file that can not be read. */
BOOST_AUTO_TEST_CASE( GammaQuantSaysWhatIsWrong )
{
  set_dirs();

  const string good =
    "Detector ID,Det 0,Det 1\r\nCalibration Geometry,Point,Point\r\nComments,A,B\r\nFar-Field Point Source Eff Cal?,Yes,Yes\r\n"
    ",,\r\nDetector Radius - a (cm),3.2,3.2\r\nSource to Detector Face - d (cm),25,25\r\nSource Radius - r (cm),0,0\r\n"
    "Detector Setback (cm),0.5,0.5\r\nDetector Area - (cm2),32.2,32.2\r\nSource to Crystal Face - d (cm),25.5,25.5\r\n"
    "Relative Efficiency (%),40,40\r\n,,\r\nEFFICIENCY CALIBRATION AND CURVE FIT INFORMATION,,\r\nLower Energy Cutoff (keV),50,50\r\n"
    "Upper Energy Cutoff (keV),3000,3000\r\n,,\r\ny = exp (a + b(lnx) + c(lnx)2),,\r\nkeV or MeV,MeV,MeV\r\nCoefficient a,-8.5,-8.5\r\n"
    "Coefficient b,-0.7,-0.7\r\nCoefficient c,-0.1,-0.1\r\nCoefficient d,0.01,0.01\r\nCoefficient e,0,0\r\nCoefficient f,0,0\r\n";
  BOOST_CHECK_EQUAL( parse_text( "gq.csv", good )->drfs.size(), 2u );

  const auto error_of = [&good]( const string &from, const string &to ) -> string {
    string contents = good;
    SpecUtils::ireplace_all( contents, from.c_str(), to.c_str() );
    BOOST_CHECK( contents != good );
    try
    {
      parse_text( "gq.csv", contents );
    }catch( std::exception &e )
    {
      return e.what();
    }
    return "";
  };//error_of

  // A row with a cell less than the others
  string error = error_of( "Coefficient b,-0.7,-0.7", "Coefficient b,-0.7" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "number of columns" ), error );

  // No detector is left
  error = error_of( "Detector Radius - a (cm),3.2,3.2", "Detector Radius - a (cm),abc,abc" );
  BOOST_CHECK_MESSAGE( SpecUtils::icontains( error, "radius" ), error );
}//BOOST_AUTO_TEST_CASE( GammaQuantSaysWhatIsWrong )


/** Rows of energy/efficiency CSVs that are lined up with repeated tabs, and do not all have a number for each title, or have
 more: the columns that are empty in all rows are only there because of the tabs. */
BOOST_AUTO_TEST_CASE( EfficiencyCsvAlignedRows )
{
  set_dirs();

  // All of these are 40% at 60 keV, 30% at 344 keV, 15% at 662 keV, and 8% at 1332 keV
  const vector<pair<const char *,string>> files = {
    { "each row has a number more than there are titles",
      "Energy (keV)\tEfficiency\n60\t\t0.40\t\t0.01\n344\t\t0.30\t\t0.01\n662\t\t0.15\t\t0.01\n1332\t\t0.08\t\t0.01\n" },
    { "... in percent",
      "Energy (keV)\tEfficiency (%)\n60\t\t40\t\t1\n344\t\t30\t\t1\n662\t\t15\t\t1\n1332\t\t8\t\t1\n" },
    { "one row has a number more than there are titles",
      "Energy (keV)\tEfficiency\n60\t\t0.40\n344\t\t0.30\t\t0.02\n662\t\t0.15\n1332\t\t0.08\n" },
    { "one row has no uncertainty",
      "Energy (keV)\tEfficiency\tUnc\n60\t\t0.40\t\t0.01\n344\t\t0.30\n662\t\t0.15\t\t0.01\n1332\t\t0.08\t\t0.01\n" },
    { "no row has an uncertainty",
      "Energy (keV)\tEfficiency\tUnc\n60\t\t0.40\n344\t\t0.30\n662\t\t0.15\n1332\t\t0.08\n" },
    { "a remark after one of the efficiencies",
      "Energy (keV)\tEfficiency\n60\t\t0.40\n344\t\t0.30\tEu152\n662\t\t0.15\n1332\t\t0.08\n" },
    { "a text column in front",
      "Source\tEnergy (keV)\tEfficiency\nAm241\t\t60\t\t0.40\nEu152\t\t344\t\t0.30\nCs137\t\t662\t\t0.15\nCo60\t\t1332\t\t0.08\n" },
  };

  for( const pair<const char *,string> &file : files )
  {
    BOOST_TEST_CONTEXT( file.first )
    {
      shared_ptr<const DrfImport::ParsedFile> parsed;
      BOOST_CHECK_NO_THROW( parsed = parse_text( "eff.csv", file.second ) );
      if( !parsed )
        continue;

      const shared_ptr<const DetectorPeakResponse> drf = parsed->drfs.at( 0 );
      BOOST_CHECK_EQUAL( drf->getEnergyEfficiencyPair().size(), 4u );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 60.0f ), 0.40f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 344.0f ), 0.30f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );
      BOOST_CHECK_CLOSE( drf->farFieldIntrinsicEfficiency( 1332.0f ), 0.08f, 1.0E-3 );
    }//BOOST_TEST_CONTEXT
  }//for( const pair<const char *,string> &file : files )

  // An empty cell in a column with a title still counts, so another column must not be used as the efficiency
  const shared_ptr<const DrfImport::ParsedFile> empty_cell = parse_text( "eff.csv",
          "Energy (keV)\tFWHM\tEfficiency\tUnc\n60\t\t0.40\t0.01\n344\t\t0.30\t0.01\n662\t\t0.15\t0.01\n1332\t\t0.08\t0.01\n" );
  BOOST_CHECK_CLOSE( empty_cell->drfs.at(0)->farFieldIntrinsicEfficiency( 662.0f ), 0.15f, 1.0E-3 );

  // ... also not if there is no efficiency in any row
  BOOST_CHECK_THROW( parse_text( "eff.csv", "Energy (keV)\tFWHM\tEfficiency\tUnc\n60\t1.0\t\t0.01\n344\t1.2\t\t0.01\n662\t1.5\t\t0.01\n" ),
                     std::exception );
  BOOST_CHECK_THROW( parse_text( "eff.csv", "Energy (keV),Efficiency,Unc\n60,,0.01\n344,,0.01\n662,,0.01\n" ), std::exception );
}//BOOST_AUTO_TEST_CASE( EfficiencyCsvAlignedRows )


namespace
{
/** A headless InterSpec session, for the tests of widgets. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  SessionFixture()
  {
    set_dirs();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    BOOST_REQUIRE( m_app->viewer() );
  }

  ~SessionFixture()
  {
    // `m_app` is owned by the environment
    m_lock.reset();
    m_env.reset();
    m_app = nullptr;
  }
};//class SessionFixture


/** The widget of the "Import" tab, with what the user would do, and see. */
class TestImportWidget : public DrfImportWidget
{
public:
  TestImportWidget() : DrfImportWidget( DrfImportWidget::Host::ImportTab ) {}

  /** Drops files, given as {name, contents}. */
  void drop( const vector<pair<string,string>> &files )
  {
    const shared_ptr<DrfDropBatch> batch = make_shared<DrfDropBatch>();
    for( const pair<string,string> &f : files )
    {
      const string path = SpecUtils::temp_file_name( "test_DrfImport", SpecUtils::temp_dir() );
      ofstream( path.c_str(), ios::out | ios::binary ) << f.second;
      batch->files.emplace_back( f.first, path );
    }
    handleBatch( batch );
  }//drop(...)

  void enter( Wt::WLineEdit * const edit, const string &txt )
  {
    edit->setText( Wt::WString::fromUTF8( txt ) );
    updateCandidate();
  }

  /** Enters text, and leaves the field; returns what it then shows. */
  string enterAndLeave( Wt::WLineEdit * const edit, const string &txt )
  {
    edit->setText( Wt::WString::fromUTF8( txt ) );
    edit->textInput().emit();
    edit->changed().emit();
    return edit->text().toUTF8();
  }

  vector<Wt::WLineEdit *> distanceEdits(){ return { m_diameterEdit, m_setbackEdit, m_distanceEdit }; }

  void enterDiameter( const string &txt ){ enter( m_diameterEdit, txt ); }
  void enterSetback( const string &txt ){ enter( m_setbackEdit, txt ); }

  void setFarField()
  {
    const auto pos = std::find( begin(m_interpretations), end(m_interpretations), Interpretation::FarFieldIntrinsic );
    BOOST_REQUIRE( pos != end(m_interpretations) );
    m_interpCombo->setCurrentIndex( static_cast<int>( pos - begin(m_interpretations) ) );
    updateCandidate();
  }

  bool isError() const { return m_status->hasStyleClass( "DrfImportError" ); }
  string status() const { return m_status->text().toUTF8(); }

  string fileList() const
  {
    string answer;
    for( const Wt::WWidget * const w : m_fileList->children() )
    {
      const Wt::WText * const txt = dynamic_cast<const Wt::WText *>( w );
      answer += (txt ? txt->text().toUTF8() : string()) + "\n";
    }
    return answer;
  }//fileList()
};//class TestImportWidget
}//namespace


// The setback typed into the import form is used, or the user is told it can not be
BOOST_AUTO_TEST_CASE( ImportFormSetback )
{
  SessionFixture session;
  TestImportWidget * const widget = session.m_app->root()->addNew<TestImportWidget>();

  widget->drop( { { "eff.csv", "Energy (keV), Efficiency (%)\n50, 10\n100, 20\n500, 10\n1000, 5\n2000, 2\n" } } );
  BOOST_REQUIRE( widget->hasFile() );
  widget->setFarField();
  BOOST_CHECK( !widget->candidate() );  //needs a diameter

  // The fields say "cm", so that is what a plain number is
  widget->enterDiameter( "5" );
  BOOST_REQUIRE( widget->candidate() );
  BOOST_CHECK_CLOSE( widget->candidate()->detectorDiameter(), 5.0*PhysicalUnits::cm, 1.0E-4 );
  BOOST_CHECK_EQUAL( widget->candidate()->detectorSetback(), 0.0 );

  const vector<pair<string,double>> setbacks{ { "0.5", 0.5 }, { "0.5 cm", 0.5 }, { "3 mm", 0.3 }, { "0", 0.0 }, { "", 0.0 } };
  for( const pair<string,double> &setback : setbacks )
  {
    widget->enterSetback( setback.first );
    BOOST_REQUIRE_MESSAGE( widget->candidate(), "No detector with a setback of '" << setback.first << "'" );
    BOOST_CHECK_SMALL( widget->candidate()->detectorSetback() - setback.second*PhysicalUnits::cm, 1.0E-5 );
    BOOST_CHECK( !widget->isError() );
  }

  for( const char * const bad : { "0.5 foo", "0,5", "-1 cm", "abc" } )
  {
    widget->enterSetback( bad );
    BOOST_CHECK_MESSAGE( !widget->candidate(), "A detector was made with a setback of '" << bad << "'" );
    BOOST_CHECK( widget->isError() );
  }

  widget->enterSetback( "0.5" );
  BOOST_CHECK( widget->candidate() );
  BOOST_CHECK( !widget->isError() );
}//BOOST_AUTO_TEST_CASE( ImportFormSetback )


// A plain number is taken as cm in the import form, which the field then has to show
BOOST_AUTO_TEST_CASE( ImportFormShowsUnit )
{
  SessionFixture session;
  TestImportWidget * const widget = session.m_app->root()->addNew<TestImportWidget>();
  widget->drop( { { "eff.csv", "Energy (keV), Efficiency (%)\n50, 10\n100, 20\n500, 10\n1000, 5\n2000, 2\n" } } );
  BOOST_REQUIRE( widget->hasFile() );
  widget->setFarField();

  for( Wt::WLineEdit * const edit : widget->distanceEdits() )
  {
    edit->setText( "7" );
    BOOST_CHECK( edit->validate() == Wt::ValidationState::Valid );
    BOOST_CHECK_EQUAL( widget->enterAndLeave( edit, "7" ), "7 cm" );
    BOOST_CHECK_EQUAL( widget->enterAndLeave( edit, "3 in" ), "3 in" );
    BOOST_CHECK_EQUAL( widget->enterAndLeave( edit, "0,5" ), "0,5" );
    BOOST_CHECK_EQUAL( widget->enterAndLeave( edit, "" ), "" );
  }

  widget->enterAndLeave( widget->distanceEdits()[0], "7" );
  BOOST_REQUIRE( widget->candidate() );
  BOOST_CHECK_CLOSE( widget->candidate()->detectorDiameter(), 7.0*PhysicalUnits::cm, 1.0E-4 );
}//BOOST_AUTO_TEST_CASE( ImportFormShowsUnit )


// A DETECTOR.txt dropped on the app is recognized, also if it starts with many comments
BOOST_AUTO_TEST_CASE( DropCommentedDetectorTxt )
{
  SessionFixture session;

  const string banner( "# " + string( 2000, '-' ) + "\r\n" );
  const vector<pair<string,bool>> files{ { sm_detector_txt, true }, { banner + sm_detector_txt, true },
                                         { "\r\n  " + banner + sm_detector_txt, true },
                                         { "\xEF\xBB\xBF" + banner + sm_detector_txt, true },
                                         { banner + "nothing of use", false },
                                         { "\r\n" + banner + "nothing of use", false } };
  for( const pair<string,bool> &file : files )
  {
    const string path = SpecUtils::temp_file_name( "test_DrfImport", SpecUtils::temp_dir() );
    ofstream( path.c_str(), ios::out | ios::binary ) << file.first;
    BOOST_CHECK_EQUAL( session.m_app->viewer()->fileManager()->handleNonSpectrumFile( "DETECTOR.TXT", path,
                                                     SpecUtils::SpectrumType::Foreground ), file.second );
    SpecUtils::remove_file( path );
  }//for( const pair<string,bool> &file : files )
}//BOOST_AUTO_TEST_CASE( DropCommentedDetectorTxt )


// When one of two files dropped together can not be read, the user is told
BOOST_AUTO_TEST_CASE( ImportFormUnreadableFile )
{
  SessionFixture session;
  TestImportWidget * const widget = session.m_app->root()->addNew<TestImportWidget>();

  const string gadras_dir = SpecUtils::append_path( g_data_dir, "GenericGadrasDetectors/HPGe 40%" );
  const string dat = *DrfImport::readFile( SpecUtils::append_path( gadras_dir, "Detector.dat" ) );
  const string csv = *DrfImport::readFile( SpecUtils::append_path( gadras_dir, "Efficiency.csv" ) );

  widget->drop( { { "det/Detector.dat", dat }, { "det/Efficiency.csv", "not <an> efficiency file\n" } } );
  BOOST_CHECK( widget->hasFile() );
  BOOST_CHECK( SpecUtils::icontains( widget->fileList(), "<b>Detector.dat</b>" ) );
  BOOST_CHECK( SpecUtils::icontains( widget->fileList(), "'Efficiency.csv'" ) );

  // Both good: nothing to complain about
  widget->drop( { { "det/Detector.dat", dat }, { "det/Efficiency.csv", csv } } );
  BOOST_CHECK( widget->hasFile() );
  BOOST_CHECK( !widget->isError() );
  BOOST_CHECK( !SpecUtils::icontains( widget->fileList(), "'Efficiency.csv'" ) );

  // Neither good
  widget->drop( { { "a.csv", "nothing" }, { "b.csv", "of use" } } );
  BOOST_CHECK( widget->isError() );
  BOOST_CHECK( SpecUtils::icontains( widget->status(), "'a.csv'" ) );
  BOOST_CHECK( SpecUtils::icontains( widget->status(), "'b.csv'" ) );
}//BOOST_AUTO_TEST_CASE( ImportFormUnreadableFile )
