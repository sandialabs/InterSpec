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

// Need to make sure we have M_PI, etc
#define _USE_MATH_DEFINES

#include "InterSpec_config.h"

#include <set>
#include <deque>
#include <cmath>
#include <cstring>
#include <string>
#include <chrono>
#include <memory>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>

#ifdef _WIN32
#include "winsock2.h"
#include "Windows.h"
#endif

#define BOOST_TEST_MODULE ExportCAM_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/CAMIO.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/ExportSpecFileCAM.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace boost::unit_test;

namespace
{
  string g_test_file_dir;

  /** A nominal HPGe `FWHM = A0 + A1*sqrt(E)` shape calibration, used as the line-clustering
   resolution in the `build_genie_library(...)` tests.
   */
  const pair<float,float> s_test_hpge_fwhm{ 1.0f, 0.035f };

  /** Disables the "drop lines outside the spectrum" filter in the `build_genie_library(...)` tests. */
  const pair<float,float> s_test_energy_range{ 0.0f, 0.0f };


  /** File offset of the first block with the given class ID, from the block directory that runs
   from 0x70 in 0x30-byte entries; 0 if the file has no such block.
   */
  uint32_t find_block_location( const vector<uint8_t> &data, const uint32_t block_id )
  {
    for( size_t i = 0; i < 28; ++i )
    {
      const size_t offset = 0x70 + i*0x30;
      if( (offset + 0x30) > data.size() )
        break;

      uint32_t id = 0, loc = 0;
      memcpy( &id, &data[offset], sizeof(uint32_t) );
      if( id == 0 )
        break;
      if( id != block_id )
        continue;

      memcpy( &loc, &data[offset + 0x0A], sizeof(uint32_t) );
      return loc;
    }

    return 0;
  }//find_block_location(...)


  /** Decodes a CAM (PDP-11 F format) float: an IEEE float times four, with its two words swapped. */
  float read_cam_float( const vector<uint8_t> &data, const size_t offset )
  {
    BOOST_REQUIRE( (offset + 4) <= data.size() );

    uint8_t swapped[4] = { data[offset+2], data[offset+3], data[offset], data[offset+1] };
    float value = 0.0f;
    memcpy( &value, swapped, sizeof(float) );
    return value / 4.0f;
  }//read_cam_float(...)


  uint32_t read_cam_uint32( const vector<uint8_t> &data, const size_t offset )
  {
    BOOST_REQUIRE( (offset + 4) <= data.size() );

    uint32_t value = 0;
    memcpy( &value, &data[offset], sizeof(uint32_t) );
    return value;
  }//read_cam_uint32(...)


  /** `SpecUtils::load_file_data(...)` null-terminates what it reads, which would make a copy of a
   CNF file one byte longer than the original; this returns just the file's bytes.
   */
  vector<uint8_t> load_binary_file( const string &path )
  {
    vector<char> chars;
    SpecUtils::load_file_data( path.c_str(), chars );
    if( !chars.empty() && (chars.back() == '\0') )
      chars.pop_back();

    return vector<uint8_t>( begin(chars), end(chars) );
  }//load_binary_file(...)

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
        if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
        {
          datadir = d;
          break;
        }
      }
    }

    if( g_test_file_dir.empty() )
    {
      const vector<string> candidate_test_dirs{
        "test_data", "../test_data", "target/testing/test_data",
        "../target/testing/test_data", "../../target/testing/test_data",
        "../../../target/testing/test_data"
      };
      for( const auto &d : candidate_test_dirs )
      {
        if( SpecUtils::is_directory(d) )
        {
          g_test_file_dir = d;
          break;
        }
      }
    }

    if( datadir.empty() )
      throw runtime_error( "Could not find data directory" );
    if( g_test_file_dir.empty() )
      throw runtime_error( "Could not find test file directory" );

    DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path(datadir, "sandia.decay.xml") );
    InterSpec::setStaticDataDirectory( datadir );
  }//void set_data_dir()


  /** Finds a gamma transition anywhere in `nuc`'s decay chain (not just its direct decays -
   e.g., Cs137's well-known 661.7 keV gamma actually comes from its daughter Ba137m) with
   energy near `energy_kev`.
   */
  pair<const SandiaDecay::Transition *, int> find_gamma_transition( const SandiaDecay::Nuclide *nuc,
                                                                    const float energy_kev,
                                                                    const float tol_kev = 1.0f )
  {
    vector<const SandiaDecay::Nuclide *> to_visit{ nuc };
    set<const SandiaDecay::Nuclide *> visited;

    while( !to_visit.empty() )
    {
      const SandiaDecay::Nuclide * const cur = to_visit.back();
      to_visit.pop_back();
      if( !cur || !visited.insert(cur).second )
        continue;

      for( const SandiaDecay::Transition *trans : cur->decaysToChildren )
      {
        if( !trans )
          continue;

        for( size_t i = 0; i < trans->products.size(); ++i )
        {
          const SandiaDecay::RadParticle &p = trans->products[i];
          if( (p.type == SandiaDecay::ProductType::GammaParticle)
             && (std::fabs(p.energy - energy_kev) < tol_kev) )
          {
            return { trans, static_cast<int>(i) };
          }
        }

        if( trans->child )
          to_visit.push_back( trans->child );
      }//for( loop over cur's decay transitions )
    }//while( !to_visit.empty() )

    return { nullptr, -1 };
  }//find_gamma_transition(...)


  /** Builds a simple Gaussian peak at `energy_kev`, optionally assigned to a nuclide gamma. */
  shared_ptr<const PeakDef> make_peak( const float energy_kev, const SandiaDecay::Nuclide *nuc = nullptr )
  {
    auto cont = make_shared<PeakContinuum>();
    cont->setType( PeakContinuum::OffsetType::Linear );
    cont->setRange( energy_kev - 15.0, energy_kev + 15.0 );

    auto peak = make_shared<PeakDef>( energy_kev, 1.5, 1000.0 );
    peak->setContinuum( cont );

    if( nuc )
    {
      const pair<const SandiaDecay::Transition *, int> trans = find_gamma_transition( nuc, energy_kev, 2.0f );
      BOOST_REQUIRE_MESSAGE( trans.first, "Could not find a gamma transition for "
                             << nuc->symbol << " near " << energy_kev << " keV" );
      peak->setNuclearTransition( nuc, trans.first, trans.second, PeakDef::SourceGammaType::NormalGamma );
    }

    return peak;
  }//make_peak(...)
}//namespace


BOOST_AUTO_TEST_CASE( readExampleMultiNuclideLibrary )
{
  set_data_dir();

  const string path = SpecUtils::append_path( g_test_file_dir, "CamLibrary/ExampleMultiNuclide.nlb" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(path), "Missing test file: " << path );

  ifstream infile( path.c_str(), ios::in | ios::binary );
  BOOST_REQUIRE( infile.is_open() );
  vector<unsigned char> filedata( (istreambuf_iterator<char>(infile)), istreambuf_iterator<char>() );
  BOOST_REQUIRE( !filedata.empty() );

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile(filedata) );

  const vector<CAMInputOutput::Line> &lines = reader.GetLines();
  const vector<CAMInputOutput::Nuclide> &nuclides = reader.GetNuclides();

  BOOST_REQUIRE_MESSAGE( !nuclides.empty(), "Should have read at least one nuclide" );
  BOOST_CHECK_MESSAGE( !lines.empty(), "Should have read at least one line" );

  const set<string> expected_substrs = {
    "47", "52", "57", "76", "89", "111", "127", "196", "198", "237", "239"
  };
  set<string> found_substrs;
  for( const CAMInputOutput::Nuclide &nuc : nuclides )
  {
    for( const string &s : expected_substrs )
    {
      if( nuc.Name.find(s) != string::npos )
        found_substrs.insert( s );
    }
  }

  BOOST_CHECK_MESSAGE( nuclides.size() >= 11, "Expected at least 11 nuclides, got " << nuclides.size() );
  BOOST_CHECK_MESSAGE( found_substrs.size() == expected_substrs.size(),
                       "Only matched " << found_substrs.size() << " of " << expected_substrs.size()
                       << " expected nuclide mass-number substrings" );
}//BOOST_AUTO_TEST_CASE( readExampleMultiNuclideLibrary )


BOOST_AUTO_TEST_CASE( buildLibraryPeakLinesOnly )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 1173.2f, co60 ) );
  peaks.push_back( make_peak( 1332.5f, co60 ) );

  vector<string> warnings;
  const vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                1.0, true, false, s_test_hpge_fwhm, s_test_energy_range, {}, &warnings );

  BOOST_REQUIRE_EQUAL( sources.size(), 1u );
  const ExportSpecFileCAM::GenieLibrarySource &src = sources[0];
  BOOST_CHECK_EQUAL( src.name, "Co60" );
  BOOST_CHECK( src.nuclide == co60 );
  //  Against a literal, not against the same expression the implementation uses.
  BOOST_CHECK_CLOSE( src.half_life_seconds, 1.6634e8f, 0.5 );
  BOOST_REQUIRE_EQUAL( src.lines.size(), 2u );

  bool have_key_line = false;
  for( const ExportSpecFileCAM::GenieLibraryLine &line : src.lines )
  {
    BOOST_CHECK( line.yield > 0.0f );
    //  Note: not bounded by 1 in general - annihilation lines get a contribution per positron,
    //  so e.g. Na22's 511 keV yield is about 1.8.
    BOOST_CHECK( line.yield < 3.0f );
    BOOST_CHECK( !line.is_xray );
    have_key_line = have_key_line || line.is_key_line;
  }
  BOOST_CHECK_MESSAGE( have_key_line, "Exactly one line should have been marked the key line" );

  // Only the 1332 keV line should be marked key (higher score: higher energy, similar yield)
  for( const ExportSpecFileCAM::GenieLibraryLine &line : src.lines )
  {
    if( line.is_key_line )
      BOOST_CHECK_CLOSE( line.energy, 1332.5f, 0.1 );
  }
}//BOOST_AUTO_TEST_CASE( buildLibraryPeakLinesOnly )


BOOST_AUTO_TEST_CASE( buildLibraryAllLinesAboveThreshold )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 1332.5f, co60 ) );

  // Very low threshold - should end up with (at least) the two well known Co60 lines.
  vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::AllLinesAboveThreshold,
                                1.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  BOOST_REQUIRE_EQUAL( sources.size(), 1u );
  BOOST_CHECK_MESSAGE( sources[0].lines.size() >= 2, "Expected at least the 1173/1332 keV lines" );

  // A very high threshold should exclude everything but the most intense line(s).
  sources = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::AllLinesAboveThreshold,
                                99.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  BOOST_REQUIRE_EQUAL( sources.size(), 1u );
  BOOST_CHECK_MESSAGE( sources[0].lines.size() <= 2, "A 99% threshold should leave very few lines" );
}//BOOST_AUTO_TEST_CASE( buildLibraryAllLinesAboveThreshold )


BOOST_AUTO_TEST_CASE( buildLibraryInterferenceLines )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const SandiaDecay::Nuclide * const eu152 = db->nuclide( "Eu152" );
  const SandiaDecay::Nuclide * const th232 = db->nuclide( "Th232" );
  BOOST_REQUIRE( eu152 );
  BOOST_REQUIRE( th232 );

  // Eu152's 964.08 keV line and the Th232 chain's (Ac228) 964.77 keV line are 0.69 keV apart -
  //  inside the 1.5 FWHM (~3.1 keV, for `s_test_hpge_fwhm`) interference window, but far enough
  //  apart that combining is off here so the line counts stay exact.  Th232's next line up,
  //  968.97 keV, is 4.9 keV away and must NOT be pulled in.
  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 964.08f, eu152 ) );
  peaks.push_back( make_peak( 2614.5f, th232 ) );

  const auto source_named = []( const vector<ExportSpecFileCAM::GenieLibrarySource> &sources,
                                const string &name ) -> const ExportSpecFileCAM::GenieLibrarySource * {
    for( const ExportSpecFileCAM::GenieLibrarySource &src : sources )
    {
      if( src.name == name )
        return &src;
    }
    return nullptr;
  };//source_named lambda

  // Without the option, each source carries only the line its own peak was fit to.
  {
    const vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                  peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                  1.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );

    BOOST_REQUIRE_EQUAL( sources.size(), 2u );
    for( const ExportSpecFileCAM::GenieLibrarySource &src : sources )
    {
      BOOST_CHECK_MESSAGE( src.lines.size() == 1u, src.name << ": expected one line, got "
                           << src.lines.size() );
      for( const ExportSpecFileCAM::GenieLibraryLine &line : src.lines )
        BOOST_CHECK( !line.is_interference );
    }
  }

  // With it, Th232 additionally gets the 964.77 keV line that sits under Eu152's peak.
  {
    const vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                  peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                  1.0, false, true, s_test_hpge_fwhm, s_test_energy_range, {} );

    //  Interference never introduces a nuclide the user did not identify.
    BOOST_REQUIRE_EQUAL( sources.size(), 2u );

    const ExportSpecFileCAM::GenieLibrarySource * const th = source_named( sources, "Th232" );
    const ExportSpecFileCAM::GenieLibrarySource * const eu = source_named( sources, "Eu152" );
    BOOST_REQUIRE( th );
    BOOST_REQUIRE( eu );

    // Eu152 has nothing near 2614 keV, so it gains nothing.
    BOOST_CHECK_EQUAL( eu->lines.size(), 1u );

    BOOST_REQUIRE_EQUAL( th->lines.size(), 2u );

    const ExportSpecFileCAM::GenieLibraryLine *interference = nullptr, *peak_line = nullptr;
    for( const ExportSpecFileCAM::GenieLibraryLine &line : th->lines )
    {
      if( line.is_interference )
        interference = &line;
      else
        peak_line = &line;
    }

    BOOST_REQUIRE_MESSAGE( interference, "Th232 should have gained an interference line" );
    BOOST_REQUIRE_MESSAGE( peak_line, "Th232's 2614 keV peak line should still be a normal line" );

    BOOST_CHECK_CLOSE( interference->energy, 964.77f, 0.05 );
    BOOST_CHECK_CLOSE( peak_line->energy, 2614.53f, 0.05 );
    BOOST_CHECK( !interference->is_xray );

    //  A branching ratio, like every other line's yield; Ac228's 964.77 keV line is ~5% of the
    //  chain, and the chain is not quite at equilibrium at Th232's 20 year default age.
    BOOST_CHECK_MESSAGE( (interference->yield > 0.01f) && (interference->yield < 0.10f),
                         "Unexpected interference line yield: " << interference->yield );

    //  A line no peak was fit to must not become the nuclide's key line.
    BOOST_CHECK( !interference->is_key_line );
    BOOST_CHECK( peak_line->is_key_line );
  }

  // The yield threshold gates the added lines: Ac228's 964.77 keV line is ~12% of the chain's most
  //  intense line, so a 50% threshold drops it.
  {
    const vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                  peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                  50.0, false, true, s_test_hpge_fwhm, s_test_energy_range, {} );

    const ExportSpecFileCAM::GenieLibrarySource * const th = source_named( sources, "Th232" );
    BOOST_REQUIRE( th );
    BOOST_CHECK_EQUAL( th->lines.size(), 1u );
  }

  // With a single source there is nothing to interfere with, so the option changes nothing.
  {
    deque<shared_ptr<const PeakDef>> one_nuc_peaks;
    one_nuc_peaks.push_back( make_peak( 964.08f, eu152 ) );

    const vector<ExportSpecFileCAM::GenieLibrarySource> without = ExportSpecFileCAM::build_genie_library(
                                  one_nuc_peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                  1.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );
    const vector<ExportSpecFileCAM::GenieLibrarySource> with = ExportSpecFileCAM::build_genie_library(
                                  one_nuc_peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                  1.0, false, true, s_test_hpge_fwhm, s_test_energy_range, {} );

    BOOST_REQUIRE_EQUAL( without.size(), 1u );
    BOOST_REQUIRE_EQUAL( with.size(), 1u );
    BOOST_CHECK_EQUAL( without[0].lines.size(), with[0].lines.size() );
  }
}//BOOST_AUTO_TEST_CASE( buildLibraryInterferenceLines )


BOOST_AUTO_TEST_CASE( combineUnresolvableLines )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  // Two lines 0.1 keV apart should merge into one when combining is enabled, using synthetic
  //  peaks assigned to the same nuclide (Co60) but hand-set energies close together via the
  //  pure GenieLibraryLine merge logic - exercised indirectly through build_genie_library isn't
  //  practical for exact energy control (real line energies aren't adjustable), so we go through
  //  the AllLinesAboveThreshold path on a nuclide with closely-spaced lines (Np-237 or similar
  //  isn't guaranteed available), and instead verify the general property: combining never
  //  produces *more* lines than not combining.
  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 1332.5f, co60 ) );

  const vector<ExportSpecFileCAM::GenieLibrarySource> combined = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::AllLinesAboveThreshold,
                                0.01, true, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  const vector<ExportSpecFileCAM::GenieLibrarySource> uncombined = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::AllLinesAboveThreshold,
                                0.01, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );

  BOOST_REQUIRE_EQUAL( combined.size(), 1u );
  BOOST_REQUIRE_EQUAL( uncombined.size(), 1u );
  BOOST_CHECK_LE( combined[0].lines.size(), uncombined[0].lines.size() );
}//BOOST_AUTO_TEST_CASE( combineUnresolvableLines )


BOOST_AUTO_TEST_CASE( toLibraryLinesRespectsIncluded )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  BOOST_REQUIRE( co60 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 1173.2f, co60 ) );
  peaks.push_back( make_peak( 1332.5f, co60 ) );

  vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                1.0, true, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  BOOST_REQUIRE_EQUAL( sources.size(), 1u );
  BOOST_REQUIRE_EQUAL( sources[0].lines.size(), 2u );

  // All included by default
  vector<CAMInputOutput::CnfGenieExtras::LibraryLine> ll = ExportSpecFileCAM::to_library_lines( sources );
  BOOST_CHECK_EQUAL( ll.size(), 2u );

  // Un-checking one line excludes just it
  sources[0].lines[0].included = false;
  ll = ExportSpecFileCAM::to_library_lines( sources );
  BOOST_CHECK_EQUAL( ll.size(), 1u );

  // Un-checking the whole source excludes everything, regardless of line-level checks
  sources[0].lines[0].included = true;
  sources[0].included = false;
  ll = ExportSpecFileCAM::to_library_lines( sources );
  BOOST_CHECK_EQUAL( ll.size(), 0u );
}//BOOST_AUTO_TEST_CASE( toLibraryLinesRespectsIncluded )


BOOST_AUTO_TEST_CASE( writeCnfWithLibraryRoundTrips )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  const SandiaDecay::Nuclide * const co60 = db->nuclide( "Co60" );
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  BOOST_REQUIRE( co60 );
  BOOST_REQUIRE( cs137 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 1173.2f, co60 ) );
  peaks.push_back( make_peak( 1332.5f, co60 ) );
  peaks.push_back( make_peak( 661.66f, cs137 ) );

  const vector<ExportSpecFileCAM::GenieLibrarySource> sources = ExportSpecFileCAM::build_genie_library(
                                peaks, ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
                                1.0, true, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  BOOST_REQUIRE_EQUAL( sources.size(), 2u );

  // Build a minimal synthetic spectrum to write, along with the library.
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 512, {0.0f, 3.0f}, {} );

  auto m = make_shared<SpecUtils::Measurement>();
  auto counts = make_shared<vector<float>>( 512, 10.0f );
  m->set_gamma_counts( counts, 300.0f, 300.0f );
  m->set_energy_calibration( cal );
  m->set_sample_number( 1 );

  SpecMeas meas;
  meas.add_measurement( m, false );

  CAMInputOutput::CnfGenieExtras extras;
  extras.library_lines = ExportSpecFileCAM::to_library_lines( sources );
  extras.shape_cal.set( 1.0f, 0.03f );

  ostringstream strm;
  const bool success = meas.write_cnf( strm, {}, {}, &extras );
  BOOST_REQUIRE( success );

  const string filedata_str = strm.str();
  BOOST_REQUIRE( !filedata_str.empty() );
  vector<unsigned char> filedata( filedata_str.begin(), filedata_str.end() );

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile(filedata) );

  // GetNuclides() associates lines to nuclides via NuclideIndex, so GetLines() must be called
  //  first; also, neither accessor clears its internal cache, so each must only be called once.
  const vector<CAMInputOutput::Line> &read_lines = reader.GetLines();
  const vector<CAMInputOutput::Nuclide> &read_nucs = reader.GetNuclides();

  BOOST_REQUIRE_EQUAL( read_nucs.size(), 2u );
  BOOST_REQUIRE_EQUAL( read_lines.size(), 3u );

  // Names are written padded to a fixed width (per the CAM format), so trim before comparing.
  set<string> read_names;
  for( const CAMInputOutput::Nuclide &n : read_nucs )
    read_names.insert( SpecUtils::trim_copy(n.Name) );
  BOOST_CHECK( read_names.count("Co60") );
  BOOST_CHECK( read_names.count("Cs137") );

  vector<float> shape_cal = reader.GetShapeCalibration();
  while( !shape_cal.empty() && (shape_cal.back() == 0.0f) )
    shape_cal.pop_back();
  BOOST_REQUIRE_EQUAL( shape_cal.size(), 2u );
  BOOST_CHECK_CLOSE( shape_cal[0], 1.0f, 1.0 );
  BOOST_CHECK_CLOSE( shape_cal[1], 0.03f, 1.0 );
}//BOOST_AUTO_TEST_CASE( writeCnfWithLibraryRoundTrips )


BOOST_AUTO_TEST_CASE( fitGenieFwhmFromDrf )
{
  set_data_dir();

  auto drf = make_shared<DetectorPeakResponse>( "TestDRF", "Test" );
  const vector<float> coefs{ 1.0f, 0.03f };
  drf->setFwhmCoefficients( coefs, DetectorPeakResponse::ResolutionFnctForm::kConstantPlusSqrtEnergy );
  drf->setEnergyRange( 59.0, 2614.0 );

  const pair<float,float> fit = ExportSpecFileCAM::fit_genie_fwhm_from_drf( *drf );

  // Since the source is already exactly the Genie form, the fit should reproduce it closely.
  BOOST_CHECK_CLOSE( fit.first, coefs[0], 1.0 );
  BOOST_CHECK_CLOSE( fit.second, coefs[1], 1.0 );

  // Round-trip through CAMIO
  CAMInputOutput::CAMIO writer;
  writer.AddShapeCalibration( fit.first, fit.second );
  writer.AddEnergyCalibration( {0.0f, 3.0f} );
  writer.AddSpectrum( vector<uint32_t>( 512, 10 ) );
  vector<unsigned char> &filedata = writer.CreateCAMFile();
  BOOST_REQUIRE( !filedata.empty() );

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile(filedata) );
  vector<float> read_shape = reader.GetShapeCalibration();
  while( !read_shape.empty() && (read_shape.back() == 0.0f) )
    read_shape.pop_back();
  BOOST_REQUIRE_EQUAL( read_shape.size(), 2u );
  BOOST_CHECK_CLOSE( read_shape[0], fit.first, 1.0 );
  BOOST_CHECK_CLOSE( read_shape[1], fit.second, 1.0 );
}//BOOST_AUTO_TEST_CASE( fitGenieFwhmFromDrf )


BOOST_AUTO_TEST_CASE( defaultGenieFwhm )
{
  const pair<float,float> hpge = ExportSpecFileCAM::default_genie_fwhm( true );
  const pair<float,float> nai = ExportSpecFileCAM::default_genie_fwhm( false );

  // HPGe has to match what `CAMIO::AddDetectorType(...)` writes for a Ge detector, so an export
  //  with the FWHM option off and one left at the HPGe default agree.
  BOOST_CHECK_CLOSE( hpge.first, 1.0f, 0.1 );
  BOOST_CHECK_CLOSE( hpge.second, 0.035f, 0.1 );

  // NaI is a fit of the Genie equation form to InterSpec's nominal "NaI 3x3" resolution, so check
  //  the physics rather than the exact coefficients: ~6-8% FWHM at 661.7 keV, monotonically
  //  increasing, and never negative over the range NaI spectra are used over.
  const auto genie_fwhm = []( const pair<float,float> &c, const float energy ) -> float {
    return c.first + c.second*std::sqrt(energy);
  };

  const float nai_at_662 = genie_fwhm( nai, 661.657f );
  BOOST_CHECK_MESSAGE( (nai_at_662 > 0.05f*661.657f) && (nai_at_662 < 0.09f*661.657f),
      "Default NaI FWHM at 661.7 keV was " << nai_at_662 << " keV ("
      << 100.0f*nai_at_662/661.657f << "%), expected roughly 5-9%" );

  float prev = -1.0f;
  for( float energy = 60.0f; energy <= 2614.0f; energy += 50.0f )
  {
    const float fwhm = genie_fwhm( nai, energy );
    BOOST_CHECK_MESSAGE( fwhm > 0.0f, "Default NaI FWHM went non-positive (" << fwhm
                        << " keV) at " << energy << " keV" );
    BOOST_CHECK_MESSAGE( fwhm > prev, "Default NaI FWHM was not monotonic at " << energy << " keV" );
    prev = fwhm;
  }

  // ...and it should be far wider than the HPGe default, or the two got swapped.
  BOOST_CHECK( nai_at_662 > 10.0f*genie_fwhm(hpge, 661.657f) );
}//BOOST_AUTO_TEST_CASE( defaultGenieFwhm )


BOOST_AUTO_TEST_CASE( efficiencyPairsConvertAndRoundTrip )
{
  set_data_dir();

  auto drf = make_shared<DetectorPeakResponse>( "PairsDRF", "Pairs test" );
  vector<DetectorPeakResponse::EnergyEffPoint> eff_pairs;
  const vector<pair<float,float>> points = { {59.0f, 0.1f}, {200.0f, 0.3f}, {661.0f, 0.5f}, {1332.0f, 0.2f} };
  for( const auto &pt : points )
    eff_pairs.push_back( {pt.first, pt.second, {}} );
  drf->setEfficiencyPoints( eff_pairs, 5.0f, 0.0, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // Genie wants absolute efficiency, so a far-field DRF needs a distance...
  BOOST_CHECK_THROW( ExportSpecFileCAM::convert_efficiency_to_genie( *drf, -1.0 ), std::exception );

  const double distance = 100.0*PhysicalUnits::cm;
  const ExportSpecFileCAM::GenieEfficiencyResult result
                      = ExportSpecFileCAM::convert_efficiency_to_genie( *drf, distance );
  BOOST_REQUIRE_EQUAL( result.points.size(), points.size() );

  // Only the two models Genie can act on may be written: EMPIRICAL when we also wrote a curve,
  //  INTERPOL when there are only points.  SPLINE, the old default, is not a Genie model name.
  const bool empirical = (result.model == CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL);
  BOOST_CHECK( empirical || (result.model == CAMInputOutput::CAMIO::EfficiencyModel::INTERPOL) );
  BOOST_CHECK_EQUAL( empirical, !result.fit_coeffs.empty() );

  for( size_t i = 0; i < points.size(); ++i )
  {
    BOOST_CHECK_CLOSE( result.points[i].Energy, points[i].first, 0.1 );

    // ...which is the intrinsic efficiency times the fractional solid angle, not the intrinsic
    //  efficiency itself - writing the latter would over-state the efficiency by orders of
    //  magnitude, and Genie would report correspondingly wrong activities.
    const double expected = drf->efficiency( points[i].first, distance );
    BOOST_CHECK_CLOSE( result.points[i].Efficiency, static_cast<float>(expected), 0.1 );
    BOOST_CHECK_MESSAGE( result.points[i].Efficiency < points[i].second,
        "Absolute efficiency at 1 m should be well below the intrinsic efficiency" );

    // Genie fits the efficiency weighted by 1/sigma_rel^2, so a zero here makes that fit
    //  undefined and leaves Genie able to offer only its "Interpolated" model.
    BOOST_CHECK_MESSAGE( result.points[i].EfficiencyUncertainty > 0.0f,
        "Efficiency point at " << result.points[i].Energy << " keV has no uncertainty" );
    BOOST_CHECK_CLOSE( result.points[i].EfficiencyUncertainty / result.points[i].Efficiency,
        ExportSpecFileCAM::genie_default_eff_uncertainty( result.points[i].Energy ), 0.1 );
  }

  // Round-trip the GEOM block through CAMIO itself.
  CAMInputOutput::CAMIO writer;
  writer.AddEfficiencyModel( result.model );
  writer.AddEfficiencyPoints( result.points );
  if( !result.fit_coeffs.empty() )
    writer.AddEfficiencyFit( result.fit_coeffs, result.fit_reference_energy );
  writer.AddEnergyCalibration( {0.0f, 3.0f} );
  writer.AddSpectrum( vector<uint32_t>( 512, 10 ) );
  vector<unsigned char> &filedata = writer.CreateCAMFile();
  BOOST_REQUIRE( !filedata.empty() );

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile(filedata) );
  const vector<CAMInputOutput::EfficiencyPoint> &read_points = reader.GetEfficiencyPoints();
  BOOST_REQUIRE_EQUAL( read_points.size(), points.size() );
  // "EMPIRICAL" is nine characters, so it only round-trips now the name field is read in full.
  BOOST_CHECK( reader.GetEfficiencyModel() == result.model );

  for( size_t i = 0; i < points.size(); ++i )
  {
    BOOST_CHECK_CLOSE( read_points[i].Energy, result.points[i].Energy, 1.0 );
    BOOST_CHECK_CLOSE( read_points[i].Efficiency, result.points[i].Efficiency, 1.0 );
    BOOST_CHECK_CLOSE( read_points[i].EfficiencyUncertainty,
                       result.points[i].EfficiencyUncertainty, 1.0 );
  }
}//BOOST_AUTO_TEST_CASE( efficiencyPairsConvertAndRoundTrip )


BOOST_AUTO_TEST_CASE( efficiencyExpOfLogsConvertsToEmpiricalExactly )
{
  set_data_dir();

  auto drf = make_shared<DetectorPeakResponse>( "ExpLogDRF", "Exp-log test" );
  const vector<float> coefs{ -1.0f, 0.5f, -0.1f };
  drf->fromExpOfLogPowerSeries( coefs, {}, 0.0, 5.0f, 1000.0f /*MeV*/, 59.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  const double distance = 50.0*PhysicalUnits::cm;
  const ExportSpecFileCAM::GenieEfficiencyResult result
                      = ExportSpecFileCAM::convert_efficiency_to_genie( *drf, distance );
  // An exp-of-log-power-series is exactly the family Genie's fitted models use, so it must fit.
  BOOST_CHECK( result.model == CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL );
  BOOST_REQUIRE( !result.points.empty() );
  BOOST_REQUIRE( !result.fit_coeffs.empty() );

  // The sampled points should exactly match the DRF's own absolute efficiency evaluation,
  //  since no fitting is involved for this (exact, analytic) source form.
  for( const CAMInputOutput::EfficiencyPoint &pt : result.points )
  {
    const float expected = static_cast<float>( drf->efficiency( pt.Energy, distance ) );
    BOOST_CHECK_CLOSE( pt.Efficiency, expected, 0.1 );
    BOOST_CHECK( pt.EfficiencyUncertainty > 0.0f );

    // ...and the curve we wrote must reproduce them, since it is fitting an exact member of its
    //  own functional family.
    BOOST_CHECK_CLOSE( ExportSpecFileCAM::genie_efficiency_at( result, pt.Energy ), expected, 1.0 );
  }
}//BOOST_AUTO_TEST_CASE( efficiencyExpOfLogsConvertsToEmpiricalExactly )


/** Three things a code review turned up in the GEOM/PEAK write paths that no other test covered. */
BOOST_AUTO_TEST_CASE( writtenBlocksAreSelfConsistent )
{
  set_data_dir();

  const auto write_with_points = []( const size_t num_points ) -> vector<uint8_t> {
    CAMInputOutput::CAMIO cam;
    for( size_t i = 0; i < num_points; ++i )
      cam.AddEfficiencyPoint( 50.0f + 100.0f*i, 1.0E-3f, 1.0E-4f );
    cam.AddEfficiencyFit( {-19.7f, 4.38f}, 1260.0f );
    cam.AddEnergyCalibration( {0.0f, 3.0f} );
    cam.AddSpectrum( vector<uint32_t>( 256, 5 ) );
    return cam.CreateCAMFile();
  };

  // (1) A block must contain the record its own header declares.  Sizing the GEOM block from its
  //  entry count alone left the declared record running past the end of the block - and past the
  //  end of the file when GEOM was the last block - for any curve with fewer than ~70 points.
  for( const size_t num_points : { size_t(1), size_t(2), size_t(20), size_t(80) } )
  {
    const vector<uint8_t> data = write_with_points( num_points );
    const uint32_t geom = find_block_location( data, 0x00012002 );
    BOOST_REQUIRE_MESSAGE( geom != 0, "No GEOM block for " << num_points << " points" );

    uint32_t block_size = 0;
    uint16_t rec_size = 0, rec_offset = 0;
    memcpy( &block_size, &data[geom + 0x06], sizeof(uint32_t) );
    memcpy( &rec_size, &data[geom + 0x20], sizeof(uint16_t) );
    memcpy( &rec_offset, &data[geom + 0x22], sizeof(uint16_t) );

    const size_t declared_end = 0x30 + rec_offset + rec_size;
    BOOST_CHECK_MESSAGE( block_size >= declared_end,
        num_points << " points: GEOM block is " << block_size << " bytes but its header declares a "
        << rec_size << "-byte record at offset " << rec_offset << ", ending at " << declared_end );
    BOOST_CHECK_MESSAGE( (geom + block_size) <= data.size(),
        num_points << " points: GEOM block runs past the end of the file" );
    BOOST_CHECK_EQUAL( block_size % 512, 0u );
  }

  // (2) A fit with no points must not be silently dropped - it used to produce no GEOM block at
  //  all, and no error, because the block was only emitted when points existed.
  {
    CAMInputOutput::CAMIO cam;
    cam.AddEfficiencyModel( CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL );
    cam.AddEfficiencyFit( {-19.7f, 4.38f}, 1260.0f );
    cam.AddEnergyCalibration( {0.0f, 3.0f} );
    cam.AddSpectrum( vector<uint32_t>( 256, 5 ) );
    const vector<uint8_t> data = cam.CreateCAMFile();
    BOOST_CHECK_MESSAGE( find_block_location( data, 0x00012002 ) != 0,
        "A fit added with no efficiency points produced no GEOM block" );
  }

  // (3) PEAK and DISP must describe the same channel range for a peak, however silly its channel
  //  numbers are - PEAK used to write the left channel unclamped while DISP saturated it.
  {
    CAMInputOutput::CAMIO cam;
    CAMInputOutput::Peak p{};
    p.Energy = 661.7f;
    p.Centroid = 220.0f;
    p.FullWidthAtHalfMaximum = 2.0f;
    p.Area = 1000.0f;
    p.AreaUncertainty = 40.0f;
    p.LeftChannel = -5;      //nonsense, but must not make the two blocks disagree
    p.RightChannel = 5;
    cam.AddPeak( p );
    cam.AddEnergyCalibration( {0.0f, 3.0f} );
    cam.AddSpectrum( vector<uint32_t>( 256, 5 ) );
    const vector<uint8_t> data = cam.CreateCAMFile();

    const uint32_t peak_loc = find_block_location( data, 0x00012006 );
    const uint32_t disp_loc = find_block_location( data, 0x00012004 );
    BOOST_REQUIRE( peak_loc && disp_loc );

    uint16_t rec_offset = 0;
    memcpy( &rec_offset, &data[peak_loc + 0x22], sizeof(uint16_t) );
    const size_t rec = peak_loc + 0x30 + rec_offset + 1;

    uint32_t peak_left = 0;
    uint16_t peak_width = 0;
    memcpy( &peak_left, &data[rec + 0x06], sizeof(uint32_t) );
    memcpy( &peak_width, &data[rec + 0x0A], sizeof(uint16_t) );

    const size_t disp_rec = disp_loc + 0x30 + 0x019C;
    uint16_t disp_left = 0, disp_right = 0;
    memcpy( &disp_left, &data[disp_rec + 0x04], sizeof(uint16_t) );
    memcpy( &disp_right, &data[disp_rec + 0x06], sizeof(uint16_t) );

    BOOST_CHECK_EQUAL( peak_left, disp_left );
    BOOST_CHECK_MESSAGE( (peak_left + peak_width - 1) == disp_right,
        "PEAK says channels " << peak_left << "-" << (peak_left + peak_width - 1)
        << " but DISP says " << disp_left << "-" << disp_right );

    // ...and a lone peak must still be flagged a singlet, which the mismatched clamping broke.
    BOOST_CHECK_EQUAL( data[rec + 0x29], 0x10 );
  }
}//BOOST_AUTO_TEST_CASE( writtenBlocksAreSelfConsistent )


/** `GetPeaks()` used to append to its cache on every call, so a second call returned each peak
 twice - the same bug this class already had, and fixed, in `GetLines()`.
 */
BOOST_AUTO_TEST_CASE( getPeaksIsIdempotent )
{
  set_data_dir();

  CAMInputOutput::CAMIO cam;
  for( int i = 0; i < 3; ++i )
  {
    CAMInputOutput::Peak p{};
    p.Energy = 100.0f*(i+1);
    p.Centroid = p.Energy/3.0f;
    p.FullWidthAtHalfMaximum = 2.0f;
    p.Area = 1000.0f;
    p.AreaUncertainty = 40.0f;
    p.LeftChannel = static_cast<int>(p.Centroid) - 5;
    p.RightChannel = static_cast<int>(p.Centroid) + 5;
    cam.AddPeak( p );
  }
  cam.AddEnergyCalibration( {0.0f, 3.0f} );
  cam.AddSpectrum( vector<uint32_t>( 512, 5 ) );
  const vector<uint8_t> data = cam.CreateCAMFile();

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile( data ) );
  const size_t first = reader.GetPeaks().size();
  const size_t second = reader.GetPeaks().size();
  BOOST_CHECK_EQUAL( first, 3 );
  BOOST_CHECK_MESSAGE( second == first,
      "GetPeaks() returned " << first << " peaks and then " << second );
}//BOOST_AUTO_TEST_CASE( getPeaksIsIdempotent )


/** `to_cam_peaks(...)` had no test at all, despite being where InterSpec's numbers turn into the
 numbers GENIE reports.  These cover the cases a code review found it getting wrong.
 */
BOOST_AUTO_TEST_CASE( toCamPeaksHandlesAwkwardInputs )
{
  set_data_dir();

  const size_t nchannel = 1024;
  const float live_time = 300.0f;

  auto poly_cal = make_shared<SpecUtils::EnergyCalibration>();
  poly_cal->set_polynomial( nchannel, {0.0f, 1.0f}, {} );

  auto data = make_shared<SpecUtils::Measurement>();
  data->set_gamma_counts( make_shared<vector<float>>( nchannel, 100.0f ), live_time, live_time+10.0f );
  data->set_energy_calibration( poly_cal );

  // A two-peak ROI on a linear continuum, plus a singlet.
  const auto make_peaks = []() -> deque<shared_ptr<const PeakDef>> {
    auto roi = make_shared<PeakContinuum>();
    roi->setType( PeakContinuum::OffsetType::Linear );
    roi->setRange( 590.0, 640.0 );
    roi->setParameters( 590.0, vector<double>{ 100.0, 0.0 }, vector<double>{} );

    deque<shared_ptr<const PeakDef>> peaks;
    for( const double mean : { 605.0, 625.0 } )
    {
      auto p = make_shared<PeakDef>( mean, 3.0, 1000.0 );
      p->setContinuum( roi );
      p->setAmplitudeUncert( 50.0 );
      peaks.push_back( p );
    }

    auto single_roi = make_shared<PeakContinuum>();
    single_roi->setType( PeakContinuum::OffsetType::Linear );
    single_roi->setRange( 780.0, 820.0 );
    single_roi->setParameters( 780.0, vector<double>{ 100.0, 0.0 }, vector<double>{} );
    auto single = make_shared<PeakDef>( 800.0, 3.0, 2000.0 );
    single->setContinuum( single_roi );
    single->setAmplitudeUncert( 60.0 );
    peaks.push_back( single );

    return peaks;
  };

  const deque<shared_ptr<const PeakDef>> peaks = make_peaks();

  // --- Each peak of a multiplet gets its own continuum area, not the whole ROI's.  Genie's own
  //     files differ peak to peak within a ROI; ours used to be identical and over-stated, and so
  //     were the BackgroundSigma and CriticalLevel built on them.
  {
    const vector<CAMInputOutput::Peak> cam
                    = ExportSpecFileCAM::to_cam_peaks( peaks, poly_cal, live_time, nullptr, data );
    BOOST_REQUIRE_EQUAL( cam.size(), 3 );

    // The ROI spans 590-640 on a flat 100 counts/keV continuum, so its total is ~5000; a single
    //  peak's +-3 sigma window is 18 keV of it, i.e. ~1800.
    for( size_t i = 0; i < 2; ++i )
    {
      BOOST_CHECK_MESSAGE( cam[i].Continuum > 0.0f,
          "Peak " << i << " has no continuum area" );
      BOOST_CHECK_MESSAGE( cam[i].Continuum < 3000.0f,
          "Peak " << i << " got continuum " << cam[i].Continuum
          << ", which looks like the whole ROI rather than the peak's own share" );
    }

    for( const CAMInputOutput::Peak &p : cam )
    {
      BOOST_CHECK_CLOSE( p.BackgroundSigma, std::sqrt(p.Continuum), 0.1 );
      BOOST_CHECK_CLOSE( p.CriticalLevel, 2.33f*p.BackgroundSigma, 0.1 );
      BOOST_CHECK( std::isfinite(p.Area) && std::isfinite(p.CountRate) );
      BOOST_CHECK_CLOSE( p.CountRate, p.Area/live_time, 0.1 );
      BOOST_CHECK_CLOSE( p.CountRateUncertainty, 100.0f*p.AreaUncertainty/p.Area, 0.1 );
      BOOST_CHECK_CLOSE( p.Significance, p.Area/p.AreaUncertainty, 0.1 );
    }
  }

  // --- A lower-channel-edge calibration throws from `channel_for_energy()` for anything outside
  //     its range.  One such peak used to take the entire export down with it.
  {
    vector<float> edges;
    for( size_t i = 0; i <= nchannel; ++i )
      edges.push_back( static_cast<float>(i) );
    auto edge_cal = make_shared<SpecUtils::EnergyCalibration>();
    edge_cal->set_lower_channel_energy( nchannel, std::move(edges) );
    BOOST_REQUIRE( edge_cal->valid() );

    auto far_roi = make_shared<PeakContinuum>();
    far_roi->setType( PeakContinuum::OffsetType::Linear );
    far_roi->setRange( 1010.0, 1400.0 );   //upper end is past the calibration's last channel
    far_roi->setParameters( 1010.0, vector<double>{ 10.0, 0.0 }, vector<double>{} );
    auto far_peak = make_shared<PeakDef>( 1200.0, 3.0, 500.0 );
    far_peak->setContinuum( far_roi );

    deque<shared_ptr<const PeakDef>> with_far = peaks;
    with_far.push_back( far_peak );

    vector<CAMInputOutput::Peak> cam;
    BOOST_REQUIRE_NO_THROW( cam = ExportSpecFileCAM::to_cam_peaks( with_far, edge_cal, live_time,
                                                                  nullptr, data ) );
    BOOST_CHECK_EQUAL( cam.size(), with_far.size() );

    // The in-range peaks still get real channel numbers...
    BOOST_CHECK_MESSAGE( cam.front().Centroid > 0.0f,
        "An in-range peak lost its centroid because another peak was out of range" );
    // ...and the out-of-range one is written with zeroed channel fields rather than killing us.
    BOOST_CHECK_SMALL( cam.back().Centroid, 1.0E-6f );
  }

  // --- No energy calibration at all: the channel fields are zero, the rest still written.
  {
    const vector<CAMInputOutput::Peak> cam
              = ExportSpecFileCAM::to_cam_peaks( peaks, nullptr, live_time, nullptr, data );
    BOOST_REQUIRE_EQUAL( cam.size(), 3 );
    for( const CAMInputOutput::Peak &p : cam )
    {
      BOOST_CHECK_SMALL( p.Centroid, 1.0E-6f );
      BOOST_CHECK_EQUAL( p.LeftChannel, 0 );
      BOOST_CHECK( p.Area > 0.0f );
    }
  }

  // --- Zero live time leaves the count rate zero rather than dividing by it.
  {
    const vector<CAMInputOutput::Peak> cam
              = ExportSpecFileCAM::to_cam_peaks( peaks, poly_cal, 0.0f, nullptr, data );
    for( const CAMInputOutput::Peak &p : cam )
      BOOST_CHECK_SMALL( p.CountRate, 1.0E-6f );
  }

  // --- A peak outside the efficiency curve's range gets a zero efficiency and, crucially, a
  //     warning: GENIE divides the peak area by that field.
  {
    ExportSpecFileCAM::GenieEfficiencyResult eff;
    eff.model = CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL;
    for( const float energy : { 700.0f, 800.0f, 900.0f } )
    {
      CAMInputOutput::EfficiencyPoint pt;
      pt.Index = static_cast<int>( eff.points.size() );
      pt.Energy = energy;
      pt.Efficiency = 1.0E-3f;
      pt.EfficiencyUncertainty = 1.0E-4f;
      eff.points.push_back( pt );
    }
    eff.fit_coeffs = { -6.9f, 0.0f };   //a flat 1e-3 in log-log space
    eff.fit_reference_energy = 1260.0f;

    // 605 and 625 keV are below the curve's 700 keV lower point; 800 is inside it.
    vector<string> warnings;
    const vector<CAMInputOutput::Peak> cam
              = ExportSpecFileCAM::to_cam_peaks( peaks, poly_cal, live_time, &eff, data, &warnings );
    BOOST_REQUIRE_EQUAL( cam.size(), 3 );

    BOOST_CHECK_MESSAGE( cam[0].Efficiency == 0.0f && cam[1].Efficiency == 0.0f,
        "A peak below the efficiency curve's range was given an extrapolated efficiency" );
    BOOST_CHECK_MESSAGE( cam[2].Efficiency > 0.0f,
        "The peak inside the curve's range has no efficiency" );
    BOOST_CHECK_MESSAGE( !warnings.empty(),
        "Peaks fell outside the efficiency curve and nothing was said about it" );
  }
}//BOOST_AUTO_TEST_CASE( toCamPeaksHandlesAwkwardInputs )


/** The fitted branch of `genie_efficiency_at(...)` used to extrapolate without bound, contradicting
 its own documented contract and the interpolated branch beside it.  A degree-5 log-log polynomial
 taken a decade past its data is wrong by multiples, and GENIE turns that straight into an activity.
 */
BOOST_AUTO_TEST_CASE( efficiencyLookupDoesNotExtrapolate )
{
  set_data_dir();

  ExportSpecFileCAM::GenieEfficiencyResult eff;
  for( const float energy : { 100.0f, 500.0f, 1000.0f } )
  {
    CAMInputOutput::EfficiencyPoint pt;
    pt.Index = static_cast<int>( eff.points.size() );
    pt.Energy = energy;
    pt.Efficiency = 1.0E-3f;
    pt.EfficiencyUncertainty = 1.0E-4f;
    eff.points.push_back( pt );
  }

  // Inside the range both branches must agree with the points; outside, both must give nothing.
  for( const bool with_fit : { false, true } )
  {
    eff.fit_coeffs = with_fit ? vector<float>{ -6.907755f, 0.0f } : vector<float>{};

    BOOST_CHECK_MESSAGE( ExportSpecFileCAM::genie_efficiency_at( eff, 500.0 ) > 0.0,
        "with_fit=" << with_fit << ": no efficiency inside the calibrated range" );

    for( const double energy : { 1.0, 10.0, 99.9, 1000.1, 5000.0, 1.0E6 } )
    {
      BOOST_CHECK_MESSAGE( ExportSpecFileCAM::genie_efficiency_at( eff, energy ) == 0.0,
          "with_fit=" << with_fit << ": extrapolated to " << energy << " keV, giving "
          << ExportSpecFileCAM::genie_efficiency_at( eff, energy ) );
    }
  }

  BOOST_CHECK_EQUAL( ExportSpecFileCAM::genie_efficiency_at( eff, -1.0 ), 0.0 );
  BOOST_CHECK_EQUAL( ExportSpecFileCAM::genie_efficiency_at( eff, 0.0 ), 0.0 );

  // A fit that produces a non-physical efficiency must not be written either.
  eff.fit_coeffs = { 50.0f, 0.0f };   //exp(50) - nonsense
  BOOST_CHECK_EQUAL( ExportSpecFileCAM::genie_efficiency_at( eff, 500.0 ), 0.0 );
}//BOOST_AUTO_TEST_CASE( efficiencyLookupDoesNotExtrapolate )


/** `fit_genie_efficiency_curve(...)` is a public function that documented requirements it did not
 check - a short `rel_uncerts` was an out-of-bounds read once asserts were compiled out.
 */
BOOST_AUTO_TEST_CASE( efficiencyCurveFitValidatesItsInputs )
{
  const vector<double> energies{ 100.0, 200.0, 400.0, 800.0 };
  const vector<double> effs{ 1.0E-3, 9.0E-4, 7.0E-4, 5.0E-4 };
  const vector<double> uncerts{ 0.1, 0.1, 0.1, 0.1 };

  BOOST_CHECK_NO_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies, effs, uncerts, 2 ) );
  BOOST_CHECK_NO_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies, effs, {}, 2 ) );

  // Short (but non-empty) uncertainties would have been read out of bounds.
  BOOST_CHECK_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies, effs, {0.1,0.1}, 2 ),
                     std::exception );
  BOOST_CHECK_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies, {1.0E-3}, uncerts, 2 ),
                     std::exception );
  BOOST_CHECK_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies, effs, uncerts, 8 ),
                     std::exception );

  // log() of a non-positive energy or efficiency used to return NaN coefficients silently.
  BOOST_CHECK_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( {0.0,200.0,400.0,800.0},
                                                                    effs, uncerts, 2 ),
                     std::exception );
  BOOST_CHECK_THROW( ExportSpecFileCAM::fit_genie_efficiency_curve( energies,
                                                    {0.0,9.0E-4,7.0E-4,5.0E-4}, uncerts, 2 ),
                     std::exception );
}//BOOST_AUTO_TEST_CASE( efficiencyCurveFitValidatesItsInputs )


BOOST_AUTO_TEST_CASE( genieDefaultEffUncertaintySteps )
{
  // The step function these tests pin is what Genie itself carries in a real efficiency
  //  calibration (12/12/11% below 55 keV, 10% to 150 keV, 8% to 400, 6% to 800, 4% above).
  const vector<pair<float,float>> below{ {1.0f,0.15f}, {55.0f,0.15f}, {175.0f,0.10f},
                                         {400.0f,0.08f}, {900.0f,0.06f} };
  for( const pair<float,float> &pt : below )
    BOOST_CHECK_CLOSE( ExportSpecFileCAM::genie_default_eff_uncertainty(pt.first), pt.second, 0.001 );

  const vector<pair<float,float>> above{ {55.001f,0.10f}, {175.001f,0.08f}, {400.001f,0.06f},
                                         {900.001f,0.04f}, {2800.0f,0.04f}, {10000.0f,0.04f} };
  for( const pair<float,float> &pt : above )
    BOOST_CHECK_CLOSE( ExportSpecFileCAM::genie_default_eff_uncertainty(pt.first), pt.second, 0.001 );
}//BOOST_AUTO_TEST_CASE( genieDefaultEffUncertaintySteps )


/** The anchor for the whole efficiency-fit mechanism.

 A real Genie file (Ba-133.cnf) stores its efficiency curve twice: as `ln(eff)` against `ln(E)`
 coefficients, and in the `ln(E0/E)` basis its Empirical dialog displays.  Both are derivable from
 that file's own 19 calibration points, which is why Genie can offer its fitted models at all -
 and why efficiency points written with zero uncertainty leave it with only "Interpolated".

 This reproduces the stored curve from those points, and checks that `AddEfficiencyFit(...)` puts
 both bases exactly where Genie does.
 */
BOOST_AUTO_TEST_CASE( efficiencyFitMatchesRealGenieCurve )
{
  set_data_dir();

  const string filename = SpecUtils::append_path( SpecUtils::append_path(g_test_file_dir,"CamLibrary"),
                                                  "Ba-133.cnf" );
  if( !SpecUtils::is_file(filename) )
  {
    BOOST_TEST_MESSAGE( "Skipping efficiencyFitMatchesRealGenieCurve - no " << filename );
    return;
  }

  const vector<uint8_t> genie_bytes = load_binary_file( filename );
  BOOST_REQUIRE( !genie_bytes.empty() );

  CAMInputOutput::CAMIO genie;
  BOOST_REQUIRE_NO_THROW( genie.ReadFile( genie_bytes ) );
  const vector<CAMInputOutput::EfficiencyPoint> genie_points = genie.GetEfficiencyPoints();
  BOOST_REQUIRE_EQUAL( genie_points.size(), 19 );

  // What Genie stores in that file, read out by hand (`GetEfficiencyPoints()` returns only the
  //  points).  `rec` is block + block_header_size(0x30) + recOffset(32).
  const uint32_t geom_loc = find_block_location( genie_bytes, 0x00012002 );
  BOOST_REQUIRE( geom_loc != 0 );
  const size_t rec = geom_loc + 0x30 + 32;

  vector<double> stored_ln_e;
  for( size_t i = 0; i < 6; ++i )
    stored_ln_e.push_back( read_cam_float( genie_bytes, rec + 218 + 4*i ) );

  const float stored_ref_energy = read_cam_float( genie_bytes, rec + 82 );
  BOOST_CHECK_CLOSE( stored_ref_energy,
                     CAMInputOutput::CAMIO::sm_geom_default_fit_ref_energy, 0.1 );
  BOOST_CHECK_EQUAL( read_cam_uint32( genie_bytes, rec + 122 ), 5u );

  // Refit Genie's own points, weighted the way Genie weights them, and expect Genie's own answer.
  vector<double> energies, effs, rel_uncerts;
  for( const CAMInputOutput::EfficiencyPoint &pt : genie_points )
  {
    energies.push_back( pt.Energy );
    effs.push_back( pt.Efficiency );
    rel_uncerts.push_back( pt.EfficiencyUncertainty / pt.Efficiency );
    BOOST_CHECK_MESSAGE( pt.EfficiencyUncertainty > 0.0f,
        "Real Genie efficiency points carry uncertainties; ours must too" );
  }

  const vector<double> refit = ExportSpecFileCAM::fit_genie_efficiency_curve( energies, effs,
                                                                             rel_uncerts, 5 );
  BOOST_REQUIRE_EQUAL( refit.size(), stored_ln_e.size() );
  for( size_t i = 0; i < refit.size(); ++i )
    BOOST_CHECK_CLOSE( refit[i], stored_ln_e[i], 0.5 );

  // Now write that same curve out, and check it lands where Genie puts it - both the ln(E) basis
  //  and the ln(E0/E) basis Genie displays as its "Empirical" model.  For this file Genie shows
  //  ln(eff) = -8.439 + 1.031*x + 0.02699*x^2 + 0.06149*x^3 - 0.03990*x^4 + 0.003301*x^5.
  vector<float> coeffs;
  for( const double c : refit )
    coeffs.push_back( static_cast<float>(c) );

  CAMInputOutput::CAMIO writer;
  writer.AddEfficiencyModel( CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL );
  writer.AddEfficiencyPoints( genie_points );
  writer.AddEfficiencyFit( coeffs, stored_ref_energy );
  writer.AddEnergyCalibration( {0.0f, 3.0f} );
  writer.AddSpectrum( vector<uint32_t>( 512, 10 ) );
  const vector<uint8_t> ours = writer.CreateCAMFile();

  const uint32_t our_geom = find_block_location( ours, 0x00012002 );
  BOOST_REQUIRE( our_geom != 0 );
  const size_t our_rec = our_geom + 0x30 + 32;

  for( size_t i = 0; i < 6; ++i )
    BOOST_CHECK_CLOSE( read_cam_float( ours, our_rec + 218 + 4*i ), stored_ln_e[i], 0.5 );

  BOOST_CHECK_CLOSE( read_cam_float( ours, our_rec + 82 ), stored_ref_energy, 0.1 );
  BOOST_CHECK_EQUAL( read_cam_uint32( ours, our_rec + 122 ), 5u );

  const size_t display_offsets[6] = { 86, 90, 94, 58, 62, 118 };
  for( size_t i = 0; i < 6; ++i )
  {
    BOOST_CHECK_MESSAGE(
        std::fabs( read_cam_float(ours, our_rec + display_offsets[i])
                   - read_cam_float(genie_bytes, rec + display_offsets[i]) )
          <= 0.02*std::fabs( read_cam_float(genie_bytes, rec + display_offsets[i]) ) + 1.0E-4,
        "Empirical coefficient a" << i << ": wrote "
          << read_cam_float(ours, our_rec + display_offsets[i]) << ", Genie has "
          << read_cam_float(genie_bytes, rec + display_offsets[i]) );
  }

  // And the model name must be the full nine characters, space padded like Genie's.
  const string name( reinterpret_cast<const char *>(&ours[our_geom + 32 + 222]), 32 );
  BOOST_CHECK_EQUAL( name.substr(0,9), "EMPIRICAL" );
  BOOST_CHECK_EQUAL( name.substr(9), string(23,' ') );

  // The marks of a calibration Genie performed, which is what gets its "Dual" model offered as
  //  well as "Empirical" - confirmed in real GENIE, so these must not quietly stop being written.
  BOOST_CHECK_EQUAL( ours[our_rec + 78], 0x02 );
  BOOST_CHECK_EQUAL( ours[our_rec + 374], 5 );
  BOOST_CHECK_EQUAL( ours[our_rec + 595], 5 );
  BOOST_CHECK_CLOSE( read_cam_float( ours, our_rec + 375 ), 1.0f, 0.1 );
  BOOST_CHECK( read_cam_float( ours, our_rec + 126 ) > 0.0f );
  BOOST_CHECK_CLOSE( read_cam_float( ours, our_rec + 126 ),
                     read_cam_float( ours, our_rec + 379 ), 0.1 );

  const string engine( reinterpret_cast<const char *>(&ours[our_rec + 383]), 16 );
  BOOST_CHECK_EQUAL( engine, "Gamma Efcal v2.2" );
  BOOST_CHECK_EQUAL( engine, string( reinterpret_cast<const char *>(&genie_bytes[rec + 383]), 16 ) );

  // Every one of those is non-zero in the real file too - that is where they came from.
  for( const size_t off : { size_t(78), size_t(126), size_t(374), size_t(375), size_t(595) } )
    BOOST_CHECK_MESSAGE( genie_bytes[rec + off] != 0,
        "Real Genie GEOM record has nothing at record offset " << off );
}//BOOST_AUTO_TEST_CASE( efficiencyFitMatchesRealGenieCurve )


BOOST_AUTO_TEST_CASE( efficiencyFixedGeometryIgnoresDistance )
{
  set_data_dir();

  // A fixed-geometry DRF's "intrinsic" efficiency already *is* the absolute efficiency, so no
  //  solid-angle correction should be applied, and no distance should be required.
  auto drf = make_shared<DetectorPeakResponse>( "FixedGeomDRF", "Fixed geometry test" );
  const vector<float> coefs{ -1.0f, 0.5f, -0.1f };
  drf->fromExpOfLogPowerSeries( coefs, {}, 0.0, 5.0f, 1000.0f /*MeV*/, 59.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );
  BOOST_REQUIRE( drf->isFixedGeometry() );

  const ExportSpecFileCAM::GenieEfficiencyResult result
                      = ExportSpecFileCAM::convert_efficiency_to_genie( *drf, -1.0 );
  BOOST_REQUIRE( !result.points.empty() );

  for( const CAMInputOutput::EfficiencyPoint &pt : result.points )
    BOOST_CHECK_CLOSE( pt.Efficiency, drf->farFieldIntrinsicEfficiency( pt.Energy ), 0.1 );
}//BOOST_AUTO_TEST_CASE( efficiencyFixedGeometryIgnoresDistance )


// Note: the energy-calibration option is only honored for a spectrum-less file; see
//  `libraryOnlyFileHasNoSpectrum` for the full set of cases.


BOOST_AUTO_TEST_CASE( multiBlockLibraryRoundTrips )
{
  set_data_dir();

  // NUCL/NLINES records spill into multiple chained blocks past 29 nuclides / 125 lines, and the
  //  chain's "next block" pointers are indices into the file's block directory - so how many
  //  optional blocks (SAMP/SPEC/GEOM) precede the chain must not shift them.  Exercise both with
  //  and without a GEOM (efficiency) block.
  for( const bool with_efficiency : { false, true } )
  {
    for( const int num_nuc : { 3, 29, 30, 70 } )
    {
      SpecUtils::SpecFile spec;
      auto m = make_shared<SpecUtils::Measurement>();
      m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
      auto cal = make_shared<SpecUtils::EnergyCalibration>();
      cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
      m->set_energy_calibration( cal );
      spec.add_measurement( m, true );

      const int lines_per_nuc = 5;

      CAMInputOutput::CnfGenieExtras extras;
      for( int n = 0; n < num_nuc; ++n )
      {
        for( int l = 0; l < lines_per_nuc; ++l )
        {
          CAMInputOutput::CnfGenieExtras::LibraryLine ll;
          ll.nuclide_name = "Nuc" + std::to_string(n);
          ll.half_life_seconds = 1000.0f*(n + 1);
          ll.energy = 50.0f + 7.0f*n + 0.9f*l;
          ll.yield = 0.1f*(l + 1);
          extras.library_lines.push_back( ll );
        }
      }

      if( with_efficiency )
      {
        extras.eff_model = CAMInputOutput::CAMIO::EfficiencyModel::DUAL;
        for( int i = 0; i < 5; ++i )
        {
          CAMInputOutput::EfficiencyPoint pt;
          pt.Index = i;
          pt.Energy = 100.0f*(i + 1);
          pt.Efficiency = 0.01f*(i + 1);
          pt.EfficiencyUncertainty = 0.0f;
          extras.eff_points.push_back( pt );
        }
      }//if( with_efficiency )

      stringstream ss;
      BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

      const string filedata = ss.str();
      const vector<uint8_t> data( begin(filedata), end(filedata) );

      CAMInputOutput::CAMIO cam;
      BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

      // Note: `GetLines()` appends to its cache, and `GetNuclides()` populates that cache as a
      //  side effect - so read the lines first, and only once (see the gotcha on `GetLines()`).
      const size_t num_lines = cam.GetLines().size();
      const size_t num_nuclides = cam.GetNuclides().size();

      BOOST_CHECK_MESSAGE( num_nuclides == static_cast<size_t>(num_nuc),
          "Read " << num_nuclides << " nuclides, expected " << num_nuc
          << " (with_efficiency=" << with_efficiency << ")" );
      BOOST_CHECK_MESSAGE( num_lines == static_cast<size_t>(num_nuc*lines_per_nuc),
          "Read " << num_lines << " lines, expected " << (num_nuc*lines_per_nuc)
          << " (with_efficiency=" << with_efficiency << ")" );

      // Every chained NUCL/NLINES block must point at the block that actually follows it (or at
      //  nothing, if it ends the chain); the pointer is `0x2800 + <block directory index>`.
      const auto read_u32 = [&data]( const size_t offset ) -> uint32_t {
        uint32_t value = 0;
        memcpy( &value, &data[offset], sizeof(uint32_t) );
        return value;
      };
      const auto read_u16 = [&data]( const size_t offset ) -> uint16_t {
        uint16_t value = 0;
        memcpy( &value, &data[offset], sizeof(uint16_t) );
        return value;
      };

      const uint32_t nucl_id = 0x00012007, nlines_id = 0x00012008;
      vector<uint32_t> block_ids;
      for( size_t i = 0; i < 64; ++i )
      {
        const size_t offset = 0x70 + i*0x30;
        if( (offset + 0x30) > data.size() )
          break;
        const uint32_t id = read_u32( offset );
        if( id == 0 )
          break;
        block_ids.push_back( id );
      }

      for( size_t i = 0; i < block_ids.size(); ++i )
      {
        if( (block_ids[i] != nucl_id) && (block_ids[i] != nlines_id) )
          continue;

        const uint16_t link = read_u16( 0x70 + i*0x30 + 0x0E );
        // Byte 0x0F is a block-type flag (0x28 for NUCL/NLINES), not the high byte of a 16-bit
        //  field - the index lives entirely in the byte at 0x0E.
        BOOST_REQUIRE_MESSAGE( (link & 0xFF00) == 0x2800,
            "Unexpected chain link 0x" << std::hex << link << std::dec << " in block " << i );

        const size_t next = (link & 0x00FF);
        if( next == 0 )
          continue;  //end of the chain

        BOOST_REQUIRE_MESSAGE( next >= 3, "Chain link " << next << " in block " << i
                              << " is too small to be a slot index plus 2" );

        // Real Genie files store the *next* chain member's directory slot plus 2 (see
        //  `set_next_block_link` in CAMIO.cpp for the files this was derived from).
        const size_t next_slot = next - 2;
        BOOST_CHECK_MESSAGE( next_slot == (i + 1),
            "Block " << i << " points at slot " << next_slot << " (raw link " << next
            << "), but the next block is " << (i + 1)
            << " (with_efficiency=" << with_efficiency << ", num_nuc=" << num_nuc << ")" );
        BOOST_CHECK_MESSAGE( (next_slot < block_ids.size()) && (block_ids[next_slot] == block_ids[i]),
            "Block " << i << " chains to a block of a different type" );
      }
    }//for( num_nuc )
  }//for( with_efficiency )
}//BOOST_AUTO_TEST_CASE( multiBlockLibraryRoundTrips )


BOOST_AUTO_TEST_CASE( libraryYieldsAreBranchingRatios )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  // `NuclideMixture::photons(age)` gives photons/second per *initial* becquerel, so it still
  //  carries the parent's decay factor; a GENIE library wants photons per decay.  Nuclides whose
  //  default age is non-zero (i.e. anything that doesn't decay to stable children) exposed this -
  //  Co60's default age is 0, which is why a Co60-only test cannot catch it.
  struct Expect { const char *nuc; float energy; double branching_ratio; };
  const Expect expects[] = {
    { "Co60",  1332.5f, 0.99983 },
    { "Cs137",  661.7f, 0.85334 },
    { "Eu152",  121.8f, 0.28580 },
    { "I131",   364.5f, 0.81500 },
  };

  for( const Expect &e : expects )
  {
    const SandiaDecay::Nuclide * const nuc = db->nuclide( e.nuc );
    BOOST_REQUIRE( nuc );

    deque<shared_ptr<const PeakDef>> peaks;
    peaks.push_back( make_peak( e.energy, nuc ) );

    const vector<ExportSpecFileCAM::GenieLibrarySource> sources
        = ExportSpecFileCAM::build_genie_library( peaks,
              ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
              1.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );

    BOOST_REQUIRE_MESSAGE( sources.size() == 1u, e.nuc << ": expected one source" );
    BOOST_REQUIRE_MESSAGE( sources[0].lines.size() == 1u, e.nuc << ": expected one line" );

    BOOST_CHECK_MESSAGE( std::fabs(sources[0].lines[0].yield - e.branching_ratio) < 0.01*e.branching_ratio,
        e.nuc << " " << e.energy << " keV yield was " << sources[0].lines[0].yield
        << ", expected the branching ratio " << e.branching_ratio );
  }
}//BOOST_AUTO_TEST_CASE( libraryYieldsAreBranchingRatios )


BOOST_AUTO_TEST_CASE( libraryAbundanceIsPercent )
{
  set_data_dir();
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  BOOST_REQUIRE( db );

  // GENIE library abundances are a percent, not a fraction - confirmed against the real,
  //  Canberra-produced library that ships in this repo (see readExampleMultiNuclideLibrary).
  const SandiaDecay::Nuclide * const cs137 = db->nuclide( "Cs137" );
  BOOST_REQUIRE( cs137 );

  deque<shared_ptr<const PeakDef>> peaks;
  peaks.push_back( make_peak( 661.7f, cs137 ) );

  const vector<ExportSpecFileCAM::GenieLibrarySource> sources
      = ExportSpecFileCAM::build_genie_library( peaks,
            ExportSpecFileCAM::GenieLibraryLineMode::PeakLinesOnly,
            1.0, false, false, s_test_hpge_fwhm, s_test_energy_range, {} );
  BOOST_REQUIRE_EQUAL( sources.size(), 1u );

  const vector<CAMInputOutput::CnfGenieExtras::LibraryLine> lines
      = ExportSpecFileCAM::to_library_lines( sources );
  BOOST_REQUIRE_EQUAL( lines.size(), 1u );
  BOOST_CHECK_MESSAGE( std::fabs(lines[0].yield - 85.334f) < 1.0f,
      "Library line abundance was " << lines[0].yield << ", expected ~85.3 (percent, not 0.853)" );

  // ...and it survives to the file that way.
  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  extras.library_lines = lines;

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

  const string filedata = ss.str();
  const vector<uint8_t> data( begin(filedata), end(filedata) );
  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );
  const vector<CAMInputOutput::Line> read_lines = cam.GetLines();
  BOOST_REQUIRE_EQUAL( read_lines.size(), 1u );
  BOOST_CHECK_CLOSE( read_lines[0].Abundance, 85.334f, 2.0 );
}//BOOST_AUTO_TEST_CASE( libraryAbundanceIsPercent )


BOOST_AUTO_TEST_CASE( getLinesIsIdempotent )
{
  set_data_dir();

  const string libfile = SpecUtils::append_path( g_test_file_dir, "CamLibrary/ExampleMultiNuclide.nlb" );
  BOOST_REQUIRE( SpecUtils::is_file(libfile) );

  vector<char> filedata;
  SpecUtils::load_file_data( libfile.c_str(), filedata );
  BOOST_REQUIRE( !filedata.empty() );
  if( !filedata.empty() && (filedata.back() == '\0') )
    filedata.pop_back();
  const vector<uint8_t> data( begin(filedata), end(filedata) );

  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

  const size_t first = cam.GetLines().size();
  const size_t after_nuclides = (cam.GetNuclides(), cam.GetLines().size());
  const size_t third = cam.GetLines().size();

  BOOST_CHECK_MESSAGE( first == after_nuclides,
      "GetLines() returned " << first << " lines, then " << after_nuclides
      << " after GetNuclides() - it must not append to its cache" );
  BOOST_CHECK_EQUAL( first, third );
}//BOOST_AUTO_TEST_CASE( getLinesIsIdempotent )


BOOST_AUTO_TEST_CASE( explicitKeyLineIsHonored )
{
  set_data_dir();

  // What the GUI table previews has to be what lands in the file; `CAMIO::AssignKeyLines()` must
  //  not override a caller's explicit choice.
  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  const float energies[] = { 122.06f, 136.47f, 692.03f };
  const float yields[]   = {   85.6f,   10.68f,  0.157f };
  for( size_t i = 0; i < 3; ++i )
  {
    CAMInputOutput::CnfGenieExtras::LibraryLine ll;
    ll.nuclide_name = "Co57";
    ll.half_life_seconds = 2.35e7f;
    ll.energy = energies[i];
    ll.yield = yields[i];
    ll.is_key_line = (i == 0);   //the 122 keV line - the one a user would pick
    extras.library_lines.push_back( ll );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

  const string filedata = ss.str();
  const vector<uint8_t> data( begin(filedata), end(filedata) );
  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

  const vector<CAMInputOutput::Line> read_lines = cam.GetLines();
  BOOST_REQUIRE_EQUAL( read_lines.size(), 3u );

  size_t num_key = 0;
  float key_energy = 0.0f;
  for( const CAMInputOutput::Line &l : read_lines )
  {
    if( l.IsKeyLine )
    {
      num_key += 1;
      key_energy = l.Energy;
    }
  }

  BOOST_CHECK_EQUAL( num_key, 1u );
  BOOST_CHECK_MESSAGE( std::fabs(key_energy - 122.06f) < 0.5f,
      "The file's key line is at " << key_energy << " keV, but 122.06 keV was requested" );
}//BOOST_AUTO_TEST_CASE( explicitKeyLineIsHonored )


BOOST_AUTO_TEST_CASE( fitGenieFwhmHandlesZeroLowerEnergy )
{
  set_data_dir();

  // A DRF may report a lower energy of 0 (it is the default); the fit samples logarithmically, so
  //  a zero lower bound used to make every sample NaN, and the NaN went into the file.
  auto drf = make_shared<DetectorPeakResponse>( "ZeroLowerDRF", "Zero lower energy" );
  const vector<float> eff_coefs{ -1.0f, 0.5f, -0.1f };
  drf->fromExpOfLogPowerSeries( eff_coefs, {}, 0.0, 5.0f, 1000.0f, 0.0f, 3000.0f,
                                DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  drf->setFwhmCoefficients( {1.0f, 0.035f},
                            DetectorPeakResponse::ResolutionFnctForm::kConstantPlusSqrtEnergy );

  const pair<float,float> coeffs = ExportSpecFileCAM::fit_genie_fwhm_from_drf( *drf );
  BOOST_CHECK_MESSAGE( std::isfinite(coeffs.first) && std::isfinite(coeffs.second),
      "fit_genie_fwhm_from_drf gave non-finite coefficients {" << coeffs.first << ", "
      << coeffs.second << "} for a DRF with lowerEnergy()==0" );
  BOOST_CHECK_CLOSE( coeffs.first, 1.0f, 5.0 );
  BOOST_CHECK_CLOSE( coeffs.second, 0.035f, 5.0 );
}//BOOST_AUTO_TEST_CASE( fitGenieFwhmHandlesZeroLowerEnergy )


BOOST_AUTO_TEST_CASE( defaultNaiFwhmIsPositiveAndBeatsGenieDefault )
{
  const pair<float,float> nai = ExportSpecFileCAM::default_genie_fwhm( false );

  const auto genie_fwhm = []( const pair<float,float> &c, const float energy ) -> float {
    return c.first + c.second*std::sqrt(energy);
  };

  // Must stay positive over the whole range a NaI spectrum covers - `merge_unresolvable_lines`
  //  clamps a non-positive sigma, which would make low-energy multiplets look resolvable.
  for( float energy = 10.0f; energy <= 3000.0f; energy += 1.0f )
  {
    const float fwhm = genie_fwhm( nai, energy );
    BOOST_REQUIRE_MESSAGE( fwhm > 0.0f, "Default NaI FWHM was " << fwhm << " keV at " << energy << " keV" );
  }

  // A + B*sqrt(E) cannot follow a real NaI resolution across two decades, so the fit trades
  //  accuracy at one end against the other; what it must do is keep the WORST-case relative error
  //  over the useful range below the Genie manual's own {-7, 2} default.  (Measured: ours peaks at
  //  ~15% at 2614 keV, Genie's at ~24% at 122 keV.)  It is expected to be worse than Genie's
  //  default at some individual energies - that is the trade, not a regression.
  const pair<float,float> genie_manual_default{ -7.0f, 2.0f };
  float our_worst = 0.0f, genie_worst = 0.0f;
  for( float energy = 30.0f; energy <= 2614.0f; energy += 1.0f )
  {
    const float ref = PeakFitUtils::nai_fwhm_fcn( energy );
    our_worst = std::max( our_worst, std::fabs(genie_fwhm(nai, energy) - ref) / ref );
    genie_worst = std::max( genie_worst, std::fabs(genie_fwhm(genie_manual_default, energy) - ref) / ref );
  }

  BOOST_CHECK_MESSAGE( our_worst < 0.20f,
      "Worst-case default NaI FWHM error is " << 100.0f*our_worst << "%, expected under 20%" );
  BOOST_CHECK_MESSAGE( our_worst < genie_worst,
      "Worst-case error is " << 100.0f*our_worst << "%, no better than the Genie manual default's "
      << 100.0f*genie_worst << "% - the fit is not earning its keep" );
}//BOOST_AUTO_TEST_CASE( defaultNaiFwhmIsPositiveAndBeatsGenieDefault )


BOOST_AUTO_TEST_CASE( libraryOnlyFileHasNoSpectrum )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  CAMInputOutput::CnfGenieExtras::LibraryLine ll;
  ll.nuclide_name = "Cs137";
  ll.half_life_seconds = 9.5e8f;
  ll.energy = 661.657f;
  ll.yield = 85.3f;
  extras.library_lines.push_back( ll );
  extras.omit_spectrum = true;

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

  const string filedata = ss.str();
  const vector<uint8_t> data( begin(filedata), end(filedata) );

  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

  // The library is there...
  BOOST_CHECK_EQUAL( cam.GetLines().size(), 1u );
  // ...and the spectrum is not.
  BOOST_CHECK_THROW( cam.GetSpectrum(), std::exception );

  // With a spectrum omitted, the energy calibration becomes optional.
  extras.omit_energy_calibration = true;
  stringstream no_cal;
  BOOST_REQUIRE( spec.write_cnf( no_cal, {}, {}, &extras ) );
  const string nocal_data = no_cal.str();
  const vector<uint8_t> nocal( begin(nocal_data), end(nocal_data) );
  CAMInputOutput::CAMIO cam2;
  BOOST_REQUIRE_NO_THROW( cam2.ReadFile( nocal ) );
  for( const float coef : cam2.GetEnergyCalibration() )
    BOOST_CHECK_SMALL( coef, 1.0E-6f );

  // ...but asking to omit it while writing a spectrum must be ignored, since channel counts are
  //  meaningless without a calibration.
  extras.omit_spectrum = false;
  stringstream with_spec;
  BOOST_REQUIRE( spec.write_cnf( with_spec, {}, {}, &extras ) );
  const string withspec_data = with_spec.str();
  const vector<uint8_t> withspec( begin(withspec_data), end(withspec_data) );
  CAMInputOutput::CAMIO cam3;
  BOOST_REQUIRE_NO_THROW( cam3.ReadFile( withspec ) );
  const vector<float> cal_coefs = cam3.GetEnergyCalibration();
  BOOST_REQUIRE( cal_coefs.size() >= 2 );
  BOOST_CHECK_CLOSE( cal_coefs[1], 3.0f, 0.1 );
}//BOOST_AUTO_TEST_CASE( libraryOnlyFileHasNoSpectrum )


BOOST_AUTO_TEST_CASE( tooMuchLibraryDataFailsLoudly )
{
  set_data_dir();

  // A CAM file's block directory is finite; overrunning it used to silently corrupt the file
  //  (dropping nuclides, and eventually overwriting the ACQP block).  It must fail instead.
  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  //  250 nuclides keeps us under CAMIO's separate 255-nuclide limit, so it is the block-directory
  //  limit (~5000 lines -> ~40 NLINES blocks) this exercises.
  CAMInputOutput::CnfGenieExtras extras;
  for( int n = 0; n < 250; ++n )
  {
    for( int l = 0; l < 20; ++l )
    {
      CAMInputOutput::CnfGenieExtras::LibraryLine ll;
      ll.nuclide_name = "Nuc" + std::to_string(n);
      ll.half_life_seconds = 1000.0f*(n + 1);
      ll.energy = 50.0f + 7.0f*n + 0.9f*l;
      ll.yield = 10.0f;
      extras.library_lines.push_back( ll );
    }
  }

  stringstream ss;
  BOOST_CHECK_MESSAGE( !spec.write_cnf( ss, {}, {}, &extras ),
      "write_cnf should refuse to write a library too large for the block directory, rather than"
      " silently producing a corrupt file" );
}//BOOST_AUTO_TEST_CASE( tooMuchLibraryDataFailsLoudly )


BOOST_AUTO_TEST_CASE( manyLinesForOneNuclideRoundTrips )
{
  set_data_dir();

  // The nuclide record's size field is 16 bits; writing only its low byte made any nuclide with
  //  more than 65 lines unreadable.  Eu-152 and Bi-214 easily exceed that.
  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  for( const int num_lines : { 65, 66, 150 } )
  {
    CAMInputOutput::CnfGenieExtras extras;
    for( int l = 0; l < num_lines; ++l )
    {
      CAMInputOutput::CnfGenieExtras::LibraryLine ll;
      ll.nuclide_name = "Eu152";
      ll.half_life_seconds = 4.27e8f;
      ll.energy = 50.0f + 3.7f*l;
      ll.yield = 5.0f;
      extras.library_lines.push_back( ll );
    }

    stringstream ss;
    BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

    const string filedata = ss.str();
    const vector<uint8_t> data( begin(filedata), end(filedata) );

    CAMInputOutput::CAMIO cam;
    BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );
    BOOST_CHECK_MESSAGE( cam.GetLines().size() == static_cast<size_t>(num_lines),
        "Read " << cam.GetLines().size() << " lines, expected " << num_lines );
    BOOST_CHECK_NO_THROW( cam.GetNuclides() );
  }
}//BOOST_AUTO_TEST_CASE( manyLinesForOneNuclideRoundTrips )


BOOST_AUTO_TEST_CASE( camioIsReusableForWriting )
{
  set_data_dir();

  // The ACQP/SAMP "common" sections used to be file-scope globals, so a second file inherited the
  //  first one's calibrations and sample title - and across sessions, raced.
  const auto write_one = []( const float gain, const string &title ) -> vector<uint8_t> {
    CAMInputOutput::CAMIO cam;
    cam.AddSampleTitle( title );
    cam.AddEnergyCalibration( {0.0f, gain} );
    cam.AddSpectrum( vector<uint32_t>( 256, 5 ) );
    return cam.CreateCAMFile();
  };

  const vector<uint8_t> a = write_one( 0.5f, "AAA" );
  const vector<uint8_t> b = write_one( 2.0f, "BBB" );

  CAMInputOutput::CAMIO reader_a, reader_b;
  BOOST_REQUIRE_NO_THROW( reader_a.ReadFile( a ) );
  BOOST_REQUIRE_NO_THROW( reader_b.ReadFile( b ) );

  BOOST_CHECK_CLOSE( reader_a.GetEnergyCalibration().at(1), 0.5f, 0.1 );
  BOOST_CHECK_CLOSE( reader_b.GetEnergyCalibration().at(1), 2.0f, 0.1 );
  BOOST_CHECK_EQUAL( SpecUtils::trim_copy(reader_a.GetSampleTitle()), "AAA" );
  BOOST_CHECK_EQUAL( SpecUtils::trim_copy(reader_b.GetSampleTitle()), "BBB" );
}//BOOST_AUTO_TEST_CASE( camioIsReusableForWriting )


BOOST_AUTO_TEST_CASE( peakBlockRoundTrips )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  for( int i = 0; i < 3; ++i )
  {
    CAMInputOutput::Peak p{};
    p.Energy = 661.657f + 200.0f*i;
    p.Centroid = p.Energy/3.0f;
    p.CentroidUncertainty = 0.15f;
    p.FullWidthAtHalfMaximum = 2.5f + 0.1f*i;
    p.Area = 12345.0f*(i+1);
    p.AreaUncertainty = 150.0f*(i+1);
    p.Continuum = 500.0f*(i+1);
    p.CountRate = p.Area/100.0f;
    p.CountRateUncertainty = p.AreaUncertainty/100.0f;
    p.LeftChannel = static_cast<int>(p.Centroid) - 10;
    p.RightChannel = static_cast<int>(p.Centroid) + 10;
    extras.peaks.push_back( p );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );

  const string filedata = ss.str();
  BOOST_CHECK_MESSAGE( (filedata.size() % 512) == 0,
      "File size " << filedata.size() << " is not a multiple of 512" );

  const vector<uint8_t> data( begin(filedata), end(filedata) );
  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

  const vector<CAMInputOutput::Peak> read_peaks = cam.GetPeaks();
  BOOST_REQUIRE_EQUAL( read_peaks.size(), extras.peaks.size() );

  for( size_t i = 0; i < read_peaks.size(); ++i )
  {
    const CAMInputOutput::Peak &w = extras.peaks[i];
    const CAMInputOutput::Peak &r = read_peaks[i];
    BOOST_CHECK_CLOSE( r.Energy, w.Energy, 0.1 );
    BOOST_CHECK_CLOSE( r.Centroid, w.Centroid, 0.1 );
    BOOST_CHECK_CLOSE( r.CentroidUncertainty, w.CentroidUncertainty, 1.0 );
    BOOST_CHECK_CLOSE( r.FullWidthAtHalfMaximum, w.FullWidthAtHalfMaximum, 0.1 );
    BOOST_CHECK_CLOSE( r.Area, w.Area, 0.1 );
    BOOST_CHECK_CLOSE( r.AreaUncertainty, w.AreaUncertainty, 0.1 );
    // `Continuum` (0x0C) sits immediately after the 16-bit `Width` (0x0A); writing Width as a
    //  longword silently zeroed it, so this assertion is the guard against that regression.
    BOOST_CHECK_CLOSE( r.Continuum, w.Continuum, 0.1 );
    BOOST_CHECK_CLOSE( r.CountRate, w.CountRate, 0.1 );
    BOOST_CHECK_EQUAL( r.LeftChannel, w.LeftChannel );
    BOOST_CHECK_EQUAL( r.RightChannel, w.RightChannel );
  }

  // Writing peaks must not disturb the spectrum.
  SpecUtils::SpecFile readback;
  stringstream in( filedata );
  BOOST_REQUIRE( readback.load_from_cnf( in ) );
  BOOST_CHECK_CLOSE( readback.gamma_count_sum(), 10240.0, 0.1 );
}//BOOST_AUTO_TEST_CASE( peakBlockRoundTrips )


/** Our own reader will happily round-trip a PEAK block that GENIE ignores, so this pins the
 written block against a real Genie-produced one (CNFreader's cs137.CNF): the block header must
 match it word for word apart from the block's own address, and the common area must carry the
 analysis-engine names and per-record markers Genie writes.

 It was the missing DISP block, not any of this, that made GENIE ignore our peaks (see
 `dispBlockListsPeakRegions`) - but a PEAK block whose header disagrees with a real one is still
 not something to find out about from a user, so this stays.
 */
BOOST_AUTO_TEST_CASE( peakBlockMatchesRealGenieLayout )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  // Note: on MSVC system_clock's duration isnt microseconds, so need explicit cast
  m->set_start_time( std::chrono::time_point_cast<std::chrono::microseconds>(
                                      std::chrono::system_clock::from_time_t( 1600000000 ) ) );
  spec.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  CAMInputOutput::Peak p{};
  p.Energy = 661.657f;
  p.Centroid = 220.5f;
  p.FullWidthAtHalfMaximum = 2.5f;
  p.Area = 12345.0f;
  p.AreaUncertainty = 150.0f;
  p.CountRate = 123.45f;
  p.LeftChannel = 210;
  p.RightChannel = 232;
  extras.peaks.push_back( p );

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );
  const string filedata = ss.str();
  const vector<uint8_t> ours( begin(filedata), end(filedata) );

  vector<uint8_t> genie;
  {
    const string path = SpecUtils::append_path( g_test_file_dir, "CamLibrary/cs137.CNF" );
    ifstream f( path.c_str(), ios::binary );
    if( !f.is_open() )
    {
      BOOST_TEST_MESSAGE( "Skipping: no real Genie peak file at " << path );
      return;
    }
    genie.assign( (istreambuf_iterator<char>(f)), istreambuf_iterator<char>() );
  }

  const auto u16 = []( const vector<uint8_t> &d, const size_t o ) -> uint16_t {
    BOOST_REQUIRE( (o + 2) <= d.size() );
    uint16_t v; memcpy( &v, &d[o], 2 ); return v;
  };

  const auto peak_block = []( const vector<uint8_t> &d ) -> size_t {
    for( size_t i = 0; i < 28; ++i )  //the block directory holds at most 28 entries
    {
      const size_t h = 0x70 + i*0x30;
      if( (h + 0x30) > d.size() ) break;
      uint32_t id, loc;
      memcpy( &id, &d[h], 4 );
      memcpy( &loc, &d[h+0x0A], 4 );
      if( id == 0x12006 ) return loc;
    }
    return 0;
  };

  const size_t our_pos = peak_block( ours ), genie_pos = peak_block( genie );
  BOOST_REQUIRE( our_pos && genie_pos );

  // Every header word but the block's own address (0x0A-0x0D) must match.
  for( size_t o = 0; o < 0x30; o += 2 )
  {
    if( (o == 0x0A) || (o == 0x0C) )
      continue;
    BOOST_CHECK_MESSAGE( u16(ours,our_pos+o) == u16(genie,genie_pos+o),
        "PEAK header word 0x" << std::hex << o << ": wrote 0x" << u16(ours,our_pos+o)
        << ", real Genie file has 0x" << u16(genie,genie_pos+o) << std::dec );
  }

  const auto has_string = []( const vector<uint8_t> &d, const size_t o, const char *str ){
    return (o + strlen(str)) <= d.size() && (memcmp( &d[o], str, strlen(str) ) == 0);
  };
  //  Offsets and names below are literals on purpose - they are what the real file has,
  //  so the test would still catch a change made to both writer and its constants.
  BOOST_CHECK( has_string( ours, our_pos + 0x3C, "2nd Diff" ) );
  BOOST_CHECK( has_string( ours, our_pos + 0x9D, "NLSQ Fit" ) );
  BOOST_CHECK( has_string( genie, genie_pos + 0x3C, "2nd Diff" ) );
  BOOST_CHECK( has_string( genie, genie_pos + 0x9D, "NLSQ Fit" ) );

  for( const size_t offset : { size_t(0x8D), size_t(0xB9) } )
  {
    uint64_t ticks = 0;
    memcpy( &ticks, &ours[our_pos + offset], sizeof(ticks) );
    BOOST_CHECK_MESSAGE( ticks != 0, "Analysis timestamp at PEAK+0x" << std::hex << offset
                                      << std::dec << " was left zero" );
  }

  // Each record starts with a 0x01 marker, the field values one byte further in.
  const uint16_t headSize = u16( ours, our_pos + 0x10 );
  const uint16_t recSize = u16( ours, our_pos + 0x20 );
  const uint16_t recOffset = u16( ours, our_pos + 0x22 );
  const uint16_t numRec = u16( ours, our_pos + 0x1E );
  BOOST_REQUIRE_EQUAL( numRec, 1 );
  for( size_t i = 0; i < numRec; ++i )
    BOOST_CHECK_EQUAL( int(ours[our_pos + headSize + recOffset + i*recSize]), 1 );

  // Genie lists every block in the directory with bit 0x0400 of the common flag cleared, even
  //  though the block's own header has it set.
  for( size_t i = 0; i < 28; ++i )
  {
    const size_t h = 0x70 + i*0x30;
    uint32_t id, loc;
    memcpy( &id, &ours[h], 4 );
    memcpy( &loc, &ours[h+0x0A], 4 );
    if( !id )
      continue;
    BOOST_CHECK_MESSAGE( u16(ours,h+0x04) == (u16(ours,loc+0x04) & ~uint16_t(0x0400)),
        "Directory entry for block 0x" << std::hex << id << " has common flag 0x"
        << u16(ours,h+0x04) << ", block header has 0x" << u16(ours,loc+0x04) << std::dec );
  }
}//BOOST_AUTO_TEST_CASE( peakBlockMatchesRealGenieLayout )


/** A PEAK block only means anything to GENIE alongside the DISP block listing the ROIs the peaks
 were fit in - one record per region, carrying how many peaks are in it.

 This is the fix, confirmed against real GENIE 2000: files written without a DISP block (i.e. by
 InterSpec before this block was implemented) have their peaks ignored, and files written with one
 have their ROIs read - even with every field in `PeakParameterLocation2` deliberately zeroed.
 So do not let this block become conditional on anything.
 */
BOOST_AUTO_TEST_CASE( dispBlockListsPeakRegions )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  // Two peaks sharing a ROI (a doublet), then a singlet - so one DISP record must say "2 peaks"
  //  and the other "1 peak".
  CAMInputOutput::CnfGenieExtras extras;
  const int rois[3][2] = { {210, 232}, {210, 232}, {380, 402} };
  for( size_t i = 0; i < 3; ++i )
  {
    CAMInputOutput::Peak p{};
    p.Energy = 661.657f + 100.0f*i;
    p.Centroid = p.Energy/3.0f;
    p.FullWidthAtHalfMaximum = 2.5f;
    p.Area = 1000.0f*(i+1);
    p.AreaUncertainty = 40.0f;
    p.CountRate = p.Area/100.0f;
    p.LeftChannel = rois[i][0];
    p.RightChannel = rois[i][1];
    extras.peaks.push_back( p );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );
  const string filedata = ss.str();
  const vector<uint8_t> d( begin(filedata), end(filedata) );

  size_t disp = 0;
  for( size_t i = 0; i < 28; ++i )
  {
    const size_t h = 0x70 + i*0x30;
    uint32_t id;
    memcpy( &id, &d[h], 4 );
    if( id == 0x12004 )
    {
      memcpy( &id, &d[h+0x0A], 4 );
      disp = id;
      break;
    }
  }
  BOOST_REQUIRE_MESSAGE( disp, "No DISP (0x12004) block was written alongside the peaks" );

  const auto u16 = [&d]( const size_t o ) -> uint16_t { uint16_t v; memcpy(&v,&d[o],2); return v; };

  BOOST_CHECK_EQUAL( u16(disp+0x20), 0x0010 );  //record size
  BOOST_CHECK_EQUAL( u16(disp+0x22), 0x019C );  //record offset
  BOOST_REQUIRE_EQUAL( u16(disp+0x1E), 2 );     //three peaks, but only two regions

  const size_t rec0 = disp + u16(disp+0x10) + u16(disp+0x22);
  BOOST_CHECK_EQUAL( u16(rec0+0x00), 0x0010 );
  BOOST_CHECK_EQUAL( int(d[rec0+0x03]), 2 );    //the doublet
  BOOST_CHECK_EQUAL( u16(rec0+0x04), 210 );
  BOOST_CHECK_EQUAL( u16(rec0+0x06), 232 );

  const size_t rec1 = rec0 + 0x10;
  BOOST_CHECK_EQUAL( int(d[rec1+0x03]), 1 );
  BOOST_CHECK_EQUAL( u16(rec1+0x04), 380 );
  BOOST_CHECK_EQUAL( u16(rec1+0x06), 402 );

  // The PEAK records themselves must agree about which peaks are in a multiplet: Genie puts 0x10
  //  at record offset 0x29 for a peak fitted alone in its ROI and 0xD8 for one of several, holds
  //  for every peak of every Genie file checked.  It also repeats the area and its uncertainty at
  //  0x8C/0x90, and names the fit engine at 0x98.
  size_t peak = 0;
  for( size_t i = 0; i < 28; ++i )
  {
    uint32_t id;
    memcpy( &id, &d[0x70 + i*0x30], 4 );
    if( id == 0x12006 )
    {
      memcpy( &id, &d[0x70 + i*0x30 + 0x0A], 4 );
      peak = id;
      break;
    }
  }
  BOOST_REQUIRE( peak );

  const uint16_t recSize = u16( peak + 0x20 );
  const size_t rec_base = peak + u16(peak+0x10) + u16(peak+0x22) + 1;
  const uint8_t expected_flag[3] = { 0xD8, 0xD8, 0x10 };  //peaks 0 and 1 share a ROI
  for( size_t i = 0; i < 3; ++i )
  {
    const size_t r = rec_base + i*recSize;
    BOOST_CHECK_EQUAL( int(d[r + 0x29]), int(expected_flag[i]) );
    BOOST_CHECK( memcmp( &d[r + 0x34], &d[r + 0x8C], 4 ) == 0 );  //Area, twice
    BOOST_CHECK( memcmp( &d[r + 0x84], &d[r + 0x90], 4 ) == 0 );  //AreaUncertainty, twice
    BOOST_CHECK( memcmp( &d[r + 0x98], "PANOLIN1S", 9 ) == 0 );
  }

  // And no DISP block when there are no peaks to describe.
  CAMInputOutput::CnfGenieExtras no_peaks;

  stringstream ss2;
  BOOST_REQUIRE( spec.write_cnf( ss2, {}, {}, &no_peaks ) );
  const string d2 = ss2.str();
  bool found = false;
  for( size_t i = 0; i < 28; ++i )
  {
    uint32_t id;
    memcpy( &id, &d2[0x70 + i*0x30], 4 );
    found |= (id == 0x12004);
  }
  BOOST_CHECK( !found );
}//BOOST_AUTO_TEST_CASE( dispBlockListsPeakRegions )


/** Real Genie fills a dozen per-peak fields that are not simply the peak's fitted quantities, and
 stores several quantities twice - the centroid among them.  Our reader only ever looked at one
 copy of each, so a peak could round-trip through CAMIO with the other copy left zero, which is
 exactly the sort of thing that would leave GENIE reading a peak as sitting at channel 0.

 This pins every one of those fields to where a real Genie record has it, and checks a singlet's
 multiplet bytes come out byte-identical to the real cs137.CNF record's.
 */
BOOST_AUTO_TEST_CASE( peakRecordFillsEveryFieldGenieDoes )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 300.0f, 310.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  // Two peaks sharing a ROI, then a singlet.
  CAMInputOutput::CnfGenieExtras extras;
  for( int i = 0; i < 3; ++i )
  {
    CAMInputOutput::Peak p{};
    p.Energy = 600.0f + 20.0f*i;
    p.Centroid = p.Energy/3.0f;
    p.CentroidUncertainty = 0.15f;
    p.FullWidthAtHalfMaximum = 2.5f;
    p.Area = 12345.0f*(i+1);
    p.AreaUncertainty = 150.0f*(i+1);
    p.Continuum = 500.0f*(i+1);
    p.CriticalLevel = 40.0f + i;
    p.CountRate = p.Area/300.0f;
    p.CountRateUncertainty = 100.0f*p.AreaUncertainty/p.Area;
    p.Efficiency = 1.0E-3f*(i+1);
    p.EfficiencyUncertainty = 6.0E-5f*(i+1);
    p.Significance = 3.5f + i;
    p.BackgroundSigma = 22.0f - i;
    p.LeftChannel = (i < 2) ? 190 : 260;
    p.RightChannel = (i < 2) ? 220 : 290;
    extras.peaks.push_back( p );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );
  const string filedata = ss.str();
  const vector<uint8_t> data( begin(filedata), end(filedata) );

  const uint32_t peak_loc = find_block_location( data, 0x00012006 );
  BOOST_REQUIRE( peak_loc != 0 );

  uint16_t num_rec = 0, rec_size = 0, rec_offset = 0;
  memcpy( &num_rec, &data[peak_loc + 0x1E], sizeof(uint16_t) );
  memcpy( &rec_size, &data[peak_loc + 0x20], sizeof(uint16_t) );
  memcpy( &rec_offset, &data[peak_loc + 0x22], sizeof(uint16_t) );
  BOOST_REQUIRE_EQUAL( num_rec, extras.peaks.size() );

  // The live time the peaks were fit over, as a negative count of 100 ns ticks.
  int64_t peak_live_time = 0;
  memcpy( &peak_live_time, &data[peak_loc + 0x34], sizeof(int64_t) );
  BOOST_CHECK_EQUAL( peak_live_time, -3000000000LL );  //-300 s

  for( size_t i = 0; i < extras.peaks.size(); ++i )
  {
    const CAMInputOutput::Peak &w = extras.peaks[i];
    const size_t rec = peak_loc + 0x30 + rec_offset + i*rec_size + 1;  //+1 past the record marker

    // Quantities Genie stores twice; the second copy is what was previously left zero.
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x14), w.Centroid, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x14), read_cam_float(data, rec + 0x40), 0.001 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x8C), read_cam_float(data, rec + 0x34), 0.001 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x90), read_cam_float(data, rec + 0x84), 0.001 );

    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x20), w.Efficiency, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0xB9), w.Efficiency, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x38), w.EfficiencyUncertainty, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0xBD), w.EfficiencyUncertainty, 0.1 );

    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x60), w.Significance, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0x68), w.BackgroundSigma, 0.1 );
    BOOST_CHECK_CLOSE( read_cam_float(data, rec + 0xD1), w.CriticalLevel, 0.1 );

    // Never zero in a real file, whatever it means.
    BOOST_CHECK( read_cam_uint32(data, rec + 0x3C) != 0u );

    // Bytes 0x28-0x2A read as one longword per peak in real files: 0x0003D8nn for a peak sharing
    //  its ROI, 0x00001000 for one fitted alone.
    const bool multiplet = (i < 2);
    BOOST_CHECK_EQUAL( data[rec + 0x29], multiplet ? 0xD8 : 0x10 );
    BOOST_CHECK_EQUAL( data[rec + 0x2A], multiplet ? 0x03 : 0x00 );
    BOOST_CHECK_EQUAL( data[rec + 0x28], multiplet ? static_cast<uint8_t>(i) : uint8_t(0) );
  }

  // A singlet's multiplet bytes must match what a real Genie file has for its (singlet) peak.
  const string genie_name = SpecUtils::append_path( SpecUtils::append_path(g_test_file_dir,"CamLibrary"),
                                                    "cs137.CNF" );
  if( !SpecUtils::is_file(genie_name) )
  {
    BOOST_TEST_MESSAGE( "Skipping the cs137.CNF comparison - no " << genie_name );
    return;
  }

  const vector<uint8_t> genie = load_binary_file( genie_name );
  BOOST_REQUIRE( !genie.empty() );

  const uint32_t genie_peak_loc = find_block_location( genie, 0x00012006 );
  BOOST_REQUIRE( genie_peak_loc != 0 );
  uint16_t g_rec_size = 0, g_rec_offset = 0;
  memcpy( &g_rec_size, &genie[genie_peak_loc + 0x20], sizeof(uint16_t) );
  memcpy( &g_rec_offset, &genie[genie_peak_loc + 0x22], sizeof(uint16_t) );

  const size_t genie_rec = genie_peak_loc + 0x30 + g_rec_offset + 1;
  const size_t our_rec = peak_loc + 0x30 + rec_offset + 2*rec_size + 1;  //our singlet
  for( size_t off = 0x28; off <= 0x2B; ++off )
    BOOST_CHECK_MESSAGE( data[our_rec + off] == genie[genie_rec + off],
        "Singlet byte 0x" << std::hex << off << std::dec << ": wrote 0x"
        << std::hex << int(data[our_rec + off]) << ", Genie has 0x"
        << int(genie[genie_rec + off]) << std::dec );

  // Genie's own record has all of these non-zero, which is what made them worth writing.
  for( const size_t off : { size_t(0x14), size_t(0x3C), size_t(0x60), size_t(0x68), size_t(0xD1) } )
    BOOST_CHECK_MESSAGE( read_cam_uint32(genie, genie_rec + off) != 0u,
        "Real Genie peak record has nothing at 0x" << std::hex << off << std::dec );
}//BOOST_AUTO_TEST_CASE( peakRecordFillsEveryFieldGenieDoes )


/** Which record field feeds which column of GENIE's peak report, read off the report GENIE itself
 produces for the Ba-133 test file.

 Both were surprises.  "Peak centroid" comes from 0x14, NOT the 0x40 we had been treating as the
 centroid - peaks 2 and 3 settle it, since the report gives 58.83 and 62.14 where 0x40 holds 58.92
 and 62.23.  A file written without 0x14 has every peak reported at channel zero, which is exactly
 what InterSpec used to produce.  And 0x60 is "Peak significance", not a chi-square.
 */
BOOST_AUTO_TEST_CASE( peakReportColumnsComeFromKnownFields )
{
  set_data_dir();

  const string filename = SpecUtils::append_path( SpecUtils::append_path(g_test_file_dir,"CamLibrary"),
                                                  "Ba-133.cnf" );
  if( !SpecUtils::is_file(filename) )
  {
    BOOST_TEST_MESSAGE( "Skipping peakReportColumnsComeFromKnownFields - no " << filename );
    return;
  }

  const vector<uint8_t> genie = load_binary_file( filename );
  const uint32_t peak_loc = find_block_location( genie, 0x00012006 );
  BOOST_REQUIRE( peak_loc != 0 );

  uint16_t rec_size = 0, rec_offset = 0;
  memcpy( &rec_size, &genie[peak_loc + 0x20], sizeof(uint16_t) );
  memcpy( &rec_offset, &genie[peak_loc + 0x22], sizeof(uint16_t) );

  // Straight off GENIE's report for this file.
  const vector<float> reported_centroid{ 12.01f, 58.83f, 62.14f, 86.54f };
  const vector<float> reported_significance{ 4.27f, 3.79f, 3.17f, 26.79f, 15.56f };

  for( size_t i = 0; i < reported_centroid.size(); ++i )
  {
    const size_t rec = peak_loc + 0x30 + rec_offset + i*rec_size + 1;
    BOOST_CHECK_CLOSE( read_cam_float(genie, rec + 0x14), reported_centroid[i], 0.05 );
  }

  for( size_t i = 0; i < reported_significance.size(); ++i )
  {
    const size_t rec = peak_loc + 0x30 + rec_offset + i*rec_size + 1;
    BOOST_CHECK_CLOSE( read_cam_float(genie, rec + 0x60), reported_significance[i], 0.05 );
  }

  // ...and 0x40 is NOT what gets reported, for the two peaks that can tell the difference.
  for( const size_t i : { size_t(1), size_t(2) } )
  {
    const size_t rec = peak_loc + 0x30 + rec_offset + i*rec_size + 1;
    BOOST_CHECK_MESSAGE( std::fabs( read_cam_float(genie, rec + 0x40) - reported_centroid[i] ) > 0.05f,
        "Peak " << i << ": 0x40 holds " << read_cam_float(genie, rec + 0x40)
        << ", which would have matched the reported " << reported_centroid[i]
        << " - this test can no longer tell the two fields apart" );
  }

  // Significance is not Area/AreaUncertainty, which is what we write in its place.
  {
    const size_t rec = peak_loc + 0x30 + rec_offset + 1*rec_size + 1;
    const float ratio = read_cam_float(genie, rec + 0x34) / read_cam_float(genie, rec + 0x84);
    BOOST_CHECK_MESSAGE( std::fabs(ratio - reported_significance[1]) > 1.0f,
        "Peak 1: Area/AreaUncertainty is " << ratio << " against a reported significance of "
        << reported_significance[1] << "; if these now agree, Genie's definition can be written" );
  }
}//BOOST_AUTO_TEST_CASE( peakReportColumnsComeFromKnownFields )


/** Every Genie file available has only singlet and doublet ROIs, so a 3+ peak ROI is an
 extrapolation: the DISP record's peak count is a byte, and the PEAK records' multiplet flag is
 "alone or not".  This just pins down that a triplet does not get truncated, split, or counted as
 a doublet.
 */
BOOST_AUTO_TEST_CASE( multiPeakRoiHandledForMoreThanTwoPeaks )
{
  set_data_dir();

  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  // Five peaks in one ROI, then two in another, then a singlet.
  const int roi[8][2] = { {200,260}, {200,260}, {200,260}, {200,260}, {200,260},
                          {400,430}, {400,430}, {600,620} };
  CAMInputOutput::CnfGenieExtras extras;
  for( size_t i = 0; i < 8; ++i )
  {
    CAMInputOutput::Peak p{};
    p.Energy = 200.0f + 40.0f*i;
    p.Centroid = p.Energy/3.0f;
    p.FullWidthAtHalfMaximum = 2.0f;
    p.Area = 500.0f*(i+1);
    p.AreaUncertainty = 30.0f;
    p.CountRate = p.Area/100.0f;
    p.LeftChannel = roi[i][0];
    p.RightChannel = roi[i][1];
    extras.peaks.push_back( p );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );
  const string filedata = ss.str();
  const vector<uint8_t> d( begin(filedata), end(filedata) );

  const auto u16 = [&d]( const size_t o ) -> uint16_t { uint16_t v; memcpy(&v,&d[o],2); return v; };
  const auto block_at = [&d]( const uint32_t want ) -> size_t {
    for( size_t i = 0; i < 28; ++i )
    {
      uint32_t id;
      memcpy( &id, &d[0x70 + i*0x30], 4 );
      if( id == want )
      {
        memcpy( &id, &d[0x70 + i*0x30 + 0x0A], 4 );
        return id;
      }
    }
    return 0;
  };

  const size_t disp = block_at( 0x12004 ), peak = block_at( 0x12006 );
  BOOST_REQUIRE( disp && peak );

  BOOST_CHECK_EQUAL( u16(peak+0x1E), 8 );  //all eight peaks are written
  BOOST_REQUIRE_EQUAL( u16(disp+0x1E), 3 );  //in three regions

  const size_t drec = disp + u16(disp+0x10) + u16(disp+0x22);
  const int expect_counts[3] = { 5, 2, 1 };
  const int expect_left[3] = { 200, 400, 600 };
  const int expect_right[3] = { 260, 430, 620 };
  for( size_t i = 0; i < 3; ++i )
  {
    BOOST_CHECK_EQUAL( int(d[drec + i*0x10 + 0x03]), expect_counts[i] );
    BOOST_CHECK_EQUAL( u16(drec + i*0x10 + 0x04), expect_left[i] );
    BOOST_CHECK_EQUAL( u16(drec + i*0x10 + 0x06), expect_right[i] );
  }

  // Every peak in a shared ROI is flagged as a multiplet member, however many share it.
  const uint16_t recSize = u16( peak + 0x20 );
  const size_t prec = peak + u16(peak+0x10) + u16(peak+0x22) + 1;
  for( size_t i = 0; i < 8; ++i )
  {
    const uint8_t expected = (i < 7) ? 0xD8 : 0x10;
    BOOST_CHECK_MESSAGE( d[prec + i*recSize + 0x29] == expected,
        "Peak " << i << " multiplet flag is 0x" << std::hex << int(d[prec + i*recSize + 0x29])
        << ", expected 0x" << int(expected) << std::dec );
  }

  // And the peaks still round-trip.
  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( d ) );
  const vector<CAMInputOutput::Peak> read_back = cam.GetPeaks();
  BOOST_REQUIRE_EQUAL( read_back.size(), 8 );
  for( size_t i = 0; i < 8; ++i )
  {
    BOOST_CHECK_EQUAL( read_back[i].LeftChannel, roi[i][0] );
    BOOST_CHECK_EQUAL( read_back[i].RightChannel, roi[i][1] );
  }
}//BOOST_AUTO_TEST_CASE( multiPeakRoiHandledForMoreThanTwoPeaks )


/** `Nuclide::HalfLife` is in `HalfLifeUnit`, not seconds, so what `GetNuclides()` hands out must
 be feedable straight back into `AddNuclide()`.  Two bugs used to break that: the writer compared
 the unit string without trimming Genie's trailing space, so every nuclide from every real file was
 rejected outright; and once past that, it computed the seconds conversion and then wrote the
 unconverted value, storing Cs-137's half-life as 30 seconds rather than 30 years.
 */
BOOST_AUTO_TEST_CASE( nuclideHalfLifeRoundTrips )
{
  set_data_dir();

  const string filename = SpecUtils::append_path( g_test_file_dir, "CamLibrary/Ba-133.cnf" );
  vector<uint8_t> filedata;
  {
    ifstream f( filename.c_str(), ios::binary );
    BOOST_REQUIRE_MESSAGE( f.is_open(), "Failed to open " << filename );
    filedata.assign( (istreambuf_iterator<char>(f)), istreambuf_iterator<char>() );
  }

  CAMInputOutput::CAMIO reader;
  BOOST_REQUIRE_NO_THROW( reader.ReadFile( filedata ) );

  const vector<CAMInputOutput::Nuclide> nucs = reader.GetNuclides();
  const vector<CAMInputOutput::Line> lines = reader.GetLines();
  BOOST_REQUIRE_EQUAL( nucs.size(), 30 );
  BOOST_REQUIRE( !lines.empty() );

  // Genie pads the unit out with a space; that is exactly what used to be rejected.
  BOOST_CHECK( nucs[0].HalfLifeUnit.size() > 1 );

  CAMInputOutput::CAMIO writer;
  for( const CAMInputOutput::Line &l : lines )
    writer.AddLine( l );
  for( const CAMInputOutput::Nuclide &n : nucs )
    BOOST_REQUIRE_NO_THROW( writer.AddNuclide( n ) );

  vector<uint8_t> written;
  BOOST_REQUIRE_NO_THROW( written = writer.CreateCAMFile() );

  CAMInputOutput::CAMIO rereader;
  BOOST_REQUIRE_NO_THROW( rereader.ReadFile( written ) );
  const vector<CAMInputOutput::Nuclide> read_back = rereader.GetNuclides();
  BOOST_REQUIRE_EQUAL( read_back.size(), nucs.size() );

  for( size_t i = 0; i < nucs.size(); ++i )
  {
    if( nucs[i].HalfLife <= 0.0f )
      continue;

    // A unit-conversion slip shows up as a ratio of exactly 31557600, 86400, 3600 or 60 - so
    //  compare the value, not just that it is finite.
    BOOST_CHECK_MESSAGE( fabs(read_back[i].HalfLife/nucs[i].HalfLife - 1.0f) < 1.0e-4f,
        nucs[i].Name << ": half-life went in as " << nucs[i].HalfLife << " \""
        << nucs[i].HalfLifeUnit << "\" and came back as " << read_back[i].HalfLife );
  }
}//BOOST_AUTO_TEST_CASE( nuclideHalfLifeRoundTrips )


/** `GetLines()`/`GetNuclides()` must be idempotent.  `GetNuclides()` populates the line list
 internally, so a later `GetLines()` used to append a second copy - which silently doubled what a
 caller then wrote, and left the nuclide records referencing indices into a list twice the size
 they were built against.
 */
BOOST_AUTO_TEST_CASE( repeatedAccessorsDoNotAccumulate )
{
  set_data_dir();

  const string filename = SpecUtils::append_path( g_test_file_dir, "CamLibrary/ExampleMultiNuclide.nlb" );
  vector<uint8_t> filedata;
  {
    ifstream f( filename.c_str(), ios::binary );
    BOOST_REQUIRE_MESSAGE( f.is_open(), "Failed to open " << filename );
    filedata.assign( (istreambuf_iterator<char>(f)), istreambuf_iterator<char>() );
  }

  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( filedata ) );

  // Nuclides first, so the internal `GetLines()` call happens before the explicit one.
  const size_t num_nucs = cam.GetNuclides().size();
  const size_t num_lines = cam.GetLines().size();
  BOOST_CHECK_EQUAL( num_nucs, 11 );
  BOOST_CHECK_EQUAL( num_lines, 153 );

  BOOST_CHECK_EQUAL( cam.GetLines().size(), num_lines );
  BOOST_CHECK_EQUAL( cam.GetNuclides().size(), num_nucs );
  BOOST_CHECK_EQUAL( cam.GetLines().size(), num_lines );

  // And the whole lot round-trips - this file is what exposed the doubling, because its 153 lines
  //  become three NLINES blocks when doubled instead of two.
  CAMInputOutput::CAMIO writer;
  for( const CAMInputOutput::Line &l : cam.GetLines() )
    writer.AddLine( l );
  for( const CAMInputOutput::Nuclide &n : cam.GetNuclides() )
    BOOST_REQUIRE_NO_THROW( writer.AddNuclide( n ) );

  vector<uint8_t> written;
  BOOST_REQUIRE_NO_THROW( written = writer.CreateCAMFile() );

  CAMInputOutput::CAMIO rereader;
  BOOST_REQUIRE_NO_THROW( rereader.ReadFile( written ) );
  BOOST_CHECK_EQUAL( rereader.GetNuclides().size(), num_nucs );
  BOOST_CHECK_EQUAL( rereader.GetLines().size(), num_lines );
}//BOOST_AUTO_TEST_CASE( repeatedAccessorsDoNotAccumulate )


/** ENGCAL holds four floats; more than that used to run into the "keV" units string and beyond. */
BOOST_AUTO_TEST_CASE( tooManyEnergyCalCoefficientsDoNotCorruptAcqp )
{
  set_data_dir();

  const auto write_with = []( const vector<float> &coefs ) -> vector<uint8_t> {
    CAMInputOutput::CAMIO cam;
    cam.AddEnergyCalibration( coefs );
    cam.AddSpectrum( vector<uint32_t>( 128, 5 ) );
    return cam.CreateCAMFile();
  };

  const vector<float> four = { 1.0f, 3.0f, 0.001f, 0.0f };
  vector<float> ten = four;
  while( ten.size() < 10 )
    ten.push_back( 9.0f );

  const vector<uint8_t> a = write_with( four );
  const vector<uint8_t> b = write_with( ten );

  // Assert on the units string, NOT on the coefficients that come back: `GetEnergyCalibration()`
  //  only ever reads the four at 0x32E, which the overflow does not touch, so a coefficient
  //  comparison passes whether or not the bug is present.  The 7th coefficient lands on the "keV"
  //  string at 0x346 (0x32E + 6*4), and that is the damage that is actually observable.
  const auto count_kev = []( const vector<uint8_t> &d ) -> size_t {
    size_t n = 0;
    for( size_t i = 0; (i + 3) <= d.size(); ++i )
      n += (memcmp( &d[i], "keV", 3 ) == 0);
    return n;
  };

  BOOST_CHECK_MESSAGE( count_kev(a) > 0, "Baseline file has no \"keV\" units string at all" );
  BOOST_CHECK_MESSAGE( count_kev(b) == count_kev(a),
      "Passing " << ten.size() << " energy calibration coefficients overwrote the \"keV\" units"
      " string: " << count_kev(a) << " occurrence(s) with " << four.size() << " coefficients, "
      << count_kev(b) << " with " << ten.size() );

  CAMInputOutput::CAMIO ca, cb;
  BOOST_REQUIRE_NO_THROW( ca.ReadFile( a ) );
  BOOST_REQUIRE_NO_THROW( cb.ReadFile( b ) );
  BOOST_CHECK_EQUAL( ca.GetEnergyCalibration().size(), cb.GetEnergyCalibration().size() );
}//BOOST_AUTO_TEST_CASE( tooManyEnergyCalCoefficientsDoNotCorruptAcqp )


BOOST_AUTO_TEST_CASE( realGenieFileFormatAnchors )
{
  set_data_dir();

  // Ba-133.cnf is a real Genie 2000 written CNF, and is the anchor for essentially every
  //  reverse-engineered layout this code depends on: it has multi-block NUCL *and* NLINES chains,
  //  a populated GEOM (efficiency) block, and a populated PEAK block.  If any of these assertions
  //  break, the writer's idea of the format has drifted from a real file's.
  const string filename = SpecUtils::append_path( g_test_file_dir, "CamLibrary/Ba-133.cnf" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file(filename), "Missing test file: " << filename );

  vector<char> filedata;
  SpecUtils::load_file_data( filename.c_str(), filedata );
  BOOST_REQUIRE( !filedata.empty() );
  if( filedata.back() == '\0' )
    filedata.pop_back();
  const vector<uint8_t> data( begin(filedata), end(filedata) );

  CAMInputOutput::CAMIO cam;
  BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );

  // --- Nuclide library: abundances are a PERCENT, not a fraction ---------------------------
  //  (Ba133's 30.97 keV Kalpha x-ray group is ~64%; a fraction-based file would hold 0.64.)
  const vector<CAMInputOutput::Line> lines = cam.GetLines();
  const vector<CAMInputOutput::Nuclide> nuclides = cam.GetNuclides();
  BOOST_CHECK_EQUAL( nuclides.size(), 30u );
  BOOST_CHECK_EQUAL( lines.size(), 175u );

  float max_abundance = 0.0f;
  for( const CAMInputOutput::Line &l : lines )
    max_abundance = std::max( max_abundance, l.Abundance );
  BOOST_CHECK_MESSAGE( max_abundance > 10.0f,
      "Largest line abundance in a real Genie library is " << max_abundance
      << "; abundances are percents, so this should be well above 10" );

  // --- Efficiency (GEOM) block ---------------------------------------------------------------
  const vector<CAMInputOutput::EfficiencyPoint> eff = cam.GetEfficiencyPoints();
  BOOST_REQUIRE_EQUAL( eff.size(), 19u );
  BOOST_CHECK( cam.GetEfficiencyModel() == CAMInputOutput::CAMIO::EfficiencyModel::INTERPOL );
  BOOST_CHECK_CLOSE( eff[0].Energy, 20.0f, 0.1 );
  BOOST_CHECK_CLOSE( eff[0].Efficiency, 7.63589e-4f, 0.5 );
  BOOST_CHECK_CLOSE( eff[0].EfficiencyUncertainty, 9.16307e-5f, 0.5 );

  // --- Peaks ---------------------------------------------------------------------------------
  const vector<CAMInputOutput::Peak> peaks = cam.GetPeaks();
  BOOST_REQUIRE_EQUAL( peaks.size(), 23u );

  //  The strongest single check on the peak record layout: the count-rate uncertainty field is a
  //  RELATIVE PERCENT, so it must equal 100*AreaUncertainty/Area for every peak.
  for( const CAMInputOutput::Peak &p : peaks )
  {
    if( p.Area <= 0.0f )
      continue;
    const float expected = 100.0f * p.AreaUncertainty / p.Area;
    BOOST_CHECK_MESSAGE( std::fabs(p.CountRateUncertainty - expected) < 0.01f*expected,
        "Peak at " << p.Energy << " keV: CountRateUncertainty " << p.CountRateUncertainty
        << " is not 100*areaUnc/area (" << expected << ")" );
  }

  //  ...and 1000 is the "no low tail" sentinel, with real tails taking other values.
  bool saw_no_tail = false, saw_real_tail = false;
  for( const CAMInputOutput::Peak &p : peaks )
  {
    saw_no_tail = saw_no_tail || (std::fabs(p.LowTail - CAMInputOutput::Peak::sm_no_low_tail) < 0.01f);
    saw_real_tail = saw_real_tail || ((p.LowTail > 0.0f)
                        && (std::fabs(p.LowTail - CAMInputOutput::Peak::sm_no_low_tail) > 1.0f));
  }
  BOOST_CHECK( saw_no_tail );
  BOOST_CHECK( saw_real_tail );

  //  FWHM is in keV, not channels.  This is the *measured* width from the peak fit, so it only
  //  tracks the file's `FWHM = A0 + A1*sqrt(E)` shape calibration for peaks with enough counts to
  //  determine a width - weak peaks carry a lot of noise (and unresolved x-ray multiplets are
  //  wider than a single line).  Compare on strong peaks only, and check the aggregate rather
  //  than each peak: in channels these values would be off by ~1/gain (about 3x here).
  const vector<float> shape = cam.GetShapeCalibration();
  BOOST_REQUIRE( shape.size() >= 2 );

  double sum_rel_err = 0.0;
  size_t num_strong = 0;
  float lowest_e_fwhm = 0.0f, highest_e_fwhm = 0.0f, lowest_e = 1.0e9f, highest_e = 0.0f;
  for( const CAMInputOutput::Peak &p : peaks )
  {
    if( (p.Energy < 50.0f) || (p.Area < 200.0f) || (p.FullWidthAtHalfMaximum <= 0.0f) )
      continue;

    const float predicted = shape[0] + shape[1]*std::sqrt(p.Energy);
    sum_rel_err += std::fabs( p.FullWidthAtHalfMaximum - predicted ) / predicted;
    num_strong += 1;

    if( p.Energy < lowest_e ){ lowest_e = p.Energy; lowest_e_fwhm = p.FullWidthAtHalfMaximum; }
    if( p.Energy > highest_e ){ highest_e = p.Energy; highest_e_fwhm = p.FullWidthAtHalfMaximum; }
  }

  BOOST_REQUIRE_MESSAGE( num_strong >= 5, "Only " << num_strong << " strong peaks to check FWHM with" );

  const double mean_rel_err = sum_rel_err / num_strong;
  BOOST_CHECK_MESSAGE( mean_rel_err < 0.20,
      "Peak FWHM values are on average " << 100.0*mean_rel_err << "% away from the file's own shape"
      " calibration - the FWHM field may not be in keV" );

  BOOST_CHECK_MESSAGE( highest_e_fwhm > lowest_e_fwhm,
      "FWHM does not increase with energy (" << lowest_e_fwhm << " keV at " << lowest_e
      << " keV vs " << highest_e_fwhm << " keV at " << highest_e << " keV)" );

  // --- Multi-block chain links ---------------------------------------------------------------
  //  Both the NUCL and NLINES records span several blocks here, and each block points at the next
  //  one's directory slot PLUS 2 (byte 0x0E; 0x0F is a block-type flag, not a high byte).
  const auto u32 = [&data]( const size_t o ){ uint32_t v=0; memcpy(&v,&data[o],4); return v; };
  vector<uint32_t> ids;
  for( size_t i = 0; i < 40; ++i )
  {
    const size_t off = 0x70 + i*0x30;
    if( (off + 0x30) > data.size() )
      break;
    const uint32_t id = u32(off);
    if( id == 0 )
      break;
    ids.push_back( id );
  }

  size_t num_chained = 0;
  for( size_t i = 0; i < ids.size(); ++i )
  {
    if( (ids[i] != 0x00012007u) && (ids[i] != 0x00012008u) )  //NUCL, NLINES
      continue;

    const size_t off = 0x70 + i*0x30;
    BOOST_CHECK_MESSAGE( data[off + 0x0F] == 0x28,
        "Block " << i << " type flag at 0x0F is " << int(data[off+0x0F]) << ", expected 0x28" );

    const uint8_t link = data[off + 0x0E];
    if( link == 0 )
      continue;   //end of chain

    num_chained += 1;
    const size_t next_slot = static_cast<size_t>(link) - 2;
    BOOST_CHECK_MESSAGE( next_slot == (i + 1),
        "Block " << i << " chain link is " << int(link) << " -> slot " << next_slot
        << ", but the next block is slot " << (i + 1) );
    BOOST_REQUIRE( next_slot < ids.size() );
    BOOST_CHECK_EQUAL( ids[next_slot], ids[i] );
  }
  BOOST_CHECK_MESSAGE( num_chained >= 4,
      "Expected several chained NUCL/NLINES blocks in this file, found " << num_chained );
}//BOOST_AUTO_TEST_CASE( realGenieFileFormatAnchors )


BOOST_AUTO_TEST_CASE( lowTailMapsToGaussExpSkew )
{
  set_data_dir();

  // Genie's low tail and InterSpec's GaussExp skew are the same function:
  //    core:  exp(-0.5*u^2)                        for u >= -s
  //    tail:  exp(0.5*s^2 + s*u)                   for u <  -s
  //  with Genie's stored `T` equal to s*sigma.  Verify the two agree numerically, and that the
  //  conversion survives a write/read cycle.
  const double mean = 661.657, sigma = 1.2, skew = 1.75;   //s, in sigma
  for( const double x : { mean - 6.0*sigma, mean - 2.5*sigma, mean - sigma, mean, mean + 2.0*sigma } )
  {
    const double u = (x - mean)/sigma;
    const double T = skew*sigma;
    const double genie = (u >= -T/sigma) ? std::exp(-0.5*u*u)
                                         : std::exp(0.5*(T/sigma)*(T/sigma) + (T/sigma)*u);
    const double interspec_unnormed = (u >= -skew) ? std::exp(-0.5*u*u)
                                                   : std::exp(0.5*skew*skew + skew*u);
    BOOST_CHECK_CLOSE( genie, interspec_unnormed, 1.0E-6 );
  }

  // A "no tail" T must not be turned into a skew.
  double lower_val, upper_val, start_val, step_size;
  BOOST_REQUIRE( PeakDef::skew_parameter_range( PeakDef::SkewType::GaussExp,
                        PeakDef::CoefficientType::SkewPar0,
                        lower_val, upper_val, start_val, step_size ) );
  const double no_tail_skew = CAMInputOutput::Peak::sm_no_low_tail / sigma;
  BOOST_CHECK_MESSAGE( no_tail_skew > upper_val,
      "The no-tail sentinel converts to a skew of " << no_tail_skew
      << ", which is inside InterSpec's accepted range (" << lower_val << " to " << upper_val
      << ") - it would be imported as a real tail" );

  // ...and a real tail is in range, so it will be.
  const double real_skew = (skew*sigma) / sigma;
  BOOST_CHECK( (real_skew >= lower_val) && (real_skew <= upper_val) );
}//BOOST_AUTO_TEST_CASE( lowTailMapsToGaussExpSkew )


BOOST_AUTO_TEST_CASE( lowTailCalibrationRoundTrips )
{
  set_data_dir();

  // Genie's shape calibration carries a low-tail curve T(E) = B2 + B3*E in the third and fourth
  //  coefficients, right after the FWHM ones - verify we write both curves without disturbing
  //  each other, and that "no tail" leaves the tail coefficients zero.
  SpecUtils::SpecFile spec;
  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 1024, 10.0f ), 100.0f, 110.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 1024, {0.0f, 3.0f}, {} );
  m->set_energy_calibration( cal );
  spec.add_measurement( m, true );

  const auto write_and_read = []( SpecUtils::SpecFile &spec_in,
                                  const CAMInputOutput::CnfGenieExtras &extras_in ) -> vector<float> {
    stringstream ss;
    BOOST_REQUIRE( spec_in.write_cnf( ss, {}, {}, &extras_in ) );
    const string filedata = ss.str();
    const vector<uint8_t> data( begin(filedata), end(filedata) );
    CAMInputOutput::CAMIO cam;
    cam.ReadFile( data );
    return cam.GetShapeCalibration();
  };

  CAMInputOutput::CnfGenieExtras extras;
  extras.shape_cal.set( 1.25f, 0.0375f );
  extras.low_tail_cal.set( 0.85f, 0.0012f );

  const vector<float> with_tail = write_and_read( spec, extras );
  BOOST_REQUIRE( with_tail.size() >= 4 );
  BOOST_CHECK_CLOSE( with_tail[0], 1.25f, 0.5 );
  BOOST_CHECK_CLOSE( with_tail[1], 0.0375f, 0.5 );
  BOOST_CHECK_CLOSE( with_tail[2], 0.85f, 0.5 );
  BOOST_CHECK_CLOSE( with_tail[3], 0.0012f, 0.5 );

  extras.low_tail_cal.reset();
  const vector<float> no_tail = write_and_read( spec, extras );
  BOOST_REQUIRE( no_tail.size() >= 4 );
  BOOST_CHECK_CLOSE( no_tail[0], 1.25f, 0.5 );
  BOOST_CHECK_CLOSE( no_tail[1], 0.0375f, 0.5 );
  BOOST_CHECK_SMALL( no_tail[2], 1.0E-6f );
  BOOST_CHECK_SMALL( no_tail[3], 1.0E-6f );

  // The real Genie files available have no tail, and store exactly that.
  const string filename = SpecUtils::append_path( g_test_file_dir, "CamLibrary/Ba-133.cnf" );
  if( SpecUtils::is_file(filename) )
  {
    vector<char> filedata;
    SpecUtils::load_file_data( filename.c_str(), filedata );
    if( !filedata.empty() && (filedata.back() == '\0') )
      filedata.pop_back();
    const vector<uint8_t> data( begin(filedata), end(filedata) );
    CAMInputOutput::CAMIO cam;
    BOOST_REQUIRE_NO_THROW( cam.ReadFile( data ) );
    const vector<float> shape = cam.GetShapeCalibration();
    BOOST_REQUIRE( shape.size() >= 4 );
    BOOST_CHECK_SMALL( shape[2], 1.0E-6f );
    BOOST_CHECK_SMALL( shape[3], 1.0E-6f );
  }
}//BOOST_AUTO_TEST_CASE( lowTailCalibrationRoundTrips )


// The low-tail values of the shape calibration used to be read as more terms of the FWHM
BOOST_AUTO_TEST_CASE( lowTailCalibrationIsNotFwhm )
{
  set_data_dir();

  auto m = make_shared<SpecUtils::Measurement>();
  m->set_gamma_counts( make_shared<vector<float>>( 4096, 10.0f ), 300.0f, 300.0f );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( 4096, {0.0f, 0.7f}, {} );
  m->set_energy_calibration( cal );
  SpecMeas meas;
  meas.add_measurement( m, true );

  CAMInputOutput::CnfGenieExtras extras;
  extras.shape_cal.set( 1.0f, 0.035f );
  extras.eff_model = CAMInputOutput::CAMIO::EfficiencyModel::DUAL;
  for( const pair<float,float> &energy_eff : vector<pair<float,float>>{ {60,0.02f}, {122,0.04f}, {344,0.02f}, {662,0.012f}, {1332,0.007f} } )
  {
    CAMInputOutput::EfficiencyPoint point;
    point.Index = static_cast<int>( extras.eff_points.size() );
    point.Energy = energy_eff.first;
    point.Efficiency = energy_eff.second;
    point.EfficiencyUncertainty = 0.05f*energy_eff.second;
    extras.eff_points.push_back( point );
  }

  for( const pair<float,float> &tail : vector<pair<float,float>>{ {0.0f, 0.0f}, {0.85f, 0.0012f}, {0.85f, 0.0f} } )
  {
    BOOST_TEST_CONTEXT( "Low tail {" << tail.first << ", " << tail.second << "}" )
    {
      extras.low_tail_cal.set( tail.first, tail.second );
      stringstream strm;
      BOOST_REQUIRE( meas.write_cnf( strm, {}, {}, &extras ) );

      SpecMeas read;
      BOOST_REQUIRE( read.load_from_cnf( strm ) );
      const shared_ptr<const DetectorPeakResponse> det = read.detector();
      BOOST_REQUIRE( det && det->hasResolutionInfo() );
      for( const float energy : { 122.0f, 661.7f, 2614.5f } )
        BOOST_CHECK_CLOSE( det->peakResolutionFWHM( energy ), 1.0f + 0.035f*std::sqrt(energy), 0.5 );
    }
  }//for( loop over low tails )
}//BOOST_AUTO_TEST_CASE( lowTailCalibrationIsNotFwhm )


/** Writes the set of CNF variants used to work out, in real GENIE, which of the PEAK-record
 fields it actually keys on - none of which can be settled here, since GENIE is not available to
 the test suite.

 Set `INTERSPEC_GENIE_TEST_DIR` to a directory to produce them; the case is skipped otherwise, so
 a normal test run writes nothing.  `README.txt` in that directory says what each file is and what
 opening it in GENIE tells you.
 */
BOOST_AUTO_TEST_CASE( writeGenieTestFiles )
{
  set_data_dir();

  const char * const outdir_env = getenv( "INTERSPEC_GENIE_TEST_DIR" );
  if( !outdir_env || !outdir_env[0] )
  {
    BOOST_TEST_MESSAGE( "Skipping writeGenieTestFiles - set INTERSPEC_GENIE_TEST_DIR to produce them" );
    return;
  }

  const string outdir = outdir_env;
  if( !SpecUtils::is_directory(outdir) )
    BOOST_REQUIRE_MESSAGE( SpecUtils::create_directory(outdir) == 1,
                           "Could not create " << outdir );

  // A gain of exactly 1 keV/channel, so channel number and energy are interchangeable everywhere
  //  below - including in the ROI ranges quoted in the README.
  const size_t num_channels = 2048;
  const float live_time = 3600.0f, real_time = 3660.0f;

  struct TestPeak { float energy; float area; int left; int right; };
  // The 850-915 ROI is deliberately the same one the real cs137.CNF peak occupies, so the grafted
  //  file below lands its peak on an actual peak in this spectrum.
  const vector<TestPeak> test_peaks{
    { 186.0f,  40000.0f,  176,  196 },
    { 300.0f,  60000.0f,  289,  311 },
    { 609.0f,  50000.0f,  597,  632 },   //\ doublet sharing one ROI
    { 620.0f,  30000.0f,  597,  632 },   ///
    { 882.0f, 120000.0f,  850,  915 },
    { 1460.8f, 25000.0f, 1440, 1481 },
  };

  const auto fwhm_at = []( const float energy ) -> float {
    return s_test_hpge_fwhm.first + s_test_hpge_fwhm.second*std::sqrt( std::max(energy,1.0f) );
  };

  // Synthesize something GENIE can actually display: a falling continuum with Gaussians on it.
  auto counts = make_shared<vector<float>>( num_channels, 0.0f );
  for( size_t ch = 0; ch < num_channels; ++ch )
  {
    const double energy = static_cast<double>(ch) + 0.5;
    (*counts)[ch] = static_cast<float>( 300.0 + 4000.0*std::exp( -energy/400.0 ) );
  }

  for( const TestPeak &tp : test_peaks )
  {
    const double sigma = fwhm_at( tp.energy ) / 2.35482;
    for( size_t ch = 0; ch < num_channels; ++ch )
    {
      const double u = (static_cast<double>(ch) + 0.5 - tp.energy) / sigma;
      if( std::fabs(u) > 6.0 )
        continue;
      (*counts)[ch] += static_cast<float>( tp.area * std::exp(-0.5*u*u) / (sigma*std::sqrt(2.0*M_PI)) );
    }
  }

  SpecUtils::SpecFile spec;
  auto meas = make_shared<SpecUtils::Measurement>();
  meas->set_gamma_counts( counts, live_time, real_time );
  auto cal = make_shared<SpecUtils::EnergyCalibration>();
  cal->set_polynomial( num_channels, {0.0f, 1.0f}, {} );
  meas->set_energy_calibration( cal );
  meas->set_title( "InterSpec GENIE peak/efficiency test" );
  spec.add_measurement( meas, true );
  spec.set_detector_type( SpecUtils::DetectorType::DetectiveEx );

  // An efficiency curve to go with them, so the same files also answer the "why is only
  //  Interpolated offered" question; the peaks pick up its value at their energies.  These are the
  //  coefficients of the curve the real Ba-133.cnf holds, used as a fixed-geometry (i.e. already
  //  absolute) efficiency, so the values written are the ones a real Genie calibration has.
  auto drf = make_shared<DetectorPeakResponse>( "GenieTestDRF", "Test DRF" );
  const vector<float> eff_coefs{ -19.7637f, 4.38437f, 1.15187f, -0.604264f, 0.077914f, -0.00330057f };
  drf->fromExpOfLogPowerSeries( eff_coefs, {}, 0.0, 7.0f, 1.0f /*coefficients are for keV*/,
                                20.0f, 2500.0f,
                                DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );
  const ExportSpecFileCAM::GenieEfficiencyResult efficiency
                    = ExportSpecFileCAM::convert_efficiency_to_genie( *drf, -1.0 );
  BOOST_REQUIRE_MESSAGE( efficiency.model == CAMInputOutput::CAMIO::EfficiencyModel::EMPIRICAL,
                         "The test efficiency curve should be written as a fitted model" );

  CAMInputOutput::CnfGenieExtras extras;
  extras.shape_cal.set( s_test_hpge_fwhm.first, s_test_hpge_fwhm.second );
  extras.eff_model = efficiency.model;
  extras.eff_points = efficiency.points;
  extras.eff_fit_coeffs = efficiency.fit_coeffs;
  extras.eff_fit_reference_energy = efficiency.fit_reference_energy;
  extras.eff_fit_chi_square = efficiency.fit_chi_square;
  extras.eff_detector_name = efficiency.detector_name;

  for( const TestPeak &tp : test_peaks )
  {
    CAMInputOutput::Peak p{};
    p.Energy = tp.energy;
    p.Centroid = tp.energy;             //1 keV/channel
    p.CentroidUncertainty = 0.02f;
    p.FullWidthAtHalfMaximum = fwhm_at( tp.energy );
    p.LowTail = CAMInputOutput::Peak::sm_no_low_tail;
    p.Area = tp.area;
    p.AreaUncertainty = std::sqrt( tp.area );
    p.Continuum = 300.0f * (tp.right - tp.left + 1);
    p.BackgroundSigma = std::sqrt( p.Continuum );
    p.CriticalLevel = 2.33f * p.BackgroundSigma;
    p.CountRate = p.Area / live_time;
    p.CountRateUncertainty = 100.0f * p.AreaUncertainty / p.Area;
    p.Significance = p.Area / p.AreaUncertainty;
    p.LeftChannel = tp.left;
    p.RightChannel = tp.right;

    const double eff = ExportSpecFileCAM::genie_efficiency_at( efficiency, tp.energy );
    p.Efficiency = static_cast<float>( eff );
    p.EfficiencyUncertainty
        = static_cast<float>( eff * ExportSpecFileCAM::genie_default_eff_uncertainty(tp.energy) );

    extras.peaks.push_back( p );
  }

  stringstream ss;
  BOOST_REQUIRE( spec.write_cnf( ss, {}, {}, &extras ) );
  const string base_str = ss.str();
  const vector<uint8_t> base( begin(base_str), end(base_str) );

  const uint32_t peak_loc = find_block_location( base, 0x00012006 );
  const uint32_t disp_loc = find_block_location( base, 0x00012004 );
  BOOST_REQUIRE( peak_loc && disp_loc );

  uint16_t rec_size = 0, rec_offset = 0;
  memcpy( &rec_size, &base[peak_loc + 0x20], sizeof(uint16_t) );
  memcpy( &rec_offset, &base[peak_loc + 0x22], sizeof(uint16_t) );

  const auto record_at = [rec_size,rec_offset,peak_loc]( const size_t i ) -> size_t {
    return peak_loc + 0x30 + rec_offset + i*rec_size + 1;
  };

  const auto zero_field = []( vector<uint8_t> &data, const size_t offset, const size_t len ){
    BOOST_REQUIRE( (offset + len) <= data.size() );
    std::fill( begin(data) + offset, begin(data) + offset + len, uint8_t(0) );
  };

  const auto write_file = [&outdir]( const string &name, const vector<uint8_t> &data ){
    const string path = SpecUtils::append_path( outdir, name );
    ofstream out( path.c_str(), ios::binary );
    BOOST_REQUIRE_MESSAGE( out.is_open(), "Could not open " << path );
    out.write( reinterpret_cast<const char *>(data.data()), data.size() );
    BOOST_TEST_MESSAGE( "Wrote " << path );
  };

  // ---- B: everything this branch knows how to write.
  write_file( "B_peaks_all_fields.cnf", base );

  // ---- A: what InterSpec wrote before this branch - the same file with the fields that were
  //         previously left zero put back to zero.
  vector<uint8_t> variant_a = base;
  zero_field( variant_a, peak_loc + 0x34, 8 );   //PEAK-block live time
  for( size_t i = 0; i < extras.peaks.size(); ++i )
  {
    const size_t rec = record_at( i );
    for( const size_t off : { size_t(0x14), size_t(0x20), size_t(0x38), size_t(0x3C),
                              size_t(0x60), size_t(0x68), size_t(0xB9), size_t(0xBD) } )
      zero_field( variant_a, rec + off, 4 );
    zero_field( variant_a, rec + 0x28, 1 );
    zero_field( variant_a, rec + 0x2A, 1 );
  }
  write_file( "A_peaks_previous.cnf", variant_a );

  // ---- C: A, plus only the duplicated centroid - the single most suspicious omission.
  vector<uint8_t> variant_c = variant_a;
  for( size_t i = 0; i < extras.peaks.size(); ++i )
  {
    const size_t rec = record_at( i );
    std::copy( begin(base) + rec + 0x14, begin(base) + rec + 0x18, begin(variant_c) + rec + 0x14 );
  }
  write_file( "C_peaks_centroid_only.cnf", variant_c );

  // ---- D/E/F need the real Genie file.
  const string genie_name = SpecUtils::append_path( SpecUtils::append_path(g_test_file_dir,"CamLibrary"),
                                                    "cs137.CNF" );
  if( !SpecUtils::is_file(genie_name) )
  {
    BOOST_TEST_MESSAGE( "No " << genie_name << " - skipping the grafted/knock-out files" );
    return;
  }

  const vector<uint8_t> genie = load_binary_file( genie_name );
  BOOST_REQUIRE( !genie.empty() );

  const uint32_t g_peak_loc = find_block_location( genie, 0x00012006 );
  const uint32_t g_disp_loc = find_block_location( genie, 0x00012004 );
  BOOST_REQUIRE( g_peak_loc && g_disp_loc );

  // ---- D: our file with Genie's own PEAK and DISP blocks dropped in whole.  Both blocks are the
  //         same size in every file (0x3000 and 0x0E00), so nothing has to move; only each block's
  //         own address, and the directory entry that mirrors its header, need fixing up.
  const auto graft = []( vector<uint8_t> &dest, const size_t dest_loc,
                         const vector<uint8_t> &src, const size_t src_loc, const size_t size ){
    BOOST_REQUIRE( (dest_loc + size) <= dest.size() );
    BOOST_REQUIRE( (src_loc + size) <= src.size() );
    std::copy( begin(src) + src_loc, begin(src) + src_loc + size, begin(dest) + dest_loc );

    const uint32_t address = static_cast<uint32_t>( dest_loc );
    memcpy( &dest[dest_loc + 0x0A], &address, sizeof(uint32_t) );

    // The directory entry is the block's own 0x30-byte header with bit 0x0400 cleared from the
    //  common flag; find the entry pointing at this block and refresh it.
    for( size_t i = 0; i < 28; ++i )
    {
      const size_t entry = 0x70 + i*0x30;
      uint32_t entry_loc = 0;
      memcpy( &entry_loc, &dest[entry + 0x0A], sizeof(uint32_t) );
      if( entry_loc != address )
        continue;

      std::copy( begin(dest) + dest_loc, begin(dest) + dest_loc + 0x30, begin(dest) + entry );
      uint16_t flag = 0;
      memcpy( &flag, &dest[dest_loc + 0x04], sizeof(uint16_t) );
      flag = static_cast<uint16_t>( flag & ~uint16_t(0x0400) );
      memcpy( &dest[entry + 0x04], &flag, sizeof(uint16_t) );
      return;
    }

    BOOST_FAIL( "No directory entry found for the grafted block" );
  };

  vector<uint8_t> variant_d = base;
  graft( variant_d, peak_loc, genie, g_peak_loc, 0x3000 );
  graft( variant_d, disp_loc, genie, g_disp_loc, 0x0E00 );
  write_file( "D_peaks_grafted_from_genie.cnf", variant_d );

  // ---- E and F: Genie's own file with one thing removed from its (single) peak record.
  uint16_t g_rec_offset = 0;
  memcpy( &g_rec_offset, &genie[g_peak_loc + 0x22], sizeof(uint16_t) );
  const size_t g_rec = g_peak_loc + 0x30 + g_rec_offset + 1;

  vector<uint8_t> variant_e = genie;
  zero_field( variant_e, g_rec + 0x14, 4 );
  write_file( "E_genie_cs137_minus_centroid.cnf", variant_e );

  vector<uint8_t> variant_f = genie;
  for( const size_t off : { size_t(0x3C), size_t(0x60), size_t(0x68) } )
    zero_field( variant_f, g_rec + off, 4 );
  write_file( "F_genie_cs137_minus_misc.cnf", variant_f );

  // ---- G/H: which efficiency models GENIE offers.  Writing the fitted curve got "Empirical"
  //  alongside "Interpolated", but Ba-133.cnf offers all four, and its GEOM record header has
  //  eight regions ours leaves empty: three name strings, a handful of scalars, and three numeric
  //  blobs (nine doubles at rec+298, six floats at rec+599, and what looks like a covariance
  //  matrix from rec+639).  These two files split that set in half.
  const string ba133_name = SpecUtils::append_path( SpecUtils::append_path(g_test_file_dir,"CamLibrary"),
                                                    "Ba-133.cnf" );
  if( !SpecUtils::is_file(ba133_name) )
  {
    BOOST_TEST_MESSAGE( "No " << ba133_name << " - skipping the efficiency-model files" );
  }else
  {
    const vector<uint8_t> ba133 = load_binary_file( ba133_name );
    const uint32_t ba_geom = find_block_location( ba133, 0x00012002 );
    const uint32_t our_geom = find_block_location( base, 0x00012002 );
    BOOST_REQUIRE( ba_geom && our_geom );

    // The record header, i.e. everything before the efficiency-point entries.
    const size_t geom_rec_offset = 32, hdr_len = 1202;  //CAMIO's sm_geom_rec_offset/ent_offset
    const size_t ba_rec = ba_geom + 0x30 + geom_rec_offset;
    const size_t our_rec = our_geom + 0x30 + geom_rec_offset;
    BOOST_REQUIRE( (ba_rec + hdr_len) <= ba133.size() );
    BOOST_REQUIRE( (our_rec + hdr_len) <= base.size() );

    // The test DRF *is* Ba-133's efficiency curve, so its stored coefficients, E0 and order are
    //  already the ones we write - grafting the header changes nothing about the curve itself.
    //  Only the model name has to be put back, so that stays the single variable under test.
    const size_t name_pos = our_geom + geom_rec_offset + 222;
    vector<uint8_t> variant_g = base;
    std::copy( begin(ba133) + ba_rec, begin(ba133) + ba_rec + hdr_len, begin(variant_g) + our_rec );
    std::copy( begin(base) + name_pos, begin(base) + name_pos + 32, begin(variant_g) + name_pos );
    write_file( "G_eff_ba133_header.cnf", variant_g );

    // H is the same, minus the three numeric blobs - so it carries only the name strings and the
    //  scalars.  G working and H not points at the blobs; both working points at the strings.
    const vector<pair<size_t,size_t>> blobs{ {298,72}, {599,24}, {639,92} };

    vector<uint8_t> variant_h = variant_g;
    for( const pair<size_t,size_t> &range : blobs )
      std::fill( begin(variant_h) + our_rec + range.first,
                 begin(variant_h) + our_rec + range.first + range.second, uint8_t(0) );
    write_file( "H_eff_names_and_scalars.cnf", variant_h );

    // (An "I" variant that wrote these pieces the way an implementation could was confirmed in
    //  real GENIE to offer Dual, so `CAMIO::WriteEfficiencyFit(...)` now writes them itself - which
    //  is why the base file above already carries them, and why there is no I here any more.)

    // ---- J/K/L: H plus one numeric blob each, to say which of the three GENIE wants for Linear.
    const char * const blob_names[3] = { "J_eff_blob298.cnf", "K_eff_blob599.cnf", "L_eff_blob639.cnf" };
    for( size_t b = 0; b < blobs.size(); ++b )
    {
      vector<uint8_t> variant = variant_h;
      std::copy( begin(ba133) + ba_rec + blobs[b].first,
                 begin(ba133) + ba_rec + blobs[b].first + blobs[b].second,
                 begin(variant) + our_rec + blobs[b].first );
      write_file( blob_names[b], variant );
    }
  }//if( we have Ba-133.cnf )

  const string readme =
    "CNF files for working out what GENIE needs before it will read peaks/ROIs.\n"
    "\n"
    "A-D are written by InterSpec.  The spectrum is 2048 channels at exactly 1 keV/channel, so\n"
    "channel number and energy are the same number throughout.  It has six peaks in five ROIs:\n"
    "  186 keV (ROI 176-196), 300 (289-311), 609 and 620 sharing one ROI (597-632),\n"
    "  882 (850-915), and 1460.8 (1440-1481).\n"
    "All four also carry an efficiency calibration: 20 points with real uncertainties, plus a\n"
    "fitted curve, so GENIE's efficiency dialog should offer Empirical/Dual/Linear and not just\n"
    "Interpolated.\n"
    "\n"
    "A_peaks_previous.cnf\n"
    "    What InterSpec wrote before this change: every per-peak field GENIE fills but we did\n"
    "    not is zeroed back out.  The baseline - expected to behave as it does today.\n"
    "\n"
    "B_peaks_all_fields.cnf\n"
    "    Everything filled in: the duplicated centroid (record offset 0x14), the efficiency and\n"
    "    its uncertainty (0x20/0x38, and their copies at 0xB9/0xBD), the fit chi-square (0x60),\n"
    "    the background sigma (0x68), the unknown longword at 0x3C, the multiplet bookkeeping\n"
    "    bytes (0x28/0x2A), and the live time in the PEAK block's common area (0x34).\n"
    "    If GENIE reads this one, the fix is complete.\n"
    "\n"
    "C_peaks_centroid_only.cnf\n"
    "    A, plus ONLY the duplicated centroid at 0x14.  GENIE stores the centroid twice and we\n"
    "    only ever wrote one copy, so if GENIE reads the other one every peak we wrote looked\n"
    "    like it sat at channel 0.  If C works, that was the whole problem.\n"
    "\n"
    "D_peaks_grafted_from_genie.cnf\n"
    "    Our file, but with GENIE's own PEAK and DISP blocks (from cs137.CNF) dropped in whole.\n"
    "    Its one peak is at channels 850-915, where this spectrum has its 882 keV peak.\n"
    "    Shows a peak/ROI  -> our file structure is fine and the problem is the record contents.\n"
    "    Shows nothing     -> the problem is above the block level (block directory, block\n"
    "                         order, or the ACQP generation our files use).\n"
    "\n"
    "E_genie_cs137_minus_centroid.cnf\n"
    "    GENIE's own cs137.CNF with ONLY the four bytes of the duplicated centroid (0x14)\n"
    "    zeroed.  Nothing else is touched.\n"
    "    Peak disappears -> proof that field is required.\n"
    "\n"
    "F_genie_cs137_minus_misc.cnf\n"
    "    GENIE's own cs137.CNF with ONLY 0x3C, 0x60 and 0x68 zeroed.\n"
    "    Peak disappears -> one of those three is required (E and F together then say which).\n"
    "    (Neither E nor F has any efficiency calibration - cs137.CNF's GEOM block is empty.)\n"
    "\n"
    "G through L were the efficiency-model bisection, kept for the record.  Results so far, all\n"
    "confirmed in real GENIE:\n"
    "  - Writing the fitted curve alone got Empirical alongside Interpolated.\n"
    "  - Adding the marks of a calibration GENIE performed (a flag byte, the fit chi-square, the\n"
    "    order repeated at three offsets, and the \"Gamma Efcal v2.2\" engine name) also got Dual.\n"
    "    That is now written by CAMIO itself, so B above should offer Empirical, Dual and\n"
    "    Interpolated.\n"
    "  - Linear additionally needs the six floats at GEOM record offset 599 (file K).  What those\n"
    "    six numbers are has not been worked out - they are not the fit covariance, and no\n"
    "    lower-order fit is stored anywhere in the block - so Linear stays unavailable until a\n"
    "    GENIE-written CNF calibrated as Linear can be diffed against one that is not.\n"
    "\n"
    "G_eff_ba133_header.cnf   B with Ba-133's whole GEOM record header grafted in.  Offers all four.\n"
    "H_eff_names_and_scalars.cnf   G minus the three numeric blobs.  All four except Linear.\n"
    "J/K/L_eff_blob*.cnf      H plus one blob each (record offsets 298, 599, 639).  K is the one\n"
    "                         that brings Linear back.\n"
    "\n"
    "For each file, please note whether the peaks show up, whether the ROI brackets show up, and\n"
    "which efficiency models the efficiency dialog offers.\n";

  const string readme_path = SpecUtils::append_path( outdir, "README.txt" );
  ofstream readme_out( readme_path.c_str() );
  BOOST_REQUIRE( readme_out.is_open() );
  readme_out << readme;
  BOOST_TEST_MESSAGE( "Wrote " << readme_path );
}//BOOST_AUTO_TEST_CASE( writeGenieTestFiles )
