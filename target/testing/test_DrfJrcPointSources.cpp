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

/* Characterizes a real detector with the DRF tools (LlmDrfTool.h), as a client would: the JRC
 open-data point-source spectra of a 45% coaxial HPGe at three distances (Travar et al., Appl.
 Radiat. Isot. 236 (2026) 112783).

 The spectra, their source certificates, and the `sources.json` that gives this test the detector
 geometry and certificate values are not in the repository; pass their directory as
 --jrcdir=<dir> (the INTERSPEC_JRC_POINT_SOURCE_DIR CMake variable does, with
 INTERSPEC_ENABLE_JRC_POINT_SOURCE_TEST on).  Without it the test passes, having done nothing.

 What it holds the tools to:
 - A curve fit to the 20 cm spectra alone gives the detector's declared relative efficiency.
 - With the full geometry, the 10 cm spectra of the nuclides that emit one gamma per decay (which
   coincidence summing does not touch) are predicted from the 20 cm fit.
 - The nuclides that emit gammas in cascade are lower than predicted at 10 cm: nothing corrects for
   coincidence summing, and this pins how much that is.
 - The characterization saved and loaded again gives the same curve.
 */

#include "InterSpec_config.h"

#include <map>
#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>

#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE test_DrfJrcPointSources_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmDrfTool.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/LlmToolRegistry.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace std;
using json = nlohmann::json;

namespace
{
/** The value of the `--name=value` argument of the test, or empty. */
string test_argument( const string &name )
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string value;
  const string prefix = "--" + name + "=";
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, prefix ) )
      value = arg.substr( prefix.size() );
  }
  SpecUtils::ireplace_all( value, "%20", " " );

  return value;
}//test_argument(...)


void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  string datadir = test_argument( "datadir" );
  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( InterSpec::setWritableDataDirectory( datadir ) );
  BOOST_REQUIRE( DecayDataBaseServer::database() );
}//set_data_dir()


/** A headless InterSpec session, with the tools a client would have. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  InterSpec *m_interspec = nullptr;
  std::shared_ptr<LlmTools::ToolRegistry> m_registry;

  SessionFixture()
  {
    set_data_dir();
    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
    m_app = new InterSpecApp( *m_env );
    m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
    m_interspec = m_app->viewer();
    BOOST_REQUIRE( m_interspec );

    const std::shared_ptr<const LlmConfig> config = LlmConfig::load();
    BOOST_REQUIRE( config );
    m_registry = std::make_shared<LlmTools::ToolRegistry>( *config );
  }

  ~SessionFixture()
  {
    m_registry.reset();
    m_lock.reset();
    m_env.reset();  //owns the app
    m_app = nullptr;
    m_interspec = nullptr;
  }

  /** Calls a tool, which must succeed. */
  json call( const string &tool, const json &params = json::object() )
  {
    json result;
    BOOST_REQUIRE_NO_THROW( result = m_registry->executeTool( tool, params, m_interspec ) );
    BOOST_REQUIRE_MESSAGE( !(result.is_object() && result.contains( "error" )),
                           tool << " failed: " << result.dump().substr( 0, 400 ) );
    return result;
  }
};//class SessionFixture


/** The spectrum file of `nuclide` in the `distance` ("20cm", ...) directory of `dir`; they are
 named like "Cs137-EG3_20cm.spe" and "Cs137_06cm.spe". */
string spectrum_file( const string &dir, const string &distance, const string &nuclide )
{
  const string subdir = SpecUtils::append_path( dir, distance );
  for( const string &path : SpecUtils::ls_files_in_directory( subdir, ".spe" ) )
  {
    const string name = SpecUtils::filename( path );
    if( SpecUtils::istarts_with( name, nuclide + "-" ) || SpecUtils::istarts_with( name, nuclide + "_" ) )
      return path;
  }

  BOOST_REQUIRE_MESSAGE( false, "No spectrum of " << nuclide << " in " << subdir );
  return "";
}//spectrum_file(...)


/** The by_source row of a fit for an entry. */
json source_row( const json &fit, const int entry )
{
  for( const json &row : fit.at( "by_source" ) )
  {
    if( row.at( "entry" ).get<int>() == entry )
      return row;
  }
  BOOST_REQUIRE_MESSAGE( false, "The fit has no by_source row for entry " << entry );
  return json();
}//source_row(...)
}//namespace


BOOST_AUTO_TEST_CASE( jrc_coaxial_hpge )
{
  const string dir = test_argument( "jrcdir" );
  if( dir.empty() )
  {
    BOOST_TEST_MESSAGE( "No --jrcdir given: the JRC point-source characterization was not run." );
    return;
  }

  const string inputs_path = SpecUtils::append_path( dir, "sources.json" );
  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( inputs_path ), "No " << inputs_path );
  json inputs;
  {
    std::ifstream file( inputs_path.c_str() );
    BOOST_REQUIRE_NO_THROW( inputs = json::parse( file ) );
  }

  SessionFixture session;

  // The detector, as its paper describes it: what the paper gives is said to be given, and what
  //  it does not (the shape of the front edge, and of the bore's tip) to be assumed
  const json geometry = session.call( "drf_set_detector_geometry", inputs.at( "geometry" ) );
  BOOST_REQUIRE_MESSAGE( geometry.value( "applied", false ), geometry.dump().substr( 0, 600 ) );
  for( const json &field : geometry.at( "fields" ) )
  {
    const string name = field.at( "name" ).get<string>();
    const string origin = field.at( "origin" ).get<string>();
    if( (name == "crystal_material") || (name == "diameter") || (name == "length")
        || (name == "bore.diameter") || (name == "bore.depth")
        || SpecUtils::istarts_with( name, "dead_layer." ) || SpecUtils::istarts_with( name, "layers[" ) )
      BOOST_CHECK_MESSAGE( origin == "given", name << " is " << origin );
    if( (name == "front_edge_radius") || (name == "bore.rounded_tip") )
      BOOST_CHECK_MESSAGE( origin == "assumed_default", name << " is " << origin );
  }
  BOOST_CHECK( geometry.contains( "check" ) );

  // The 20 cm and 10 cm spectra of the sources that give clean, strong lines
  const vector<string> single_gamma{ "Cs137", "Am241" };
  const vector<string> cascade{ "Co60", "Eu152", "Ba133" };
  map<pair<string,string>,int> entries;  //{nuclide, distance} to entry id
  for( const char * const distance : { "20cm", "10cm" } )
  {
    for( const json &source : inputs.at( "sources" ) )
    {
      const string nuclide = source.at( "nuclide" ).get<string>();
      const bool wanted = (std::find( begin(single_gamma), end(single_gamma), nuclide ) != end(single_gamma))
                          || (std::find( begin(cascade), end(cascade), nuclide ) != end(cascade));
      if( !wanted )
        continue;

      // A source may have been the one used for only some of the sets of spectra
      if( source.contains( "sets" )
          && (std::find( begin(source.at( "sets" )), end(source.at( "sets" )), json( distance ) ) == end(source.at( "sets" ))) )
        continue;

      session.call( "load_spectrum_file", { {"path", spectrum_file( dir, distance, nuclide )}, {"specType", "Foreground"} } );

      json src = { {"nuclide", nuclide}, {"distance", inputs.at( "distances" ).at( distance )},
                   {"distance_uncertainty", inputs.at( "distance_uncertainty" )} };
      for( const char * const key : { "activity", "activity_uncertainty", "coverage_factor", "reference_date", "note" } )
        src[key] = source.at( key );
      if( source.value( "capsule", false ) )
        src["shielding"] = inputs.at( "capsule" );

      const json added = session.call( "drf_add_foreground", { {"sources", json::array( { src } )} } );
      BOOST_CHECK_EQUAL( added.at( "peaks_fit_now_for" ), json::array( { nuclide } ) );
      BOOST_CHECK_GT( added.at( "efficiency_points" ).get<int>(), 0 );
      entries[{nuclide, distance}] = added.at( "entry" ).get<int>();
    }//for( loop over sources )
  }//for( loop over distances )
  BOOST_REQUIRE_EQUAL( entries.size(), 2*(single_gamma.size() + cascade.size()) );

  // Fit to the 20 cm spectra alone
  json far_entries = json::array();
  for( const std::pair<const pair<string,string>,int> &entry : entries )
  {
    if( entry.first.second == "20cm" )
      far_entries.push_back( entry.second );
  }
  const json fit = session.call( "drf_fit", { {"fit_entries", far_entries} } );
  BOOST_TEST_MESSAGE( "Efficiency: " << fit.at( "efficiency" ).dump() );
  BOOST_TEST_MESSAGE( "By source: " << fit.at( "by_source" ).dump() );

  // The detector is declared a 45% one
  BOOST_REQUIRE( fit.contains( "relative_efficiency_ieee325_percent" ) );
  BOOST_CHECK_CLOSE( fit.at( "relative_efficiency_ieee325_percent" ).get<double>(), 45.0, 10.0 );
  BOOST_CHECK_LT( fit.at( "efficiency" ).at( "calibrated_energy_range_keV" )[0].get<double>(), 60.0 );
  BOOST_CHECK_GT( fit.at( "efficiency" ).at( "calibrated_energy_range_keV" )[1].get<double>(), 1400.0 );

  // The spectra fit to are given back
  for( const json &id : far_entries )
  {
    const json row = source_row( fit, id.get<int>() );
    BOOST_CHECK( row.at( "in_fit" ).get<bool>() );
    BOOST_CHECK_CLOSE( row.at( "weighted_mean_measured_over_drf" ).get<double>(), 1.0, 5.0 );
  }

  // The 10 cm spectra, predicted from 20 cm through the geometry: the single-gamma nuclides to a
  //  few percent...
  double single_mean = 0.0;
  for( const string &nuclide : single_gamma )
  {
    const json row = source_row( fit, entries.at( {nuclide, "10cm"} ) );
    BOOST_CHECK( !row.at( "in_fit" ).get<bool>() );
    const double ratio = row.at( "weighted_mean_measured_over_drf" ).get<double>();
    BOOST_CHECK_MESSAGE( fabs( ratio - 1.0 ) < 0.08, nuclide << " at 10 cm is " << ratio << " of what the 20 cm fit predicts" );
    single_mean += ratio / single_gamma.size();
  }

  // ...and the cascade emitters lower than those, by what coincidence summing takes: nothing
  //  corrects for it.  (If this starts failing because they agree, a correction has been added,
  //  and this test wants to become a test of it.)
  for( const string &nuclide : cascade )
  {
    const json row = source_row( fit, entries.at( {nuclide, "10cm"} ) );
    const double ratio = row.at( "weighted_mean_measured_over_drf" ).get<double>();
    BOOST_TEST_MESSAGE( nuclide << " at 10 cm: " << ratio << " of predicted; single-gamma nuclides: " << single_mean );
    BOOST_CHECK_MESSAGE( ratio < single_mean + 0.02, nuclide << " at 10 cm is " << ratio << " of predicted, above the"
                         " single-gamma nuclides' " << single_mean );
    BOOST_CHECK_GT( ratio, 0.80 );
  }

  // The fit says summing is not corrected for, and for what
  BOOST_CHECK( !fit.contains( "warnings" )
               || (fit.at( "warnings" ).dump().find( "summing" ) == string::npos) );  //nothing closer than 15 cm is fit to
  const json fit_all = session.call( "drf_fit" );
  BOOST_REQUIRE( fit_all.contains( "warnings" ) );
  BOOST_CHECK( fit_all.at( "warnings" ).dump().find( "summing" ) != string::npos );
  session.call( "drf_fit", { {"fit_entries", far_entries} } );

  // Saved, and loaded again, the characterization gives the same curve
  const string n42_path = SpecUtils::temp_file_name( "drf_jrc_test", SpecUtils::temp_dir() ) + ".n42";
  const json saved = session.call( "drf_save", { {"name", "JRC coaxial HPGe"}, {"n42_path", n42_path} } );
  BOOST_REQUIRE_EQUAL( saved.at( "files" ).size(), 1u );
  session.call( "drf_remove", { {"all", true} } );
  const json loaded = session.call( "drf_workspace_load", { {"n42_path", n42_path} } );
  BOOST_CHECK_EQUAL( loaded.at( "entries" ).size(), entries.size() );
  BOOST_CHECK_MESSAGE( !loaded.contains( "warnings" ), loaded.value( "warnings", json() ).dump() );
  BOOST_REQUIRE( loaded.contains( "compared_with_file" ) );
  BOOST_CHECK_MESSAGE( loaded.at( "compared_with_file" ).at( "reproduces_the_files_curve" ).get<bool>(),
                       loaded.at( "compared_with_file" ).dump() );
  SpecUtils::remove_file( n42_path );
}//BOOST_AUTO_TEST_CASE( jrc_coaxial_hpge )
