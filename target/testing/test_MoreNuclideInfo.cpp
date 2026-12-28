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

#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <memory>
#include <string>
#include <sstream>

#define BOOST_TEST_MODULE TestMoreNuclideInfo
#include <boost/test/included/unit_test.hpp>

#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Test/WTestEnvironment.h>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/MoreNuclideInfo.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/MoreNuclideInfoDisplay.h"

using namespace std;


// The notes shown in the "more info" display, for every nuclide that has some: each reference is numbered, and listed,
//  and words on different lines of the file are not run together.
BOOST_AUTO_TEST_CASE( NotesReferencesAndLines )
{
  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  string datadir = "data";
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }
  SpecUtils::ireplace_all( datadir, "%20", " " );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );

  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  const string root = SpecUtils::lexically_normalize_path( SpecUtils::append_path( datadir, ".." ) );
  env.setAppRoot( root );
  env.setDocRoot( root );
  InterSpecApp * const app = new InterSpecApp( env );  //owned by the environment
  Wt::WApplication::UpdateLock lock( app );
  BOOST_REQUIRE( app->viewer() );

  const shared_ptr<const MoreNuclideInfo::MoreNucInfoDb> db = MoreNuclideInfo::MoreNucInfoDb::instance();
  BOOST_REQUIRE( db );

  MoreNuclideInfoDisplay * const display = app->root()->addNew<MoreNuclideInfoDisplay>( nullptr, false );
  const auto notes_of = [display]( const SandiaDecay::Nuclide * const nuc ) -> string {
    display->setNuclide( nuc, {} );
    ostringstream html;
    display->resolveString( "more-info", {}, html );
    return html.str();
  };

  size_t num_references = 0;
  for( const auto &nuc_info : db->m_nuc_infos )
  {
    const string &notes = nuc_info.second.m_notes;
    if( notes.find( '[' ) == string::npos )
      continue;

    const string html = notes_of( nuc_info.first );
    BOOST_CHECK_MESSAGE( html.find( "not found" ) == string::npos, nuc_info.first->symbol << ": " << html );
    for( const auto &key_ref : db->m_references )
    {
      const string ref = "[" + key_ref.first + "]";
      if( notes.find( ref ) == string::npos )
        continue;
      num_references += 1;
      BOOST_CHECK_MESSAGE( html.find( ref ) == string::npos, nuc_info.first->symbol << " still has " << ref );
      BOOST_CHECK_MESSAGE( key_ref.second.m_url.empty() || (html.find( "href=" ) != string::npos),
                           nuc_info.first->symbol << " does not list " << ref );
    }
  }//for( loop over nuclides )
  BOOST_CHECK_GT( num_references, 100 );

  const SandiaDecay::SandiaDecayDataBase * const decay_db = DecayDataBaseServer::database();
  BOOST_REQUIRE( decay_db );

  // "... [FRMAC]" is the second of the references in the notes of Th229
  const string th229 = notes_of( decay_db->nuclide( "Th229" ) );
  BOOST_CHECK( (th229.find( "<div>[2]</div>" ) != string::npos) && (th229.find( "[FRMAC]" ) == string::npos) );

  string am241 = notes_of( decay_db->nuclide( "Am241" ) );
  SpecUtils::ireplace_all( am241, "\n", " " );
  BOOST_CHECK( am241.find( "smoke detectors, Osteoporosis detection" ) != string::npos );
  BOOST_CHECK( am241.find( "Cs-137 (30.2 y) and 40 mCi" ) != string::npos );
}//BOOST_AUTO_TEST_CASE( NotesReferencesAndLines )
