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

/** Tests of the Gamma XS Calc tool, in a real session. */

// Must be defined before Windows.h (or any header that includes it) is included.
#ifdef _WIN32
  #define WIN32_LEAN_AND_MEAN
  #include <winsock2.h>
  #include <windows.h>
#endif

#include "InterSpec_config.h"

#include <cmath>
#include <memory>
#include <string>
#include <iostream>

#include <Wt/WText.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE GammaXsGui_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/GammaXsGui.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"

using namespace std;

namespace
{
void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;

  string datadir;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      datadir = arg.substr( 10 );
  }

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//void set_data_dir()


/** Lets a test type into the fields of the tool, and read its results. */
struct XsAccess : public GammaXsGui
{
  static Wt::WLineEdit *energy( GammaXsGui &gui ){ return gui.*(&XsAccess::m_energyEdit); }
  static Wt::WLineEdit *material( GammaXsGui &gui ){ return gui.*(&XsAccess::m_materialEdit); }
  static Wt::WLineEdit *density( GammaXsGui &gui ){ return gui.*(&XsAccess::m_density); }
  static Wt::WLineEdit *thickness( GammaXsGui &gui ){ return gui.*(&XsAccess::m_thickness); }
  static Wt::WLineEdit *distance( GammaXsGui &gui ){ return gui.*(&XsAccess::m_detectorDistance); }
  static string efficiency( GammaXsGui &gui ){ return (gui.*(&XsAccess::m_efficiency))->text().toUTF8(); }
  static double transmission( GammaXsGui &gui ){ return gui.*(&XsAccess::m_transmissionFractionVal); }
};//struct XsAccess


class XsFixture
{
public:
  unique_ptr<Wt::Test::WTestEnvironment> m_env;
  unique_ptr<Wt::WApplication::UpdateLock> m_lock;
  GammaXsGui *m_gui = nullptr;

  XsFixture()
  {
    set_data_dir();
    const string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( SpecUtils::lexically_normalize_path( app_root ) );
    InterSpecApp * const app = new InterSpecApp( *m_env );  //owned by `m_env`
    m_lock.reset( new Wt::WApplication::UpdateLock( app ) );
    BOOST_REQUIRE( app->viewer() );

    GammaXsWindow * const window = app->viewer()->showGammaXsTool();
    BOOST_REQUIRE( window && window->xstool() );
    m_gui = window->xstool();
  }

  ~XsFixture()
  {
    m_lock.reset();
    m_env.reset();
  }
};//class XsFixture
}//namespace


/** A density the user entered must be used when the state is loaded, and not the one of the material database. */
BOOST_AUTO_TEST_CASE( DensityOfUrlIsUsed )
{
  XsFixture fixture;
  GammaXsGui &gui = *fixture.m_gui;

  const shared_ptr<const Material> iron = MaterialDB::instance()->material( "Fe" );
  BOOST_REQUIRE( iron );
  const double default_density = iron->density * PhysicalUnits::cm3 / PhysicalUnits::g;
  const double mu = GammaInteractionCalc::transmition_coefficient_material( iron.get(), 661.657, 1.0*PhysicalUnits::cm );

  for( const auto &[density_txt, density] : { make_pair( string("3.0"), 3.0 ), make_pair( string("7.874"), 7.874 ),
                                             make_pair( string(""), default_density ) } )
  {
    BOOST_TEST_CONTEXT( "Density '" << density_txt << "'" )
    {
      BOOST_REQUIRE_NO_THROW( gui.handleAppUrl( "V=1&E=661.657&M=Fe&D=" + density_txt + "&T=1 cm&R=1 m" ) );
      BOOST_CHECK_CLOSE( stod( XsAccess::density( gui )->text().toUTF8() ), density, 0.1 );
      BOOST_CHECK_CLOSE( XsAccess::transmission( gui ), exp( -mu*density/default_density ), 0.1 );

      const string url = gui.encodeStateToUrl();
      BOOST_REQUIRE_NO_THROW( gui.handleAppUrl( url ) );
      BOOST_CHECK_EQUAL( gui.encodeStateToUrl(), url );
    }
  }//for( loop over densities )

  // Changing the material still sets its density
  gui.handleAppUrl( "V=1&E=661.657&M=Fe&D=3.0&T=1 cm&R=1 m" );
  XsAccess::material( gui )->setText( "Al" );
  XsAccess::material( gui )->changed().emit();
  BOOST_CHECK_CLOSE( stod( XsAccess::density( gui )->text().toUTF8() ), 2.7, 1.0 );
}//BOOST_AUTO_TEST_CASE( DensityOfUrlIsUsed )


/** The detector efficiency is also updated when the energy field is empty, or not a number. */
BOOST_AUTO_TEST_CASE( BlankEnergy )
{
  XsFixture fixture;
  GammaXsGui &gui = *fixture.m_gui;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->setIntrinsicEfficiencyFormula( "0.2", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  auto fixed = make_shared<DetectorPeakResponse>( *detector );
  fixed->setIntrinsicEfficiencyFormula( "0.2", 0.0f, PhysicalUnits::keV, 0.0f, 0.0f,
                                        DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct );

  for( const auto &det : { detector, fixed } )
  {
    XsAccess::energy( gui )->setText( "661.7" );
    BOOST_REQUIRE_NO_THROW( gui.handleDetectorChange( det ) );
    BOOST_CHECK_GT( stod( XsAccess::efficiency( gui ) ), 0.0 );

    for( const string &energy : { "", "abc", "1e999", "661,7" } )
    {
      XsAccess::energy( gui )->setText( energy );
      BOOST_CHECK_NO_THROW( gui.handleDetectorChange( det ) );
      BOOST_CHECK_EQUAL( XsAccess::efficiency( gui ), "n/a" );
      BOOST_CHECK_NO_THROW( XsAccess::distance( gui )->changed().emit() );
      BOOST_CHECK_EQUAL( XsAccess::efficiency( gui ), "n/a" );
    }
  }//for( loop over detectors )
}//BOOST_AUTO_TEST_CASE( BlankEnergy )


/** A thickness or distance without a unit is in cm; it is used the same as with the unit. */
BOOST_AUTO_TEST_CASE( PlainNumberIsCentimeters )
{
  XsFixture fixture;
  GammaXsGui &gui = *fixture.m_gui;

  auto detector = make_shared<DetectorPeakResponse>();
  detector->setIntrinsicEfficiencyFormula( "0.2", 5.0f*PhysicalUnits::cm, PhysicalUnits::keV, 0.0f, 0.0f,
                                           DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  gui.handleDetectorChange( detector );
  gui.handleAppUrl( "V=1&E=661.657&M=Fe&D=7.874&T=1 cm&R=1 m" );

  // The signals in the order the browser sends them when the field is left
  const auto enter = []( Wt::WLineEdit * const edit, const string &text ){
    edit->focussed().emit();
    edit->setText( text );
    edit->changed().emit();
    edit->blurred().emit();
  };//enter

  enter( XsAccess::thickness( gui ), "2 cm" );
  enter( XsAccess::distance( gui ), "30 cm" );
  const double transmission = XsAccess::transmission( gui );
  const string efficiency = XsAccess::efficiency( gui ), url = gui.encodeStateToUrl();
  BOOST_REQUIRE_GT( transmission, 0.0 );
  BOOST_REQUIRE_NE( efficiency, "n/a" );

  enter( XsAccess::thickness( gui ), "1 cm" );
  enter( XsAccess::distance( gui ), "1 m" );
  enter( XsAccess::thickness( gui ), "2" );
  enter( XsAccess::distance( gui ), "30" );
  BOOST_CHECK_CLOSE( XsAccess::transmission( gui ), transmission, 1.0E-4 );
  BOOST_CHECK_EQUAL( XsAccess::efficiency( gui ), efficiency );
  BOOST_CHECK_EQUAL( gui.encodeStateToUrl(), url );
}//BOOST_AUTO_TEST_CASE( PlainNumberIsCentimeters )
