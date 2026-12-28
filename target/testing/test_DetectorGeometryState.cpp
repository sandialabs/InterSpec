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

/* Tests DetectorGeometryState and DetectorGeometryCalc: turning a detector geometry entered as
 text into a ceelo::GeometryDescriptor (and back), and saying which input is wrong when it can not
 be.  The last case checks the DetectorGeometryInput form against it, which needs a Wt session.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <iostream>
#include <algorithm>
#include <functional>

#include <Wt/WLineEdit.h>
#include <Wt/WFormWidget.h>
#include <Wt/WApplication.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE test_DetectorGeometryState_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"
#include "materials/Material.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorGeometryInput.h"
#include "InterSpec/DetectorGeometryState.h"

using namespace std;
using DetectorGeometryCalc::Field;
using DetectorGeometryCalc::StateError;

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
  SpecUtils::ireplace_all( datadir, "%20", " " );

  if( datadir.empty() )
  {
    for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
    {
      if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.reactiongamma.xml") ) )
      {
        datadir = d;
        break;
      }
    }
  }//if( datadir.empty() )

  BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                         "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
  DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( datadir, "sandia.decay.xml" ) );
  BOOST_REQUIRE_NO_THROW( MaterialDB::initialize() );
}//set_data_dir()


int crystal_index( const string &name )
{
  set_data_dir();
  const vector<string> &names = CeeLoUtils::crystalMaterialNames();
  const auto pos = std::find( begin(names), end(names), name );
  BOOST_REQUIRE_MESSAGE( pos != end(names), "No crystal named " << name );
  return static_cast<int>( pos - begin(names) );
}//crystal_index(...)


DetectorGeometryState::Layer make_layer( const string &material, const string &front,
                                         const string &side, const string &back = "" )
{
  DetectorGeometryState::Layer layer;
  layer.material = material;
  layer.frontThickness = front;
  layer.sideThickness = side;
  layer.backThickness = back;
  return layer;
}//make_layer(...)


/** A 6 cm by 5.5 cm HPGe cylinder in a 1 mm aluminum endcap. */
DetectorGeometryState cylinder_state()
{
  DetectorGeometryState state;
  state.shape = 0;
  state.crystalMaterial = crystal_index( "HPGe" );
  state.dim1 = "6 cm";
  state.dim2 = "55 mm";
  state.layers.push_back( make_layer( "Al", "1 mm", "1 mm" ) );
  return state;
}//cylinder_state()


/** A coaxial HPGe with a bore, dead layers, a rounded front edge, a vacuum gap and an endcap. */
DetectorGeometryState coaxial_state()
{
  DetectorGeometryState state = cylinder_state();
  state.shape = 1;
  state.dim1 = "63.5 mm";
  state.dim2 = "64.5 mm";
  state.bulletRadius = "8 mm";
  state.boreDiam = "14 mm";
  state.boreDepth = "40 mm";
  state.boreRounded = true;
  state.deadFront = "0.8 mm";
  state.deadSide = "0.9 mm";
  state.layers.clear();
  state.layers.push_back( make_layer( "vacuum", "5 mm", "9 mm" ) );
  state.layers.push_back( make_layer( "Al", "1 mm", "1 mm", "2 mm" ) );
  return state;
}//coaxial_state()


/** A 2 x 3 x 4 cm CZT crystal. */
DetectorGeometryState box_state()
{
  DetectorGeometryState state;
  state.shape = 2;
  state.crystalMaterial = crystal_index( "CZT" );
  state.dim1 = "2 cm";
  state.dim2 = "3 cm";
  state.dim3 = "4 cm";
  return state;
}//box_state()


/** The error converting `state` gives; fails the test if it converts. */
StateError error_of( const DetectorGeometryState &state )
{
  try
  {
    DetectorGeometryCalc::toDescriptor( state );
  }catch( StateError &e )
  {
    return e;
  }catch( std::exception &e )
  {
    BOOST_FAIL( "Expected a StateError, but got: " << e.what() );
  }

  BOOST_FAIL( "Expected a StateError, but the state converted" );
  return StateError( "", Field::None, -1, "" );
}//error_of(...)


void check_error( const DetectorGeometryState &state, const Field field, const int layer,
                  const string &msg_id, const string &arg_msg_id, const string &english )
{
  const StateError e = error_of( state );
  BOOST_CHECK_MESSAGE( e.field == field, "Wrong field for: " << e.what() );
  BOOST_CHECK_EQUAL( e.layer, layer );
  BOOST_CHECK_EQUAL( e.msgId, msg_id );
  BOOST_CHECK_EQUAL( e.argMsgId, arg_msg_id );
  if( !english.empty() )
    BOOST_CHECK_EQUAL( string(e.what()), english );
}//check_error(...)


/** Checks two descriptors describe the same detector, to a part in a million. */
void check_same( const ceelo::GeometryDescriptor &a, const ceelo::GeometryDescriptor &b )
{
  const double tol = 1.0E-4;  //percent

  BOOST_REQUIRE( a.shape == b.shape );
  BOOST_REQUIRE_EQUAL( a.dimensions_cm.size(), b.dimensions_cm.size() );
  for( size_t i = 0; i < a.dimensions_cm.size(); ++i )
    BOOST_CHECK_CLOSE( a.dimensions_cm[i], b.dimensions_cm[i], tol );

  BOOST_CHECK( a.symmetry == b.symmetry );
  BOOST_CHECK( a.reference_point == b.reference_point );
  BOOST_CHECK_SMALL( a.bullet_radius_cm - b.bullet_radius_cm, 1.0E-7 );

  BOOST_REQUIRE_EQUAL( a.bore.has_value(), b.bore.has_value() );
  if( a.bore )
  {
    BOOST_CHECK_CLOSE( a.bore->radius, b.bore->radius, tol );
    BOOST_CHECK_CLOSE( a.bore->depth, b.bore->depth, tol );
    BOOST_CHECK_EQUAL( a.bore->rounded_tip, b.bore->rounded_tip );
  }

  BOOST_REQUIRE_EQUAL( a.dead_layer.has_value(), b.dead_layer.has_value() );
  if( a.dead_layer )
  {
    BOOST_CHECK_SMALL( a.dead_layer->front - b.dead_layer->front, 1.0E-7 );
    BOOST_CHECK_SMALL( a.dead_layer->side - b.dead_layer->side, 1.0E-7 );
    BOOST_CHECK_SMALL( a.dead_layer->back - b.dead_layer->back, 1.0E-7 );
  }

  BOOST_REQUIRE_EQUAL( a.materials.size(), b.materials.size() );
  for( size_t i = 0; i < a.materials.size(); ++i )
  {
    BOOST_CHECK_EQUAL( a.materials[i].name, b.materials[i].name );
    BOOST_CHECK_CLOSE( a.materials[i].density_g_per_cm3, b.materials[i].density_g_per_cm3, tol );
    BOOST_CHECK_EQUAL( a.materials[i].composition.size(), b.materials[i].composition.size() );
  }

  BOOST_REQUIRE_EQUAL( a.layers.size(), b.layers.size() );
  for( size_t i = 0; i < a.layers.size(); ++i )
  {
    BOOST_CHECK_EQUAL( a.layers[i].material_index, b.layers[i].material_index );
    BOOST_CHECK_SMALL( a.layers[i].front_thickness_cm - b.layers[i].front_thickness_cm, 1.0E-7 );
    BOOST_CHECK_SMALL( a.layers[i].side_thickness_cm - b.layers[i].side_thickness_cm, 1.0E-7 );
    BOOST_CHECK_SMALL( a.layer_back_thickness_cm(i) - b.layer_back_thickness_cm(i), 1.0E-7 );
  }

  BOOST_REQUIRE_EQUAL( a.collimator.has_value(), b.collimator.has_value() );
  if( a.collimator )
  {
    BOOST_CHECK_EQUAL( a.collimator->material_index, b.collimator->material_index );
    BOOST_CHECK_SMALL( a.collimator->side_thickness_cm - b.collimator->side_thickness_cm, 1.0E-7 );
    BOOST_CHECK_SMALL( a.collimator->z_start_cm - b.collimator->z_start_cm, 1.0E-7 );
  }

  BOOST_CHECK_CLOSE( a.transverse_half_extent(), b.transverse_half_extent(), tol );
  BOOST_CHECK_SMALL( a.endcap_front_offset_cm() - b.endcap_front_offset_cm(), 1.0E-7 );
}//check_same(...)


/** A headless InterSpec session, as the MCP servers have. */
class SessionFixture
{
public:
  std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
  InterSpecApp *m_app = nullptr;
  std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

  SessionFixture()
  {
    set_data_dir();
    string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
    app_root = SpecUtils::lexically_normalize_path( app_root );

    m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
    m_env->setAppRoot( app_root );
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
}//namespace


BOOST_AUTO_TEST_CASE( cylinder )
{
  const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( cylinder_state() );

  BOOST_CHECK( gd.problems().empty() );
  BOOST_CHECK( gd.shape == ceelo::DetectorShape::Cylinder );
  BOOST_CHECK( gd.symmetry == ceelo::ResponseSymmetry::Axial );
  // InterSpec measures from the detector face
  BOOST_CHECK( gd.reference_point == ceelo::ReferencePoint::EndcapFront );

  const ceelo::CylinderDims dims = gd.cylinder_dims();
  BOOST_CHECK_CLOSE( dims.radius_cm, 3.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( dims.full_length_cm, 5.5, 1.0E-9 );

  BOOST_CHECK( !gd.bore );
  BOOST_CHECK( !gd.dead_layer );
  BOOST_CHECK( !gd.collimator );
  BOOST_CHECK_EQUAL( gd.bullet_radius_cm, 0.0 );

  BOOST_REQUIRE_EQUAL( gd.crystal_material_index, 0 );
  BOOST_REQUIRE_EQUAL( gd.materials.size(), 2u );
  BOOST_CHECK_EQUAL( gd.materials[0].name, CeeLoUtils::gadrasCrystalMaterial( "HPGe" ).name );
  BOOST_CHECK_CLOSE( gd.materials[0].density_g_per_cm3, 5.32, 1.0 );

  BOOST_REQUIRE_EQUAL( gd.layers.size(), 1u );
  BOOST_CHECK_EQUAL( gd.layers[0].material_index, 1 );
  BOOST_CHECK_CLOSE( gd.layers[0].front_thickness_cm, 0.1, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.layers[0].side_thickness_cm, 0.1, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.materials[1].density_g_per_cm3, 2.70, 1.0 );

  // The whole detector's half width, and where the crystal sits behind the face
  BOOST_CHECK_CLOSE( gd.transverse_half_extent(), 3.1, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.1, 1.0E-9 );
}//BOOST_AUTO_TEST_CASE( cylinder )


BOOST_AUTO_TEST_CASE( coaxial )
{
  const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( coaxial_state() );
  BOOST_CHECK( gd.problems().empty() );

  const ceelo::CylinderDims dims = gd.cylinder_dims();
  BOOST_CHECK_CLOSE( dims.radius_cm, 3.175, 1.0E-9 );
  BOOST_CHECK_CLOSE( dims.full_length_cm, 6.45, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.bullet_radius_cm, 0.8, 1.0E-9 );

  BOOST_REQUIRE( gd.bore );
  BOOST_CHECK_CLOSE( gd.bore->radius, 0.7, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.bore->depth, 4.0, 1.0E-9 );
  BOOST_CHECK( gd.bore->rounded_tip );

  BOOST_REQUIRE( gd.dead_layer );
  BOOST_CHECK_CLOSE( gd.dead_layer->front, 0.08, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.dead_layer->side, 0.09, 1.0E-9 );

  // The vacuum gap keeps its extent, and the endcap has a back plate
  BOOST_REQUIRE_EQUAL( gd.layers.size(), 2u );
  BOOST_CHECK_CLOSE( gd.layers[0].front_thickness_cm, 0.5, 1.0E-9 );
  BOOST_CHECK_CLOSE( gd.layers[0].side_thickness_cm, 0.9, 1.0E-9 );
  BOOST_CHECK_EQUAL( gd.materials[static_cast<size_t>(gd.layers[0].material_index)].name,
                     CeeLoUtils::vacuumMaterialSpec().name );
  BOOST_CHECK_SMALL( gd.layer_back_thickness_cm( 0 ), 1.0E-12 );
  BOOST_CHECK_CLOSE( gd.layer_back_thickness_cm( 1 ), 0.2, 1.0E-9 );
  // The crystal sits behind the layers' front thicknesses; the dead layer is part of the crystal
  BOOST_CHECK_CLOSE( gd.endcap_front_offset_cm(), 0.6, 1.0E-9 );

  // A coaxial shape with no bore entered is a plain cylinder
  DetectorGeometryState no_bore = coaxial_state();
  no_bore.boreDiam = no_bore.boreDepth = "";
  BOOST_CHECK( !DetectorGeometryCalc::toDescriptor( no_bore ).bore );

  // A bore is only read for the coaxial shape
  DetectorGeometryState cyl = coaxial_state();
  cyl.shape = 0;
  BOOST_CHECK( !DetectorGeometryCalc::toDescriptor( cyl ).bore );
}//BOOST_AUTO_TEST_CASE( coaxial )


BOOST_AUTO_TEST_CASE( box )
{
  DetectorGeometryState state = box_state();

  // The fillet and bore do not apply to a box, whatever was left in those inputs
  state.bulletRadius = "not a distance";
  state.boreDiam = "1 cm";

  const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( state );
  BOOST_CHECK( gd.problems().empty() );
  BOOST_CHECK( gd.shape == ceelo::DetectorShape::Box );
  BOOST_CHECK( gd.symmetry == ceelo::ResponseSymmetry::Quadrant );

  // Entered as full width, height, and length; CeeLo halves the two transverse ones
  const ceelo::BoxDims dims = gd.box_dims();
  BOOST_CHECK_CLOSE( dims.half_x_cm, 1.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( dims.half_y_cm, 1.5, 1.0E-9 );
  BOOST_CHECK_CLOSE( dims.full_length_cm, 4.0, 1.0E-9 );

  BOOST_CHECK( !gd.bore );
  BOOST_CHECK( !gd.dead_layer );
  BOOST_CHECK_EQUAL( gd.bullet_radius_cm, 0.0 );
  BOOST_CHECK( gd.layers.empty() );

  // But a dead layer does: the side thickness is on all four side faces
  state.deadFront = "0.5 mm";
  state.deadSide = "1 mm";
  const ceelo::GeometryDescriptor dead_gd = DetectorGeometryCalc::toDescriptor( state );
  BOOST_CHECK( dead_gd.problems().empty() );
  BOOST_REQUIRE( dead_gd.dead_layer );
  BOOST_CHECK_CLOSE( dead_gd.dead_layer->front, 0.05, 1.0E-9 );
  BOOST_CHECK_CLOSE( dead_gd.dead_layer->side, 0.1, 1.0E-9 );

  // And round-trips back into the form
  const DetectorGeometryState back = DetectorGeometryCalc::fromDescriptor( dead_gd );
  BOOST_CHECK( !back.deadFront.empty() && !back.deadSide.empty() );
  BOOST_CHECK( DetectorGeometryCalc::toDescriptor( back ).dead_layer );

  // A side layer using up the narrower half-width (1 cm) points at the side input, not the front
  state.deadSide = "1 cm";
  const StateError e = error_of( state );
  BOOST_CHECK( e.field == Field::DeadSide );
  BOOST_CHECK_EQUAL( e.msgId, "dgi-err-dead-thick" );
}//BOOST_AUTO_TEST_CASE( box )


BOOST_AUTO_TEST_CASE( input_errors )
{
  set_data_dir();

  // Crystal dimensions
  {
    DetectorGeometryState s = cylinder_state();
    s.dim1 = "  ";
    check_error( s, Field::Dim1, -1, "dgi-err-missing", "dgi-fld-diameter", "Please enter the diameter." );

    s = cylinder_state();
    s.dim2 = "abc";
    check_error( s, Field::Dim2, -1, "dgi-err-invalid", "dgi-fld-length", "The length is not a valid distance." );

    s = cylinder_state();
    s.dim2 = "0 cm";
    check_error( s, Field::Dim2, -1, "dgi-err-invalid", "dgi-fld-length", "" );

    s = cylinder_state();
    s.dim1 = "-6 cm";
    check_error( s, Field::Dim1, -1, "dgi-err-invalid", "dgi-fld-diameter", "" );

    s = box_state();
    s.dim1 = "";
    check_error( s, Field::Dim1, -1, "dgi-err-missing", "dgi-fld-width", "Please enter the width." );
    s = box_state();
    s.dim2 = "";
    check_error( s, Field::Dim2, -1, "dgi-err-missing", "dgi-fld-height", "Please enter the height." );
    s = box_state();
    s.dim3 = "";
    check_error( s, Field::Dim3, -1, "dgi-err-missing", "dgi-fld-length", "Please enter the length." );
  }

  // The shape is one of the three
  {
    DetectorGeometryState s = cylinder_state();
    for( const int shape : { -1, 3 } )
    {
      s.shape = shape;
      const StateError e = error_of( s );
      BOOST_CHECK( e.field == Field::Shape );
      BOOST_CHECK( e.msgId.empty() );
      BOOST_CHECK( !string(e.what()).empty() );
    }
  }

  // The crystal
  {
    DetectorGeometryState s = cylinder_state();
    s.crystalMaterial = -1;
    check_error( s, Field::CrystalMaterial, -1, "dgi-err-crystal", "", "Please select a crystal material." );
    s.crystalMaterial = static_cast<int>( CeeLoUtils::crystalMaterialNames().size() );
    check_error( s, Field::CrystalMaterial, -1, "dgi-err-crystal", "", "" );
  }

  // The bore
  {
    DetectorGeometryState s = coaxial_state();
    s.boreDepth = "";
    check_error( s, Field::BoreDepth, -1, "dgi-err-bore", "",
                 "Please give both a bore diameter and depth (or neither)." );

    s = coaxial_state();
    s.boreDiam = "";
    check_error( s, Field::BoreDiameter, -1, "dgi-err-bore", "", "" );

    s = coaxial_state();
    s.boreDiam = "7 cm";
    check_error( s, Field::BoreDiameter, -1, "dgi-err-bore-size", "", "The bore must be smaller than the crystal." );

    s = coaxial_state();
    s.boreDepth = "7 cm";
    check_error( s, Field::BoreDepth, -1, "dgi-err-bore-size", "", "" );

    s = coaxial_state();
    s.boreDiam = "wide";
    check_error( s, Field::BoreDiameter, -1, "dgi-err-invalid", "dgi-fld-bore-diam", "The bore diameter is not a valid distance." );
  }

  // Fillet and dead layers, each fine alone, but not a shape that can be traced
  {
    DetectorGeometryState s = cylinder_state();
    s.deadFront = "10 cm";
    StateError e = error_of( s );
    BOOST_CHECK( e.field == Field::DeadFront );
    BOOST_CHECK_EQUAL( e.msgId, "dgi-err-dead-thick" );
    BOOST_REQUIRE( e.problem.has_value() );
    BOOST_CHECK( *e.problem == ceelo::GeometryProblem::DeadLayerTooThick );
    BOOST_CHECK_EQUAL( string(e.what()), string( ceelo::to_string( ceelo::GeometryProblem::DeadLayerTooThick ) ) );

    s = cylinder_state();
    s.bulletRadius = "4 cm";
    e = error_of( s );
    BOOST_CHECK( e.field == Field::BulletRadius );
    BOOST_REQUIRE( e.problem.has_value() );
    BOOST_CHECK( *e.problem == ceelo::GeometryProblem::BulletTooWide );
    BOOST_CHECK_EQUAL( e.msgId, string( CeeLoUtils::geometryProblemMsgId( ceelo::GeometryProblem::BulletTooWide ) ) );

    s = cylinder_state();
    s.deadSide = "x";
    check_error( s, Field::DeadSide, -1, "dgi-err-invalid", "dgi-fld-dead-side", "The side dead layer is not a valid distance." );
    s = cylinder_state();
    s.deadBack = "x";
    check_error( s, Field::DeadBack, -1, "dgi-err-invalid", "dgi-fld-dead-back", "The back dead layer is not a valid distance." );
    s = cylinder_state();
    s.deadBack = "10 cm";
    BOOST_CHECK( error_of( s ).field == Field::DeadBack );
    s = cylinder_state();
    s.bulletRadius = "x";
    check_error( s, Field::BulletRadius, -1, "dgi-err-invalid", "dgi-fld-fillet",
                 "The front edge fillet radius is not a valid distance." );
  }

  // Layers: the error says which one
  {
    DetectorGeometryState s = coaxial_state();
    s.layers[1].frontThickness = s.layers[1].sideThickness = s.layers[1].backThickness = "";
    check_error( s, Field::LayerFront, 1, "dgi-err-layer", "",
                 "Each layer needs a front, side and/or back thickness (a blank material means a vacuum gap)." );

    s = coaxial_state();
    s.layers[1].material = "Unobtainium";
    StateError e = error_of( s );
    BOOST_CHECK( e.field == Field::LayerMaterial );
    BOOST_CHECK_EQUAL( e.layer, 1 );
    BOOST_CHECK_EQUAL( e.msgId, "dgi-err-material" );
    BOOST_CHECK( e.hasArgText );
    BOOST_CHECK_EQUAL( e.argText, "Unobtainium" );
    BOOST_CHECK_EQUAL( string(e.what()), "Material 'Unobtainium' was not found in the material database." );

    s = coaxial_state();
    s.layers[0].sideThickness = "thick";
    check_error( s, Field::LayerSide, 0, "dgi-err-invalid", "dgi-fld-layer-side", "The layer side thickness is not a valid distance." );
    s = coaxial_state();
    s.layers[1].backThickness = "-1 mm";
    check_error( s, Field::LayerBack, 1, "dgi-err-invalid", "dgi-fld-layer-back", "The layer back thickness is not a valid distance." );
    s = coaxial_state();
    s.layers[1].frontThickness = "1 parsec-ish";
    check_error( s, Field::LayerFront, 1, "dgi-err-invalid", "dgi-fld-layer-front", "The layer front thickness is not a valid distance." );

    // A generic attenuator is an areal density: it needs a thickness to be spread over
    s = cylinder_state();
    s.layers[0] = make_layer( "AN=13, AD=0.27 g/cm2", "", "", "" );
    check_error( s, Field::LayerFront, 0, "dgi-err-layer", "", "" );
  }

  // The collimator
  {
    DetectorGeometryState s = cylinder_state();
    s.hasCollimator = true;
    s.collimatorMaterial = "Pb";
    check_error( s, Field::CollimatorThickness, -1, "dgi-err-missing", "dgi-fld-coll-thick",
                 "Please enter the collimator thickness." );

    s.collimatorThickness = "2 cm";
    s.collimatorExtension = "far";
    check_error( s, Field::CollimatorExtension, -1, "dgi-err-invalid", "dgi-fld-coll-ext",
                 "The collimator extension is not a valid distance." );

    // A collimator of nothing is not a collimator
    s.collimatorExtension = "";
    for( const char * const nothing : { "", "vacuum", "galactic vacuum", "NotAMaterial" } )
    {
      s.collimatorMaterial = nothing;
      const StateError e = error_of( s );
      BOOST_CHECK_MESSAGE( e.field == Field::CollimatorMaterial, "for collimator material '" << nothing << "'" );
      BOOST_CHECK_EQUAL( e.msgId, "dgi-err-material" );
      BOOST_CHECK_EQUAL( e.argText, string(nothing) );
    }
  }
}//BOOST_AUTO_TEST_CASE( input_errors )


BOOST_AUTO_TEST_CASE( layer_materials )
{
  set_data_dir();
  const shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
  BOOST_REQUIRE( matdb );

  DetectorGeometryState state = cylinder_state();
  state.layers.clear();
  state.layers.push_back( make_layer( "", "4 mm", "4 mm" ) );                        //a gap: no material
  state.layers.push_back( make_layer( "  ", "", "" ) );                               //a blank row: skipped
  state.layers.push_back( make_layer( "AN=13, AD=0.27 g/cm2", "1 mm", "" ) );        //a generic attenuator
  state.layers.push_back( make_layer( "Fe (iron)", "0.5 mm", "0.5 mm" ) );           //by name
  state.layers.push_back( make_layer( "C0.5H0.5 d=1.2", "", "2 mm" ) );              //by formula
  state.layers.push_back( make_layer( "Cu", "", "", "3 mm" ) );                      //only a back plate

  const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( state );
  BOOST_REQUIRE_EQUAL( gd.layers.size(), 5u );
  BOOST_REQUIRE_EQUAL( gd.materials.size(), 6u );

  const auto material_of = [&gd]( const size_t layer ) -> const ceelo::MaterialSpec & {
    return gd.materials.at( static_cast<size_t>( gd.layers.at(layer).material_index ) );
  };

  BOOST_CHECK_EQUAL( material_of(0).name, CeeLoUtils::vacuumMaterialSpec().name );
  BOOST_CHECK_LT( material_of(0).density_g_per_cm3, 1.0E-10 );

  // 0.27 g/cm2 over the 1 mm it was given
  BOOST_CHECK_CLOSE( material_of(1).density_g_per_cm3, 2.7, 1.0E-6 );
  BOOST_CHECK_CLOSE( gd.layers[1].front_thickness_cm, 0.1, 1.0E-9 );
  BOOST_CHECK_SMALL( gd.layers[1].side_thickness_cm, 1.0E-12 );

  // The areal density can be in other units, but one that can not be read is an error, not g/cm2
  DetectorGeometryState generic = cylinder_state();
  generic.layers[0] = make_layer( "AN=13, AD=270 mg/cm2", "1 mm", "" );
  BOOST_CHECK_CLOSE( DetectorGeometryCalc::toDescriptor( generic ).materials.at(1).density_g_per_cm3, 2.7, 1.0E-6 );
  for( const char * const name : { "AN=13, AD=270 lb/ft2", "AN=13, AD=1,5 g/cm2", "AN 13, AD=2" } )
  {
    generic.layers[0].material = name;
    const StateError e = error_of( generic );
    BOOST_CHECK( e.field == Field::LayerMaterial );
    BOOST_CHECK_EQUAL( e.argText, name );
  }

  const shared_ptr<const Material> iron = matdb->material( "Fe (iron)" );
  BOOST_REQUIRE( iron );
  BOOST_CHECK_CLOSE( material_of(2).density_g_per_cm3, iron->density / (PhysicalUnits::g/PhysicalUnits::cm3), 1.0E-6 );

  BOOST_CHECK_CLOSE( material_of(3).density_g_per_cm3, 1.2, 1.0E-4 );
  BOOST_CHECK_EQUAL( material_of(3).composition.size(), 2u );

  BOOST_CHECK_SMALL( gd.layers[4].front_thickness_cm, 1.0E-12 );
  BOOST_CHECK_CLOSE( gd.layer_back_thickness_cm( 4 ), 0.3, 1.0E-9 );

  // A layer that came with a descriptor keeps the material it came with while its name is
  //  unchanged - even one MaterialDB has never heard of
  ceelo::MaterialSpec alloy = material_of( 2 );
  alloy.name = "Supplier alloy 7";
  alloy.density_g_per_cm3 = 7.77;

  DetectorGeometryState seeded = cylinder_state();
  seeded.layers[0].material = "Supplier alloy 7";
  seeded.layers[0].seededName = "Supplier alloy 7";
  seeded.layers[0].seeded = make_shared<const ceelo::MaterialSpec>( alloy );
  const ceelo::GeometryDescriptor seeded_gd = DetectorGeometryCalc::toDescriptor( seeded );
  BOOST_REQUIRE_EQUAL( seeded_gd.materials.size(), 2u );
  BOOST_CHECK_EQUAL( seeded_gd.materials[1].name, "Supplier alloy 7" );
  BOOST_CHECK_CLOSE( seeded_gd.materials[1].density_g_per_cm3, 7.77, 1.0E-9 );

  // ...but once the name is edited, the name is what counts
  seeded.layers[0].material = "Al";
  BOOST_CHECK_CLOSE( DetectorGeometryCalc::toDescriptor( seeded ).materials[1].density_g_per_cm3, 2.70, 1.0 );
  seeded.layers[0].material = "Supplier alloy 8";
  BOOST_CHECK( error_of( seeded ).field == Field::LayerMaterial );

  // Spaces around the name, which a file can have, do not count as an edit, whichever way they came
  alloy.name = " Supplier alloy 7 ";
  seeded.layers[0].seeded = make_shared<const ceelo::MaterialSpec>( alloy );
  seeded.layers[0].seededName = alloy.name;
  for( const char * const name : { " Supplier alloy 7 ", "Supplier alloy 7" } )
  {
    seeded.layers[0].material = name;
    BOOST_CHECK_CLOSE( DetectorGeometryCalc::toDescriptor( seeded ).materials[1].density_g_per_cm3, 7.77, 1.0E-9 );
  }

  // A collimator
  DetectorGeometryState collimated = cylinder_state();
  collimated.hasCollimator = true;
  collimated.collimatorMaterial = "Pb";
  collimated.collimatorThickness = "2 cm";
  collimated.collimatorExtension = "3 cm";
  const ceelo::GeometryDescriptor coll_gd = DetectorGeometryCalc::toDescriptor( collimated );
  BOOST_REQUIRE( coll_gd.collimator );
  BOOST_CHECK_CLOSE( coll_gd.collimator->side_thickness_cm, 2.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( coll_gd.collimator->z_start_cm, -3.0, 1.0E-9 );
  BOOST_CHECK_CLOSE( coll_gd.collimator->z_end_cm, 5.5, 1.0E-9 );
  BOOST_CHECK_CLOSE( coll_gd.materials.at( static_cast<size_t>(coll_gd.collimator->material_index) ).density_g_per_cm3,
                     11.35, 1.0 );
}//BOOST_AUTO_TEST_CASE( layer_materials )


// The areal density of an imported generic attenuator is what its text says, whatever its thickness is changed to
BOOST_AUTO_TEST_CASE( seeded_generic_attenuator )
{
  set_data_dir();

  // What importing a GADRAS detector gives; the last gives no setback, so its layer is a 10 um one
  for( const string name : { "NaI 1x1", "LaBr 10%", "NaI 12%" } )
  {
    const string path = SpecUtils::append_path( SpecUtils::append_path( InterSpec::staticDataDirectory(),
                                                "GenericGadrasDetectors/" + name ), "Detector.dat" );
    vector<string> notes;
    const ceelo::GeometryDescriptor gd = CeeLoUtils::buildGadrasGeometry( GadrasDetectorDat::fromFile( path ), notes );

    DetectorGeometryState state = DetectorGeometryCalc::fromDescriptor( gd );
    BOOST_REQUIRE( !state.layers.empty() );
    DetectorGeometryState::Layer &layer = state.layers[0];
    double an = 0.0, ad = 0.0;
    BOOST_REQUIRE_MESSAGE( CeeLoUtils::parseGenericAttenuatorName( layer.material, an, ad ), layer.material );

    const auto areal_density = [&state]() -> double {
      const ceelo::GeometryDescriptor made = DetectorGeometryCalc::toDescriptor( state );
      return made.layers.at(0).front_thickness_cm
             * made.materials.at( static_cast<size_t>( made.layers[0].material_index ) ).density_g_per_cm3;
    };

    // Unedited, its material is exactly what the file gave
    const ceelo::GeometryDescriptor same = DetectorGeometryCalc::toDescriptor( state );
    BOOST_CHECK_EQUAL( same.materials.at(1).density_g_per_cm3, gd.materials.at(1).density_g_per_cm3 );
    BOOST_CHECK_CLOSE( areal_density(), ad, 0.1 );

    for( const char * const thickness : { "2 mm", "1.5 cm", "20 um" } )
    {
      layer.frontThickness = layer.sideThickness = thickness;
      BOOST_CHECK_CLOSE( areal_density(), ad, 1.0E-6 );
    }
  }//for( loop over detectors )
}//BOOST_AUTO_TEST_CASE( seeded_generic_attenuator )


// A planar detector's dead layer on its back is part of its geometry, as the front and side ones are
BOOST_AUTO_TEST_CASE( back_dead_layer )
{
  set_data_dir();

  DetectorGeometryState state = cylinder_state();
  state.deadBack = "0.6 mm";
  const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( state );
  BOOST_REQUIRE( gd.dead_layer );
  BOOST_CHECK_CLOSE( gd.dead_layer->back, 0.06, 1.0E-9 );
  BOOST_CHECK_EQUAL( gd.dead_layer->front, 0.0 );
  check_same( gd, DetectorGeometryCalc::toDescriptor( DetectorGeometryCalc::fromDescriptor( gd ) ) );

  DetectorGeometryState other = state;
  other.deadBack = "";
  BOOST_CHECK( other != state );

  // The other shapes, with other dead layers
  for( DetectorGeometryState s : { coaxial_state(), box_state() } )
  {
    s.deadFront = "0.3 um";
    s.deadBack = "0.5 mm";
    const ceelo::GeometryDescriptor made = DetectorGeometryCalc::toDescriptor( s );
    BOOST_REQUIRE( made.dead_layer );
    BOOST_CHECK_CLOSE( made.dead_layer->back, 0.05, 1.0E-9 );
    check_same( made, DetectorGeometryCalc::toDescriptor( DetectorGeometryCalc::fromDescriptor( made ) ) );
  }
}//BOOST_AUTO_TEST_CASE( back_dead_layer )


BOOST_AUTO_TEST_CASE( from_descriptor )
{
  set_data_dir();

  DetectorGeometryState collimated = coaxial_state();
  collimated.hasCollimator = true;
  collimated.collimatorMaterial = "Pb";
  collimated.collimatorThickness = "2 cm";
  collimated.collimatorExtension = "3 cm";

  DetectorGeometryState generic = cylinder_state();
  generic.layers.push_back( make_layer( "AN=26, AD=1.5 g/cm2", "2 mm", "2 mm" ) );

  for( const DetectorGeometryState &state : { cylinder_state(), coaxial_state(), box_state(), collimated, generic } )
  {
    const ceelo::GeometryDescriptor gd = DetectorGeometryCalc::toDescriptor( state );

    string substituted = "unset";
    const DetectorGeometryState back = DetectorGeometryCalc::fromDescriptor( gd, 6, &substituted );
    BOOST_CHECK( substituted.empty() );
    BOOST_CHECK_EQUAL( back.shape, state.shape );
    BOOST_CHECK_EQUAL( back.crystalMaterial, state.crystalMaterial );
    BOOST_CHECK_EQUAL( back.boreRounded, state.boreRounded );
    BOOST_CHECK_EQUAL( back.hasCollimator, state.hasCollimator );
    BOOST_CHECK( !back.seededFromDiameterGuess );
    BOOST_CHECK( !back.layers.empty() );  //there is always a row to type into

    // Every layer carries the material it came with
    for( const DetectorGeometryState::Layer &layer : back.layers )
    {
      if( gd.layers.empty() )
      {
        BOOST_CHECK( !layer.seeded && layer.material.empty() );
      }else
      {
        BOOST_REQUIRE( layer.seeded );
        BOOST_CHECK_EQUAL( layer.material, layer.seeded->name );
        BOOST_CHECK_EQUAL( layer.seededName, layer.seeded->name );
      }
    }//for( loop over layers )

    // ...and it describes the same detector
    check_same( gd, DetectorGeometryCalc::toDescriptor( back ) );
  }//for( loop over states )

  // The default four decimal places lose a little; more keep more
  DetectorGeometryState fine = coaxial_state();
  fine.dim1 = "63.512345 mm";
  const ceelo::GeometryDescriptor coax = DetectorGeometryCalc::toDescriptor( fine );
  const double radius = coax.cylinder_dims().radius_cm;
  const double four = DetectorGeometryCalc::toDescriptor( DetectorGeometryCalc::fromDescriptor( coax ) ).cylinder_dims().radius_cm;
  const double eight = DetectorGeometryCalc::toDescriptor( DetectorGeometryCalc::fromDescriptor( coax, 8 ) ).cylinder_dims().radius_cm;
  BOOST_CHECK_CLOSE( four, radius, 1.0E-3 );
  BOOST_CHECK_GT( fabs( four - radius ), 1.0E-7 );
  BOOST_CHECK_SMALL( eight - radius, 1.0E-8 );

  // A crystal that is not one on offer is replaced with NaI, and the caller told
  ceelo::GeometryDescriptor odd = DetectorGeometryCalc::toDescriptor( cylinder_state() );
  odd.materials[0].name = "Unobtainium";
  string substituted;
  const DetectorGeometryState odd_state = DetectorGeometryCalc::fromDescriptor( odd, 4, &substituted );
  BOOST_CHECK_EQUAL( substituted, "Unobtainium" );
  BOOST_CHECK_EQUAL( odd_state.crystalMaterial, crystal_index( "NaI" ) );

  BOOST_CHECK_EQUAL( DetectorGeometryCalc::crystalIndexForMaterialName( "Unobtainium" ), -1 );
  BOOST_CHECK_EQUAL( DetectorGeometryCalc::crystalIndexForMaterialName( CeeLoUtils::gadrasCrystalMaterial( "HPGe" ).name ),
                     crystal_index( "HPGe" ) );

  // A descriptor too short for its shape leaves the dimensions blank
  ceelo::GeometryDescriptor empty;
  const DetectorGeometryState empty_state = DetectorGeometryCalc::fromDescriptor( empty );
  BOOST_CHECK( empty_state.dim1.empty() && empty_state.dim2.empty() && empty_state.dim3.empty() );
  BOOST_CHECK( error_of( empty_state ).field == Field::Dim1 );
}//BOOST_AUTO_TEST_CASE( from_descriptor )


// The form is the same thing with widgets: what it builds, what it shows for a descriptor, and
//  what it says is wrong (in the user's language, pointing at the input), all agree.
BOOST_AUTO_TEST_CASE( form_agrees )
{
  SessionFixture session;
  InterSpec * const viewer = session.m_app->viewer();

  std::unique_ptr<DetectorGeometryInput> form = std::make_unique<DetectorGeometryInput>( viewer );

  DetectorGeometryState collimated = coaxial_state();
  collimated.hasCollimator = true;
  collimated.collimatorMaterial = "Pb";
  collimated.collimatorThickness = "2 cm";
  collimated.collimatorExtension = "3 cm";

  DetectorGeometryState planar = cylinder_state();
  planar.deadBack = "0.6 mm";

  for( const DetectorGeometryState &state : { cylinder_state(), coaxial_state(), collimated, box_state(), planar } )
  {
    // What is typed into the form is what it converts
    form->setState( state );
    BOOST_CHECK( form->currentState() == state );
    BOOST_REQUIRE( form->isValid() );
    const ceelo::GeometryDescriptor expected = DetectorGeometryCalc::toDescriptor( state );
    const ceelo::GeometryDescriptor from_form = form->toDescriptor();
    BOOST_CHECK_EQUAL( from_form.to_xml_string(), expected.to_xml_string() );

    // What the form shows for a descriptor is DetectorGeometryCalc::fromDescriptor of it
    form->setFromDescriptor( expected );
    DetectorGeometryState shown = form->currentState();
    DetectorGeometryState calc = DetectorGeometryCalc::fromDescriptor( expected );
    BOOST_REQUIRE_EQUAL( shown.layers.size(), calc.layers.size() );
    for( size_t i = 0; i < shown.layers.size(); ++i )
    {
      // Each made its own copy of the layer's material
      BOOST_CHECK_EQUAL( static_cast<bool>(shown.layers[i].seeded), static_cast<bool>(calc.layers[i].seeded) );
      if( shown.layers[i].seeded && calc.layers[i].seeded )
        BOOST_CHECK_EQUAL( shown.layers[i].seeded->name, calc.layers[i].seeded->name );
      shown.layers[i].seeded.reset();
      calc.layers[i].seeded.reset();
    }
    BOOST_CHECK_EQUAL( shown.dim1, calc.dim1 );
    BOOST_CHECK_EQUAL( shown.dim2, calc.dim2 );
    BOOST_CHECK_EQUAL( shown.dim3, calc.dim3 );
    BOOST_CHECK_EQUAL( shown.bulletRadius, calc.bulletRadius );
    BOOST_CHECK_EQUAL( shown.boreDiam, calc.boreDiam );
    BOOST_CHECK_EQUAL( shown.boreDepth, calc.boreDepth );
    BOOST_CHECK_EQUAL( shown.deadFront, calc.deadFront );
    BOOST_CHECK_EQUAL( shown.deadSide, calc.deadSide );
    BOOST_CHECK_EQUAL( shown.deadBack, calc.deadBack );
    BOOST_CHECK_EQUAL( shown.collimatorMaterial, calc.collimatorMaterial );
    BOOST_CHECK_EQUAL( shown.collimatorThickness, calc.collimatorThickness );
    BOOST_CHECK_EQUAL( shown.collimatorExtension, calc.collimatorExtension );
    BOOST_CHECK_MESSAGE( shown == calc, "The form's state for a descriptor differs from fromDescriptor()'s" );

    // Start the next one from a clean form
    form = std::make_unique<DetectorGeometryInput>( viewer );
  }//for( loop over states )


  // Errors: the form's message is the English one (this session's language), and it points at the
  //  input at fault - told here by the text that input holds, which nothing else does
  struct BadState{ DetectorGeometryState state; bool same_text; string field_text; };
  vector<BadState> bad;
  {
    DetectorGeometryState s = cylinder_state();
    s.dim1 = "";
    bad.push_back( { s, true, "" } );
    s = cylinder_state();
    s.dim1 = "wide";
    bad.push_back( { s, true, "wide" } );
    s = cylinder_state();
    s.dim2 = "abc";
    bad.push_back( { s, true, "abc" } );
    s = box_state();
    s.dim3 = "-3 cm";
    bad.push_back( { s, true, "-3 cm" } );
    s = cylinder_state();
    s.bulletRadius = "round";
    bad.push_back( { s, true, "round" } );
    s = cylinder_state();
    s.deadSide = "thin";
    bad.push_back( { s, true, "thin" } );
    s = cylinder_state();
    s.deadBack = "behind";
    bad.push_back( { s, true, "behind" } );
    s = coaxial_state();
    s.boreDepth = "";
    bad.push_back( { s, true, "" } );
    s = coaxial_state();
    s.boreDiam = "7 cm";
    bad.push_back( { s, true, "7 cm" } );
    s = coaxial_state();
    s.boreDepth = "71 mm";
    bad.push_back( { s, true, "71 mm" } );
    s = coaxial_state();
    s.layers[1].frontThickness = s.layers[1].sideThickness = s.layers[1].backThickness = "";
    bad.push_back( { s, true, "" } );
    s = coaxial_state();
    s.layers[1].material = "Unobtainium";
    bad.push_back( { s, true, "Unobtainium" } );
    s = coaxial_state();
    s.layers[0].frontThickness = "front?";
    bad.push_back( { s, true, "front?" } );
    s = coaxial_state();
    s.layers[0].sideThickness = "thick";
    bad.push_back( { s, true, "thick" } );
    s = coaxial_state();
    s.layers[1].sideThickness = "thicker";
    bad.push_back( { s, true, "thicker" } );
    s = coaxial_state();
    s.layers[1].backThickness = "back?";
    bad.push_back( { s, true, "back?" } );
    s = cylinder_state();
    s.hasCollimator = true;
    s.collimatorMaterial = "Pb";
    bad.push_back( { s, true, "" } );
    s.collimatorThickness = "2 cm";
    s.collimatorExtension = "far";
    bad.push_back( { s, true, "far" } );
    s.collimatorExtension = "";
    s.collimatorMaterial = "NotAMaterial";
    bad.push_back( { s, true, "NotAMaterial" } );
    // A shape problem: CeeLo's own words for tools, the form's for the user
    s = cylinder_state();
    s.deadFront = "10 cm";
    bad.push_back( { s, false, "10 cm" } );
    s = cylinder_state();
    s.bulletRadius = "4 cm";
    bad.push_back( { s, false, "4 cm" } );
  }

  for( const BadState &b : bad )
  {
    const StateError expected = error_of( b.state );
    form->setState( b.state );
    BOOST_CHECK( !form->isValid() );

    try
    {
      form->toDescriptor();
      BOOST_ERROR( "The form converted a state that should not: " << expected.what() );
    }catch( DetectorGeometryInput::FieldError &e )
    {
      BOOST_CHECK_MESSAGE( e.field(), "No input pointed at for: " << e.what() );
      const Wt::WLineEdit * const edit = dynamic_cast<const Wt::WLineEdit *>( e.field() );
      BOOST_CHECK_MESSAGE( edit, "Not a text input pointed at for: " << e.what() );
      if( edit )
        BOOST_CHECK_MESSAGE( edit->text().toUTF8() == b.field_text,
                             "The wrong input ('" << edit->text().toUTF8() << "', not '" << b.field_text
                             << "') is pointed at for: " << e.what() );
      BOOST_CHECK_MESSAGE( !SpecUtils::contains( e.what(), "??" ), "Message not found: " << e.what() );
      if( b.same_text )
        BOOST_CHECK_EQUAL( string(e.what()), string(expected.what()) );
      else
        BOOST_CHECK( !string(e.what()).empty() );
    }catch( std::exception &e )
    {
      BOOST_ERROR( "Expected a FieldError, got: " << e.what() );
    }
  }//for( loop over bad states )

  // A number typed without a unit is in cm, and is shown to be
  {
    DetectorGeometryState s = cylinder_state();
    s.dim1 = "wide";
    form->setState( s );
    Wt::WLineEdit * const edit = dynamic_cast<Wt::WLineEdit *>( form->problemField() );
    BOOST_REQUIRE( edit );
    edit->setText( " 3.6" );
    edit->changed().emit();
    BOOST_CHECK_EQUAL( edit->text().toUTF8(), "3.6 cm" );
    BOOST_REQUIRE( form->isValid() );
    BOOST_CHECK_CLOSE( form->toDescriptor().cylinder_dims().radius_cm, 1.8, 1.0E-9 );
    BOOST_CHECK_CLOSE( form->enteredDiameter(), 3.6*PhysicalUnits::cm, 1.0E-9 );

    for( const char * const other : { "36 mm", "", "3,6", "3.6 cn" } )  //these are left as typed
    {
      edit->setText( other );
      edit->changed().emit();
      BOOST_CHECK_EQUAL( edit->text().toUTF8(), string(other) );
    }
  }

  // Aperture plates have no input, so the user is told they are left out
  {
    ceelo::GeometryDescriptor plated = DetectorGeometryCalc::toDescriptor( cylinder_state() );
    plated.aperture_plates.push_back( ceelo::AperturePlateSpec{ 1, 0.5, 5.0, -2.0, -1.0 } );
    form->setFromDescriptor( plated );
    BOOST_CHECK( form->toDescriptor().aperture_plates.empty() );
    BOOST_CHECK( SpecUtils::icontains( form->currentState().importNotes, "aperture" ) );
  }

  form.reset();
}//BOOST_AUTO_TEST_CASE( form_agrees )
