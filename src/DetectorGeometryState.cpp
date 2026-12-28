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
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <algorithm>
#include <stdexcept>

#include "SandiaDecay.h"

#include "SpecUtils/StringAlgo.h"

// CeeLo (external_libs/CeeLo/src)
#include "materials/Material.h"
#include "geometry/GeometryDescriptor.h"

#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorGeometryState.h"

using namespace std;

namespace
{
  using DetectorGeometryCalc::Field;
  using DetectorGeometryCalc::StateError;

  /** Parses a user distance string to cm; throws a StateError naming the field (`field_id` is the
   message id of its name, `field_name` that name in English) on invalid input.
   */
  double distance_cm( const string &text, const Field field, const int layer,
                      const char *field_id, const char *field_name,
                      const bool allow_zero_or_empty )
  {
    const string txt = SpecUtils::trim_copy( text );
    if( txt.empty() )
    {
      if( allow_zero_or_empty )
        return 0.0;
      throw StateError( "Please enter the " + string(field_name) + ".", field, layer,
                        "dgi-err-missing", field_id );
    }

    double dist = -1.0;
    try
    {
      dist = PhysicalUnits::stringToDistance( txt );
    }catch( std::exception & )
    {
    }

    if( std::isnan(dist) || std::isinf(dist) || (dist < 0.0) || (!allow_zero_or_empty && (dist <= 0.0)) )
      throw StateError( "The " + string(field_name) + " is not a valid distance.", field, layer,
                        "dgi-err-invalid", field_id );

    return dist / PhysicalUnits::cm;
  }//distance_cm(...)


  /** A material by name, else by chemical formula ("C0.5H0.5 d=1.2"), else nullptr.
   `MaterialDB::material()` throws on a miss rather than returning null, which is
   what the catch is for - without it the formula fallback is never reached.
   */
  shared_ptr<const Material> lookup_material( const shared_ptr<const MaterialDB> &matDb,
                                              const string &name )
  {
    if( !matDb || name.empty() )
      return nullptr;

    try
    {
      return matDb->material( name );
    }catch( std::exception & )
    {
    }

    try
    {
      const SandiaDecay::SandiaDecayDataBase * const nucDb = DecayDataBaseServer::database();
      return matDb->materialFromChemicalFormula( name, nucDb );
    }catch( std::exception & )
    {
    }

    return nullptr;
  }//lookup_material(...)


  /** The material of the crystal at `index` of CeeLoUtils::crystalMaterialNames(); throws a
   StateError when there is no such crystal. */
  ceelo::MaterialSpec crystal_material_spec( const int index )
  {
    const vector<string> &names = CeeLoUtils::crystalMaterialNames();
    if( (index < 0) || (index >= static_cast<int>(names.size())) )
      throw StateError( "Please select a crystal material.", Field::CrystalMaterial, -1, "dgi-err-crystal" );

    try
    {
      return CeeLoUtils::gadrasCrystalMaterial( names[static_cast<size_t>(index)] );
    }catch( std::exception &e )
    {
      throw StateError( e.what(), Field::CrystalMaterial, -1, "" );
    }
  }//crystal_material_spec(...)


  StateError material_error( const string &mat_name, const Field field, const int layer )
  {
    StateError error( "Material '" + mat_name + "' was not found in the material database.",
                      field, layer, "dgi-err-material" );
    error.argText = mat_name;
    error.hasArgText = true;
    return error;
  }//material_error(...)


  string cm_to_str( const double cm, const int decimals )
  {
    return PhysicalUnits::printToBestLengthUnits( cm * PhysicalUnits::cm, decimals );
  }//cm_to_str(...)
}//namespace


bool DetectorGeometryState::Layer::operator==( const Layer &rhs ) const
{
  return (material == rhs.material)
         && (frontThickness == rhs.frontThickness)
         && (sideThickness == rhs.sideThickness)
         && (backThickness == rhs.backThickness)
         && (seeded == rhs.seeded)
         && (seededName == rhs.seededName);
}//DetectorGeometryState::Layer::operator==


bool DetectorGeometryState::operator==( const DetectorGeometryState &rhs ) const
{
  return (shape == rhs.shape)
         && (crystalMaterial == rhs.crystalMaterial)
         && (dim1 == rhs.dim1) && (dim2 == rhs.dim2) && (dim3 == rhs.dim3)
         && (bulletRadius == rhs.bulletRadius)
         && (boreDiam == rhs.boreDiam) && (boreDepth == rhs.boreDepth)
         && (deadFront == rhs.deadFront) && (deadSide == rhs.deadSide) && (deadBack == rhs.deadBack)
         && (boreRounded == rhs.boreRounded)
         && (hasCollimator == rhs.hasCollimator)
         && (collimatorMaterial == rhs.collimatorMaterial)
         && (collimatorThickness == rhs.collimatorThickness)
         && (collimatorExtension == rhs.collimatorExtension)
         && (layers == rhs.layers)
         && (seededFromDiameterGuess == rhs.seededFromDiameterGuess)
         && (importNotes == rhs.importNotes);
}//DetectorGeometryState::operator==


namespace DetectorGeometryCalc
{

StateError::StateError( const std::string &english, const Field field_, const int layer_,
                        const std::string &msgId_, const std::string &argMsgId_ )
  : std::runtime_error( english ),
    field( field_ ),
    layer( layer_ ),
    msgId( msgId_ ),
    argMsgId( argMsgId_ ),
    argText(),
    hasArgText( false ),
    problem()
{
}//StateError constructor


int crystalIndexForMaterialName( const std::string &name )
{
  const int ncrystals = static_cast<int>( CeeLoUtils::crystalMaterialNames().size() );
  for( int i = 0; i < ncrystals; ++i )
  {
    try
    {
      if( crystal_material_spec(i).name == name )
        return i;
    }catch( std::exception & )
    {
    }
  }//for( loop over the crystals )

  return -1;
}//crystalIndexForMaterialName(...)


ceelo::GeometryDescriptor toDescriptor( const DetectorGeometryState &state )
{
  ceelo::GeometryDescriptor gd;

  if( (state.shape < 0) || (state.shape > 2) )
    throw StateError( "The shape must be a cylinder, coaxial, or rectangular.", Field::Shape, -1, "" );

  const bool coax = (state.shape == 1);
  const bool box = (state.shape == 2);

  gd.materials.push_back( crystal_material_spec( state.crystalMaterial ) );
  gd.crystal_material_index = 0;

  double crystal_len = 0.0;
  if( box )
  {
    const double width = distance_cm( state.dim1, Field::Dim1, -1, "dgi-fld-width", "width", false );
    const double height = distance_cm( state.dim2, Field::Dim2, -1, "dgi-fld-height", "height", false );
    crystal_len = distance_cm( state.dim3, Field::Dim3, -1, "dgi-fld-length", "length", false );
    //The form takes full width/height/length; CeeLo wants the two transverse
    //  extents halved and the axial one left full (CRYSTAL DIMENSION CONVENTION).
    gd.set_dimensions( ceelo::BoxDims{ 0.5*width, 0.5*height, crystal_len } );
    gd.symmetry = ceelo::ResponseSymmetry::Quadrant;
  }else
  {
    const double diam = distance_cm( state.dim1, Field::Dim1, -1, "dgi-fld-diameter", "diameter", false );
    crystal_len = distance_cm( state.dim2, Field::Dim2, -1, "dgi-fld-length", "length", false );
    gd.set_dimensions( ceelo::CylinderDims{ 0.5*diam, crystal_len } );
    gd.symmetry = ceelo::ResponseSymmetry::Axial;

    //Read before the bore, so the bore checks below see the final crystal profile
    gd.bullet_radius_cm = distance_cm( state.bulletRadius, Field::BulletRadius, -1,
                                       "dgi-fld-fillet", "front edge fillet radius", true );

    if( coax )
    {
      const double bore_diam = distance_cm( state.boreDiam, Field::BoreDiameter, -1,
                                            "dgi-fld-bore-diam", "bore diameter", true );
      const double bore_depth = distance_cm( state.boreDepth, Field::BoreDepth, -1,
                                             "dgi-fld-bore-depth", "bore depth", true );
      if( (bore_diam > 0.0) != (bore_depth > 0.0) )
        throw StateError( "Please give both a bore diameter and depth (or neither).",
                          (bore_diam > 0.0) ? Field::BoreDepth : Field::BoreDiameter, -1, "dgi-err-bore" );
      if( bore_diam > 0.0 )
      {
        if( 0.5*bore_diam >= 0.5*diam )
          throw StateError( "The bore must be smaller than the crystal.", Field::BoreDiameter, -1,
                            "dgi-err-bore-size" );
        if( bore_depth >= crystal_len )
          throw StateError( "The bore must be smaller than the crystal.", Field::BoreDepth, -1,
                            "dgi-err-bore-size" );
        gd.bore = ceelo::BoreHoleConfig{ 0.5*bore_diam, bore_depth, state.boreRounded };
      }
    }//if( coax )
  }//if( box ) / else

  //Dead layer applies to any shape; for a box the side thickness is on all four side faces
  {
    const double dead_front = distance_cm( state.deadFront, Field::DeadFront, -1,
                                           "dgi-fld-dead-front", "front dead layer", true );
    const double dead_side = distance_cm( state.deadSide, Field::DeadSide, -1,
                                          "dgi-fld-dead-side", "side dead layer", true );
    const double dead_back = distance_cm( state.deadBack, Field::DeadBack, -1,
                                          "dgi-fld-dead-back", "back dead layer", true );
    if( (dead_front > 0.0) || (dead_side > 0.0) || (dead_back > 0.0) )
      gd.dead_layer = ceelo::DeadLayerConfig{ dead_front, dead_side, dead_back };
  }

  //Everything CeeLo asserts on (fillet vs radius/length/dead layer, bore vs
  //  fillet and vs the active radius), checked once from the library's own
  //  list, so this and the ANGLE import can't disagree about what's legal.
  //  Those preconditions are asserts, so without this a release build would
  //  silently trace garbage instead of telling the user what's wrong.
  {
    const vector<ceelo::GeometryProblem> problems = gd.problems();
    if( !problems.empty() )
    {
      // The input to point the user at
      Field field = Field::None;
      switch( problems.front() )
      {
        case ceelo::GeometryProblem::DimensionsMissing:     field = Field::Dim1;         break;
        case ceelo::GeometryProblem::CrystalMaterialMissing: field = Field::CrystalMaterial; break;
        case ceelo::GeometryProblem::DeadLayerNotFinite:    field = Field::DeadFront;    break;
        case ceelo::GeometryProblem::DeadLayerTooThick:
          //Point at the side layer when the length still has room - it is the side that ran out
          if( gd.dead_layer && ((crystal_len - gd.dead_layer->front - gd.dead_layer->back) > 0.0) )
            field = Field::DeadSide;
          else
            field = (gd.dead_layer && (gd.dead_layer->back > gd.dead_layer->front)) ? Field::DeadBack : Field::DeadFront;
          break;
        case ceelo::GeometryProblem::BulletOnNonCylinder:
        case ceelo::GeometryProblem::BulletNotFinite:
        case ceelo::GeometryProblem::BulletTooWide:
        case ceelo::GeometryProblem::BulletTooLong:
        case ceelo::GeometryProblem::BulletNoDeadLayerRoom: field = Field::BulletRadius; break;
        case ceelo::GeometryProblem::BoreOnNonCylinder:
        case ceelo::GeometryProblem::BoreNotFinite:
        case ceelo::GeometryProblem::BoreTooWide:
        case ceelo::GeometryProblem::BoreTooDeep:
        case ceelo::GeometryProblem::BoreTipTooBlunt:
        case ceelo::GeometryProblem::BoreOutsideFillet:
        case ceelo::GeometryProblem::BoreInsideDeadLayer:   field = Field::BoreDiameter; break;
        case ceelo::GeometryProblem::LayerInvalid:          field = Field::None; break;  //layers are added below
        case ceelo::GeometryProblem::AperturePlateInvalid:  field = Field::None; break;  //not editable here
        case ceelo::GeometryProblem::MaterialInvalid:       field = Field::CrystalMaterial; break;  //layers are added below
      }//switch( problems.front() )

      StateError error( ceelo::to_string( problems.front() ), field, -1,
                        CeeLoUtils::geometryProblemMsgId( problems.front() ) );
      error.problem = problems.front();
      throw error;
    }//if( !problems.empty() )
  }

  // Loaded here if nothing has needed it yet (a tool may be the first thing to ask for a material)
  shared_ptr<const MaterialDB> matDb;
  try
  {
    matDb = MaterialDB::instance();
  }catch( std::exception & )
  {
    //No material data: only vacuum gaps and generic attenuators can be resolved
  }

  // Back plate of each entry of gd.layers; applied once every layer (and the collimator) is in
  //  place, innermost first, since each one moves the backs of everything outside it.
  vector<double> back_thicknesses;

  for( size_t layer_index = 0; layer_index < state.layers.size(); ++layer_index )
  {
    const DetectorGeometryState::Layer &layer = state.layers[layer_index];
    const int layer_num = static_cast<int>( layer_index );

    string mat_name = layer.material;
    SpecUtils::trim( mat_name );
    const double front = distance_cm( layer.frontThickness, Field::LayerFront, layer_num,
                                      "dgi-fld-layer-front", "layer front thickness", true );
    const double side = distance_cm( layer.sideThickness, Field::LayerSide, layer_num,
                                     "dgi-fld-layer-side", "layer side thickness", true );
    const double back = distance_cm( layer.backThickness, Field::LayerBack, layer_num,
                                     "dgi-fld-layer-back", "layer back thickness", true );

    if( mat_name.empty() && (front <= 0.0) && (side <= 0.0) && (back <= 0.0) )
      continue;  //blank row

    const char * const no_thickness_msg = "Each layer needs a front, side and/or back thickness"
                                          " (a blank material means a vacuum gap).";
    if( (front <= 0.0) && (side <= 0.0) && (back <= 0.0) )
      throw StateError( no_thickness_msg, Field::LayerFront, layer_num, "dgi-err-layer" );

    back_thicknesses.push_back( back );

    // A generic attenuator - "AN=13.2, AD=1.35 g/cm2" - is not a material name
    //  and never will resolve as one; it is how a GADRAS import expresses a
    //  layer the file gives only an effective atomic number and an areal density
    //  for.  Its density is whatever gives that areal density over its thickness.
    double gen_an = 0.0, gen_ad = 0.0;
    const bool is_generic = CeeLoUtils::parseGenericAttenuatorName( mat_name, gen_an, gen_ad );
    const double gen_thickness = (front > 0.0) ? front : ((side > 0.0) ? side : back);

    // A layer seeded from an imported descriptor may name a material this
    //  session's MaterialDB has never heard of (an ANGLE file defines its own
    //  materials inline, for instance).  As long as the user has not changed the
    //  name - or, of a generic attenuator, the thickness, to the precision both
    //  are shown with - the composition it came in with is the right answer.
    bool use_seeded = layer.seeded && (mat_name == SpecUtils::trim_copy( layer.seededName ));
    if( use_seeded && is_generic )
      use_seeded = (std::fabs( layer.seeded->density_g_per_cm3*gen_thickness - gen_ad ) < 1.0E-3*gen_ad);

    // No material (or "vacuum"/"void") with a thickness is a gap - an evacuated cryostat space,
    //  say: it keeps its physical extent (recessing the crystal) and attenuates nothing.
    if( !use_seeded && CeeLoUtils::isVacuumMaterialName( mat_name ) )
    {
      ceelo::LayerSpec gap;
      gap.material_index = static_cast<int>( gd.materials.size() );
      gd.materials.push_back( CeeLoUtils::vacuumMaterialSpec() );
      gap.front_thickness_cm = front;
      gap.side_thickness_cm = side;
      gap.z_start_cm = 0.0;
      gap.z_end_cm = crystal_len;
      gd.layers.push_back( gap );
      continue;
    }//if( a vacuum gap )

    // Rebuilding a generic attenuator from the edited text is what lets the user
    //  change either number, or the thickness, and have it mean something.
    if( !use_seeded && is_generic )
    {
      if( gen_thickness <= 0.0 )
        throw StateError( no_thickness_msg, Field::LayerFront, layer_num, "dgi-err-layer" );

      ceelo::LayerSpec gspec;
      gspec.material_index = static_cast<int>( gd.materials.size() );
      gd.materials.push_back(
            CeeLoUtils::genericAttenuatorMaterial( gen_an, gen_ad, gen_thickness ) );
      gspec.front_thickness_cm = front;
      gspec.side_thickness_cm = side;
      gspec.z_start_cm = 0.0;
      gspec.z_end_cm = crystal_len;
      gd.layers.push_back( gspec );
      continue;
    }//if( a generic AN/AD attenuator )

    shared_ptr<const Material> mat;
    if( !use_seeded )
    {
      mat = lookup_material( matDb, mat_name );
      if( !mat )
        throw material_error( mat_name, Field::LayerMaterial, layer_num );
    }//if( !use_seeded )

    ceelo::LayerSpec spec;
    spec.material_index = static_cast<int>( gd.materials.size() );
    gd.materials.push_back( use_seeded ? *layer.seeded
                                       : CeeLoUtils::to_ceelo_material(*mat) );
    spec.front_thickness_cm = front;
    spec.side_thickness_cm = side;
    spec.z_start_cm = 0.0;
    spec.z_end_cm = crystal_len;
    gd.layers.push_back( spec );
  }//for( loop over the layers )

  if( state.hasCollimator )
  {
    string mat_name = state.collimatorMaterial;
    SpecUtils::trim( mat_name );
    const double thickness = distance_cm( state.collimatorThickness, Field::CollimatorThickness, -1,
                                          "dgi-fld-coll-thick", "collimator thickness", false );
    const double extension = distance_cm( state.collimatorExtension, Field::CollimatorExtension, -1,
                                          "dgi-fld-coll-ext", "collimator extension", true );

    // A collimator of nothing is no collimator - it needs a real material.  "galactic vacuum" is a
    //  real MaterialDB entry (and "galactic" matches it by description), so it has to be refused
    //  here explicitly, not just by failing to resolve.
    const shared_ptr<const Material> mat = CeeLoUtils::isVacuumMaterialName( mat_name )
                                             ? nullptr : lookup_material( matDb, mat_name );
    if( !mat )
      throw material_error( mat_name, Field::CollimatorMaterial, -1 );

    ceelo::CollimatorSpec spec;
    spec.material_index = static_cast<int>( gd.materials.size() );
    gd.materials.push_back( CeeLoUtils::to_ceelo_material(*mat) );
    spec.side_thickness_cm = thickness;
    spec.z_start_cm = -extension;
    spec.z_end_cm = crystal_len;
    gd.collimator = spec;
  }//if( state.hasCollimator )

  assert( back_thicknesses.size() == gd.layers.size() );
  for( size_t k = 0; k < gd.layers.size(); ++k )
  {
    if( back_thicknesses[k] > 0.0 )
      gd.set_layer_back_thickness_cm( k, back_thicknesses[k] );
  }

  // InterSpec measures every distance from the detector face, and forms CeeLo query positions
  //  itself (CeeLoUtils::sourcePositionFromFace), so the descriptor's reference point is never
  //  consulted by InterSpec; it is set to the face for anything else that reads the descriptor.
  gd.reference_point = ceelo::ReferencePoint::EndcapFront;

  return gd;
}//toDescriptor(...)


DetectorGeometryState fromDescriptor( const ceelo::GeometryDescriptor &gd,
                                      const int lengthDecimals,
                                      std::string *substitutedCrystal )
{
  DetectorGeometryState state;

  if( substitutedCrystal )
    substitutedCrystal->clear();

  const bool box = (gd.shape == ceelo::DetectorShape::Box);
  const bool coax = !box && gd.bore.has_value();
  state.shape = box ? 2 : (coax ? 1 : 0);

  // The default, should the descriptor not name a crystal at all
  const int nai = crystalIndexForMaterialName( "NaI" );
  state.crystalMaterial = (nai >= 0) ? nai : 0;

  if( (gd.crystal_material_index >= 0)
      && (gd.crystal_material_index < static_cast<int>(gd.materials.size())) )
  {
    const ceelo::MaterialSpec &crystal = gd.materials[static_cast<size_t>(gd.crystal_material_index)];
    const int idx = crystalIndexForMaterialName( crystal.name );
    if( idx >= 0 )
      state.crystalMaterial = idx;
    else if( substitutedCrystal )
      *substitutedCrystal = crystal.name;  //NaI stands in; see the header
  }//if( the descriptor names a crystal )

  //Inverse of toDescriptor(): the halves come back doubled for display, the
  //  full length does not.
  if( box && (gd.dimensions_cm.size() >= 3) )
  {
    const ceelo::BoxDims dims = gd.box_dims();
    state.dim1 = cm_to_str( 2.0*dims.half_x_cm, lengthDecimals );
    state.dim2 = cm_to_str( 2.0*dims.half_y_cm, lengthDecimals );
    state.dim3 = cm_to_str( dims.full_length_cm, lengthDecimals );
  }else if( !box && (gd.dimensions_cm.size() >= 2) )
  {
    const ceelo::CylinderDims dims = gd.cylinder_dims();
    state.dim1 = cm_to_str( 2.0*dims.radius_cm, lengthDecimals );
    state.dim2 = cm_to_str( dims.full_length_cm, lengthDecimals );
  }//if( box ) / else if( cylinder ) / else: too short for its shape - left blank

  if( gd.bullet_radius_cm > 0.0 )
    state.bulletRadius = cm_to_str( gd.bullet_radius_cm, lengthDecimals );

  if( gd.bore )
  {
    state.boreDiam = cm_to_str( 2.0*gd.bore->radius, lengthDecimals );
    state.boreDepth = cm_to_str( gd.bore->depth, lengthDecimals );
    state.boreRounded = gd.bore->rounded_tip;
  }//if( gd.bore )

  if( gd.dead_layer )
  {
    state.deadFront = cm_to_str( gd.dead_layer->front, lengthDecimals );
    state.deadSide = cm_to_str( gd.dead_layer->side, lengthDecimals );
    if( gd.dead_layer->back > 0.0 )
      state.deadBack = cm_to_str( gd.dead_layer->back, lengthDecimals );
  }//if( gd.dead_layer )

  for( size_t k = 0; k < gd.layers.size(); ++k )
  {
    const ceelo::LayerSpec &layer = gd.layers[k];
    if( (layer.material_index < 0)
        || (layer.material_index >= static_cast<int>(gd.materials.size())) )
      continue;

    const ceelo::MaterialSpec &mspec = gd.materials[static_cast<size_t>(layer.material_index)];
    const double back_cm = gd.layer_back_thickness_cm( k );

    DetectorGeometryState::Layer state_layer;
    state_layer.material = mspec.name;
    state_layer.frontThickness = cm_to_str( layer.front_thickness_cm, lengthDecimals );
    state_layer.sideThickness = cm_to_str( layer.side_thickness_cm, lengthDecimals );
    state_layer.backThickness = (back_cm > 0.0) ? cm_to_str( back_cm, lengthDecimals ) : string();
    state_layer.seeded = make_shared<const ceelo::MaterialSpec>( mspec );
    state_layer.seededName = mspec.name;
    state.layers.push_back( std::move(state_layer) );
  }//for( size_t k = 0; k < gd.layers.size(); ++k )

  // The form always shows at least one (possibly blank) layer row
  if( state.layers.empty() )
    state.layers.emplace_back();

  state.hasCollimator = gd.collimator.has_value();
  if( gd.collimator
      && (gd.collimator->material_index >= 0)
      && (gd.collimator->material_index < static_cast<int>(gd.materials.size())) )
  {
    state.collimatorMaterial = gd.materials[static_cast<size_t>(gd.collimator->material_index)].name;
    state.collimatorThickness = cm_to_str( gd.collimator->side_thickness_cm, lengthDecimals );
    state.collimatorExtension = cm_to_str( std::max(0.0, -gd.collimator->z_start_cm), lengthDecimals );
  }//if( a collimator )

  return state;
}//fromDescriptor(...)

}//namespace DetectorGeometryCalc
