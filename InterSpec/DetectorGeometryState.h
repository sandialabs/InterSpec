#ifndef DetectorGeometryState_h
#define DetectorGeometryState_h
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

#include <memory>
#include <string>
#include <vector>
#include <cstdint>
#include <optional>
#include <stdexcept>

namespace ceelo
{
  struct MaterialSpec;
  struct GeometryDescriptor;
  enum class GeometryProblem : std::uint8_t;
}//namespace ceelo


/** A detector geometry as a person enters it: the shape, the crystal material, and dimensions as
 text with units ("6.5 cm", "0.7 mm").  What the DetectorGeometryInput form holds, and what anything
 else that takes a geometry from a person (or a language model) should build, so both are checked,
 and turned into a `ceelo::GeometryDescriptor`, by the same code: DetectorGeometryCalc::toDescriptor.

 Deliberately text rather than a descriptor: a half-typed dimension is a state a user can undo back
 to, and would not survive a descriptor round trip.
 */
struct DetectorGeometryState
{
  /** 0: cylinder, 1: coaxial (a cylinder that may have a bore hole), 2: rectangular. */
  int shape = 0;

  /** Index into CeeLoUtils::crystalMaterialNames(). */
  int crystalMaterial = 0;

  /** Cylinder/coaxial: diameter, length.  Rectangular: width, height, length (along the axis). */
  std::string dim1, dim2, dim3;

  /** Front edge fillet radius, bore diameter and depth, and front, side, and back dead layer thicknesses;
   each blank for none.  The fillet and bore do not apply to a rectangular crystal, and the bore only
   to a coaxial one; the dead layer applies to every shape (for a box, side is on all four side faces). */
  std::string bulletRadius, boreDiam, boreDepth, deadFront, deadSide, deadBack;
  bool boreRounded = false;

  bool hasCollimator = false;
  std::string collimatorMaterial, collimatorThickness, collimatorExtension;

  /** A concentric endcap/housing layer. */
  struct Layer
  {
    /** A MaterialDB name or chemical formula; blank or "vacuum" for a gap; or a generic attenuator
     as CeeLoUtils::parseGenericAttenuatorName reads ("AN=13, AD=0.27 g/cm2"). */
    std::string material;
    std::string frontThickness, sideThickness, backThickness;

    /** The material a layer taken from a descriptor came with, used while `material` still equals
     `seededName` - so a composition MaterialDB has no name for (an ANGLE file's own material, say)
     survives.  For a generic attenuator, whose density depends on the thickness, also only while the
     thickness still gives its areal density. */
    std::shared_ptr<const ceelo::MaterialSpec> seeded;
    std::string seededName;

    bool operator==( const Layer &rhs ) const;
  };//struct Layer

  /** Innermost first. */
  std::vector<Layer> layers;

  /** Whether the form is still the length==diameter guess (see DetectorGeometryInput::
   generationReady) - part of the state so undoing an import blocks generation again - and the
   import notes shown with it. */
  bool seededFromDiameterGuess = false;
  std::string importNotes;

  bool operator==( const DetectorGeometryState &rhs ) const;
  bool operator!=( const DetectorGeometryState &rhs ) const{ return !((*this) == rhs); }
};//struct DetectorGeometryState


namespace DetectorGeometryCalc
{
  /** An input of DetectorGeometryState. */
  enum class Field
  {
    None, Shape, CrystalMaterial, Dim1, Dim2, Dim3, BulletRadius, BoreDiameter, BoreDepth,
    DeadFront, DeadSide, DeadBack, LayerMaterial, LayerFront, LayerSide, LayerBack,
    CollimatorMaterial, CollimatorThickness, CollimatorExtension
  };//enum class Field


  /** Why a DetectorGeometryState is not a usable geometry, and which input it is about.

   `what()` is in English, for tools and logs.  A GUI shows the same thing in the user's language:
   the message with id `msgId` (of MakeMcResponseForDrf.xml), whose "{1}" argument is the message
   with id `argMsgId` (a field's name) if that is not empty, else `argText` (e.g., a material name)
   if `hasArgText`.  With an empty `msgId`, `what()` is all there is.
   */
  class StateError : public std::runtime_error
  {
  public:
    StateError( const std::string &english, const Field field, const int layer,
                const std::string &msgId, const std::string &argMsgId = std::string() );

    /** The input at fault; Field::None when it is no single one. */
    Field field;

    /** For the Layer fields: index into DetectorGeometryState::layers; otherwise negative. */
    int layer;

    std::string msgId, argMsgId, argText;
    bool hasArgText;

    /** Set when the inputs were each fine, but together are not a shape CeeLo can trace. */
    std::optional<ceelo::GeometryProblem> problem;
  };//class StateError


  /** Builds the geometry descriptor a state describes: the one place a person's description of a
   detector is validated and converted.  Layer materials are resolved through MaterialDB.

   Distances are measured by InterSpec from the detector face, so the descriptor's reference point
   is always the front of the endcap.

   Throws StateError when something is missing or invalid.
   */
  ceelo::GeometryDescriptor toDescriptor( const DetectorGeometryState &state );


  /** The state that describes `gd` - the inverse of #toDescriptor, to `lengthDecimals` decimal
   places of the length unit chosen (so not exact: use the descriptor itself when nothing is edited).
   Each layer carries the material it came with (DetectorGeometryState::Layer::seeded).  Aperture
   plates, which a state does not have, are left out.

   A crystal that is not one of CeeLoUtils::crystalMaterialNames() is replaced by NaI, and its name
   put in `substitutedCrystal` (if not null; cleared otherwise).
   */
  DetectorGeometryState fromDescriptor( const ceelo::GeometryDescriptor &gd,
                                        const int lengthDecimals = 4,
                                        std::string *substitutedCrystal = nullptr );


  /** Index into CeeLoUtils::crystalMaterialNames() of the crystal whose material is named `name`
   (a ceelo::MaterialSpec name), or -1. */
  int crystalIndexForMaterialName( const std::string &name );
}//namespace DetectorGeometryCalc

#endif //DetectorGeometryState_h
