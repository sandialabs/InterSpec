#ifndef DetectorGeometryInput_h
#define DetectorGeometryInput_h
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
#include <stdexcept>

#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

class InterSpec;
class DetectorPeakResponse;
class ShieldMaterialSuggestion;
class DetectorGeometryDiagram;

namespace Wt
{
  class WText;
  class WTable;
  class WTableRow;
  class WLabel;
  class WCheckBox;
  class WComboBox;
  class WLineEdit;
  class WFormWidget;
  class WPushButton;
}//namespace Wt

namespace ceelo{ struct GeometryDescriptor; struct MaterialSpec; }

/** A form for entering/editing the physical geometry of a detector - shape,
 crystal dimensions and material, bore hole (coax HPGe), dead layers, one or
 more concentric endcap/housing layers, an optional collimator, and the
 distance reference point - i.e., everything a Monte-Carlo characterization
 of the detector response needs.

 Converts to/from ceelo::GeometryDescriptor.  Used by the
 "Make MC Response" tool (see MakeMcResponseForDrf.h), but reusable anywhere
 detector geometry entry is needed.
 */
class DetectorGeometryInput : public Wt::WContainerWidget
{
public:
  DetectorGeometryInput( InterSpec *viewer );
  virtual ~DetectorGeometryInput() override;

  /** A validation error that knows which input it is about, so the form can mark that input.
   Still a std::runtime_error, so callers that only want the message need not know about it. */
  class FieldError : public std::runtime_error
  {
  public:
    FieldError( const std::string &msg, Wt::WFormWidget *field )
      : std::runtime_error( msg ), m_field( field ) {}
    Wt::WFormWidget *field() const { return m_field; }
  private:
    Wt::WFormWidget *m_field;
  };//class FieldError

  /** Builds the geometry descriptor from the current inputs.
   Throws std::runtime_error with a user-displayable message when input is
   missing or invalid - a FieldError when it is about one input.
   */
  ceelo::GeometryDescriptor toDescriptor() const;

  /** The input the current problem (see #problemDescription) is about - marked in the form - or
   nullptr when the form is valid or no single input is at fault. */
  Wt::WFormWidget *problemField() const;

  /** Puts the drawing of the geometry below the form, rather than beside it - for when the form is
   in a column too narrow to have anything beside it. */
  void setDiagramBelow( const bool below );

  /** The name of the selected crystal material, e.g. "HPGe" or "NaI". */
  std::string crystalMaterialName() const;

  /** Sets the GUI state from a descriptor (e.g., an existing MC responses
   geometry).  Layer materials are matched back to their stored
   name/density/composition.

   `notes`, when given, are import warnings to show beneath the form - things the
   source file could not express (an unrecoverable bore, a dropped shield), which
   are only actionable where the user can act on them.
   */
  void setFromDescriptor( const ceelo::GeometryDescriptor &descriptor,
                          const std::vector<std::string> &notes = {} );


  /** Seeds the form from a DRF: its own geometry (DetectorPeakResponse::monteCarloGeometry) when it
   has one - returned, so an owner can tell an unedited form from the descriptor it stands for -
   else a cylinder with diameter = `drf->detectorDiameter()` and (estimated) length = diameter, with
   a note that the length is a guess, and the DRF's setback as a front vacuum-gap layer exactly as
   #seedFromDiameter does, so a response built from the form puts the crystal where the DRF did
   (returns nullptr).  Does nothing for null/invalid DRFs.
   */
  std::shared_ptr<const ceelo::GeometryDescriptor> seedFromDrf( std::shared_ptr<const DetectorPeakResponse> drf );

  /** Seeds the form from just a diameter (PhysicalUnits): a cylinder with the guessed
   length == diameter (flagged, see #generationReady), an optional crystal setback from the
   detector face represented as a front vacuum-gap layer, and the crystal material guessed from
   `crystal_hint` (e.g. a detector description or type name) when it names one.
   Does nothing for a non-positive diameter.
   */
  void seedFromDiameter( const double diameter, const double setback,
                         const std::string &crystal_hint );

  /** The crystal diameter (PhysicalUnits) currently entered, or 0 if blank/invalid or a box. */
  double enteredDiameter() const;

  /** Where an owner puts its links for the form (e.g. "Import geometry from file..."): at the
   right of the first import note, or on a line of their own when there are none. */
  Wt::WContainerWidget *footerActions();

  /** Compact presentation: the fillet, bore and dead-layer rows start hidden behind a
   "More geometry..." link, so a user who only knows the basics is not faced with them. */
  void setCompact( const bool compact );

  /** Whether toDescriptor() would currently succeed. */
  bool isValid() const;

  /** Whether there is enough real geometry to generate a Monte-Carlo response:
   #isValid() and not still sitting on the fabricated length==diameter guess
   #seedFromDrf makes for a legacy DRF that carries no geometry.  Any user edit
   to the form clears the guess flag.
   */
  bool generationReady() const;

  /** Why #generationReady is false: the validation error #toDescriptor would throw, else (when the
   form still holds the length==diameter guess #seedFromDrf made) the note saying so, else an empty
   string.  What #generationReady's owner should show beside its generate control. */
  std::string problemDescription() const;

  /** Emitted on any user edit (after validity re-evaluation). */
  Wt::Signal<> &changed();


  /** A verbatim snapshot of the form, for undo/redo.

   Deliberately the raw widget contents rather than a `ceelo::GeometryDescriptor`: a half-typed
   dimension is a state the user can undo back to, and would not survive a descriptor round trip.
   */
  struct State
  {
    int shape = 0, crystalMaterial = 0;
    std::string dim1, dim2, dim3;
    std::string bulletRadius, boreDiam, boreDepth, deadFront, deadSide;
    bool boreRounded = false, hasCollimator = false;
    std::string collimatorMaterial, collimatorThickness, collimatorExtension;

    struct Layer
    {
      std::string material, frontThickness, sideThickness, backThickness;
      /** See LayerRow::seeded - carried so a descriptor-supplied composition survives undo. */
      std::shared_ptr<const ceelo::MaterialSpec> seeded;
      std::string seededName;

      bool operator==( const Layer &rhs ) const;
    };//struct Layer

    std::vector<Layer> layers;

    /** Whether the form is still the length==diameter guess (see #generationReady) - part of the
     state so undoing an import blocks generation again - and the import notes shown with it. */
    bool seededFromDiameterGuess = false;
    std::string importNotes;

    bool operator==( const State &rhs ) const;
    bool operator!=( const State &rhs ) const{ return !((*this) == rhs); }
  };//struct State

  State currentState() const;

  /** Restores a #currentState snapshot.  Does not emit #changed - the caller (which is restoring,
   not editing) is expected to do whatever refreshing it needs. */
  void setState( const State &state );

protected:
  void init();
  void handleShapeChange();

  /** Shows the rows that apply to the current shape (and, in compact mode, details setting). */
  void updateRowVisibility();
  /** A crystal dimension edit: retires #m_seededFromDiameterGuess, then #handleUserInput.
      Only these fields clear that flag - a layer thickness or a material choice says nothing
      about how long the crystal is. */
  void handleCrystalDimensionInput();

  void handleUserInput();

  /** Re-reads the form once and refreshes everything that depends on it: the note beneath it and
   the geometry diagram.  One pass, because building the descriptor resolves every layer
   material through `MaterialDB`. */
  void updateFromForm();
  void addLayerRow( const Wt::WString &material, const Wt::WString &frontThick,
                    const Wt::WString &sideThick, const Wt::WString &backThick,
                    const std::shared_ptr<const ceelo::MaterialSpec> &seeded = nullptr );
  void removeLayerRow();

  /** Removes the last layer row, first detaching its material edit from #m_materialSuggestion: the
   popup keeps a raw pointer to every edit it serves, so a suggestion picked later would otherwise
   dereference the deleted edit (WSuggestionPopup::doActivate).  The only way a layer row is removed.
   */
  void popLayerRow();

  /** Replaces every layer row with the one a flat-disk setback (PhysicalUnits) stands for: a front
   vacuum-gap layer of that thickness, or no layer at all for a zero setback.  The one place both
   #seedFromDrf and #seedFromDiameter turn a setback into layers.
   */
  void setLayersFromSetback( const double setback );

  /** One concentric endcap/housing layer input row. */
  struct LayerRow
  {
    Wt::WLineEdit *material;
    Wt::WLineEdit *frontThickness;
    Wt::WLineEdit *sideThickness;
    /** The plate closing the layer behind whatever it encloses (ceelo::GeometryDescriptor::
     set_layer_back_thickness_cm); blank = an open back. */
    Wt::WLineEdit *backThickness;

    /** The material this row was seeded with by #setFromDescriptor, kept so a
     descriptor that carries a full composition InterSpec's `MaterialDB` has no
     name for - an ANGLE file's own user-defined material, say - survives a
     round trip through this form.  Used only while `material`'s text still
     matches `seededName`; the moment the user edits the name, the name is what
     counts and this is ignored. */
    std::shared_ptr<const ceelo::MaterialSpec> seeded;
    std::string seededName;
  };//struct LayerRow

  InterSpec *m_interspec;

  Wt::WComboBox *m_shape;            //Cylinder | Coaxial HPGe | Rectangular
  Wt::WComboBox *m_crystalMaterial;  //HPGe | NaI | CZT | LaBr3

  Wt::WLabel *m_dim1Label, *m_dim2Label, *m_dim3Label;
  Wt::WLineEdit *m_dim1, *m_dim2, *m_dim3;
  Wt::WTableRow *m_dim3Row;   //shown only for boxes

  Wt::WLabel *m_bulletLabel;
  Wt::WLineEdit *m_bulletRadius;
  Wt::WTableRow *m_bulletRow;   //hidden for boxes; a fillet is a cylinder feature

  Wt::WLabel *m_boreLabel;
  Wt::WLineEdit *m_boreDiam, *m_boreDepth;
  Wt::WCheckBox *m_boreRounded;  //in the bore row, so it follows its visibility
  Wt::WTableRow *m_boreRow;   //shown only for coaxial
  Wt::WLabel *m_deadLabel;
  Wt::WLineEdit *m_deadFront, *m_deadSide;
  Wt::WTableRow *m_deadRow;   //hidden for boxes

  Wt::WTable *m_layersTable;
  std::vector<LayerRow> m_layers;
  Wt::WPushButton *m_addLayer, *m_removeLayer;

  Wt::WCheckBox *m_hasCollimator;
  Wt::WContainerWidget *m_collimatorRow;
  Wt::WLineEdit *m_collimatorMaterial, *m_collimatorThickness, *m_collimatorExtension;

  Wt::WText *m_note;

  /** The input the current problem is about; marked as an error.  See #problemField. */
  Wt::Core::observing_ptr<Wt::WFormWidget> m_problemField;

  /** Holds the form and, beside or below it, the diagram; see #setDiagramBelow. */
  Wt::WContainerWidget *m_body;

  /** See #setCompact; `m_showDetails` toggles the advanced rows back on. */
  bool m_compact, m_showDetails;
  Wt::WPushButton *m_detailsLink;

  /** Import notes rendered beneath the form; empty/hidden when there are none. */
  Wt::WText *m_importNotes;

  /** Beside #m_importNotes; see #footerActions. */
  Wt::WContainerWidget *m_footerActions;

  /** The live side-elevation drawing of the geometry, beside the controls (below them when the
   form is narrow; hidden on phones).  Follows every edit - see #updateFromForm. */
  DetectorGeometryDiagram *m_diagram;

  /** The crystal a #setFromDescriptor named that this form has no entry for, and
   therefore substituted NaI for; empty when nothing was substituted.  Rendered
   into the import notes, since a substituted crystal changes what gets
   simulated. */
  std::string m_substitutedCrystal;

  ShieldMaterialSuggestion *m_materialSuggestion;

  /** Set while #setState is rebuilding the form, so the many intermediate edits it makes dont each
   emit #changed at an owner that is in the middle of restoring its own state. */
  bool m_restoringState;

  /** True after #seedFromDrf fabricated the crystal length as a copy of the diameter (a legacy DRF
   with no stored geometry).  Cleared by the first user edit; gates #generationReady so a pure guess
   cannot be Monte-Carlo characterized. */
  bool m_seededFromDiameterGuess;

  Wt::Signal<> m_changed;
};//class DetectorGeometryInput

#endif //DetectorGeometryInput_h
