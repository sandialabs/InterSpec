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

#include <map>
#include <cmath>
#include <cctype>
#include <memory>
#include <string>
#include <vector>
#include <algorithm>
#include <stdexcept>

#include <Wt/WText.h>
#include <Wt/WTable.h>
#include <Wt/WTableRow.h>
#include <Wt/WTableCell.h>
#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/Utils.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WSuggestionPopup.h>
#include <Wt/WContainerWidget.h>

#include "SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

// CeeLo (external_libs/CeeLo/src)
#include "io/DetectorResponse.h"
#include "materials/Material.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DetectorGeometryInput.h"
#include "InterSpec/ShieldMaterialSuggestion.h"
#include "InterSpec/DetectorGeometryDiagram.h"

using namespace Wt;
using namespace std;

namespace
{
  /** The crystal-material combo entries, taken from the GADRAS material table.

   Driven by the table rather than hand-listed so the two cannot drift: any
   crystal a `Detector.dat` can name is a crystal this form offers, so importing
   one never has to substitute something else for it.
   `CeeLoUtils::gadrasCrystalMaterial` resolves each name - preferring a CeeLo
   built-in where one exists, else building it from the table's formula and
   density - which is the same path the import itself takes, so an imported
   descriptor matches an entry here by name.
   */
  const std::vector<std::string> &crystal_names()
  {
    return CeeLoUtils::crystalMaterialNames();
  }//crystal_names()


  /** The crystal a DRFs free text names, as an index into the crystal combo, or -1; see
   `CeeLoUtils::crystalNameFromText`.
   */
  int crystal_index_from_text( const std::string &text )
  {
    const std::string name = CeeLoUtils::crystalNameFromText( text );
    const std::vector<std::string> &all = crystal_names();
    const auto pos = std::find( begin(all), end(all), name );
    return (name.empty() || (pos == end(all))) ? -1 : static_cast<int>( pos - begin(all) );
  }//crystal_index_from_text(...)


  /** The crystal combo index a detector's own evidence implies, or -1 when nothing usable says; see
   `CeeLoUtils::crystalNameFromDrfEvidence`.
   */
  int crystal_index_from_resolution( const std::shared_ptr<const DetectorPeakResponse> &drf )
  {
    return drf ? crystal_index_from_text( CeeLoUtils::crystalNameFromDrfEvidence( *drf ) ) : -1;
  }//crystal_index_from_resolution(...)




  string cm_to_str( const double cm )

  {
    return PhysicalUnits::printToBestLengthUnits( cm * PhysicalUnits::cm, 4 );
  }


  /** The validator for the forms distance inputs: a number, with or without a unit (cm assumed). */
  std::shared_ptr<WRegExpValidator> distance_validator()
  {
    auto validator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
    validator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
    validator->setInvalidNoMatchText( WString::tr("dgi-tt-dist-format") );
    return validator;
  }
}//namespace


DetectorGeometryInput::DetectorGeometryInput( InterSpec *viewer )
  : WContainerWidget(),
    m_interspec( viewer ),
    m_shape( nullptr ),
    m_crystalMaterial( nullptr ),
    m_dim1Label( nullptr ), m_dim2Label( nullptr ), m_dim3Label( nullptr ),
    m_dim1( nullptr ), m_dim2( nullptr ), m_dim3( nullptr ),
    m_dim3Row( nullptr ),
    m_bulletLabel( nullptr ),
    m_bulletRadius( nullptr ),
    m_bulletRow( nullptr ),
    m_boreLabel( nullptr ),
    m_boreDiam( nullptr ), m_boreDepth( nullptr ),
    m_boreRounded( nullptr ),
    m_boreRow( nullptr ),
    m_deadLabel( nullptr ),
    m_deadFront( nullptr ), m_deadSide( nullptr ), m_deadBack( nullptr ),
    m_deadRow( nullptr ),
    m_layersTable( nullptr ),
    m_addLayer( nullptr ), m_removeLayer( nullptr ),
    m_hasCollimator( nullptr ),
    m_collimatorRow( nullptr ),
    m_collimatorMaterial( nullptr ), m_collimatorThickness( nullptr ),
    m_collimatorExtension( nullptr ),
    m_note( nullptr ),
    m_problemField(),
    m_body( nullptr ),
    m_compact( false ),
    m_showDetails( true ),
    m_detailsLink( nullptr ),
    m_importNotes( nullptr ),
    m_footerActions( nullptr ),
    m_diagram( nullptr ),
    m_materialSuggestion( nullptr ),
    m_restoringState( false ),
    m_seededFromDiameterGuess( false ),
    m_changed()
{
  assert( m_interspec );
  if( m_interspec )
    m_interspec->useMessageResourceBundle( "MakeMcResponseForDrf" );

  addStyleClass( "DetectorGeometryInput" );

  init();
}//DetectorGeometryInput constructor


DetectorGeometryInput::~DetectorGeometryInput()
{
}


void DetectorGeometryInput::init()
{
  m_materialSuggestion = addChild( std::make_unique<ShieldMaterialSuggestion>() );

  // The controls, and beside them (below them when the form is narrow) a live drawing of what
  //  they describe; the notes go full-width underneath the pair.
  m_body = addNew<WContainerWidget>();
  m_body->addStyleClass( "DgiBody" );
  WContainerWidget *form = m_body->addNew<WContainerWidget>();
  form->addStyleClass( "DgiForm" );

  WTable *table = form->addNew<WTable>();
  table->addStyleClass( "DgiTable" );

  int row = 0;
  auto add_row = [table,&row]( const WString &label ) -> WTableCell * {
    table->elementAt( row, 0 )->addNew<WLabel>( label );
    WTableCell *cell = table->elementAt( row, 1 );
    ++row;
    return cell;
  };

  auto make_dist_edit = []( WTableCell *cell ) -> WLineEdit * {
    WLineEdit *edit = cell->addNew<WLineEdit>();
    edit->setAutoComplete( false );
    edit->setAttributeValue( "spellcheck", "off" );
    edit->setValidator( distance_validator() );
    WidgetUtils::acceptThousandsCommas( edit );
    WidgetUtils::addMissingDistanceUnit( edit );
    edit->setTextSize( 8 );
    return edit;
  };

  //Shape
  {
    WTableCell *cell = add_row( WString::tr("dgi-shape") );
    m_shape = cell->addNew<WComboBox>();
    m_shape->addItem( WString::tr("dgi-shape-cyl") );
    m_shape->addItem( WString::tr("dgi-shape-coax") );
    m_shape->addItem( WString::tr("dgi-shape-box") );
    m_shape->setCurrentIndex( 0 );
    m_shape->activated().connect( this, &DetectorGeometryInput::handleShapeChange );
  }

  //Crystal material
  {
    WTableCell *cell = add_row( WString::tr("dgi-crystal-material") );
    m_crystalMaterial = cell->addNew<WComboBox>();
    for( const std::string &name : crystal_names() )
      m_crystalMaterial->addItem( WString::fromUTF8(name) );

    // Default to NaI, the most common crystal, when the table offers it.
    const int nai = DetectorGeometryCalc::crystalIndexForMaterialName( "NaI" );
    m_crystalMaterial->setCurrentIndex( (nai >= 0) ? nai : 0 );
    m_crystalMaterial->activated().connect( this, &DetectorGeometryInput::handleUserInput );
  }

  //Dimensions (labels swap with shape)
  {
    WTableCell *cell = add_row( "" );
    m_dim1Label = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_dim1 = make_dist_edit( cell );

    cell = add_row( "" );
    m_dim2Label = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_dim2 = make_dist_edit( cell );

    cell = add_row( "" );
    m_dim3Label = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_dim3Row = table->rowAt( row-1 );
    m_dim3 = make_dist_edit( cell );

    for( WLineEdit *edit : { m_dim1, m_dim2, m_dim3 } )
    {
      // handleCrystalDimensionInput, not handleUserInput: these are the only fields that can retire
      //  the fabricated length seedFromDrf() guesses (see m_seededFromDiameterGuess).
      edit->changed().connect( this, &DetectorGeometryInput::handleCrystalDimensionInput );
      edit->enterPressed().connect( this, &DetectorGeometryInput::handleCrystalDimensionInput );
    }
  }

  //Front-edge fillet ("bulletization"); any cylindrical crystal, coax or not
  {
    WTableCell *cell = add_row( WString::tr("dgi-bullet") );
    m_bulletLabel = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_bulletRow = table->rowAt( row-1 );
    m_bulletRadius = make_dist_edit( cell );
    m_bulletRadius->setPlaceholderText( WString::tr("dgi-bullet-ph") );
    m_bulletRadius->changed().connect( this, &DetectorGeometryInput::handleUserInput );
    m_bulletRadius->enterPressed().connect( this, &DetectorGeometryInput::handleUserInput );
  }

  //Bore (coax only)
  {
    WTableCell *cell = add_row( WString::tr("dgi-bore") );
    m_boreLabel = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_boreRow = table->rowAt( row-1 );
    m_boreDiam = make_dist_edit( cell );
    m_boreDiam->setPlaceholderText( WString::tr("dgi-bore-diam-ph") );
    m_boreDepth = make_dist_edit( cell );
    m_boreDepth->setPlaceholderText( WString::tr("dgi-bore-depth-ph") );
    m_boreRounded = cell->addNew<WCheckBox>( WString::tr("dgi-bore-rounded") );
    m_boreRounded->addStyleClass( "DgiBoreRounded" );
    m_boreDiam->changed().connect( this, &DetectorGeometryInput::handleUserInput );
    m_boreDepth->changed().connect( this, &DetectorGeometryInput::handleUserInput );
    m_boreRounded->changed().connect( this, &DetectorGeometryInput::handleUserInput );
  }

  //Dead layer (any crystal shape; for a box, "side" applies to all four side faces; optional)
  {
    WTableCell *cell = add_row( WString::tr("dgi-dead-layer") );
    m_deadLabel = dynamic_cast<WLabel *>( table->elementAt(row-1,0)->widget(0) );
    m_deadRow = table->rowAt( row-1 );
    m_deadFront = make_dist_edit( cell );
    m_deadFront->setPlaceholderText( WString::tr("dgi-dead-front-ph") );
    m_deadSide = make_dist_edit( cell );
    m_deadSide->setPlaceholderText( WString::tr("dgi-dead-side-ph") );
    m_deadBack = make_dist_edit( cell );
    m_deadBack->setPlaceholderText( WString::tr("dgi-dead-back-ph") );
    for( WLineEdit *edit : { m_deadFront, m_deadSide, m_deadBack } )
      edit->changed().connect( this, &DetectorGeometryInput::handleUserInput );
  }

  //Concentric layers (endcap/window/housing); multiple allowed.
  {
    WContainerWidget *layersHolder = form->addNew<WContainerWidget>();
    layersHolder->addStyleClass( "DgiLayers" );
    layersHolder->addNew<WText>( WString::tr("dgi-layers-label") );

    m_layersTable = layersHolder->addNew<WTable>();
    m_layersTable->addStyleClass( "DgiLayersTable" );
    m_layersTable->elementAt( 0, 0 )->addNew<WText>( WString::tr("dgi-layer-material") );
    m_layersTable->elementAt( 0, 1 )->addNew<WText>( WString::tr("dgi-layer-front") );
    m_layersTable->elementAt( 0, 2 )->addNew<WText>( WString::tr("dgi-layer-side") );
    m_layersTable->elementAt( 0, 3 )->addNew<WText>( WString::tr("dgi-layer-back") );

    WContainerWidget *btns = layersHolder->addNew<WContainerWidget>();
    m_addLayer = btns->addNew<WPushButton>( WString::tr("dgi-add-layer") );
    m_addLayer->addStyleClass( "LinkBtn" );
    m_addLayer->clicked().connect( this, [this](){ addLayerRow( "", "", "", "" ); } );
    m_removeLayer = btns->addNew<WPushButton>( WString::tr("dgi-remove-layer") );
    m_removeLayer->addStyleClass( "LinkBtn" );
    m_removeLayer->clicked().connect( this, &DetectorGeometryInput::removeLayerRow );

    addLayerRow( "Al", "1 mm", "1 mm", "" );
  }

  //Collimator (optional)
  {
    m_hasCollimator = form->addNew<WCheckBox>( WString::tr("dgi-collimator-cb") );
    m_hasCollimator->changed().connect( this, &DetectorGeometryInput::handleUserInput );

    m_collimatorRow = form->addNew<WContainerWidget>();
    m_collimatorRow->addStyleClass( "DgiCollimator" );
    m_collimatorRow->addNew<WLabel>( WString::tr("dgi-layer-material") );
    m_collimatorMaterial = m_collimatorRow->addNew<WLineEdit>();
    m_collimatorMaterial->setTextSize( 8 );
    m_materialSuggestion->forEdit( m_collimatorMaterial,
                          PopupTrigger::Editing | PopupTrigger::DropDownIcon );
    m_collimatorRow->addNew<WLabel>( WString::tr("dgi-collimator-thickness") );
    m_collimatorThickness = m_collimatorRow->addNew<WLineEdit>();
    m_collimatorThickness->setTextSize( 6 );
    m_collimatorThickness->setValidator( distance_validator() );
    WidgetUtils::acceptThousandsCommas( m_collimatorThickness );
    m_collimatorRow->addNew<WLabel>( WString::tr("dgi-collimator-extension") );
    m_collimatorExtension = m_collimatorRow->addNew<WLineEdit>();
    m_collimatorExtension->setTextSize( 6 );
    m_collimatorExtension->setValidator( distance_validator() );
    WidgetUtils::acceptThousandsCommas( m_collimatorExtension );
    WidgetUtils::addMissingDistanceUnit( m_collimatorThickness );
    WidgetUtils::addMissingDistanceUnit( m_collimatorExtension );
    for( WLineEdit *edit : { m_collimatorMaterial, m_collimatorThickness, m_collimatorExtension } )
      edit->changed().connect( this, &DetectorGeometryInput::handleUserInput );
    m_collimatorRow->hide();
  }

  m_diagram = m_body->addNew<DetectorGeometryDiagram>();
  if( m_interspec && m_interspec->isPhone() )
    m_diagram->hide();   //no room; the CSS hides it on narrow screens too

  // Compact mode: the advanced crystal rows hide behind this link (see setCompact)
  m_detailsLink = addNew<WPushButton>( WString::tr("dgi-more-geometry") );
  m_detailsLink->addStyleClass( "LinkBtn DgiDetailsLink" );
  m_detailsLink->clicked().connect( this, [this](){
    m_showDetails = !m_showDetails;
    m_detailsLink->setText( WString::tr( m_showDetails ? "dgi-fewer-geometry" : "dgi-more-geometry" ) );
    handleShapeChange();
  } );
  m_detailsLink->hide();

  m_note = addNew<WText>( "" );
  m_note->addStyleClass( "DgiNote" );
  m_note->setInline( false );

  // Import warnings - what the source file could not express.  Sits with the
  //  form the user is being asked to correct, rather than only in a toast that
  //  is gone by the time they look at the geometry.  An owner's links go at the
  //  right of the first note, rather than on a line of their own.
  WContainerWidget *notesRow = addNew<WContainerWidget>();
  notesRow->addStyleClass( "DgiNotesRow" );
  m_importNotes = notesRow->addNew<WText>( "" );
  m_importNotes->addStyleClass( "DgiImportNotes" );
  m_importNotes->setInline( false );
  m_importNotes->hide();

  m_footerActions = notesRow->addNew<WContainerWidget>();
  m_footerActions->addStyleClass( "DgiFooterActions" );

  handleShapeChange();
}//init()


Wt::Signal<> &DetectorGeometryInput::changed()
{
  return m_changed;
}


Wt::WContainerWidget *DetectorGeometryInput::footerActions()
{
  return m_footerActions;
}


void DetectorGeometryInput::handleShapeChange()
{
  updateRowVisibility();
  handleUserInput();
}//handleShapeChange()


void DetectorGeometryInput::updateRowVisibility()
{
  const int shape = m_shape->currentIndex();
  const bool coax = (shape == 1);
  const bool box = (shape == 2);

  m_dim1Label->setText( WString::tr( box ? "dgi-dim-width" : "dgi-dim-diameter" ) );
  m_dim2Label->setText( WString::tr( box ? "dgi-dim-height" : "dgi-dim-length" ) );
  m_dim3Label->setText( WString::tr("dgi-dim-length") );

  //Show/hide whole table rows (WTableRow::setHidden) - NOT by walking widget
  //  parents, which for a table cell is not a reliable row handle.
  const bool hide_details = (m_compact && !m_showDetails);
  m_dim3Row->setHidden( !box );                          //third dimension only for boxes
  m_bulletRow->setHidden( box || hide_details );         //a fillet is a cylinder-crystal feature
  m_boreRow->setHidden( !coax || hide_details );         //bore (and its rounded tip) only for coaxial HPGe
  m_deadRow->setHidden( hide_details );                  //dead layer applies to every crystal shape
}//updateRowVisibility()


void DetectorGeometryInput::handleCrystalDimensionInput()
{
  // A crystal dimension was typed, so the form is no longer sitting on the length seedFromDrf()
  //  fabricated from the diameter.  Only these fields clear the flag: it used to be cleared by ANY
  //  edit, so typing an endcap thickness silently promoted "length = diameter" to a fact - and
  //  since setGeometry() is part of hashValue(), that guess was then recorded as this detector's
  //  geometry and saved as its own "Previous" entry.
  m_seededFromDiameterGuess = false;

  handleUserInput();
}//handleCrystalDimensionInput()


void DetectorGeometryInput::handleUserInput()
{
  //init() wires this handler into widgets it creates along the way (e.g. the initial
  //  layer row), so it can fire before later widgets exist; m_note is created last.
  if( !m_note )
    return;

  m_collimatorRow->setHidden( !m_hasCollimator->isChecked() );

  updateFromForm();

  if( !m_restoringState )
    m_changed.emit();
}//handleUserInput()


void DetectorGeometryInput::updateFromForm()
{
  const bool want_drawing = (m_diagram && !m_diagram->isHidden());

  string problem;
  WFormWidget *problem_field = nullptr;
  try
  {
    const ceelo::GeometryDescriptor gd = toDescriptor();

    // A form that parses can still be the material-only guess the seeders made, which must not be
    //  characterized as-is - problemDescription() says so, and the note repeats it.
    if( m_seededFromDiameterGuess )
      problem = WString::tr("dgi-seeded-note").toUTF8();

    if( want_drawing )
      m_diagram->setGeometry( gd );
  }catch( std::exception &e )
  {
    // While the form is still the seeded skeleton, say why it is incomplete rather than naming
    //  the first field that fails to parse: "Please enter the length." on its own does not tell
    //  the user that nothing about this detector's shape was ever recorded.
    problem = m_seededFromDiameterGuess ? WString::tr("dgi-seeded-note").toUTF8() : string(e.what());
    if( want_drawing )
      m_diagram->setStale( true );   //keep the last valid drawing, dimmed

    const FieldError * const field_err = dynamic_cast<const FieldError *>( &e );
    problem_field = field_err ? field_err->field() : nullptr;
  }

  if( m_note )
    m_note->setText( WString::fromUTF8( problem ) );

  // Mark the input at fault (Wt marks text its validator rejects as the user types; this marks
  //  blank-but-required, and values that parse but dont make sense)
  if( m_problemField.get() != problem_field )
    WidgetUtils::setInputValueError( m_problemField.get(), false );
  m_problemField = problem_field;
  WidgetUtils::setInputValueError( problem_field, (problem_field != nullptr) );

  // In compact mode, the input at fault may be one of the rows hidden behind "More geometry..."
  if( problem_field && m_compact && !m_showDetails
      && ((problem_field == m_bulletRadius) || (problem_field == m_boreDiam)
          || (problem_field == m_boreDepth) || (problem_field == m_deadFront)
          || (problem_field == m_deadSide) || (problem_field == m_deadBack)) )
  {
    m_showDetails = true;
    m_detailsLink->setText( WString::tr("dgi-fewer-geometry") );
    updateRowVisibility();
  }
}//updateFromForm()


Wt::WFormWidget *DetectorGeometryInput::problemField() const
{
  return m_problemField.get();
}//problemField()


void DetectorGeometryInput::setDiagramBelow( const bool below )
{
  if( m_body )
    m_body->toggleStyleClass( "DgiDiagramBelow", below );
}//setDiagramBelow(...)


std::string DetectorGeometryInput::crystalMaterialName() const
{
  return m_crystalMaterial ? m_crystalMaterial->currentText().toUTF8() : string();
}//crystalMaterialName()


std::string DetectorGeometryInput::problemDescription() const
{
  // Checked before the field-level errors: while the form is still the seeded skeleton the useful
  //  thing to say is that this detector has no recorded geometry, not which box is empty.
  if( m_seededFromDiameterGuess )
    return WString::tr("dgi-seeded-note").toUTF8();

  try
  {
    toDescriptor();
  }catch( std::exception &e )
  {
    return e.what();
  }

  return "";
}//problemDescription()


void DetectorGeometryInput::addLayerRow( const Wt::WString &material,
                                         const Wt::WString &frontThick,
                                         const Wt::WString &sideThick,
                                         const Wt::WString &backThick,
                                         const shared_ptr<const ceelo::MaterialSpec> &seeded )
{
  const int row = m_layersTable->rowCount();

  LayerRow layer;
  layer.seeded = seeded;
  layer.seededName = material.toUTF8();
  layer.material = m_layersTable->elementAt( row, 0 )->addNew<WLineEdit>( material );
  layer.material->setTextSize( 14 );
  layer.material->setPlaceholderText( WString::tr("dgi-layer-material-ph") );  //blank = vacuum gap
  m_materialSuggestion->forEdit( layer.material,
                        PopupTrigger::Editing | PopupTrigger::DropDownIcon );
  // Wide enough for "7.2000 mm" plus a unit, and for the column headers above them.
  layer.frontThickness = m_layersTable->elementAt( row, 1 )->addNew<WLineEdit>( frontThick );
  layer.frontThickness->setTextSize( 9 );
  layer.sideThickness = m_layersTable->elementAt( row, 2 )->addNew<WLineEdit>( sideThick );
  layer.sideThickness->setTextSize( 9 );
  layer.backThickness = m_layersTable->elementAt( row, 3 )->addNew<WLineEdit>( backThick );
  layer.backThickness->setTextSize( 9 );
  for( WLineEdit *edit : { layer.frontThickness, layer.sideThickness, layer.backThickness } )
  {
    edit->setValidator( distance_validator() );
    WidgetUtils::acceptThousandsCommas( edit );
    WidgetUtils::addMissingDistanceUnit( edit );
  }
  layer.backThickness->setPlaceholderText( WString::tr("dgi-layer-back-ph") );  //blank = open back

  for( WLineEdit *edit : { layer.material, layer.frontThickness, layer.sideThickness, layer.backThickness } )
    edit->changed().connect( this, &DetectorGeometryInput::handleUserInput );

  m_layers.push_back( layer );
  m_removeLayer->setEnabled( m_layers.size() > 1 );

  handleUserInput();
}//addLayerRow(...)


void DetectorGeometryInput::removeLayerRow()
{
  if( m_layers.size() <= 1 )
    return;

  popLayerRow();
  m_removeLayer->setEnabled( m_layers.size() > 1 );

  handleUserInput();
}//removeLayerRow()


void DetectorGeometryInput::popLayerRow()
{
  assert( !m_layers.empty() );
  assert( m_layersTable->rowCount() == static_cast<int>(m_layers.size() + 1) );  //header + layers
  if( m_layers.empty() )
    return;

  m_materialSuggestion->removeEdit( m_layers.back().material );
  m_layersTable->removeRow( m_layersTable->rowCount() - 1 );
  m_layers.pop_back();
}//popLayerRow()


DetectorGeometryInput::State DetectorGeometryInput::currentState() const
{
  State state;

  state.shape = m_shape->currentIndex();
  state.crystalMaterial = m_crystalMaterial->currentIndex();

  state.dim1 = m_dim1->text().toUTF8();
  state.dim2 = m_dim2->text().toUTF8();
  state.dim3 = m_dim3->text().toUTF8();
  state.bulletRadius = m_bulletRadius->text().toUTF8();
  state.boreDiam = m_boreDiam->text().toUTF8();
  state.boreDepth = m_boreDepth->text().toUTF8();
  state.deadFront = m_deadFront->text().toUTF8();
  state.deadSide = m_deadSide->text().toUTF8();
  state.deadBack = m_deadBack->text().toUTF8();

  state.boreRounded = m_boreRounded->isChecked();
  state.hasCollimator = m_hasCollimator->isChecked();
  state.collimatorMaterial = m_collimatorMaterial->text().toUTF8();
  state.collimatorThickness = m_collimatorThickness->text().toUTF8();
  state.collimatorExtension = m_collimatorExtension->text().toUTF8();

  for( const LayerRow &row : m_layers )
  {
    State::Layer layer;
    layer.material = row.material->text().toUTF8();
    layer.frontThickness = row.frontThickness->text().toUTF8();
    layer.sideThickness = row.sideThickness->text().toUTF8();
    layer.backThickness = row.backThickness->text().toUTF8();
    layer.seeded = row.seeded;
    layer.seededName = row.seededName;
    state.layers.push_back( std::move(layer) );
  }//for( const LayerRow &row : m_layers )

  state.seededFromDiameterGuess = m_seededFromDiameterGuess;
  state.importNotes = (m_importNotes && !m_importNotes->isHidden()) ? m_importNotes->text().toUTF8() : string();

  return state;
}//DetectorGeometryInput::currentState()


void DetectorGeometryInput::setState( const State &state )
{
  const bool was_restoring = m_restoringState;
  m_restoringState = true;

  m_shape->setCurrentIndex( state.shape );
  m_crystalMaterial->setCurrentIndex( state.crystalMaterial );

  m_dim1->setText( WString::fromUTF8(state.dim1) );
  m_dim2->setText( WString::fromUTF8(state.dim2) );
  m_dim3->setText( WString::fromUTF8(state.dim3) );
  m_bulletRadius->setText( WString::fromUTF8(state.bulletRadius) );
  m_boreDiam->setText( WString::fromUTF8(state.boreDiam) );
  m_boreDepth->setText( WString::fromUTF8(state.boreDepth) );
  m_deadFront->setText( WString::fromUTF8(state.deadFront) );
  m_deadSide->setText( WString::fromUTF8(state.deadSide) );
  m_deadBack->setText( WString::fromUTF8(state.deadBack) );

  m_boreRounded->setChecked( state.boreRounded );
  m_hasCollimator->setChecked( state.hasCollimator );
  m_collimatorMaterial->setText( WString::fromUTF8(state.collimatorMaterial) );
  m_collimatorThickness->setText( WString::fromUTF8(state.collimatorThickness) );
  m_collimatorExtension->setText( WString::fromUTF8(state.collimatorExtension) );

  // Rebuild the layer rows; `addLayerRow` is the only place that wires their signals up.
  while( !m_layers.empty() )
    popLayerRow();
  for( const State::Layer &layer : state.layers )
    addLayerRow( WString::fromUTF8(layer.material), WString::fromUTF8(layer.frontThickness),
                 WString::fromUTF8(layer.sideThickness), WString::fromUTF8(layer.backThickness),
                 layer.seeded );
  for( size_t i = 0; (i < m_layers.size()) && (i < state.layers.size()); ++i )
    m_layers[i].seededName = state.layers[i].seededName;
  m_removeLayer->setEnabled( m_layers.size() > 1 );

  // Before handleShapeChange, whose validity note reads the guess flag.
  m_seededFromDiameterGuess = state.seededFromDiameterGuess;
  m_importNotes->setText( WString::fromUTF8(state.importNotes) );
  m_importNotes->setHidden( state.importNotes.empty() );

  // Sync the shape-dependent row visibility (and, through `handleUserInput`, the validity note and
  //  collimator row) to the restored values.
  handleShapeChange();

  m_restoringState = was_restoring;
}//DetectorGeometryInput::setState(...)


bool DetectorGeometryInput::isValid() const
{
  try
  {
    toDescriptor();
    return true;
  }catch( std::exception & )
  {
    return false;
  }
}//isValid()


bool DetectorGeometryInput::generationReady() const
{
  return isValid() && !m_seededFromDiameterGuess;
}//generationReady()


ceelo::GeometryDescriptor DetectorGeometryInput::toDescriptor() const
{
  try
  {
    return DetectorGeometryCalc::toDescriptor( currentState() );
  }catch( DetectorGeometryCalc::StateError &e )
  {
    // The same problem, in the user's language, and pointing at the input it is about
    string msg = e.what();
    if( !e.msgId.empty() )
    {
      WString text = WString::tr( e.msgId );
      if( !e.argMsgId.empty() )
        text.arg( WString::tr( e.argMsgId ) );
      else if( e.hasArgText )
        text.arg( e.argText );
      msg = text.toUTF8();
    }//if( !e.msgId.empty() )

    throw FieldError( msg, fieldWidget( e.field, e.layer ) );
  }//try / catch
}//toDescriptor()


Wt::WFormWidget *DetectorGeometryInput::fieldWidget( const DetectorGeometryCalc::Field field,
                                                     const int layer ) const
{
  using DetectorGeometryCalc::Field;

  const LayerRow * const row = ((layer >= 0) && (layer < static_cast<int>(m_layers.size())))
                               ? &(m_layers[static_cast<size_t>(layer)]) : nullptr;

  switch( field )
  {
    case Field::None:                break;
    case Field::Shape:               return m_shape;
    case Field::CrystalMaterial:     return m_crystalMaterial;
    case Field::Dim1:                return m_dim1;
    case Field::Dim2:                return m_dim2;
    case Field::Dim3:                return m_dim3;
    case Field::BulletRadius:        return m_bulletRadius;
    case Field::BoreDiameter:        return m_boreDiam;
    case Field::BoreDepth:           return m_boreDepth;
    case Field::DeadFront:           return m_deadFront;
    case Field::DeadSide:            return m_deadSide;
    case Field::DeadBack:            return m_deadBack;
    case Field::LayerMaterial:       return row ? row->material : nullptr;
    case Field::LayerFront:          return row ? row->frontThickness : nullptr;
    case Field::LayerSide:           return row ? row->sideThickness : nullptr;
    case Field::LayerBack:           return row ? row->backThickness : nullptr;
    case Field::CollimatorMaterial:  return m_collimatorMaterial;
    case Field::CollimatorThickness: return m_collimatorThickness;
    case Field::CollimatorExtension: return m_collimatorExtension;
  }//switch( field )

  return nullptr;
}//fieldWidget(...)


void DetectorGeometryInput::setFromDescriptor( const ceelo::GeometryDescriptor &gd,
                                               const std::vector<std::string> &notes )
{
  State state = DetectorGeometryCalc::fromDescriptor( gd, 4, &m_substitutedCrystal );

  // Import warnings, plus the crystal substitution if there was one - the
  //  substitution changes what gets simulated, so it belongs with them.
  vector<string> all_notes = notes;
  if( !m_substitutedCrystal.empty() )
  {
    const int idx = state.crystalMaterial;
    const string used = ((idx >= 0) && (idx < static_cast<int>(crystal_names().size())))
                        ? crystal_names()[static_cast<size_t>(idx)] : string();
    all_notes.push_back( "This detector's crystal is " + m_substitutedCrystal
                         + ", which is not a material this form offers, so " + used
                         + " was selected instead.  Its efficiency will differ -"
                         " please set the crystal material yourself." );
  }//if( a crystal was substituted )

  if( !gd.aperture_plates.empty() )
    all_notes.push_back( WString::tr("dgi-note-aperture-plate").toUTF8() );

  state.importNotes.clear();
  for( const string &n : all_notes )
    state.importNotes += "<div>" + Wt::Utils::htmlEncode(n) + "</div>";

  // A real descriptor, so no longer the length==diameter guess a seeder may have left.
  state.seededFromDiameterGuess = false;

  setState( state );
  if( !m_restoringState )
    m_changed.emit();
}//setFromDescriptor(...)


std::shared_ptr<const ceelo::GeometryDescriptor> DetectorGeometryInput::seedFromDrf(
                                                std::shared_ptr<const DetectorPeakResponse> drf )
{
  // Real geometry (descriptor branch) or nothing to seed leaves this false; only the fabricated
  //  length==diameter guess below sets it.
  m_seededFromDiameterGuess = false;

  if( !drf || !drf->isValid() || (drf->detectorDiameter() <= 0.0f) )
    return nullptr;

  // The DRFs own geometry, when it has one - from a generated response, or set by an importer
  //  (a GADRAS Detector.dat, an ANGLE model) that knew the detector's shape.  Stored, so a Flat
  //  Disk detector's switched-off shape is still here to edit, or to switch back on.  For an
  //  imported efficiency grid, the user's (possibly edited) geometry rather than the imported one.
  if( const std::shared_ptr<const ceelo::GeometryDescriptor> gd = drf->monteCarloGeometry() )
  {
    setFromDescriptor( *gd );
    return gd;
  }

  const double diam_cm = drf->detectorDiameter() / PhysicalUnits::cm;
  m_shape->setCurrentIndex( 0 );
  m_dim1->setText( cm_to_str( diam_cm ) );
  m_dim2->setText( "" );  //length genuinely unknown - see the note in seedFromDiameter

  // No geometry at all: the description (and often the name) still says what the crystal is, and
  //  taking the default NaI for, say, a LaBr detector would simulate the wrong material entirely.
  //  A model name that never spells the crystal out ("ORTEC Detective EX-100") falls through to
  //  what the detector's resolution implies.
  int crystal = crystal_index_from_text( drf->description() + " " + drf->name() );
  if( crystal < 0 )
    crystal = crystal_index_from_resolution( drf );
  if( crystal >= 0 )
    m_crystalMaterial->setCurrentIndex( crystal );

  // Without this the form keeps its default endcap, and a response generated from it puts the
  //  crystal at a different depth than the DRF it is meant to characterize.
  setLayersFromSetback( drf->detectorSetback() );

  handleShapeChange();

  // The fabricated length is a guess we must not let be Monte-Carlo characterized until the user
  //  fixes it.  The note saying so stays up until one of the crystal dimension fields is edited
  //  (handleCrystalDimensionInput); set after handleShapeChange() so the note it draws sees it.
  m_seededFromDiameterGuess = true;
  updateFromForm();

  return nullptr;
}//seedFromDrf(...)


void DetectorGeometryInput::setLayersFromSetback( const double setback )
{
  // A flat-disk setback is the gap between the detector face and the crystal: a front-only layer
  //  of (near) vacuum, the same spacer the ANGLE import uses (see CeeLoUtils::buildAngleGeometry).
  while( !m_layers.empty() )
    popLayerRow();
  if( setback > 0.0 )
    addLayerRow( "galactic vacuum", cm_to_str( setback / PhysicalUnits::cm ), "", "" );
  m_removeLayer->setEnabled( m_layers.size() > 1 );
}//setLayersFromSetback(...)


void DetectorGeometryInput::seedFromDiameter( const double diameter, const double setback,
                                              const std::string &crystal_hint )
{
  m_seededFromDiameterGuess = false;
  if( (diameter <= 0.0) || std::isnan(diameter) || std::isinf(diameter) )
    return;

  // Seed silently: the intermediate edits must not look like user input to the owner (which
  //  would auto-build a transfer on a geometry that is still only a guess); the caller re-fits.
  const bool was_restoring = m_restoringState;
  m_restoringState = true;

  const double diam_cm = diameter / PhysicalUnits::cm;
  m_shape->setCurrentIndex( 0 );
  m_dim1->setText( cm_to_str( diam_cm ) );

  // Left blank on purpose.  A length copied from the diameter looks like a measurement, and the
  //  form then reads as complete while the generate button stays disabled - the user has to guess
  //  that editing something is what unlocks it.  Blank makes the refusal self-explanatory: the
  //  geometry really is incomplete, and the note below says what is missing.
  m_dim2->setText( "" );

  // Only the hint can name a crystal here; there is no DRF to read a resolution from (that is
  //  what `seedFromDrf` is for).  When it names nothing, the combo keeps its default and the
  //  note below asks the user to check it.
  const int crystal = crystal_index_from_text( crystal_hint );
  if( crystal >= 0 )
    m_crystalMaterial->setCurrentIndex( crystal );

  setLayersFromSetback( setback );

  m_note->setText( WString::tr("dgi-seeded-note") );
  handleShapeChange();

  m_seededFromDiameterGuess = true;
  m_restoringState = was_restoring;
}//seedFromDiameter(...)


double DetectorGeometryInput::enteredDiameter() const
{
  if( m_shape->currentIndex() == 2 )  //box
    return 0.0;
  try
  {
    const double d = PhysicalUnits::stringToDistance( m_dim1->text().toUTF8() );
    return (d > 0.0) ? d : 0.0;
  }catch( std::exception & )
  {
    return 0.0;
  }
}//enteredDiameter()


void DetectorGeometryInput::setCompact( const bool compact )
{
  m_compact = compact;
  m_showDetails = !compact;
  if( m_detailsLink )
  {
    m_detailsLink->setHidden( !compact );
    m_detailsLink->setText( WString::tr( m_showDetails ? "dgi-fewer-geometry" : "dgi-more-geometry" ) );
  }
  handleShapeChange();
}//setCompact(...)
