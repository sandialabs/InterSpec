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

#include <algorithm>

#include "rapidxml/rapidxml.hpp"

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WCheckBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WApplication.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WAbstractItemModel.h>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/RelEffShieldWidget.h"
#include "InterSpec/ShieldMaterialSuggestion.h"
#include "InterSpec/DecayDataBaseServer.h"

using namespace Wt;
using namespace std;

RelEffShieldWidget::RelEffShieldWidget( ShieldType type )
  : GroupBox( WString::tr(type == ShieldType::SelfAtten ? "resw-self-atten-title" : "resw-ext-atten-title") ),
  m_type(type),
  m_changed()
{
  WApplication *app = WApplication::instance();
  InterSpec *interspec = InterSpec::instance();
  if( !interspec || !app )
    throw std::runtime_error( "RelEffShieldWidget: InterSpec instance not found" );

  if( interspec )
  {
    interspec->useMessageResourceBundle( "RelEffShieldWidget" );
    interspec->useMessageResourceBundle( "ShieldingSelect" ); //For "ss-err-invalid-material"
  }

  app->useStyleSheet( "InterSpec_resources/GridLayoutHelpers.css" );
  app->useStyleSheet( "InterSpec_resources/RelEffShieldWidget.css" );

  addStyleClass("RelEffShieldWidget");
    
  m_frameSwitch = addNew<SwitchCheckbox>( Wt::WString::tr("resw-material-frame-label"),
                                          Wt::WString::tr("resw-generic-frame-label") );
  m_frameSwitch->checked().connect( this, &RelEffShieldWidget::materialTypeUpdated );
  m_frameSwitch->unChecked().connect( this, &RelEffShieldWidget::materialTypeUpdated );

  m_stackedWidget = addNew<Wt::WStackedWidget>();

  m_materialFrame = m_stackedWidget->addNew<Wt::WContainerWidget>();
  m_materialFrame->addStyleClass("MaterialFrame");
  Wt::WLabel *materialLabel = m_materialFrame->addNew<Wt::WLabel>( Wt::WString::tr("resw-material-frame-label") ); //TODO: maybe make `resw-material-frame-label` its own string
  materialLabel->addStyleClass("GridFirstCol GridFirstRow");

  m_materialEdit = m_materialFrame->addNew<Wt::WLineEdit>();
  m_materialEdit->addStyleClass("GridSecondCol GridFirstRow");
  m_materialSuggest = addChild( std::make_unique<ShieldMaterialSuggestion>() );
  m_materialSuggest->forEdit( m_materialEdit, PopupTrigger::Editing | PopupTrigger::DropDownIcon );
  m_materialEdit->changed().connect( this, &RelEffShieldWidget::materialUpdated );
  m_materialEdit->enterPressed().connect( this, &RelEffShieldWidget::materialUpdated );

  Wt::WLabel *thicknessLabel = m_materialFrame->addNew<Wt::WLabel>( Wt::WString::tr("resw-thickness-label") );
  thicknessLabel->addStyleClass("GridFirstCol GridSecondRow");

  const auto distValidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUncertaintyUnitsOptionalRegex );
  distValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  m_thicknessEdit = m_materialFrame->addNew<Wt::WLineEdit>();
  m_thicknessEdit->setValidator( distValidator );
  WidgetUtils::acceptThousandsCommas( m_thicknessEdit );
  m_thicknessEdit->addStyleClass("GridSecondCol GridSecondRow");
  m_thicknessEdit->changed().connect( this, &RelEffShieldWidget::thicknessUpdated );
  m_thicknessEdit->enterPressed().connect( this, &RelEffShieldWidget::thicknessUpdated );

  m_fitThickness = m_materialFrame->addNew<Wt::WCheckBox>( WString::tr("Fit") );
  m_fitThickness->addStyleClass("GridThirdCol GridSecondRow GridJustifyEnd");
  m_fitThickness->unChecked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitThickness->checked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitThickness->setChecked( true );

  m_parametersFrame = m_stackedWidget->addNew<Wt::WContainerWidget>();
  m_parametersFrame->addStyleClass("GenericFrame");

  m_atomicNumberLabel = m_parametersFrame->addNew<Wt::WLabel>( Wt::WString::tr("resw-atomic-number-label") );
  m_atomicNumberLabel->addStyleClass("AN GridFirstCol GridFirstRow");

  m_atomicNumber = m_parametersFrame->addNew<NativeFloatSpinBox>();
  m_atomicNumber->setRange( 1.0f, 98.0f ); //dont set single-step, so it wont be invalid for a non-step value
  m_atomicNumber->setWidth( 50 );
  m_atomicNumber->setSpinnerHidden( true );
  m_atomicNumber->setFormatString( "%.3f" );
  m_atomicNumber->addStyleClass("AN GridSecondCol GridFirstRow");
  m_atomicNumber->setValue( 26.0f );
  m_atomicNumber->valueChanged().connect( this, &RelEffShieldWidget::userUpdated );

  m_fitAtomicNumber = m_parametersFrame->addNew<Wt::WCheckBox>( WString::tr("Fit") );
  m_fitAtomicNumber->addStyleClass("AN GridThirdCol GridFirstRow GridJustifyEnd");
  m_fitAtomicNumber->unChecked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitAtomicNumber->checked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitAtomicNumber->setChecked( false );

  m_arealDensityLabel = m_parametersFrame->addNew<Wt::WLabel>( WString::tr("resw-areal-density-label") );
  m_arealDensityLabel->addStyleClass("AD GridFirstCol GridSecondRow");

  m_arealDensity = m_parametersFrame->addNew<NativeFloatSpinBox>();
  m_arealDensity->setRange( 0.0f, 500.0f ); //dont set single-step, so it wont be invalid for a non-step value
  m_arealDensity->setWidth( 50 );
  m_arealDensity->setSpinnerHidden( true );
  m_arealDensity->setFormatString( "%.3f" );
  m_arealDensity->setPlaceholderText( Wt::WString::tr("resw-areal-density-placeholder") );
  m_arealDensity->addStyleClass("AD GridSecondCol GridSecondRow");
  m_arealDensity->setValue( 0.0 );
  m_arealDensity->valueChanged().connect( this, &RelEffShieldWidget::userUpdated );

  m_fitArealDensity = m_parametersFrame->addNew<Wt::WCheckBox>( WString::tr("Fit") );
  m_fitArealDensity->addStyleClass("AD GridThirdCol GridSecondRow GridJustifyEnd");
  m_fitArealDensity->setChecked( false );
  m_fitArealDensity->unChecked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitArealDensity->checked().connect( this, &RelEffShieldWidget::userUpdated );
  m_fitArealDensity->setChecked( true );

  // Optional "Bias AD" checkbox (RelActCalcAuto physical-model fits only; hidden by default).  Placed on the
  //  group box itself, so it is shown in both the material and generic frames; RelEffShieldWidget.css positions it
  //  in the empty space to the left of the material/generic switch, so it doesnt take up its own row (the RelActAuto
  //  curve options have a fixed height).  Enabled only while the areal density is being fit.
  m_biasArealDensity = addNew<Wt::WCheckBox>( WString::tr("resw-bias-ad") );
  m_biasArealDensity->addStyleClass( "RelEffShieldBiasAD" );
  m_biasArealDensity->setToolTip( WString::tr("resw-bias-ad-tt") );
  m_biasArealDensity->setHidden( true );
  m_biasArealDensity->checked().connect( this, &RelEffShieldWidget::userUpdated );
  m_biasArealDensity->unChecked().connect( this, &RelEffShieldWidget::userUpdated );

  m_stackedWidget->setCurrentIndex(0);

  userUpdated();
}//RelEffShieldWidget constructor


RelEffShieldWidget::~RelEffShieldWidget()
{
  // m_materialSuggest is owned by this widget (added via addChild in the
  //  constructor); Wt's parent destruction handles cleanup.
}//~RelEffShieldWidget()


bool RelEffShieldWidget::isMaterialSelected() const
{
  return !m_frameSwitch->isChecked();
}


void RelEffShieldWidget::setMaterialSelected( bool selected )
{
  m_stackedWidget->setCurrentIndex( selected ? 0 : 1 );
  m_frameSwitch->setChecked( !selected );
}


std::shared_ptr<const Material> RelEffShieldWidget::material( const std::string &text )
{
  const std::shared_ptr<const MaterialDB> matDB = MaterialDB::instance();
  assert( matDB );
  if( !matDB )
    return nullptr;

  if( text.empty() )
    return nullptr;

  try
  {
    std::shared_ptr<const Material> answer = matDB->material( text );
    if( answer )
      return answer;
  }catch(...)
  {
    //material wasnt in the database
  }

  //See if 'text' is a chemical formula, and if so add it to the suggestions so the user
  //  doesn't have to retype it next time.
  try
  {
    const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
    std::shared_ptr<const Material> mat = MaterialDB::materialFromChemicalFormula( text, db );
    return mat;
  }catch(...)
  {
    // No luck
  }

  return nullptr;
}//shared_ptr<const Material> material( const std::string &text )


std::shared_ptr<const Material> RelEffShieldWidget::material() const
{
  if( !isMaterialSelected() )
    return nullptr;

  const string text = SpecUtils::trim_copy( m_materialEdit->text().toUTF8() ); //Phone keyboards may add a space
  if( m_materialDefinition && (SpecUtils::trim_copy(m_materialDefinition->name) == text) )
    return m_materialDefinition;

  const std::shared_ptr<const Material> mat = material( text );

  // If the user typed a chemical formula, add it to this widget's suggestions so they don't have
  //  to retype it next time.  addFormulaMaterial() skips empties and de-duplicates.
  if( mat && m_materialSuggest )
    m_materialSuggest->addFormulaMaterial( mat->name );

  return mat;
}//shared_ptr<const Material> material() const


Wt::WString RelEffShieldWidget::materialNameTxt() const
{
  return m_materialEdit->text();
}


void RelEffShieldWidget::setMaterial(const std::string &material)
{
  m_materialDefinition.reset();
  m_materialEdit->setText(material);
  m_prevMaterial = m_materialEdit->text();
}


double RelEffShieldWidget::thickness() const
{
  const string txt = m_thicknessEdit->text().toUTF8();
  try
  {
    return PhysicalUnits::stringToDistance( txt );
  }catch(...)
  {
  }

  return 0.0;
}


Wt::WString RelEffShieldWidget::thicknessTxt() const
{
  return m_thicknessEdit->text();
}


void RelEffShieldWidget::setThickness( double thickness )
{
  const string txt = PhysicalUnits::printToBestLengthUnits(thickness, 5);
  setThickness( WString::fromUTF8(txt) );
}


void RelEffShieldWidget::setThickness( const Wt::WString &thickness )
{
  m_thicknessEdit->setText( thickness );
  m_prevThickness = thickness;
}


bool RelEffShieldWidget::fitThickness() const
{
  return m_fitThickness->isChecked();
}


void RelEffShieldWidget::setFitThickness(bool fit)
{
  m_fitThickness->setChecked( fit );
  m_thicknessEdit->setDisabled( fit );
}


double RelEffShieldWidget::atomicNumber() const
{
  return m_atomicNumber->value();
}


void RelEffShieldWidget::setAtomicNumber(double atomicNumber)
{
  m_atomicNumber->setValue(atomicNumber);
}


bool RelEffShieldWidget::fitAtomicNumber() const
{
  return m_fitAtomicNumber->isChecked();
}


void RelEffShieldWidget::setFitAtomicNumber(bool fit)
{
  m_fitAtomicNumber->setChecked( fit );
  m_atomicNumber->setDisabled( fit );
  if( fit && m_atomicNumber->text().empty() )
    m_atomicNumber->setText( "26" );
}


double RelEffShieldWidget::arealDensity() const
{
  return m_arealDensity->value();
}


void RelEffShieldWidget::setArealDensity(double arealDensity)
{
  m_arealDensity->setValue(arealDensity);
}


bool RelEffShieldWidget::fitArealDensity() const
{
  return m_fitArealDensity->isChecked();
}


void RelEffShieldWidget::setFitArealDensity(bool fit)
{
  m_fitArealDensity->setChecked( fit );
  m_arealDensity->setDisabled( fit );
}


void RelEffShieldWidget::setArealDensityBiasVisible( bool visible )
{
  m_biasArealDensity->setHidden( !visible );
}


bool RelEffShieldWidget::biasArealDensity() const
{
  return m_biasArealDensity->isChecked();
}


void RelEffShieldWidget::setBiasArealDensity( bool bias )
{
  m_biasArealDensity->setChecked( bias );
}


bool RelEffShieldWidget::nonEmpty() const
{
  if( isMaterialSelected() )
  {
    const std::shared_ptr<const Material> mat = material();
    if( !mat )
      return false;

    //if( fitThickness() )
    //  return true;

    //For the moment, even if AD is zero, we'll say its non-empty, as long as there is some text
    return !m_thicknessEdit->valueText().empty();
    //const double thick = thickness();
    //return (thick > 0.0);
  }//if( isMaterialSelected() )

  const double an = m_atomicNumber->value();
  return ( (((an >= 1.0) && (an <= 98.0)) || fitAtomicNumber())
          && (!m_arealDensity->valueText().empty() || fitArealDensity()) );
  
  //return (fitAtomicNumber() || ((m_atomicNumber->value() >= 1.0) && (m_atomicNumber->value() <= 98.0)))
  //      && (fitArealDensity() || (m_arealDensity->value() > 0.0));
}


void RelEffShieldWidget::resetState()
{
  setMaterialSelected(true); //As a generic shield, with its areal density fit, isnt empty
  resetMaterialEntryState();
  
  setFitThickness(true);
  setFitAtomicNumber(false);
  setFitArealDensity(true);
  m_limits = RelEffShieldLimits{};
}

void RelEffShieldWidget::resetMaterialEntryState()
{
  setMaterial("");
  setThickness(0.0);
  setAtomicNumber(26.0);
  setArealDensity(0.0);
}


void RelEffShieldWidget::userUpdated()
{
  m_arealDensity->setDisabled( m_fitArealDensity->isChecked() );
  m_atomicNumber->setDisabled( m_fitAtomicNumber->isChecked() );
  m_thicknessEdit->setDisabled( m_fitThickness->isChecked() );

  // Biasing the areal density only makes sense while it is being fit (material mode fits thickness, generic
  //  mode fits AD); grey-out (but keep checked state) otherwise.
  const bool fitting_ad = isMaterialSelected() ? m_fitThickness->isChecked() : m_fitArealDensity->isChecked();
  m_biasArealDensity->setEnabled( fitting_ad );

  const RelEffShieldLimits no_limits;
  if( !m_fitAtomicNumber->isChecked() )
  {
    m_limits.lowerAtomicNumber = no_limits.lowerAtomicNumber;
    m_limits.upperAtomicNumber = no_limits.upperAtomicNumber;
  }
  if( !fitting_ad )
  {
    m_limits.lowerArealDensity = no_limits.lowerArealDensity;
    m_limits.upperArealDensity = no_limits.upperArealDensity;
  }
  if( !m_biasArealDensity->isChecked() )
    m_limits.arealDensityBiasWeight = no_limits.arealDensityBiasWeight;

  m_changed.emit();
}


void RelEffShieldWidget::materialUpdated()
{ 
  const std::shared_ptr<const Material> mat = material();
  const string txt = SpecUtils::trim_copy( m_materialEdit->text().toUTF8() );
  if( !mat && !txt.empty() )
  {
    // When the user picks a suggestion, we first get here with only the part of its name they typed, so there is no message then;
    //  see `ShieldingSelect::handleUserChangedMaterialName()`
    const std::vector<std::shared_ptr<const Material>> &materials = MaterialDB::instance()->materials();
    const bool is_partial = std::any_of( begin(materials), end(materials), [&txt]( const std::shared_ptr<const Material> &m ) -> bool {
      return m && (SpecUtils::icontains(m->name, txt) || SpecUtils::icontains(m->description, txt));
    } );
    if( !is_partial )
      passMessage( WString::tr("ss-err-invalid-material").arg( Wt::Utils::htmlEncode(txt) ), WarningWidget::WarningMsgHigh );
    
    m_materialEdit->setText( m_prevMaterial );
    return;
  }//if( the text isnt a material )
  
  std::string name = mat ? mat->name : ""s;
  m_materialEdit->setText( name );
  m_prevMaterial = m_materialEdit->text();
  if( mat != m_materialDefinition )
  {
    m_materialDefinition.reset();
    m_limits = RelEffShieldLimits{};
  }

  if( !name.empty() && (m_thicknessEdit->text().empty() || (m_thicknessEdit->validate() != WValidator::State::Valid)) )
    setThickness( WString("0 cm") );

  userUpdated();
}


void RelEffShieldWidget::thicknessUpdated()
{
  // Check the text, as the validator of the field also accepts text without units, like "1 cm 50"
  string txt = SpecUtils::trim_copy( m_thicknessEdit->text().toUTF8() );
  if( !txt.empty() && (txt.find_first_not_of( " \t0123456789.eE+-" ) == string::npos) )
    txt += " cm"; // As ShieldingSelect does

  try
  {
    if( !txt.empty() )
      PhysicalUnits::stringToDistance( txt );
    setThickness( WString::fromUTF8(txt) );
  }catch( std::exception & )
  {
    passMessage( WString::tr("resw-err-thickness").arg( m_thicknessEdit->text() ), WarningWidget::WarningMsgHigh );
    m_thicknessEdit->setText( m_prevThickness );
    return;
  }

  userUpdated();
}//void thicknessUpdated()


void RelEffShieldWidget::materialTypeUpdated()
{
  m_stackedWidget->setCurrentIndex( m_frameSwitch->isChecked() ? 1 : 0 );
  m_limits = RelEffShieldLimits{};
  
  userUpdated();
}//materialTypeUpdated()


std::unique_ptr<RelEffShieldState> RelEffShieldWidget::state() const
{
  auto s = std::make_unique<RelEffShieldState>();
  s->materialSelected = isMaterialSelected();
  s->material = materialNameTxt().toUTF8();
  s->materialDefinition = m_materialDefinition;
  s->thickness = m_thicknessEdit->text().toUTF8();
  s->fitThickness = fitThickness();
  s->atomicNumber = atomicNumber();
  s->fitAtomicNumber = fitAtomicNumber();
  s->arealDensity = arealDensity();
  s->fitArealDensity = fitArealDensity();
  s->biasArealDensity = biasArealDensity();
  s->limits = m_limits;

  return s;
}


void RelEffShieldWidget::setState(const RelEffShieldState& s)
{
  m_frameSwitch->setChecked( !s.materialSelected );
  
  if( !s.materialSelected || ((s.atomicNumber >= 1) && (s.atomicNumber <= 98)) )
  {
    setAtomicNumber(s.atomicNumber);
    setFitAtomicNumber(s.fitAtomicNumber);
  }
  
  if( !s.materialSelected || (s.arealDensity >= 0.0) )
  {
    setArealDensity(s.arealDensity);
    setFitArealDensity(s.fitArealDensity);
  }
  
  if( s.materialSelected || !s.material.empty() )
  {
    setMaterial(s.material);
    m_materialDefinition = s.materialDefinition;
  }
  
  if( s.materialSelected || !s.thickness.empty() )
  {
    setThickness(s.thickness);
    setFitThickness(s.fitThickness);
  }

  setBiasArealDensity( s.biasArealDensity );
  m_limits = s.limits;

  //materialTypeUpdated(); //Not calling, because we dont want to emit that user changed things
  m_stackedWidget->setCurrentIndex( m_frameSwitch->isChecked() ? 1 : 0 );
}


Wt::Signal<> &RelEffShieldWidget::changed()
{
  return m_changed;
}


void RelEffShieldState::toXml( rapidxml::xml_node<> *node ) const
{
  using namespace rapidxml;

  xml_document<> *doc = node->document();
  assert( doc );
  xml_node<>* root = doc->allocate_node(node_element, "RelEffShield");
    
  auto allocateNode = [&](const char* name, const char* value) {
    char* nodeName = doc->allocate_string(name);
    char* nodeValue = doc->allocate_string(value);
    return doc->allocate_node(node_element, nodeName, nodeValue);
  };

  root->append_node(allocateNode("MaterialDefined", materialSelected ? "true" : "false"));
  root->append_node(allocateNode("material", material.c_str()));
  root->append_node(allocateNode("thickness", thickness.c_str()));
  root->append_node(allocateNode("fitThickness", fitThickness ? "true" : "false"));
  root->append_node(allocateNode("atomicNumber", std::to_string(atomicNumber).c_str()));
  root->append_node(allocateNode("fitAtomicNumber", fitAtomicNumber ? "true" : "false"));
  root->append_node(allocateNode("arealDensity", std::to_string(arealDensity).c_str()));
  root->append_node(allocateNode("fitArealDensity", fitArealDensity ? "true" : "false"));
  root->append_node(allocateNode("biasArealDensity", biasArealDensity ? "true" : "false"));

  node->append_node(root);
}//void RelEffShieldState::toXml(rapidxml::xml_node<>* node)


void RelEffShieldState::fromXml(const rapidxml::xml_node<>* node)
{
  const rapidxml::xml_node<>* val = node->first_node("MaterialDefined");
  if( !val )
    throw std::runtime_error( "RelEffShieldState: missing required node 'MaterialDefined'" );
  materialSelected = XML_VALUE_ICOMPARE(val, "true");
  
  val = XML_FIRST_NODE(node, "material");
  material = SpecUtils::xml_value_str(val);
  if( materialSelected && !material.empty() && !RelEffShieldWidget::material( material ) )
    throw std::runtime_error( "Invalid shielding material: '" + material + "'" );
  
  val = XML_FIRST_NODE(node, "thickness");
  thickness = SpecUtils::xml_value_str(val);
  try
  {
    thickness = PhysicalUnits::savedDistanceText( thickness );
  }catch( std::exception & )
  {
    // Not a thickness; #fitInput will throw if it is used
  }
  
  val = XML_FIRST_NODE(node, "fitThickness");
  fitThickness = val ? XML_VALUE_ICOMPARE(val, "true") : false;
  
  val = XML_FIRST_NODE(node, "atomicNumber");
  const string an_str = SpecUtils::xml_value_str(val);
  if( !SpecUtils::parse_double(an_str.c_str(), an_str.size(), atomicNumber) )
    atomicNumber = 26.0;
  
  val = XML_FIRST_NODE(node, "fitAtomicNumber");
  fitAtomicNumber = val ? XML_VALUE_ICOMPARE(val, "true") : false;
  
  val = XML_FIRST_NODE(node, "arealDensity");
  const string ad_str = SpecUtils::xml_value_str(val);  
  if( !SpecUtils::parse_double(ad_str.c_str(), ad_str.size(), arealDensity) )
    arealDensity = 0.0;
  
  val = XML_FIRST_NODE(node, "fitArealDensity");
  fitArealDensity = val ? XML_VALUE_ICOMPARE(val, "true") : false;

  val = XML_FIRST_NODE(node, "biasArealDensity");
  biasArealDensity = val ? XML_VALUE_ICOMPARE(val, "true") : false;
}//void RelEffShieldState::fromXml(const rapidxml::xml_node<>* node)


std::shared_ptr<RelActCalc::PhysicalModelShieldInput> RelEffShieldState::fitInput() const
{
  auto self_atten = std::make_shared<RelActCalc::PhysicalModelShieldInput>();
  if( materialSelected )
  {
    const bool use_definition = (materialDefinition && (materialDefinition->name == material));
    const std::shared_ptr<const Material> mat = use_definition ? materialDefinition
                                                               : RelEffShieldWidget::material( material );
    assert( mat );
    if( !mat )
      return nullptr;

    self_atten->material = make_shared<Material>( *mat );
    const double distance = PhysicalUnits::stringToDistance(thickness);
    self_atten->areal_density = distance * mat->density;
    
    // The rest of this scope is more to remind me in the future
    self_atten->fit_atomic_number = false;
    self_atten->fit_areal_density = fitThickness;
    
    if( fitThickness )
    {
      //RelActCalc::PhysicalModelShieldInput::sm_upper_allowed_areal_density_in_g_per_cm2 * PhysicalUnits::g_per_cm2;
      self_atten->lower_fit_areal_density = 0.0;
      self_atten->upper_fit_areal_density = 0.0;
    }
    
    self_atten->atomic_number = 0.0;
  }else
  {
    self_atten->atomic_number = atomicNumber;
    self_atten->areal_density = arealDensity * PhysicalUnits::g_per_cm2;
    
    self_atten->fit_atomic_number = fitAtomicNumber;
    self_atten->fit_areal_density = fitArealDensity;
    
    // The rest of this scope is more to remind me in the future
    self_atten->lower_fit_atomic_number = 1.0;
    self_atten->upper_fit_atomic_number = 98.0;
    
    if( fitArealDensity )
    {
      self_atten->lower_fit_areal_density = 0.0;
      self_atten->upper_fit_areal_density = 0.0;
    }
  }//if( materialSelected ) / else

  self_atten->ad_bias.use = biasArealDensity;
  limits.apply( *self_atten );

  return self_atten;
}//fitInput()



void RelEffShieldState::setStateFromFitInput( const RelActCalc::PhysicalModelShieldInput &input )
{
  if( input.material )
  {
    materialSelected = true;
    material = input.material->name;
    materialDefinition = input.material;
    const double dist = input.areal_density / input.material->density;
    thickness = PhysicalUnits::printToBestLengthUnits( dist, 6 );
  }else
  {
    materialSelected = false;
    material.clear();
    materialDefinition.reset();
    thickness = "";
  }
  
  atomicNumber = input.atomic_number;
  arealDensity = input.areal_density / PhysicalUnits::g_per_cm2;
  fitArealDensity = input.fit_areal_density;
  fitAtomicNumber = input.fit_atomic_number;
  fitThickness = input.fit_areal_density;
  biasArealDensity = input.ad_bias.use;

  limits = RelEffShieldLimits{};
  if( input.fit_atomic_number )
  {
    limits.lowerAtomicNumber = input.lower_fit_atomic_number;
    limits.upperAtomicNumber = input.upper_fit_atomic_number;
  }
  if( input.fit_areal_density )
  {
    limits.lowerArealDensity = input.lower_fit_areal_density;
    limits.upperArealDensity = input.upper_fit_areal_density;
  }
  if( input.ad_bias.use )
    limits.arealDensityBiasWeight = input.ad_bias.value;
}//void setStateFromFitInput( const RelActCalc::PhysicalModelShieldInput &input )


bool RelEffShieldState::operator==( const RelEffShieldState &rhs ) const
{
  if( (materialSelected != rhs.materialSelected) || (biasArealDensity != rhs.biasArealDensity) )
    return false;

  if( materialSelected )
    return (material == rhs.material)
           && (fitThickness == rhs.fitThickness)
           && (fitThickness || (thickness == rhs.thickness));

  return (fitAtomicNumber == rhs.fitAtomicNumber)
         && (fitAtomicNumber || (atomicNumber == rhs.atomicNumber))
         && (fitArealDensity == rhs.fitArealDensity)
         && (fitArealDensity || (arealDensity == rhs.arealDensity));
}//RelEffShieldState::operator==


void RelEffShieldLimits::apply( RelActCalc::PhysicalModelShieldInput &input ) const
{
  if( input.fit_atomic_number )
  {
    input.lower_fit_atomic_number = lowerAtomicNumber;
    input.upper_fit_atomic_number = upperAtomicNumber;
    if( upperAtomicNumber > lowerAtomicNumber )
      input.atomic_number = std::clamp( input.atomic_number, lowerAtomicNumber, upperAtomicNumber );
  }

  if( input.fit_areal_density )
  {
    input.lower_fit_areal_density = lowerArealDensity;
    input.upper_fit_areal_density = upperArealDensity;
    if( (upperArealDensity > lowerArealDensity)
       && ((input.areal_density < lowerArealDensity) || (input.areal_density > upperArealDensity)) )
      input.areal_density = 0.5*(lowerArealDensity + upperArealDensity);
  }

  if( input.ad_bias.use )
    input.ad_bias.value = arealDensityBiasWeight;
}//void RelEffShieldLimits::apply(...)


std::shared_ptr<RelActCalc::PhysicalModelShieldInput> RelEffShieldWidget::fitInput() const
{
  if( !nonEmpty() )
    return nullptr;
  
  auto s = std::make_shared<RelActCalc::PhysicalModelShieldInput>();
  
  if( isMaterialSelected() )
  {
    const std::shared_ptr<const Material> mat = material();
    assert( mat );
    if( !mat )
      return nullptr;

    s->material = make_shared<Material>(*mat);
    s->atomic_number = 0.0;
    s->fit_atomic_number = false;
    s->fit_areal_density = fitThickness();

    if( s->material && !s->fit_areal_density )
    {
      const double thick = thickness();
      if( thick < 0.0 )
        s->areal_density = 0.0;
      else
        s->areal_density = thick * s->material->density;
    }else
    {
      s->areal_density = 1.25*PhysicalUnits::g_per_cm2; //Arbitrary default value, just to make sure it's not zero, but also not to go wild incase last fit value was big
    }
  }else
  {
    const double an = atomicNumber();
    assert( an >= 0.9 && an <= 98.1 );
    if( an < 0.9 || an > 98.1 )
      return nullptr;

    s->atomic_number = an;
    s->fit_atomic_number = fitAtomicNumber();

    s->fit_areal_density = fitArealDensity();
    if( s->fit_areal_density )
      s->areal_density = 1.25*PhysicalUnits::g_per_cm2;
    else
      s->areal_density = arealDensity()*PhysicalUnits::g_per_cm2;
  }//if( isMaterialSelected() ) / else

  s->ad_bias.use = biasArealDensity();
  m_limits.apply( *s );

  return s;
}//shared_ptr<RelActCalc::PhysicalModelShieldInput> fitInput() const
