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
#include <set>
#include <string>
#include <iostream>

#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WPushButton.h>
#include <Wt/WInPlaceEdit.h>
#include <Wt/WContainerWidget.h>

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/RelEffShieldWidget.h"
#include "InterSpec/RelActAutoGuiRelEffOptions.h"


using namespace Wt;
using namespace std;

RelActAutoGuiRelEffOptions::RelActAutoGuiRelEffOptions(RelActAutoGui *gui, Wt::WString name)
    : Wt::WContainerWidget(),
      m_gui(gui),
      m_rel_eff_eqn_form(nullptr),
      m_eqn_order_div(nullptr),
      m_rel_eff_eqn_order_label(nullptr),
      m_rel_eff_eqn_order(nullptr),
      m_rel_eff_curve_name(nullptr),
      m_pu_corr_enabled( false ),
      m_pu_corr_div(nullptr),
      m_pu_corr_method(nullptr),
      m_phys_model_opts(nullptr),
      m_phys_model_shields(nullptr),
      m_phys_model_self_atten(nullptr),
      m_phys_ext_attens(nullptr),
      m_phys_model_corr_fcn(nullptr),
      m_phys_model_corr_fcn_div(nullptr),
      m_phys_model_corr_fcn_label(nullptr),
      m_phys_model_use_hoerl(nullptr),
      m_phys_model_same_corr_fcn_on_all_curves(nullptr),
      m_phys_model_same_ext_shield_all_curves(nullptr),
      m_phys_model_shielded_by_other_curves(nullptr),
      m_shielding_curves_div(nullptr),
      m_shielding_curve_cbs(),
      m_eqn_txt(nullptr),
      m_add_del_rel_eff_div(nullptr),
      m_add_rel_eff_btn(nullptr),
      m_del_rel_eff_btn(nullptr),
      m_add_rel_eff_curve_signal(),
      m_del_rel_eff_curve_signal(),
      m_name_changed_signal(),
      m_eqn_form_changed(),
      m_same_corr_fcn_on_all_curves(),
      m_same_ext_shield_on_all_curves(),
      m_shielded_by_other_curves(),
      m_shielding_curve_toggled(),
      m_options_changed_signal(),
      m_has_multiple_phys_models(false)
{
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( app )
    app->useMessageResourceBundle( "RelActAutoGuiRelEffOptions" );
  addStyleClass( "RelEffCurveOptions" );

  InterSpec * const viewer = InterSpec::instance();
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", viewer );

  m_rel_eff_curve_name = addNew<WInPlaceEdit>();
  m_rel_eff_curve_name->setStyleClass( "RelEffCurveName" );
  m_rel_eff_curve_name->setPlaceholderText( WString::tr("raageo-curve-name") );
  m_rel_eff_curve_name->setButtonsEnabled( false );
  m_rel_eff_curve_name->setText( name );
  m_rel_eff_curve_name->valueChanged().connect( this, &RelActAutoGuiRelEffOptions::emitNameChanged );

  WContainerWidget *eqnTypeDiv = addNew<WContainerWidget>();
  eqnTypeDiv->addStyleClass( "EqnTypeDiv" );

  WLabel *label = eqnTypeDiv->addNew<WLabel>( WString::tr("raageo-eqn-type") );

  m_rel_eff_eqn_form = eqnTypeDiv->addNew<WComboBox>();
  m_rel_eff_eqn_form->addStyleClass( "GridSecondCol GridFirstRow" );
  label->setBuddy( m_rel_eff_eqn_form );
  m_rel_eff_eqn_form->activated().connect( this, &RelActAutoGuiRelEffOptions::handleRelEffEqnTypeChanged );
  
  
  HelpSystem::attachToolTipOn( {eqnTypeDiv}, WString::tr("raageo-eqn-type-tt"), showToolTips );
  
  // Will assume FramEmpirical is the highest
  static_assert( static_cast<int>(RelActCalc::RelEffEqnForm::FramPhysicalModel)
                > static_cast<int>(RelActCalc::RelEffEqnForm::LnXLnY),
                "RelEffEqnForm was changed!"
                );
  
  
  for( int i = 0; i <= static_cast<int>(RelActCalc::RelEffEqnForm::FramPhysicalModel); ++i )
  {
    const auto eqn_form = RelActCalc::RelEffEqnForm( i );
    
    WString txt;
    switch( eqn_form )
    {
      case RelActCalc::RelEffEqnForm::LnX:
        //y = a + b*ln(x) + c*(ln(x))^2 + d*(ln(x))^3 + ...
        txt = WString::tr("raageo-eqn-log-x");
        break;
        
      case RelActCalc::RelEffEqnForm::LnY:
        //y = exp( a + b*x + c/x + d/x^2 + e/x^3 + ... )
        txt = WString::tr("raageo-eqn-log-y");
        break;
        
      case RelActCalc::RelEffEqnForm::LnXLnY:
        //y = exp( a  + b*(lnx) + c*(lnx)^2 + d*(lnx)^3 + ... )
        txt = WString::tr("raageo-eqn-log-x-log-y");
        break;
        
      case RelActCalc::RelEffEqnForm::FramEmpirical:
        //y = exp( a + b/x^2 + c*(lnx) + d*(lnx)^2 + e*(lnx)^3 )
        txt = WString::tr("raageo-eqn-empirical");
        break;
        
      case RelActCalc::RelEffEqnForm::FramPhysicalModel:
        txt = WString::tr("raageo-eqn-physical");
        break;
    }
    
    m_rel_eff_eqn_form->addItem( txt );
  }//for( loop over RelEffEqnForm )
  
  m_rel_eff_eqn_form->setCurrentIndex( static_cast<int>(RelActCalc::RelEffEqnForm::LnX) );
  
  m_eqn_order_div = addNew<WContainerWidget>();
  m_eqn_order_div->addStyleClass( "EqnOrderDiv" );

  label = m_eqn_order_div->addNew<WLabel>( WString::tr("raageo-eqn-order") );
  m_rel_eff_eqn_order = m_eqn_order_div->addNew<WComboBox>();
  label->setBuddy( m_rel_eff_eqn_order );
  m_rel_eff_eqn_order->activated().connect( m_gui, &RelActAutoGui::handleRelEffEqnOrderChanged );
  
  m_rel_eff_eqn_order->addItem( "0" );
  m_rel_eff_eqn_order->addItem( "1" );
  m_rel_eff_eqn_order->addItem( "2" );
  m_rel_eff_eqn_order->addItem( "3" );
  m_rel_eff_eqn_order->addItem( "4" );
  m_rel_eff_eqn_order->addItem( "5" );
  m_rel_eff_eqn_order->addItem( "6" );
  m_rel_eff_eqn_order->setCurrentIndex( 3 );
  
  HelpSystem::attachToolTipOn( {m_eqn_order_div}, WString::tr("raageo-eqn-order-tt"), showToolTips );

  m_pu_corr_div = addNew<WContainerWidget>();
  m_pu_corr_div->addStyleClass( "PuCorrDiv" );

  label = m_pu_corr_div->addNew<WLabel>( WString::tr("raageo-pu242-corr") );
  m_pu_corr_method = m_pu_corr_div->addNew<WComboBox>();
  label->setBuddy( m_pu_corr_method );
  m_pu_corr_method->activated().connect( m_gui, &RelActAutoGui::handlePuByCorrelationChanged );
  HelpSystem::attachToolTipOn( {m_pu_corr_div}, WString::tr("raageo-pu242-corr-tt"), showToolTips );
  m_pu_corr_div->hide();
  m_pu_corr_enabled = false;

  
    
  m_phys_model_opts = addNew<WContainerWidget>();
  m_phys_model_opts->addStyleClass( "PhysicalModelOpts" );

  // We will pu the Use
  WContainerWidget *phys_opt_row = m_phys_model_opts->addNew<WContainerWidget>();
  phys_opt_row->setStyleClass( "PhysicalModelOptRow" );

  DetectorDisplay *det_disp = phys_opt_row->addNew<DetectorDisplay>( viewer );

  WContainerWidget *phys_opt_cb_row = phys_opt_row->addNew<WContainerWidget>();
  phys_opt_cb_row->addStyleClass( "PhysOptionCbDiv" );

  // Correction function selector.  By default users only see the simple "Hoerl Corr." checkbox (None/Hoerl);
  //  the full None/Hoerl/Chebyshev drop-down is only revealed when a Chebyshev correction is loaded (see
  //  `updateCorrFcnWidgetVisibility`).  The drop-down `m_phys_model_corr_fcn` stays the source of truth
  //  (combo index == PhysModelCorrFcn enum value), so all read/solve/save paths are unchanged.
  //  The label and drop-down share one grid cell with the checkbox (the two are never visible at once).
  m_phys_model_corr_fcn_div = phys_opt_cb_row->addNew<WContainerWidget>();
  m_phys_model_corr_fcn_div->addStyleClass( "CorrFcnDiv PhysOptionCb GridFirstRow GridFirstCol" );
  m_phys_model_corr_fcn_label = m_phys_model_corr_fcn_div->addNew<WLabel>( WString::tr("raageo-corr-fcn") );
  m_phys_model_corr_fcn = m_phys_model_corr_fcn_div->addNew<WComboBox>();
  m_phys_model_corr_fcn->addStyleClass( "CorrFcnCombo" );
  m_phys_model_corr_fcn_label->setBuddy( m_phys_model_corr_fcn );
  m_phys_model_corr_fcn->addItem( WString::tr("raageo-corr-none") );       // None (index 0)
  m_phys_model_corr_fcn->addItem( WString::tr("raageo-corr-hoerl") );      // Hoerl (index 1)
  m_phys_model_corr_fcn->addItem( WString::tr("raageo-corr-chebyshev") );  // Chebyshev (index 2)
  m_phys_model_corr_fcn->setCurrentIndex( static_cast<int>(RelActCalc::PhysModelCorrFcn::Hoerl) );
  m_phys_model_corr_fcn->activated().connect( this, &RelActAutoGuiRelEffOptions::handlePhysModelCorrFcnChanged );
  HelpSystem::attachToolTipOn( {m_phys_model_corr_fcn}, WString::tr("raageo-corr-fcn-tt"), showToolTips );

  // The simple checkbox shown to users by default; it occupies the same grid cell as the drop-down and its label
  //  (the two are never visible at once).  Checked => Hoerl, unchecked => None.
  m_phys_model_use_hoerl = phys_opt_cb_row->addNew<WCheckBox>( WString::tr("raageo-use-hoerl-corr") );
  m_phys_model_use_hoerl->addStyleClass( "UseCorrFcnCb CbNoLineBreak PhysOptionCb GridFirstRow GridFirstCol" );
  m_phys_model_use_hoerl->setChecked( true );
  m_phys_model_use_hoerl->checked().connect( this, &RelActAutoGuiRelEffOptions::handleUseHoerlCheckboxChanged );
  m_phys_model_use_hoerl->unChecked().connect( this, &RelActAutoGuiRelEffOptions::handleUseHoerlCheckboxChanged );
  HelpSystem::attachToolTipOn( {m_phys_model_use_hoerl}, WString::tr("raageo-use-hoerl-corr-tt"), showToolTips );

  // Default to the checkbox; the drop-down only appears for Chebyshev.
  updateCorrFcnWidgetVisibility();

  // The self-/external-attenuation areal-density biasing is set per-shield via each RelEffShieldWidget's
  //  own "Bias AD" checkbox (see `setArealDensityBiasVisible`).

  // Add the new checkboxes for shared settings
  m_phys_model_same_corr_fcn_on_all_curves = phys_opt_cb_row->addNew<WCheckBox>( WString::tr("raageo-share-corr-fcn") );
  m_phys_model_same_corr_fcn_on_all_curves->addStyleClass( "SameHoerlAllCurvesCb CbNoLineBreak PhysOptionCb GridFirstRow GridSecondCol" );
  m_phys_model_same_corr_fcn_on_all_curves->setChecked( false );
  m_phys_model_same_corr_fcn_on_all_curves->checked().connect( this, &RelActAutoGuiRelEffOptions::handleSameCorrFcnOnAllCurvesChanged );
  m_phys_model_same_corr_fcn_on_all_curves->unChecked().connect( this, &RelActAutoGuiRelEffOptions::handleSameCorrFcnOnAllCurvesChanged );
  m_phys_model_same_corr_fcn_on_all_curves->hide();
  
  HelpSystem::attachToolTipOn( {m_phys_model_same_corr_fcn_on_all_curves}, WString::tr("raageo-share-corr-fcn-tt"), showToolTips );


  m_phys_model_same_ext_shield_all_curves = phys_opt_cb_row->addNew<WCheckBox>( WString::tr("raageo-share-ext-atten") );
  m_phys_model_same_ext_shield_all_curves->addStyleClass( "SameExtShieldAllCurvesCb PhysOptionCb GridSecondRow GridFirstCol" );
  m_phys_model_same_ext_shield_all_curves->setChecked( false );
  m_phys_model_same_ext_shield_all_curves->checked().connect( this, &RelActAutoGuiRelEffOptions::handleSameExternalShieldingChanged );
  m_phys_model_same_ext_shield_all_curves->unChecked().connect( this, &RelActAutoGuiRelEffOptions::handleSameExternalShieldingChanged );
  m_phys_model_same_ext_shield_all_curves->hide();
  
  HelpSystem::attachToolTipOn( {m_phys_model_same_ext_shield_all_curves}, WString::tr("raageo-share-ext-atten-tt"), showToolTips );

  m_phys_model_shielded_by_other_curves = phys_opt_cb_row->addNew<WCheckBox>( WString::tr("raageo-shielded-by-other-curves") );
  m_phys_model_shielded_by_other_curves->addStyleClass( "ShieldedByOtherCurvesCb PhysOptionCb GridSecondRow GridSecondCol" );
  m_phys_model_shielded_by_other_curves->setChecked( false );
  m_phys_model_shielded_by_other_curves->checked().connect( this, &RelActAutoGuiRelEffOptions::handleShieldedByOtherCurvesChanged );
  m_phys_model_shielded_by_other_curves->unChecked().connect( this, &RelActAutoGuiRelEffOptions::handleShieldedByOtherCurvesChanged );
  m_phys_model_shielded_by_other_curves->hide();

  HelpSystem::attachToolTipOn( {m_phys_model_shielded_by_other_curves}, WString::tr("raageo-shielded-by-other-curves-tt"), showToolTips );

  // The per-curve checkboxes get filled out by `setOtherPhysModelCurves(...)`
  m_shielding_curves_div = phys_opt_cb_row->addNew<WContainerWidget>();
  m_shielding_curves_div->addStyleClass( "ShieldingCurvesDiv PhysOptionCb GridThirdRow GridFirstCol GridSpanTwoCol" );
  m_shielding_curves_div->hide();

  m_phys_model_shields = m_phys_model_opts->addNew<WContainerWidget>();
  m_phys_model_shields->addStyleClass( "PhysicalModelShields" );

  m_phys_ext_attens = m_phys_model_shields->addNew<WContainerWidget>();
  m_phys_model_opts->hide();

  //WContainerWidget *spacer = new WContainerWidget( this );
  //spacer->addStyleClass( "RelActAutoSpacer" );

  m_eqn_txt = addNew<WText>();
  m_eqn_txt->addStyleClass( "RelEffEqnTxt" );
  m_eqn_txt->addStyleClass( "SelectAllTxt" );

  m_add_del_rel_eff_div = addNew<WContainerWidget>();
  m_add_del_rel_eff_div->addStyleClass( "AddDelRelEffDiv" );

  m_del_rel_eff_btn = m_add_del_rel_eff_div->addNew<WPushButton>();
  m_del_rel_eff_btn->setIcon( Wt::WLink( "InterSpec_resources/images/minus_min_black.svg" ) );
  m_del_rel_eff_btn->setStyleClass( "Wt-icon DelRelEffCurve" );
  m_del_rel_eff_btn->clicked().connect( this, &RelActAutoGuiRelEffOptions::emitDelRelEffCurve );
  m_del_rel_eff_btn->hide();
  
  HelpSystem::attachToolTipOn( {m_del_rel_eff_btn}, WString::tr("raageo-del-rel-eff-curve-tt"), showToolTips );

  m_add_rel_eff_btn = m_add_del_rel_eff_div->addNew<WPushButton>();
  m_add_rel_eff_btn->setIcon( Wt::WLink( "InterSpec_resources/images/plus_min_black.svg" ) );
  m_add_rel_eff_btn->setStyleClass( "Wt-icon AddRelEffCurve" );
  m_add_rel_eff_btn->clicked().connect( this, &RelActAutoGuiRelEffOptions::emitAddRelEffCurve );
  HelpSystem::attachToolTipOn( {m_add_rel_eff_btn}, WString::tr("raageo-add-rel-eff-curve-tt"), showToolTips );
}

RelActAutoGuiRelEffOptions::~RelActAutoGuiRelEffOptions() {
    std::cout << "\n\n\n~RelActAutoGuiRelEffOptions\n\n\n";
}

void RelActAutoGuiRelEffOptions::showAndHideOptionsForEqnType()
{
  const RelActCalc::RelEffEqnForm eqn_type
                  = RelActCalc::RelEffEqnForm( std::max( 0, m_rel_eff_eqn_form->currentIndex() ) );
  
  const bool is_physical = (eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel);
  
  m_eqn_order_div->setHidden( is_physical );
  m_phys_model_opts->setHidden( !is_physical );

  // When showing the physical-model options, pick the right correction control (checkbox vs. drop-down).
  if( is_physical )
    updateCorrFcnWidgetVisibility();

  // Hide multi-curve options if not a physical model
  if( !is_physical )
  {
    m_phys_model_same_corr_fcn_on_all_curves->hide();
    m_phys_model_same_ext_shield_all_curves->hide();
    m_phys_model_shielded_by_other_curves->hide();
  }else
  {
    // Show multi-curve options only if there are multiple physical models
    const bool show_shared_options = (m_has_multiple_phys_models && is_physical);
    m_phys_model_same_corr_fcn_on_all_curves->setHidden(!show_shared_options);
    m_phys_model_same_ext_shield_all_curves->setHidden(!show_shared_options);
    m_phys_model_shielded_by_other_curves->setHidden(!show_shared_options);
  }
  updateShieldingCurvesVisibility();
  
  if( is_physical && !m_phys_model_self_atten )
    initPhysModelShields();
}

void RelActAutoGuiRelEffOptions::setHasMultiplePhysicalModels(const bool has_multiple_phys_models)
{
  if( m_has_multiple_phys_models != has_multiple_phys_models )
  {
    m_has_multiple_phys_models = has_multiple_phys_models;
    
    // Only show shared options if this is a physical model and there are multiple physical models
    const bool is_physical = (rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel);
    const bool show_shared_options = (m_has_multiple_phys_models && is_physical);

    m_phys_model_same_corr_fcn_on_all_curves->setHidden(!show_shared_options);
    m_phys_model_same_ext_shield_all_curves->setHidden(!show_shared_options);
    m_phys_model_shielded_by_other_curves->setHidden(!show_shared_options);
    updateShieldingCurvesVisibility();
  }
}

bool RelActAutoGuiRelEffOptions::physModelSameCorrFcnOnAllCurves() const
{
  return m_phys_model_same_corr_fcn_on_all_curves->isChecked();
}

void RelActAutoGuiRelEffOptions::setPhysModelSameCorrFcnOnAllCurves(const bool same_corr_fcn_all_curves)
{
  m_phys_model_same_corr_fcn_on_all_curves->setChecked(same_corr_fcn_all_curves);
}

bool RelActAutoGuiRelEffOptions::physModelSameExtShieldAllCurves() const
{
  return m_phys_model_same_ext_shield_all_curves->isChecked();
}

void RelActAutoGuiRelEffOptions::setPhysModelSameExtShieldAllCurves(const bool same_ext_shield_all_curves)
{
  m_phys_model_same_ext_shield_all_curves->setChecked(same_ext_shield_all_curves);

  if( same_ext_shield_all_curves )
  {
    m_phys_model_shielded_by_other_curves->setChecked( false );
    updateShieldingCurvesVisibility();
  }
}


bool RelActAutoGuiRelEffOptions::physModelShieldedByOtherCurves() const
{
  return m_phys_model_shielded_by_other_curves->isChecked();
}


void RelActAutoGuiRelEffOptions::setPhysModelShieldedByOtherCurves( const bool shielded_by_others )
{
  m_phys_model_shielded_by_other_curves->setChecked( shielded_by_others );
  if( shielded_by_others )
    m_phys_model_same_ext_shield_all_curves->setChecked( false );
  updateShieldingCurvesVisibility();
}


void RelActAutoGuiRelEffOptions::setOtherPhysModelCurves( const vector<pair<const RelActAutoGuiRelEffOptions *,WString>> &curves )
{
  // Keep the current selection, for the curves that are still present
  set<const RelActAutoGuiRelEffOptions *> previously_checked;
  for( const pair<const RelActAutoGuiRelEffOptions *,WCheckBox *> &curve_cb : m_shielding_curve_cbs )
  {
    if( curve_cb.second->isChecked() )
      previously_checked.insert( curve_cb.first );
  }

  m_shielding_curve_cbs.clear();
  m_shielding_curves_div->clear();
  m_shielding_curves_div->addNew<WLabel>( WString::tr("raageo-shielded-by-label") );

  InterSpec * const viewer = InterSpec::instance();
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", viewer );

  bool any_checked = false;
  for( const pair<const RelActAutoGuiRelEffOptions *,WString> &curve : curves )
  {
    const RelActAutoGuiRelEffOptions * const other_curve = curve.first;
    assert( other_curve && (other_curve != this) );

    WCheckBox *cb = m_shielding_curves_div->addNew<WCheckBox>( curve.second );
    cb->addStyleClass( "CbNoLineBreak" );
    cb->setChecked( previously_checked.count(other_curve) != 0 );
    any_checked = (any_checked || cb->isChecked());
    HelpSystem::attachToolTipOn( {cb}, WString::tr("raageo-shielded-by-curve-tt"), showToolTips );

    cb->checked().connect( this, [this,other_curve](){
      m_shielding_curve_toggled.emit( this, other_curve, true );
    } );
    cb->unChecked().connect( this, [this,other_curve](){
      m_shielding_curve_toggled.emit( this, other_curve, false );
    } );

    m_shielding_curve_cbs.emplace_back( other_curve, cb );
  }//for( const auto &curve : curves )

  // If the curves shielding this one were removed, or are no longer physical models, this curve is no longer shielded
  if( !any_checked )
    m_phys_model_shielded_by_other_curves->setChecked( false );

  updateShieldingCurvesVisibility();
}//void setOtherPhysModelCurves(...)


set<const RelActAutoGuiRelEffOptions *> RelActAutoGuiRelEffOptions::shieldingCurves() const
{
  set<const RelActAutoGuiRelEffOptions *> answer;
  if( (rel_eff_eqn_form() != RelActCalc::RelEffEqnForm::FramPhysicalModel)
     || !m_phys_model_shielded_by_other_curves->isChecked() )
  {
    return answer;
  }

  for( const pair<const RelActAutoGuiRelEffOptions *,WCheckBox *> &curve_cb : m_shielding_curve_cbs )
  {
    if( curve_cb.second->isChecked() )
      answer.insert( curve_cb.first );
  }

  return answer;
}//shieldingCurves()


void RelActAutoGuiRelEffOptions::setShieldingCurves( const set<const RelActAutoGuiRelEffOptions *> &curves )
{
  bool any_checked = false;
  for( const pair<const RelActAutoGuiRelEffOptions *,WCheckBox *> &curve_cb : m_shielding_curve_cbs )
  {
    const bool checked = (curves.count( curve_cb.first ) != 0);
    curve_cb.second->setChecked( checked );
    any_checked = (any_checked || checked);
  }

  setPhysModelShieldedByOtherCurves( any_checked );
}//void setShieldingCurves(...)


bool RelActAutoGuiRelEffOptions::isShowingShieldingCurves() const
{
  return !m_shielding_curves_div->isHidden();
}


void RelActAutoGuiRelEffOptions::updateShieldingCurvesVisibility()
{
  // With only one other physical model curve, the "Shielded by other curves" checkbox is the whole choice
  const bool show = ((rel_eff_eqn_form() == RelActCalc::RelEffEqnForm::FramPhysicalModel)
                     && m_has_multiple_phys_models
                     && m_phys_model_shielded_by_other_curves->isChecked()
                     && (m_shielding_curve_cbs.size() > 1));
  m_shielding_curves_div->setHidden( !show );
}//void updateShieldingCurvesVisibility()

void RelActAutoGuiRelEffOptions::handleRelEffEqnTypeChanged()
{
  showAndHideOptionsForEqnType();
  m_eqn_form_changed.emit( this );
}//void handleRelEffEqnTypeChanged()

void RelActAutoGuiRelEffOptions::handleSameCorrFcnOnAllCurvesChanged()
{
  m_same_corr_fcn_on_all_curves.emit(this);
}


void RelActAutoGuiRelEffOptions::handleSameExternalShieldingChanged()
{
  m_same_ext_shield_on_all_curves.emit(this);
}

void RelActAutoGuiRelEffOptions::handleShieldedByOtherCurvesChanged()
{
  updateShieldingCurvesVisibility();
  m_shielded_by_other_curves.emit(this);
}

void RelActAutoGuiRelEffOptions::initPhysModelShields()
{
  if( m_phys_model_self_atten )
  {
    m_phys_model_self_atten->resetState();
  }else
  {
    m_phys_model_self_atten = m_phys_model_shields->insertWidget( 0, std::make_unique<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::SelfAtten ) );
    m_phys_model_self_atten->setArealDensityBiasVisible( true );
    m_phys_model_self_atten->changed().connect( this, &RelActAutoGuiRelEffOptions::emitOptionsChanged );
  }
  
  vector<RelEffShieldWidget *> starting_ext_shields;
  const vector<WWidget *> &ext_atten_widgets = m_phys_ext_attens->children();
  for( WWidget *w : ext_atten_widgets )
  {
    RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( w );
    assert( sw );
    if( sw )
      starting_ext_shields.push_back( sw );
  }
  
  if( starting_ext_shields.empty() )
  {
    RelEffShieldWidget *sw = m_phys_ext_attens->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
    sw->setArealDensityBiasVisible( true );
    sw->changed().connect( this, &RelActAutoGuiRelEffOptions::emitOptionsChanged );
  }else
  {
    starting_ext_shields[0]->resetState();
    for( size_t i = 1; i < starting_ext_shields.size(); ++i )
      m_phys_ext_attens->removeWidget( starting_ext_shields[i] ); // unique_ptr goes out of scope, deleting widget
  }//if( starting_ext_shields.empty() )
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::addRelEffCurve()
{
  return m_add_rel_eff_curve_signal;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::delRelEffCurve()
{
  return m_del_rel_eff_curve_signal;
}

Wt::Signal<RelActAutoGuiRelEffOptions *,Wt::WString> &RelActAutoGuiRelEffOptions::nameChanged()
{
  return m_name_changed_signal;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::equationTypeChanged()
{
  return m_eqn_form_changed;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::sameCorrFcnOnAllCurvesChanged()
{
  return m_same_corr_fcn_on_all_curves;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::sameExternalShieldingChanged()
{
  return m_same_ext_shield_on_all_curves;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::shieldedByOtherCurvesChanged()
{
  return m_shielded_by_other_curves;
}

Wt::Signal<RelActAutoGuiRelEffOptions *, const RelActAutoGuiRelEffOptions *, bool> &RelActAutoGuiRelEffOptions::shieldingCurveToggled()
{
  return m_shielding_curve_toggled;
}

Wt::Signal<RelActAutoGuiRelEffOptions *> &RelActAutoGuiRelEffOptions::optionsChanged()
{
  return m_options_changed_signal;
}

void RelActAutoGuiRelEffOptions::emitAddRelEffCurve()
{
  m_add_rel_eff_curve_signal.emit( this );
}

void RelActAutoGuiRelEffOptions::emitDelRelEffCurve()
{
  m_del_rel_eff_curve_signal.emit( this );
}

void RelActAutoGuiRelEffOptions::emitNameChanged()
{
  m_name_changed_signal.emit( this, m_rel_eff_curve_name->text() );
}

void RelActAutoGuiRelEffOptions::emitOptionsChanged()
{
  m_options_changed_signal.emit( this );
}


void RelActAutoGuiRelEffOptions::setIsOnlyOneRelEffCurve( const bool is_only_rel_eff_curve )
{
  m_del_rel_eff_btn->setHidden( is_only_rel_eff_curve );
  m_rel_eff_curve_name->setHidden( is_only_rel_eff_curve );
  m_rel_eff_curve_name->setHidden( is_only_rel_eff_curve );
}

Wt::WString RelActAutoGuiRelEffOptions::name() const
{
  return m_rel_eff_curve_name->text();
}

void RelActAutoGuiRelEffOptions::setName( const Wt::WString &name )
{
  m_rel_eff_curve_name->setText( name );
  m_name_changed_signal.emit( this, name );
}

void RelActAutoGuiRelEffOptions::setRelEffCurveInput( const RelActCalcAuto::RelEffCurveInput &rel_eff )
{
  if( !rel_eff.name.empty() && (rel_eff.name != m_rel_eff_curve_name->text().toUTF8()) )
  {
    m_rel_eff_curve_name->setText( WString::fromUTF8(rel_eff.name) );
    m_name_changed_signal.emit( this, m_rel_eff_curve_name->text() );
  }

  m_rel_eff_eqn_form->setCurrentIndex( static_cast<int>(rel_eff.rel_eff_eqn_type) );
  showAndHideOptionsForEqnType();
  setCascadeSumming( rel_eff.cascade_summing );

  if( rel_eff.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel )
  {
    setPhysModelCorr( rel_eff.phys_model_corr );
    initPhysModelShields();
    assert( m_phys_model_self_atten );
    
    if( rel_eff.phys_model_self_atten )
    {
      RelEffShieldState state;
      state.setStateFromFitInput( *rel_eff.phys_model_self_atten );
      m_phys_model_self_atten->setState( state );
    }else
    {
      m_phys_model_self_atten->resetState();
    }
    
    const size_t num_ext_atten = std::max( size_t(1), rel_eff.phys_model_external_atten.size() );

    // Remove any extra external attenuation widgets
    // Wt4: m_phys_ext_attens owns these children via unique_ptr - `delete` would double-free.
    //  (iterating a copy of children(), so mutating the live container in the loop is safe)
    const vector<WWidget *> starting_ext_atten_widgets = m_phys_ext_attens->children();
    for( size_t i = num_ext_atten; i < starting_ext_atten_widgets.size(); ++i )
      m_phys_ext_attens->removeWidget( starting_ext_atten_widgets[i] );

    // Reset the state of any remaining external attenuation widgets (JIC - probably dont really need to do this)
    for( int i = 0; i < m_phys_ext_attens->children().size(); ++i )
    {
      RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[i] );
      assert( sw );
      if( sw )
        sw->resetState();
    }

    // Add any new external attenuation widgets
    while( m_phys_ext_attens->children().size() < num_ext_atten )
    {
      RelEffShieldWidget *sw = m_phys_ext_attens->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
      sw->setArealDensityBiasVisible( true );
      sw->changed().connect( this, &RelActAutoGuiRelEffOptions::emitOptionsChanged );
    }

    assert( m_phys_ext_attens->children().size() == num_ext_atten );

    for( size_t i = 0; i < std::min(num_ext_atten, m_phys_ext_attens->children().size()); ++i )
    {
      RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[i] );
      assert( sw );
      if( !sw )
        continue;
      
      if( (i < rel_eff.phys_model_external_atten.size()) && rel_eff.phys_model_external_atten[i] )
      {
        RelEffShieldState state;
        state.setStateFromFitInput( *rel_eff.phys_model_external_atten[i] );
        sw->setState( state );
      }else
      {
        sw->resetState();
      }
    }//for( size_t i = 0; i < std::min(num_ext_atten, m_phys_ext_attens->children().size()); ++i )

    // `rel_eff.shielded_by_other_phys_model_curve_shieldings` refers to other curves, so is set by the owning
    //  `RelActAutoGui`, via `setShieldingCurves(...)`.
  }else
  {
    // Configurations can have higher orders than we normally offer
    const int eqn_order = static_cast<int>( rel_eff.rel_eff_eqn_order );
    while( m_rel_eff_eqn_order->count() <= eqn_order )
      m_rel_eff_eqn_order->addItem( std::to_string( m_rel_eff_eqn_order->count() ) );
    m_rel_eff_eqn_order->setCurrentIndex( eqn_order );
  }

  
  // We will be a bit cheap here, and set one entry in pu correlation selector, and then
  //  rely on `updateDuringRenderForNuclideChange()` to input all the actual options
  m_pu_corr_method->clear();
  m_pu_corr_method->addItem( RelActCalc::to_description(rel_eff.pu242_correlation_method) );
  m_pu_corr_method->setCurrentIndex( m_pu_corr_method->count() - 1 );

  updatePuCorrelationOptions( rel_eff.nuclides );
    

  // We are not dealing with below constraints, as we will display them in the nuclide areas
  //std::vector<ActRatioConstraint> rel_eff.act_ratio_constraints;
  //std::vector<MassFractionConstraint> rel_eff.mass_fraction_constraints;
}

void RelActAutoGuiRelEffOptions::updatePuCorrelationOptions( const vector<RelActCalcAuto::NucInputInfo> &nuclides )
{
  set<string> nuc_names;
  for( const RelActCalcAuto::NucInputInfo &src : nuclides )
  {
    const SandiaDecay::Nuclide *src_nuc = RelActCalcAuto::nuclide(src.source);
    if( src_nuc )
      nuc_names.insert( src_nuc->symbol );
  }//for( const RelActCalcAuto::NucInputInfo &src : nuclides )


  // We need Pu238, Pu239, and Pu240 for Bignan95_PWR and Bignan95_BWR.
  // We need Pu239 and at least one other isotope for ByPu239Only.
  const bool can_bignan = (nuc_names.count("Pu238") && nuc_names.count("Pu239")
                           && nuc_names.count("Pu240"));
  const bool can_239only = (nuc_names.count("Pu239")
                             && (nuc_names.count("Pu238") || nuc_names.count("Pu240")
                                  || nuc_names.count("Pu241") || nuc_names.count("Am241")) );
  
  
  const bool show_pu_corr = (can_bignan || can_239only);
  m_pu_corr_div->setHidden( !show_pu_corr );
  m_pu_corr_enabled = show_pu_corr;

  if( !show_pu_corr )
    return;

  const int nentries = m_pu_corr_method->count();
  const int nentries_needed = 1 + (can_239only ? 1 : 0) + (can_bignan ? 2 : 0);
  if( nentries != nentries_needed )
  {
    string current_txt;
    if( m_pu_corr_method->count() )
      current_txt = m_pu_corr_method->currentText().toUTF8();
      
    m_pu_corr_method->clear();
      
    const string &none = RelActCalc::to_description( RelActCalc::PuCorrMethod::NotApplicable );
    m_pu_corr_method->addItem( WString::fromUTF8(none) );
    const string &bignanBwr = RelActCalc::to_description( RelActCalc::PuCorrMethod::Bignan95_BWR );
    const string &bignanPwr = RelActCalc::to_description( RelActCalc::PuCorrMethod::Bignan95_PWR );
    const string &byPu239Only = RelActCalc::to_description( RelActCalc::PuCorrMethod::ByPu239Only );

    int next_index = 0;
    if( can_239only )
    {
      if( current_txt == byPu239Only )
        next_index = m_pu_corr_method->count();
      m_pu_corr_method->addItem( WString::fromUTF8(byPu239Only) );
    }//if( can_239only )
      
    if( can_bignan )
    {
      if( current_txt == bignanPwr )
        next_index = m_pu_corr_method->count();
      m_pu_corr_method->addItem( WString::fromUTF8(bignanPwr) );
        
      if( current_txt == bignanBwr )
        next_index = m_pu_corr_method->count();
      m_pu_corr_method->addItem( WString::fromUTF8(bignanBwr) );
    }//if( can_bignan )
      
    m_pu_corr_method->setCurrentIndex( next_index );
  }//if( nentries != nentries_needed )
}


void RelActAutoGuiRelEffOptions::setEqnTxt( const Wt::WString &txt )
{
  m_eqn_txt->setText( txt );
}//setEqnTxt


void RelActAutoGuiRelEffOptions::update_shield_widget( 
          const RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo &shield,
                                      RelEffShieldWidget *w ) 
{
  if( !w )
    return;
      
  const std::shared_ptr<const Material> widget_mat = w->material();
  assert( (!!shield.material) == (!!widget_mat) );
  assert( !widget_mat || !shield.material || (widget_mat->name == shield.material->name) );
      
  if( (!!shield.material) != (!!widget_mat) )
    w->setMaterialSelected( !!shield.material );
      
  if( shield.material && (!widget_mat || (widget_mat->name != shield.material->name)) )
    w->setMaterial( shield.material->name );
      
  if( shield.atomic_number )
  {
    assert( shield.atomic_number_was_fit == w->fitAtomicNumber() );
    assert( shield.atomic_number_was_fit || ((*shield.atomic_number) == w->atomicNumber()));
    if( (*shield.atomic_number) != w->atomicNumber() )
      w->setAtomicNumber( *shield.atomic_number );
        
    if( shield.atomic_number_was_fit != w->fitAtomicNumber() )
      w->setFitAtomicNumber( shield.atomic_number_was_fit );
  }//if( shield.atomic_number )
      
  
  if( shield.material )
  {
    assert( shield.areal_density_was_fit == w->fitThickness() );
    const double thick = shield.areal_density / shield.material->density;
    
    if( !shield.areal_density_was_fit && (thick != w->thickness()) )
    {
      cerr << "Found fixed shielding thickness has changed for '" << shield.material->name << "'; was "
      << PhysicalUnits::printToBestLengthUnits(w->thickness()) << " but returned answer is "
      << PhysicalUnits::printToBestLengthUnits(thick) << endl;
      cerr << endl;
    }
    assert( shield.areal_density_was_fit || (thick == w->thickness()));
    
    w->setThickness( thick );
    if( shield.areal_density_was_fit != w->fitThickness() )
      w->setFitThickness( shield.areal_density_was_fit );
  }else
  {
    const double ad_g_cm2 = shield.areal_density / PhysicalUnits::g_per_cm2;
    
    assert( shield.areal_density_was_fit == w->fitArealDensity() );
    assert( shield.areal_density_was_fit || (ad_g_cm2 == w->arealDensity()));
    
    if( ad_g_cm2 != w->arealDensity() )
      w->setArealDensity( ad_g_cm2 );
    
    if( shield.areal_density_was_fit != w->fitArealDensity() )
      w->setFitArealDensity( shield.areal_density_was_fit );
  }//if( shield.material ) / else
}

void RelActAutoGuiRelEffOptions::update_self_atten_shield_widget(
                    const optional<RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo> &self_atten )
{
  if( !m_phys_model_self_atten )
    initPhysModelShields();
  
  if( self_atten )
    update_shield_widget( *self_atten, m_phys_model_self_atten );
  else
    m_phys_model_self_atten->resetState();
}


void RelActAutoGuiRelEffOptions::update_external_atten_shield_widget(
                     const vector<RelActCalcAuto::RelActAutoSolution::PhysicalModelFitInfo::ShieldInfo> &ext_shields )
{
  if( !m_phys_model_self_atten )
    initPhysModelShields();

  const size_t num_ext_atten = std::max( size_t(1), ext_shields.size() );
  while( m_phys_ext_attens->children().size() > num_ext_atten )
  {
    m_phys_ext_attens->removeWidget( m_phys_ext_attens->children().back() ); // unique_ptr goes out of scope, deleting widget
  }

  while( m_phys_ext_attens->children().size() < num_ext_atten )
  {
    RelEffShieldWidget *sw = m_phys_ext_attens->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
    sw->setArealDensityBiasVisible( true );
    sw->changed().connect( this, &RelActAutoGuiRelEffOptions::emitOptionsChanged );
  }

  if( ext_shields.empty() )
  {
    assert( m_phys_ext_attens->children().size() == 1 );
    RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[0] );
    assert( sw );
    if( sw )
      sw->resetState();
  }else
  {
    const vector<WWidget *> kids = m_phys_ext_attens->children();
    assert( kids.size() == num_ext_atten );
    for( size_t i = 0; i < kids.size(); ++i )
    {
      RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( kids[i] );
      assert( sw );
      if( sw && (i < ext_shields.size()) )
        update_shield_widget( ext_shields[i], sw );
      else if( sw )
        sw->resetState();
    }//for( size_t i = 0; i < num_ext_atten; ++i )
  }//if( ext_shields.empty() ) / else
}//update_external_atten_shield_widget(...)


void RelActAutoGuiRelEffOptions::update_self_atten_shield_widget( const RelEffShieldWidget *shield )
{
  if( !m_phys_model_self_atten )
    initPhysModelShields();
  
  assert( m_phys_model_self_atten );
  if( !m_phys_model_self_atten )
    return;
  
  if( shield )
  {
    std::unique_ptr<RelEffShieldState> state = shield->state();
    if( state )
      m_phys_model_self_atten->setState( *state );
  }else
  {
    m_phys_model_self_atten->resetState();
  }
}//void update_self_atten_shield_widget(...)


void RelActAutoGuiRelEffOptions::update_external_atten_shield_widget( const std::vector<const RelEffShieldWidget *> &ext_shields )
{
  if( !m_phys_model_self_atten )
    initPhysModelShields();
  
  const size_t num_ext_atten = std::max( size_t(1), ext_shields.size() );
  while( m_phys_ext_attens->children().size() > num_ext_atten )
  {
    m_phys_ext_attens->removeWidget( m_phys_ext_attens->children().back() ); // unique_ptr goes out of scope, deleting widget
  }

  while( m_phys_ext_attens->children().size() < num_ext_atten )
  {
    RelEffShieldWidget *sw = m_phys_ext_attens->addNew<RelEffShieldWidget>( RelEffShieldWidget::ShieldType::ExternalAtten );
    sw->setArealDensityBiasVisible( true );
    sw->changed().connect( this, &RelActAutoGuiRelEffOptions::emitOptionsChanged );
  }
  
  if( ext_shields.empty() )
  {
    assert( m_phys_ext_attens->children().size() == 1 );
    RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[0] );
    assert( sw );
    if( sw )
      sw->resetState();
  }else
  {
    assert( m_phys_ext_attens->children().size() == num_ext_atten );
    const vector<WWidget *> childs = m_phys_ext_attens->children();
    
    for( size_t i = 0; i < childs.size(); ++i )
    {
      RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[i] );
      assert( sw );

      if( sw && (i < ext_shields.size()) && ext_shields[i] )
      {
        unique_ptr<RelEffShieldState> state = ext_shields[i]->state();
        if( state )
          sw->setState( *state );
      }else if( sw )
      {
        sw->resetState();
      }
    }//for( size_t i = 0; i < num_ext_atten; ++i )
  }//if( ext_shields.empty() ) / else
}//void update_external_atten_shield_widget(...)


const RelEffShieldWidget *RelActAutoGuiRelEffOptions::selfAttenWidget() const
{
  return m_phys_model_self_atten;
}


vector<const RelEffShieldWidget *> RelActAutoGuiRelEffOptions::externalAttenWidgets() const
{
  vector<const RelEffShieldWidget *> answer;
  const vector<WWidget *> childs = m_phys_ext_attens->children();
  
  for( size_t i = 0; i < childs.size(); ++i )
  {
    RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( m_phys_ext_attens->children()[i] );
    assert( sw );
    if( sw )
      answer.push_back( sw );
  }
  
  return answer;
}//externalAttenWidgets()


RelActCalc::RelEffEqnForm RelActAutoGuiRelEffOptions::rel_eff_eqn_form() const
{
  return RelActCalc::RelEffEqnForm( std::max( 0, m_rel_eff_eqn_form->currentIndex() ) );
}

size_t RelActAutoGuiRelEffOptions::rel_eff_eqn_order() const
{
  const RelActCalc::RelEffEqnForm form = rel_eff_eqn_form();
  if( form == RelActCalc::RelEffEqnForm::FramPhysicalModel )
    return 0;

  return std::max( 0, m_rel_eff_eqn_order->currentIndex() );
}

std::shared_ptr<const RelActCalc::PhysicalModelShieldInput> RelActAutoGuiRelEffOptions::phys_model_self_atten() const
{
  const RelActCalc::RelEffEqnForm form = rel_eff_eqn_form();
  if( form != RelActCalc::RelEffEqnForm::FramPhysicalModel )
    return nullptr;

  if( !m_phys_model_self_atten || !m_phys_model_self_atten->nonEmpty() )
    return nullptr;

  return m_phys_model_self_atten->fitInput();
}

vector<shared_ptr<const RelActCalc::PhysicalModelShieldInput>> RelActAutoGuiRelEffOptions::phys_model_external_atten() const
{
  vector<shared_ptr<const RelActCalc::PhysicalModelShieldInput>> answer;
  const RelActCalc::RelEffEqnForm form = rel_eff_eqn_form();
  if( form != RelActCalc::RelEffEqnForm::FramPhysicalModel )
    return answer;

  for( WWidget *w : m_phys_ext_attens->children() )
    {
      RelEffShieldWidget *sw = dynamic_cast<RelEffShieldWidget *>( w );
      if( sw && sw->nonEmpty() )
      {
        auto input = sw->fitInput();
        if( input )
          answer.push_back( input );
      }
    }//for( WWidget *w : m_phys_ext_attens->children() )

  return answer;
}

RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput RelActAutoGuiRelEffOptions::phys_model_corr() const
{
  RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput corr;

  const RelActCalc::RelEffEqnForm form = rel_eff_eqn_form();
  if( form != RelActCalc::RelEffEqnForm::FramPhysicalModel )
  {
    corr.corr_fcn = RelActCalc::PhysModelCorrFcn::None;
    return corr;
  }

  // Combo index maps directly to the enum (0=None, 1=Hoerl, 2=Chebyshev).
  corr.corr_fcn = static_cast<RelActCalc::PhysModelCorrFcn>( m_phys_model_corr_fcn->currentIndex() );

  // The self-/external-attenuation AD biasing lives on each RelEffShieldWidget's own "Bias AD" checkbox
  //  (flows into each shield's `PhysicalModelShieldInput::ad_bias`), not here.

  return corr;
}

void RelActAutoGuiRelEffOptions::setPhysModelCorr( const RelActCalcAuto::RelEffCurveInput::PhysModelCorrInput &corr )
{
  // Combo index maps directly to the enum (0=None, 1=Hoerl, 2=Chebyshev); the combo is the source of truth.
  m_phys_model_corr_fcn->setCurrentIndex( static_cast<int>( corr.corr_fcn ) );
  // Keep the simple checkbox consistent, and show it (or the drop-down, for Chebyshev) as appropriate.
  m_phys_model_use_hoerl->setChecked( corr.corr_fcn == RelActCalc::PhysModelCorrFcn::Hoerl );
  updateCorrFcnWidgetVisibility();
  // The per-shield AD biasing is restored on each RelEffShieldWidget from its shield's `ad_bias`.
}


RelActCalcAuto::RelEffCurveInput::CascadeSummingInput RelActAutoGuiRelEffOptions::cascade_summing() const
{
  if( rel_eff_eqn_form() != RelActCalc::RelEffEqnForm::FramPhysicalModel )
    return RelActCalcAuto::RelEffCurveInput::CascadeSummingInput{};

  return m_cascade_summing;
}


void RelActAutoGuiRelEffOptions::setCascadeSumming( const RelActCalcAuto::RelEffCurveInput::CascadeSummingInput &cascade_summing )
{
  m_cascade_summing = cascade_summing;
}


void RelActAutoGuiRelEffOptions::handlePhysModelCorrFcnChanged()
{
  // Keep the (currently hidden) checkbox consistent, in case we later revert to the simple display.
  //  Visibility is intentionally left unchanged here so the drop-down stays put while the user edits it.
  m_phys_model_use_hoerl->setChecked( m_phys_model_corr_fcn->currentIndex()
                                      == static_cast<int>(RelActCalc::PhysModelCorrFcn::Hoerl) );
  emitOptionsChanged();
}


void RelActAutoGuiRelEffOptions::handleUseHoerlCheckboxChanged()
{
  // The drop-down is the source of truth: checked => Hoerl, unchecked => None.
  m_phys_model_corr_fcn->setCurrentIndex( static_cast<int>( m_phys_model_use_hoerl->isChecked()
                                            ? RelActCalc::PhysModelCorrFcn::Hoerl
                                            : RelActCalc::PhysModelCorrFcn::None ) );
  emitOptionsChanged();
}


void RelActAutoGuiRelEffOptions::updateCorrFcnWidgetVisibility()
{
  // Default UI is the simple "Hoerl Corr." checkbox; only expose the full None/Hoerl/Chebyshev drop-down
  //  when a Chebyshev correction is actually selected (e.g. loaded from an XML config), so Cheby stays
  //  visible/editable/round-trippable without confusing normal users.
  const bool is_cheby = (m_phys_model_corr_fcn->currentIndex()
                         == static_cast<int>(RelActCalc::PhysModelCorrFcn::Chebyshev));
  m_phys_model_use_hoerl->setHidden( is_cheby );
  m_phys_model_corr_fcn_div->setHidden( !is_cheby );
}

RelActCalc::PuCorrMethod RelActAutoGuiRelEffOptions::pu242_correlation_method() const
{
  if( !m_pu_corr_enabled )
    return RelActCalc::PuCorrMethod::NotApplicable;

  
  const string currtxt = m_pu_corr_method->currentText().toUTF8();
  for( int i = 0; i <= static_cast<int>(RelActCalc::PuCorrMethod::NotApplicable); ++i )
  {
    const auto method = RelActCalc::PuCorrMethod(i);
    const string &desc = RelActCalc::to_description( method );
    if( desc == currtxt )
      return method;
  }//for( loop over RelActCalc::PuCorrMethod )
  
  assert( 0 );
  return RelActCalc::PuCorrMethod::NotApplicable;
} 
