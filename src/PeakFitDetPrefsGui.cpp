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
#include <cassert>
#include <iostream>

#include <Wt/WText.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/SkewParamsGrid.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/PeakFitDetPrefsGui.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace Wt;


namespace
{
  /** The detector-type combo's item for each type - one place, so the combo, the label and the
   summary cannot drift apart. */
  int det_type_to_index( const PeakFitUtils::CoarseResolutionType type )
  {
    switch( type )
    {
      case PeakFitUtils::CoarseResolutionType::Low:         return 0;
      case PeakFitUtils::CoarseResolutionType::LaBr:        return 1;
      case PeakFitUtils::CoarseResolutionType::CZT:         return 2;
      case PeakFitUtils::CoarseResolutionType::MedRes:      return 3;
      case PeakFitUtils::CoarseResolutionType::LowOrMedRes: return 4;
      case PeakFitUtils::CoarseResolutionType::High:        return 5;
      case PeakFitUtils::CoarseResolutionType::Unknown:     return 6;
    }//switch( type )
    return 6;
  }//det_type_to_index(...)


  PeakFitUtils::CoarseResolutionType index_to_det_type( const int index )
  {
    switch( index )
    {
      case 0:  return PeakFitUtils::CoarseResolutionType::Low;
      case 1:  return PeakFitUtils::CoarseResolutionType::LaBr;
      case 2:  return PeakFitUtils::CoarseResolutionType::CZT;
      case 3:  return PeakFitUtils::CoarseResolutionType::MedRes;
      case 4:  return PeakFitUtils::CoarseResolutionType::LowOrMedRes;
      case 5:  return PeakFitUtils::CoarseResolutionType::High;
      default: return PeakFitUtils::CoarseResolutionType::Unknown;
    }//switch( index )
  }//index_to_det_type(...)


  /** Message ids of the detector-type combo items, in combo order. */
  const char * const sm_det_type_label_ids[7] = { "pfdpg-det-nai", "pfdpg-det-labr", "pfdpg-det-czt",
    "pfdpg-det-medres", "pfdpg-det-lowormedres", "pfdpg-det-hpge", "pfdpg-det-unknown" };
}//namespace


PeakFitDetPrefsGui::PeakFitDetPrefsGui( InterSpec *viewer, const bool compactMode )
  : WContainerWidget(),
    m_viewer( viewer ),
    m_compactMode( compactMode ),
    m_programmaticUpdate( false ),
    m_notifyingOwnChange( false ),
    m_collapsedDiv( nullptr ),
    m_expandedDiv( nullptr ),
    m_detTypeCombo( nullptr ),
    m_fwhmMethodCombo( nullptr ),
    m_skewTypeCombo( nullptr ),
    m_skewParamsGrid( nullptr ),
    m_roiIndepCb( nullptr ),
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
    m_legacyRoiCb( nullptr ),
#endif
    m_fitSkewLink( nullptr ),
    m_sourceLabel( nullptr ),
    m_pendingFwhmMethod( PeakFitDetPrefs::FwhmMethod::Normal )
{
  assert( m_viewer );

  addStyleClass( "PeakFitDetPrefsGui");

  wApp->useStyleSheet( "InterSpec_resources/PeakFitDetPrefsGui.css");

  

  init();
}//PeakFitDetPrefsGui constructor


PeakFitDetPrefsGui::~PeakFitDetPrefsGui()
{
}


void PeakFitDetPrefsGui::init()
{
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance());
  if( app )
  {
    app->useMessageResourceBundle( "PeakEdit");
    app->useMessageResourceBundle( "PeakFitDetPrefsGui");
  }
  
  if( m_compactMode )
  {
    // Collapsed strip: expand icon at top, vertical text, expand icon at bottom
    m_collapsedDiv = addNew<WContainerWidget>();
    m_collapsedDiv->addStyleClass( "PeakFitDetPrefsCollapsed");
    m_collapsedDiv->clicked().connect( this, &PeakFitDetPrefsGui::toggleExpanded);

    WImage *topIcon = m_collapsedDiv->addNew<WImage>( WLink( "InterSpec_resources/images/expand_left.svg" ));
    topIcon->addStyleClass( "PfdpgExpandIcon PfdpgExpandIconTop");

    WText *collapseLabel = m_collapsedDiv->addNew<WText>( WString::tr( "pfdpg-collapsed-label" ));
    collapseLabel->addStyleClass( "PeakFitDetPrefsCollapsedLabel");

    WImage *bottomIcon = m_collapsedDiv->addNew<WImage>( WLink( "InterSpec_resources/images/expand_left.svg" ));
    bottomIcon->addStyleClass( "PfdpgExpandIcon PfdpgExpandIconBottom");
  }//if( m_compactMode )

  // Expanded controls container
  m_expandedDiv = addNew<WContainerWidget>();
  m_expandedDiv->addStyleClass( "PeakFitDetPrefsExpanded");

  if( m_compactMode )
  {
    m_expandedDiv->hide();

    // Clickable header to collapse - stays outside scrollable body
    WText *header = m_expandedDiv->addNew<WText>( WString::tr( "pfdpg-collapsed-label" ));
    header->addStyleClass( "PeakFitDetPrefsExpandedHeader");
    header->clicked().connect( this, &PeakFitDetPrefsGui::toggleExpanded);
  }else
  {
    if( app )
      app->useMessageResourceBundle( "PeakEdit");
  }//if( m_compactMode )

  // Scrollable body div - holds all controls so header stays fixed
  WContainerWidget *contentDiv = m_expandedDiv->addNew<WContainerWidget>();
  contentDiv->addStyleClass( "PeakFitDetPrefsExpandedBody");

  // Detector type combo
  WLabel *detLabel = contentDiv->addNew<WLabel>( WString::tr( "pfdpg-det-type-label" ));
  detLabel->addStyleClass( "PfdpgLabel");

  m_detTypeCombo = contentDiv->addNew<WComboBox>();
  m_detTypeCombo->addStyleClass( "PfdpgCombo");
  for( const char *label_id : sm_det_type_label_ids )  //see det_type_to_index()
    m_detTypeCombo->addItem( WString::tr( label_id ) );
  m_detTypeCombo->setCurrentIndex( det_type_to_index( PeakFitUtils::CoarseResolutionType::Unknown ) );
  m_detTypeCombo->activated().connect( this, [this](){
    if( !m_programmaticUpdate )
      userChangedValue();
  } );


  // FWHM method combo
  WLabel *fwhmLabel = contentDiv->addNew<WLabel>( WString::tr( "pfdpg-fwhm-method-label" ));
  fwhmLabel->addStyleClass( "PfdpgLabel");

  m_fwhmMethodCombo = contentDiv->addNew<WComboBox>();
  m_fwhmMethodCombo->addStyleClass( "PfdpgCombo");
  m_fwhmMethodCombo->addItem( WString::tr( "pfdpg-fwhm-normal" ));      // 0 => Normal
  m_fwhmMethodCombo->addItem( WString::tr( "pfdpg-fwhm-det" ));         // 1 => DetFwhm
  m_fwhmMethodCombo->addItem( WString::tr( "pfdpg-fwhm-det-refine" ));  // 2 => DetPlusRefine
  m_fwhmMethodCombo->setCurrentIndex( 0);
  m_fwhmMethodCombo->activated().connect( this, [this](){
    if( m_programmaticUpdate )
      return;

    const int idx = m_fwhmMethodCombo->currentIndex();
    if( idx == 0 )
    {
      // Normal - just apply
      userChangedValue();
      return;
    }

    // DetFwhm or DetPlusRefine - check if DRF has FWHM info
    shared_ptr<const SpecMeas> meas = m_viewer
      ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
      : nullptr;
    shared_ptr<const DetectorPeakResponse> drf = meas ? meas->detector() : nullptr;

    if( drf && drf->hasResolutionInfo() )
    {
      userChangedValue();
      return;
    }

    // DRF lacks FWHM info - show dialog offering to fit FWHM or cancel
    SimpleDialog *dialog = SimpleDialog::make(
      WString::tr( "pfdpg-no-fwhm-title" ),
      WString::tr( "pfdpg-no-fwhm-content" ));

    WPushButton *fitBtn = dialog->addButton( WString::tr( "pfdpg-no-fwhm-fit" ), WidgetUtils::ButtonRole::Affirm );
    WPushButton *cancelBtn = dialog->addButton( WString::tr( "pfdpg-no-fwhm-cancel" ), WidgetUtils::ButtonRole::Dismiss );

    const PeakFitDetPrefs::FwhmMethod pending = (idx == 1)
      ? PeakFitDetPrefs::FwhmMethod::DetFwhm
      : PeakFitDetPrefs::FwhmMethod::DetPlusRefine;

    cancelBtn->clicked().connect( this, [this](){
      m_programmaticUpdate = true;
      m_fwhmMethodCombo->setCurrentIndex( 0);
      m_programmaticUpdate = false;
    } );

    fitBtn->clicked().connect( this, [this, pending](){
      m_pendingFwhmMethod = pending;
      m_programmaticUpdate = true;
      m_fwhmMethodCombo->setCurrentIndex( 0);
      m_programmaticUpdate = false;
      m_viewer->fwhmFromForegroundWindow( true);
    } );
  } );

  // When the DRF changes, check if we have a pending FWHM method to apply
  m_viewer->detectorModified().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> ){
    if( m_pendingFwhmMethod == PeakFitDetPrefs::FwhmMethod::Normal )
      return;

    shared_ptr<const SpecMeas> meas = m_viewer
      ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
      : nullptr;
    shared_ptr<const DetectorPeakResponse> drf = meas ? meas->detector() : nullptr;

    if( drf && drf->hasResolutionInfo() )
    {
      // FWHM is now available - apply the pending method
      m_programmaticUpdate = true;
      const int pendIdx = (m_pendingFwhmMethod == PeakFitDetPrefs::FwhmMethod::DetFwhm) ? 1 : 2;
      m_fwhmMethodCombo->setCurrentIndex( pendIdx);
      m_programmaticUpdate = false;
      m_pendingFwhmMethod = PeakFitDetPrefs::FwhmMethod::Normal;
      userChangedValue();
    }
    else
    {
      // Still no FWHM - clear pending
      m_pendingFwhmMethod = PeakFitDetPrefs::FwhmMethod::Normal;
    }
  } );


  // Skew type combo
  WLabel *skewLabel = contentDiv->addNew<WLabel>( WString::tr( "pfdpg-skew-type-label" ));
  skewLabel->addStyleClass( "PfdpgLabel");

  m_skewTypeCombo = contentDiv->addNew<WComboBox>();
  m_skewTypeCombo->addStyleClass( "PfdpgCombo");
  for( int i = 0; i < static_cast<int>( PeakDef::NumSkewType); ++i )
  {
    const PeakDef::SkewType st = static_cast<PeakDef::SkewType>( i);
    m_skewTypeCombo->addItem( WString::fromUTF8( PeakDef::to_label( st ) ));
  }
  m_skewTypeCombo->setCurrentIndex( 0);
  m_skewTypeCombo->activated().connect( this, [this](){
    if( !m_programmaticUpdate )
    {
      updateSkewParamRows();
      userChangedValue();
    }
  } );


  // ROI-independent skew checkbox
  WContainerWidget *cbRow = contentDiv->addNew<WContainerWidget>();
  cbRow->addStyleClass( "PfdpgCheckRow");
  m_roiIndepCb = cbRow->addNew<WCheckBox>( WString::tr( "pfdpg-roi-indep-skew" ));
  m_roiIndepCb->setChecked( false);
  m_roiIndepCb->changed().connect( this, [this](){
    if( !m_programmaticUpdate )
    {
      const bool hide = m_roiIndepCb->isChecked();
      m_skewParamsGrid->setHidden( hide || !PeakDef::num_skew_parameters( m_skewParamsGrid->skewType() ));
      if( m_fitSkewLink )
        m_fitSkewLink->setHidden( hide);
      userChangedValue();
    }
  } );

  // Skew parameter values (blank for a parameter the preferences give no value for)
  m_skewParamsGrid = contentDiv->addNew<SkewParamsGrid>( false, true );
  m_skewParamsGrid->addStyleClass( "PfdpgSkewParams");
  m_skewParamsGrid->userChanged().connect( this, [this](){
    if( !m_programmaticUpdate )
      userChangedValue();
  } );

  // "fit skew pars" link - visible when skew is selected and ROI-independent is unchecked
  m_fitSkewLink = contentDiv->addNew<WText>( WString::tr( "pfdpg-fit-skew-link" ));
  m_fitSkewLink->addStyleClass( "PfdpgFitSkewLink");
  m_fitSkewLink->setHidden( true);
  m_fitSkewLink->clicked().connect( this, &PeakFitDetPrefsGui::showFitSkewDialog);

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  // Use the pre-PeakRoiPolicy ROI extent / join / continuum rules for clicked and searched peaks
  //  (its own row, as the skew row above is hidden when there is no skew)
  //  - not shown in Make DRF, as a DRF never carries this setting.
  WContainerWidget *legacyRow = contentDiv->addNew<WContainerWidget>();
  legacyRow->addStyleClass( "PfdpgCheckRow" );
  legacyRow->setHidden( !m_compactMode );
  m_legacyRoiCb = legacyRow->addNew<WCheckBox>( WString::tr( "pfdpg-legacy-roi-rules" ));
  m_legacyRoiCb->setToolTip( WString::tr( "pfdpg-tt-legacy-roi-rules" ) );
  m_legacyRoiCb->setChecked( false );
  m_legacyRoiCb->changed().connect( this, &PeakFitDetPrefsGui::userChangedLegacyRoiRules );
#endif

  // Source label
  m_sourceLabel = contentDiv->addNew<WText>();
  m_sourceLabel->addStyleClass( "PfdpgSourceLabel");

  // Set initial state from spectrum (if any)
  updateFromSpecMeas();
}//void init()


void PeakFitDetPrefsGui::toggleExpanded()
{
  if( !m_compactMode || !m_collapsedDiv || !m_expandedDiv )
    return;

  const bool expanding = m_collapsedDiv->isVisible();
  m_collapsedDiv->setHidden( expanding);
  m_expandedDiv->setHidden( !expanding);
  
  if( expanding )
  {
    InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance());
    app->useMessageResourceBundle( "PeakEdit"); //WMessageResourceBundle will check if its already been loaded, and if so, skip it
  }
}//void toggleExpanded()


namespace
{
  /** Returns reasonable default skew parameter values for a given skew type and detector type.
   *  For scintillators (NaI/LaBr), values are chosen to produce near-Gaussian peaks.
   *  For HPGe, values reflect typical low-energy tailing that is stronger at lower energies.
   *  For CZT, values are intermediate.
   *  For Unknown, the starting values from PeakDef::skew_parameter_range are used.
   *
   *  The lower/upper arrays correspond to the low-energy/high-energy ends of the spectrum
   *  for energy-dependent parameters. For non-energy-dependent parameters, only lower[i] is used.
   */
  void default_skew_values( const PeakDef::SkewType skewType,
                             const PeakFitUtils::CoarseResolutionType detType,
                             std::optional<double> lower[6],
                             std::optional<double> upper[6] )
  {
    for( int i = 0; i < 6; ++i )
    {
      lower[i] = std::nullopt;
      upper[i] = std::nullopt;
    }

    const size_t nparams = PeakDef::num_skew_parameters( skewType);
    if( nparams == 0 )
      return;

    // For Unknown detector, use the starting values from skew_parameter_range
    if( detType == PeakFitUtils::CoarseResolutionType::Unknown )
    {
      for( size_t p = 0; p < nparams; ++p )
      {
        const PeakDef::CoefficientType coefType
          = static_cast<PeakDef::CoefficientType>(
            static_cast<int>( PeakDef::CoefficientType::SkewPar0 ) + static_cast<int>( p ));
        double lo = 0, hi = 0, start = 0, step = 0;
        PeakDef::skew_parameter_range( skewType, coefType, lo, hi, start, step);
        lower[p] = start;
        if( PeakDef::is_energy_dependent( skewType, coefType ) )
          upper[p] = start;
      }
      return;
    }//if( Unknown )

    // Naming: L=Low(NaI), B=LaBr, C=CZT, H=HPGe
    // For energy-dep params, {low_E_val, high_E_val}; for non-energy-dep, just {val}
    // Key: larger tau/k/alpha = less skew; R/eta near 0 = more Gaussian

    switch( skewType )
    {
      case PeakDef::NoSkew:
      case PeakDef::NumSkewType:
        return;

      case PeakDef::Bortel: // tau: range [0,15], larger=less tail
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 8.0; upper[0] = 8.0; break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 7.0; upper[0] = 7.0; break;
          case PeakFitUtils::CoarseResolutionType::CZT:  lower[0] = 3.0; upper[0] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::High: lower[0] = 0.8; upper[0] = 3.0; break;
          default: break;
        }
        return;

      case PeakDef::GaussExp: // k: range [0.15,3.25], larger=less tail
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 3.0;  upper[0] = 3.0;  break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 3.0;  upper[0] = 3.0;  break;
          case PeakFitUtils::CoarseResolutionType::CZT:  lower[0] = 2.0;  upper[0] = 2.5;  break;
          case PeakFitUtils::CoarseResolutionType::High: lower[0] = 0.5;  upper[0] = 2.0;  break;
          default: break;
        }
        return;

      case PeakDef::CrystalBall: // alpha (energy-dep): [0.5,4], larger=less tail; n (not): [1.05,100]
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 3.5; upper[0] = 3.5; lower[1] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 3.5; upper[0] = 3.5; lower[1] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::CZT:  lower[0] = 2.5; upper[0] = 3.0; lower[1] = 3.0; break;
          case PeakFitUtils::CoarseResolutionType::High: lower[0] = 1.2; upper[0] = 2.5; lower[1] = 3.0; break;
          default: break;
        }
        return;

      case PeakDef::ExpGaussExp: // k_low, k_high: both energy-dep, [0.15,3.25]
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 3.0; upper[0] = 3.0; lower[1] = 3.0; upper[1] = 3.0; break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 3.0; upper[0] = 3.0; lower[1] = 3.0; upper[1] = 3.0; break;
          case PeakFitUtils::CoarseResolutionType::CZT:
            lower[0] = 2.0; upper[0] = 2.5; lower[1] = 3.0; upper[1] = 3.0; break;
          case PeakFitUtils::CoarseResolutionType::High:
            lower[0] = 0.5; upper[0] = 2.0; lower[1] = 3.0; upper[1] = 3.0; break;
          default: break;
        }
        return;

      case PeakDef::DoubleSidedCrystalBall: // a_lo(ed), n_lo, a_hi(ed), n_hi
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 3.5; upper[0] = 3.5; lower[1] = 5.0;
            lower[2] = 3.5; upper[2] = 3.5; lower[3] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 3.5; upper[0] = 3.5; lower[1] = 5.0;
            lower[2] = 3.5; upper[2] = 3.5; lower[3] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::CZT:
            lower[0] = 2.5; upper[0] = 3.0; lower[1] = 3.0;
            lower[2] = 3.5; upper[2] = 3.5; lower[3] = 5.0; break;
          case PeakFitUtils::CoarseResolutionType::High:
            lower[0] = 1.2; upper[0] = 2.5; lower[1] = 3.0;
            lower[2] = 3.5; upper[2] = 3.5; lower[3] = 5.0; break;
          default: break;
        }
        return;

      case PeakDef::VoigtPlusBortel: // gamma(ed), R(ed), tau(ed) - all energy-dep
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 0.01; upper[0] = 0.01;
            lower[1] = 0.01; upper[1] = 0.01;
            lower[2] = 5.0;  upper[2] = 5.0;  break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 0.01; upper[0] = 0.01;
            lower[1] = 0.01; upper[1] = 0.01;
            lower[2] = 5.0;  upper[2] = 5.0;  break;
          case PeakFitUtils::CoarseResolutionType::CZT:
            lower[0] = 0.1;  upper[0] = 0.05;
            lower[1] = 0.1;  upper[1] = 0.05;
            lower[2] = 2.0;  upper[2] = 3.0;  break;
          case PeakFitUtils::CoarseResolutionType::High:
            lower[0] = 0.2;  upper[0] = 0.05;
            lower[1] = 0.3;  upper[1] = 0.1;
            lower[2] = 0.8;  upper[2] = 2.5;  break;
          default: break;
        }
        return;

      case PeakDef::GaussPlusBortel: // R(ed), tau(ed)
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 0.01; upper[0] = 0.01;
            lower[1] = 5.0;  upper[1] = 5.0;  break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 0.01; upper[0] = 0.01;
            lower[1] = 5.0;  upper[1] = 5.0;  break;
          case PeakFitUtils::CoarseResolutionType::CZT:
            lower[0] = 0.15; upper[0] = 0.05;
            lower[1] = 2.0;  upper[1] = 3.0;  break;
          case PeakFitUtils::CoarseResolutionType::High:
            lower[0] = 0.3;  upper[0] = 0.1;
            lower[1] = 0.8;  upper[1] = 2.5;  break;
          default: break;
        }
        return;

      case PeakDef::DoubleBortel: // tau1(ed), tau2_delta(ed), eta(not)
        switch( detType )
        {
          case PeakFitUtils::CoarseResolutionType::Low:
          case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
            lower[0] = 5.0; upper[0] = 5.0;
            lower[1] = 1.0; upper[1] = 1.0;
            lower[2] = 0.1; break;
          case PeakFitUtils::CoarseResolutionType::LaBr:
          case PeakFitUtils::CoarseResolutionType::MedRes:
            lower[0] = 5.0; upper[0] = 5.0;
            lower[1] = 1.0; upper[1] = 1.0;
            lower[2] = 0.1; break;
          case PeakFitUtils::CoarseResolutionType::CZT:
            lower[0] = 2.0; upper[0] = 3.0;
            lower[1] = 1.0; upper[1] = 0.5;
            lower[2] = 0.3; break;
          case PeakFitUtils::CoarseResolutionType::High:
            lower[0] = 0.5; upper[0] = 2.0;
            lower[1] = 2.0; upper[1] = 1.0;
            lower[2] = 0.5; break;
          default: break;
        }
        return;

      case PeakDef::GadrasGeneric:
      case PeakDef::GadrasCZT:
        // low_skew, high_skew (fittable amplitudes); low/high power, low/high extent (fixed
        // detector characteristics).  None are energy dependent, so only lower[] is used.  The
        // powers/extents default to 0 and are meant to be overridden by detector-specific values.
        lower[0] = 5.0; // low_skew
        lower[1] = 5.0; // high_skew
        lower[2] = 0.0; // low_skew_power
        lower[3] = 0.0; // high_skew_power
        lower[4] = 0.0; // low_skew_extent
        lower[5] = 0.0; // high_skew_extent
        return;
    }//switch( skewType )
  }//void default_skew_values(...)
}//anonymous namespace


void PeakFitDetPrefsGui::updateSkewParamRows()
{
  const int skewIdx = m_skewTypeCombo->currentIndex();
  const PeakDef::SkewType skewType = ((skewIdx >= 0) && (skewIdx < static_cast<int>( PeakDef::NumSkewType )))
                                     ? static_cast<PeakDef::SkewType>( skewIdx ) : PeakDef::NoSkew;
  const size_t nparams = PeakDef::num_skew_parameters( skewType );
  const bool hasSkew = (nparams > 0);

  m_skewParamsGrid->setSkewType( skewType );

  // Hide checkbox, skew params, and fit link when NoSkew is selected
  if( m_roiIndepCb && m_roiIndepCb->parent() )
    m_roiIndepCb->parent()->setHidden( !hasSkew);
  m_skewParamsGrid->setHidden( !hasSkew || m_roiIndepCb->isChecked());
  if( m_fitSkewLink )
    m_fitSkewLink->setHidden( !hasSkew || m_roiIndepCb->isChecked());

  // When the user picks a skew type, start from the detector's own values for it, if it has them
  //  (e.g., a GADRAS detector's tail powers and extents); the grid starts the others at their defaults.
  if( m_programmaticUpdate )
    return;

  const shared_ptr<const SpecMeas> fgMeas = m_viewer ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
  const shared_ptr<const DetectorPeakResponse> fgDrf = fgMeas ? fgMeas->detector() : nullptr;
  const shared_ptr<const PeakFitDetPrefs> drfPrefs = fgDrf ? fgDrf->peakFitDetPrefs() : nullptr;
  for( size_t p = 0; p < nparams; ++p )
  {
    const PeakDef::CoefficientType coefType = PeakDef::CoefficientType( PeakDef::SkewPar0 + p );
    if( !PeakDef::is_energy_dependent( skewType, coefType ) )
      m_skewParamsGrid->setValue( p, skew_starting_value( skewType, coefType, nullptr, drfPrefs.get() ), std::nullopt );
  }
}//void updateSkewParamRows()


void PeakFitDetPrefsGui::userChangedValue()
{
  if( m_programmaticUpdate )
    return;

  shared_ptr<SpecMeas> meas = m_viewer
    ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
    : nullptr;
  if( !meas )
    return;

  // Capture old prefs for undo
  shared_ptr<const PeakFitDetPrefs> oldPrefs = meas->peakFitDetPrefs();

  // Build new prefs from GUI
  shared_ptr<PeakFitDetPrefs> newPrefs = make_shared<PeakFitDetPrefs>();

  // Detector type: combo index maps to CoarseResolutionType
  newPrefs->m_det_type = index_to_det_type( m_detTypeCombo->currentIndex() );

  // Skew type
  const int skewIdx = m_skewTypeCombo->currentIndex();
  if( skewIdx >= 0 && skewIdx < static_cast<int>( PeakDef::NumSkewType ) )
    newPrefs->m_peak_skew_type = static_cast<PeakDef::SkewType>( skewIdx);
  else
    newPrefs->m_peak_skew_type = PeakDef::NoSkew;

  // Skew params: blank values are not given
  const size_t nparams = PeakDef::num_skew_parameters( newPrefs->m_peak_skew_type);
  for( size_t p = 0; p < nparams; ++p )
  {
    newPrefs->m_lower_energy_skew[p] = m_skewParamsGrid->lowerValue( p );
    newPrefs->m_upper_energy_skew[p] = m_skewParamsGrid->upperValue( p );
  }

  newPrefs->m_roi_independent_skew = m_roiIndepCb->isChecked();

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  newPrefs->m_legacy_roi_rules = m_legacyRoiCb->isChecked();
#endif

  // When ROI-independent, fixed skew values don't apply — clear them
  if( newPrefs->m_roi_independent_skew )
  {
    for( size_t i = 0; i < 6; ++i )
    {
      newPrefs->m_lower_energy_skew[i] = std::nullopt;
      newPrefs->m_upper_energy_skew[i] = std::nullopt;
    }
  }//if( roi_independent )

  // FWHM method
  const int fwhmIdx = m_fwhmMethodCombo->currentIndex();
  switch( fwhmIdx )
  {
    case 1:  newPrefs->m_fwhm_method = PeakFitDetPrefs::FwhmMethod::DetFwhm;       break;
    case 2:  newPrefs->m_fwhm_method = PeakFitDetPrefs::FwhmMethod::DetPlusRefine;  break;
    default: newPrefs->m_fwhm_method = PeakFitDetPrefs::FwhmMethod::Normal;         break;
  }

  newPrefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;

  // Apply to SpecMeas
  meas->setPeakFitDetPrefs( newPrefs);

  // Update the source label
  m_sourceLabel->setText( WString::tr( "pfdpg-source-label" )
                         + WString::tr( "pfdpg-src-user" ));
  m_sourceLabel->setToolTip( WString() );

  // Let other tools (e.g., Isotopics by nuclides, when it uses these prefs) know
  m_notifyingOwnChange = true;
  m_viewer->peakFitDetPrefsChanged().emit();
  m_notifyingOwnChange = false;

  // Register undo/redo
  UndoRedoManager *undoManager = m_viewer->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    weak_ptr<SpecMeas> weakMeas = meas;

    auto undo = [oldPrefs, weakMeas](){
      shared_ptr<SpecMeas> m = weakMeas.lock();
      if( m )
        m->setPeakFitDetPrefs( oldPrefs);
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->peakFitDetPrefsChanged().emit();
    };

    auto redo = [newPrefs, weakMeas](){
      shared_ptr<SpecMeas> m = weakMeas.lock();
      if( m )
        m->setPeakFitDetPrefs( newPrefs);
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->peakFitDetPrefsChanged().emit();
    };

    undoManager->addUndoRedoStep( undo, redo,
      WString::tr( "pfdpg-undo-det-type" ).toUTF8());
  }//if( undoManager )
}//void userChangedValue()


#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
void PeakFitDetPrefsGui::userChangedLegacyRoiRules()
{
  if( m_programmaticUpdate )
    return;

  // Newly loaded spectra follow the user's last choice
  const auto set_legacy_pref = []( const bool legacy, InterSpec *viewer ){
    try
    {
      UserPreferences::setPreferenceValue( "LegacyRoiRules", legacy, viewer );
    }catch( std::exception &e )
    {
      cerr << "Failed to set LegacyRoiRules preference: " << e.what() << endl;
    }
  };

  const bool legacy = m_legacyRoiCb->isChecked();
  set_legacy_pref( legacy, m_viewer );

  const shared_ptr<SpecMeas> meas = m_viewer
    ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
    : nullptr;
  if( !meas )
    return;

  // Only the flag changes: the prefs keep their source (so they still follow a DRF change), and as
  //  the peak shape is unchanged, no other tool is told (e.g., Isotopics by nuclides doesnt re-run).
  const shared_ptr<const PeakFitDetPrefs> oldPrefs = meas->peakFitDetPrefs();
  const shared_ptr<PeakFitDetPrefs> newPrefs = oldPrefs ? make_shared<PeakFitDetPrefs>( *oldPrefs )
                                                        : make_shared<PeakFitDetPrefs>();
  newPrefs->m_legacy_roi_rules = legacy;
  meas->setPeakFitDetPrefs( newPrefs );

  UndoRedoManager *undoManager = m_viewer->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    const weak_ptr<SpecMeas> weakMeas = meas;
    const auto apply = [weakMeas, set_legacy_pref]( const shared_ptr<const PeakFitDetPrefs> &prefs,
                                                    const bool legacy ){
      InterSpec *viewer = InterSpec::instance();
      set_legacy_pref( legacy, viewer );
      const shared_ptr<SpecMeas> m = weakMeas.lock();
      if( m )
        m->setPeakFitDetPrefs( prefs );
      if( viewer )
        viewer->peakFitDetPrefsChanged().emit();  // updates this widget
    };

    const shared_ptr<const PeakFitDetPrefs> redoPrefs = newPrefs;
    undoManager->addUndoRedoStep( [apply, oldPrefs, legacy](){ apply( oldPrefs, !legacy ); },
                                  [apply, redoPrefs, legacy](){ apply( redoPrefs, legacy ); },
                                  WString::tr( "pfdpg-legacy-roi-rules" ).toUTF8() );
  }//if( undoManager )
}//void userChangedLegacyRoiRules()
#endif


void PeakFitDetPrefsGui::handlePrefsChanged()
{
  // Our own controls already show a change the user just made here
  if( !m_notifyingOwnChange )
    updateFromSpecMeas();
}//void handlePrefsChanged()


void PeakFitDetPrefsGui::updateFromSpecMeas()
{
  m_programmaticUpdate = true;

  shared_ptr<const SpecMeas> meas = m_viewer
    ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
    : nullptr;

  if( !meas )
  {
    setControlsEnabled( false);
    m_detTypeCombo->setCurrentIndex( det_type_to_index( PeakFitUtils::CoarseResolutionType::Unknown ) );
    m_fwhmMethodCombo->setCurrentIndex( 0); // Normal
    m_skewTypeCombo->setCurrentIndex( 0); // NoSkew
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
    m_legacyRoiCb->setChecked( false );
#endif
    updateSkewParamRows();
    m_sourceLabel->setText( "");
    m_sourceLabel->setToolTip( WString() );
    m_programmaticUpdate = false;
    return;
  }

  setControlsEnabled( true);

  shared_ptr<const PeakFitDetPrefs> prefs = meas->peakFitDetPrefs();

  if( !prefs )
  {
    m_detTypeCombo->setCurrentIndex( det_type_to_index( PeakFitUtils::CoarseResolutionType::Unknown ) );
    m_fwhmMethodCombo->setCurrentIndex( 0);
    m_skewTypeCombo->setCurrentIndex( 0);
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
    m_legacyRoiCb->setChecked( false );
#endif
    updateSkewParamRows();
    m_sourceLabel->setText( WString::tr( "pfdpg-source-label" )
                           + WString::tr( "pfdpg-src-default" ));
    m_sourceLabel->setToolTip( WString() );
    m_programmaticUpdate = false;
    return;
  }

  // Set detector type combo
  m_detTypeCombo->setCurrentIndex( det_type_to_index( prefs->m_det_type ) );

  // Set FWHM method combo
  // If DetFwhm/DetPlusRefine but DRF lacks FWHM info, force Normal
  {
    PeakFitDetPrefs::FwhmMethod effective = prefs->m_fwhm_method;
    if( effective != PeakFitDetPrefs::FwhmMethod::Normal )
    {
      shared_ptr<const DetectorPeakResponse> drf = meas->detector();
      if( !drf || !drf->hasResolutionInfo() )
        effective = PeakFitDetPrefs::FwhmMethod::Normal;
    }

    switch( effective )
    {
      case PeakFitDetPrefs::FwhmMethod::Normal:        m_fwhmMethodCombo->setCurrentIndex( 0); break;
      case PeakFitDetPrefs::FwhmMethod::DetFwhm:       m_fwhmMethodCombo->setCurrentIndex( 1); break;
      case PeakFitDetPrefs::FwhmMethod::DetPlusRefine:  m_fwhmMethodCombo->setCurrentIndex( 2); break;
    }
  }

  // Set skew type combo
  const int skewIdx = static_cast<int>( prefs->m_peak_skew_type);
  if( skewIdx >= 0 && skewIdx < static_cast<int>( PeakDef::NumSkewType ) )
    m_skewTypeCombo->setCurrentIndex( skewIdx);
  else
    m_skewTypeCombo->setCurrentIndex( 0);

  // Set ROI-independent skew checkbox
  m_roiIndepCb->setChecked( prefs->m_roi_independent_skew);

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  m_legacyRoiCb->setChecked( prefs->m_legacy_roi_rules );
#endif

  // Rebuild skew param rows and update checkbox/params visibility
  updateSkewParamRows();

  // Fill in skew param values (blank where the prefs have none)
  const size_t nparams = PeakDef::num_skew_parameters( prefs->m_peak_skew_type);
  for( size_t p = 0; p < nparams; ++p )
    m_skewParamsGrid->setValue( p, prefs->m_lower_energy_skew[p], prefs->m_upper_energy_skew[p] );

  // Update source label
  WString srcTxt;
  switch( prefs->m_source )
  {
    case PeakFitDetPrefs::LoadingSource::Default:                 srcTxt = WString::tr( "pfdpg-src-default");   break;
    case PeakFitDetPrefs::LoadingSource::UserInputInGui:          srcTxt = WString::tr( "pfdpg-src-user");      break;
    case PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse: srcTxt = WString::tr( "pfdpg-src-drf");      break;
    case PeakFitDetPrefs::LoadingSource::DefaultForDetectorType:  srcTxt = WString::tr( "pfdpg-src-det-type");  break;
    case PeakFitDetPrefs::LoadingSource::FromSpectralData:        srcTxt = WString::tr( "pfdpg-src-spectral");  break;
  }//switch
  m_sourceLabel->setText( WString::tr( "pfdpg-source-label" ) + srcTxt);
  m_sourceLabel->setToolTip( (prefs->m_source == PeakFitDetPrefs::LoadingSource::FromSpectralData)
                             ? WString::tr( "pfdpg-src-spectral-tt" ) : WString() );

  m_programmaticUpdate = false;
}//void updateFromSpecMeas()


void PeakFitDetPrefsGui::setControlsEnabled( const bool enabled )
{
  m_detTypeCombo->setEnabled( enabled);
  m_fwhmMethodCombo->setEnabled( enabled);
  m_skewTypeCombo->setEnabled( enabled);
  m_roiIndepCb->setEnabled( enabled);
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  m_legacyRoiCb->setEnabled( enabled );
#endif

  m_skewParamsGrid->setEditable( enabled );
}//void setControlsEnabled( bool )


Wt::WString PeakFitDetPrefsGui::summaryText() const
{
  // A foreground with no prefs set yet shows the defaults the combos were set to
  const shared_ptr<const SpecMeas> meas = m_viewer
    ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
    : nullptr;
  if( !meas )
    return WString::tr( "pfdpg-summary-no-fg" );

  const WString skew = (m_skewTypeCombo->currentIndex() <= 0)
                         ? WString::tr( "pfdpg-summary-no-skew" )
                         : m_skewTypeCombo->currentText();

  return WString::tr( "pfdpg-summary" )
           .arg( m_detTypeCombo->currentText() )
           .arg( m_fwhmMethodCombo->currentText() )
           .arg( skew );
}//Wt::WString summaryText() const


Wt::WString PeakFitDetPrefsGui::detectorTypeLabel( const PeakFitUtils::CoarseResolutionType type )
{
  // The "PeakFitDetPrefsGui" bundle is loaded by any instance of this class
  return WString::tr( sm_det_type_label_ids[det_type_to_index(type)] );
}//Wt::WString detectorTypeLabel(...)


Wt::WComboBox *PeakFitDetPrefsGui::detectorTypeCombo()
{
  return m_detTypeCombo;
}//Wt::WComboBox *detectorTypeCombo()


shared_ptr<const PeakFitDetPrefs> PeakFitDetPrefsGui::currentPrefs() const
{
  shared_ptr<const SpecMeas> meas = m_viewer
    ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
    : nullptr;

  return meas ? meas->peakFitDetPrefs() : nullptr;
}//shared_ptr<const PeakFitDetPrefs> currentPrefs() const


void PeakFitDetPrefsGui::showFitSkewDialog()
{
  if( m_viewer )
    m_viewer->showFitSkewParamsWindow();
}//void showFitSkewDialog()
