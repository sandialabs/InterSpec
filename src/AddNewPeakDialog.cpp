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

#include <deque>
#include <string>
#include <limits>

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WString.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WSvgImage.h>
#include <Wt/WTableCell.h>
#include <Wt/WPushButton.h>

#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/AddNewPeakDialog.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"


using namespace std;
using namespace Wt;


const float AddNewPeakDialog::m_minfwhm = 0.05f;
const float AddNewPeakDialog::m_maxfwhm = 450.0f;  //reasonable range of peak widths


AddNewPeakDialog::AddNewPeakDialog( const float initialEnergy, const std::string &ref_line_hint )
: AuxWindow( WString::tr("anpd-dialog-add-peak-title"),
            (AuxWindowProperties::IsModal
             | AuxWindowProperties::TabletNotFullScreen
             | AuxWindowProperties::DisableCollapse) ),
m_renderFlags(),
m_viewer( InterSpec::instance() ),
m_peakModel( m_viewer->peakModel() ),
m_isPhone( m_viewer->isPhone() ),
m_meas( m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground) ),
m_candidatePeak( nullptr ),
m_energySB( nullptr ),
m_fwhmSB( nullptr ),
m_areaSB( nullptr ),
m_roiLowerSB( nullptr ),
m_roiUpperSB( nullptr ),
m_continuumType( nullptr ),
m_fitBtn( nullptr ),
m_fitEnergy( nullptr ),
m_fitFWHM( nullptr ),
m_fitAmplitude( nullptr ),
m_initial_src_hint( ref_line_hint ),
m_chart( nullptr )
{
  m_viewer->useMessageResourceBundle( "AddNewPeakDialog" );
  
  if( !m_peakModel || !m_meas || m_meas->num_gamma_channels() < 7 )
  {
    // Not an expected path, but a reachable one (the spectrum right-click menu does not pre-check).
    //  We must not simply return: the AuxWindow base ctor has already show()n us, and our property
    //  set has no SetCloseable, so there is no title-bar X - and returning would skip the close
    //  button and `rejectWhenEscapePressed()` at the end of this function, leaving a modal cover the
    //  user cannot dismiss.  So show a plain, dismissable "cant do this" dialog and return.
    //  Everything below is left null, which is safe: the close button is the only thing wired up,
    //  and render() does no work unless UpdatePreview has been requested.
    setWindowTitle( WString::tr("anpd-err-no-foreground-1") );

    WText *msg = contents()->addNew<WText>( WString::tr("anpd-err-no-foreground") );
    msg->setInline( false );

    WPushButton *closeButton = addCloseButtonToFooter( WString::tr("Close") );
    closeButton->clicked().connect( this, &AuxWindow::hide );

    rejectWhenEscapePressed();

    show();
    resizeToFitOnScreen();
    centerWindowHeavyHanded();

    return;
  }//if( we dont have a valid foreground )
  
  const size_t nbin = m_meas->num_gamma_channels();
  
  // Now create a dialog where user can specify the mean, sigma, roi range, and roi polynomial order...
  const float initialFWHM = estimateFWHM(initialEnergy);
  const double initialArea = std::max(10.0,0.2*m_meas->gamma_integral(initialEnergy-initialFWHM, initialEnergy+initialFWHM));
  
  m_candidatePeak = make_shared<PeakDef>(initialEnergy,initialFWHM/2.35482,initialArea);
  
  const bool isHPGe = PeakFitUtils::is_likely_high_res( m_viewer );

  size_t roi_lower_channel, roi_upper_channel;
  estimatePeakFitRange( *m_candidatePeak, m_meas, isHPGe, roi_lower_channel, roi_upper_channel );
  //I think we are garunteed the bins to be in range, but we'll enforce this JIC
  roi_upper_channel = std::min( roi_upper_channel, m_meas->num_gamma_channels()-1 );

  double initialRoiLower = m_meas->gamma_channel_lower( roi_lower_channel );
  double initialRoiUpper = m_meas->gamma_channel_upper( roi_upper_channel );
  PeakContinuum::OffsetType initialContinuum = PeakContinuum::OffsetType::Linear;

  // Unless the spectrum uses the legacy rules, the default ROI and continuum come from the same policy
  //  as every other peak fit; the peak gets a ROI of its own, so existing ROIs bound it.
  const shared_ptr<const SpecMeas> foreground = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const PeakFitDetPrefs> fitPrefs = foreground ? foreground->peakFitDetPrefs() : nullptr;
  if( !fitPrefs && foreground && foreground->detector() )
    fitPrefs = foreground->detector()->peakFitDetPrefs();

  if( !PeakFitDetPrefs::legacy_roi_rules( fitPrefs ) )
  {
    const shared_ptr<const DetectorPeakResponse> drf = foreground ? foreground->detector() : nullptr;
    PeakRoiPolicy policy( m_meas, fitPrefs, drf, initialEnergy, initialFWHM );

    vector<shared_ptr<const PeakDef>> existing;
    double lower_limit = -std::numeric_limits<double>::infinity();
    double upper_limit = std::numeric_limits<double>::infinity();
    const shared_ptr<const deque<PeakModel::PeakShrdPtr>> peaks = m_peakModel->peaks();
    if( peaks )
    {
      for( const PeakModel::PeakShrdPtr &p : *peaks )
      {
        if( !p )
          continue;
        existing.push_back( p );

        // A ROI the peak lands inside does not bound it - it will overlap that ROI, as it always has.
        const double lx = p->lowerX(), ux = p->upperX();
        if( (ux <= initialEnergy) && (ux > lower_limit) )
          lower_limit = ux;
        if( (lx >= initialEnergy) && (lx < upper_limit) )
          upper_limit = lx;
      }//for( loop over existing peaks )
    }//if( peaks )

    policy.set_obstacles( existing );
    const PeakRoiPolicy::RoiChoice choice
                = policy.choose_new_roi( {policy.line_at(initialEnergy)}, lower_limit, upper_limit );
    if( choice.valid )
    {
      initialRoiLower = choice.lower;
      initialRoiUpper = choice.upper;
      initialContinuum = choice.continuum;
    }
  }//if( !legacy rules )

  m_candidatePeak->continuum()->setRange( initialRoiLower, initialRoiUpper );
  
  const float minEnergy = m_meas->gamma_channel_lower(0);
  const float maxEnergy = m_meas->gamma_channel_upper(nbin-1);
  
  
  WTable *table = contents()->addNew<WTable>();
  table->addStyleClass( "AddPeakTbl" );
  table->setHeaderCount( 1, Wt::Orientation::Vertical );
  
  if( !wApp->styleSheet().isDefined("AddPeakTblCell") )
    wApp->styleSheet().addRule( ".AddPeakTbl > tbody > tr > td", "padding-left: 10px; vertical-align: middle; padding-top: 3px", "AddPeakTblCell" );
  
  if( m_isPhone && !wApp->styleSheet().isDefined("AddPeakTblMbl") )
    wApp->styleSheet().addRule( ".AddPeakTbl", "width: 100%; margin: 10px;", "AddPeakTblMbl" );
  
  
  table->elementAt(0,0)->addNew<WLabel>( WString::tr("anpd-peak-mean") );

  const WLength inputWidth( 75, WLength::Unit::Pixel );

  m_energySB = table->elementAt(0,1)->addNew<NativeFloatSpinBox>();
  m_energySB->setWidth( inputWidth );
  m_energySB->setRange( minEnergy, maxEnergy );
  m_energySB->setSpinnerHidden( true );
  m_energySB->setValue( initialEnergy );


  table->elementAt(1,0)->addNew<WLabel>( WString::tr("anpd-peak-fwhm") );

  m_fwhmSB = table->elementAt(1,1)->addNew<NativeFloatSpinBox>();
  m_fwhmSB->setWidth( inputWidth );
  m_fwhmSB->setRange( m_meas->gamma_channel_lower(0), m_meas->gamma_channel_upper(nbin-1) );
  m_fwhmSB->setRange( m_minfwhm, m_maxfwhm );
  m_fwhmSB->setSpinnerHidden( true );
  m_fwhmSB->setValue( initialFWHM );


  table->elementAt(2,0)->addNew<WLabel>( WString::tr("anpd-peak-amp") );
  m_areaSB = table->elementAt(2,1)->addNew<NativeFloatSpinBox>();
  m_areaSB->setWidth( inputWidth );
  m_areaSB->setRange( 0, m_meas->gamma_channels_sum(0, nbin-1) );
  m_areaSB->setSpinnerHidden( true );
  m_areaSB->setValue( initialArea );

  table->elementAt(3,0)->addNew<WLabel>( WString::tr("anpd-roi-lower") );
  m_roiLowerSB = table->elementAt(3,1)->addNew<NativeFloatSpinBox>();
  m_roiLowerSB->setWidth( inputWidth );
  m_roiLowerSB->setRange( minEnergy, maxEnergy );
  m_roiLowerSB->setSpinnerHidden( true );
  m_roiLowerSB->setValue( initialRoiLower );

  table->elementAt(4,0)->addNew<WLabel>( WString::tr("anpd-roi-upper") );
  m_roiUpperSB = table->elementAt(4,1)->addNew<NativeFloatSpinBox>();
  m_roiUpperSB->setWidth( inputWidth );
  m_roiUpperSB->setRange( minEnergy, maxEnergy );
  m_roiUpperSB->setSpinnerHidden( true );
  m_roiUpperSB->setValue( initialRoiUpper );


  table->elementAt(5,0)->addNew<WLabel>( WString::tr("Continuum") );
  m_continuumType = table->elementAt(5,1)->addNew<WComboBox>();
  //layout->addWidget( m_continuumType, 5, 1 );
  m_continuumType->addItem( WString::tr("pct-none") );
  m_continuumType->addItem( WString::tr("pct-constant") );
  m_continuumType->addItem( WString::tr("pct-linear") );
  m_continuumType->addItem( WString::tr("pct-quadratic") );
  m_continuumType->addItem( WString::tr("pct-cubic") );
  m_continuumType->addItem( WString::tr("pct-flat-step") );
  m_continuumType->addItem( WString::tr("pct-linear-step") );
  m_continuumType->addItem( WString::tr("pct-bilinear-step") );
  m_continuumType->addItem( WString::tr("pct-flat-step-cdf") );
  m_continuumType->addItem( WString::tr("pct-linear-step-cdf") );
  m_continuumType->addItem( WString::tr("pct-bilinear-step-cdf") );
  m_continuumType->addItem( WString::tr("pct-global") );
  m_continuumType->setCurrentIndex( 2 );

  // Select the item for the default continuum; its key is the one `roiTypeChanged()` maps back.
  {
    const std::string initial_key = PeakContinuum::offset_type_label_tr( initialContinuum );
    for( int i = 0; i < m_continuumType->count(); ++i )
    {
      if( m_continuumType->itemText(i).key() == initial_key )
        m_continuumType->setCurrentIndex( i );
    }
  }
  
  WTableCell *fitCell = table->elementAt(6,0);
  fitCell->setColumnSpan( 2 );
  fitCell->setVerticalAlignment( Wt::AlignmentFlag::Bottom );
  //layout->addWidget( fitDiv, 0, 6, 1, 2 );
  m_fitBtn = fitCell->addNew<WPushButton>( WString::tr("Fit") );
  m_fitEnergy = fitCell->addNew<WCheckBox>( WString::tr("Energy") );
  m_fitFWHM = fitCell->addNew<WCheckBox>( WString::tr("FWHM") );
  m_fitAmplitude = fitCell->addNew<WCheckBox>( WString::tr("Amp.") );
  m_associateWithNuclide = fitCell->addNew<WCheckBox>( WString::tr("anpd-associate-with").arg("N/A") );
  m_fitEnergy->setMargin(3,Wt::Side::Left);
  m_fitFWHM->setMargin(3,Wt::Side::Left);
  m_fitAmplitude->setMargin(3,Wt::Side::Left);
  m_associateWithNuclide->setMargin(3,Wt::Side::Left);
  
  WFont fitCbFont;
  fitCbFont.setWeight( WFont::Weight::Normal );
  fitCbFont.setSize( WFont::Size::Smaller );
  
  m_fitEnergy->decorationStyle().setFont( fitCbFont );
  m_fitFWHM->decorationStyle().setFont( fitCbFont );
  m_fitAmplitude->decorationStyle().setFont( fitCbFont );
  m_associateWithNuclide->decorationStyle().setFont( fitCbFont );
  m_associateWithNuclide->setHiddenKeepsGeometry( true );
  
  m_fitEnergy->setChecked( false );
  m_fitFWHM->setChecked( true );
  m_fitAmplitude->setChecked( true );
  
  const bool narrowLayout = (m_isPhone && (m_viewer->renderedWidth() < m_viewer->renderedHeight()));

  if( narrowLayout )
  {
    // Narrow vertical phone layout
    WTableCell *cell = table->elementAt(7,0);
    m_chart = cell->addNew<WText>( "", Wt::TextFormat::UnsafeXHTML );
    m_chart->setInline( false );
    cell->setRowSpan( 7 );
    cell->setColumnSpan( table->columnCount() );
    cell->setVerticalAlignment( Wt::AlignmentFlag::Middle );
    cell->setContentAlignment( Wt::AlignmentFlag::Center );
  }else
  {
    // Normal wide Layout
    WTableCell *cell = table->elementAt(0,2);
    m_chart = cell->addNew<WText>( "", Wt::TextFormat::UnsafeXHTML );
    m_chart->setInline( false );
    cell->setRowSpan( 7 );

    if( m_isPhone )
    {
      cell->setVerticalAlignment( Wt::AlignmentFlag::Middle );
      cell->setContentAlignment( Wt::AlignmentFlag::Center );
    }
  }//if( vertical phone ) / else


  {
    auto msgOwner = std::make_unique<WText>( WString::tr("anpd-tt-more-adv") );
    WText *msg = msgOwner.get();
    msg->decorationStyle().setFont( fitCbFont );
    if( m_isPhone )
    {
      WTableCell *cell = table->elementAt(table->rowCount(),0);
      cell->addWidget( std::move(msgOwner) );
      cell->setColumnSpan( table->columnCount() );
    }else
    {
      footer()->addWidget( std::move(msgOwner) );
      msg->setFloatSide( Wt::Side::Left );
    }
  }
  
  
  m_energySB->valueChanged().connect( this, &AddNewPeakDialog::meanChanged );
  m_fwhmSB->valueChanged().connect( this, &AddNewPeakDialog::fwhmChanged );
  m_areaSB->valueChanged().connect( this, &AddNewPeakDialog::ampChanged );
  m_roiLowerSB->valueChanged().connect( this, &AddNewPeakDialog::roiRangeChanged );
  m_roiUpperSB->valueChanged().connect( this, &AddNewPeakDialog::roiRangeChanged );
  m_continuumType->activated().connect( this, &AddNewPeakDialog::roiTypeChanged );
  m_fitBtn->clicked().connect( this, &AddNewPeakDialog::doFit );
  m_associateWithNuclide->checked().connect( this, &AddNewPeakDialog::associateWithSrcChanged );
  m_associateWithNuclide->unChecked().connect( this, &AddNewPeakDialog::associateWithSrcChanged );
  
  WPushButton *closeButton = addCloseButtonToFooter(WString::tr("Cancel"));
  closeButton->clicked().connect( this, &AuxWindow::hide );
  WPushButton *doAdd = footer()->addNew<WPushButton>( WString::tr("Add") );
  WidgetUtils::applyButtonRole( doAdd, WidgetUtils::ButtonRole::Affirm );
  
  doAdd->clicked().connect( this, [this](){
    UndoRedoManager::PeakModelChange peak_undo_creator;
    m_viewer->addPeak( *m_candidatePeak, false, SpecUtils::SpectrumType::Foreground );
    this->hide();
  } );
  
  
  roiTypeChanged();
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
  
  rejectWhenEscapePressed();
  
  show();
  resizeToFitOnScreen();
  centerWindowHeavyHanded();
}//AddNewPeakDialog constructor


void AddNewPeakDialog::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  if( m_renderFlags.test(RenderActions::UpdatePreview) )
  {
    updateCandidatePeakPreview();
    updateAssociateWithCb();
  }
  
  AuxWindow::render( flags );
  
  m_renderFlags = WFlags<RenderActions>();
}//void render( Wt::WFlags<Wt::RenderFlag> flags )


float AddNewPeakDialog::estimateFWHM( const float energy )
{
  float fwhm = PeakSearchGuiUtils::estimate_FWHM_of_foreground( energy );
  
  return std::min( m_maxfwhm, std::max(m_minfwhm,fwhm) );
}//float estimateFWHM( const float energy )


void AddNewPeakDialog::updateCandidatePeakPreview()
{
  /** Setting the width makes the AuxWindow 517 px wide
   
   */
  const int ww = m_viewer->renderedWidth();
  const int wh = m_viewer->renderedHeight();
  const bool narrowLayout = (m_isPhone && (m_viewer->renderedWidth() < m_viewer->renderedHeight()));
  
  if( (!narrowLayout && (ww < 350)) || (narrowLayout && ww < 310) )
  {
    m_chart->setText( WString::tr("anpd-screen-to-small") );
    return;
  }
  
  auto meas = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  if( !meas )
  {
    m_chart->setText( WString::tr("anpd-err-no-foreground-1") );
    return;
  }
  
  auto peaks = std::make_shared< std::deque<std::shared_ptr<const PeakDef> > >();
  peaks->push_back( m_candidatePeak );
  
  const bool compact = false;
  const int width_px = m_isPhone ? (narrowLayout ? (ww - 20) : (ww - 250)) : std::min(550,ww-250);
  const int height_px = narrowLayout ? std::min(350,wh-225) : std::min(350,wh-50);
  const double roiWidth = m_candidatePeak->upperX() - m_candidatePeak->lowerX();
  const double lower_energy = m_candidatePeak->lowerX() - roiWidth;
  const double upper_energy = m_candidatePeak->upperX() + roiWidth;
  std::shared_ptr<const ColorTheme> theme = m_viewer->getColorTheme();
  const std::vector<std::shared_ptr<const ReferenceLineInfo>> reflines;
  
  std::shared_ptr<Wt::WSvgImage> preview
  = PeakSearchGuiUtils::renderChartToSvg( meas, peaks, reflines, lower_energy,
                                         upper_energy, width_px, height_px, theme, compact );
  
  if( preview )
  {
    stringstream strm;
    preview->write( strm );
    m_chart->setText( strm.str() );
  }else
  {
    m_chart->setText( WString::tr("anpd-err-preview") );
  }
}//void updateCandidatePeakPreview()


void AddNewPeakDialog::updateAssociateWithCb()
{
  if( !m_candidatePeak )
  {
    m_associateWithNuclide->hide();
    return;
  }
  
  
  
  const pair<unique_ptr<ReferenceLineInfo>,int> nearby_ref_line
      = PeakSearchGuiUtils::reference_line_near_peak( m_viewer, *m_candidatePeak, false, m_initial_src_hint );
  
  const ReferenceLineInfo::RefLine *line = nullptr;
  if( nearby_ref_line.first && (nearby_ref_line.second < static_cast<int>(nearby_ref_line.first->m_ref_lines.size())) )
    line = &(nearby_ref_line.first->m_ref_lines[nearby_ref_line.second]);
  
  if( line && (line->m_parent_nuclide || line->m_element || line->m_reaction) )
  {
    string src;
    if( line->m_parent_nuclide )
      src = line->m_parent_nuclide->symbol;
    else if( line->m_element )
      src = line->m_element->symbol;
    else if( line->m_reaction )
      src = line->m_reaction->name();
    
    char buffer[64] = { '\0' };
    if( (line->m_sum_energies[0] > 0.0f) && (line->m_sum_energies[1] > 0.0f) )
    {
      // Associating with a sum line makes the peak a sum peak, so say so
      snprintf( buffer, sizeof(buffer), " sum %.1f+%.1f keV", line->m_sum_energies[0], line->m_sum_energies[1] );
      src += buffer;
    }else
    {
      snprintf( buffer, sizeof(buffer), " %.1f keV", line->m_energy );
      src += buffer + line->particlestr();
    }
    
    m_associateWithNuclide->setText( WString::tr("anpd-associate-with").arg(src) );
  }else
  {
    m_associateWithNuclide->setText( WString::tr("anpd-associate-with").arg("N/A") );
    m_associateWithNuclide->hide();
    m_candidatePeak->clearSources();
  }
}//void AddNewPeakDialog::updateAssociateWithCb()


void AddNewPeakDialog::roiTypeChanged()
{
  auto meas = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  if( !meas )
  {
    m_chart->setText( WString::tr("anpd-err-no-foreground-1") );
    return;
  }
  
  const double roi_lower = m_candidatePeak->lowerX();
  const double roi_upper = m_candidatePeak->upperX();
  const double ref_energy = 0.5*(roi_upper + roi_lower);
  
  const WString txt = m_continuumType->currentText();
  PeakContinuum::OffsetType offset = PeakContinuum::OffsetType::Linear;
  if( txt.key() == "pct-none" )
    offset = PeakContinuum::OffsetType::NoOffset;
  else if( txt.key() == "pct-constant" )
    offset = PeakContinuum::OffsetType::Constant;
  else if( txt.key() == "pct-linear" )
    offset = PeakContinuum::OffsetType::Linear;
  else if( txt.key() == "pct-quadratic" )
    offset = PeakContinuum::OffsetType::Quadratic;
  else if( txt.key() == "pct-cubic" )
    offset = PeakContinuum::OffsetType::Cubic;
  else if( txt.key() == "pct-flat-step" )
    offset = PeakContinuum::OffsetType::FlatStep;
  else if( txt.key() == "pct-linear-step" )
    offset = PeakContinuum::OffsetType::LinearStep;
  else if( txt.key() == "pct-bilinear-step" )
    offset = PeakContinuum::OffsetType::BiLinearStep;
  else if( txt.key() == "pct-flat-step-cdf" )
    offset = PeakContinuum::OffsetType::FlatStepCDF;
  else if( txt.key() == "pct-linear-step-cdf" )
    offset = PeakContinuum::OffsetType::LinearStepCDF;
  else if( txt.key() == "pct-bilinear-step-cdf" )
    offset = PeakContinuum::OffsetType::BiLinearStepCDF;
  else if( txt.key() == "pct-global" )
    offset = PeakContinuum::OffsetType::External;
  else
  {
    cerr << "Totally whack yo - unrecognized continuum type: {val: '" << txt.toUTF8() << "', key: '" << txt.key() << "'}" << endl;
    m_continuumType->setCurrentIndex( 2 );
  }
  
  
  switch( offset )
  {
    case PeakContinuum::OffsetType::NoOffset: //None
      m_candidatePeak->continuum()->setType( offset );
      break;
      
    case PeakContinuum::OffsetType::Constant:
    case PeakContinuum::OffsetType::Linear:
    case PeakContinuum::OffsetType::Quadratic:
    case PeakContinuum::OffsetType::Cubic:
    case PeakContinuum::OffsetType::FlatStep:
    case PeakContinuum::OffsetType::LinearStep:
    case PeakContinuum::OffsetType::BiLinearStep:
    case PeakContinuum::OffsetType::FlatStepCDF:
    case PeakContinuum::OffsetType::LinearStepCDF:
    case PeakContinuum::OffsetType::BiLinearStepCDF:
      m_candidatePeak->continuum()->calc_linear_continuum_eqn( meas, ref_energy, roi_lower, roi_upper, 5, 5 );
      m_candidatePeak->continuum()->setType( offset );
      break;

    case PeakContinuum::OffsetType::External:
    {
      auto gcontinuum = m_candidatePeak->continuum()->externalContinuum();
      if( !gcontinuum )
        gcontinuum = estimateContinuum( meas );
      m_candidatePeak->continuum()->setType( PeakContinuum::OffsetType::External );
      m_candidatePeak->continuum()->setExternalContinuum( gcontinuum );
      break;
    }
  }//switch( m_continuumType->currentIndex() )
  
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
}//void roiTypeChanged()


void AddNewPeakDialog::meanChanged()
{
  const double oldmean = m_candidatePeak->mean();
  
  if( WValidator::State::Valid != m_energySB->validate() )
    m_energySB->setValue( oldmean );
  
  const double newmean = m_energySB->value();
  const double change = newmean - oldmean;
  
  const double newLowerX = m_candidatePeak->lowerX() + change;
  const double newUpperX = m_candidatePeak->upperX() + change;
  m_roiLowerSB->setValue( newLowerX );
  m_roiUpperSB->setValue( newUpperX );
  
  m_candidatePeak->setMean( newmean );
  m_candidatePeak->continuum()->setRange( newLowerX, newUpperX );
  roiTypeChanged();
}//void meanChanged()


void AddNewPeakDialog::fwhmChanged()
{
  const double oldFWHM = m_candidatePeak->fwhm();
  
  if( WValidator::State::Valid != m_fwhmSB->validate() )
    m_candidatePeak->setSigma( oldFWHM/2.35482 );
  
  const double newFWHM = m_fwhmSB->value();
  m_candidatePeak->setSigma( newFWHM/2.35482 );
  
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
}//void fwhmChanged()


void AddNewPeakDialog::ampChanged()
{
  const double oldAmp = m_candidatePeak->amplitude();
  
  if( WValidator::State::Valid != m_areaSB->validate() )
    m_areaSB->setValue( oldAmp );
  
  const double newAmp = m_areaSB->value();
  m_candidatePeak->setAmplitude( newAmp );
  
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
}//void ampChanged()


void AddNewPeakDialog::roiRangeChanged()
{
  if( WValidator::State::Valid != m_roiLowerSB->validate() )
    m_roiLowerSB->setValue( m_candidatePeak->lowerX() );
  
  if( WValidator::State::Valid != m_roiUpperSB->validate() )
    m_roiUpperSB->setValue( m_candidatePeak->upperX() );
  
  double roiLower = m_roiLowerSB->value();
  double roiUpper = m_roiUpperSB->value();
  if( roiLower >= roiUpper )
  {
    m_roiLowerSB->setValue( roiUpper );
    m_roiUpperSB->setValue( roiLower );
    std::swap( roiLower, roiUpper );
  }
  
  if( m_candidatePeak->mean() < roiLower )
  {
    m_energySB->setValue( roiLower );
    m_candidatePeak->setMean( roiLower );
  }
  
  if( m_candidatePeak->mean() > roiUpper )
  {
    m_energySB->setValue( roiUpper );
    m_candidatePeak->setMean( roiUpper );
  }
  
  m_candidatePeak->continuum()->setRange( roiLower, roiUpper );
  
  roiTypeChanged();
}//void roiRangeChanged()


void AddNewPeakDialog::associateWithSrcChanged()
{
  setRefLineSrcToPeak();
  
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
}//void associateWithSrcChanged()


void AddNewPeakDialog::setRefLineSrcToPeak()
{
  if( !m_candidatePeak )
    return;
  
  const bool asscociate = (m_associateWithNuclide->isVisible() && m_associateWithNuclide->isChecked());
  
  const pair<unique_ptr<ReferenceLineInfo>,int> nearby_ref_line
    = PeakSearchGuiUtils::reference_line_near_peak( m_viewer, *m_candidatePeak, false, m_initial_src_hint );
  
  const ReferenceLineInfo::RefLine *line = nullptr;
  PeakDef::SourceGammaType src_type = PeakDef::SourceGammaType::NormalGamma;
  if( nearby_ref_line.first && (nearby_ref_line.second < static_cast<int>(nearby_ref_line.first->m_ref_lines.size())) )
  {
    line = &(nearby_ref_line.first->m_ref_lines[nearby_ref_line.second]);
    
    switch( line->m_source_type )
    {
      case ReferenceLineInfo::RefLine::RefGammaType::Normal:
        src_type = PeakDef::SourceGammaType::NormalGamma;
        break;
        
      case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
        src_type = PeakDef::SourceGammaType::AnnihilationGamma;
        break;
        
      case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
        src_type = PeakDef::SourceGammaType::SingleEscapeGamma;
        break;
        
      case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
        src_type = PeakDef::SourceGammaType::DoubleEscapeGamma;
        break;
        
      case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
      case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
        // A sum of two photons marks the peak as their sum; a sum of three can not be.
        src_type = PeakDef::SourceGammaType::SumPeak;
        if( !(line->m_sum_energies[0] > 0.0f) || !(line->m_sum_energies[1] > 0.0f) )
          line = nullptr;
        break;
    }//switch( line->m_source_type )
  }//if( nearby_ref_line.first && (nearby_ref_line.second < static_cast<int>(nearby_ref_line.first->m_ref_lines.size())) )
  
  
  if( asscociate && line && (src_type == PeakDef::SourceGammaType::SumPeak) )
  {
    m_candidatePeak->setSumPeak( line->m_sum_energies[0], line->m_sum_energies[1], line->m_parent_nuclide );
    m_candidatePeak->useForShieldingSourceFit( true );

    Wt::WColor color;
    ReferencePhotopeakDisplay * const refTool = m_viewer->referenceLinesWidget();
    if( line->m_parent_nuclide && refTool )
      color = refTool->suggestColorForSource( line->m_parent_nuclide->symbol );
    if( color.isDefault() )
      color = line->m_color;
    m_candidatePeak->setLineColor( color );
  }else if( asscociate && (line && (line->m_parent_nuclide || line->m_element || line->m_reaction)) )
  {
    if( line->m_parent_nuclide )
    {
      int particle_index = 0;
      double nearest_gamma = 999999.9;
      for( size_t i = 0; line->m_transition && (i < line->m_transition->products.size()); ++i )
      {
        if( (line->m_transition->products[i].type == SandiaDecay::ProductType::GammaParticle)
           || (line->m_transition->products[i].type == SandiaDecay::ProductType::XrayParticle) )
        {
          double dist = fabs(line->m_energy - line->m_transition->products[i].energy);
          if( dist < nearest_gamma )
          {
            nearest_gamma = dist;
            particle_index = static_cast<int>( i );
          }//if( dist < nearest_gamma )
        }
      }//for( loop over products )
      
      m_candidatePeak->setNuclearTransition( line->m_parent_nuclide, line->m_transition, particle_index, src_type );
    }else if( line->m_element )
    {
      m_candidatePeak->setXray( line->m_element, line->m_energy );
    }else if( line->m_reaction )
    {
      m_candidatePeak->setReaction( line->m_reaction, line->m_energy, src_type );
    }
    
    string src;
    if( line->m_parent_nuclide )
      src = line->m_parent_nuclide->symbol;
    else if( line->m_element )
      src = line->m_element->symbol;
    else if( line->m_reaction )
      src = line->m_reaction->name();
    
    Wt::WColor color;
    ReferencePhotopeakDisplay * const refTool = m_viewer->referenceLinesWidget();
    if( !src.empty() && refTool )
      color = refTool->suggestColorForSource(src);
    if( color.isDefault() )
      color = line->m_color;
    m_candidatePeak->setLineColor( color );
  }else
  {
    m_candidatePeak->clearSources();
    m_candidatePeak->setLineColor( WColor{} );
  }//if( m_associateWithNuclide->isVisible() && m_associateWithNuclide->isChecked() )
}//void setRefLineSrcToPeak()


void AddNewPeakDialog::doFit()
{
  auto meas = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  if( !meas )
    return;
  
  m_candidatePeak->setFitFor( PeakDef::CoefficientType::Mean, m_fitEnergy->isChecked() );
  m_candidatePeak->setFitFor( PeakDef::CoefficientType::Sigma, m_fitFWHM->isChecked() );
  m_candidatePeak->setFitFor( PeakDef::CoefficientType::GaussAmplitude, m_fitAmplitude->isChecked() );
  
  // Determine the detector resolution the same way the other GUI peak-fit entry points do
  //  (see `findPeaksInUserRange`), so a file carrying no detector metadata doesnt fall back
  //  to generic low-resolution defaults.
  const shared_ptr<const SpecMeas> foreground
                     = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const PeakFitDetPrefs> fitPrefs = foreground ? foreground->peakFitDetPrefs() : nullptr;
  if( !fitPrefs && foreground && foreground->detector() )
    fitPrefs = foreground->detector()->peakFitDetPrefs();
  
  const PeakFitUtils::CoarseResolutionType det_type
                     = PeakFitUtils::effective_det_type( fitPrefs, meas, foreground );
  
  const vector<shared_ptr<const PeakDef>> input_peaks( 1, make_shared<PeakDef>(*m_candidatePeak) );
  vector<shared_ptr<const PeakDef>> results;
  const double stat_threshold = 0.0, hypothesis_threshold = 0.0;
  const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
  
  PeakFitLM::fit_peaks_LM( results, input_peaks, meas, stat_threshold, hypothesis_threshold,
                          fit_options, det_type );
  
  if( results.empty() )
  {
    passMessage( WString::tr("anpd-err-fit-failed"), WarningWidget::WarningMsgLow );
  }else
  {
    *m_candidatePeak = *results[0];
    m_energySB->setValue( m_candidatePeak->mean() );
    m_fwhmSB->setValue( m_candidatePeak->fwhm() );
    m_areaSB->setValue( m_candidatePeak->amplitude() );
    
    setRefLineSrcToPeak();
  }//if( results.empty() ) / else
  
  m_renderFlags |= RenderActions::UpdatePreview;
  scheduleRender();
};//void doFit()
