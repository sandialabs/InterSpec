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
#include <string>
#include <iostream>
#include <stdexcept>

#include <Wt/WText.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WTableRow.h>
#include <Wt/WTableCell.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WContainerWidget.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/GammaCountDialog.h"
#include "InterSpec/NativeFloatSpinBox.h"

#if( USE_QR_CODES )
#include <Wt/Utils.h>

#include "InterSpec/QrCode.h"
#include "InterSpec/WarningWidget.h"
#endif

using namespace std;
using namespace Wt;


GammaCountDialog::GammaCountDialog( InterSpec *specViewer )
: AuxWindow( WString::tr("window-title-energy-range-sum"),
             (AuxWindowProperties::PhoneNotFullScreen
              | AuxWindowProperties::SetCloseable
              | AuxWindowProperties::DisableCollapse) ),
    m_specViewer( specViewer ),
    m_highlightRegionId( 0 ),
    m_lowerEnergy( nullptr ),
    m_upperEnergy( nullptr ),
    m_summary( nullptr ),
    m_results( nullptr ),
    m_sigmaAboveBackground( nullptr ),
    m_sigmaTxt( nullptr )
{
  init();
  
  handleEnergyRangeChange();
  
  m_specViewer->displayedSpectrumChanged().connect( this, &GammaCountDialog::handleEnergyRangeChange );
  m_specViewer->spectrumScaleFactorChanged().connect( this, &GammaCountDialog::handleEnergyRangeChange );
  
  rejectWhenEscapePressed();
  
  show();
  
  InterSpecApp *app = dynamic_cast<InterSpecApp *>(wApp);
  InterSpec *viewer = InterSpec::instance();
  if( app && viewer && viewer->isPhone() )
  {
    
    int w = viewer->renderedWidth();
    int h = viewer->renderedHeight();
    if( w < 100 )
    {
      w = app->environment().screenWidth();
      h = app->environment().screenHeight();
    }
    
    if( (w > 100) && (w > h) )
      titleBar()->hide();
    
    if( w > 100 )
    {
      float safeAreas[4] = { 0.0f };
#if( IOS )
      InterSpecApp::DeviceOrientation orientation = InterSpecApp::DeviceOrientation::Unknown;
      app->getSafeAreaInsets( orientation, safeAreas[0], safeAreas[1], safeAreas[2], safeAreas[3] );
#endif
      repositionWindow( -32768, static_cast<int>(std::max(3.0f,0.5f*safeAreas[0])) );
      setMaximumSize( WLength::Auto, h - std::max(0.5f*(safeAreas[0]+safeAreas[2]),6.0f) );
    }
  }else
  {
    resizeToFitOnScreen();
    centerWindowHeavyHanded();
  }//if( isPhone ) / else
}//GammaCountDialog constructor


GammaCountDialog::~GammaCountDialog()
{
  if( m_specViewer )
  {
    m_specViewer->removeHighlightedEnergyRange( m_highlightRegionId );
    m_highlightRegionId = 0;
  }
}//~GammaCountDialog()


void GammaCountDialog::init()
{
  m_specViewer->useMessageResourceBundle( "GammaCountDialog" );
  
  wApp->useStyleSheet( "InterSpec_resources/GammaCountDialog.css" );
  
  if( !m_specViewer )
    throw runtime_error( "GammaCountDialog: you must pass in valid InterSpec pointer" );

  auto hist = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const double xlow = hist ? std::min( hist->gamma_energy_min() - 10.0, 0.0 ) : 0.0;
  const double xhigh = hist ? 2.0 * hist->gamma_energy_max() : 15000.0;
  
  contents()->addStyleClass( "GammaCountDialog" );

  // Everything goes in a fixed width container, so the text wraps, rather than widening the window
  WContainerWidget * const body = contents()->addNew<WContainerWidget>();
  body->addStyleClass( "GcdBody" );

  // The two energies are side by side, so they read as a range, with their labels above them, so long
  //  (e.g., translated) labels do not push the inputs apart.
  WContainerWidget * const inputs = body->addNew<WContainerWidget>();
  inputs->addStyleClass( "GcdInputs" );

  auto addEnergyInput = [this,inputs,xlow,xhigh]( const char * const label_key ) -> NativeFloatSpinBox * {
    WContainerWidget * const field = inputs->addNew<WContainerWidget>();
    field->addStyleClass( "GcdEnergy" );
    WLabel * const label = field->addNew<WLabel>( WString::tr(label_key) );
    NativeFloatSpinBox * const input = field->addNew<NativeFloatSpinBox>();
    input->setSpinnerHidden();
    input->setRange( xlow, xhigh );
    label->setBuddy( input );
    input->valueChanged().connect( this, &GammaCountDialog::handleEnergyRangeChange );
    return input;
  };//addEnergyInput

  m_lowerEnergy = addEnergyInput( "gcd-lower-energy-label" );
  inputs->addNew<WText>( WString::fromUTF8("\xE2\x80\x93") ); //en-dash
  m_upperEnergy = addEnergyInput( "gcd-upper-energy-label" );
  inputs->addNew<WText>( "keV" );

  if( !m_specViewer->isMobile() )
  {
    WString key_sequence = WString::tr("gcd-shift-alt-drag");  // Linux / Windows
    const string &user_agent = wApp->environment().userAgent();
    if( SpecUtils::icontains( user_agent, "macos")
       || SpecUtils::icontains( user_agent, "macintel")
       || SpecUtils::icontains( user_agent, "macintosh")
       || SpecUtils::icontains( user_agent, "iphone")
       || SpecUtils::icontains( user_agent, "ipad") )
    {
      key_sequence = WString::tr("gcd-shift-option-drag"); //Apple
    }
    
    WText * const hint = body->addNew<WText>( WString::tr("gcd-select-shortcut").arg(key_sequence) );
    hint->setInline( false );
    hint->addStyleClass( "GcdHint SecondaryTxt" );
  }//if( !mobile )

  // Says what the tool does, until there are results to show in its place.
  m_summary = body->addNew<WText>( WString::tr("gcd-summary") );
  m_summary->setInline( false );
  m_summary->addStyleClass( "GcdSection" );

  m_results = body->addNew<WContainerWidget>();
  m_results->addStyleClass( "GcdSection" );

  WTable * const table = m_results->addNew<WTable>();
  table->addStyleClass( "GcdCounts" );
  m_foregroundRow = addCountRow( table, "gcd-foreground-counts-label" );
  m_secondaryRow = addCountRow( table, "gcd-secondary-counts-label" );
  m_backgroundRow = addCountRow( table, "gcd-background-counts-label" );
  m_netRow = addCountRow( table, "gcd-net-counts-label" );
  m_netRow.row->addStyleClass( "GcdNet" );

  m_sigmaAboveBackground = m_results->addNew<WContainerWidget>();
  m_sigmaAboveBackground->addStyleClass( "GcdSigma" );
  m_sigmaTxt = m_sigmaAboveBackground->addNew<WText>();
  m_sigmaTxt->addStyleClass( "SelectableTxt" );

  WImage * const sigma_help = m_sigmaAboveBackground->addNew<WImage>();
  sigma_help->setImageLink( Wt::WLink("InterSpec_resources/images/help_minimal.svg") );
  sigma_help->setStyleClass( "Wt-icon" );
  sigma_help->decorationStyle().setCursor( Wt::Cursor::WhatsThis );
  HelpSystem::attachToolTipOn( sigma_help, WString::tr("gcd-tt-n-sigma"), true,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );
  
#if( USE_QR_CODES )
  WPushButton *qr_btn = footer()->addNew<WPushButton>();
  qr_btn->setText( WString::tr("QR Code") );
  qr_btn->setIcon( "InterSpec_resources/images/qr-code.svg" );
  qr_btn->setStyleClass( "LinkBtn DownloadBtn DialogFooterQrBtn" );
  qr_btn->clicked().preventPropagation();
  qr_btn->clicked().connect( this, [this](){
    try
    {
      const string url = "interspec://specsum/?" + Wt::Utils::urlEncode(encodeStateToUrl());
      QrCode::displayTxtAsQrCode( url, WString::tr("gcd-qr-window-title"),
                                 WString::tr("gcd-qr-window-text") );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("app-qr-err").arg(e.what()), WarningWidget::WarningMsgHigh );
    }
  } );
#endif //USE_QR_CODES
 
  WPushButton *closeButton = addCloseButtonToFooter();
  closeButton->clicked().connect( this, &GammaCountDialog::emitFinished );
}//GammaCountDialog::init()


GammaCountDialog::CountRow GammaCountDialog::addCountRow( Wt::WTable *table, const char *label_key )
{
  const int row = table->rowCount();

  CountRow answer;
  WTableCell * const label = table->elementAt( row, 0 );
  label->addNew<WText>( WString::tr(label_key) );
  answer.scale = label->addNew<WText>();
  answer.scale->addStyleClass( "GcdScale SecondaryTxt" );

  answer.counts = table->elementAt( row, 1 )->addNew<WText>();
  answer.counts->addStyleClass( "SelectAllTxt" );

  answer.uncert = table->elementAt( row, 2 )->addNew<WText>();
  answer.uncert->addStyleClass( "SecondaryTxt SelectableTxt" );

  answer.row = table->rowAt( row );

  return answer;
}//CountRow addCountRow( Wt::WTable *table, const char *label_key )


void GammaCountDialog::emitFinished()
{
  finished().emit( Wt::DialogCode::Rejected );
}

void GammaCountDialog::setEnergyRange( double lowEnergy, double highEnergy )
{
  if( highEnergy <= lowEnergy )
  {
    lowEnergy = 0.0;
    highEnergy = 0.0;
  }//if( highEnergy <= lowEnergy )

  auto hist = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( hist && (hist->num_gamma_channels() > 0) )
  {
    const double xmin = hist ? std::min( hist->gamma_energy_min(), 0.0f ) : 0.0f;
    const double xmax = hist ? hist->gamma_energy_max() : 15000.0;
    if( lowEnergy < xmin )
      lowEnergy = xmin;
    if( lowEnergy > xmax )
      lowEnergy = xmax;
    if( highEnergy < xmin )
      highEnergy = xmin;
    if( highEnergy > xmax )
      highEnergy = xmax;
  }//
  
  m_lowerEnergy->setValue( lowEnergy );
  m_upperEnergy->setValue( highEnergy );

  const WString lowerStrVal = m_lowerEnergy->text();
  const WString upperStrVal = m_upperEnergy->text();
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    const WString prevLowerEnergy = m_prevLowerEnergy;
    const WString prevUpperEnergy = m_prevUpperEnergy;
    
    auto setRange = [=]( const bool is_undo ){
      InterSpec *viewer = InterSpec::instance();
      GammaCountDialog *dialog = viewer ? viewer->showGammaCountDialog() : nullptr;
      if( dialog )
      {
        dialog->m_lowerEnergy->setText( is_undo ? prevLowerEnergy : lowerStrVal );
        dialog->m_upperEnergy->setText( is_undo ? prevUpperEnergy : upperStrVal );
        dialog->handleEnergyRangeChange();
      }
    };
    auto undo = [setRange](){ setRange(true); };
    auto redo = [setRange](){ setRange(false); };
    undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Set energy range to sum." );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
  
  m_prevLowerEnergy = lowerStrVal;
  m_prevUpperEnergy = upperStrVal;
  
  handleEnergyRangeChange();
}//void setEnergyRange( const double lowEnergy, const double highEnergy )


void GammaCountDialog::handleAppUrl( std::string query_str )
{
  const map<string,string> values = AppUtils::query_str_key_values( query_str );
  
  // Check version is appropriate
  const auto ver_iter = values.find( "V" );
  if( (ver_iter == end(values))
     || ((ver_iter->second != "1") && !SpecUtils::istarts_with(ver_iter->second, "1.")) )
    throw runtime_error( "Energy Range Sum: URI not compatible version." );
  
  const auto lower_iter = values.find( "LOW" );
  const auto upper_iter = values.find( "HIGH" );
  string lower_str = (lower_iter != end(values)) ? lower_iter->second : string();
  string upper_str = (upper_iter != end(values)) ? upper_iter->second : string();
  try
  { 
    const double val = std::stod(lower_str);
    if( IsInf( val ) || IsNan( val ) )
      throw runtime_error( "" );
  }catch(...)
  { 
    lower_str = ""; 
  }
  try
  { 
    const double val = std::stod(upper_str);
    if( IsInf( val ) || IsNan( val ) )
      throw runtime_error( "" );
  }catch(...)
  { 
    upper_str = ""; 
  }
  
  auto primary = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( lower_str.empty() && primary && (primary->num_gamma_channels() > 0) )
    lower_str = std::to_string( primary->gamma_channel_lower(0) );
  if( upper_str.empty() && primary && (primary->num_gamma_channels() > 0) )
    upper_str = std::to_string( primary->gamma_channel_upper(primary->num_gamma_channels() - 1) );
  
  m_lowerEnergy->setText( WString::fromUTF8(lower_str) );
  m_upperEnergy->setText( WString::fromUTF8(upper_str) );
    
  handleEnergyRangeChange();
}//void handleAppUrl( std::string query_str )


std::string GammaCountDialog::encodeStateToUrl() const
{
  string low, high;
  if( m_lowerEnergy->validate() == WValidator::State::Valid )
    low = m_lowerEnergy->text().toUTF8();
  if( m_upperEnergy->validate() == WValidator::State::Valid )
    high = m_upperEnergy->text().toUTF8();
  
  return "V=1&LOW=" + low + "&HIGH=" + high;
}//std::string encodeStateToUrl() const


void GammaCountDialog::handleEnergyRangeChange()
{
  try
  {
    float low = static_cast<float>( m_lowerEnergy->value() );
    float high = static_cast<float>( m_upperEnergy->value() );
    
    if( low > high )
    {
      std::swap( low, high );
      m_lowerEnergy->setValue( low );
      m_upperEnergy->setValue( high );
    }//if( low > high )
    
  
    std::shared_ptr<const SpecUtils::Measurement> hist = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
    if( hist && hist->num_gamma_channels() > 0 )
    {
      const size_t nchannel = hist->num_gamma_channels();
      const float xlow = hist->gamma_channel_lower( 0 );
      const float xhigh = hist->gamma_channel_upper( nchannel - 1 );
      if( low < (xlow-10.0f) )
        m_lowerEnergy->setValue( low = xlow );
      if( high > (xhigh+10.0f) )
        m_upperEnergy->setValue( high = xhigh );
    }//if( hist )

    
    m_specViewer->removeHighlightedEnergyRange( m_highlightRegionId );
    WColor color( 255, 255, 0, 155 );
    m_highlightRegionId = m_specViewer->addHighlightedEnergyRange( low, high, color );

    updateResults( low, high );

    const shared_ptr<const SpecUtils::Measurement> primary = hist;
    const shared_ptr<const SpecUtils::Measurement> secondary
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
    const shared_ptr<const SpecUtils::Measurement> background
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Background );

    double lowEnergy = 9999999.9, upEnergy = -9999999.9;
    if( primary )
    {
      const double loweste = primary->gamma_channel_lower( 0 );
      const double higheste = primary->gamma_channel_energies()->back();
      lowEnergy = std::min( lowEnergy, loweste );
      upEnergy = std::max( upEnergy, higheste );
    }//if( primary )

    if( secondary )
    {
      const double loweste = secondary->gamma_channel_lower( 0 );
      const double higheste = secondary->gamma_channel_energies()->back();
      lowEnergy = std::min( lowEnergy, loweste );
      upEnergy = std::max( upEnergy, higheste );
    }//if( secondary )

    if( background )
    {
      const double loweste = background->gamma_channel_lower( 0 );
      const double higheste = background->gamma_channel_energies()->back();
      lowEnergy = std::min( lowEnergy, loweste );
      upEnergy = std::max( upEnergy, higheste );
    }//if( background )

    upEnergy *= 2.0;
    m_lowerEnergy->setRange( lowEnergy-10.0, upEnergy );
    m_upperEnergy->setRange( lowEnergy-10.0, upEnergy );
  }catch( std::exception &e )
  {
    cerr << "\nGammaCountDialog::handleEnergyRangeChange()\n\tCaught:" << e.what() << endl << endl;
  }
}//void handleEnergyRangeChange()


void GammaCountDialog::setCounts( const CountRow &row, const double counts, const double uncert,
                                  const double scale_factor )
{
  // Shown in full, rather than rounded, so the user can copy the number out to use elsewhere.
  char buffer[64];
  snprintf( buffer, sizeof(buffer), "%.1f", counts );
  row.counts->setText( buffer );

  snprintf( buffer, sizeof(buffer), "\xC2\xB1 %.1f", uncert );
  row.uncert->setText( WString::fromUTF8(buffer) );

  snprintf( buffer, sizeof(buffer), ((scale_factor > 0.1) ? "%.2f" : "%.2g"), scale_factor );
  const bool is_scaled = (string(buffer) != "1.00");
  row.scale->setHidden( !is_scaled );
  if( is_scaled )
  {
    row.scale->setText( WString::fromUTF8( string("\xC3\x97") + buffer ) ); //multiplication sign
    row.scale->setToolTip( WString::tr("gcd-tt-scaled").arg(buffer) );
  }//if( is_scaled )

  row.row->show();
}//void setCounts(...)


void GammaCountDialog::updateResults( const float low, const float high )
{
  const shared_ptr<const SpecUtils::Measurement> foreground
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecUtils::Measurement> secondary
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
  const shared_ptr<const SpecUtils::Measurement> background
                    = m_specViewer->displayedHistogram( SpecUtils::SpectrumType::Background );

  for( const CountRow *row : { &m_foregroundRow, &m_secondaryRow, &m_backgroundRow, &m_netRow } )
    row->row->hide();
  m_sigmaAboveBackground->hide();

  const bool have_results = ((high > low) && (foreground || secondary || background));
  m_results->setHidden( !have_results );
  m_summary->setHidden( have_results );
  if( !have_results )
    return;

  const double nfore = foreground ? gamma_integral( foreground, low, high ) : 0.0;
  if( foreground )
    setCounts( m_foregroundRow, nfore, sqrt(nfore), 1.0 );

  if( secondary )
  {
    const double scale = m_specViewer->displayScaleFactor( SpecUtils::SpectrumType::SecondForeground );
    const double nsecond = gamma_integral( secondary, low, high );
    setCounts( m_secondaryRow, scale*nsecond, scale*sqrt(nsecond), scale );
  }//if( secondary )

  if( !background )
    return;

  const double scale = m_specViewer->displayScaleFactor( SpecUtils::SpectrumType::Background );
  const double nback = gamma_integral( background, low, high );
  setCounts( m_backgroundRow, scale*nback, scale*sqrt(nback), scale );

  if( !foreground )
    return;

  // The foreground and scaled background uncertainties are independent, so add in quadrature.
  const double net = nfore - scale*nback;
  const double net_uncert = sqrt( nfore + scale*scale*nback );
  setCounts( m_netRow, net, net_uncert, 1.0 );

  // With no background counts, the background uncertainty is not zero, as we would be assuming
  if( (nback <= 0.0) || (net_uncert <= 0.0) )
    return;

  const double nsigma = fabs(net) / net_uncert;
  char buffer[32];
  snprintf( buffer, sizeof(buffer), ((nsigma < 10.0) ? "%.2f" : "%.1f"), nsigma );
  const char * const key = (net < 0.0) ? "gcd-foreground-below-background"
                                       : "gcd-foreground-above-background";
  m_sigmaTxt->setText( WString::tr(key).arg(buffer) );
  m_sigmaAboveBackground->show();
}//void updateResults( const float low, const float high )
