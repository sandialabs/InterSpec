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
#include <deque>
#include <limits>
#include <cassert>
#include <algorithm>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WPoint.h>
#include <Wt/WMenuItem.h>
#include <Wt/WPopupMenu.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>

#include "SpecUtils/SpecFile.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/MakeDrfPeakEditWindow.h"

using namespace std;
using namespace Wt;


MakeDrfPeakEditWindow::MakeDrfPeakEditWindow( InterSpec *viewer,
                                              shared_ptr<SpecMeas> meas,
                                              const set<int> &samples,
                                              shared_ptr<const SpecUtils::Measurement> summedData,
                                              const WString &sampleTitle )
  : AuxWindow( WString::tr("md-pe-window-title").arg( Wt::Utils::htmlEncode( sampleTitle ) ),
               (AuxWindowProperties::IsModal
                | AuxWindowProperties::TabletNotFullScreen
                | AuxWindowProperties::SetCloseable
                | AuxWindowProperties::DisableCollapse
                | AuxWindowProperties::EnableResize) ),
    m_viewer( viewer ),
    m_meas( meas ),
    m_samples( samples ),
    m_data( summedData ),
    m_peakModel( nullptr ),
    m_chart( nullptr ),
    m_rightClickMenu( nullptr ),
    m_cancelBtn( nullptr ),
    m_peaksEdited()
{
  assert( viewer && meas && summedData );
  viewer->useMessageResourceBundle( "MakeDrf" );

  auto chartOwned = std::make_unique<D3SpectrumDisplayDiv>();
  m_chart = chartOwned.get();
  m_chart->addStyleClass( "MakeDrfPeakEditChart" );
  m_chart->setCompactAxis( viewer->isPhone() );
  m_chart->setMinimumSize( WLength::Auto, WLength(150, WLength::Unit::Pixel) );

  bool logY = true;
  try{ logY = UserPreferences::preferenceValue<bool>( "LogY", viewer ); }catch( std::exception & ){ }
  m_chart->setYAxisLog( logY );

  // The displayed foreground's peaks are already in the main PeakModel, which works on the same peak
  //  deque as the SpecMeas; a second model on that deque would leave the main one's rows stale.  So
  //  edit them through the main model (and chart what it is of), which also updates the main chart.
  const bool isForeground = (viewer->measurment( SpecUtils::SpectrumType::Foreground ) == meas)
                    && (viewer->displayedSamples( SpecUtils::SpectrumType::Foreground ) == samples);
  const shared_ptr<const SpecUtils::Measurement> displayed
                                      = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( isForeground && displayed && viewer->peakModel() )
  {
    m_data = displayed;
    m_peakModel = viewer->peakModel();
    m_chart->setPeakModel( m_peakModel );
    m_chart->setData( m_data, true );
  }else
  {
    m_peakModel = PeakModel::create();
    m_chart->setPeakModel( m_peakModel );
    m_chart->setData( m_data, true );  // also sets the models foreground, which it sorts with
    m_peakModel->setPeakFromSpecMeas( meas, samples, SpecUtils::SpectrumType::Foreground );
  }//if( isForeground ) / else

  // What Cancel puts back
  m_originalPeaks = currentPeaks();

  // Start zoomed to where the peaks are
  const vector<shared_ptr<const PeakDef>> &peaks = m_originalPeaks;
  if( !peaks.empty() )
  {
    double lower = std::numeric_limits<double>::infinity(), upper = -lower;
    for( const shared_ptr<const PeakDef> &p : peaks )
    {
      lower = std::min( lower, p->lowerX() );
      upper = std::max( upper, p->upperX() );
    }
    const double pad = 0.1*(upper - lower) + 5.0;
    m_chart->setXAxisRange( std::max( lower - pad, static_cast<double>(m_data->gamma_energy_min()) ),
                            std::min( upper + pad, static_cast<double>(m_data->gamma_energy_max()) ) );
  }//if( !peaks.empty() )

  m_chart->existingRoiEdgeDragUpdate().connect( this, &MakeDrfPeakEditWindow::handleRoiDrag );
  m_chart->rightClicked().connect( this, &MakeDrfPeakEditWindow::handleRightClick );

  auto instructionsOwned = std::make_unique<WText>( WString::tr("md-pe-instructions") );
  instructionsOwned->addStyleClass( "MakeDrfPeakEditInstructions" );

  WGridLayout *layout = stretcher();
  layout->setContentsMargins( 0, 0, 0, 0 );
  layout->addWidget( std::move(chartOwned), 0, 0 );
  layout->addWidget( std::move(instructionsOwned), 1, 0 );
  layout->setRowStretch( 0, 1 );

  // Edits are made as they happen; Cancel puts the peaks back, and closing any other way keeps them.
  m_cancelBtn = addFooterButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  m_cancelBtn->setToolTip( WString::tr("md-pe-cancel-tt") );
  m_cancelBtn->disable();
  m_cancelBtn->clicked().connect( this, &MakeDrfPeakEditWindow::cancelEdits );

  // An undo/redo (Ctrl-Z works with this dialog showing) may change the peaks: the main PeakModel
  //  follows along itself, but our own model (when the spectrum is displayed as the background or
  //  secondary) must re-read them.  (Make Detector Response updates its peak rows itself.)
  UndoRedoManager * const undoRedo = UndoRedoManager::instance();
  if( undoRedo )
  {
    undoRedo->undoOrRedoExecuted().connect( this, [this](){
      if( m_peakModel != m_viewer->peakModel() )
        m_peakModel->setPeakFromSpecMeas( m_meas, m_samples, SpecUtils::SpectrumType::Foreground );
      m_cancelBtn->setEnabled( currentPeaks() != m_originalPeaks );
    } );
  }//if( undoRedo )

  WPushButton *acceptButton = addFooterButton( WString::tr("Accept"), WidgetUtils::ButtonRole::Affirm );
  acceptButton->clicked().connect( this, &AuxWindow::hide );
  finished().connect( this, &AuxWindow::deleteSelf );
  rejectWhenEscapePressed();

  const int ww = viewer->renderedWidth();
  const int wh = viewer->renderedHeight();
  if( (ww > 100) && (wh > 100) )
  {
    const int width = std::min( (9*ww)/10, 1200 );
    const int height = std::min( (3*wh)/4, 700 );
    resizeWindow( width, height );
    setMinimumSize( std::min(width,400), std::min(height,300) );
  }//if( ww > 100 && wh > 100 )

  show();
  resizeToFitOnScreen();
  centerWindow();
}//MakeDrfPeakEditWindow constructor


Wt::Signal<> &MakeDrfPeakEditWindow::peaksEdited()
{
  return m_peaksEdited;
}


vector<shared_ptr<const PeakDef>> MakeDrfPeakEditWindow::currentPeaks() const
{
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_peakModel ? m_peakModel->peaks() : nullptr;
  return peaks ? vector<shared_ptr<const PeakDef>>( begin(*peaks), end(*peaks) )
               : vector<shared_ptr<const PeakDef>>{};
}//currentPeaks()


shared_ptr<const SpecMeas> MakeDrfPeakEditWindow::prefsMeas() const
{
  const shared_ptr<const SpecMeas> foreground = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  return (foreground && foreground->peakFitDetPrefs()) ? foreground : m_meas;
}//prefsMeas()


void MakeDrfPeakEditWindow::editPeaks( const std::function<void()> &edit )
{
  const vector<shared_ptr<const PeakDef>> before = currentPeaks();
  edit();

  const vector<shared_ptr<const PeakDef>> after = currentPeaks();
  m_cancelBtn->setEnabled( after != m_originalPeaks );
  if( after != before )
    m_peaksEdited.emit();
}//void editPeaks( const std::function<void()> &edit )


void MakeDrfPeakEditWindow::cancelEdits()
{
  // Edits replace peaks rather than modify them (fits work on copies with their own continua - which
  //  undo/redo relies on too), so setting the originals back restores everything, including peaks a
  //  ROI drag removed.
  editPeaks( [this](){ m_peakModel->setPeaks( m_originalPeaks ); } );
  hide();
}//void cancelEdits()


void MakeDrfPeakEditWindow::handleRoiDrag( double new_lower_energy, double new_upper_energy,
                                           double new_roi_px, double original_lower_energy,
                                           std::string spectrum_type, bool is_final )
{
  // Only the final drag position changes the peaks; before that, the chart just shows the ROI refit.
  auto drag = [=,this](){
    m_chart->performExistingRoiEdgeDragWork( new_lower_energy, new_upper_energy, new_roi_px,
                                             original_lower_energy, spectrum_type, is_final );
  };

  if( is_final )
    editPeaks( drag );
  else
    drag();
}//void handleRoiDrag(...)


void MakeDrfPeakEditWindow::handleRightClick( double clickEnergy, double /*counts*/,
                                              int pageX, int pageY, std::string /*ref_line*/ )
{
  // The peak nearest the click, of the ROI the click is in
  shared_ptr<const PeakDef> peak;
  double minDist = std::numeric_limits<double>::max();
  const vector<shared_ptr<const PeakDef>> peaks = currentPeaks();
  for( const shared_ptr<const PeakDef> &p : peaks )
  {
    const double dist = fabs( p->mean() - clickEnergy );
    if( (clickEnergy >= p->lowerX()) && (clickEnergy <= p->upperX()) && (dist < minDist) )
    {
      minDist = dist;
      peak = p;
    }
  }//for( loop over peaks )

  if( !peak )
    return;

  size_t numInRoi = 0;
  for( const shared_ptr<const PeakDef> &p : peaks )
    numInRoi += (p->continuum() == peak->continuum());

  // The actions find their peak as the one nearest the energy given, which for a click near the edge
  //  of a ROI could be a peak of the next ROI over; so give them this peak's mean.
  const double energy = peak->mean();

  if( m_rightClickMenu )
    removeChild( m_rightClickMenu );
  m_rightClickMenu = addChild( std::make_unique<WPopupMenu>() );

  if( peak->gausPeak() )
  {
    WMenuItem *refit = m_rightClickMenu->addItem( WString::tr( (numInRoi > 1) ? "rclick-mi-refit-roi"
                                                                              : "rclick-mi-refit-peak" ) );
    refit->triggered().connect( this, [this,energy](){
      editPeaks( [this,energy](){
        PeakSearchGuiUtils::refit_peaks_from_right_click( m_peakModel, m_data, prefsMeas(), energy,
                                                          PeakSearchGuiUtils::RefitPeakType::Standard );
      } );
    } );
  }//if( peak->gausPeak() )

  // The continuum and skew types, as in the main spectrum's right-click menu
  auto contMenu = std::make_unique<WPopupMenu>();
  for( auto type = PeakContinuum::OffsetType(0);
      type <= PeakContinuum::External; type = PeakContinuum::OffsetType(type+1) )
  {
    WMenuItem *item = contMenu->addItem( WString::tr( PeakContinuum::offset_type_label_tr(type) ) );
    item->setDisabled( type == peak->continuum()->type() );
    item->triggered().connect( this, [this,energy,type](){
      editPeaks( [this,energy,type](){
        PeakSearchGuiUtils::change_continuum_type_from_right_click( m_peakModel, m_data, prefsMeas(),
                                                                    energy, static_cast<int>(type) );
      } );
    } );
  }//for( loop over PeakContinuum::OffsetTypes )
  m_rightClickMenu->addMenu( WString::tr("rclick-mi-change-cont"), std::move(contMenu) );

  if( peak->gausPeak() )
  {
    auto skewMenu = std::make_unique<WPopupMenu>();
    for( auto type = PeakDef::SkewType(0); type < PeakDef::NumSkewType; type = PeakDef::SkewType(type+1) )
    {
      WMenuItem *item = skewMenu->addItem( WString::fromUTF8( PeakDef::to_label(type) ) );
      item->setDisabled( type == peak->skewType() );
      item->triggered().connect( this, [this,energy,type](){
        editPeaks( [this,energy,type](){
          PeakSearchGuiUtils::change_skew_type_from_right_click( m_peakModel, m_data, prefsMeas(),
                                                                 energy, static_cast<int>(type) );
        } );
      } );
    }//for( loop over PeakDef::SkewType )
    m_rightClickMenu->addMenu( WString::tr("rclick-mi-skew-type"), std::move(skewMenu) );
  }//if( peak->gausPeak() )

  m_rightClickMenu->popup( WPoint( pageX, pageY ) );
}//void handleRightClick(...)
