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
#include <mutex>
#include <string>
#include <future>
#include <memory>
#include <thread>
#include <iomanip>
#include <sstream>
#include <algorithm>
#include <functional>

#include <Wt/WText.h>
#include <Wt/WTable.h>
#include <Wt/WPanel.h>
#include <Wt/WTimer.h>
#include <Wt/WServer.h>
#include <Wt/WPainter.h>
#include <Wt/WComboBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WSvgImage.h>
#include <Wt/WAnimation.h>
#include <Wt/WIOService.h>
#include <Wt/WTableCell.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/Core/observing_ptr.hpp>
#include <Wt/Chart/WDataSeries.h>

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakFitLM.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakRoiPolicy.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SpectrumChart.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/MakeFwhmForDrf.h"
#include "InterSpec/RefLineDynamic.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/PeakInfoDisplay.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/SpectrumDataModel.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

#if( USE_REL_ACT_TOOL )
#include "InterSpec/RelEffChart.h"
#endif

using namespace Wt;
using namespace std;

namespace
{
  /** The user action that caused a PeakSelectorWindow to be made.
   This influences how things are presented to the user.
   */
  enum class PeakSelectorWindowReason
  {
    /** User hit the "Search For Peaks" button in the Peak Manager */
    PeakSearch,
    
    /** User hit the "Nuc. from Ref." button in the Peak Manager */
    NuclideId,
    
    /** User loaded a new spectrum from same detector as last one, and had the
     "Ask to Propagate Peaks" option selected.
     
     In this case the 'orig_peaks' passed into the window constructor are the
     candidate peaks to try and fit for.
     */
    PeaksFromPreviousSpectrum,
    
    /** User uploaded a peaks CSV file.
     */
    PeaksFromCsvFile,
  };//enum class PeakSelectorWindowReason
  
  
/** Class representing a dialog that allows the user to select which peaks to
 keep, or nuclides to assign to a peak after an automated peak fitting, nuclide
 ID, or peak propagation function.
 
 Currently this window can be triggered from four different user actions,
 leading to a base of four different ways to display things (there are also some
 dynamic display changes based on data and results), which adds some complexity,
 but maybe at the moment this is more manageable than breaking this class up...
 */
class PeakSelectorWindow : public AuxWindow
{
  friend class AuxWindow;

  InterSpec *m_viewer;
  Wt::WTable *m_table;
  int m_previewChartColumn;
  Wt::WCheckBox *m_keepRefLinePeaksOnly;
  Wt::WCheckBox *m_showAllPeaks;
  
#if( USE_REL_ACT_TOOL )
  Wt::WPanel *m_chartPanel;
  RelEffChart *m_rel_eff_chart;
#endif
  
  const PeakSelectorWindowReason m_reason;
  const vector<PeakDef> m_orig_peaks;
  std::shared_ptr<const SpecUtils::Measurement> m_data;
  const vector<PeakDef> m_final_peaks;
  vector< shared_ptr<const ReferenceLineInfo>> m_displayed;
  vector<WCheckBox *> m_keep_peak_cbs;
  vector<WComboBox *> m_nuc_select_combos;
  vector<WCheckBox *> m_dont_change_nuc_cbs;
  vector<bool> m_peak_updated;

  /** What a nuclide select item assigns to a peak; kept so the select text doesnt have to be parsed. */
  struct SourceChoice
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;
    /** The decay that emits the photon (may be of a descendant of #nuclide); nullptr if unknown. */
    const SandiaDecay::Transition *transition = nullptr;
    const SandiaDecay::Element *element = nullptr;
    const ReactionGamma::Reaction *reaction = nullptr;
    PeakDef::SourceGammaType type = PeakDef::NormalGamma;
    /** Photon energy, in keV; for S.E. and D.E. this is the full-energy gamma. */
    double energy = 0.0;
    /** The select item text, without the intensity; only parsed if none of the source pointers are set. */
    std::string label;
  };//struct SourceChoice

  /** Parallel to #m_nuc_select_combos; entry [i][j] is what item j of select i assigns (item 0 is "No Source"). */
  vector<vector<SourceChoice>> m_nuc_select_choices;
  
  /** A reference line a peak can be assigned to. */
  struct RefLineChoice
  {
    SourceChoice choice;
    /** The select item text; the choice label, plus the intensity. */
    std::string text;
    /** Where the line is in the spectrum (i.e., the escape energy for S.E. and D.E.). */
    double energy = 0.0;
    /** How close the peaks assigned energy must be, for this to be its current choice. */
    double allowed_diff = 0.001;
    bool is_background = false;
  };//struct RefLineChoice
  
  /** All the reference lines peaks can be assigned to; built by #populateNuclideSelects on first use. */
  vector<RefLineChoice> m_ref_line_choices;
  
  /** For each entry the first peak is a previously existing peak (before either
   the nuclide ID or peak search); the second peak is the new peak (either found
   peak, or old peak with new nuclide assigned).  If both the first and second
   peak are valid, then they ciirespond to eachother (e.g., really similar mean).
   The second peak will typically be valid (but you should check), but the first
   peak wont be for newly fit peaks.
   */
  vector<pair<shared_ptr<PeakDef>,shared_ptr<PeakDef>>> m_old_to_new_peaks;
  
  /** If true when doFinish() is called, revert back to how things were before
     searching for peaks or doing ID.
   */
  bool m_cancelOperation;

protected:
  // Constructor is protected; use AuxWindow::make<PeakSelectorWindow>() to create.
  /** PeakSelectorWindow constructor.
   
   @param viewer The InterSpec instance to create this dialog for.
   @param reason The source of the user action that triggered making this dialog.
   @param orig_peaks For reasons of PeakSearch, NuclideId, and PeaksFromCsvFile,
          these are the peaks that existed before the fit.
          For PeaksFromPreviousSpectrum, these are the peaks that were fed into
          the fitter.
   @param data The gamma spectrum the peaks are for.
   @param final_peaks All peaks; both previously existing and fit for.
   @param displayed The displayed reference lines.  If provided will add user
          option to the GUI to keep only peaks assigned to one of the reference
          lines.
   */
  PeakSelectorWindow( InterSpec *viewer,
                      const PeakSelectorWindowReason reason,
                      const vector<PeakDef> &orig_peaks,
                      std::shared_ptr<const SpecUtils::Measurement> data,
                      const vector<PeakDef> &final_peaks,
                      const vector<ReferenceLineInfo> &displayed )
  : AuxWindow( "Dummy",
               (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen | AuxWindowProperties::DisableCollapse) ),
    m_viewer( viewer ),
    m_table( nullptr ),
    m_previewChartColumn( -1 ),
    m_keepRefLinePeaksOnly( nullptr ),
    m_showAllPeaks( nullptr ),
#if( USE_REL_ACT_TOOL )
    m_chartPanel( nullptr ),
    m_rel_eff_chart( nullptr ),
#endif
    m_reason( reason ),
    m_orig_peaks( orig_peaks ),
    m_data( data ),
    m_final_peaks( final_peaks ),
    m_displayed(),
    m_cancelOperation( false )
  {
    wApp->useStyleSheet( "InterSpec_resources/PeakSelectorWindow.css" );
   
    if( !m_viewer )
      m_viewer = InterSpec::instance();
    assert( m_viewer );
    if( m_viewer )
      m_viewer->useMessageResourceBundle( "PeakSearchGuiUtils" );
    
    switch( m_reason )
    {
      case PeakSelectorWindowReason::NuclideId:
        setWindowTitle( WString::tr("psw-title-confirm-nuc-ass") );
        break;
      case PeakSelectorWindowReason::PeakSearch:
        setWindowTitle( WString::tr("psw-title-check-search") );
        break;
      case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
        setWindowTitle( WString::tr("psw-title-prev-spec") );
        break;
      case PeakSelectorWindowReason::PeaksFromCsvFile:
        setWindowTitle( WString::tr("psw-title-csv-import") );
        break;
    }//switch( m_reason )
    
    for( const auto &d : displayed )
      m_displayed.push_back( make_shared<ReferenceLineInfo>(d) );
    
    const int appWidth = viewer->renderedWidth();
    const int appHeight = viewer->renderedHeight();
    if( appWidth > 100 && appHeight > 100 )  //should probably always evaluate to true
      setMaximumSize( 0.95*appWidth, 0.75*appHeight );
    
    //We need to map the initial peaks to the final peaks
    vector<bool> used_new( final_peaks.size(), false );
    for( size_t oldindex = 0; oldindex < orig_peaks.size(); ++oldindex )
    {
      const PeakDef &oldPeak = orig_peaks[oldindex];
      //Just match peaks up by mean for now.
      const double oldMean = oldPeak.mean();
      const double oldSigma = oldPeak.gausPeak() ? oldPeak.sigma() : 0.25*oldPeak.roiWidth();
      
      int nearestNew = -1;
      for( size_t newindex = 0; newindex < final_peaks.size(); ++newindex )
      {
        if( used_new[newindex] )
          continue;
        const PeakDef &newPeak = final_peaks[newindex];
        const double newMean = newPeak.mean();
        const double newSigma = newPeak.gausPeak() ? newPeak.sigma() : 0.25*newPeak.roiWidth();
        if( fabs(newMean - oldMean) < 0.25*(newSigma + oldSigma) )
        {
          if( (nearestNew < 0)
             || (fabs(final_peaks[newindex].mean() - oldMean) < fabs(final_peaks[nearestNew].mean() - oldMean)) )
          {
            nearestNew = static_cast<int>(newindex);
          }
        }
      }
      
      std::shared_ptr<PeakDef> newpeak;
      if( nearestNew >= 0 )
      {
        used_new[nearestNew] = true;
        newpeak = make_shared<PeakDef>( final_peaks[nearestNew] );
      }
      
      m_old_to_new_peaks.emplace_back( make_shared<PeakDef>(oldPeak), newpeak );
    }//for( size_t oldindex = 0; oldindex < orig_peaks.size(); ++oldindex )
    
    for( size_t newindex = 0; newindex < final_peaks.size(); ++newindex )
    {
      if( !used_new[newindex] )
        m_old_to_new_peaks.emplace_back( nullptr, make_shared<PeakDef>(final_peaks[newindex]) );
    }//for( size_t newindex = 0; newindex < final_peaks.size(); ++newindex )
    
    std::sort( begin(m_old_to_new_peaks), end(m_old_to_new_peaks),
              []( const pair<shared_ptr<PeakDef>,shared_ptr<PeakDef>> &lhs, const pair<shared_ptr<PeakDef>,shared_ptr<PeakDef>> &rhs ) -> bool {
                const auto &lhsp = lhs.second ? lhs.second : lhs.first;
                const auto &rhsp = rhs.second ? rhs.second : rhs.first;
                if( !lhsp || !rhsp ) return false;
                return lhsp->mean() < rhsp->mean();
              } );
  

    WText *txt = nullptr;
    
    switch( m_reason )
    {
      case PeakSelectorWindowReason::PeakSearch:
        if( m_displayed.size() )
          txt = contents()->addNew<WText>( WString::tr("psw-search-instruct-adjust") );
        else
          txt = contents()->addNew<WText>( WString::tr("psw-search-instruct-unselect") );
        break;

      case PeakSelectorWindowReason::NuclideId:
        txt = contents()->addNew<WText>( WString::tr("psw-search-instruct-assign") );
        break;

      case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
      case PeakSelectorWindowReason::PeaksFromCsvFile:
        txt = contents()->addNew<WText>( WString::tr("psw-search-instruct-keep") );
        break;
    }//switch( m_reason )
    
   
    txt->setInline( false );
    
    switch( m_reason )
    {
      case PeakSelectorWindowReason::NuclideId:
        m_showAllPeaks = contents()->addNew<WCheckBox>( WString::tr("psw-show-all-peaks") );
        break;

      case PeakSelectorWindowReason::PeakSearch:
      case PeakSelectorWindowReason::PeaksFromCsvFile:
      {
        if( !m_displayed.empty() )
        {
          bool anyNonAssignedPeaks = false;
          for( size_t i = 0; !anyNonAssignedPeaks && i < m_old_to_new_peaks.size(); ++i )
            if( m_old_to_new_peaks[i].second )
              anyNonAssignedPeaks = !m_old_to_new_peaks[i].second->hasSourceGammaAssigned();

          if( anyNonAssignedPeaks )
          {
            string srcs;
            for( size_t i = 0; i < m_displayed.size(); ++i )
            {
              if( i && ((i+1) == m_displayed.size()) )
                srcs += " or ";
              else if( i )
                srcs += ", ";
              srcs += m_displayed[i]->m_input.m_input_txt;
            }
            WString msg = WString::tr("psw-keep-only-assigned-peaks").arg(srcs);
            m_keepRefLinePeaksOnly = contents()->addNew<WCheckBox>( msg );
            m_keepRefLinePeaksOnly->setInline( false );
            m_keepRefLinePeaksOnly->checked().connect( this, &PeakSelectorWindow::keepOnlyRefLinesCbChanged );
            m_keepRefLinePeaksOnly->unChecked().connect( this, &PeakSelectorWindow::keepOnlyRefLinesCbChanged );
            m_keepRefLinePeaksOnly->setMargin( 10, Wt::Side::Top );
            m_keepRefLinePeaksOnly->addStyleClass( "KeepRefLinPeaksOnlyCb CbNoLineBreak" );
          }//if( anyNonAssignedPeaks )
        }//if( we searched for peaks, and there were reference lines )

        if( orig_peaks.size() )
          m_showAllPeaks = contents()->addNew<WCheckBox>( WString::tr("psw-show-prev-peaks") );
        break;
      }//case PeakSelectorWindowReason::PeakSearch:

      case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
        if( final_peaks.size() != orig_peaks.size() )
          m_showAllPeaks = contents()->addNew<WCheckBox>( WString::tr("psw-show-missing-peaks") );
        break;
    }//switch ( m_reason )
    
    if( m_showAllPeaks )
    {
      m_showAllPeaks->addStyleClass( "ShowAllPeaksCb" );
      m_showAllPeaks->setInline( false );
      m_showAllPeaks->setChecked( false );
      m_showAllPeaks->checked().connect( this, &PeakSelectorWindow::showAllPeaksCbChanged );
      m_showAllPeaks->unChecked().connect( this, &PeakSelectorWindow::showAllPeaksCbChanged );
      if( !m_keepRefLinePeaksOnly )
        m_showAllPeaks->setMargin( 10, Wt::Side::Top );
    }//if( m_showAllPeaks )
    
    
#if( USE_REL_ACT_TOOL )
    // Potentially create a rel eff chart to help the user decide about interferences and such
    setupRelEffChart();
#endif
    contents()->setOverflow( Wt::Overflow::Auto, Orientation::Vertical );
    m_table = contents()->addNew<WTable>();
    m_table->addStyleClass( "PeakSelectorTable" );
    m_table->setHeaderCount( 1, Wt::Orientation::Horizontal );
    
    m_keep_peak_cbs.resize( m_old_to_new_peaks.size(), nullptr );
    m_nuc_select_combos.resize( m_old_to_new_peaks.size(), nullptr );
    m_nuc_select_choices.resize( m_old_to_new_peaks.size() );
    m_dont_change_nuc_cbs.resize( m_old_to_new_peaks.size(), nullptr );
    m_peak_updated.resize( m_old_to_new_peaks.size(), false );
    
    auto nucs_changed = [this]( size_t index ){
      assert( index < m_old_to_new_peaks.size() );
      
      switch( m_reason )
      {
        case PeakSelectorWindowReason::NuclideId:
        case PeakSelectorWindowReason::PeakSearch:
        case PeakSelectorWindowReason::PeaksFromCsvFile:
          break;
          
        case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
          return true;
      }//switch( m_reason )
      
      shared_ptr<PeakDef> &oldpeak = m_old_to_new_peaks[index].first;
      shared_ptr<PeakDef> &newpeak = m_old_to_new_peaks[index].second;
      
      const bool has_changed = ( (!oldpeak || !newpeak)
                                || (oldpeak->parentNuclide() != newpeak->parentNuclide())
                                || (oldpeak->decayParticle() != newpeak->decayParticle())
                                || (oldpeak->xrayElement() != newpeak->xrayElement())
                                || (oldpeak->xrayElement() && (oldpeak->xrayEnergy() != newpeak->xrayEnergy()))
                                || (oldpeak->reaction() != newpeak->reaction())
                                || (oldpeak->reaction() && (oldpeak->reactionEnergy() != newpeak->reactionEnergy()))
                                || (oldpeak->isSumPeak() != newpeak->isSumPeak())
                                || (newpeak->isSumPeak()
                                    && ((oldpeak->sumPeakEnergies() != newpeak->sumPeakEnergies())
                                        || (oldpeak->sourceName() != newpeak->sourceName()))) );
      return has_changed;
    };//nucs_changed();
    
    
    int keepPeakIndex = 0, peakEnergyIndex = 1, origColumnIndex = 2, newColumnIndex = 3, previewIndex = 4;
    //Check if any reference lines are showing, and if not hide columns 2 and 3
    if( displayed.empty() )
    {
      switch( m_reason )
      {
        case PeakSelectorWindowReason::PeakSearch:
          keepPeakIndex   = 0;
          peakEnergyIndex = 1;
          previewIndex    = 2;
          newColumnIndex = origColumnIndex = -1;
          break;
          
        case PeakSelectorWindowReason::NuclideId:
          //Actually we shouldnt be here!  But lets set indexes rather than handling this potential logic error for now.
          peakEnergyIndex = 0;
          origColumnIndex = 1;
          newColumnIndex  = 2;
          previewIndex    = 3;
          keepPeakIndex   = -1;
          break;
          
        case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
        case PeakSelectorWindowReason::PeaksFromCsvFile:
          keepPeakIndex   = 0;
          peakEnergyIndex = 1;
          origColumnIndex = -1;
          newColumnIndex  = 2;
          previewIndex    = 3;
          break;
      }//switch( m_reason )
    }else
    {
      switch( m_reason )
      {
        case PeakSelectorWindowReason::PeakSearch:
          keepPeakIndex   = 0;
          peakEnergyIndex = 1;
          origColumnIndex = 2;
          newColumnIndex  = 3;
          previewIndex    = 4;
        break;
          
        case PeakSelectorWindowReason::NuclideId:
          keepPeakIndex   = -1;
          peakEnergyIndex = 0;
          origColumnIndex = 1;
          newColumnIndex  = 2;
          previewIndex    = 3;
        break;
          
        case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
        case PeakSelectorWindowReason::PeaksFromCsvFile:
          //Actually we shouldnt be here!  But lets set indexes rather than handling this potential logic error for now.
          keepPeakIndex   = 0;
          peakEnergyIndex = 1;
          origColumnIndex = -1;
          newColumnIndex  = 2;
          previewIndex    = 3;
          break;
      }//switch( m_reason )
    }//if( displayed.empty() ) / else

    bool anyPrevPeaksHadNucs = false;
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      shared_ptr<PeakDef> &oldpeak = m_old_to_new_peaks[i].first;
      if( nucs_changed(i) && oldpeak )
        anyPrevPeaksHadNucs = (anyPrevPeaksHadNucs || (oldpeak->decayParticle() || oldpeak->xrayElement() || oldpeak->reaction()));
    }//for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    
    if( (origColumnIndex >= 0) && !anyPrevPeaksHadNucs )
    {
      origColumnIndex = -1;
      newColumnIndex = (newColumnIndex>=0) ? newColumnIndex-1 : -1;
      previewIndex = (previewIndex>=0) ? previewIndex-1 : -1;
    }
    
    m_previewChartColumn = previewIndex;
    
    WTableCell *cell = nullptr;
    
    if( keepPeakIndex >= 0 )
    {
      cell = m_table->elementAt(0,keepPeakIndex);
      // We will add in some space so the "Keep Peak" text will have enough room to be next to the
      //  actual check box, and they wont be on separate lines.
      txt = cell->addNew<WText>( WString::tr("psw-keep-peak-q") );
      txt->setWordWrap( false );
    }

    if( peakEnergyIndex >= 0 )
    {
      cell = m_table->elementAt(0,peakEnergyIndex);
      WString labeltxt = WString("{1}, {2}").arg( WString::tr("Energy") ).arg( WString::tr("FWHM") );
      cell->addNew<WText>( labeltxt );
    }

    if( origColumnIndex >= 0 )
    {
      cell = m_table->elementAt(0,origColumnIndex);
      cell->addNew<WText>( WString::tr("psw-orig-nuc") );
    }

    if( newColumnIndex >= 0 )
    {
      cell = m_table->elementAt(0,newColumnIndex);
      cell->addNew<WText>( WString::tr("psw-assigned-nuc") );
    }

    if( previewIndex >= 0 )
    {
      cell = m_table->elementAt(0,previewIndex);
      cell->addNew<WText>( WString::tr("psw-peak-preview") );
    }
    
    
    bool some_nuclides_changed = false, all_peaks_modified = true;
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      const int table_row = static_cast<int>(i+1);
      
      const bool has_changed = nucs_changed(i);
      m_peak_updated[i] = has_changed;
      
      some_nuclides_changed = (some_nuclides_changed || has_changed);
      
      if( !has_changed )
      {
        all_peaks_modified = false;
        WTableRow *row = m_table->rowAt(table_row);
        row->hide();
      }//if( !has_changed )
      

      if( (keepPeakIndex>=0) )
      {
        WTableCell *cbcell = m_table->elementAt( table_row, keepPeakIndex );
        cbcell->addStyleClass( "KeepPeakCell" );
        
        if( (m_reason == PeakSelectorWindowReason::PeaksFromPreviousSpectrum)
            && !m_old_to_new_peaks[i].second )
        {
          cbcell->addNew<WText>( WString::tr("psw-not-found") );
        }else if( has_changed )
        {
          WCheckBox *cb = cbcell->addNew<WCheckBox>( WString::tr("psw-keep-peak") );
          cb->setWordWrap(false);
          cb->addStyleClass( "CbNoLineBreak" );
          cb->setChecked(true);
          cb->checked().connect( this, &PeakSelectorWindow::keepPeakChanged );
          cb->unChecked().connect( this, &PeakSelectorWindow::keepPeakChanged );
          m_keep_peak_cbs[i] = cb;
        }
      }//
      
      if( origColumnIndex >= 0 )
      {
        const string origstr = makeSourceDesciption( m_old_to_new_peaks[i].first );
        WTableCell *origNucCell = m_table->elementAt( table_row, origColumnIndex );
        origNucCell->addStyleClass( "OrigNucCell" );
        origNucCell->addNew<WText>( origstr );
      }
      
      if( newColumnIndex >= 0 )
      {
        WTableCell *newNucCell = m_table->elementAt( table_row, newColumnIndex );
        newNucCell->addStyleClass( "NewNucCell" );
        
        if( has_changed
            && m_reason!=PeakSelectorWindowReason::PeaksFromPreviousSpectrum
            && m_reason!=PeakSelectorWindowReason::PeaksFromCsvFile )
        {
          m_nuc_select_combos[i] = newNucCell->addNew<WComboBox>();
          m_nuc_select_combos[i]->setInline( false );
          m_nuc_select_combos[i]->changed().connect( this, [this, i](){ nucSelectChanged( i ); } );

          // Only show the "Don't change" checkbox if this is a previously existing peak
          if( m_old_to_new_peaks[i].first )
          {
            m_dont_change_nuc_cbs[i] = newNucCell->addNew<WCheckBox>( WString::tr("psw-dont-change") );
            m_dont_change_nuc_cbs[i]->addStyleClass( "DontAssignCb" );
            m_dont_change_nuc_cbs[i]->setInline( false );
            m_dont_change_nuc_cbs[i]->checked().connect( this, [this, i](){ dontChangeNucCbChanged( i ); } );
            m_dont_change_nuc_cbs[i]->unChecked().connect( this, [this, i](){ dontChangeNucCbChanged( i ); } );
          }//if( m_old_to_new_peaks[i].first )
        }else
        {
          const string origstr = makeSourceDesciption( m_old_to_new_peaks[i].second );
          newNucCell->addNew<WText>( origstr );
        }
      }//if( newColumnIndex >= 0 )
      
      auto finalpeak = m_old_to_new_peaks[i].second;
      auto originalpeak = m_old_to_new_peaks[i].first;
      auto displayPeak = finalpeak ? finalpeak : originalpeak;
      
      if( displayPeak && (peakEnergyIndex >= 0) )
      {
        char buffer[512] = { '\0' };
        
        if( displayPeak->gausPeak() )
        {
          snprintf( buffer, sizeof(buffer), "<div style=\"white-space: nowrap;\">"
                   "mean=%.1f keV</div><div style=\"white-space: nowrap;\">FWHM=%.1f keV</div>",
                   displayPeak->mean(), displayPeak->fwhm() );
        }else
        {
          snprintf( buffer, sizeof(buffer), "<div style=\"white-space: nowrap;\">"
                   "mean=%.1f keV</div><div style=\"white-space: nowrap;\">Data Defined</div>",
                   displayPeak->mean() );
        }
        
        WTableCell *peakene = m_table->elementAt( table_row, peakEnergyIndex );
        peakene->addStyleClass( "PeakEnergyCell" );
        peakene->addNew<WText>( buffer );
      }
      
      if( displayPeak && (previewIndex>=0) )
      {
        updatePreviewPlot( i );
      }//if( peak )
    }//for( size_t i = 0; i < peaks.size(); ++i )
    
    if( m_showAllPeaks )
      m_showAllPeaks->setHidden( all_peaks_modified );
    
    //If this was a peak-search operation leading to this dialog, and the old
    //  peak did not have any source identified, then dont identify a source
    //  for the new peak either.  If the old peak did have a source, then that
    //  would not have been changed by the ID part of the search anyway.
    //  (done here, and not in populateNuclideSelects(), so re-populating the
    //  selects wont undo the users selections)
    if( m_reason == PeakSelectorWindowReason::PeakSearch )
    {
      for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
      {
        const shared_ptr<PeakDef> &oldpeak = m_old_to_new_peaks[i].first;
        const shared_ptr<PeakDef> &newpeak = m_old_to_new_peaks[i].second;
        if( m_nuc_select_combos[i] && oldpeak && newpeak && !oldpeak->hasSourceGammaAssigned() )
          newpeak->clearSources();
      }
    }//if( m_reason == PeakSelectorWindowReason::PeakSearch )
    
    populateNuclideSelects();
    
    switch( m_reason )
    {
      case PeakSelectorWindowReason::PeakSearch:
      case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
      case PeakSelectorWindowReason::PeaksFromCsvFile:
        break;
        
      case PeakSelectorWindowReason::NuclideId:
        if( !some_nuclides_changed )
        {
          txt = contents()->addNew<WText>( WString("<strong>{1}</strong>").arg( WString::tr("psw-no-nuc-changed") ) );
          txt->setPadding( 10, Wt::Side::Top | Wt::Side::Bottom );
          txt->setTextAlignment( Wt::AlignmentFlag::Center );
          txt->setInline( false );
        }
        break;
    }//switch( m_reason )

    
    keepPeakChanged();
#if( USE_REL_ACT_TOOL )
    refreshRelEffChart();
#endif
    
    WPushButton *acceptButton = addCloseButtonToFooter( WString::tr("Accept"), WidgetUtils::ButtonRole::Affirm );
    acceptButton->clicked().connect( this, [this](){ hide(); } );
    // Undo/redo for the accept action is registered inside doFinish(), so it can capture
    //  the actually-committed peaks (post-edits from "Keep peak" checkboxes and the
    //  nuclide combo boxes), not the unedited constructor-time `final_peaks`.

    WPushButton *cancelButton = nullptr;
    if( viewer->isPhone() )
    {
      cancelButton = footer()->addNew<WPushButton>( WString::tr("Cancel") );
      WidgetUtils::applyButtonRole( cancelButton, WidgetUtils::ButtonRole::Dismiss );
      cancelButton->setFloatSide( Wt::Side::Right );
    }else
    {
      cancelButton = addCloseButtonToFooter( WString::tr("Cancel"));
    }

    cancelButton->clicked().connect( this, [this](){ cancelOperation(); } );
    
    finished().connect( this, &PeakSelectorWindow::doFinish );
    
    show();
    
    resizeToFitOnScreen();
    centerWindow();
    centerWindowHeavyHanded();
    
    
    {// Begin handle undo when the dialog is showing, and the user hasnt accepted it
      // The undo step may outlive the dialog (e.g., user accepts, then undoes past the
      // "Accept" step into this "Reject" step).  Capture an observing_ptr so that if the
      // dialog has already been destroyed via deleteAuxWindow, the undo is a safe no-op.
      Wt::Core::observing_ptr<PeakSelectorWindow> self_obs( this );
      auto undo = [self_obs](){
        if( self_obs )
          self_obs->cancelOperation();
      };
      auto redo = [](){
        //We just wont do anything - we could create a PeakSelectorWindow, but we will
        //  have to avoid undo<-->redo cycles, etc, so it makes the most sense to just
        //  skip redo, and use that effort making other actions better.
      };

      UndoRedoManager *undoManager = viewer->undoRedoManager();
      if( undoManager )
        undoManager->addUndoRedoStep( undo, redo, "Reject automated peak search." );
    }// End handle undo when the dialog is showing, and the user hasnt accepted it
  }//PeakSelector constructor

public:
  //Only consider normal nuclides, and normal gammas (n xrays, or escape peaks)
  static bool eligible_for_rel_eff_chart( const shared_ptr<PeakDef> &p )
  {
    return (p
            && p->parentNuclide()
            && ((p->sourceGammaType() == PeakDef::NormalGamma)
                || (p->sourceGammaType() == PeakDef::XrayGamma)));
  };//eligible_for_rel_eff_chart(...)
  
#if( USE_REL_ACT_TOOL )
  /** The rel eff chart is close, but not fully debugged */
  void setupRelEffChart()
  {
    //First check to see if there is at least two peaks for a nuclide
    //  This next loop only looks at new peaks, or peaks that may have changed nuclide assignment.
    size_t max_peaks = 0;
    set<const SandiaDecay::Nuclide *> new_peak_nucs;
    for( const auto &old_new : m_old_to_new_peaks )
    {
      // The new peak should be eligible to be in the Rel. Eff. chart, and the nuclide, or at least
      //   the specifically attributed gamma/x-ray, should have changed.
      if( eligible_for_rel_eff_chart(old_new.second)
         && (!old_new.first
             || (old_new.first->decayParticle() != old_new.second->decayParticle()) ) )
      {
        new_peak_nucs.insert( old_new.second->parentNuclide() );
      }
    }//for( const auto &old_new : m_old_to_new_peaks )
    
    map<const SandiaDecay::Nuclide *, size_t> num_peaks;
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      auto p = m_old_to_new_peaks[i].second;

      //Only consider normal nuclides, and normal gammas (n xrays, or escape peaks)
      if( eligible_for_rel_eff_chart(p) && new_peak_nucs.count(p->parentNuclide()) )
      {
        assert( (num_peaks.find(p->parentNuclide()) != end(num_peaks)) || (num_peaks[p->parentNuclide()] == 0) );
        size_t &npeaks = num_peaks[p->parentNuclide()]; //will be initialized to zero at first call of num_peaks[]
        max_peaks = std::max( max_peaks, ++npeaks );
      }
    }//for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    
    // We will only create a Relative Efficiency chart only if we have exactly one nuclide
    //  in the newly found peaks with two or more peaks (.
    if( (max_peaks < 2) || (num_peaks.size() != 1) )
      return;
    
    m_chartPanel = contents()->addNew<WPanel>();
    m_chartPanel->addStyleClass( "PeakSelectRelEffPanel" );
    m_chartPanel->setCollapsible( true );
    m_chartPanel->setCollapsed( true );
    m_chartPanel->setTitle( WString::tr("psw-rel-eff-plot-title") );
    m_chartPanel->setAnimation( WAnimation(AnimationEffect::SlideInFromTop, TimingFunction::EaseOut, 100) );

    auto holderOwner = std::make_unique<WContainerWidget>();
    WContainerWidget *holder = holderOwner.get();
    WGridLayout *layout = holder->setLayout( std::make_unique<WGridLayout>() );
    layout->setContentsMargins( 0, 0, 0, 0 );

    m_rel_eff_chart = layout->addWidget( std::make_unique<RelEffChart>(), 0, 0 );
    m_rel_eff_chart->setHeight( 250 );
    m_rel_eff_chart->setYAxisTitle( WString::tr("psw-rel-eff-plot-y-axis-title").toUTF8() );
    m_chartPanel->setCentralWidget( std::move(holderOwner) );
  }//void setupRelEffChart()
 
  
  void refreshRelEffChart()
  {
    if( !m_chartPanel || !m_rel_eff_chart )
      return;
    
    set<const SandiaDecay::Nuclide *> new_peak_nucs;
    for( const auto &old_new : m_old_to_new_peaks )
    {
      if( eligible_for_rel_eff_chart(old_new.second) 
         && (!old_new.first || (old_new.first->decayParticle() != old_new.second->decayParticle()) ))
      {
        new_peak_nucs.insert( old_new.second->parentNuclide() );
      }
    }//for( const auto &old_new : m_old_to_new_peaks )
    
    vector<RelActCalcManual::GenericPeakInfo> peaks;
    map<string,pair<double,std::string>> relActsColors;  //maps source --> {rel-act,color}
    map<string,vector<shared_ptr<PeakDef>>> label_to_used_new_peaks;
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      shared_ptr<PeakDef> p = m_old_to_new_peaks[i].second;
      
      // If we are doing a peak-search, or assigning nuclides from reference lines, the user may
      //  have already fit some peaks for the showing reference nuclide, in which case `p` will
      //  likely be nullptr (because a new peak wouldnt have been fit for or modified), so in this
      //  case, we'll use the old peak, for plotting the Rel. Eff. line, if the user has the
      //  "Show previous peaks too" checkmark checked.
      //  However, if we are doing a search from previous spectrum, then the "old" peak is
      //  from the other spectrum (slightly normalized to this spectrum), so we definitely
      //  dont want to include the possibility of using it.
      if( !p
         && (m_reason != PeakSelectorWindowReason::PeaksFromPreviousSpectrum)
         && m_showAllPeaks && m_showAllPeaks->isChecked() )
      {
        p = m_old_to_new_peaks[i].first;
      }
      
      if( !m_keep_peak_cbs[i] && (!m_showAllPeaks || !m_showAllPeaks->isChecked()) )
        continue;
      
      if( !eligible_for_rel_eff_chart(p) || !new_peak_nucs.count(p->parentNuclide()) )
        continue;
      
      if( m_keep_peak_cbs[i] && !m_keep_peak_cbs[i]->isChecked() )
        continue;
      
      const double peakSigma = p->gausPeak() ? p->sigma() : 0.25*p->roiWidth();
      
      const SandiaDecay::Nuclide * const nuc = p->parentNuclide();
      const double photopeakEnergy = p->decayParticle()->energy;
      
      const string label = p->parentNuclide()->symbol;
      
      label_to_used_new_peaks[label].push_back( p );
      
      double intensity = 0.0;
      bool gotInfoFromRefLines = false;
      
      for( const shared_ptr<const ReferenceLineInfo> &refline : m_displayed )
      {
        if( refline->m_nuclide == p->parentNuclide() )
        {
          if( !refline->m_input.m_color.isDefault()
             && !relActsColors.count(label) )
          {
            relActsColors[label].first = 1.0; //relative-activity, we'll modify later.
            relActsColors[label].second = refline->m_input.m_color.cssText();
          }
          
          
          for( const ReferenceLineInfo::RefLine &line : refline->m_ref_lines )
          {
            // We only want x-rays and gammas to make rel-eff chart from
            switch( line.m_particle_type )
            {
              case ReferenceLineInfo::RefLine::Particle::Alpha:
              case ReferenceLineInfo::RefLine::Particle::Beta:
                continue;
                break;
                
              case ReferenceLineInfo::RefLine::Particle::Gamma:
              case ReferenceLineInfo::RefLine::Particle::Xray:
                break;
            }//switch( line.m_particle_type )
            
            // I guess we *could* be interested in Rel. Eff. line of sum or escape peaks,
            //  but for the moment, we'll just use normal gammas and x-rays
            switch( line.m_source_type )
            {
              case ReferenceLineInfo::RefLine::RefGammaType::Normal:
              case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
                break;
              
              case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
              case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
              case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
              case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
                continue;
                break;
            }//switch( line.m_source_type )
            
            
            const double refenergy = line.m_energy;
            const double br = line.m_decay_intensity;
            if( fabs(refenergy - photopeakEnergy) < 1.25*peakSigma )
              intensity += br;
          }//for( const ReferenceLineInfo::RefLine &line : refline->m_ref_lines )
          
          gotInfoFromRefLines = true;
          break;
        }//if( refline->m_nuclide == p->parentNuclide() )
        
        if( gotInfoFromRefLines )
          break;
      }//for( const auto &refline : m_displayed )
      
      if( !gotInfoFromRefLines )
      {
        const double dummy_activity = 0.01*SandiaDecay::curie;
        
        const double age = PeakDef::defaultDecayTime( nuc );
        SandiaDecay::NuclideMixture mix;
        mix.addAgedNuclideByActivity( nuc, dummy_activity, age );
      
        for( const auto gamma : mix.photons(0, SandiaDecay::NuclideMixture::OrderByEnergy ) )
        {
          if( fabs(gamma.energy-photopeakEnergy) < 1.25*peakSigma )
            intensity += gamma.numPerSecond;
        }
      
        if( intensity <= 0.0 )
          continue;
         
        intensity /= dummy_activity;
      }//if( !gotInfoFromRefLines )
      
      if( intensity > 0.0 )
      {
        const double peakMean = p->gausPeak() ? p->mean() : 0.5*(p->upperX() + p->lowerX());
        RelActCalcManual::GenericPeakInfo peak;
        peak.m_mean = peak.m_energy = peakMean;
        peak.m_fwhm = 2.35482 * peakSigma;
        peak.m_counts = p->peakArea();
        peak.m_counts_uncert = (p->peakAreaUncert() > 0.0) ? p->peakAreaUncert() : 0.0;
        peak.m_base_rel_eff_uncert = 0.0;
        peak.m_source_gammas.emplace_back( intensity, label );
        peaks.push_back( peak );
      }//if( intensity > 0.0 )
    }//for( loop over peaks )
    
    
    // We want to make the maximum relative efficiency point 1.0, for each source
    size_t max_num_peaks = 0;
    for( auto &src_to_peaks : label_to_used_new_peaks )
    {
      const string &src = src_to_peaks.first;
      
      auto act_color_pos = relActsColors.find(src);
      if( act_color_pos == end(relActsColors) )
        act_color_pos = relActsColors.insert( make_pair(src,pair<double,string>{1.0,""}) ).first;
      assert( act_color_pos != end(relActsColors) );
      
      // If we arent showing reference, we wont have colors, so lets check if any of the peaks
      //  are colored for this source, and if so use the first peaks color.
      if( act_color_pos->second.second.empty() )
      {
        const vector<shared_ptr<PeakDef>> &peak_defs = src_to_peaks.second;
        for( const shared_ptr<PeakDef> &p : peak_defs )
        {
          if( !p->lineColor().isDefault() )
          {
            act_color_pos->second.second = p->lineColor().cssText();
            break;
          }
        }//for( const auto &p : peak_defs )
      }//if( act_color_pos->second.second.empty() )
      
      double max_eff = 0.0;
      size_t num_src_peaks = 0.0;
      for( const RelActCalcManual::GenericPeakInfo &peak : peaks )
      {
        for( const auto &line : peak.m_source_gammas )
        {
          if( line.m_isotope == src )
          {
            num_src_peaks += 1;
            max_eff = std::max( max_eff, peak.m_counts / line.m_yield );
          }
        }
      }//for( const RelActCalcManual::GenericPeakInfo &peak : peaks )
      
      max_num_peaks = std::max( max_num_peaks, num_src_peaks );
      assert( max_eff > 0.0 );
      
      double &rel_act = act_color_pos->second.first;
      rel_act = (max_eff > 0.0) ? max_eff : 1.0;
    }//for( auto &src_to_peaks : label_to_used_new_peaks )
    
    m_chartPanel->setHidden( (max_num_peaks < 2) );
    
    string relEffEqn = "";
    WString title_chi2_info;
    m_rel_eff_chart->setData( peaks, relActsColors, relEffEqn, title_chi2_info, "" );
  }//void refreshRelEffChart()
#endif // USE_REL_ACT_TOOL
  
  
  void showAllPeaksCbChanged()
  {
    if( !m_showAllPeaks )
      return;
    
    const bool showAll = m_showAllPeaks->isChecked();
    if( showAll )
    {
      for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
        m_table->rowAt( static_cast<int>(i+1) )->setHidden( false );
    }else
    {
      for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
        m_table->rowAt( static_cast<int>(i+1) )->setHidden( !m_peak_updated[i] );
    }
    
#if( USE_REL_ACT_TOOL )
    refreshRelEffChart();
#endif
  }//void showAllPeaksCbChanged()
  
  
  void updatePreviewPlot( size_t i )
  {
    assert( i < m_old_to_new_peaks.size() );
    if( i >= m_old_to_new_peaks.size() || m_previewChartColumn < 0 )
      return;
    
    auto finalpeak = m_old_to_new_peaks[i].second;
    auto originalpeak = m_old_to_new_peaks[i].first;
    auto displayPeak = finalpeak ? finalpeak : originalpeak;
    
    if( !displayPeak )
      return;
    
    std::shared_ptr<const ColorTheme> theme = m_viewer->getColorTheme();
    
    auto peaks_for_plotting = make_shared< std::deque<std::shared_ptr<const PeakDef> > >();
    for( size_t peak_index = 0; peak_index < m_old_to_new_peaks.size(); ++peak_index )
    {
      const auto &p = m_old_to_new_peaks[peak_index];
      
      if( !p.second )
        continue;
      
      auto new_peak = make_shared<PeakDef>(*p.second);
      
      if( peak_index != i )
      {
        WColor color = new_peak->lineColor();
        if( color.isDefault() && theme )
          color = theme->defaultPeakLine;
        
        color = ColorTheme::withRgb( color );
        color.setRgb( color.red(), color.green(), color.blue(), 50 );
        new_peak->setLineColor( color );
      }//if( peak_index != i )
      
      peaks_for_plotting->push_back( new_peak );
    }//for( const auto &p : m_old_to_new_peaks )
    
    const double lowerx = displayPeak->mean() - 0.75*displayPeak->roiWidth();
    const double upperx = displayPeak->mean() + 0.75*displayPeak->roiWidth();
    
    //TODO: Find 'displayPeak' in 'peaks_for_plotting' by energy, and check
    //  if it shares a ROI with other peaks, and if so, change the other
    //  peak colors, and maybe the displayed width.
    
    
    /*
     // The SVG renderer for Wt 3.7.1 appears to glitch-up sometimes, so instead of using SVG,
     //  we'll display a full SpectrumChart.
    std::shared_ptr<WSvgImage> svg = PeakSearchGuiUtils::renderChartToSvg( m_data, peaks_for_plotting, m_displayed, lowerx, upperx, 225, 125, theme, true );
    if( svg )
    {
      stringstream strm;
      svg->write( strm );
      WTableCell *preview = m_table->elementAt( static_cast<int>(i+1), m_previewChartColumn );
      preview->clear();
      if( !preview->hasStyleClass("PeakPreviewCell") )
        preview->addStyleClass( "PeakPreviewCell" );
      new WText( strm.str(), Wt::TextFormat::UnsafeXHTML, preview );
    }
     */
    
    
    const bool isPhone = m_viewer && m_viewer->isPhone();
    const int previewW = isPhone ? 180 : 225;
    const int previewH = isPhone ?  90 : 125;

    SpectrumChart *chart = PeakSearchGuiUtils::createFixedSpectrumDisplay( m_data,
                                                    peaks_for_plotting, m_displayed,
                                                    lowerx, upperx,
                                                    previewW, previewH, theme );
    if( chart )
    {
#if( !DYNAMICALLY_ADJUST_LEFT_CHART_PADDING )
      chart->setPlotAreaPadding( 14, Wt::Side::Left );
#endif
      chart->setPlotAreaPadding( 22, Wt::Side::Bottom );
      chart->setPlotAreaPadding( 0, Wt::Side::Right );
      chart->setPlotAreaPadding( 0, Wt::Side::Top );
      
      WFont labelFont;
      labelFont.setSize(WFont::Size::XXSmall);
      chart->axis(Chart::Axis::X).setLabelFont( labelFont );
      
      // The y-axis label font doesnt seem to be respected (and instead a 10pt font is always used)
      //  Rendering the axis is done in SpectrumChart.cpp, and it isnt clear what the problem is,
      //  so we'll just leave off the y-axis labels for now.  Not a great solution, but its time
      //  to move on to more effective ways to spend time.
      chart->axis(Chart::Axis::Y).setLabelFont( labelFont ); //doesnt seem to be obeyed
      chart->axis(Chart::Axis::Y).setLabelFormat( " " );
      
      WTableCell *preview = m_table->elementAt( static_cast<int>(i+1), m_previewChartColumn );
      preview->clear();
      if( !preview->hasStyleClass("PeakPreviewCell") )
        preview->addStyleClass( "PeakPreviewCell" );
      preview->addWidget( std::unique_ptr<SpectrumChart>(chart) );
    }//if( previewChart )
  }//void updatePreviewPlot( size_t i )
  
  
  void keepPeakChanged()
  {
    bool anyNonAssignedPeaks = false;
    for( size_t i = 0; !anyNonAssignedPeaks && i < m_old_to_new_peaks.size(); ++i )
    {
      if( m_table->rowAt( static_cast<int>(i+1) )->isHidden() )
        continue;
      
      if( m_old_to_new_peaks[i].second && m_keep_peak_cbs[i] && m_keep_peak_cbs[i]->isChecked() )
        anyNonAssignedPeaks = !m_old_to_new_peaks[i].second->hasSourceGammaAssigned();
    }//for( size_t i = 0; !anyNonAssignedPeaks && i < m_old_to_new_peaks.size(); ++i )
    
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      if( !m_keep_peak_cbs[i] )
        continue;
      
      const bool enable = m_keep_peak_cbs[i]->isChecked();
        
      if( m_nuc_select_combos[i] )
        m_nuc_select_combos[i]->setDisabled( !enable );
        
      if( m_dont_change_nuc_cbs[i] )
        m_dont_change_nuc_cbs[i]->setDisabled( !enable );
    }//for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    
    if( m_keepRefLinePeaksOnly )
      m_keepRefLinePeaksOnly->setChecked( !anyNonAssignedPeaks );
    
#if( USE_REL_ACT_TOOL )
    refreshRelEffChart();
#endif
  }//void keepPeakChanged()
  
  
  void keepOnlyRefLinesCbChanged()
  {
    if( !m_keepRefLinePeaksOnly )
      return;
    
    const bool keepOnlyAssigned = m_keepRefLinePeaksOnly->isChecked();
    
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      if( m_table->rowAt( static_cast<int>(i+1) )->isHidden()
          || !m_keep_peak_cbs[i] )
        continue;
    
      if( !keepOnlyAssigned )
      {
        m_keep_peak_cbs[i]->setChecked(true);
      }else if( m_old_to_new_peaks[i].second )
      {
        m_keep_peak_cbs[i]->setChecked( m_old_to_new_peaks[i].second->hasSourceGammaAssigned() );
      }
    }//for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    
    keepPeakChanged();
#if( USE_REL_ACT_TOOL )
    refreshRelEffChart();
#endif
  }//void keepOnlyRefLinesCbChanged()
  
  
  
  /** Returns like "Ra226 (Pb214, 53.2 keV)" when a descendant of \p nuc emits the photon, or like
   "Co60 1332.5 keV" when \p nuc itself does, or the emitter is unknown.

   \p energy is the full-energy photon (i.e., 2614.5 keV for the Th232 S.E. line).
   */
  static std::string nuclideLineLabel( const SandiaDecay::Nuclide *nuc,
                                       const SandiaDecay::Transition *transition,
                                       const double energy,
                                       const PeakDef::SourceGammaType type )
  {
    assert( nuc );
    if( !nuc )
      return "---";

    const char *gamtype = "";
    switch( type )
    {
      case PeakDef::NormalGamma:
      case PeakDef::XrayGamma:
        break;
      case PeakDef::AnnihilationGamma: gamtype = " Annih."; break;
      case PeakDef::DoubleEscapeGamma: gamtype = " D.E.";   break;
      case PeakDef::SingleEscapeGamma: gamtype = " S.E.";   break;
      case PeakDef::SumPeak:           gamtype = " sum";    break;
    }//switch( type )

    // Annihilation photons may come from several decays in the chain, so we wont name an emitter
    const SandiaDecay::Nuclide * const emitter
                 = (transition && (type != PeakDef::AnnihilationGamma)) ? transition->parent : nullptr;

    char buffer[128] = { '\0' };
    if( emitter && (emitter != nuc) )
      snprintf( buffer, sizeof(buffer), "%s (%s, %.1f keV%s)",
               nuc->symbol.c_str(), emitter->symbol.c_str(), energy, gamtype );
    else
      snprintf( buffer, sizeof(buffer), "%s %.1f keV%s", nuc->symbol.c_str(), energy, gamtype );

    return buffer;
  }//std::string nuclideLineLabel(...)


  /** Returns like ", I=0.051%", or ", I=194%"; i.e., avoids exponents for larger intensities. */
  static std::string intensityTxt( const double fraction )
  {
    const double percent = 100.0*fraction;
    char buffer[32] = { '\0' };
    if( percent >= 10.0 )
      snprintf( buffer, sizeof(buffer), ", I=%.0f%%", percent );
    else
      snprintf( buffer, sizeof(buffer), ", I=%.2g%%", percent );
    return buffer;
  }//std::string intensityTxt( const double fraction )
  
  
  std::string nuclideDesc( const SandiaDecay::Nuclide *nuc,
                           const SandiaDecay::Transition *transition,
                           const SandiaDecay::RadParticle *particle,
                           const PeakDef::SourceGammaType type )
  {
    // For annihilation, `particle` is the positron (if there is only one in the chain), or null
    const bool is_annih = (type == PeakDef::AnnihilationGamma);
    if( !nuc || (!particle && !is_annih) )
      return "---";
    
    const double energy = is_annih ? 510.9989 : particle->energy;

    const ReferenceLineInfo *refline = nullptr;

    for( const auto &d : m_displayed )
    {
      if( nuc == d->m_nuclide )
      {
        refline = d.get();
      }else
      {
        
        for( const ReferenceLineInfo::RefLine &b : d->m_ref_lines )
        {
          if( nuc == b.m_parent_nuclide )
          {
            refline = d.get();
            break;
          }
        }//for( const ReferenceLineInfo::RefLine &b : d->m_ref_lines )
      }//if ( nuc matches ) / else
      
      if( refline )
        break;
    }//for( const auto &d : m_displayed )
    
    double intensity = 0.0;
    if( refline )
    {
      for( const ReferenceLineInfo::RefLine &line : refline->m_ref_lines )
      {
        if( fabs(line.m_energy - energy) >= 0.01 )
          continue;
        
        // We are only interested i ngammas and x-rays
        switch( line.m_particle_type )
        {
          case ReferenceLineInfo::RefLine::Particle::Alpha:
          case ReferenceLineInfo::RefLine::Particle::Beta:
            continue;
            break;
            
          case ReferenceLineInfo::RefLine::Particle::Gamma:
          case ReferenceLineInfo::RefLine::Particle::Xray:
            break;
        }//switch( line.m_particle_type )
        
        // I guess we *could* be interested in Rel. Eff. line of sum or escape peaks,
        //  but for the moment, we'll just use normal gammas and x-rays
        switch( line.m_source_type )
        {
          case ReferenceLineInfo::RefLine::RefGammaType::Normal:
          case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
            break;
            
          case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
          case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
          case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
          case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
            continue;
            break;
        }//switch( line.m_source_type )
        
        intensity += line.m_decay_intensity;
      }//for( loop over ref line particles )
    }else
    {
      const double activity = 1.0E-3*SandiaDecay::curie;
      const double age = PeakDef::defaultDecayTime( nuc );
      
      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nuc, activity, age );
      const auto gammas = mix.gammas(0.0, SandiaDecay::NuclideMixture::OrderByEnergy, true );
      for( const auto &g : gammas )
      {
        if( fabs(g.energy - energy) < 0.01 )
          intensity += g.numPerSecond;
      }
      intensity /= activity;
    }//if( source is a reference line ) / else
    
    return nuclideLineLabel( nuc, transition, energy, type ) + intensityTxt( intensity );
  }//std::string nuclideDesc(...)
  
  
  std::string xrayDesc( const SandiaDecay::Element *el, const float energy )
  {
    if( !el )
      return "---";
    
    const SandiaDecay::EnergyIntensityPair *xrayIntensity = PeakDef::findNearestXray(el, energy);
    
    char buffer[256] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%s %.1f keV xray", el->symbol.c_str(), energy );
    
    if( xrayIntensity && fabs(xrayIntensity->energy - energy) < 0.1 )
      return buffer + intensityTxt( xrayIntensity->intensity );
    
    return buffer;
  }//std::string xrayDesc( const SandiaDecay::Element *el )
  
  
  std::string reactionDesc( const ReactionGamma::Reaction *rctn,
                            const float energy,
                            const PeakDef::SourceGammaType type )
  {
    if( !rctn )
      return "---";
    
    const char *gamtype = "";
    switch( type )
    {
      case PeakDef::NormalGamma: case PeakDef::XrayGamma:    break;
      case PeakDef::AnnihilationGamma: gamtype = " Annih."; break;
      case PeakDef::DoubleEscapeGamma: gamtype = " D.E.";   break;
      case PeakDef::SingleEscapeGamma: gamtype = " S.E.";   break;
      case PeakDef::SumPeak:           gamtype = " sum";    break;
    }//switch( displayPeak->sourceGammaType() )
    
    
    char buffer[256] = { '\0' };
    
    // If the data has no yield for the line(s) at this energy, no intensity is given
    bool yield_known = false;
    double intensity = 0.0;
    for( const auto &g : rctn->gammas )
    {
      if( (fabs(g.energy - energy) < 0.1) && g.yield_known() )
      {
        yield_known = true;
        intensity += g.abundance;
      }
    }
    
    snprintf( buffer, sizeof(buffer), "%s %.1f keV%s", rctn->name().c_str(), energy, gamtype );
    
    return buffer + (yield_known ? intensityTxt( intensity ) : std::string());
  }//std::string reactionDesc(...)
  
  
  std::string makeSourceDesciption( const shared_ptr<PeakDef> &p )
  {
    
    if( !p )
      return "---";

    // As the sum-peak grammar reads it back (PeakDef::sumPeakFromUserInput)
    if( p->isSumPeak() )
    {
      const std::array<float,2> e = p->sumPeakEnergies();
      char buffer[128];
      snprintf( buffer, sizeof(buffer), "%s%s %.2f+%.2f keV", p->sourceName().c_str(),
                p->sourceName().empty() ? "Sum" : " sum", e[0], e[1] );
      return buffer;
    }//if( p->isSumPeak() )
    
    if( p->parentNuclide()
       && (p->decayParticle() || (p->sourceGammaType() == PeakDef::AnnihilationGamma)) )
    {
      return nuclideDesc( p->parentNuclide(), p->nuclearTransition(), p->decayParticle(), p->sourceGammaType() );
    }else if( p->xrayElement() )
    {
      return xrayDesc( p->xrayElement(), p->xrayEnergy() );
    }else if( p->reaction() )
    {
      return reactionDesc( p->reaction(), p->reactionEnergy(), p->sourceGammaType() );
    }
    
    return "---";
  }//std::string makeSourceDesciption( const shared_ptr<PeakDef> &p )


  /** Returns what assigning a peak to \p line would set; the line must be a gamma or x-ray, and not
   a sum line, as a peak cant be assigned to those.
   */
  static SourceChoice sourceChoiceFromRefLine( const ReferenceLineInfo &ref,
                                               const ReferenceLineInfo::RefLine &line )
  {
    const bool is_xray = (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray);
    assert( is_xray || (line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Gamma) );

    SourceChoice choice;
    choice.energy = line.m_energy;

    switch( line.m_source_type )
    {
      case ReferenceLineInfo::RefLine::RefGammaType::Normal:
        choice.type = is_xray ? PeakDef::XrayGamma : PeakDef::NormalGamma;
        break;

      case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
        choice.type = PeakDef::AnnihilationGamma;
        break;

      // Escape lines are at the escape energy, but peaks are assigned the full-energy gamma
      case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
        choice.type = PeakDef::SingleEscapeGamma;
        choice.energy += 510.9989;
        break;

      case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
        choice.type = PeakDef::DoubleEscapeGamma;
        choice.energy += 2.0*510.9989;
        break;

      case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
      case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
        assert( 0 );
        break;
    }//switch( line.m_source_type )

    if( line.m_parent_nuclide )
    {
      choice.nuclide = line.m_parent_nuclide;
      choice.transition = line.m_transition;

      // Background lines dont record their transition, so look it up to know what emits the line
      //  (there can be thousands of background lines, so we scan the chain directly, rather than
      //  use the much slower PeakDef::findNearestPhotopeak).
      if( !choice.transition && (choice.type != PeakDef::AnnihilationGamma) )
      {
        const SandiaDecay::ProductType wanted_type = is_xray ? SandiaDecay::XrayParticle
                                                             : SandiaDecay::GammaParticle;
        double best_diff = 0.1, best_energy = choice.energy; //Background line energies may be rounded a little
        for( const SandiaDecay::Nuclide *desc : choice.nuclide->descendants() )
        {
          for( const SandiaDecay::Transition *trans : desc->decaysToChildren )
          {
            for( const SandiaDecay::RadParticle &particle : trans->products )
            {
              const double diff = fabs( particle.energy - choice.energy );
              if( (particle.type == wanted_type) && (diff < best_diff) )
              {
                best_diff = diff;
                best_energy = particle.energy;
                choice.transition = trans;
              }
            }//for( loop over transition products )
          }//for( loop over decays of descendant )
        }//for( loop over descendants )

        choice.energy = best_energy;
      }//if( !choice.transition )

      choice.label = nuclideLineLabel( choice.nuclide, choice.transition, choice.energy, choice.type );
      return choice;
    }//if( line.m_parent_nuclide )

    string label = ref.m_input.m_input_txt;
    if( line.m_element )
    {
      choice.element = line.m_element;
      label = line.m_element->symbol;
    }else if( line.m_reaction )
    {
      choice.reaction = line.m_reaction;

      //We wont set label to reaction, because the user may have input an element, but this
      //  particular line might be an isotope of the element.
      if( SpecUtils::icontains(label, "background") )
        label = line.m_reaction->name();
    }

    char buffer[128] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%s %.1f keV", label.c_str(), line.m_energy );
    choice.label = buffer;

    return choice;
  }//SourceChoice sourceChoiceFromRefLine(...)


  /** Assigns \p choice as the source of \p peak, including which descendant emits the photon. */
  static PeakModel::SetGammaSource assignSource( PeakDef &peak, const SourceChoice &choice )
  {
    if( choice.element )
      return PeakModel::setXray( peak, choice.element, choice.energy );

    if( choice.reaction )
    {
      // We set the reaction directly, as `PeakModel::setReaction` looks it up by name, which is
      //  element-level (ex., "O(a,n)"), so could give a different isotopes reaction.
      const bool same_rctn = ((peak.reaction() == choice.reaction)
                              && (peak.sourceGammaType() == choice.type)
                              && (fabs(peak.reactionEnergy() - choice.energy) < 0.1));
      
      // PeakDef::setReaction throws for AnnihilationGamma; reaction lines shouldnt ever be this
      assert( choice.type != PeakDef::AnnihilationGamma );
      const PeakDef::SourceGammaType type = (choice.type == PeakDef::AnnihilationGamma)
                                             ? PeakDef::NormalGamma : choice.type;
      peak.setReaction( choice.reaction, static_cast<float>(choice.energy), type );
      
      return same_rctn ? PeakModel::SetGammaSource::NoSourceChange : PeakModel::SetGammaSource::SourceChange;
    }//if( choice.reaction )

    if( !choice.nuclide )
      return PeakModel::setNuclideXrayReaction( peak, choice.label, 0.0 );

    const PeakModel::SetGammaSource result
                    = PeakModel::setNuclide( peak, choice.type, choice.nuclide, choice.energy, 0.0 );

    // `setNuclide` uses the chains line nearest in energy, which may be from a different
    //  descendant than the user selected (ex., same energy x-rays), so pin the transition.
    const SandiaDecay::Transition * const trans = choice.transition;
    if( trans
       && (peak.parentNuclide() == choice.nuclide)
       && (peak.nuclearTransition() != trans)
       && (peak.sourceGammaType() != PeakDef::AnnihilationGamma) )
    {
      const SandiaDecay::ProductType wanted_type = (choice.type == PeakDef::XrayGamma)
                                                    ? SandiaDecay::XrayParticle
                                                    : SandiaDecay::GammaParticle;
      for( size_t index = 0; index < trans->products.size(); ++index )
      {
        const SandiaDecay::RadParticle &particle = trans->products[index];
        if( (particle.type == wanted_type) && (fabs(particle.energy - choice.energy) < 0.001) )
        {
          // Keep S.E. or D.E., but otherwise make the type agree with the particle we pinned
          PeakDef::SourceGammaType type = peak.sourceGammaType();
          if( (type == PeakDef::NormalGamma) || (type == PeakDef::XrayGamma) )
            type = (wanted_type == SandiaDecay::XrayParticle) ? PeakDef::XrayGamma : PeakDef::NormalGamma;
          
          peak.setNuclearTransition( choice.nuclide, trans, static_cast<int>(index), type );
          break;
        }
      }//for( loop over transition products )
    }//if( setNuclide picked a different transition than selected )

    return result;
  }//PeakModel::SetGammaSource assignSource(...)


  void nucSelectChanged( const size_t i )
  {
    assert( i < m_dont_change_nuc_cbs.size() );
    assert( m_nuc_select_combos.size() == m_dont_change_nuc_cbs.size() );
    
    if( (i >= m_nuc_select_combos.size()) || (i >= m_dont_change_nuc_cbs.size()) )  //shouldnt ever happen, but JIC
      return;
    
    //shared_ptr<PeakDef> &oldpeak = m_old_to_new_peaks[i].first;
    shared_ptr<PeakDef> &newpeak = m_old_to_new_peaks[i].second;
    assert( newpeak );
    if( !newpeak )  //shouldnt ever happen!
      return;
    
    WComboBox *combo = m_nuc_select_combos[i];
    assert( combo );
    if( !combo ) //shouldnt ever happen!
      return;
    
    WCheckBox *cb = m_dont_change_nuc_cbs[i];
    const bool keepOriginal = (cb && cb->isChecked());
    
    if( keepOriginal )
    {
      
      
      switch( m_reason )
      {
        case PeakSelectorWindowReason::PeakSearch:
        case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
        case PeakSelectorWindowReason::PeaksFromCsvFile:
          newpeak->clearSources();
          break;
          
        case PeakSelectorWindowReason::NuclideId:
        {
          shared_ptr<PeakDef> &oldpeak = m_old_to_new_peaks[i].first;
          if( oldpeak )
            newpeak->inheritUserSelectedOptions( *oldpeak, false );
          break;
        }
      }//switch( m_reason )
      
      
      updatePreviewPlot(i);
      keepPeakChanged();
#if( USE_REL_ACT_TOOL )
      refreshRelEffChart();
#endif
      return;
    }//if( keepOriginal )
    
    
    const int index = combo->currentIndex();
    
    if( index <= 0 )
    {
      newpeak->clearSources();
      
      if( m_viewer->colorPeaksBasedOnReferenceLines() )
      {
        for( const auto &l : m_displayed )
        {
          if( l->m_input.m_color == newpeak->lineColor() )
            newpeak->setLineColor( WColor() );
        }//
      }//if( m_viewer->colorPeaksBasedOnReferenceLines() )
      
      updatePreviewPlot(i);
      keepPeakChanged();
#if( USE_REL_ACT_TOOL )
      refreshRelEffChart();
#endif
      return;
    }//if( no source )
    
    const vector<SourceChoice> &choices = m_nuc_select_choices[i];
    assert( static_cast<size_t>(index) < choices.size() );
    if( static_cast<size_t>(index) >= choices.size() ) //shouldnt ever happen
    {
      populateNuclideSelects();
      return;
    }

    const PeakModel::SetGammaSource result = assignSource( *newpeak, choices[index] );

    switch( result )
    {
      case PeakModel::SetGammaSource::NoSourceChange:
        //Shouldnt ever happen, but JIC...
        passMessage( "Trouble making change to nuclide - not applying, sorry!<br />"
                    "Please report error, including selected nuclides to interspec@sandia.gov", 2 );
        populateNuclideSelects();
        break;
        
      case PeakModel::SetGammaSource::FailedSourceChange:
        //Shouldnt ever happen, but JIC...
        passMessage( "Failed changing to nuclide - not applying, sorry!<br />"
                     "Please report error, including selected nuclides to interspec@sandia.gov", 2 );
        populateNuclideSelects();
        break;
        
      case PeakModel::SetGammaSource::SourceChange:
      case PeakModel::SetGammaSource::SourceAndUseChanged:
      {
        //Update color of peak
        if( m_viewer->colorPeaksBasedOnReferenceLines() )
        {
          const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
          
          for( const auto &l : m_displayed )
          {
            //A quick labmda to test if a peak nuclide matches a BackgroundLine
            //  nuclide.
            auto isBackgroundNuc = [&l,&newpeak,db]() -> bool {
              if( !newpeak->parentNuclide() || (l->m_source_type != ReferenceLineInfo::SourceType::Background) )
                return false;
              
              for( const ReferenceLineInfo::RefLine &b : l->m_ref_lines )
              {
                if( b.m_parent_nuclide && (b.m_parent_nuclide == newpeak->parentNuclide()) )
                  return true;
              }
              return false;
            };//isBackgroundNuc lambda
            
            
            if( m_viewer->colorPeaksBasedOnReferenceLines()
               && ((l->m_nuclide && (l->m_nuclide==newpeak->parentNuclide()))
               || (l->m_element && (l->m_element==newpeak->xrayElement()))
               || (newpeak->reaction() && l->m_reactions.count(newpeak->reaction()))
               || isBackgroundNuc()) )
            {
              newpeak->setLineColor( l->m_input.m_color );
            }
          }//for( const auto &l : m_displayed )
        }//if( we should set peak color based on reference lines )
        break;
      }//case: source change successful
    }//switch( result )
    
    updatePreviewPlot(i);
    keepPeakChanged();
#if( USE_REL_ACT_TOOL )
    refreshRelEffChart();
#endif
  }//void nucSelectChanged( const size_t i )
  
  
  void dontChangeNucCbChanged( const size_t i )
  {
    assert( i < m_dont_change_nuc_cbs.size() );
    assert( m_nuc_select_combos.size() == m_dont_change_nuc_cbs.size() );
    if( (i >= m_nuc_select_combos.size()) || (i >= m_dont_change_nuc_cbs.size()) )  //shouldnt ever happen, but JIC
      return;
    
    WComboBox *select = m_nuc_select_combos[i];
    WCheckBox *cb = m_dont_change_nuc_cbs[i];
    assert( select && cb );
    
    //We should only get here if select and cb are valid
    if( select && cb )
    {
      select->setEnabled( !cb->isChecked() );
      
      if( cb->isChecked() 
         && (i < m_old_to_new_peaks.size())
         && m_old_to_new_peaks[i].first 
         && !m_old_to_new_peaks[i].first->hasSourceGammaAssigned() )
      {
        select->setCurrentIndex( 0 );
      }//
    }//if( select && cb )
    
    nucSelectChanged( i );
  }//void dontChangeNucCbChanged( const size_t i )
  
  
  void populateNuclideSelects()
  {
    assert( m_old_to_new_peaks.size() == m_nuc_select_combos.size() );
    assert( m_old_to_new_peaks.size() == m_nuc_select_choices.size() );
    
    // The choices dont depend on the peak, or change while the dialog is showing, and there can be
    //  thousands of them (ex., background lines), so only build them once, and only if needed.
    bool any_selects = false;
    for( const WComboBox *combo : m_nuc_select_combos )
      any_selects = (any_selects || combo);
    
    vector<RefLineChoice> &ref_choices = m_ref_line_choices;
    const bool build_choices = (any_selects && ref_choices.empty());
    for( size_t ref_index = 0; build_choices && (ref_index < m_displayed.size()); ++ref_index )
    {
      const shared_ptr<const ReferenceLineInfo> &ref = m_displayed[ref_index];
      
      // Make sure we can assign the peak to the source type.
      switch( ref->m_source_type )
      {
        case ReferenceLineInfo::SourceType::Nuclide:
        case ReferenceLineInfo::SourceType::FluorescenceXray:
        case ReferenceLineInfo::SourceType::Reaction:
        case ReferenceLineInfo::SourceType::Background:
        case ReferenceLineInfo::SourceType::NuclideMixture:
        case ReferenceLineInfo::SourceType::OneOffSrcLines:
        case ReferenceLineInfo::SourceType::FissionRefLines:
          break;
        
        case ReferenceLineInfo::SourceType::CustomEnergy:
        case ReferenceLineInfo::SourceType::None:
          continue;
          break;
      }//switch( ref->m_source_type )
      
      for( const ReferenceLineInfo::RefLine &line : ref->m_ref_lines )
      {
        if( (line.m_particle_type != ReferenceLineInfo::RefLine::Particle::Gamma)
            && (line.m_particle_type != ReferenceLineInfo::RefLine::Particle::Xray) )
          continue;
        
        // A peak cant be assigned to a sum of gammas
        if( (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak)
           || (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak) )
          continue;
        
        RefLineChoice rc;
        rc.choice = sourceChoiceFromRefLine( *ref, line );
        rc.energy = line.m_energy;
        rc.is_background = (ref->m_source_type == ReferenceLineInfo::SourceType::Background);
        
        // If we are assigning from a nuclide, we should be pretty close, but OneOffSrcLines energies
        //  may not exactly match the decay data
        rc.allowed_diff = (ref->m_source_type == ReferenceLineInfo::SourceType::OneOffSrcLines) ? 0.05 : 0.001;
        
        const double intensity = line.m_decay_intensity; //Before DRF and Shielding
        rc.text = rc.choice.label + intensityTxt( intensity );
        
        ref_choices.push_back( std::move(rc) );
      }//for( const ReferenceLineInfo::RefLine &line : ref->m_ref_lines )
    }//for( loop over m_displayed )
    
    
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      if( !m_nuc_select_combos[i] )
        continue;
      
      vector<SourceChoice> &choices = m_nuc_select_choices[i];
      choices.assign( 1, SourceChoice{} ); // "No Source"
      m_nuc_select_combos[i]->clear();
      m_nuc_select_combos[i]->addItem( WString::tr("psd-no-source") );
      
      shared_ptr<PeakDef> &p = m_old_to_new_peaks[i].second;
      if( !p )
        continue;
      
      const double peakmean = p->mean();
      double energy = peakmean;
      
      if( p->xrayElement() || p->reaction() )
      {
        energy = p->gammaParticleEnergy();
      }else if( p->parentNuclide() )
      {
        // For annihilation, the decay particle (if any) is the positron, so use the 511 keV
        if( p->decayParticle() && (p->sourceGammaType() != PeakDef::AnnihilationGamma) )
          energy = p->decayParticle()->energy;  // Use this so the 511 or 1022 keV wont be subtracted off for S.E. or D.E.
        else
          energy = p->gammaParticleEnergy();    //Annihilation gammas make it here
      }
      
      
      
      
      //This string will store the description of what is currently assigned to
      //  the peak so we can make it the current selection.  We rank how well each
      //  line matches the peaks source, as there can be several lines at the same
      //  energy (ex, the S.E. and full-energy line, or from different descendants).
      string currentstr;
      int current_rank = 0;
      
      //We'll sort the select by distance away from current nuclide, or peak mean
      //  - will probably miss some weird edgecase, but what ever for the moment.
      //  Maps distance to {item text, index into `ref_choices`}.
      map<double,map<string,size_t>> distToChoices;
      for( size_t index = 0; index < ref_choices.size(); ++index )
      {
        const RefLineChoice &rc = ref_choices[index];
        const SourceChoice &c = rc.choice;
        
        const double diff_from_mean = fabs( rc.energy - peakmean );
        const double diff_from_assigned = fabs( c.energy - energy );
        
        const bool same_source = ((c.nuclide && (c.nuclide == p->parentNuclide()))
                                  || (c.element && (c.element == p->xrayElement()))
                                  || (c.reaction && (c.reaction == p->reaction())));
        
        int rank = 0;
        if( same_source && (diff_from_assigned < rc.allowed_diff) )
        {
          rank = 2 + ((c.type == p->sourceGammaType()) ? 2 : 0)
                   + ((c.transition && (c.transition == p->nuclearTransition())) ? 1 : 0);
        }else if( rc.is_background && p->hasSourceGammaAssigned() && (diff_from_assigned < 0.1) )
        {
          rank = 1;
        }
        
        if( rank > current_rank )
        {
          current_rank = rank;
          currentstr = rc.text;
        }
        
        //Use the minimum of distance between the reference line and either
        //  the peak mean, or currently assigned source, to sort select
        //  contents by.
        const double diff = min( diff_from_mean, diff_from_assigned );
        
        distToChoices[diff].emplace( rc.text, index );
      }//for( size_t index = 0; index < ref_choices.size(); ++index )
      
      int currentitem = -1;

      // A peak assigned as an escape peak, when the escape lines arent displayed, would otherwise
      //  show the full-energy line as selected (and become it, if re-selected); so we'll list the
      //  actual assignment first.
      const bool is_escape = ((p->sourceGammaType() == PeakDef::SingleEscapeGamma)
                              || (p->sourceGammaType() == PeakDef::DoubleEscapeGamma));
      // Likewise a sum peak: there is no sum choice among the lines, so list its assignment (which
      //  `assignSource` sets back through the sum-peak grammar), else accepting would clear it.
      if( p->isSumPeak() )
      {
        SourceChoice assigned;
        assigned.type = PeakDef::SumPeak;
        assigned.energy = p->gammaParticleEnergy();
        assigned.label = makeSourceDesciption( p );

        m_nuc_select_combos[i]->addItem( assigned.label );
        choices.push_back( assigned );
        currentitem = m_nuc_select_combos[i]->count() - 1;
        currentstr.clear();
      }//if( p->isSumPeak() )

      if( is_escape && (current_rank < 4)
         && ((p->parentNuclide() && p->decayParticle()) || p->reaction()) )
      {
        SourceChoice assigned;
        assigned.type = p->sourceGammaType();
        assigned.nuclide = p->parentNuclide();
        assigned.transition = p->nuclearTransition();
        assigned.reaction = assigned.nuclide ? nullptr : p->reaction();
        assigned.energy = assigned.nuclide ? p->decayParticle()->energy : p->reactionEnergy();

        m_nuc_select_combos[i]->addItem( makeSourceDesciption( p ) );
        choices.push_back( assigned );
        currentitem = m_nuc_select_combos[i]->count() - 1;
        currentstr.clear();
      }//if( peak is an escape peak, without a matching reference line )

      size_t nitems = 0;
      const double fwhm = p->gausPeak() ? p->fwhm() : 0.25*p->roiWidth();
      for( auto iter = begin(distToChoices); iter != end(distToChoices); ++iter )
      {
        const double energydiff = iter->first;
        //Put at most 30 items into the select, or if we have 15 items, keep
        //  from wandering >5 FWHM from both the current assigned value and peak
        //  mean
        if( (nitems > 30) || (nitems > 15 && energydiff > 5*fwhm) )
          break;
        
        ++nitems;
        for( const auto &s : iter->second )
        {
          m_nuc_select_combos[i]->addItem( s.first );
          choices.push_back( ref_choices[s.second].choice );
          if( s.first == currentstr )
            currentitem = m_nuc_select_combos[i]->count() - 1;
        }
      }//for( auto iter = begin(distToChoices); iter != end(distToChoices); ++iter )
      
      assert( choices.size() == static_cast<size_t>(m_nuc_select_combos[i]->count()) );
      
      m_nuc_select_combos[i]->setCurrentIndex( std::max(0, currentitem) );
    }//for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
  }//void populateNuclideSelects()
  
  
  void cancelOperation()
  {
    m_cancelOperation = true;
    
    hide();
  }//void cancelOperation()
  
  
  void doFinish()
  {
    assert( m_old_to_new_peaks.size() == m_keep_peak_cbs.size() );
    assert( m_old_to_new_peaks.size() == m_nuc_select_combos.size() );
    
    for( size_t i = 0; i < m_old_to_new_peaks.size(); ++i )
    {
      if( m_dont_change_nuc_cbs[i] && m_dont_change_nuc_cbs[i]->isChecked() )
      {
        if( m_old_to_new_peaks[i].first )
        {
          switch( m_reason )
          {
            case PeakSelectorWindowReason::NuclideId:
            case PeakSelectorWindowReason::PeakSearch:
              *m_old_to_new_peaks[i].second = *m_old_to_new_peaks[i].first;
            break;
            
            case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
            case PeakSelectorWindowReason::PeaksFromCsvFile:
              m_old_to_new_peaks[i].second->inheritUserSelectedOptions( *m_old_to_new_peaks[i].first, false );
            break;
          }//switch( m_reason )
        }else
        {
          m_old_to_new_peaks[i].second->clearSources();
          m_old_to_new_peaks[i].second->setLineColor( WColor() );
        }
      }else if( m_nuc_select_combos[i] && (m_nuc_select_combos[i]->currentIndex()<=0)
          && m_old_to_new_peaks[i].second && !m_table->rowAt(static_cast<int>(i+1))->isHidden() )
      {
        m_old_to_new_peaks[i].second->clearSources();
        m_old_to_new_peaks[i].second->setLineColor( WColor() );
      }
      
      if( m_keep_peak_cbs[i] && !m_keep_peak_cbs[i]->isChecked() )
      {
        m_old_to_new_peaks[i].second.reset();
        if( m_reason == PeakSelectorWindowReason::PeaksFromCsvFile )
          m_old_to_new_peaks[i].first.reset();
      }
    }//for( size_t i = 0; i < peaks.size(); ++i )
    
    // The PeakModel is left untouched while the dialog is open; on cancel we have nothing
    //  to commit (originals are still installed), on accept we install the user-edited
    //  vector and register the undo step against those same edited peaks.
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    if( peakModel && !m_cancelOperation )
    {
      vector<PeakDef> final_peaks;
      for( const std::pair<std::shared_ptr<PeakDef>,std::shared_ptr<PeakDef>> &i : m_old_to_new_peaks )
      {
        switch( m_reason )
        {
          case PeakSelectorWindowReason::NuclideId:
          case PeakSelectorWindowReason::PeakSearch:
            if( i.second )
              final_peaks.push_back( *i.second );
            else if( i.first )
              final_peaks.push_back( *i.first );
          break;

          case PeakSelectorWindowReason::PeaksFromPreviousSpectrum:
            if( i.second )
              final_peaks.push_back( *i.second );
          break;

          case PeakSelectorWindowReason::PeaksFromCsvFile:
            if( i.first )
              final_peaks.push_back( *i.first );
            else if( i.second )
              final_peaks.push_back( *i.second );
          break;
        }//switch( m_reason )
      }//for( const auto &i : m_old_to_new_peaks )

      peakModel->setPeaks( final_peaks );

      UndoRedoManager * const undoManager = m_viewer->undoRedoManager();
      if( undoManager )
      {
        InterSpec * const viewer = m_viewer;
        const std::vector<PeakDef> orig_peaks = m_orig_peaks;
        const std::vector<PeakDef> accepted_peaks = final_peaks;

        auto undo = [viewer, orig_peaks](){
          const std::shared_ptr<PeakModel> pmodel = viewer->peakModel();
          if( pmodel )
            pmodel->setPeaks( orig_peaks );
        };
        auto redo = [viewer, accepted_peaks](){
          const std::shared_ptr<PeakModel> pmodel = viewer->peakModel();
          if( pmodel )
            pmodel->setPeaks( accepted_peaks );
        };

        undoManager->addUndoRedoStep( undo, redo, "Accept automated peak search." );
      }//if( undoManager )
    }//if( peakModel && !m_cancelOperation )

    AuxWindow::deleteAuxWindow( this );
  }//void doFinish()
  
};//class PeakSelectorWindow


  
  
  
//setPeaksFromSearch(): sets the peak model peaks to those passed in; should
//  be called from main event loop thread.  'guiupdater' is intended to be a
//  function that will close the waiting dialog, if it still exists.
//  If 'data' does not match the currently displayed histogram (by pointer
//  comparison), then peaks will not be updated.
void set_peaks_from_search( InterSpec *viewer,
                            vector<ReferenceLineInfo> displayed,
                            std::shared_ptr<std::vector<std::shared_ptr<const PeakDef> > > peaks,
                            std::shared_ptr<const SpecUtils::Measurement> originaldata,
                            std::vector<PeakDef> originalPeaks )
{
  if( !viewer )
    return;

  viewer->useMessageResourceBundle( "PeakSearchGuiUtils" );

  auto currentdata = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );

  if( (currentdata != originaldata) || !peaks )
  {
    passMessage( WString::tr("psgu-peaks-not-updated-no-change-msg"), WarningWidget::WarningMsgHigh );
    viewer->automatedPeakSearchCompleted();
    return;
  }


  vector<std::shared_ptr<const PeakDef> > filtered_peaks;
  for( size_t i = 0; i < peaks->size(); ++i )
  {
    const std::shared_ptr<const PeakDef> p = (*peaks)[i];
    if( !p->gausPeak() || ((fabs(p->mean()) > 0.1) && (fabs(p->amplitude()) > 0.1)) )
      filtered_peaks.push_back( p );
  }

  viewer->automatedPeakSearchCompleted();

  passMessage( WString::tr("psgu-peaks-updated-msg"), WarningWidget::WarningMsgInfo );

  // The PeakModel is intentionally not modified here; PeakSelectorWindow commits the
  //  user-accepted peaks (or no-op on cancel) in its doFinish().  The mobile bypass that
  //  used to immediately apply peaks has been removed so mobile and desktop both go
  //  through the review dialog.

  vector<PeakDef> result_peaks;
  for( const std::shared_ptr<const PeakDef> &p : filtered_peaks )
    result_peaks.push_back( *p );

  AuxWindow::make<PeakSelectorWindow>( viewer, PeakSelectorWindowReason::PeakSearch, originalPeaks,
                          originaldata, result_peaks, displayed );

  wApp->triggerUpdate();
}//void set_peaks_from_search( const vector<PeakDef> &peaks )
}//namespace



namespace PeakSearchGuiUtils
{
  /* Setups a static, fixed chart for display.
   
   You must either put the result into the widget hierarchy, or delete it.
   */
  SpectrumChart *createFixedSpectrumDisplay( std::shared_ptr<const SpecUtils::Measurement> inmeas,
                            std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef> > > peaks,
                            const std::vector<std::shared_ptr<const ReferenceLineInfo>> &displayed,
                            double lowx, double upperx,
                            const int width, const int height,
                            std::shared_ptr<const ColorTheme> theme )
  {
    if( !inmeas )
      return nullptr;
    
    const std::shared_ptr<const SpecUtils::Measurement> &meas = inmeas;
    
    std::unique_ptr<SpectrumChart> chart( new SpectrumChart() );
    chart->setWidth( width );
    chart->setHeight( height );
    auto dataModel = std::make_shared<SpectrumDataModel>();

    chart->setModel( dataModel );
    chart->setPeaks( peaks );

    dataModel->setDataHistogram( meas );

    {
      const vector<Chart::WDataSeries> rawSeries = dataModel->suggestDataSeries();
      vector<std::unique_ptr<Chart::WDataSeries>> series;
      for( const Chart::WDataSeries &s : rawSeries )
        series.push_back( std::make_unique<Chart::WDataSeries>(s) );
      chart->setSeries( std::move(series) );
    }
    
    //chart.enableLegend( true );
    
    chart->axis(Chart::Axis::Y).setScale( Chart::AxisScale::Log );
    
    for( size_t i = displayed.size(); i > 1; --i )
    {
      chart->setReferncePhotoPeakLines( *displayed[i-1] );
      chart->persistCurrentReferncePhotoPeakLines();
    }
    if( !displayed.empty() )
      chart->setReferncePhotoPeakLines( *displayed[0] );
    
    
    if( meas && (fabs(upperx-lowx) < 0.000001) )
    {
      const size_t nchannel = meas->num_gamma_channels();
      lowx = meas->gamma_channel_lower( 0 );
      upperx = meas->gamma_channel_upper( nchannel - 1 );
    }//if( lowx == upperx )
    
    chart->setXAxisRange( lowx, upperx );
    
    const int plotAreaWidth = width 
                              - chart->plotAreaPadding(Wt::Side::Left)
                              - chart->plotAreaPadding(Wt::Side::Right);
    dataModel->setRebinFactor( SpectrumChart::displayRebinFactor( meas, lowx, upperx, plotAreaWidth ) );
    
    chart->setAutoYAxisRange();
    
    if( theme )
    {
      dataModel->setForegroundSpectrumColor( theme->foregroundLine );
      dataModel->setBackgroundSpectrumColor( theme->backgroundLine );
      dataModel->setSecondarySpectrumColor( theme->secondaryLine );
      {
        const vector<Chart::WDataSeries> rawSeries = dataModel->suggestDataSeries();
        vector<std::unique_ptr<Chart::WDataSeries>> series;
        for( const Chart::WDataSeries &s : rawSeries )
          series.push_back( std::make_unique<Chart::WDataSeries>(s) );
        chart->setSeries( std::move(series) );
      }
      
      chart->setDefaultPeakColor( theme->defaultPeakLine );
      
      chart->setAxisLineColor( theme->spectrumAxisLines );
      chart->setChartMarginColor( theme->spectrumChartMargins );
      chart->setChartBackgroundColor( theme->spectrumChartBackground );
      chart->setTextColor( theme->spectrumChartText );
    }//if( theme )
    
  
    return chart.release();
  }//createFixedSpectrumDisplay(...)
  
  
  std::shared_ptr<WSvgImage> renderChartToSvg( std::shared_ptr<const SpecUtils::Measurement> inmeas,
                                              std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef> > > peaks,
                                              const std::vector<std::shared_ptr<const ReferenceLineInfo>> &displayed,
                                              double lowx, double upperx,
                                              const int width, const int height,
                                              std::shared_ptr<const ColorTheme> theme,
                                              const bool compact )
  {
    SpectrumChart *chart = createFixedSpectrumDisplay( inmeas, peaks, displayed, lowx, upperx,
                              width, height, theme );
    if( !chart )
      return nullptr;
    
    unique_ptr<SpectrumChart> chart_holder(chart);
    
    if( compact )
    {
      chart->axis(Chart::Axis::X).setTitle("");
      chart->axis(Chart::Axis::Y).setTitle("");
      //chart->setLeftYAxisPadding(double width, <#double height#>)
      chart->setPlotAreaPadding( 35, Wt::Side::Left );
      chart->setPlotAreaPadding( 16, Wt::Side::Bottom );
      chart->setPlotAreaPadding( 0, Wt::Side::Right );
      chart->setPlotAreaPadding( 0, Wt::Side::Top );
      
      WFont labelFont;
      labelFont.setSize(8);
      chart->axis(Chart::Axis::X).setLabelFont( labelFont );

      if( width < 125 ) //125 px arbitrarily chosen as widest to not show y-axis numbers
      {
        chart->setPlotAreaPadding( 6, Wt::Side::Left );
        labelFont.setSize(1);
        chart->axis(Chart::Axis::Y).setLabelFont( labelFont );
        chart->axis(Chart::Axis::Y).setTextPen( WPen( WColor(0,0,0,0) ) );
      }else
      {
        chart->axis(Chart::Axis::Y).setLabelFont( labelFont );
      }
    }//if( compact )
    
    shared_ptr<Wt::WSvgImage> img = make_shared<WSvgImage>( width, height );
    
    WPainter p( img.get() );
    chart->paint( p );
    p.end();
    
    return img;
  }//renderChartToSvg(...)
  
  
bool is_from_other_detector( InterSpec *interspec, const SpecUtils::SpectrumType type )
{
  const shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecMeas> meas = interspec->measurment( type );
  if( !meas || !foreground || (meas == foreground) )
    return false;

  if( !meas->instrument_id().empty() && (meas->instrument_id() == foreground->instrument_id()) )
    return false;

  if( meas->detector_type() != SpecUtils::DetectorType::Unknown )
    return (meas->detector_type() != foreground->detector_type());

  if( !meas->manufacturer().empty() && (meas->manufacturer() == foreground->manufacturer())
     && (meas->instrument_model() == foreground->instrument_model()) )
    return false;

  const auto differ = []( const string &lhs, const string &rhs ) -> bool {
    return !lhs.empty() && !rhs.empty() && (lhs != rhs);
  };
  return differ( meas->instrument_id(), foreground->instrument_id() )
         || differ( meas->manufacturer(), foreground->manufacturer() )
         || differ( meas->instrument_model(), foreground->instrument_model() );
}//is_from_other_detector(...)


namespace
{
  /** The peak-fit preferences for the detector a displayed spectrum is from: its own, else those of its detector response, else the defaults
   for the detector; with the type of detector found from the spectrum if they do not give it. */
  shared_ptr<const PeakFitDetPrefs> own_peak_fit_prefs( InterSpec *interspec, const SpecUtils::SpectrumType type )
  {
    const shared_ptr<const SpecMeas> meas = interspec->measurment( type );
    if( !meas )
      return nullptr;

    shared_ptr<const PeakFitDetPrefs> prefs = meas->peakFitDetPrefs();
    if( !prefs && meas->detector() )
      prefs = meas->detector()->peakFitDetPrefs();
    if( !prefs )
      prefs = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( meas->detector_type() ),
                                                       meas->manufacturer(), meas->instrument_model() );
    return PeakFitUtils::prefs_with_effective_det_type( prefs, interspec->displayedHistogram( type ), meas );
  }//own_peak_fit_prefs(...)
}//namespace


bool is_from_other_detector_kind( InterSpec *interspec, const SpecUtils::SpectrumType type )
{
  using PeakFitUtils::CoarseResolutionType;

  if( !is_from_other_detector( interspec, type ) )
    return false;

  const CoarseResolutionType kind = own_peak_fit_prefs( interspec, type )->m_det_type;
  const CoarseResolutionType fore_kind = own_peak_fit_prefs( interspec, SpecUtils::SpectrumType::Foreground )->m_det_type;

  // The type may only say roughly what the detector is, so compare what each could be
  const auto possible_kinds = []( const CoarseResolutionType det_type ) -> unsigned int {
    switch( det_type )
    {
      case CoarseResolutionType::Low:         return 0x01;
      case CoarseResolutionType::LaBr:        return 0x02;
      case CoarseResolutionType::CZT:         return 0x04;
      case CoarseResolutionType::MedRes:      return (0x02 | 0x04);
      case CoarseResolutionType::LowOrMedRes: return (0x01 | 0x02 | 0x04);
      case CoarseResolutionType::High:        return 0x08;
      case CoarseResolutionType::Unknown:     break;
    }//switch( det_type )
    return (0x01 | 0x02 | 0x04 | 0x08);
  };//possible_kinds

  return !(possible_kinds( kind ) & possible_kinds( fore_kind ));
}//is_from_other_detector_kind(...)


shared_ptr<const PeakFitDetPrefs> displayed_peak_fit_prefs( InterSpec *interspec, const SpecUtils::SpectrumType type )
{
  const shared_ptr<const SpecMeas> meas = interspec->measurment( type );
  const shared_ptr<const PeakFitDetPrefs> prefs = meas ? meas->peakFitDetPrefs() : nullptr;
  if( prefs || (type == SpecUtils::SpectrumType::Foreground) )
    return prefs;

  const shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const PeakFitDetPrefs> fore_prefs = foreground ? foreground->peakFitDetPrefs() : nullptr;
  if( !is_from_other_detector_kind( interspec, type ) )
    return fore_prefs;

  const shared_ptr<PeakFitDetPrefs> own_prefs = make_shared<PeakFitDetPrefs>( *own_peak_fit_prefs( interspec, type ) );
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  // This is a choice of the user, and not for a detector
  own_prefs->m_legacy_roi_rules = PeakFitDetPrefs::legacy_roi_rules( fore_prefs );
#endif
  return own_prefs;
}//displayed_peak_fit_prefs(...)


void fit_peak_from_double_click( InterSpec *interspec, const double x, const double pixPerKeV,
                                shared_ptr<const DetectorPeakResponse> det,
                                std::string ref_line_name,
                                const SpecUtils::SpectrumType spec_type )
{
  const std::shared_ptr<PeakModel> pmodel = interspec ? interspec->peakModel() : nullptr;
  assert( pmodel );
  if( !pmodel )
    return;

  shared_ptr<const SpecUtils::Measurement> data = interspec->displayedHistogram(spec_type);
  if( !data )
    return;

  // Get the appropriate SpecMeas and sample numbers for the spectrum type
  shared_ptr<SpecMeas> meas = interspec->measurment( spec_type );
  const std::set<int> sample_nums = interspec->displayedSamples( spec_type );

  const shared_ptr<const PeakFitDetPrefs> fitPrefs = displayed_peak_fit_prefs( interspec, spec_type );
  if( is_from_other_detector_kind( interspec, spec_type ) )
    det = meas ? meas->detector() : nullptr;

  assert( fitPrefs );
  // searchForPeakFromUser (and the routines it calls) consult fitPrefs->m_det_type via
  // PeakFitUtils::effective_det_type, which falls back to a synchronous candidate-peak FWHM
  // classification when m_det_type is Unknown — this is primarily useful right after a spectrum is
  // loaded, and the more expensive check hasnt completed yet.

  vector<shared_ptr<const PeakDef>> origPeaks, nearbyOrigPeaks;

  // Get peaks from the appropriate SpecMeas for the given spectrum type
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> orig_peaks = meas ? meas->peaks(sample_nums) : nullptr;
  if( orig_peaks )
  {
    for( const std::shared_ptr<const PeakDef> &p : *orig_peaks )
    {
      origPeaks.push_back( p );

      if( ((x >= p->lowerX()) && (x <= p->upperX())) || (p->gausPeak() && (fabs(x - p->mean()) < 3.0*p->fwhm())) )
        nearbyOrigPeaks.push_back( p );

      //Avoid fitting a peak in the same area a data defined peak is.
      if( !p->gausPeak() && (x >= p->lowerX()) && (x <= p->upperX()) )
        return;
    }
  }//if( orig_peaks )

  shared_ptr<const deque<shared_ptr<const PeakDef>>> auto_peaks = meas ? meas->automatedSearchPeaks(sample_nums) : nullptr;

  // Get an estimated peak FWHM

  pair< PeakShrdVec, PeakShrdVec > foundPeaks;
  foundPeaks = searchForPeakFromUser( x, pixPerKeV, data, origPeaks, det, auto_peaks, fitPrefs );

  if( foundPeaks.first.empty()
      || foundPeaks.second.size() >= foundPeaks.first.size() )
  {
    char msg[256];
    snprintf( msg, sizeof(msg), "Couldn't find peak a peak near %.1f keV", x );
    passMessage( msg, 0 );
    return;
  }//if( foundPeaks.first.empty() )
  
  
  //We want to add all of the previously found peaks back into the model, before
  //  adding the new peak.
  vector<shared_ptr<const PeakDef>> peakstoadd( foundPeaks.first.begin(), foundPeaks.first.end() );
  vector<shared_ptr<const PeakDef>> existingpeaks( foundPeaks.second.begin(), foundPeaks.second.end() );
  
  // For ROIs that will now have multiple peaks, we need to match up the previous peak(s) with the new peaks.
  // We know that the newly added peak wont have a source associated with it.
  // We will remove peaks from `peakstoadd`, and put them into `replacement_peaks`.
  vector<shared_ptr<const PeakDef>> replacement_peaks;

  
  //First add all the new peaks that have a nuclide/reaction/xray associated
  //  with them, since we know they are existing peaks
  for( const PeakModel::PeakShrdPtr &p : foundPeaks.first ) //note, not looping over `peakstoadd`, as we are modifying that vector.
  {
    if( p->parentNuclide() || p->reaction() || p->xrayElement() )
    {
      //find nearest previously existing peak, and add new peak, while removing
      //  old one from existingpeaks
      int nearest = -1;
      double smallesdist = DBL_MAX;
      for( size_t i = 0; i < existingpeaks.size(); ++i )
      {
        const PeakModel::PeakShrdPtr &prev = existingpeaks[i];
        if( prev->parentNuclide() != p->parentNuclide() )
          continue;
        if( prev->reaction() != p->reaction() )
          continue;
        if( prev->xrayElement() != p->xrayElement() )
          continue;
        
        const double thisdif = fabs(p->mean() - prev->mean());
        if( thisdif < smallesdist )
        {
          nearest = static_cast<int>( i );
          smallesdist = thisdif;
        }
      }
      
      if( nearest >= 0 )
      {
        replacement_peaks.push_back( p );
        existingpeaks.erase( existingpeaks.begin() + nearest );
        peakstoadd.erase( std::find(peakstoadd.begin(), peakstoadd.end(), p) );
      }//if( nearest >= 0 )
    }//if( p->parentNuclide() || p->reaction() || p->xrayElement() )
  }//for( const PeakModel::PeakShrdPtr &p : peakstoadd )
  
  //Now go through and add the new versions of the previously existing peaks,
  //  using energy to match the previous to current peak.
  for( const PeakModel::PeakShrdPtr &p : existingpeaks )
  {
    size_t nearest = 0;
    double smallesdist = DBL_MAX;
    for( size_t i = 0; i < peakstoadd.size(); ++i )
    {
      const double thisdif = fabs(p->mean() - peakstoadd[i]->mean());
      if( thisdif < smallesdist )
      {
        nearest = i;
        smallesdist = thisdif;
      }
    }
    
    std::shared_ptr<const PeakDef> peakToAdd = peakstoadd[nearest];
    peakstoadd.erase( begin(peakstoadd) + nearest );
    replacement_peaks.push_back( peakToAdd );
  }//for( const PeakModel::PeakShrdPtr &p : existingpeaks )
  
  
  //We'll check that we didnt mess up the associations between the existing peak an
  //  their respective new version, for all peaks with a source associated with them
  for( const PeakModel::PeakShrdPtr &p : peakstoadd )
  {
    assert( !p->parentNuclide() && !p->reaction() && !p->xrayElement() );
  }
  
  // Now check we added exactly one new peak, and it doesnt yet hav a source associated with it
  assert( (peakstoadd.size() == 1) && !peakstoadd.front()->hasSourceGammaAssigned() );
  

  if( spec_type != SpecUtils::SpectrumType::Foreground )
  {
    auto updated_peaks = make_shared<deque<std::shared_ptr<const PeakDef>>>();
    if( orig_peaks )
      updated_peaks->insert( end(*updated_peaks), begin(*orig_peaks), end(*orig_peaks) );

    // Erase any peaks from `existingpeaks` that are in `updated_peaks`
    updated_peaks->erase( std::remove_if( begin(*updated_peaks), end(*updated_peaks),
      [&foundPeaks](const std::shared_ptr<const PeakDef> &peak) {
        return (std::find( begin(foundPeaks.second), end(foundPeaks.second), peak ) != end(foundPeaks.second));
    } ), end(*updated_peaks) );

    // Insert peaks from `peakstoadd` to `updated_peaks`
    updated_peaks->insert( end(*updated_peaks), begin(replacement_peaks), end(replacement_peaks) );
    std::sort( begin(*updated_peaks), end(*updated_peaks), &PeakDef::lessThanByMeanShrdPtr );
    
    // `InterSpec::searchForSinglePeak(...)` adds the undo step, for this and for the new peak below
    UndoRedoManager::BlockUndoRedoInserts undo_blocker;
    interspec->setPeaks( spec_type, updated_peaks );
  }else
  {
    pmodel->removePeaks( {begin(foundPeaks.second), end(foundPeaks.second)} );
    pmodel->addPeaks( replacement_peaks );
  }//if( spec_type != SpecUtils::SpectrumType::Foreground ) / else
  
  for( shared_ptr<const PeakDef> p : peakstoadd )
  {
    assert( !p->parentNuclide() && !p->reaction() && !p->xrayElement() );
     
    interspec->addPeak( *p, true, spec_type, ref_line_name );
  }
}//void fit_peak_from_double_click(...)

  
std::shared_future<std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>>>
get_or_launch_automated_search_peaks(
    const std::shared_ptr<SpecMeas> &meas,
    const std::set<int> &sample_nums,
    const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
    const std::shared_ptr<const DetectorPeakResponse> &drf,
    std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
    std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> origpeaks )
{
  typedef SpecMeas::PeakDeque PeakDeque;
  typedef std::shared_ptr<const PeakDeque> PeakDequePtr;

  // An invalid request just resolves to a ready null future.
  if( !meas || !spectrum )
  {
    std::promise<PeakDequePtr> p;
    p.set_value( nullptr );
    return p.get_future().share();
  }

  // Fall back to the prefs the spectrum (or its DRF) carries, so callers that dont track them
  //  separately get the same fit behavior as the rest of the app.
  if( !fitPrefs )
    fitPrefs = meas->peakFitDetPrefs();
  if( !fitPrefs && drf )
    fitPrefs = drf->peakFitDetPrefs();

  // The search needs a definite resolution type to set its FWHM limits; an undetermined one makes
  //  it find almost nothing.  The prefs may legitimately not have been classified yet (no DRF, or
  //  an unrecognized detector - the hint-peak search refines the guess later, see
  //  `InterSpec::setHintPeaks`), so estimate it from the data here rather than searching blind.
  if( !fitPrefs || (fitPrefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown) )
  {
    const std::shared_ptr<PeakFitDetPrefs> prefs = fitPrefs
                                  ? std::make_shared<PeakFitDetPrefs>( *fitPrefs )
                                  : std::make_shared<PeakFitDetPrefs>();
    prefs->m_det_type = PeakFitUtils::coarse_det_type( spectrum, nullptr );
    fitPrefs = prefs;
  }//if( no usable detector resolution type )

  std::shared_ptr<SpecMeas::AutoSearchPeaksPromise> promise;
  const SpecMeas::AutoSearchPeaksFuture fut = meas->reserveAutomatedSearchPeaks( sample_nums, promise );

  if( !promise )
    return fut;  // cache hit, or coalesced onto an already in-flight search

  // We are the one that must run the search.  Snapshot the canonical origpeaks (a COPY of the
  // user peaks) if the caller didnt supply one - this MUST happen on the calling (GUI) thread, per
  // the caution on SpecMeas::peaks(...).  Guard with sampleNumsWithPeaks() so we dont create a
  // spurious empty user-peaks entry (the non-const peaks() inserts one) for sample sets with none.
  if( !origpeaks && meas->sampleNumsWithPeaks().count( sample_nums ) )
  {
    const std::shared_ptr<const PeakDeque> live = meas->peaks( sample_nums );
    if( live )
      origpeaks = std::make_shared<const PeakDeque>( *live );
  }

  const std::weak_ptr<SpecMeas> weak_meas = meas;
  const std::shared_ptr<const std::atomic<bool>> cancel_flag = meas->peak_search_cancel_flag();

  // Run the search on a DEDICATED thread (not the Wt ioService pool) so that any caller may block on
  // the future's .get() - even one already on an ioService worker - without deadlock.
  try
  {
    std::thread worker( [weak_meas, sample_nums, spectrum, drf, fitPrefs, origpeaks, cancel_flag, promise]()
    {
      PeakDequePtr result;  // stays null on cancel/failure, so waiters simply see null

      try
      {
        const std::vector<std::shared_ptr<const PeakDef>> found
            = ExperimentalAutomatedPeakSearch::search_for_peaks( spectrum, drf, origpeaks,
                                                      false /*singleThreaded*/, fitPrefs, cancel_flag );

        const bool canceled = (cancel_flag && cancel_flag->load( std::memory_order_acquire ));
        if( !canceled )
        {
          const std::shared_ptr<PeakDeque> found_deque
                          = std::make_shared<PeakDeque>( std::begin(found), std::end(found) );

          // Write the cache BEFORE erasing the in-flight entry so that a concurrent reserve()
          // (serialized on m_autoSearchMutex) can never miss both and launch a duplicate search.
          if( const std::shared_ptr<SpecMeas> m = weak_meas.lock() )
          {
            m->setAutomatedSearchPeaks( sample_nums, found_deque );
            m->clearInFlightAutomatedSearch( sample_nums );
          }

          result = found_deque;
        }else if( const std::shared_ptr<SpecMeas> m = weak_meas.lock() )
        {
          m->clearInFlightAutomatedSearch( sample_nums );  // canceled: leave cache empty, allow retry
        }
      }catch( std::exception &e )
      {
        cerr << "get_or_launch_automated_search_peaks: search threw: " << e.what() << endl;
        if( const std::shared_ptr<SpecMeas> m = weak_meas.lock() )
          m->clearInFlightAutomatedSearch( sample_nums );
      }catch( ... )
      {
        cerr << "get_or_launch_automated_search_peaks: search threw a non-std exception" << endl;
        if( const std::shared_ptr<SpecMeas> m = weak_meas.lock() )
          m->clearInFlightAutomatedSearch( sample_nums );
      }

      // Always fulfill the promise so no waiter can ever hang.
      promise->set_value( result );
    } );

    worker.detach();
  }catch( ... )
  {
    // Couldnt spawn the worker thread (e.g. resource exhaustion): clear the in-flight entry we just
    // registered and resolve the future to null, so no waiter hangs and later calls can retry.
    meas->clearInFlightAutomatedSearch( sample_nums );
    promise->set_value( nullptr );
  }

  return fut;
}//get_or_launch_automated_search_peaks(...)


bool ensure_background_peaks_recovered(
    const std::shared_ptr<SpecMeas> &foreground_meas,
    const std::set<int> &foreground_samples,
    const std::shared_ptr<const SpecUtils::Measurement> &foreground_spectrum,
    const std::shared_ptr<SpecMeas> &background_meas,
    const std::set<int> &background_samples,
    const std::shared_ptr<const SpecUtils::Measurement> &background_spectrum,
    std::shared_ptr<const PeakFitDetPrefs> fitPrefs )
{
  typedef std::deque<std::shared_ptr<const PeakDef>> PeakDeque;

  if( !foreground_meas || !background_meas || !foreground_spectrum || !background_spectrum
     || foreground_samples.empty() || background_samples.empty() )
    return false;

  // Run-once guard (keyed by BOTH the foreground and background sample numbers we recover for, so a
  //  change to either re-enables recovery).
  if( background_meas->hasRecoveredBackgroundForForeground( foreground_samples, background_samples ) )
    return false;

  // Make sure both foreground and background automated-search peaks exist (coalesced/cached).
  const std::shared_ptr<const DetectorPeakResponse> fg_drf = foreground_meas->detector();
  const std::shared_ptr<const DetectorPeakResponse> bg_drf = background_meas->detector();

  // The foreground prefs (the ones the user configures) apply to the background as well - it is the
  //  same detector - so use them for both searches, and only fall back inside the accessor.
  const std::shared_future<std::shared_ptr<const PeakDeque>> fg_future
      = get_or_launch_automated_search_peaks( foreground_meas, foreground_samples,
                                              foreground_spectrum, fg_drf, fitPrefs );
  const std::shared_future<std::shared_ptr<const PeakDeque>> bg_future
      = get_or_launch_automated_search_peaks( background_meas, background_samples,
                                              background_spectrum, bg_drf, fitPrefs );

  const std::shared_ptr<const PeakDeque> fg_peaks_deque = fg_future.get();
  const std::shared_ptr<const PeakDeque> bg_peaks_deque = bg_future.get();

  // A null result means the search was canceled or failed.  If EITHER the foreground or background
  //  peaks are unavailable we cannot reliably recover: dont persist a partial background set and dont
  //  mark the guard, so a later call can retry.  (A non-null but empty deque is a valid "search found
  //  nothing" result and recovery may still run against it.)
  if( !fg_peaks_deque || !bg_peaks_deque )
    return false;

  const std::vector<std::shared_ptr<const PeakDef>> fg_peaks( fg_peaks_deque->begin(),
                                                              fg_peaks_deque->end() );

  const std::shared_ptr<const std::atomic<bool>> cancel_flag
                                                = background_meas->peak_search_cancel_flag();

  const std::shared_ptr<const PeakDeque> augmented
      = ExperimentalAutomatedPeakSearch::recover_background_peaks_under_foreground(
            fg_peaks, background_spectrum, bg_peaks_deque, bg_drf, fitPrefs, cancel_flag );

  // If recovery was canceled part-way (e.g. teardown), dont mark the guard - allow a later retry.
  if( cancel_flag && cancel_flag->load( std::memory_order_acquire ) )
    return false;

  // Mark the guard so we dont keep re-running the (expensive) recovery for this pairing.
  background_meas->markBackgroundRecoveredForForeground( foreground_samples, background_samples );

  if( augmented && (augmented != bg_peaks_deque) )
  {
    const std::shared_ptr<SpecMeas::PeakDeque> augmented_copy
        = std::make_shared<SpecMeas::PeakDeque>( augmented->begin(), augmented->end() );
    background_meas->setAutomatedSearchPeaks( background_samples, augmented_copy );
    return true;
  }

  return false;
}//ensure_background_peaks_recovered(...)


std::vector<std::shared_ptr<const PeakDef>> missing_background_peak_candidates(
    const std::vector<std::shared_ptr<const PeakDef>> &fore_peaks,
    const std::deque<std::shared_ptr<const PeakDef>> &back_user_peaks,
    const std::deque<std::shared_ptr<const PeakDef>> &back_auto_peaks )
{
  vector<shared_ptr<const PeakDef>> answer;

  for( const shared_ptr<const PeakDef> &fg_peak : fore_peaks )
  {
    if( !fg_peak )
      continue;

    // The same sigma GammaInteractionCalc::overlapping_background uses to decide what to subtract
    const double fg_mean = fg_peak->mean();
    const double fg_sigma = fg_peak->gausPeak() ? fg_peak->sigma() : 0.25*fg_peak->roiWidth();
    const double fg_fwhm = 2.35482*fg_sigma;

    // Already covered if a background user peak would be subtracted from this peak; only Gaussian
    //  background peaks are subtracted (see GammaInteractionCalc::scale_background_peaks).
    bool covered = false;
    for( const shared_ptr<const PeakDef> &bp : back_user_peaks )
    {
      if( bp && bp->gausPeak()
         && (fabs(bp->mean() - fg_mean) < (GammaInteractionCalc::sm_background_peak_nsigma_near*fg_sigma)) )
      {
        covered = true;
        break;
      }
    }//for( const shared_ptr<const PeakDef> &bp : back_user_peaks )

    if( covered )
      continue;

    // The closest auto-search peak within a FWHM - auto-search means wander a little, and it is
    //  re-fit before being added anyway.
    shared_ptr<const PeakDef> closest_auto;
    double closest_dist = fg_fwhm;
    for( const shared_ptr<const PeakDef> &ap : back_auto_peaks )
    {
      if( !ap || !ap->gausPeak() )  //Only Gaussian peaks can be fit and subtracted (and have a FWHM)
        continue;
      const double dist = fabs( ap->mean() - fg_mean );
      if( dist < closest_dist )
      {
        closest_dist = dist;
        closest_auto = ap;
      }
    }//for( const shared_ptr<const PeakDef> &ap : back_auto_peaks )

    if( !closest_auto || (std::find( begin(answer), end(answer), closest_auto ) != end(answer)) )
      continue;

    // Dont offer a peak the user has already fit (even if not quite under this foreground peak, or not
    //  Gaussian) - the fit-and-add step skips those, so offering it would only lead to "nothing new
    //  found", over and over.
    bool already_fit = false;
    for( const shared_ptr<const PeakDef> &bp : back_user_peaks )
    {
      if( bp && (fabs( bp->mean() - closest_auto->mean() ) <= closest_auto->fwhm()) )
      {
        already_fit = true;
        break;
      }
    }//for( const shared_ptr<const PeakDef> &bp : back_user_peaks )

    if( !already_fit )
      answer.push_back( closest_auto );
  }//for( const shared_ptr<const PeakDef> &fg_peak : fore_peaks )

  std::sort( begin(answer), end(answer), &PeakDef::lessThanByMeanShrdPtr );

  return answer;
}//missing_background_peak_candidates(...)


namespace
{
  /** Adds `new_peaks` to the displayed background's peaks, through InterSpec::setPeaks so it can be
   undone, and reports the outcome.
   */
  void add_peaks_to_background( const vector<shared_ptr<const PeakDef>> &new_peaks,
                                const std::function<void(MissingBackPeaksOutcome)> &on_done )
  {
    MissingBackPeaksOutcome outcome = MissingBackPeaksOutcome::Added;
    try
    {
      InterSpec * const viewer = InterSpec::instance();
      const shared_ptr<const SpecMeas> back_meas = viewer ? viewer->measurment( SpecUtils::SpectrumType::Background ) : nullptr;
      if( !back_meas )
        throw runtime_error( "No background spectrum loaded." );

      const set<int> &back_samples = viewer->displayedSamples( SpecUtils::SpectrumType::Background );
      if( back_samples.empty() )
        throw runtime_error( "No background samples displayed." );

      const shared_ptr<const deque<shared_ptr<const PeakDef>>> existing = back_meas->peaks( back_samples );

      auto combined = make_shared<deque<shared_ptr<const PeakDef>>>();
      if( existing )
        *combined = *existing;

      for( const shared_ptr<const PeakDef> &p : new_peaks )
      {
        if( p )
        {
          auto pos = lower_bound( combined->begin(), combined->end(), p, &PeakDef::lessThanByMeanShrdPtr );
          combined->insert( pos, p );
        }
      }//for( each new peak )

      viewer->setPeaks( SpecUtils::SpectrumType::Background, combined );
    }catch( std::exception &e )
    {
      outcome = MissingBackPeaksOutcome::Error;
      passMessage( WString::tr( "psgu-err-adding-back-peaks" ).arg( e.what() ),
                  WarningWidget::WarningMsgHigh );
    }//try / catch

    if( on_done )
      on_done( outcome );
  }//add_peaks_to_background(...)


  /** Re-fits `candidates` to the displayed background, and shows the result for the user to accept
   (adding them to the background) or reject.
   */
  void fit_and_preview_background_peaks( const vector<shared_ptr<const PeakDef>> &candidates,
                                         const Wt::WObject *tracker,
                                         const std::function<void(MissingBackPeaksOutcome)> &on_done )
  {
    InterSpec * const viewer = InterSpec::instance();
    const shared_ptr<SpecMeas> back_meas = viewer ? viewer->measurment( SpecUtils::SpectrumType::Background ) : nullptr;
    const shared_ptr<const SpecUtils::Measurement> back_hist
              = viewer ? viewer->displayedHistogram( SpecUtils::SpectrumType::Background ) : nullptr;

    if( !back_meas || !back_hist || viewer->displayedSamples( SpecUtils::SpectrumType::Background ).empty() )
    {
      passMessage( WString::tr( "psgu-warn-no-back-spec" ), WarningWidget::WarningMsgHigh );
      if( on_done )
        on_done( MissingBackPeaksOutcome::NoBackground );
      return;
    }//if( no background )

    const set<int> &back_samples = viewer->displayedSamples( SpecUtils::SpectrumType::Background );
    const shared_ptr<const deque<shared_ptr<const PeakDef>>> existing_back_peaks = back_meas->peaks( back_samples );

    shared_ptr<const PeakFitDetPrefs> fitPrefs;
    const shared_ptr<SpecMeas> fore_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
    if( fore_meas )
      fitPrefs = fore_meas->peakFitDetPrefs();
    if( !fitPrefs )
      fitPrefs = back_meas->peakFitDetPrefs();
    if( !fitPrefs && back_meas->detector() )
      fitPrefs = back_meas->detector()->peakFitDetPrefs();
    const PeakFitUtils::CoarseResolutionType det_type
      = PeakFitUtils::effective_det_type( fitPrefs, back_hist, back_meas );  //classifies if prefs say Unknown

    // Shows `msg_key` as a simple acknowledgement, then reports that nothing was added.
    const auto nothing_added = [tracker, on_done]( const char *msg_key ){
      SimpleDialog *dialog = SimpleDialog::make( "", WString::tr( msg_key ) );
      dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
      dialog->finished().connect( tracker, [on_done](){
        if( on_done )
          on_done( MissingBackPeaksOutcome::NoneAdded );
      } );
    };//nothing_added lambda

    // Collect candidate peaks that dont already have a matching user peak, and
    //  determine the overall energy range to fit
    vector<PeakDef> candidates_to_fit;
    double min_energy = numeric_limits<double>::max();
    double max_energy = -numeric_limits<double>::max();

    for( const shared_ptr<const PeakDef> &candidate : candidates )
    {
      if( !candidate || !candidate->gausPeak() )  //fwhm() and sigma() need a Gaussian peak
        continue;

      // Check if a user peak already exists near this energy
      bool already_exists = false;
      if( existing_back_peaks )
      {
        for( const shared_ptr<const PeakDef> &ep : *existing_back_peaks )
        {
          if( ep && (fabs( ep->mean() - candidate->mean() ) <= candidate->fwhm()) )
          {
            already_exists = true;
            break;
          }
        }
      }//if( existing_back_peaks )

      if( already_exists )
        continue;

      candidates_to_fit.push_back( *candidate );

      const double cand_sigma = candidate->sigma();
      const double lower_x = (candidate->continuum() && (candidate->continuum()->lowerEnergy() > 10))
                              ? candidate->continuum()->lowerEnergy()
                              : (candidate->mean() - 4.0 * cand_sigma);
      const double upper_x = (candidate->continuum() && (candidate->continuum()->upperEnergy() > 10))
                              ? candidate->continuum()->upperEnergy()
                              : (candidate->mean() + 4.0 * cand_sigma);

      min_energy = std::min( min_energy, lower_x );
      max_energy = std::max( max_energy, upper_x );
    }//for( each candidate )

    if( candidates_to_fit.empty() )
    {
      nothing_added( "psgu-no-new-back-peaks" );
      return;
    }//if( candidates_to_fit.empty() )

    // Fit all candidate peaks in a single call
    vector<PeakDef> all_fit_peaks;
    try
    {
      const double ncausalitysigma = 0.0;
      const double stat_threshold = 2.0;
      const double hypothesis_threshold = -1.0;
      const WFlags<PeakFitLM::PeakFitLMOptions> fit_options( PeakFitLM::PeakFitLMOptions::SmallRefinementOnly );

      all_fit_peaks = fitPeaksInRange( min_energy, max_energy,
        ncausalitysigma, stat_threshold, hypothesis_threshold,
        candidates_to_fit, back_hist, fit_options, det_type );

      if( all_fit_peaks.empty() )
        all_fit_peaks = candidates_to_fit;
    }catch( std::exception & )
    {
      // If fitting fails entirely, show a message
    }

    if( all_fit_peaks.empty() )
    {
      nothing_added( "psgu-no-new-back-peaks" );
      return;
    }//if( all_fit_peaks.empty() )

    // Compute display range from the fit results
    min_energy = numeric_limits<double>::max();
    max_energy = -numeric_limits<double>::max();
    for( const PeakDef &fp : all_fit_peaks )
    {
      min_energy = std::min( min_energy, fp.mean() - 4.0 * fp.sigma() );
      max_energy = std::max( max_energy, fp.mean() + 4.0 * fp.sigma() );
    }//for( each fit peak )

    SimpleDialog *dialog = SimpleDialog::make( WString::tr( "psgu-back-peak-preview-title" ),
                                               WString::tr( "psgu-back-peak-preview-msg" ) );

    // Override the default SimpleDialog size constraints so the chart can be large enough
    wApp->useStyleSheet( "InterSpec_resources/PeakSearchGuiUtils.css" );
    dialog->addStyleClass( "BackPeakPreviewDialog" );
    dialog->setMaxWidth( WLength(85, WLength::Unit::ViewportWidth) );

    // Size the chart based on the app window size
    const int app_w = viewer->renderedWidth();
    const int app_h = viewer->renderedHeight();
    const int chart_w = std::max( 350, std::min( static_cast<int>( 0.7 * app_w ), 800 ) );
    const int chart_h = std::max( 200, std::min( static_cast<int>( 0.45 * app_h ), 450 ) );

    D3SpectrumDisplayDiv *spectrum = dialog->contents()->addNew<D3SpectrumDisplayDiv>();
    spectrum->clicked().preventPropagation();
    spectrum->setThumbnailMode();
    spectrum->resize( chart_w, chart_h );
    spectrum->setData( back_hist, false );

    // The dialog's spectrum chart co-owns the model (setPeakModel() takes a shared_ptr), so this local
    //  shared_ptr can go out of scope and the chart keeps the model alive for the life of the dialog.
    const std::shared_ptr<PeakModel> pmodel = PeakModel::create();
    pmodel->setNoSpecMeasBacking();
    pmodel->setForeground( back_hist );
    spectrum->setPeakModel( pmodel );
    pmodel->addPeaks( all_fit_peaks );

    const double dx = max_energy - min_energy;
    spectrum->setXAxisRange( min_energy - 0.5 * dx, max_energy + 0.5 * dx );

    // Workaround: also set the x-axis range again after a short delay.  The dialog may be gone by
    //  then, so hold the chart by an observing_ptr - which must only be touched on the session thread,
    //  so a WTimer (whose callback, and its destruction, happen there) rather than WServer::schedule
    //  (whose function object is destroyed on an io thread).
    const double set_range_low = min_energy - 0.5 * dx;
    const double set_range_high = max_energy + 0.5 * dx;
    const Wt::Core::observing_ptr<D3SpectrumDisplayDiv> spectrum_ptr( spectrum );
    WTimer::singleShot( std::chrono::milliseconds(100), [spectrum_ptr, set_range_low, set_range_high](){
      if( spectrum_ptr )
        spectrum_ptr->setXAxisRange( set_range_low, set_range_high );
    } );

    // Add summary text below the spectrum
    const size_t num_fit = all_fit_peaks.size();
    const size_t num_candidates = candidates_to_fit.size();

    WString summary_msg;
    if( num_fit == num_candidates )
      summary_msg = WString::tr( "psgu-back-peaks-all-fit" ).arg( static_cast<int>( num_fit ) );
    else
      summary_msg = WString::tr( "psgu-back-peaks-some-fit" )
                      .arg( static_cast<int>( num_fit ) ).arg( static_cast<int>( num_candidates ) );

    WText *summary_txt = dialog->contents()->addNew<WText>( summary_msg );
    summary_txt->setInline( false );
    summary_txt->setMargin( 10, Wt::Side::Top );
    summary_txt->setMargin( 5, Wt::Side::Bottom );

    WText *manual_hint = dialog->contents()->addNew<WText>( WString::tr( "psgu-back-peaks-manual-hint" ) );
    manual_hint->setInline( false );
    manual_hint->addStyleClass( "BackPeakManualHint" );
    manual_hint->setMargin( 5, Wt::Side::Bottom );

    // Build the vector of peaks to add as shared_ptrs
    vector<shared_ptr<const PeakDef>> peaks_to_add;
    for( const PeakDef &p : all_fit_peaks )
      peaks_to_add.push_back( make_shared<PeakDef>( p ) );

    WPushButton *accept_btn = dialog->addButton( WString::tr( "Accept" ), WidgetUtils::ButtonRole::Affirm );
    WPushButton *cancel_btn = dialog->addButton( WString::tr( "Reject" ), WidgetUtils::ButtonRole::Dismiss );

    accept_btn->clicked().connect( tracker, [peaks_to_add, on_done](){
      add_peaks_to_background( peaks_to_add, on_done );
    } );

    cancel_btn->clicked().connect( tracker, [on_done](){
      if( on_done )
        on_done( MissingBackPeaksOutcome::NoneAdded );
    } );
  }//fit_and_preview_background_peaks(...)
}//namespace


bool prompt_to_add_missing_background_peaks( InterSpec *viewer,
    const std::vector<std::shared_ptr<const PeakDef>> &fore_peaks,
    const Wt::WObject *tracker,
    std::function<void(MissingBackPeaksOutcome)> on_done )
{
  assert( tracker );
  if( !viewer || !tracker || fore_peaks.empty() )
    return false;

  const shared_ptr<SpecMeas> back_meas = viewer->measurment( SpecUtils::SpectrumType::Background );
  if( !back_meas )
    return false;

  const shared_ptr<const SpecUtils::Measurement> back_hist
    = viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
  if( !back_hist )
    return false;

  const set<int> &back_samples = viewer->displayedSamples( SpecUtils::SpectrumType::Background );
  if( back_samples.empty() )
    return false;

  const shared_ptr<const SpecMeas> const_back_meas = back_meas;
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> back_peaks = const_back_meas->peaks( back_samples );

  // Get or generate auto-search peaks for the background via the shared, de-duplicated accessor -
  // launches at most one search per (SpecMeas, sample numbers) and coalesces with any concurrent
  // search instead of running its own.  We are on the GUI thread here, so the accessor may snapshot
  // the background user-peaks itself for the search seed.
  // The foreground peak-fit prefs are the ones the user configures, and the background is from the
  // same detector, so prefer them; the accessor falls back to the backgrounds own/DRF prefs.
  shared_ptr<const PeakFitDetPrefs> fitPrefs;
  const shared_ptr<SpecMeas> fore_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
  if( fore_meas )
    fitPrefs = fore_meas->peakFitDetPrefs();

  const shared_ptr<const deque<shared_ptr<const PeakDef>>> auto_peaks
    = get_or_launch_automated_search_peaks( back_meas, back_samples, back_hist,
                                            back_meas->detector(), fitPrefs ).get();

  if( !auto_peaks || auto_peaks->empty() )
    return false;

  const vector<shared_ptr<const PeakDef>> missing_auto_peaks
      = missing_background_peak_candidates( fore_peaks,
                                            back_peaks ? *back_peaks : deque<shared_ptr<const PeakDef>>{},
                                            *auto_peaks );
  if( missing_auto_peaks.empty() )
    return false;

  viewer->useMessageResourceBundle( "PeakSearchGuiUtils" );

  // Build comma-separated energy list string
  stringstream energy_ss;
  for( size_t i = 0; i < missing_auto_peaks.size(); ++i )
  {
    if( i > 0 )
    {
      if( missing_auto_peaks.size() > 2 )
        energy_ss << ",";
      energy_ss << " ";
      if( i == (missing_auto_peaks.size() - 1) )
        energy_ss << "and ";
    }
    energy_ss << std::fixed << std::setprecision( 1 ) << missing_auto_peaks[i]->mean() << " keV";
  }//for( each missing energy )

  SimpleDialog *dialog = SimpleDialog::make( WString::tr( "psgu-missing-back-peaks-title" ),
                                           WString::tr( "psgu-missing-back-peaks-msg" ).arg( energy_ss.str() ) );

  // An option on the action, so it goes in its own block behind a hairline rather than floating
  //  alongside the prose.
  WCheckBox *add_all_cb = dialog->contents()->addNew<WCheckBox>( WString::tr( "psgu-btn-add-all-detectable" ) );
  add_all_cb->addStyleClass( "CbNoLineBreak DialogOptions" );
  add_all_cb->setInline( false );

  WPushButton *no_btn = dialog->addButton( WString::tr( "psgu-btn-no-dont-add" ), WidgetUtils::ButtonRole::Dismiss );
  WPushButton *add_btn = dialog->addButton( WString::tr( "psgu-btn-add-peaks" ), WidgetUtils::ButtonRole::Affirm );
  add_btn->setFocus();

  const vector<shared_ptr<const PeakDef>> all_auto( auto_peaks->begin(), auto_peaks->end() );

  no_btn->clicked().connect( tracker, [on_done](){
    if( on_done )
      on_done( MissingBackPeaksOutcome::Declined );
  } );

  // `add_all_cb` is in the dialog, which outlives the button click that reads it.
  add_btn->clicked().connect( tracker, [add_all_cb, all_auto, missing_auto_peaks, tracker, on_done](){
    fit_and_preview_background_peaks( add_all_cb->isChecked() ? all_auto : missing_auto_peaks,
                                      tracker, on_done );
  } );

  return true;
}//prompt_to_add_missing_background_peaks(...)


void automated_search_for_peaks( InterSpec *viewer,
                                const bool keep_old_peaks )
{
  if( !viewer )
    return; //shouldnt happen
  
  viewer->useMessageResourceBundle( "PeakSearchGuiUtils" );
  
  auto peakModel = viewer->peakModel();
  if( !peakModel )
    return; //shouldnt happen
  
  
  auto dataPtr = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  
  if( !dataPtr )
  {
    passMessage( "There is no data to search for peaks on.", 1 );
    return;
  }//if( !dataPtr )
  
  //Could do a check to see if the user peaks have changed since the hint peaks
  //  were searched for, and if not, just use those...
  
  
  vector<ReferenceLineInfo> displayed;
  auto refLineDisp = viewer->referenceLinesWidget();
  if( refLineDisp )
  {
    const ReferenceLineInfo &currentNuclide = refLineDisp->currentlyShowingNuclide();
    displayed = refLineDisp->persistedNuclides(); //refLineDisp->showingNuclides()
  
    if( currentNuclide.m_validity == ReferenceLineInfo::InputValidity::Valid )
      displayed.insert( displayed.begin(), currentNuclide );
  }
  
  const bool setColor = viewer->colorPeaksBasedOnReferenceLines();
  
  
  //We should indicate to the user that seraching for peaks will take a while,
  //  but also we want to give them the chance to go past this and keep using
  //  the app.
  const WString title = WString::tr("psgu-search-wait-title");
  const WString content = WString::tr("psgu-search-wait-content");
  SimpleDialog *msg = SimpleDialog::make( title, content );
  msg->rejectWhenEscapePressed();
  msg->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );

  // Captured into only the completion lambda (session thread).  The worker
  // never references the dialog, so it is fine for the user to dismiss the
  // wait dialog mid-search.
  // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
  //  completion on the worker thread, and copying an observing_ptr there would race the session
  //  thread on Wt::Core::observable's unsynchronized observer list.
  const WidgetUtils::WidgetHandle msg_obs( msg );

  // "Clear Session..." during the search replaces the viewer, but not the session the completion runs in.
  const WidgetUtils::WidgetHandle viewer_handle( viewer );

  //Make it so users cant keep clicking the search button
  viewer->automatedPeakSearchStarted();

  const auto originalPeaks = peakModel->peakVec();
  
  // A copy, as the user can change the peaks of the model during the search
  shared_ptr<const deque<shared_ptr<const PeakDef>>> startingPeaks = peakModel->peaks();
  if( startingPeaks )
    startingPeaks = make_shared<const deque<shared_ptr<const PeakDef>>>( *startingPeaks );

  if( !keep_old_peaks )
    startingPeaks.reset();

  auto searchresults = std::make_shared< vector<std::shared_ptr<const PeakDef> > >();

  auto foreground = viewer->measurment(SpecUtils::SpectrumType::Foreground);
  shared_ptr<const DetectorPeakResponse> drf = foreground ? foreground->detector() : nullptr;

  shared_ptr<const PeakFitDetPrefs> fitPrefs = foreground ? foreground->peakFitDetPrefs() : nullptr;

  std::weak_ptr<const SpecUtils::Measurement> weakdata = dataPtr;

  // Grab the SpecMeas's persistent cancel token so this search aborts cleanly
  //  when the SpecMeas is destroyed or `InterSpec::~InterSpec` flips the flag.
  std::shared_ptr<const std::atomic<bool>> cancel_flag
    = foreground ? foreground->peak_search_cancel_flag() : nullptr;

  AppUtils::run_on_ioservice(
    // Worker: pure background work; passes empty callback/sessionID so
    // search_for_peaks_worker fills `*searchresults` directly and does not
    // post anything back itself.
    [weakdata, drf, startingPeaks, displayed, setColor, searchresults, fitPrefs, cancel_flag]()
    {
      search_for_peaks_worker( weakdata, drf, startingPeaks, displayed, setColor,
                              searchresults, std::function<void(void)>{}, std::string{},
                              false, fitPrefs, cancel_flag );

      // Apply FWHM method to search results if needed
      assert( fitPrefs );
      if( fitPrefs && searchresults
         && (fitPrefs->m_fwhm_method != PeakFitDetPrefs::FwhmMethod::Normal)
         && drf && drf->hasResolutionInfo() )
      {
        for( shared_ptr<const PeakDef> &peak : *searchresults )
        {
          shared_ptr<PeakDef> mutablePeak = make_shared<PeakDef>( *peak );
          const float energy = static_cast<float>( mutablePeak->mean() );
          const double drf_sigma = drf->peakResolutionSigma( energy );
          mutablePeak->setSigma( drf_sigma );

          if( fitPrefs->m_fwhm_method == PeakFitDetPrefs::FwhmMethod::DetFwhm )
            mutablePeak->setFitFor( PeakDef::CoefficientType::Sigma, false );

          peak = mutablePeak;
        }//for( each peak )
      }//if( need to apply FWHM method )
    },
    // Completion (session thread, UpdateLock already held by Wt::WServer::post):
    // dismiss the wait dialog if it still exists, then dispatch results.
    [viewer_handle, displayed, searchresults, dataPtr, originalPeaks, msg_obs]()
    {
      SimpleDialog * const msg_dlg = msg_obs.resolve_as<SimpleDialog>();
      if( msg_dlg )
        msg_dlg->accept();

      InterSpec * const search_viewer = viewer_handle.resolve_as<InterSpec>();
      if( search_viewer )
        set_peaks_from_search( search_viewer, displayed, searchresults, dataPtr, originalPeaks );
    } );
}//void automated_search_for_peaks( InterSpec *interspec, const bool keep_old_peaks )


/** Assigns the passed in peak to a reference line if reasonable.  If this
 assignment would cause one of the already existing peaks to change assignment
 (most likely if two peaks of diff amp, but same nuc, are right next to each
 other) then the peak that should be changed, along with the string of the
 assignment it should be changed to.

 TODO: I dont think the return value is what is claimed, or at least not handled correctly; this should all be improved
 */
std::unique_ptr<std::pair<PeakModel::PeakShrdPtr,std::string>>
      assign_nuc_from_ref_lines( PeakDef &peak,
                                 std::shared_ptr<const deque< PeakModel::PeakShrdPtr > > previouspeaks,
                                 const std::shared_ptr<const SpecUtils::Measurement> &data,
                                 const vector<ReferenceLineInfo> &displayed,
                                 const bool colorPeaksBasedOnReferenceLines,
                                 const bool showingEscapePeakFeature )
{
  std::unique_ptr<std::pair<PeakModel::PeakShrdPtr,std::string>> other_change;

  if( !data || !previouspeaks || displayed.empty() )
    return other_change;


  //There is a fairly common situation (especially for HPGe) where there is a
  //  small peak, next to a much larger peak, where if the user first
  //  identifies the large peak, the correct gamma-ray association gets made,
  //  but then whe the second one is identified, it also gets assigned the
  //  same gamma-ray association as the larger peak, which is incoorect.  To
  //  avoid this, we will use previouspeaks and prevpeak to check, and correct
  //  for this condition.

  double prevPeakDist = DBL_MAX, prevIntensity = DBL_MAX;
  double thisIntensity = DBL_MAX;
  PeakDef::SourceGammaType thisGammaType = PeakDef::SourceGammaType::NormalGamma;

  PeakModel::PeakShrdPtr prevpeak;


  //The efficiency of S.E. and D.E. peaks, relative to F.E. peak, for the 20% Generic GADRAS DRF
  //  included in InterSpec, is given pretty well by the following (energy in keV):
  const auto single_escape_sf = []( const double x ) -> double {
    return std::max( 0.0, (1.8768E-11 *x*x*x) - (9.1467E-08 *x*x) + (2.1565E-04 *x) - 0.16367 );
  };

  const auto double_escape_sf = []( const double x ) -> double {
    return std::max( 0.0, (1.8575E-11 *x*x*x) - (9.0329E-08 *x*x) + (2.1302E-04 *x) - 0.16176 );
  };


  try
  {
    // We will also check if single or double escape peak.
    //  We will only check for escape peaks if HPGe, or user is showing escape peak features,
    //    or if the energy is above 4 MeV (arbitrarily chosen).
    //  We will assume a generic 20% HPGe detector to get S.E. and D.E. efficiencies.
    //  And on top of all those assumptions, we will apply an arbitrary amplitude factor of 0.5
    //    to reactions if we arent showing escape peak features, and 0.2 for xrays
    const float pair_prod_thresh = 1255.0f; //The single_escape_sf and double_escape_sf give negative values below 1255.
    const float always_check_escape_thresh = 4000.0f;
    const float escape_suppression_factor = 0.5;
    const float xray_suppression_factor = 0.2;

    // We will consider escape peaks if it is likely a HPGe detector.
    //  We'll judge this off the current peak width
    vector<std::shared_ptr<const PeakDef>> peakv( 1, make_shared<const PeakDef>(peak) );
    const PeakFitUtils::CoarseResolutionType resolutionType
                              = PeakFitUtils::coarse_resolution_from_peaks( peakv );
    bool isHPGe = (resolutionType == PeakFitUtils::CoarseResolutionType::High);
    if( !isHPGe && data && (data->num_gamma_channels() > 1024) && InterSpec::instance() )
      isHPGe = PeakFitUtils::is_likely_high_res( InterSpec::instance() );


    double mindist = 99999999.9;
    double nearestEnergy = -999.9;

    const double minx = peak.lowerX();
    const double maxx = peak.upperX();

    const SandiaDecay::Nuclide *nuclide = NULL;
    const SandiaDecay::Element *element = NULL;
    const ReactionGamma::Reaction *reaction = NULL;
    float sumEnergies[2] = { 0.0f, 0.0f };   //when the closest line is a sum line

    const double mean = peak.mean();
    const double sigma = peak.gausPeak() ? peak.sigma() : peak.roiWidth();

    Wt::WColor color;

    for( const ReferenceLineInfo &nuc : displayed )
    {
      // Make sure the source is a type we can potentially assign to a peak
      switch( nuc.m_source_type )
      {
        case ReferenceLineInfo::SourceType::Nuclide:
        case ReferenceLineInfo::SourceType::FluorescenceXray:
        case ReferenceLineInfo::SourceType::Reaction:
        case ReferenceLineInfo::SourceType::Background:
        case ReferenceLineInfo::SourceType::NuclideMixture:
        case ReferenceLineInfo::SourceType::OneOffSrcLines:
        case ReferenceLineInfo::SourceType::FissionRefLines:
          break;

        case ReferenceLineInfo::SourceType::CustomEnergy:
        case ReferenceLineInfo::SourceType::None:
          continue;
          break;
      }//switch( nuc.m_source_type )


      for( const ReferenceLineInfo::RefLine &line : nuc.m_ref_lines )
      {
        double energy = line.m_energy;
        PeakDef::SourceGammaType gammaType = PeakDef::SourceGammaType::NormalGamma;

        switch( line.m_source_type )
        {
          case ReferenceLineInfo::RefLine::RefGammaType::SingleEscape:
            energy += 510.998950;
            gammaType = PeakDef::SourceGammaType::SingleEscapeGamma;
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::DoubleEscape:
            energy += 2.0*510.998950;
            gammaType = PeakDef::SourceGammaType::DoubleEscapeGamma;
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::Annihilation:
            gammaType = PeakDef::SourceGammaType::AnnihilationGamma;
            break;

          case ReferenceLineInfo::RefLine::RefGammaType::Normal:
            gammaType = PeakDef::SourceGammaType::NormalGamma;
            break;

          // A peak at a sum line of two photons is marked as their sum peak (a sum of three can not
          //  be), unless a peak already is.
          case ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak:
          case ReferenceLineInfo::RefLine::RefGammaType::CoincidenceSumPeak:
          {
            if( !(line.m_sum_energies[0] > 0.0f) || !(line.m_sum_energies[1] > 0.0f) )
              continue;

            bool already_assigned = false;
            for( const PeakModel::PeakShrdPtr &pp : *previouspeaks )
            {
              const std::array<float,2> pe = pp ? pp->sumPeakEnergies() : std::array<float,2>{0.0f,0.0f};
              already_assigned = already_assigned || ((fabs(pe[0] - line.m_sum_energies[0]) < 0.01f)
                                                      && (fabs(pe[1] - line.m_sum_energies[1]) < 0.01f));
            }
            if( already_assigned )
              continue;

            gammaType = PeakDef::SourceGammaType::SumPeak;
            break;
          }//case a sum line
        }//switch( line.m_source_type )


        double expectedPhotoPeakEnergy = energy;
        double intensity = line.m_normalized_intensity;

        // A "Random Sums" line's height is only relative to the other random sums (its real size
        //  depends on the count rate), so it should not out-rank a real line nearby.
        if( line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::SumGammaPeak )
          intensity *= xray_suppression_factor;

        switch( line.m_particle_type )
        {
          case ReferenceLineInfo::RefLine::Particle::Gamma:
            break;

          case ReferenceLineInfo::RefLine::Particle::Xray:
            intensity *= xray_suppression_factor;
            gammaType = PeakDef::SourceGammaType::XrayGamma;
            break;

          case ReferenceLineInfo::RefLine::Particle::Alpha:
          case ReferenceLineInfo::RefLine::Particle::Beta:
            continue;
            break;
        }//switch( line.m_particle_type )

        if( IsInf(intensity) || IsNan(intensity) || (intensity < numeric_limits<float>::min()) )
          continue;

        const double delta_e = fabs( mean - energy );
        double dist = (0.25*sigma + delta_e) / intensity;

        if( (line.m_source_type == ReferenceLineInfo::RefLine::RefGammaType::Normal)
           && ( ((isHPGe || showingEscapePeakFeature) && (energy > pair_prod_thresh))
               || (energy > always_check_escape_thresh) ) )
        {
          const double suppress_sf = showingEscapePeakFeature ? 1.0 : escape_suppression_factor;

          double se_abundance = intensity * single_escape_sf(energy) * suppress_sf;
          const double se_delta_e = fabs( mean + 510.9989 - energy );
          const double se_dist = (0.25*sigma + se_delta_e) / se_abundance;

          double de_abundance = intensity * double_escape_sf(energy) * suppress_sf;
          const double de_delta_e = fabs( mean + (2*510.9989) - energy );
          const double de_dist = (0.25*sigma + de_delta_e) / de_abundance;

          if( se_dist < dist )
          {
            dist = se_dist;
            intensity = se_abundance;
            expectedPhotoPeakEnergy = energy - 510.9989;
            gammaType = PeakDef::SourceGammaType::SingleEscapeGamma;
          }

          if( de_dist < dist )
          {
            dist = de_dist;
            intensity = de_abundance;
            expectedPhotoPeakEnergy = energy - 2*510.9989;
            gammaType = PeakDef::SourceGammaType::DoubleEscapeGamma;
          }
        }//if( check for S.E. or D.E. )


        if( (dist < mindist)
           && (expectedPhotoPeakEnergy >= minx) && (expectedPhotoPeakEnergy <= maxx) )
        {
          bool currentlyused = false;
          for( const PeakModel::PeakShrdPtr &pp : *previouspeaks )
          {
            const bool sameNuc = (line.m_parent_nuclide
                                  && pp->decayParticle()
                                  && (pp->parentNuclide() == line.m_parent_nuclide)
                                  && (fabs(pp->decayParticle()->energy - energy) < 0.01)
                                  && (pp->sourceGammaType() == gammaType));
            const bool sameXray = ((line.m_particle_type == ReferenceLineInfo::RefLine::Particle::Xray)
                                   && line.m_element
                                   && (pp->xrayElement() == line.m_element)
                                   && (fabs(pp->xrayEnergy() - energy) < 0.01)
                                   && (pp->sourceGammaType() == gammaType));

            if( sameNuc || sameXray )
            {
              currentlyused = true;
              if( dist < prevPeakDist )
              {
                prevpeak = pp;
                prevPeakDist = dist;
                prevIntensity = intensity;
              }
              break;
            }//if( pp->reaction() == rpp.reaction )
          }//for( const PeakModel::PeakShrdPtr &pp : *previouspeaks )

          if( !currentlyused )
          {
            prevpeak.reset();
            mindist = dist;
            color = line.m_color.isDefault() ? nuc.m_input.m_color : line.m_color;
            nuclide = line.m_parent_nuclide;
            element = line.m_element;
            reaction = line.m_reaction;
            nearestEnergy = energy;
            thisIntensity = intensity;
            thisGammaType = gammaType;
            sumEnergies[0] = line.m_sum_energies[0];
            sumEnergies[1] = line.m_sum_energies[1];
          }//if( !currentlyused )
        }//if( we should possible associate this peak with this line )
      }//for( const double energy : nuc.energies )
    }//if( nuc.nuclide )


    if( thisGammaType == PeakDef::SumPeak )
    {
      // The sum of two photons; a random sum line of two different sources has no source
      char sum_label[128];
      snprintf( sum_label, sizeof(sum_label), "%s %.4f+%.4f keV",
                (nuclide ? nuclide->symbol.c_str() : "Sum"), sumEnergies[0], sumEnergies[1] );
      PeakModel::setNuclideXrayReaction( peak, sum_label, -1.0 );

      if( colorPeaksBasedOnReferenceLines )
        peak.setLineColor( color );
    }else if( nuclide || reaction || element )
    {
      assert( mindist >= 0.0 );

      string src;
      char nuclide_label[128];

      const char *prefix = "", *postfix = "";
      switch( thisGammaType )
      {
        case PeakDef::NormalGamma:       break;
        case PeakDef::AnnihilationGamma: break;
        case PeakDef::SingleEscapeGamma: prefix  = "S.E. "; break;
        case PeakDef::DoubleEscapeGamma: prefix  = "D.E. "; break;
        case PeakDef::XrayGamma:         postfix = " xray"; break;
        case PeakDef::SumPeak:           break;
      }//switch( thisGammaType )


      if( !!prevpeak )
      {
#ifdef _MSC_VER
#pragma message("Need to clean up setting peak source, and also verify S.E., and D.E., are actually all correct")
#else
#warning "Need to clean up setting peak source, and also verify S.E., and D.E., are actually all correct"
#endif

        //There is an already existing peak, whos nuclide/xray/reaction gamma was
        //  "closer" (in terms of the distance metric used) than the
        //  nuclide/xray/reaction actually assigned to this new peak.  We need
        //  to check that we shouldnt swap them, based on relative intensities.
        //
        //  TODO: Havent fully verified this logic when a S.E. or D.E. peak is involved
        const bool prevAmpSmaller = (prevpeak->peakArea() < peak.peakArea());
        const bool prevIntenitySmaller = (prevIntensity < thisIntensity);
        if( prevAmpSmaller != prevIntenitySmaller )
        {
          double prevEnergy = 0.0;
          const SandiaDecay::Nuclide *prevnuclide = prevpeak->parentNuclide();
          const SandiaDecay::Element *prevelement = prevpeak->xrayElement();
          const ReactionGamma::Reaction *prevreaction = prevpeak->reaction();

          if( prevnuclide && prevpeak->parentNuclide() && prevpeak->decayParticle() )
          {
            prevEnergy = prevpeak->decayParticle()->energy;
            src = prevpeak->parentNuclide()->symbol;
          }else if( prevelement && prevpeak->xrayElement() )
          {
            prevEnergy = prevpeak->xrayEnergy();
            src = prevpeak->xrayElement()->symbol;
          }else if( prevreaction && prevpeak->reaction() )
          {
            prevEnergy = prevpeak->reactionEnergy();
            src = prevpeak->reaction()->name();
          }else
          {
            throw std::logic_error( "InterSpec::addPeak(): bad logic "
                                   "checking previous peak gamma assignment" );
          }

          snprintf( nuclide_label, sizeof(nuclide_label),
                   "%s%s%s %.6f keV", prefix, postfix, src.c_str(), nearestEnergy );


          other_change.reset( new std::pair<PeakModel::PeakShrdPtr,std::string>(prevpeak,nuclide_label) );

          nuclide = prevnuclide;
          reaction = prevreaction;
          element = prevelement;
          nearestEnergy = prevEnergy;
        }//if( we need to swap things )
      }//if( !!prevpeak )

      if( nuclide )
      {
        assert( thisGammaType == PeakDef::NormalGamma
               || thisGammaType == PeakDef::SingleEscapeGamma
               || thisGammaType == PeakDef::DoubleEscapeGamma
               || thisGammaType == PeakDef::XrayGamma
               || thisGammaType == PeakDef::AnnihilationGamma );

        src = nuclide->symbol;
      }else if( reaction )
      {
        assert( thisGammaType == PeakDef::NormalGamma
               || thisGammaType == PeakDef::SingleEscapeGamma
               || thisGammaType == PeakDef::DoubleEscapeGamma );

        src = reaction->name();
      }else if( element )
      {
        assert( thisGammaType == PeakDef::XrayGamma );
        src = element->symbol;
      }

      snprintf( nuclide_label, sizeof(nuclide_label),
               "%s%s%s %.6f keV", prefix, src.c_str(), postfix, nearestEnergy );

      // TODO: do we really need to use #PeakModel::setNuclideXrayReaction ?  We should be able to just directly set information
      PeakModel::setNuclideXrayReaction( peak, nuclide_label, -1.0 );

      if( colorPeaksBasedOnReferenceLines /* && peak.lineColor().isDefault() */ )
        peak.setLineColor( color );
    }//if( nuclide || reaction || element )
  }catch( std::exception &e )
  {
    passMessage( "Unexpected error searching for isotope for peak: " + string(e.what()),
                WarningWidget::WarningMsgHigh );
  }

  return other_change;
}//void assignNuclideFromReferenceLines( PeakDef &peak )


  
void assign_peak_nuclides_from_reference_lines( InterSpec *viewer,
                                               const bool only_peaks_with_no_src,
                                               const bool only_current_ref_lines )
{
  if( !viewer )
    return;
  
  //Add assigning nuclides from reference lines in set_peaks_from_search(...)
  //  then create the popup window widget to let the user change things - this
  //  function should also use that same popup window!
  
  const bool showingEscapePeakFeature = viewer->showingFeatureMarker(FeatureMarkerType::EscapePeakMarker);
  auto peakModel = viewer->peakModel();
  auto foreground = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  const ReferencePhotopeakDisplay *refLineDisp = viewer->referenceLinesWidget();
  
  if( !peakModel || !foreground || !refLineDisp )
    return;
  
  const bool assignColor = viewer->colorPeaksBasedOnReferenceLines();
  
  vector<PeakDef> peaks = peakModel->peakVec();
  vector<PeakDef> orig_peaks = peaks;
  vector<PeakDef> result_peaks;
  
  vector<ReferenceLineInfo> displayed;
  
  {
    if( !only_current_ref_lines )
      displayed = refLineDisp->persistedNuclides();
    
    const ReferenceLineInfo &currentNuclide = refLineDisp->currentlyShowingNuclide();
    if( currentNuclide.m_validity == ReferenceLineInfo::InputValidity::Valid )
      displayed.insert( displayed.begin(), currentNuclide );
  }
  
  vector<shared_ptr<const PeakDef>> resultpeaks;
  for( const PeakDef &p : peaks )
    resultpeaks.push_back( make_shared<PeakDef>(p) );
  
  resultpeaks = assign_srcs_from_ref_lines( foreground, resultpeaks, displayed, assignColor,
                             showingEscapePeakFeature, only_peaks_with_no_src );
  
  for( const auto &foundpeak : resultpeaks )
  {
    PeakDef p = *foundpeak;
    
    //Do a sanity check to make sure line is within a few sigma - we want to
    //  be a little more tight than when a user double-clicks on a peak.
    if( p.parentNuclide() || p.reaction() || p.xrayElement() )
    {
      const double gammaEnergy = p.gammaParticleEnergy();
      const double mean = p.mean();
      const double fwhm = (p.gausPeak() ? p.fwhm() : (p.roiWidth()/4));
      if( (fabs(gammaEnergy - mean) / fwhm) > 2.5 ) //2.5 FWHM arbitrary
      {
        p.clearSources();
      }
    }//if( a source was found )
    
    result_peaks.push_back( p );
  }//for( const auto &foundpeak : resultpeaks )
  
  
  //Hack because I'm short on time
  if( result_peaks.size() != orig_peaks.size() )
  {
    passMessage( "Unexpected issue assigning nuclides - accepting all assignments - sorry :(",
                WarningWidget::WarningMsgHigh );
    return;
  }
  
  auto peak_less_than_by_energy = [](const PeakDef &lhs, const PeakDef &rhs) -> bool {
    return lhs.mean() < rhs.mean();
  };
  
  std::sort( begin(orig_peaks), end(orig_peaks), peak_less_than_by_energy );
  std::sort( begin(result_peaks), end(result_peaks), peak_less_than_by_energy );
  
  for( size_t i = 0; i < orig_peaks.size(); ++i )
  {
    if( fabs(orig_peaks[i].mean() - result_peaks[i].mean()) > 1.0 )
    {
      passMessage( "Unexpected issue assigning nuclides, mismatch in energy - accepting all assignments - sorry :(",
                  WarningWidget::WarningMsgHigh );
      return;
    }
  }//for( size_t i = 0; i < peaks.size(); ++i )
  
  // The PeakModel is intentionally not modified here; PeakSelectorWindow commits the
  //  user-accepted peaks (or no-op on cancel) in its doFinish().
  AuxWindow::make<PeakSelectorWindow>( viewer, PeakSelectorWindowReason::NuclideId, orig_peaks,
                          foreground, result_peaks, displayed );
  
  wApp->triggerUpdate();
}//void assign_peak_nuclides_from_reference_lines()
  
  
void assign_nuclide_from_reference_lines( PeakDef &peak,
                                       const std::shared_ptr<PeakModel> &peakModel,
                                       const std::shared_ptr<const SpecUtils::Measurement> &data,
                                       const ReferencePhotopeakDisplay *refLineDisp,
                                       const bool setColor,
                                       const bool showingEscapePeakFeature )
{
  if( !data || !refLineDisp || !peakModel )
    return;
  
  const ReferenceLineInfo &currentNuclide = refLineDisp->currentlyShowingNuclide();
  vector<ReferenceLineInfo> displayed = refLineDisp->persistedNuclides();
  
  if( currentNuclide.m_validity == ReferenceLineInfo::InputValidity::Valid )
    displayed.insert( displayed.begin(), currentNuclide );
  
  if( displayed.empty() )
    return;
  
  std::shared_ptr<const deque< PeakModel::PeakShrdPtr > > previouspeaks = peakModel->peaks();
  if( !previouspeaks )  //probably never necessary, but JIC
    previouspeaks = std::make_shared<deque< PeakModel::PeakShrdPtr > >();
  
  unique_ptr<pair<PeakModel::PeakShrdPtr,std::string>> addswap
    = assign_nuc_from_ref_lines( peak, previouspeaks, data, displayed, setColor, showingEscapePeakFeature );
  
  if( addswap )
  {
    WModelIndex prevpeakind = peakModel->indexOfPeak( addswap->first );
    
    if( prevpeakind.isValid() )
    {
      prevpeakind = peakModel->index(prevpeakind.row(), PeakModel::kIsotope);
      peakModel->setData( prevpeakind, WString(addswap->second) );
    }else
    {
      const char *msg = "assign_nuclide_from_reference_lines(): bad logic getting"
                        " previous peak index";
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, msg );
#else
      cerr << msg << endl;
#endif
    }//if( prevpeakind.isValid() ) / else
  }//if( addswap )
}//void assignNuclideFromReferenceLines( PeakDef &peak )



  
void search_for_peaks_worker( std::weak_ptr<const SpecUtils::Measurement> weak_data,
                              shared_ptr<const DetectorPeakResponse> drf,
                               std::shared_ptr<const deque< std::shared_ptr<const PeakDef> > > existingPeaks,
                               const vector<ReferenceLineInfo> displayed,
                               const bool setColor,
                               std::shared_ptr<std::vector<std::shared_ptr<const PeakDef> > > resultpeaks,
                               std::function<void(void)> callback,
                               const std::string sessionID,
                               const bool singleThread,
                               std::shared_ptr<const PeakFitDetPrefs> fitPrefs,
                               std::shared_ptr<const std::atomic<bool>> cancel_flag )
{
  Wt::WServer *server = Wt::WServer::instance();
  if( !server )  //shouldnt ever happen,
    return;

  std::shared_ptr<const SpecUtils::Measurement> data = weak_data.lock();

  // When `sessionID` is empty the caller (e.g. AppUtils::run_on_ioservice) owns
  // result delivery and posting completion back to the session; we just fill
  // `*resultpeaks` and return.
  const bool post_back = !sessionID.empty() && static_cast<bool>(callback);

  if( !data || !resultpeaks )
  {
    if( post_back )
      server->post( sessionID, callback );
    return;
  }

  auto results = make_shared<vector<shared_ptr<const PeakDef>>>();

  try
  {
    *results = ExperimentalAutomatedPeakSearch::search_for_peaks( data, drf, existingPeaks, singleThread, fitPrefs, cancel_flag );
    // The search's peaks become the user's: fit them like any other (the user's existing peaks are kept).
    {
      std::set<const PeakDef *> keep;
      if( existingPeaks )
      {
        for( const shared_ptr<const PeakDef> &p : *existingPeaks )
          keep.insert( p.get() );
      }
      *results = ExperimentalAutomatedPeakSearch::refit_sparse_rois( *results, data,
                                     PeakFitUtils::effective_det_type( fitPrefs, data, nullptr ), keep );
    }
    *results = assign_srcs_from_ref_lines( data, *results, displayed, setColor, false, true );
  }catch( std::exception &e )
  {
    string msg = "InterSpec::search_for_peaks_worker(): caught exception: '";
    msg += e.what();
    msg += "'";

#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, msg.c_str() );
#else
    cerr << msg << endl;
#endif
  }//try / catch

  if( post_back )
  {
    server->post( sessionID, [callback,results,resultpeaks](){
      if( resultpeaks )
        *resultpeaks = *results;
      callback();
    } );
  }else
  {
    *resultpeaks = *results;
  }
}//void search_for_peaks_worker(...)

  
std::vector<std::shared_ptr<const PeakDef>> assign_srcs_from_ref_lines( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                     const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                                     const ReferencePhotopeakDisplay * const refwidget,
                                     const bool setColor,
                                     const bool showingEscapePeakFeature,
                                     const bool only_peaks_with_no_src )
{
  if( !data || !refwidget || peaks.empty() )
    return peaks;
  
  const ReferenceLineInfo &currentNuclide = refwidget->currentlyShowingNuclide();
  vector<ReferenceLineInfo> displayed = refwidget->persistedNuclides();
  if( currentNuclide.m_validity == ReferenceLineInfo::InputValidity::Valid )
    displayed.insert( displayed.begin(), currentNuclide );
  
  if( displayed.empty() )
    return peaks;
  
  return assign_srcs_from_ref_lines( data, peaks, displayed, setColor,
                                    showingEscapePeakFeature, only_peaks_with_no_src );
}//assign_srcs_from_ref_lines(....)
  
  
vector<shared_ptr<const PeakDef>> assign_srcs_from_ref_lines( const std::shared_ptr<const SpecUtils::Measurement> &data,
                                  const std::vector<std::shared_ptr<const PeakDef>> &input_peaks,
                                  const vector<ReferenceLineInfo> &displayed,
                                  const bool setColor,
                                  const bool showingEscapePeakFeature,
                                  const bool only_peaks_with_no_src )
{
  if( input_peaks.empty() || !data || displayed.empty() )
    return input_peaks;
  
  auto answerpeaks = make_shared< deque< shared_ptr<const PeakDef> > >();
  vector< shared_ptr<PeakDef> > unassignedpeaks;
  
  for( const auto &p : input_peaks )
  {
    if( only_peaks_with_no_src && p->hasSourceGammaAssigned() )
      answerpeaks->push_back( p );
    else
      unassignedpeaks.push_back( make_shared<PeakDef>( *p ) );
  }
  
  auto peak_less_than_by_energy = [](const shared_ptr<const PeakDef> &lhs, const shared_ptr<const PeakDef> &rhs) -> bool {
    return lhs->mean() < rhs->mean();
  };
  std::sort( begin(*answerpeaks), end(*answerpeaks), peak_less_than_by_energy );
  
  auto peak_less_than_by_amp = [](const shared_ptr<PeakDef> &lhs, const shared_ptr<PeakDef> &rhs) -> bool {
    return lhs->peakArea() > rhs->peakArea();
  };
  std::sort( begin(unassignedpeaks), end(unassignedpeaks), peak_less_than_by_amp );
  
  
  for( shared_ptr<PeakDef> peak : unassignedpeaks )
  {
    unique_ptr<pair<PeakModel::PeakShrdPtr,string>> addswap
           = assign_nuc_from_ref_lines( *peak, answerpeaks, data, displayed, setColor, showingEscapePeakFeature );
    
    if( addswap )  //The assignment caused a better assignment to be made for a previously existing peak.
    {
      auto pos = std::find( begin(*answerpeaks), end(*answerpeaks), addswap->first );
      if( pos != end(*answerpeaks) )
      {
        shared_ptr<const PeakDef> &oldpeak = *pos;
        auto moddedOldPeak = make_shared<PeakDef>( *oldpeak );
        
        PeakModel::SetGammaSource res = PeakModel::setNuclideXrayReaction( *moddedOldPeak, addswap->second, 1.0 );
        oldpeak = moddedOldPeak;
        if( (res == PeakModel::SetGammaSource::NoSourceChange) || (res == PeakModel::SetGammaSource::FailedSourceChange) )
        {
#if( PERFORM_DEVELOPER_CHECKS )
          log_developer_error( __func__, "A suggested change to a peak did not result in a change - prob shouldnt have happened." );
#endif
        }
      }else
      {
#if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, "A suggested peak to change was not in the input - logic error!" );
#endif
      }//if( pos != end(*answerpeaks) ) / else
    }//if( addswap )
    
    
    auto sorted_pos = std::lower_bound( begin(*answerpeaks), end(*answerpeaks), peak, peak_less_than_by_energy );
    answerpeaks->insert( sorted_pos, peak );

    assert( std::is_sorted( begin(*answerpeaks), end(*answerpeaks), peak_less_than_by_energy ) );
    //answerpeaks->push_back( peak );
    //std::sort( begin(*answerpeaks), end(*answerpeaks), peak_less_than_by_energy );
  }//for( PeakDef peak : unassignedpeaks )
  
  return vector<shared_ptr<const PeakDef>>( begin(*answerpeaks), end(*answerpeaks) );
}//void assign_srcs_from_ref_lines(...)
  
  
void refit_peaks_from_right_click( InterSpec * const interspec, const double rightClickEnergy, const RefitPeakType type )
{
  if( type == RefitPeakType::WithDrfFwhm )
  {
    PeakSearchGuiUtils::refit_peaks_with_drf_fwhm( interspec, rightClickEnergy );
    return;
  }

  refit_peaks_from_right_click( interspec->peakModel(),
                                interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ),
                                interspec->measurment( SpecUtils::SpectrumType::Foreground ),
                                rightClickEnergy, type );
}//void refit_peaks_from_right_click( InterSpec *, ... )


void refit_peaks_from_right_click( const std::shared_ptr<PeakModel> &model,
                                   const std::shared_ptr<const SpecUtils::Measurement> &data,
                                   const std::shared_ptr<const SpecMeas> &prefsMeas,
                                   const double rightClickEnergy,
                                   const RefitPeakType type )
{
  assert( type != RefitPeakType::WithDrfFwhm );

  try
  {
    if( !model || !data || !prefsMeas ) //shouldnt ever happen
    {
      passMessage( "No data loaded to refit", WarningWidget::WarningMsgInfo );
      return;
    }

    //shared_ptr<const PeakDef> peak = interspec->nearestPeak( rightClickEnergy );
    shared_ptr<const PeakDef> peak = model->nearestPeak( rightClickEnergy );
    if( !peak )
    {
      passMessage( "There was no peak to refit", WarningWidget::WarningMsgInfo );
      return;
    }
    
    vector<PeakDef> inputPeak, outputPeak;
    const vector<shared_ptr<const PeakDef>> peaksInRoi = model->peaksSharingRoi( peak );
    const vector<shared_ptr<const PeakDef>> peaksNotInRoi = model->peaksNotSharingRoi( peak );
    
    assert( peaksInRoi.size() >= 1 );
    
    for( const auto &m : peaksInRoi )
      inputPeak.push_back( *m );

    std::sort( inputPeak.begin(), inputPeak.end(), &PeakDef::lessThanByMean );

    if( inputPeak.size() > 1 )
    {
      const shared_ptr<const DetectorPeakResponse> &detector = prefsMeas->detector();
      
      vector<shared_ptr<const PeakDef>> result;
      WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
      
      if( type == RefitPeakType::RoiAgressive )
        fit_options |= PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent;

      shared_ptr<const PeakFitDetPrefs> fitPrefs = prefsMeas->peakFitDetPrefs();
      if( !fitPrefs && detector )
        fitPrefs = detector->peakFitDetPrefs();
      assert( fitPrefs );
      const PeakFitUtils::CoarseResolutionType det_type
        = PeakFitUtils::effective_det_type( fitPrefs, data, prefsMeas );

      result = refitPeaksThatShareROI( data, detector, peaksInRoi, det_type, fit_options );
      

      if( result.size() == inputPeak.size() )
      {
        for( const auto &m : peaksNotInRoi )
          result.push_back( m );

        std::sort( begin(result), end(result), &PeakDef::lessThanByMeanShrdPtr );
        model->setPeaks( result );
        return;
      }else
      {
        cerr << "refit_peaks_from_right_click was not successful" << endl;
      }//if( result.size() == inputPeak.size() ) / else
    }//if( inputPeak.size() > 1 )
    
    
    //  const double lowE = peak->mean() - 0.1;
    //  const double upE = peak->mean() + 0.1;
    const double lowE = inputPeak.front().mean() - 0.1;
    const double upE = inputPeak.back().mean() + 0.1;
    const double ncausalitysigma = 0.0;
    const double stat_threshold  = 0.0;
    const double hypothesis_threshold = 0.0;
    
    const bool isRefit = true;
    shared_ptr<const PeakFitDetPrefs> refitPrefs = prefsMeas->peakFitDetPrefs();
    if( !refitPrefs )
    {
      const shared_ptr<const DetectorPeakResponse> &det = prefsMeas->detector();
      if( det )
        refitPrefs = det->peakFitDetPrefs();
    }

    assert( refitPrefs );
    const PeakFitUtils::CoarseResolutionType refitDetType
      = PeakFitUtils::effective_det_type( refitPrefs, data, prefsMeas );

    WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    
    switch( type )
    {
      case RefitPeakType::Standard:
        // No options to add
        break;
        
      case RefitPeakType::Delicate:
        fit_options |= PeakFitLM::PeakFitLMOptions::SmallRefinementOnly;
        break;
        
      case RefitPeakType::WithDrfFwhm:
        assert( 0 );
        break;
        
      case RefitPeakType::RoiAgressive:
        assert( inputPeak.size() > 1 );
        fit_options |= PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent;
        break;
    }//switch( type )
    
    if( type == RefitPeakType::RoiAgressive )
      fit_options |= PeakFitLM::PeakFitLMOptions::AllPeakFwhmIndependent;

    outputPeak = fitPeaksInRange( lowE, upE, ncausalitysigma, stat_threshold,
                                 hypothesis_threshold, inputPeak, data, fit_options, refitDetType );
    if( outputPeak.size() != inputPeak.size() )
    {
      WStringStream msg;
      msg << "Failed to refit peak (became insignificant), from "
      << int(inputPeak.size()) << " to " << int(outputPeak.size()) << " peaks";
      passMessage( msg.str(), WarningWidget::WarningMsgInfo );
      return;
    }//if( outputPeak.size() != 1 )
    
    if( inputPeak.size() > 1 )
    {
      for( const shared_ptr<const PeakDef> &p : peaksNotInRoi )
        outputPeak.push_back( *p );

      std::sort( begin(outputPeak), end(outputPeak), &PeakDef::lessThanByMean );
      model->setPeaks( outputPeak );
    }else
    {
      assert( !outputPeak.empty() );
      
      model->updatePeak( peak, outputPeak[0] );
    }//if( inputPeak.size() > 1 )
  }catch( std::exception &e )
  {
    passMessage( "Sorry, error encountered refitting ROI.", WarningWidget::WarningMsgInfo );
    cerr << "Error encountered refitting ROI: " << e.what() << endl;
  }
}//void refit_peaks_from_right_click(...)

  
void refit_peaks_with_drf_fwhm( InterSpec * const interspec, const double rightClickEnergy )
{
  try
  {
    interspec->useMessageResourceBundle( "PeakSearchGuiUtils" );
    
    const std::shared_ptr<PeakModel> model = interspec->peakModel();
    const shared_ptr<const SpecUtils::Measurement> data = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    const shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground);
    
    
    if( !model || !data || !foreground ) //shouldnt ever happen
    {
      passMessage( "No data loaded to refit peaks", WarningWidget::WarningMsgInfo );
      return;
    }
    
    shared_ptr<const DetectorPeakResponse> drf = foreground->detector();
    if( !drf || !drf->hasResolutionInfo() )
    {
      const WString title = WString::tr("psgu-fwhm-info-needed-title");
      const WString content = WString::tr( !!drf ? "psgu-fwhm-info-needed-has-det-eff" : "psgu-fwhm-info-needed-no-det-eff" );
      
      SimpleDialog *msg = SimpleDialog::make( title, content );
      // Setting object name of the SimpleDialog causes a javascript error - so we'll set
      //  the SimpleDialog contents name, and then get the dialog from that.
      //  This is all for undo/redo support, so we dont have to store a pointer to the dialog
      //  somewhere.
      msg->contents()->setObjectName( "AskToFitFwhmDialog" );
      msg->rejectWhenEscapePressed();
      WPushButton *yes_btn = msg->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
      WPushButton *no_btn = msg->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
      
      no_btn->clicked().connect( no_btn, [interspec,rightClickEnergy](){
        auto undo = [interspec,rightClickEnergy](){
          refit_peaks_with_drf_fwhm( interspec, rightClickEnergy );
        };
        auto redo = [](){
          auto w = dynamic_cast<WContainerWidget *>( wApp->findWidget("AskToFitFwhmDialog") );
          WWidget *p = w ? w->parent() : nullptr;
          WWidget *pp = p ? p->parent() : nullptr;
          WWidget *ppp = pp ? pp->parent() : nullptr;
          SimpleDialog *d = dynamic_cast<SimpleDialog *>( ppp );

          if( d )
            d->done(Wt::DialogCode::Accepted);
          wApp->doJavaScript( "document.querySelectorAll('.Wt-dialogcover').forEach(function(e){e.style.display='none';});" );
        };

        UndoRedoManager *undoManager = interspec->undoRedoManager();
        if( undoManager && undoManager->canAddUndoRedoNow() )
          undoManager->addUndoRedoStep( undo, redo, "Cancel refit peak with DRF FWHM." );
      } );
      
      
      yes_btn->clicked().connect( yes_btn, [interspec,rightClickEnergy](){
        MakeFwhmForDrfWindow *window = interspec->fwhmFromForegroundWindow(true);
        if( window )
        {
          window->tool()->updatedDrf().connect(
            [interspec, rightClickEnergy](){ refit_peaks_with_drf_fwhm( interspec, rightClickEnergy ); }
          );
        }//if( window )

        auto undo = [interspec,rightClickEnergy](){
          interspec->deleteFwhmFromForegroundWindow();
          refit_peaks_with_drf_fwhm( interspec, rightClickEnergy );
        };
        auto redo = [interspec,rightClickEnergy](){
          auto w = dynamic_cast<WContainerWidget *>( wApp->findWidget("AskToFitFwhmDialog") );
          WWidget *p = w ? w->parent() : nullptr;
          WWidget *pp = p ? p->parent() : nullptr;
          WWidget *ppp = pp ? pp->parent() : nullptr;
          SimpleDialog *d = dynamic_cast<SimpleDialog *>( ppp );
          if( d )
            d->done(Wt::DialogCode::Accepted);
          wApp->doJavaScript( "document.querySelectorAll('.Wt-dialogcover').forEach(function(e){e.style.display='none';});" );

          MakeFwhmForDrfWindow *window = interspec->fwhmFromForegroundWindow(true);
          if( window )
          {
            window->tool()->updatedDrf().connect(
              [interspec, rightClickEnergy](){ refit_peaks_with_drf_fwhm( interspec, rightClickEnergy ); }
            );
          }//if( window )
        };

        UndoRedoManager *undoManager = interspec->undoRedoManager();
        if( undoManager && undoManager->canAddUndoRedoNow() )
          undoManager->addUndoRedoStep( undo, redo, "Start fit FWHM function." );
      } );
      
      return;
    }//if( !drf || !drf->hasResolutionInfo() )
    
    shared_ptr<const PeakDef> peak = model->nearestPeak( rightClickEnergy );
    if( !peak )
    {
      passMessage( "There was no peak to refit with fixed FWHM", WarningWidget::WarningMsgInfo );
      return;
    }
    
    UndoRedoManager::PeakModelChange peak_undo_creator;
    
    vector<PeakDef> inputPeak, outputPeak;
    const vector<shared_ptr<const PeakDef>> peaksInRoi = model->peaksSharingRoi( peak );
    const vector<shared_ptr<const PeakDef>> peaksNotInRoi  = model->peaksNotSharingRoi( peak );
    
    assert( peaksInRoi.size() >= 1 );
    
    for( const auto &m : peaksInRoi )
    {
      PeakDef p = *m;
      
      if( p.gausPeak() )
      {
        p.setSigma( drf->peakResolutionSigma(p.mean()) );
        p.setSigmaUncert( 0.0 );
        //p.setSigmaUncert( ... DRF FWHM uncert not implemented ... )
        p.setFitFor( PeakDef::CoefficientType::Sigma, false );
      }//if( p.gausPeak() )
      
      inputPeak.push_back( p );
    }

    
    std::sort( inputPeak.begin(), inputPeak.end(), &PeakDef::lessThanByMean );
    
    if( inputPeak.size() > 1 )
    {
      const shared_ptr<const DetectorPeakResponse> &detector = foreground->detector();
      WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
      //fit_options |= PeakFitLM::PeakFitLMOptions::MediumRefinementOnly;

      shared_ptr<const PeakFitDetPrefs> drfFitPrefs = foreground->peakFitDetPrefs();
      if( !drfFitPrefs && detector )
        drfFitPrefs = detector->peakFitDetPrefs();
      assert( drfFitPrefs );
      const PeakFitUtils::CoarseResolutionType drfDetType
        = PeakFitUtils::effective_det_type( drfFitPrefs, data, foreground );

      vector<shared_ptr<const PeakDef>> peaksToFit;
      for( const PeakDef &p : inputPeak )
        peaksToFit.push_back( make_shared<PeakDef>( p ) );

      vector<shared_ptr<const PeakDef>> result = refitPeaksThatShareROI( data, detector, peaksToFit, drfDetType, fit_options );

      if( result.size() == inputPeak.size() )
      {
        for( const shared_ptr<const PeakDef> &p : peaksNotInRoi )
          result.push_back( p );
        std::sort( begin(result), end(result), &PeakDef::lessThanByMeanShrdPtr );
        model->setPeaks( result );
        return;
      }else
      {
        cerr << "refit_peaks_with_drf_fwhm was not successful" << endl;
      }//if( result.size() == inputPeak.size() ) / else
    }//if( inputPeak.size() > 1 )
    
    
    //  const double lowE = peak->mean() - 0.1;
    //  const double upE = peak->mean() + 0.1;
    const double lowE = inputPeak.front().mean() - 0.1;
    const double upE = inputPeak.back().mean() + 0.1;
    const double ncausalitysigma = 0.0;
    const double stat_threshold  = -1000.0;
    const double hypothesis_threshold = -1000.0;
    
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    shared_ptr<const PeakFitDetPrefs> drfFallbackPrefs = foreground->peakFitDetPrefs();
    if( !drfFallbackPrefs && drf )
      drfFallbackPrefs = drf->peakFitDetPrefs();
    const PeakFitUtils::CoarseResolutionType drfFallbackDetType
      = PeakFitUtils::effective_det_type( drfFallbackPrefs, data, foreground );
    outputPeak = fitPeaksInRange( lowE, upE, ncausalitysigma, stat_threshold,
                                 hypothesis_threshold, inputPeak, data, fit_options, drfFallbackDetType );
    if( outputPeak.size() != inputPeak.size() )
    {
      const WString msg = WString::tr("psgu-fwhm-fit-fail")
                            .arg( static_cast<int>(inputPeak.size()) )
                            .arg( static_cast<int>(outputPeak.size()) );
      
      passMessage( msg, WarningWidget::WarningMsgInfo );
      return;
    }//if( outputPeak.size() != 1 )
    
    if( inputPeak.size() > 1 )
    {
      for( const shared_ptr<const PeakDef> &p : peaksNotInRoi )
        outputPeak.push_back( *p );
      std::sort( begin(outputPeak), end(outputPeak), &PeakDef::lessThanByMean );
      model->setPeaks( outputPeak );
    }else
    {
      assert( !outputPeak.empty() );
      
      model->updatePeak( peak, outputPeak[0] );
    }//if( inputPeak.size() > 1 )
  }catch( std::exception &e )
  {
    passMessage( "Sorry, error encountered refitting ROI with fixed FWHM.", WarningWidget::WarningMsgInfo );
    cerr << "Error encountered refitting ROI: " << e.what() << endl;
  }
}//void refit_peaks_with_drf_fwhm( InterSpec * const interspec, const double rightClickEnergy )

  
std::pair<std::unique_ptr<ReferenceLineInfo>,int> reference_line_near_peak( InterSpec * const interspec,
                                          const PeakDef &peak,
                                          const bool only_nuclide,
                                          const std::string &ref_line_hint )
{
  auto refLineTool = interspec->referenceLinesWidget();
  
  const double mean  = peak.gausPeak() ? peak.mean()
                                       : (((peak.mean() > peak.lowerX()) && (peak.mean() < peak.upperX()))
                                           ? peak.mean()
                                           : 0.5*(peak.lowerX() + peak.upperX()));
  const double sigma = peak.gausPeak() ? peak.sigma() :  0.25f*peak.roiWidth();
  const double lx = peak.lowerX(), ux = peak.upperX();
    
  double largest_w = -9999, best_energy = -1.0f;
  
  vector<ReferenceLineInfo> showingNucs;
  
  string parent = ref_line_hint;
  
  const RefLineDynamic * const dynamicRefLineTool = interspec->refLineDynamic();
  if( !parent.empty() && dynamicRefLineTool && dynamicRefLineTool->isActive() )
  {
    const size_t pos = parent.find(';');
    if( pos != string::npos )
      parent = parent.substr(0,pos);
    SpecUtils::trim(parent);
    
    const shared_ptr<vector<pair<double,ReferenceLineInfo>>> dynamic_ref_lines = dynamicRefLineTool->current_lines();
    if( dynamic_ref_lines )
    {
      for( size_t i = 0; showingNucs.empty() && (i < dynamic_ref_lines->size()); ++i )
      {
        const ReferenceLineInfo &ref_line = (*dynamic_ref_lines)[i].second;
        if( SpecUtils::iequals_ascii(ref_line.m_input.m_input_txt, parent) )
          showingNucs.push_back( ref_line );
      }//
    }//if( dynamic_ref_lines )
  }//if( check kinetic ref lines )
  
  if( refLineTool )
  {
    vector<ReferenceLineInfo> user_lines = refLineTool->showingNuclides();
    if( showingNucs.empty() )
      showingNucs = std::move(user_lines);
    else
      showingNucs.insert( end(showingNucs), begin(user_lines), end(user_lines) );
  }//if( refLineTool )
  
  size_t best_info_index = showingNucs.size();
  size_t best_line_index = 0;
  
  for( size_t info_index = 0; info_index < showingNucs.size(); ++info_index )
  {
    const ReferenceLineInfo &info = showingNucs[info_index];
    for( size_t line_index = 0; line_index < info.m_ref_lines.size(); ++line_index )
    {
      const ReferenceLineInfo::RefLine &l = info.m_ref_lines[line_index];
      
      if( only_nuclide
         && (!l.m_parent_nuclide
             || ((l.m_particle_type != ReferenceLineInfo::RefLine::Particle::Gamma)
                 && (l.m_particle_type != ReferenceLineInfo::RefLine::Particle::Xray) )) )
      {
        // Only consider lines who have a nuclide parent, and are a Gamma or Xray
        continue;
      }
      
      const double dist = fabs( l.m_energy - mean );
      const double w = l.m_normalized_intensity / (0.25*sigma + dist);
      
      if( (w > largest_w) && (l.m_energy < ux) && (l.m_energy > lx) && (dist < 5*sigma) )
      {
        largest_w = w;
        best_energy = l.m_energy;
        
        best_info_index = info_index;
        best_line_index = line_index;
      }//if( best candidate so far )
    }//for( const ReferenceLineInfo::RefLine &line : info.m_ref_lines )
    
    // If we have a source reference line info from the UI, and we found a matching candidate from that set
    //   of lines, we will use that.
    if( !parent.empty() && (best_info_index == info_index) && SpecUtils::iequals_ascii(info.m_input.m_input_txt, parent) )
      break;
  }//for( size_t info_index = 0; info_index < showingNucs.size(); ++info_index )
    
  if( (largest_w > 0) && (best_energy > 0) && (best_info_index < showingNucs.size()) )
  {
    const ReferenceLineInfo &best_info = showingNucs[best_info_index];
    assert( best_line_index < best_info.m_ref_lines.size() );
    return pair<unique_ptr<ReferenceLineInfo>,int>( make_unique<ReferenceLineInfo>(best_info),
                                                   static_cast<int>(best_line_index) );
  }
  
  return pair<unique_ptr<ReferenceLineInfo>,int>( nullptr, -1 );
}//reference_line_near_peak(...)
  

float source_or_reference_line_near_peak_energy( InterSpec * const interspec, const PeakDef &peak,
                                                const std::string &ref_line_hint )
{
  if( !interspec )
    return -999.9f;
  
  try
  {
    return peak.gammaParticleEnergy();
  }catch( std::exception & )
  {
  }
  
  const bool only_nucs = false;
  pair<unique_ptr<ReferenceLineInfo>,int> refline
                              = reference_line_near_peak( interspec, peak, only_nucs, ref_line_hint );
  
  if( !refline.first || refline.second < 0 )
    return -999.9f;
  
  const ReferenceLineInfo::RefLine &line = refline.first->m_ref_lines[refline.second];
  
  return static_cast<float>( line.m_energy );
}//float source_or_reference_line_near_peak_energy( InterSpec * const interspec, const PeakDef &peak )

  
  
tuple<const SandiaDecay::Nuclide *, double, float>
    nuclide_reference_line_near( InterSpec *viewer, const float energy, const std::string &hint_parent )
{
  double sigma = estimate_FWHM_of_foreground( energy );
  
  // For HPGe zoomed out, its really hard to be within the 5-peak-sigmas of the reference
  //  line that `reference_line_near_peak(...)` requires, so we'll also take into account
  //  the number of pixels a peak would show up as.
  //  Note: `SpectrumChartD3.prototype.updateMouseCoordText(...)` basically requires within 10px
  const shared_ptr<const SpecUtils::Measurement> hist
                = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
      
  const bool isHPGe = PeakFitUtils::is_likely_high_res(viewer);
      
  if( isHPGe )
  {
    double xmin, xmax, ymin, ymax;
    viewer->displayedSpectrumRange( xmin, xmax, ymin, ymax );
    
    const int ww = viewer->renderedWidth();
    
    if( (xmin < xmax) && ((xmax - xmin) > 50.0) && (ww > 200) )
    {
      // Will assume chart plot-area is 100px narrower than total window (unchecked).
      const double keV_per_pixel = (xmax - xmin) / (ww - 100);
      // set peak-sigma to be 2 pixels, giving us to require 10 pixels of accuracy from the user
      sigma = std::max( sigma, 2.0*keV_per_pixel );
    }//if( x-range and render size seem reasonable )
  }//if( isHPGe )
      
  PeakDef tmppeak( energy, std::max(sigma,0.1), 100.0 );
  
  const pair<unique_ptr<ReferenceLineInfo>,int> refline
        = reference_line_near_peak( viewer, tmppeak, true, hint_parent );
  
  if( !refline.first || (refline.second < 0) )
    return tuple<const SandiaDecay::Nuclide *, double, float>( nullptr, 0.0, 0.0f );
  
  assert( refline.second < static_cast<int>(refline.first->m_ref_lines.size()) );
  ReferenceLineInfo::RefLine &line = refline.first->m_ref_lines[refline.second];
  
  const SandiaDecay::Nuclide *nuc = line.m_parent_nuclide;
  if( !nuc )
    return tuple<const SandiaDecay::Nuclide *, double, float>( nullptr, 0.0, 0.0f );
  
  
  double age = -1.0;
  const string &age_str = refline.first->m_input.m_age;
  if( !age_str.empty() )
  {
    try
    {
      age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( age_str, nuc ? nuc->halfLife : -1.0 );
    }catch( std::exception )
    {
      assert( 0 );
    }
  }//if( !age_str.empty() )
  
  return tuple<const SandiaDecay::Nuclide *, double, float>(line.m_parent_nuclide, age, line.m_energy);
}//nuclide_reference_line_near(...)
  
  
float estimate_FWHM_of_foreground( const float energy )
{
  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( !viewer )
    return 0.0f;
  
  const std::shared_ptr<PeakModel> peakmodel = viewer->peakModel();
  assert( peakmodel );
  if( !peakmodel )
    return 0.0f;
  
  const auto peaks = peakmodel->peakVec();
  const auto user_lb = std::lower_bound( begin(peaks), end(peaks), PeakDef(energy,1.0,1.0), &PeakDef::lessThanByMean );
  const auto user_ub = (user_lb == end(peaks)) ? end(peaks) : user_lb + 1;
  if( (user_lb != end(peaks)) && (user_ub != end(peaks)) && user_lb->gausPeak() && user_ub->gausPeak() )
  {
    //Linearly interpolate between peaks ... should probably upgrade to interpolating based on sqrt(energy) between them.
    const double lower_fwhm = user_lb->fwhm();
    const double upper_fwhm = user_ub->fwhm();
    const double lower_energy = user_lb->mean();
    const double upper_energy = user_ub->mean();
    const double fraction = (energy - lower_energy) / (upper_energy - lower_energy);
      
    return static_cast<float>( lower_fwhm + fraction*(upper_fwhm - lower_fwhm) );
  }
    
  std::shared_ptr<SpecMeas> specmeas = viewer->measurment(SpecUtils::SpectrumType::Foreground);

  std::shared_ptr<DetectorPeakResponse> drf = specmeas ? specmeas->detector() : nullptr;
  if( drf && drf->hasResolutionInfo() )
    return drf->peakResolutionFWHM(energy);

  // Below here we use `specmeas` directly, so bail if there's no foreground.
  if( !specmeas )
    return PeakFitUtils::hpge_fwhm_fcn( energy );

  // Check auto-fit peaks
  const set<int> &dispSamples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
  auto hintPeaks = specmeas->automatedSearchPeaks( dispSamples );
  if( hintPeaks && !hintPeaks->empty() )
  {
    SpecMeas::PeakDeque autopeaks( begin(*hintPeaks), end(*hintPeaks) );
    std::sort( begin(autopeaks), end(autopeaks), &PeakDef::lessThanByMeanShrdPtr ); //just to make sure
    
    auto dummy_peak = make_shared<const PeakDef>(energy,1.0,1.0);
    const auto hint_lb = std::lower_bound( begin(autopeaks), end(autopeaks), dummy_peak, &PeakDef::lessThanByMeanShrdPtr );
    const auto hint_ub = hint_lb==end(autopeaks) ? end(autopeaks) : hint_lb + 1;
    if( (hint_lb != end(autopeaks)) && (hint_ub != end(autopeaks)) && (*hint_lb)->gausPeak() && (*hint_ub)->gausPeak() )
    {
      //Linearly interpolate between peaks ... should probably upgrade to interpolating based on sqrt(energy) between them.
      const double lower_fwhm = (*hint_lb)->fwhm();
      const double upper_fwhm = (*hint_ub)->fwhm();
      const double lower_energy = (*hint_lb)->mean();
      const double upper_energy = (*hint_ub)->mean();
      const double fraction = (energy - lower_energy) / (upper_energy - lower_energy);
      
      return static_cast<float>( lower_fwhm + fraction*(upper_fwhm - lower_fwhm) );
    }
  }//if( hintPeaks && !hintPeaks->empty() )
    
    
  if( !peaks.empty() )
  {
    const PeakDef &refpeak = (user_lb!=end(peaks) ? *user_lb : (peaks.front().mean() > energy) ? peaks.front() : peaks.back());
    const double ref_width = refpeak.gausPeak() ? refpeak.fwhm() : 0.25f*refpeak.roiWidth();
    const double ref_energy = refpeak.gausPeak() ? refpeak.mean() : 0.5*(refpeak.upperX() + refpeak.lowerX());
    
    return static_cast<float>( ref_width*sqrt(energy/ref_energy) );
  }//if( !peaks.empty() )
  
  const shared_ptr<const SpecUtils::Measurement> meas
                              = viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  const bool isHPGe = PeakFitUtils::is_likely_high_res( viewer );
  
  try
  {
    const string datadir = InterSpec::staticDataDirectory();
    string drf_dir = SpecUtils::append_path(datadir, "GenericGadrasDetectors/HPGe 40%" );
    
    if( !isHPGe )
      drf_dir = SpecUtils::append_path(datadir, "GenericGadrasDetectors/NaI 1x1" );
    
    drf = make_shared<DetectorPeakResponse>();
    drf->fromGadrasDirectory( drf_dir );
    
    return drf->peakResolutionFWHM(energy);
  }catch(...)
  {
  }
  
  if( !isHPGe )
    return 2.35482f*17.5f*sqrt(energy/661.0f);
  return 2.35482f*0.67f*sqrt(energy/661.0f);
}//float estimate_FWHM_of_foreground( const float energy )
  
  
void refit_peak_with_photopeak_mean( InterSpec * const interspec,
                                    const double rightClickEnergy,
                                    const string &ref_line_hint )
{
  try
  {
    interspec->useMessageResourceBundle( "PeakSearchGuiUtils" );
    
    const std::shared_ptr<PeakModel> model = interspec->peakModel();
    const shared_ptr<const SpecUtils::Measurement> data = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
    const shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground);
    
    shared_ptr<const PeakDef> peak = model->nearestPeak( rightClickEnergy );
    if( !peak )
    {
      passMessage( WString::tr("psgu-no-peak-near-right-click-msg"), WarningWidget::WarningMsgInfo );
      return;
    }
    
    const float energy = source_or_reference_line_near_peak_energy( interspec, *peak, ref_line_hint );
    if( energy < 10 )
    {
      passMessage( WString::tr("psgu-no-ref-line-near-peak-msg"), WarningWidget::WarningMsgInfo );
      return;
    }
  
    UndoRedoManager::PeakModelChange peak_undo_creator;
  
    vector<PeakDef> inputPeak;
    const vector<shared_ptr<const PeakDef>> peaksInRoi = model->peaksSharingRoi( peak );
    const vector<shared_ptr<const PeakDef>> peaksNotInRoi = model->peaksNotSharingRoi( peak );
  
    assert( peaksInRoi.size() >= 1 );
  
    for( const auto &m : peaksInRoi )
    {
      PeakDef p = *m;
    
      if( m == peak )
      {
        p.setMean( energy );
        p.setMeanUncert( 0.0 );
        p.setFitFor( PeakDef::CoefficientType::Mean, false );
        
        //Should we also assign the source gamma to be the same as the reference line?
      }//if( m == peak )
    
      inputPeak.push_back( p );
    }//for( const auto &m : peaksInRoi )

  
    std::sort( begin(inputPeak), end(inputPeak), &PeakDef::lessThanByMean );

    if( inputPeak.size() > 1 )
    {
      const shared_ptr<const DetectorPeakResponse> &detector = foreground->detector();
      WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
      fit_options |= PeakFitLM::PeakFitLMOptions::SmallRefinementOnly; //not sure if this matters - or maybe its better to not have this option

      shared_ptr<const PeakFitDetPrefs> ppFitPrefs = foreground->peakFitDetPrefs();
      if( !ppFitPrefs && detector )
        ppFitPrefs = detector->peakFitDetPrefs();
      assert( ppFitPrefs );
      const PeakFitUtils::CoarseResolutionType ppDetType
        = PeakFitUtils::effective_det_type( ppFitPrefs, data, foreground );

      vector<shared_ptr<const PeakDef>> peaksToFit;
      for( const PeakDef &p : inputPeak )
        peaksToFit.push_back( make_shared<PeakDef>( p ) );

      vector<shared_ptr<const PeakDef>> result = refitPeaksThatShareROI( data, detector, peaksToFit, ppDetType, fit_options );

      if( result.size() == inputPeak.size() )
      {
        for( const shared_ptr<const PeakDef> &p : peaksNotInRoi )
          result.push_back( p );
        std::sort( begin(result), end(result), &PeakDef::lessThanByMeanShrdPtr );
        model->setPeaks( result );
        return;
      }else
      {
        cerr << "refit_peak_with_photopeak_mean was not successful" << endl;
      }//if( result.size() == inputPeak.size() ) / else
    }//if( inputPeak.size() > 1 )
  
  
    //  const double lowE = peak->mean() - 0.1;
    //  const double upE = peak->mean() + 0.1;
    const double lowE = inputPeak.front().mean() - 0.1;
    const double upE = inputPeak.back().mean() + 0.1;
    const double ncausalitysigma = 0.0;
    const double stat_threshold  = 0;
    const double hypothesis_threshold = 0;
  
    Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
    shared_ptr<const PeakFitDetPrefs> ppFallbackPrefs = foreground->peakFitDetPrefs();
    if( !ppFallbackPrefs )
    {
      const shared_ptr<const DetectorPeakResponse> &det = foreground->detector();
      if( det )
        ppFallbackPrefs = det->peakFitDetPrefs();
    }
    const PeakFitUtils::CoarseResolutionType ppDetType
      = PeakFitUtils::effective_det_type( ppFallbackPrefs, data, foreground );
    vector<PeakDef> outputPeak = fitPeaksInRange( lowE, upE, ncausalitysigma, stat_threshold,
                               hypothesis_threshold, inputPeak, data, fit_options, ppDetType );
    if( outputPeak.size() != inputPeak.size() )
    {
      WString msg = WString::tr("psgu-failed-refit-after-fixing-mean")
        .arg( static_cast<int>(inputPeak.size()) )
        .arg( static_cast<int>(outputPeak.size()) );
      passMessage( msg, WarningWidget::WarningMsgInfo );
      return;
    }//if( outputPeak.size() != 1 )
  
    if( inputPeak.size() > 1 )
    {
      for( const shared_ptr<const PeakDef> &p : peaksNotInRoi )
        outputPeak.push_back( *p );
      std::sort( begin(outputPeak), end(outputPeak), &PeakDef::lessThanByMean );
      model->setPeaks( outputPeak );
    }else
    {
      assert( !outputPeak.empty() );
    
      model->updatePeak( peak, outputPeak[0] );
    }//if( inputPeak.size() > 1 )
  }catch( std::exception &e )
  {
    passMessage( "Sorry, error encountered refitting ROI after fixing peak mean to"
                " reference photopeak.",
                WarningWidget::WarningMsgInfo );
    cerr << "Error encountered refitting ROI: " << e.what() << endl;
  }//try / catch
}//void refit_peak_with_photopeak_mean( InterSpec * const interspec, const double rightClickEnergy )
  
  
void change_continuum_type_from_right_click( InterSpec * const interspec,
                                            const double rightClickEnergy,
                                            const int continuum_type )
{
  assert( interspec );
  if( !interspec )
    return;

  change_continuum_type_from_right_click( interspec->peakModel(),
                                          interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ),
                                          interspec->measurment( SpecUtils::SpectrumType::Foreground ),
                                          rightClickEnergy, continuum_type );
}//void change_continuum_type_from_right_click( InterSpec *, ... )


void change_continuum_type_from_right_click( const std::shared_ptr<PeakModel> &model,
                                             const std::shared_ptr<const SpecUtils::Measurement> &data,
                                             const std::shared_ptr<const SpecMeas> &prefsMeas,
                                             const double rightClickEnergy,
                                             const int continuum_type )
{
  try
  {
    if( InterSpec * const interspec = InterSpec::instance() )
      interspec->useMessageResourceBundle( "PeakSearchGuiUtils" );

    const PeakContinuum::OffsetType type = static_cast<PeakContinuum::OffsetType>( continuum_type );
    
    // Make sure a valid continuum type is passed in, although this check should never fail anyway
    bool valid_offset = false;
    switch( type )
    {
      case PeakContinuum::NoOffset:      case PeakContinuum::Constant:
      case PeakContinuum::Linear:        case PeakContinuum::Quadratic:
      case PeakContinuum::Cubic:         case PeakContinuum::FlatStep:
      case PeakContinuum::LinearStep:    case PeakContinuum::BiLinearStep:
      case PeakContinuum::FlatStepCDF:   case PeakContinuum::LinearStepCDF:
      case PeakContinuum::BiLinearStepCDF:
      case PeakContinuum::External:
        valid_offset = true;
        break;
    };//enum OffsetType
    
    assert( valid_offset );
    if( !valid_offset )
    {
      // Should never happen, but will leave check in for development
      passMessage( "Unexpected error in InterSpec::handleChangeContinuumTypeFromRightClick"
                   " - invalid continuum type - not proceeding", WarningWidget::WarningMsgHigh );
      return;
    }//if( !valid_offset )

    if( !model || !data || !prefsMeas ) //shouldnt ever happen
    {
      passMessage( "No data loaded to refit", WarningWidget::WarningMsgInfo );
      return;
    }
    
    
    std::shared_ptr<const PeakDef> peak = model->nearestPeak( rightClickEnergy );
    if( !peak || (rightClickEnergy < peak->lowerX()) || (rightClickEnergy > peak->upperX()) )
    {
      // Shouldnt happen, but jic
      passMessage( "There was no ROI at " + std::to_string(rightClickEnergy)
                  + " keV to modify continuum of", WarningWidget::WarningMsgInfo );
      return;
    }//if( !peak )
    
    
    const shared_ptr<const PeakContinuum> oldContinuum = peak->continuum();
    assert( oldContinuum );
    if( oldContinuum->type() == type )
    {
      passMessage( "Continuum is already of type " + WString::tr(PeakContinuum::offset_type_label_tr(type)).toUTF8(),
                  WarningWidget::WarningMsgInfo)
      return;
    }
    
    auto newContinuum = make_shared<PeakContinuum>( *oldContinuum );
    
    switch( type )
    {
      case PeakContinuum::NoOffset:      case PeakContinuum::Constant:
      case PeakContinuum::Linear:        case PeakContinuum::Quadratic:
      case PeakContinuum::Cubic:         case PeakContinuum::FlatStep:
      case PeakContinuum::LinearStep:    case PeakContinuum::BiLinearStep:
      case PeakContinuum::FlatStepCDF:   case PeakContinuum::LinearStepCDF:
      case PeakContinuum::BiLinearStepCDF:
        newContinuum->setType( type );
      break;

      case PeakContinuum::External:
      {
        newContinuum->setType( type );
        shared_ptr<SpecUtils::Measurement> continuumHist = estimateContinuum( data );
        newContinuum->setExternalContinuum( continuumHist );
        break;
      }
    }//case( type )
    
    
    vector<shared_ptr<const PeakDef>> oldPeaksInRoi = model->peaksSharingRoi(peak);
    vector<shared_ptr<const PeakDef>> newCandidatePeaks;
    for( const auto &p : oldPeaksInRoi )
    {
      auto newPeak = make_shared<PeakDef>( *p );
      newPeak->setContinuum( newContinuum );
      newCandidatePeaks.push_back( newPeak );
    }//for( const auto &p : oldPeaksInRoi )
    
    if( newCandidatePeaks.empty() ) //shouldnt happen, but jic
    {
      assert( 0 );
      throw std::runtime_error( "Somehow no input/starting peaks???" );
    }
    
    const bool has_region_peak = std::any_of( begin(oldPeaksInRoi), end(oldPeaksInRoi),
                          []( const shared_ptr<const PeakDef> &p ){ return !p->gausPeak(); } );
    if( has_region_peak )
    {
      // A ROI with a region peak is not fit: only its continuum, and the area of the region peaks, change; as in
      //  `PeakModel::setData(...)`
      vector<PeakDef> newPeaks;
      for( const auto &p : newCandidatePeaks )
      {
        newPeaks.push_back( *p );
        newPeaks.back().setAreaFromData( data );
      }
      model->updatePeaks( oldPeaksInRoi, newPeaks );
      return;
    }//if( has_region_peak )
    
    if( newCandidatePeaks.size() > 1 )
    {
      const shared_ptr<const DetectorPeakResponse> &detector = prefsMeas->detector();

      shared_ptr<const PeakFitDetPrefs> contFitPrefs = prefsMeas->peakFitDetPrefs();
      if( !contFitPrefs && detector )
        contFitPrefs = detector->peakFitDetPrefs();
      assert( contFitPrefs );
      const PeakFitUtils::CoarseResolutionType contDetType
        = PeakFitUtils::effective_det_type( contFitPrefs, data, prefsMeas );

      const vector<shared_ptr<const PeakDef>> result
                                = refitPeaksThatShareROI( data, detector, newCandidatePeaks, contDetType, Wt::WFlags<PeakFitLM::PeakFitLMOptions>{} );

      if( result.size() == newCandidatePeaks.size() )
      {
        vector<PeakDef> newPeaks;
        for( const auto &p : result )
          newPeaks.push_back( *p );

        model->updatePeaks( oldPeaksInRoi, newPeaks );
      }else
      {
        WString msg = WString::tr("psgu-failed-change-cont-type")
          .arg( WString::tr(PeakContinuum::offset_type_label_tr(type)) )
          .arg( WString::tr((newCandidatePeaks.size() > 1)
                            ? "psgu-failed-change-cont-plural"
                            : "psgu-failed-change-cont-singular") );
        
        passMessage( msg, WarningWidget::WarningMsgInfo);
      }//if( result.size() == inputPeak.size() ) / else
      
      return;
    }else //if( inputPeak.size() > 1 )
    {
      vector<PeakDef> inputPeak, outputPeak;
      
      for( const auto &p : newCandidatePeaks )
        inputPeak.push_back( *p );
      
      const double lowE = peak->mean() - 0.1;
      const double upE = peak->mean() + 0.1;
      const double ncausalitysigma = 0.0;
      const double stat_threshold  = 0.0;
      const double hypothesis_threshold = 0.0;
      
      // Classifying this as a re-fit will keep the means and widths, from wandering too much.
      const bool isRefit = true;
      Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
      //fit_options |= PeakFitLM::PeakFitLMOptions::SmallRefinementOnly; Not sure what makes sense here, so we'll just go with default options
      
      shared_ptr<const PeakFitDetPrefs> contFitPrefs = prefsMeas->peakFitDetPrefs();
      if( !contFitPrefs && prefsMeas->detector() )
        contFitPrefs = prefsMeas->detector()->peakFitDetPrefs();
      const PeakFitUtils::CoarseResolutionType contDetType2
        = PeakFitUtils::effective_det_type( contFitPrefs, data, prefsMeas );
      outputPeak = fitPeaksInRange( lowE, upE, ncausalitysigma, stat_threshold,
                                   hypothesis_threshold, inputPeak, data, fit_options, contDetType2 );

      if( outputPeak.empty() )
      {
        WString msg = WString::tr("psgu-failed-change-cont-insig-msg")
          .arg( WString::tr(PeakContinuum::offset_type_label_tr(type)) );
        
        passMessage( msg, WarningWidget::WarningMsgInfo );
        return;
      }//if( outputPeak.empty() )
      
      assert( outputPeak.size() == 1 );
      
      if( outputPeak.size() == 1 )
      {
        model->updatePeak( peak, outputPeak[0] );
      }else
      {
        assert( 0 );
        throw std::runtime_error( "Some how fitPeaksInRange didnt return exactly one peak" );
      }//if( inputPeak.size() == 1 ) / else
      
    }//if( inputPeak.size() > 1 ) / else
  }catch( std::exception &e )
  {
    cerr << "Unexpected error changing continuum type: " << e.what() << endl;
    passMessage( "Unexpected error changing continuum type." , WarningWidget::WarningMsgHigh );
  }
}//change_continuum_type_from_right_click(...)

  
void change_skew_type_from_right_click( InterSpec * const interspec,
                                         const double rightClickEnergy,
                                         const int skew_type )
{
  assert( interspec );
  if( !interspec )
    return;

  change_skew_type_from_right_click( interspec->peakModel(),
                                     interspec->displayedHistogram( SpecUtils::SpectrumType::Foreground ),
                                     interspec->measurment( SpecUtils::SpectrumType::Foreground ),
                                     rightClickEnergy, skew_type );
}//void change_skew_type_from_right_click( InterSpec *, ... )


void change_skew_type_from_right_click( const std::shared_ptr<PeakModel> &model,
                                        const std::shared_ptr<const SpecUtils::Measurement> &data,
                                        const std::shared_ptr<const SpecMeas> &prefsMeas,
                                        const double rightClickEnergy,
                                        const int skew_type )
{
  try
  {
    if( InterSpec * const interspec = InterSpec::instance() )
      interspec->useMessageResourceBundle( "PeakSearchGuiUtils" );

    const PeakDef::SkewType type = static_cast<PeakDef::SkewType>( skew_type );
    
    // Make sure a valid continuum type is passed in, although this check should never fail anyway
    bool valid_offset = false;
    switch( type )
    {
      case PeakDef::NoSkew:       case PeakDef::Bortel:
      case PeakDef::GaussExp:     case PeakDef::CrystalBall:
      case PeakDef::ExpGaussExp:  case PeakDef::DoubleSidedCrystalBall:
      case PeakDef::VoigtPlusBortel: case PeakDef::GaussPlusBortel:
      case PeakDef::DoubleBortel:
      case PeakDef::GadrasGeneric:   case PeakDef::GadrasCZT:
        valid_offset = true;
        break;

      case PeakDef::NumSkewType:
        valid_offset = false;
        break;
    };//enum OffsetType
    
    assert( valid_offset );
    if( !valid_offset )
    {
      // Should never happen, but will leave check in for development
      passMessage( "Unexpected error in InterSpec::handleChangeSkewTypeFromRightClick"
                   " - invalid skew type - not proceeding", WarningWidget::WarningMsgHigh );
      return;
    }//if( !valid_offset )

    if( !model || !data || !prefsMeas ) //shouldnt ever happen
    {
      passMessage( "No data loaded to refit", WarningWidget::WarningMsgInfo );
      return;
    }
    
    
    shared_ptr<const PeakDef> peak = model->nearestPeak( rightClickEnergy );
    if( !peak || (rightClickEnergy < peak->lowerX()) || (rightClickEnergy > peak->upperX()) )
    {
      // Shouldnt happen, but jic
      passMessage( "There was no ROI at " + std::to_string(rightClickEnergy)
                  + " keV to modify continuum of", WarningWidget::WarningMsgInfo );
      return;
    }//if( !peak )
    
    
    if( peak->skewType() == type )
    {
      passMessage( "Skew type is already of type " + string(PeakDef::to_string(type)),
                  WarningWidget::WarningMsgInfo)
      return;
    }//if( peak->skewType() == type )
    
    // Make sure all peaks in ROI are Gaussian defined
    vector<shared_ptr<const PeakDef>> peaks_in_roi = model->peaksSharingRoi( peak );
    for( const auto &p : peaks_in_roi )
    {
      if( p->type() == PeakDef::DefintionType::DataDefined )
      {
        const WString msg = WString::tr("psgu-change-skew-not-gaus")
          .arg( std::to_string(rightClickEnergy) );
        
        passMessage( msg, WarningWidget::WarningMsgInfo );
        return;
      }//if( p not Gaussian defined )
    }//for( const auto &p : peaks_in_roi )
    
    // `peak` should be in peaks_in_roi
    assert( std::find(begin(peaks_in_roi), end(peaks_in_roi), peak) != end(peaks_in_roi) );
    
    // Check if any peaks already have this skew type defined, and if so, start with those values
    shared_ptr<const PeakDef> near_skew_peak;
    shared_ptr<const deque<shared_ptr<const PeakDef>>> all_peaks = model->peaks();
    if( all_peaks )
    {
      vector<shared_ptr<const PeakDef>> peaks_by_nearest;
      peaks_by_nearest.insert( end(peaks_by_nearest), begin(*all_peaks), end(*all_peaks) );
      std::sort( begin(peaks_by_nearest), end(peaks_by_nearest),
                [peak]( const shared_ptr<const PeakDef> &lhs,
                       const shared_ptr<const PeakDef> &rhs) -> bool {
        return (fabs(lhs->mean() - peak->mean()) < fabs(rhs->mean() - peak->mean()));
      } );
      
      for( const auto &p : peaks_by_nearest )
      {
        if( p->skewType() == type )
        {
          near_skew_peak = p;
          break;
        }
      }//for( const auto &p : peaks_by_nearest )
    }//if( all_peaks )
    
    
    // Grab the suggested skew starting parameters (from the peak-fit prefs, if for this skew type),
    //  but use values from `near_skew_peak`, if valid
    const shared_ptr<const PeakFitDetPrefs> meas_prefs = prefsMeas->peakFitDetPrefs();
    const shared_ptr<const DetectorPeakResponse> drf = prefsMeas->detector();
    const shared_ptr<const PeakFitDetPrefs> drf_prefs = drf ? drf->peakFitDetPrefs() : nullptr;

    const size_t num_skew_pars = PeakDef::num_skew_parameters( type );
    vector<double> skew_pars( num_skew_pars, 0.0 );
    vector<bool> fit_for_skew_pars( num_skew_pars, true );
    for( size_t skew_par_index = 0; skew_par_index < num_skew_pars; ++skew_par_index )
    {
      const auto ct = PeakDef::CoefficientType(PeakDef::CoefficientType::SkewPar0 + skew_par_index);
      double lower, upper, starting, step;
      const bool use = PeakDef::skew_parameter_range( type, ct, lower, upper, starting, step );
      assert( use );
      if( !use )
        throw std::logic_error("inconsistent skew par def");
      
      double val = skew_starting_value( type, ct, meas_prefs.get(), drf_prefs.get() );
      bool fit_for = PeakDef::skew_parameter_fit_by_default( type, ct );
      if( near_skew_peak )
      {
        const double peak_val = near_skew_peak->coefficient( ct );
        if( (peak_val >= lower) && (peak_val <= upper) )
        {
          val = peak_val;
          fit_for = near_skew_peak->fitFor(ct);
        }
      }//if( near_skew_peak )
      
      skew_pars[skew_par_index] = val;
      fit_for_skew_pars[skew_par_index] = fit_for;
    }//for( loop over skew parameters )
    

    vector<shared_ptr<const PeakDef>> newCandidatePeaks;
    for( const auto &p : peaks_in_roi )
    {
      auto newPeak = make_shared<PeakDef>( *p );
      newPeak->setSkewType( type );
      for( size_t skew_par_index = 0; skew_par_index < num_skew_pars; ++skew_par_index )
      {
        const auto ct = PeakDef::CoefficientType(PeakDef::CoefficientType::SkewPar0 + skew_par_index);
        newPeak->set_coefficient( skew_pars[skew_par_index], ct );
        newPeak->set_uncertainty( 0.0, ct );
        newPeak->setFitFor( ct, fit_for_skew_pars[skew_par_index] );
      }
      
      newCandidatePeaks.push_back( newPeak );
    }//for( const auto &p : oldPeaksInRoi )
    
    if( newCandidatePeaks.empty() ) //shouldnt happen, but jic
    {
      assert( 0 );
      throw std::runtime_error( "Somehow no input/starting peaks???" );
    }
    
    if( newCandidatePeaks.size() > 1 )
    {
      const shared_ptr<const DetectorPeakResponse> &detector = prefsMeas->detector();

      shared_ptr<const PeakFitDetPrefs> skewFitPrefs = prefsMeas->peakFitDetPrefs();
      if( !skewFitPrefs && detector )
        skewFitPrefs = detector->peakFitDetPrefs();
      assert( skewFitPrefs );
      const PeakFitUtils::CoarseResolutionType skewDetType
        = PeakFitUtils::effective_det_type( skewFitPrefs, data, prefsMeas );

      const vector<shared_ptr<const PeakDef>> result
                                = refitPeaksThatShareROI( data, detector, newCandidatePeaks, skewDetType, Wt::WFlags<PeakFitLM::PeakFitLMOptions>{} );

      if( result.size() == newCandidatePeaks.size() )
      {
        vector<PeakDef> newPeaks;
        for( const auto &p : result )
          newPeaks.push_back( *p );

        model->updatePeaks( peaks_in_roi, newPeaks );
      }else
      {
        const WString msg = WString::tr("psgu-change-skew-make-insig")
          .arg( PeakDef::to_string(type) )
        .arg( WString::tr( (newCandidatePeaks.size() > 1)
                          ? "psgu-failed-change-cont-plural"
                          : "psgu-failed-change-cont-singular" ) );
        
        passMessage( msg, WarningWidget::WarningMsgInfo);
      }//if( result.size() == inputPeak.size() ) / else
      
      return;
    }else //if( inputPeak.size() > 1 )
    {
      vector<PeakDef> inputPeak, fixedPeaks, outputPeak;
      
      for( const auto &p : newCandidatePeaks )
        inputPeak.push_back( *p );
      
      const double lowE = peak->mean() - 0.1;
      const double upE = peak->mean() + 0.1;
      const double ncausalitysigma = 0.0;
      const double stat_threshold  = 0.0;
      const double hypothesis_threshold = 0.0;
      
      // We'll let the means and widths change significantly
      Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
      shared_ptr<const PeakFitDetPrefs> skewFitPrefs = prefsMeas->peakFitDetPrefs();
      if( !skewFitPrefs && prefsMeas->detector() )
        skewFitPrefs = prefsMeas->detector()->peakFitDetPrefs();
      const PeakFitUtils::CoarseResolutionType skewDetType2
        = PeakFitUtils::effective_det_type( skewFitPrefs, data, prefsMeas );
      outputPeak = fitPeaksInRange( lowE, upE, ncausalitysigma, stat_threshold,
                                   hypothesis_threshold, inputPeak, data, fit_options, skewDetType2 );

      if( outputPeak.empty() )
      {
        const WString msg = WString::tr("psgu-failed-change-skew-insig-msg")
          .arg( PeakDef::to_string(type) );
        
        passMessage( msg, WarningWidget::WarningMsgInfo );
        return;
      }//if( outputPeak.empty() )
      
      assert( outputPeak.size() == 1 );
      
      if( outputPeak.size() == 1 )
      {
        model->updatePeak( peak, outputPeak[0] );
      }else
      {
        assert( 0 );
        throw std::runtime_error( "Some how fitPeaksInRange didnt return exactly one peak" );
      }//if( inputPeak.size() == 1 ) / else
      
    }//if( inputPeak.size() > 1 ) / else
  }catch( std::exception &e )
  {
    cerr << "Unexpected error changing skew type: " << e.what() << endl;
    passMessage( "Unexpected error changing skew type." , WarningWidget::WarningMsgHigh );
  }
}//change_skew_type_from_right_click(...)
  

bool estimate_linear_continuum( PeakDef &peak, const shared_ptr<const SpecUtils::Measurement> &data )
{
  const double min_energy = data->gamma_energy_min(), max_energy = data->gamma_energy_max();
  const double roi_lower = std::max( peak.lowerX(), min_energy );
  const double roi_upper = std::min( peak.upperX(), max_energy );
  if( !(peak.mean() > min_energy) || !(peak.mean() < max_energy) || !(roi_lower < roi_upper) )
    return false;
  
  // The mean of a peak can be outside of its ROI
  const double mean_in_roi = std::min( std::max( peak.mean(), roi_lower ), roi_upper );
  peak.continuum()->calc_linear_continuum_eqn( data, mean_in_roi, roi_lower, roi_upper, 2, 2 );
  
  return true;
}//estimate_linear_continuum(...)


namespace
{
/** Tells the user that peaks from a file, or the previous spectrum, could not be fit; can be called from any thread. */
void post_template_fit_error( const string &sessionid, const string &error )
{
  cerr << "Failed to fit template peaks: " << error << endl;
  
  WServer::instance()->post( sessionid, [error](){
    InterSpec * const interspec = InterSpec::instance();
    if( !interspec )
      return;
    
    interspec->useMessageResourceBundle( "PeakSearchGuiUtils" );
    passMessage( WString::tr("psgu-err-fitting-template-peaks").arg( error ), WarningWidget::WarningMsgHigh );
    wApp->triggerUpdate();
  } );
}//post_template_fit_error(...)
}//namespace


// The `try` is around the whole function, as it runs in a background thread, where an exception ends the program.
void fit_template_peaks( std::shared_ptr<const SpecUtils::Measurement> data,
                         std::vector<PeakDef> input_peaks,
                         std::vector<PeakDef> orig_peaks,
                         const PeakTemplateFitSrc fitsrc,
                         shared_ptr<const PeakFitDetPrefs> fitPrefs,
                         const string sessionid )
try
{
  if( !data )
  {
    cerr << "fit_template_peaks: data is invalid!" << endl; //prob shouldnt ever happen
    return;
  }

  assert( fitPrefs );
  const PeakFitUtils::CoarseResolutionType templateDetType
    = PeakFitUtils::effective_det_type( fitPrefs, data, nullptr );

  unique_copy_continuum( input_peaks );
  
  vector<PeakDef> candidate_peaks, data_def_peaks;
  
  //The input continuum and peak area could be WAY off from current spectrum,
  // so estimate some sane starting values for them
  for( PeakDef peak : input_peaks )
  {
    if( !peak.gausPeak() )
    {
      // The continuum of a peak from the previous spectrum has to be estimated for this one; the one from a CSV was read for
      //  this spectrum already (see `PeakModel::csv_to_candidate_fit_peaks(...)`).
      const PeakContinuum::OffsetType type = peak.continuum()->type();
      if( (fitsrc == PeakTemplateFitSrc::PreviousSpectrum) && peak.continuum()->isPolynomial() )
      {
        if( !estimate_linear_continuum( peak, data ) )
          continue;
        peak.continuum()->setType( type );
      }
      peak.setAreaFromData( data );
      
      data_def_peaks.push_back( peak );
      continue;
    }//if( !peak.gausPeak() )
    
    
    //If the template peak is the same as an already existing peak - skip it
    bool already_has = false;
    const double centroid = peak.mean();
    for( const PeakDef &p : orig_peaks )
      already_has = (already_has || (fabs(p.mean() - centroid) < 1.5*(p.gausPeak() ? p.sigma() : 0.25*p.roiWidth())));
    if( already_has )
      continue;
    
    const PeakContinuum::OffsetType type = peak.continuum()->type();
    if( !estimate_linear_continuum( peak, data ) )
      continue;
    
    // The mean of a peak can be outside of its ROI
    const double mean_in_roi = std::min( std::max( centroid, peak.lowerX() ), peak.upperX() );
    const double lowerx = std::max( peak.lowerX(), mean_in_roi - 3*peak.sigma() );
    const double upperx = std::min( peak.upperX(), mean_in_roi + 3*peak.sigma() );
    const double dataarea = data->gamma_integral( lowerx, upperx );

    assert( peak.continuum()->type() == PeakContinuum::Linear );
    const double contarea = peak.continuum()->offset_integral( lowerx, upperx, data, nullptr, 0 );

    peak.continuum()->setType( type );

    const double peakarea = (dataarea > contarea) ? (dataarea - contarea) : 10.0;
    peak.setPeakArea( peakarea );
    
    candidate_peaks.push_back( peak );
  }//for( auto &peak : input_peaks )
  
  Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;
  //fit_options |= PeakFitLM::PeakFitLMOptions::MediumRefinementOnly; Not sure what makes sense here, so we'll just go with default options

  const double x0 = data->gamma_energy_min();
  const double x1 = data->gamma_energy_max();
  const double ncausalitysigma = 0.0;
  const double stat_threshold  = 0.0;
  const double hypothesis_threshold = 0.0;

  vector<PeakDef> fitpeaks = fitPeaksInRange( x0, x1, ncausalitysigma,
                                             stat_threshold, hypothesis_threshold,
                                             candidate_peaks, data, fit_options, templateDetType );
  
  //Add back in data_def_peaks and orig_peaks.
  fitpeaks.insert( end(fitpeaks), begin(data_def_peaks), end(data_def_peaks) );
  fitpeaks.insert( end(fitpeaks), begin(orig_peaks), end(orig_peaks) );
  
  //Make sure peaks are sorted, for good measure
  std::sort( begin(fitpeaks), end(fitpeaks), &PeakDef::lessThanByMean );
  
  
  //Dont show user the dialog if no peaks were found, and we were looking for peaks from previous
  //  spectrum
  if( fitpeaks.empty() && (fitsrc == PeakTemplateFitSrc::PreviousSpectrum) )
    return;
  
  WServer::instance()->post( sessionid, [=](){
    // We are now on the session's main Wt thread; resolve the live InterSpec instance
    // here rather than carrying a pointer across threads.  Returns null if the session
    // is no longer alive or the InterSpec widget tree has been torn down (e.g., by a
    // Clear Session that races with this background fit).
    InterSpec *interspec = InterSpec::instance();
    if( !interspec )
      return;

    // Check if a new spectrum has been loaded while the peaks were being fit.
    //  If so, dont try to propogate the fit peaks.
    if( interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground) != data )
      return;

    vector<ReferenceLineInfo> reflines;

    PeakSelectorWindowReason reason;
    switch( fitsrc )
    {
      case PeakTemplateFitSrc::CsvFile:
        reason = PeakSelectorWindowReason::PeaksFromCsvFile;
        AuxWindow::make<PeakSelectorWindow>( interspec, reason, orig_peaks, data, fitpeaks, reflines );
        break;

      case PeakTemplateFitSrc::PreviousSpectrum:
        reason = PeakSelectorWindowReason::PeaksFromPreviousSpectrum;
        AuxWindow::make<PeakSelectorWindow>( interspec, reason, input_peaks, data, fitpeaks, reflines );
        break;
    }//switch( fitsrc )

    wApp->triggerUpdate();
  } );
}catch( std::exception &e )
{
  post_template_fit_error( sessionid, e.what() );
}//fit_template_peaks( ... )
  

void prepare_and_add_gadras_peaks( std::shared_ptr<const SpecUtils::Measurement> data,
                                  std::vector<PeakDef> gadras_peaks,
                                  std::vector<PeakDef> orig_peaks,
                                  shared_ptr<const PeakFitDetPrefs> fitPrefs,
                                  shared_ptr<const DetectorPeakResponse> drf,
                                  const std::string sessionid )
try
{
  //cout << "prepare_and_add_gadras_peaks:" << endl;
  //for( const auto &p : gadras_peaks )
  //  cout << "\t" << p.mean() << ": " << p.amplitude() / data->live_time() << " cps" << endl;

  if( !data )
  {
    cerr << "prepare_and_add_gadras_peaks: data is invalid!" << endl; //prob shouldnt ever happen
    return;
  }

  assert( fitPrefs );
  const PeakFitUtils::CoarseResolutionType gadrasDetType
    = PeakFitUtils::effective_det_type( fitPrefs, data, nullptr );

  unique_copy_continuum( gadras_peaks );
  
  vector<PeakDef> candidate_peaks, data_def_peaks;
  
  for( PeakDef peak : gadras_peaks )
  {
    if( !peak.gausPeak() || (peak.continuum()->type() != PeakContinuum::NoOffset) )
    {
      auto externalcont = peak.continuum()->externalContinuum();
      
      //Update peak area for new data.  I dont think anything else needs updating
      //  (but not 100% sure ATM)
      double peak_area = data->gamma_integral( peak.lowerX(), peak.upperX() );
      if( externalcont )
        peak_area -= externalcont->gamma_integral( peak.lowerX(), peak.upperX() );
      peak.setPeakArea( peak_area );
      
      data_def_peaks.push_back( peak );
      continue;
    }//if( !peak.gausPeak() )
    
    
    //If the template peak is the same as an already existing peak - skip it
    bool already_has = false;
    const double centroid = peak.mean();
    for( const PeakDef &p : orig_peaks )
      already_has = (already_has || (fabs(p.mean() - centroid) < 1.5*(p.gausPeak() ? p.sigma() : 0.25*p.roiWidth())));
    if( already_has )
      continue;
    
    peak.continuum()->setType( PeakContinuum::Linear );
    if( !estimate_linear_continuum( peak, data ) )
      continue;
    
    peak.setFitFor( PeakDef::GaussAmplitude, false );
    peak.setFitFor( PeakDef::Mean, false );
    peak.setFitFor( PeakDef::Sigma, false );
    
    candidate_peaks.push_back( peak );
  }//for( auto &peak : input_peaks )
  
  sort( begin(candidate_peaks), end(candidate_peaks), PeakDef::lessThanByMean );
  
  // Combine peaks into a ROI, if they are close
  size_t npeaks_in_roi = 0;
  for( size_t i = 1; i < candidate_peaks.size(); ++i )
  {
    PeakDef &prev_peak = candidate_peaks[i-1];
    PeakDef &this_peak = candidate_peaks[i];
    
    const double prev_upper = prev_peak.mean() + 3.0*prev_peak.sigma();
    const double this_lower = this_peak.mean() - 3.0*this_peak.sigma();
    
    if( prev_upper < this_lower )
    {
      npeaks_in_roi = 1;
    }else
    {
      npeaks_in_roi += 1;
      
      const double prev_lower = prev_peak.lowerX();
      const double this_upper = this_peak.upperX();
      
      auto cont = prev_peak.continuum();
      assert( cont );
      this_peak.setContinuum( cont );
      cont->setRange( prev_lower, this_upper );
      cont->calc_linear_continuum_eqn( data, 0.5*(prev_lower + this_upper), prev_lower, this_upper, 2, 2 );
      
      if( npeaks_in_roi < 3 )
        cont->setType( PeakContinuum::Linear );
      else if( npeaks_in_roi < 4 )
        cont->setType( PeakContinuum::Quadratic );
      else
        cont->setType( PeakContinuum::Cubic );
    }//if( we should combine these peaks ) / else
  }//for( size_t i = 1; i < candidate_peaks.size(); ++i )
  
  // Apply skew type and other preferences from PeakFitDetPrefs to candidate peaks
  if( fitPrefs )
  {
    vector<shared_ptr<PeakDef>> candidate_peak_ptrs;
    candidate_peak_ptrs.reserve( candidate_peaks.size() );
    for( PeakDef &p : candidate_peaks )
      candidate_peak_ptrs.push_back( make_shared<PeakDef>( p ) );

    Wt::WFlags<PeakFitLM::PeakFitLMOptions> prefs_options;
    apply_fit_prefs_to_peaks( candidate_peak_ptrs, data, drf, *fitPrefs, prefs_options );

    for( size_t i = 0; i < candidate_peaks.size(); ++i )
      candidate_peaks[i] = *candidate_peak_ptrs[i];
  }

  const double x0 = data->gamma_energy_min();
  const double x1 = data->gamma_energy_max();
  const double ncausalitysigma = 3.0;
  const double stat_threshold  = 0.0;
  const double hypothesis_threshold = 0.0;
  Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options;

  vector<PeakDef> fitpeaks = fitPeaksInRange( x0, x1, ncausalitysigma,
                                             stat_threshold, hypothesis_threshold,
                                             candidate_peaks, data, fit_options, gadrasDetType );
  
  //Add back in data_def_peaks and orig_peaks.
  fitpeaks.insert( end(fitpeaks), begin(data_def_peaks), end(data_def_peaks) );
  fitpeaks.insert( end(fitpeaks), begin(orig_peaks), end(orig_peaks) );
  
  //Make sure peaks are sorted, for good measure
  std::sort( begin(fitpeaks), end(fitpeaks), &PeakDef::lessThanByMean );
  
  
  for( PeakDef &peak : fitpeaks )
  {
    peak.setFitFor( PeakDef::GaussAmplitude, true );
    peak.setFitFor( PeakDef::Mean, true );
    peak.setFitFor( PeakDef::Sigma, true );
  }//for( PeakDef &peak : fitpeaks )
  
  
  //Dont show user the dialog if no peaks were found, and we were looking for peaks from previous
  //  spectrum
  if( fitpeaks.empty() )
    return;
  
  WServer::instance()->post( sessionid, [=](){
    
    InterSpec *interspec = InterSpec::instance();
    assert( interspec );
    if( !interspec )
      return;
    
    //Check if a new spectrum has been loaded while the peaks were being fit.
    //  If so, dont try to propogate the fit peaks.
    if( !wApp || (interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground) != data) )
      return;
    
    vector<ReferenceLineInfo> reflines;
    
    const PeakSelectorWindowReason reason = PeakSelectorWindowReason::PeaksFromCsvFile; //PeaksFromPreviousSpectrum
    AuxWindow::make<PeakSelectorWindow>( interspec, reason, orig_peaks, data, fitpeaks, reflines );
    
    wApp->triggerUpdate();
  } );
}catch( std::exception &e )
{
  post_template_fit_error( sessionid, e.what() );
}//void prepare_and_add_gadras_peaks(...)


void add_peak_from_right_click( InterSpec * const interspec,
                               const double rightClickEnergy,
                               const std::string &ref_line_hint )
{
  if( !interspec )
    return;

  std::shared_ptr<const SpecUtils::Measurement> dataH = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  std::shared_ptr<const PeakDef> peak = interspec->nearestPeak( rightClickEnergy );
  if( !peak
      || rightClickEnergy < peak->lowerX()
      || rightClickEnergy > peak->upperX()
      || !interspec->measurment(SpecUtils::SpectrumType::Foreground)
      || !dataH )
  {
    passMessage( WString::tr("err-no-roi-to-add-peak"), WarningWidget::WarningMsgInfo );
    return;
  }

  //get all the peaks that belong to this ROI
  typedef std::shared_ptr<const PeakContinuum> ContPtr;
  typedef map<ContPtr, std::vector<PeakDef > > ContToPeakMap;

  const auto origContinumm = peak->continuum();
  const std::shared_ptr<const deque<PeakModel::PeakShrdPtr>> allOrigPeaksDeque = interspec->peakModel()->peaks();
  
  // We need to make a copy of all the shared pointers because we modify the deque that
  //  allOrigPeaksDeque points at.
  const deque<PeakModel::PeakShrdPtr> allOrigPeaks( begin(*allOrigPeaksDeque), end(*allOrigPeaksDeque) );
  
  ContToPeakMap contToPeaks;
  for( const PeakModel::PeakShrdPtr &thispeak : allOrigPeaks )
  {
    if( thispeak )
      contToPeaks[thispeak->continuum()].push_back( *thispeak );
  }
  
  std::vector<PeakDef> origRoiPeaks = contToPeaks[peak->continuum()];
  vector<shared_ptr<const PeakDef>> origRoiPeaksPtr;
  
  //Make sure we dont try to mix data defined and gaussian defined peaks
  for( const PeakDef &p : origRoiPeaks )
  {
    if( !p.gausPeak() )
    {
      passMessage( WString::tr("err-no-add-peak-to-data-roi"), WarningWidget::WarningMsgInfo );
      return;
    }

    origRoiPeaksPtr.push_back( make_shared<const PeakDef>( p ) );
  }

  if( origRoiPeaks.empty() )
    throw runtime_error( "Logic error in add_peak_from_right_click()" );
  
  const double x0 = peak->lowerX();
  const double x1 = peak->upperX();
  const size_t lower_channel = dataH->find_gamma_channel( x0 );
  const size_t upper_channel = dataH->find_gamma_channel( x1 );
  const size_t nbin = ((upper_channel > lower_channel) ? (upper_channel-lower_channel) : size_t(0));
  
  const double startingChi2 = chi2_for_region( origRoiPeaksPtr, dataH, static_cast<int>(lower_channel), static_cast<int>(upper_channel) );


  bool inserted = false;
  vector< std::shared_ptr<PeakDef> > answer;
  for( PeakDef p : origRoiPeaks )
  {
    if( fabs(p.mean() - peak->mean()) < 0.01 )
    {
      inserted = true;
      PeakDef newpeak = p;
      newpeak.setMean( rightClickEnergy );
      newpeak.setSigma( newpeak.sigma() / sqrt(2.0) );
      newpeak.setAmplitude( 0.25*p.amplitude() );
      p.setAmplitude( 0.75*p.amplitude() );
      p.setSigma( p.sigma() / sqrt(2.0) );
      
      if( newpeak.mean() < p.mean() )
      {
        answer.push_back( std::make_shared<PeakDef>( newpeak ) );
        answer.push_back( std::make_shared<PeakDef>( p ) );
      }else
      {
        answer.push_back( std::make_shared<PeakDef>(p)  );
        answer.push_back( std::make_shared<PeakDef>(newpeak) );
      }
    }else
    {
      answer.push_back( std::make_shared<PeakDef>( p ) );
    }
  }

  if( !inserted )
    throw runtime_error( "Logic error 2 in add_peak_from_right_click()" );

  shared_ptr<SpecMeas> meas_for_prefs = interspec->measurment( SpecUtils::SpectrumType::Foreground );
  shared_ptr<const PeakFitDetPrefs> fitPrefsForAdd = meas_for_prefs ? meas_for_prefs->peakFitDetPrefs() : nullptr;

  vector<MultiPeakInitialGuessMethod> methods{ FromInputPeaks, UniformInitialGuess, FromDataInitialGuess };
  const shared_ptr<const DetectorPeakResponse> drfForAdd = meas_for_prefs ? meas_for_prefs->detector() : nullptr;

  // The ROI is fit with its own continuum type and, unless the user fixed the continuum (External, or a
  //  fixed parameter), with the type the shared ROI policy picks for it with the new peak (see
  //  PeakRoiPolicy); of the fits that improve on the ROI without the new peak, the best chi2/dof is kept.
  //  A fixed continuum is only fit from the input peaks, as only they carry it.  With the legacy ROI rules
  //  (see PeakFitDetPrefs::m_legacy_roi_rules) only the ROI's own type is fit, and the lowest chi2 kept.
  const bool legacy_rules = PeakFitDetPrefs::legacy_roi_rules( fitPrefsForAdd );
  vector<std::optional<PeakContinuum::OffsetType>> continuum_types{ std::nullopt };
  if( !legacy_rules )
  {
    const PeakContinuum::OffsetType current_type = origContinumm->type();
    continuum_types = { current_type };

    bool continuum_fixed = (current_type == PeakContinuum::OffsetType::External);
    for( const bool fit_for : origContinumm->fitForParameter() )
      continuum_fixed |= !fit_for;

    if( continuum_fixed )
    {
      methods = { FromInputPeaks };
    }else
    {
      PeakRoiPolicy policy( dataH, fitPrefsForAdd, drfForAdd, peak->mean(), peak->fwhm() );
      vector<shared_ptr<const PeakDef>> obstacles;
      for( const PeakModel::PeakShrdPtr &p : allOrigPeaks )
      {
        if( p && (p->continuum() != origContinumm) )
          obstacles.push_back( p );
      }
      policy.set_obstacles( obstacles );

      const vector<shared_ptr<const PeakDef>> trial_peaks( begin(answer), end(answer) );
      const PeakContinuum::OffsetType policy_type = policy.choose_continuum( x0, x1, PeakRoiPolicy::lines_for( trial_peaks ) );
      if( policy_type != current_type )
        continuum_types.push_back( policy_type );
    }//if( !continuum_fixed )
  }//if( !legacy_rules )

  bool found_better_fit = false;
  double fitChi2 = startingChi2;
  double best_chi2_dof = std::numeric_limits<double>::infinity();
  const vector<shared_ptr<PeakDef>> orig_answer = answer;
  for( const std::optional<PeakContinuum::OffsetType> &continuum_type : continuum_types )
  {
    for( const MultiPeakInitialGuessMethod method : methods )
    {
      try
      {
        vector<shared_ptr<PeakDef>> this_answer = orig_answer;

        double this_fitChi2;
        findPeaksInUserRange( x0, x1, int(answer.size()), method, dataH,
                             drfForAdd, fitPrefsForAdd, this_answer, this_fitChi2, continuum_type );
        
        if( this_answer.empty() )
        {
          cerr << "Failed to fit " << answer.size() << " peaks in range [" << x0 << ", " << x1 << "] for method "
          << static_cast<int>(method) << " -- will skip." << endl;
          continue; //We failed to fit the peaks
        }
        
        vector<std::shared_ptr<const PeakDef> > this_answer_const;
        for( const std::shared_ptr<PeakDef> &p : this_answer )
          this_answer_const.push_back( p );

        this_fitChi2 = chi2_for_region( this_answer_const, dataH,
                                            static_cast<int>(lower_channel), static_cast<int>(upper_channel) );

        if( IsNan(this_fitChi2) || IsInf(this_fitChi2) )
          continue;

        if( legacy_rules )
        {
          if( this_fitChi2 <= fitChi2 )
          {
            fitChi2 = this_fitChi2;
            answer = this_answer;
            found_better_fit = true;
          }
        }else if( this_fitChi2 <= startingChi2 )
        {
          const PeakContinuum::OffsetType fit_type = this_answer.front()->continuum()->type();
          const double num_pars = PeakContinuum::num_parameters( fit_type ) + 3.0*this_answer.size();
          const double this_chi2_dof = this_fitChi2 / std::max( 1.0, static_cast<double>(nbin) - num_pars );
          if( this_chi2_dof < best_chi2_dof )
          {
            best_chi2_dof = this_chi2_dof;
            fitChi2 = this_fitChi2;
            answer = this_answer;
            found_better_fit = true;
          }
        }//if( legacy_rules ) / else
      }catch( std::exception & )
      {
        //Do nothing
      }
    }//for( const MultiPeakInitialGuessMethod method : methods )
  }//for( const std::optional<PeakContinuum::OffsetType> &continuum_type : continuum_types )

  const double dof = (nbin + 3*origRoiPeaks.size() + peak->continuum()->type());
  const double chi2Dof = fitChi2 / dof;
  
  cerr << "rightClickEnergy=" << rightClickEnergy << endl;
  cerr << "PreChi2=" << startingChi2 << ", PostChi2=" << fitChi2 << endl;
  cerr << "Got chi2Dof=" << chi2Dof << " when fitting for new peak - did " 
        << (found_better_fit ? "" : "not ") << "improve fit" << endl;
  
  for( size_t i = 0; i < answer.size(); ++i )
  {
    cerr << "Peak " << i << " at " << answer[i]->mean() << " w/ width="
         << answer[i]->sigma() << ", and amp=" << answer[i]->amplitude() << endl;
  }
  
  //Remove old ROI peaks
  if( !found_better_fit )
  {
    passMessage( WString::tr("err-add-peak-no-improve"), WarningWidget::WarningMsgInfo );
    return;
  }

  // The candidates were chi2 trial fits; the one kept is fit like any other peak.
  {
    const vector<shared_ptr<const PeakDef>> chosen( begin(answer), end(answer) );
    const vector<shared_ptr<const PeakDef>> refit = ExperimentalAutomatedPeakSearch::refit_sparse_rois(
                                     chosen, dataH, PeakFitUtils::effective_det_type( fitPrefsForAdd, dataH, nullptr ), {} );
    if( refit.size() == answer.size() )
    {
      for( size_t i = 0; i < refit.size(); ++i )
        answer[i] = make_shared<PeakDef>( *refit[i] );
    }
  }
  
  std::map<std::shared_ptr<PeakDef>,PeakModel::PeakShrdPtr> new_to_orig_peaks;
  for( const PeakModel::PeakShrdPtr &thispeak : allOrigPeaks )
  {
    if( !thispeak || (thispeak->continuum() != origContinumm) )
      continue;
    
    interspec->peakModel()->removePeak( thispeak );
    
    //Associate new peak 
    double dist = 99999.9;
    std::shared_ptr<PeakDef> nearest_new;
    for( std::shared_ptr<PeakDef> newpeak : answer )
    {
      const double d = fabs( newpeak->mean() - thispeak->mean() );
      if( d < dist && !new_to_orig_peaks.count(newpeak) )
      {
        dist = d;
        nearest_new = newpeak;
      }
    }
    if( nearest_new )
    {
      nearest_new->inheritUserSelectedOptions( *thispeak, true );
      new_to_orig_peaks[nearest_new] = thispeak;
    }
  }

  for( size_t i = 0; i < answer.size(); ++i )
  {
    const bool isNew = !new_to_orig_peaks.count(answer[i]);
    interspec->addPeak( *answer[i], isNew, SpecUtils::SpectrumType::Foreground, (isNew ? ref_line_hint : "") );
  }
}//void add_peak_from_right_click()

}//namespace PeakSearchGuiUtils
