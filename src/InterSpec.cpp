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

// Get rid of some issues lurking in the boost libraries.
#pragma warning(disable:4244)
#pragma warning(disable:4800)

#include <map>
#include <ctime>
#include <tuple>
#include <mutex>
#include <thread>
#include <locale>
#include <vector>
#include <string>
#include <limits>
#include <cstdlib>
#include <sstream>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <functional>
#include <sys/stat.h>

#include <boost/ref.hpp>

#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WLabel.h>
#include <Wt/WImage.h>
#include <Wt/WPoint.h>
#include <Wt/WServer.h>
#include <Wt/Dbo/Dbo.h>
#include <Wt/WTextArea.h>
#include <Wt/WCheckBox.h>
#include <Wt/WIOService.h>
#include <Wt/WTabWidget.h>
#include <Wt/WPopupMenu.h>
#include <Wt/Http/Cookie.h>
#include <Wt/WPushButton.h>
#include <Wt/WGridLayout.h>
#include <Wt/WJavaScript.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WBorderLayout.h>
#include <Wt/WSelectionBox.h>
#include <Wt/WSuggestionPopup.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WDefaultLoadingIndicator.h>
#include <Wt/WEvent.h>


#if( USE_DB_TO_STORE_SPECTRA )
#include <Wt/Json/Array.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Parser.h>
#endif

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"

#include "InterSpec/MakeDrf.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/FluxTool.h"
#include "InterSpec/PeakEdit.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/IsotopeId.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/EnergyCal.h"
#include "InterSpec/GammaXsGui.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/ColorSelect.h"
#include "InterSpec/D3TimeChart.h"
#include "InterSpec/DecayWindow.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DecayBatchCalcWidget.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/PeakSkewDetect.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/EnergyCalTool.h"
#include "InterSpec/InterSpecUser.h"
#include "InterSpec/EnergyCalGainMatch.h"
#include "InterSpec/OneOverR2Calc.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/UseInfoWindow.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/DoseCalcWidget.h"
#include "InterSpec/ExportSpecFile.h"
#include "InterSpec/MakeFwhmForDrf.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/DrfModifyWidget.h"
#include "InterSpec/MakeMcResponseForDrf.h"
#include "InterSpec/RefLineDynamic.h"
#include "InterSpec/PeakInfoDisplay.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/SpecFileSummary.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/AddNewPeakDialog.h"
#include "InterSpec/ColorThemeWindow.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/UserLibraryWindow.h"
#include "InterSpec/UserLibraryPackage.h"
#include "InterSpec/UserLibraryImportDialog.h"
#include "InterSpec/GammaCountDialog.h"
#include "InterSpec/RefSpectraWidget.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/EnterAppUrlWindow.h"
#include "InterSpec/ExternalRidResult.h"
#include "InterSpec/LocalTimeDelegate.h"
#include "InterSpec/FitSkewParamsTool.h"
#include "InterSpec/MultimediaDisplay.h"
#include "InterSpec/CompactFileManager.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/UnitsConverterTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/FeatureMarkerWidget.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/IsotopeSearchByEnergy.h"
#include "InterSpec/FileDragUploadResource.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/ShowRiidInstrumentsAna.h"
#include "InterSpec/EnergyCalPreserveWindow.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/ClientImageRasterizer.h"
#include "InterSpec/LicenseAndDisclaimersWindow.h"


#if( IOS )
#include "target/ios/InterSpec/FileHandling.h"
#endif 

#if( INCLUDE_ANALYSIS_TEST_SUITE )
#include "InterSpec/SpectrumViewerTester.h"
#endif

#if( USE_GOOGLE_MAP )
#include "InterSpec/GoogleMap.h"
#elif( USE_LEAFLET_MAP )
#include "InterSpec/LeafletRadMap.h"
#endif

#if( USE_SEARCH_MODE_3D_CHART )
#include "InterSpec/SearchMode3DChart.h"
#endif

#if( USE_TERMINAL_WIDGET )
#include "InterSpec/TerminalWidget.h"
#endif

#if( USE_DETECTION_LIMIT_TOOL )
#include "InterSpec/DetectionLimitTool.h"
#include "InterSpec/DetectionLimitSimple.h"
#endif
#include "InterSpec/SimpleActivityCalc.h"

#if( USE_SPECRUM_FILE_QUERY_WIDGET )
#include "InterSpec/SpecFileQueryWidget.h"
#endif

#if( SpecUtils_ENABLE_D3_CHART )
#include "SpecUtils/D3SpectrumExport.h"
#endif

#if( BUILD_AS_ELECTRON_APP )
#include "target/electron/ElectronUtils.h"
#endif

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP)
#include "src/js_inline/AppHtmlMenu.js"
#endif

#if( BUILD_AS_WX_WIDGETS_APP )
#include "target/wxwidgets/InterSpecWxUtils.h"
#endif 

#if( USE_REMOTE_RID )
#include "InterSpec/RemoteRid.h"
#endif

#if( USE_REL_ACT_TOOL )
#include "InterSpec/RelActAutoGui.h"
#include "InterSpec/RelActManualGui.h"
#endif

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmToolGui.h"
#include "InterSpec/LlmConversationHistory.h"
#endif

#include "src/js_inline/InterSpec.js"

#define INLINE_JAVASCRIPT(...) #__VA_ARGS__

using namespace Wt;
using namespace std;


namespace
{
  std::mutex ns_staticDataDirectoryMutex;
  bool sm_haveSetStaticDataDirectory = false;
  std::string ns_staticDataDirectory = "data";

  /** Workaround for Wt 4.12.6 bug in WMenuItem::removeContents(): for ContentLoading::Eager
   widgets, removeContents() resets oContents_ before contentsInStack() checks it, so the widget
   is never removed from the internal WStackedWidget and removeTab() returns nullptr.
   This helper ensures the widget is properly detached from its parent if removeTab() fails.

   If `release` is true, the widget is left alive but orphaned (caller retains a separate reference).
   If `release` is false, the returned unique_ptr (if non-null) will delete the widget when it
   goes out of scope.
   */
  std::unique_ptr<Wt::WWidget> safeRemoveTab( Wt::WTabWidget *tabs, Wt::WWidget *w, const bool release )
  {
    assert( tabs && w );
    std::unique_ptr<Wt::WWidget> result = tabs->removeTab( w );
    if( !result && w && w->parent() )
      result = w->parent()->removeWidget( w );

    if( release )
      result.release();

    return result;
  }//safeRemoveTab(...)

#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP || BUILD_AS_UNIT_TEST_SUITE )
  std::mutex ns_writableDataDirectoryMutex;
  std::string ns_writableDataDirectory = "";
#endif  //if( not a webapp )


  static const string PeakInfoTabTitleKey(       "app-tab-peak-manager" );
  static const string GammaLinesTabTitleKey(     "app-tab-ref-photopeak" );
  static const string CalibrationTabTitleKey(    "app-tab-energy-cal" );
  static const string NuclideSearchTabTitleKey(  "app-tab-nuc-search" );
  static const string FileTabTitleKey(           "app-tab-spec-files" );
#if( USE_TERMINAL_WIDGET )
  static const string TerminalTabTitleKey(       "app-tab-terminal" );
#endif
#if( USE_REL_ACT_TOOL )
  static const string RelActManualTitleKey(      "app-tab-isotopics" );
#endif
#if( USE_LLM_INTERFACE )
static const string LlmAssistantTabTitleKey(   "app-tab-llm-assistant" );
#endif

  // The Reference Photopeak and/or the Search tab need thier widgets loaded,
  //  as other tools depend on thier functions
  const ContentLoading TabLoadPolicy = ContentLoading::Eager;

  void postSvlogHelper( const WString &msg, const int priority )
  {
    InterSpecApp *app = dynamic_cast<InterSpecApp *>(wApp);
    if( app )
      app->svlog( msg, priority );
  }
  
  //Returns -1 if you shouldnt add the peak to the hint peaks
  int add_hint_peak_pos( const std::shared_ptr<const PeakDef> &peak,
                        const std::deque< std::shared_ptr<const PeakDef> > &existing )
  {
    if( !peak || !peak->gausPeak() )  //a region peak has no width, and what uses the hint peaks expects one
      return -1;
    
    if( existing.empty() )
      return 0;
  
    const double sigma_frac = 0.7;
    const double mean = peak->mean();
    const double sigma = peak->sigma();
    
    deque< std::shared_ptr<const PeakDef> >::const_iterator pos;
    pos = lower_bound( existing.begin(), existing.end(),
                       peak, &PeakDef::lessThanByMeanShrdPtr );
    
    bool nearother = false;
    if( pos != existing.begin() )
      nearother |= ((fabs(((*(pos-1))->mean() - mean)/sigma) < sigma_frac));
    if( pos != existing.end() )
      nearother |= ( fabs(((*pos)->mean() - mean)/sigma) < sigma_frac );
    
    return (nearother ? -1 : static_cast<int>(pos - existing.begin()));
  }//int add_hint_peak_pos(...)
  
  
  bool try_update_hint_peak( const std::shared_ptr<const PeakDef> &newpeak,
                             std::shared_ptr<SpecMeas> &meas,
                             const set<int> &samples )
  {
    if( !meas || !newpeak )
      return false;
    
    std::shared_ptr< const SpecMeas::PeakDeque > hintPeaks
                                        = meas->automatedSearchPeaks( samples );
    
    if( !hintPeaks )
      return false;
    
    const int pos = add_hint_peak_pos( newpeak, *hintPeaks );
    if( pos >= 0 )
    {
      std::shared_ptr< SpecMeas::PeakDeque > newHintPeaks
        = std::make_shared<SpecMeas::PeakDeque>( hintPeaks->begin(), hintPeaks->end() );
      newHintPeaks->insert( newHintPeaks->begin() + pos, newpeak );
      meas->setAutomatedSearchPeaks( samples, newHintPeaks );
      return true;
    }//if( pos >= 0 )
    
    return false;
  }//try_update_hint_peak(...)
  
  
  // del_ptr_set_null template removed — all member pointers now use observing_ptr,
  //  unique_ptr, or addChild/removeChild for Wt 4 lifetime management.


#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    /** A simple wrapper for holding the tool-tabs.
     When/if the user resizes the tool-tabs height, this function will call back and let the
     InterSpec class know, so we can restore this same hight when/if the tool tabs are
     toggled.
     */
    class ToolTabContentWrapper : public Wt::WContainerWidget
    {
      int m_height;
      InterSpec *m_interspec;
    
    public:
      ToolTabContentWrapper( InterSpec *interspec )
      : WContainerWidget(),
      m_height( 0 ),
      m_interspec( interspec )
      {
        assert( m_interspec );
        setLayoutSizeAware( true );
      }
      
      virtual void layoutSizeChanged( int width, int height )
      {
        //cout << "ToolTabContentWrapper: w x h=" << width << " x " << height << endl;
        if( m_height == height )
          return;
        
        m_height = height;
        m_interspec->toolTabContentHeightChanged( height );
      }
    };//class ToolTabContentWrapper
#endif // InterSpec_PHONE_ROTATE_FOR_TABS


#if( USE_LLM_INTERFACE )
  /** Calls `fcn` with this sessions InterSpec on the next pass of the event loop - for requests
   from widgets that `fcn` will delete.  Only the session and widget ids are captured; if the
   InterSpec has since been replaced (e.g., "Clear Session..."), nothing is done.
   */
  void postToInterSpec( InterSpec *viewer, std::function<void(InterSpec *)> fcn )
  {
    assert( viewer && wApp );
    const string sessionId = wApp->sessionId();
    const string viewerId = viewer->id();
    WServer::instance()->post( sessionId, [sessionId, viewerId, fcn](){
      WApplication * const app = WApplication::instance();
      InterSpec * const viewer = InterSpec::instance();
      if( !app || (app->sessionId() != sessionId) || !viewer || (viewer->id() != viewerId) )
        return;

      fcn( viewer );
      app->triggerUpdate();
    } );
  }//void postToInterSpec(...)
#endif //USE_LLM_INTERFACE


  /** The peak-fit prefs for a spectrum, when nothing more specific (file, DRF, or user) gives them:
   the defaults for its detector type, or else the application defaults.
   */
  shared_ptr<const PeakFitDetPrefs> default_peak_fit_prefs( const SpecMeas &meas )
  {
    const shared_ptr<const PeakFitDetPrefs> prefs
      = PeakFitDetPrefs::defaultForDetectorType( static_cast<int>( meas.detector_type() ),
                                                 meas.manufacturer(), meas.instrument_model() );
    if( prefs )
      return prefs;

    auto default_prefs = make_shared<PeakFitDetPrefs>();
    default_prefs->m_source = PeakFitDetPrefs::LoadingSource::Default;
    return default_prefs;
  }//default_peak_fit_prefs(...)


  /** If the user lets the peak skew be detected from the spectrum on load (the "AutoDetectPeakSkew"
   preference, set in Help -> Options). */
  bool auto_detect_peak_skew( InterSpec *viewer )
  {
    try
    {
      return viewer && UserPreferences::preferenceValue<bool>( "AutoDetectPeakSkew", viewer );
    }catch( std::exception & )
    {
      return true;
    }
  }//auto_detect_peak_skew(...)


#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  /** `prefs`, with `m_legacy_roi_rules` set to the user preference (which follows the Peak Manager's
   checkbox) - for prefs from a DRF or the defaults, not ones the spectrum already has. */
  shared_ptr<const PeakFitDetPrefs> with_legacy_roi_pref( const shared_ptr<const PeakFitDetPrefs> &prefs,
                                                          InterSpec *viewer )
  {
    bool use_legacy = false;
    try
    {
      use_legacy = viewer && UserPreferences::preferenceValue<bool>( "LegacyRoiRules", viewer );
    }catch( std::exception & )
    {
    }
    
    if( !prefs || (prefs->m_legacy_roi_rules == use_legacy) )
      return prefs;
    
    const shared_ptr<PeakFitDetPrefs> updated = make_shared<PeakFitDetPrefs>( *prefs );
    updated->m_legacy_roi_rules = use_legacy;
    return updated;
  }//with_legacy_roi_pref(...)
#endif


  /** Updates the spectrum's peak-fit prefs for a change of its DRF (unless the user set them in the
   GUI): the DRF's prefs are used, or if the DRF has none, prefs that came from the previous DRF are
   replaced by the defaults - so, e.g., a GADRAS detector's peak shape doesnt stay with the spectrum.
   If the new prefs leave the detector type Unknown, the spectrum's current type is kept (unless a
   previous DRF brought it), or else classified from the cached hint peaks of `samples` (fit to
   `data`); with neither, it stays Unknown for the hint-peak search to classify when it finishes.
   Returns if the spectrum's prefs changed.
   */
  bool update_peak_fit_prefs_for_drf( SpecMeas &meas, const DetectorPeakResponse *drf,
                                      const set<int> &samples,
                                      const shared_ptr<const SpecUtils::Measurement> &data )
  {
    const shared_ptr<const PeakFitDetPrefs> meas_prefs = meas.peakFitDetPrefs();
    if( meas_prefs && (meas_prefs->m_source == PeakFitDetPrefs::LoadingSource::UserInputInGui) )
      return false;

    const shared_ptr<const PeakFitDetPrefs> drf_prefs = drf ? drf->peakFitDetPrefs() : nullptr;
    shared_ptr<const PeakFitDetPrefs> prefs;
    if( drf_prefs )
    {
      auto from_drf = make_shared<PeakFitDetPrefs>( *drf_prefs );
      from_drf->m_source = PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse;
      prefs = from_drf;
    }else if( meas_prefs && (meas_prefs->m_source == PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse) )
    {
      prefs = default_peak_fit_prefs( meas );
    }

    if( prefs && (prefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown) )
    {
      // Keep the spectrum's type unless a previous DRF brought it; but re-applying the same DRF prefs
      //  (the DRF-changed signal can fire more than once) keeps the type found for them before.
      PeakFitUtils::CoarseResolutionType det_type = PeakFitUtils::CoarseResolutionType::Unknown;
      if( meas_prefs )
      {
        PeakFitDetPrefs untyped_meas_prefs = *meas_prefs;
        untyped_meas_prefs.m_det_type = PeakFitUtils::CoarseResolutionType::Unknown;
        if( (meas_prefs->m_source != PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse)
           || (untyped_meas_prefs == *prefs) )
          det_type = meas_prefs->m_det_type;
      }//if( meas_prefs )

      const shared_ptr<const SpecMeas::PeakDeque> hint_peaks = meas.automatedSearchPeaks( samples );
      if( (det_type == PeakFitUtils::CoarseResolutionType::Unknown) && hint_peaks && !hint_peaks->empty() )
        det_type = PeakFitUtils::guess_type_from_search_peaks( *hint_peaks, data );

      if( det_type != PeakFitUtils::CoarseResolutionType::Unknown )
      {
        const shared_ptr<PeakFitDetPrefs> classified = make_shared<PeakFitDetPrefs>( *prefs );
        classified->m_det_type = det_type;
        // Prefs from a DRF keep their source, so a later DRF without prefs still replaces them.
        if( classified->m_source != PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse )
          classified->m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
        prefs = classified;
      }
    }//if( new prefs leave the detector type Unknown )

#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
    prefs = with_legacy_roi_pref( prefs, InterSpec::instance() );
#endif

    if( !prefs || (meas_prefs && (*meas_prefs == *prefs)) )
      return false;

    meas.setPeakFitDetPrefs( prefs );
    return true;
  }//bool update_peak_fit_prefs_for_drf(...)
}//namespace


InterSpec::InterSpec()
  : WContainerWidget(),
    m_user{},
    m_preferences( nullptr ),
    m_peakModel( nullptr ),
    m_spectrum( 0 ),
    m_timeSeries( 0 ),
    m_clientImageRasterizer( nullptr ),
    m_beingDestructed( false ),
    m_detectorToShowMenu( 0 ),
    m_mobileMenuButton(0),
    m_mobileBackButton(0),
    m_mobileForwardButton(0),
    m_warnings( 0 ),
    m_warningsWindow( 0 ),
    m_fileManager( 0 ),
    m_layout( 0 ),
    m_charts( nullptr ),
    m_chartResizer( nullptr ),
    m_toolsLayout( 0 ),
    m_menuDiv( 0 ),
    m_peakInfoDisplay( 0 ),
    m_peakInfoWindow( 0 ),
    m_peakEditWindow( 0 ),
    m_addPeakDialog( nullptr ),
    m_fitSkewParamsWindow( nullptr ),
    m_currentToolsTab( -1 ),
    m_handlingToolTabChange( false ),
    m_toolsTabs( 0 ),
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    m_toolsTabsContentHeight( 0 ),
#endif
    m_energyCalTool( 0 ),
    m_energyCalWindow( 0 ),
    m_gammaCountDialog( 0 ),
    m_specFileQueryDialog( 0 ),
    m_shieldingSourceFit( 0 ),
    m_shieldingSourceFitWindow( 0 ),
#if( USE_REL_ACT_TOOL )
    m_relActAutoGui( nullptr ),
    m_relActAutoWindow( nullptr ),
    m_relActAutoMenuItem( nullptr ),
    m_relActManualGui( nullptr ),
    m_relActManualWindow( nullptr ),
    m_relActManualMenuItem( nullptr ),
#endif
    m_nuclideSearchWindow( 0 ),
    m_nuclideSearchContainer(0),
    m_nuclideSearch( 0 ),
    m_fileMenuPopup( 0 ),
    m_editMenuPopup( nullptr ),
    m_toolsMenuPopup( 0 ),
    m_helpMenuPopup( 0 ),
    m_displayOptionsPopupDiv( 0 ),
#if( USE_DB_TO_STORE_SPECTRA )
    m_saveState( 0 ),
    m_saveStateAs( 0 ),
    m_createTag( 0 ),
#endif
    m_languagesSubMenu( nullptr ),
    m_saveTimeChartPng( nullptr ),
    m_saveTimeChartSvg( nullptr ),
    m_rightClickMenu( nullptr ),
    m_rightClickEnergy( -DBL_MAX ),
    m_rightClickRefLineHint(),
    m_rightClickNuclideSuggestMenu( nullptr ),
    m_rightClickChangeContinuumMenu( nullptr ),
    m_rightClickChangeSkewMenu( nullptr ),
    m_exportSpecFileMenu{ nullptr },
    m_exportSpecFileWindow{ nullptr },
  m_logYItems{0},
  m_toolTabsVisibleItems{0},
  m_backgroundSubItems{0},
  m_hardBackgroundSub( nullptr ),
  m_verticalLinesItems{0},
  m_horizantalLinesItems{0},
  m_showXAxisSliderItems{ nullptr },
  m_showYAxisScalerItems{ nullptr },
  m_compactXAxisItems{ nullptr },
  m_legendTitlesItems{ nullptr },
  m_compactLegendItems{ nullptr },
  m_tabToolsMenuItems{0},
  m_featureMarkersShown{false},
  m_featureMarkersWindow( nullptr ),
  m_featureMarkerMenuItem( nullptr ),
  m_dynamicRefLineEnableMenuItem( nullptr ),
  m_dynamicRefLineDisableMenuItem( nullptr ),
  m_multimedia( nullptr ),
#if( USE_REMOTE_RID )
  m_autoRemoteRidResultDialog( nullptr ),
  m_autoRemoteRidNumber( 0 ),
#endif
  m_gammaXsToolWindow( nullptr ),
  m_doseCalcWindow( nullptr ),
  m_1overR2Calc( nullptr ),
  m_unitsConverter( nullptr ),
  m_fluxTool( nullptr ),
  m_makeDrfTool( nullptr ),
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  m_mapMenuItem( nullptr ),
#if( USE_LEAFLET_MAP )
  m_leafletWarning( nullptr ),
  m_leafletWindow( nullptr ),
#endif
#endif
  m_enterUri( nullptr ),
#if( USE_SEARCH_MODE_3D_CHART )
  m_searchMode3DChart( 0 ),
#endif
  m_showRiidResults( nullptr ),
  m_showMultimedia( nullptr ),
#if( USE_TERMINAL_WIDGET )
  m_terminalMenuItem( 0 ),
  m_terminal( 0 ),
  m_terminalWindow( 0 ),
#endif
#if( USE_REMOTE_RID )
  m_remoteRidMenuItem( nullptr ),
  m_remoteRid( nullptr ),
  m_remoteRidWindow( nullptr ),
  m_remoteRidWarning( nullptr ),
#endif
#if( USE_DETECTION_LIMIT_TOOL )
  m_simpleMdaWindow( nullptr ),
  m_detectionLimitWindow( nullptr ),
#endif
  m_simpleActivityCalcWindow( nullptr ),
  m_clientDeviceType( 0x0 ),
  m_referencePhotopeakLines( 0 ),
  m_referencePhotopeakLinesWindow( 0 ),
  m_refLineDynamic( nullptr ),
  m_helpWindow( nullptr ),
  m_licenseWindow( nullptr ),
  m_colorThemeWindow( nullptr ),
#if( USE_USER_LIBRARY )
  m_userLibraryWindow( nullptr ),
#endif
  m_userLibraryChanged(),
  m_useInfoWindow( 0 ),
  m_decayInfoWindow( nullptr ),
  m_decayBatchCalc( nullptr ),
  m_addFwhmTool( nullptr ),
  m_mcResponseTool( nullptr ),
  m_preserveCalibWindow( 0 ),
#if( USE_LLM_INTERFACE )
  m_llmToolMenuItem( nullptr ),
  m_llmTool( nullptr ),
  m_llmToolWindow( nullptr ),
  m_llmSidePanel( nullptr ),
  m_llmSidePanelWidth( 0 ),
  m_llmSidePanelWidthGuessed( false ),
#endif
#if( USE_SEARCH_MODE_3D_CHART )
  m_3dViewWindow( nullptr ),
#endif
  m_riidDisplay( nullptr ),
  m_drfSelectWindow( nullptr ),
  m_undo( nullptr ),
  m_renderedWidth( 0 ),
  m_renderedHeight( 0 ),
  m_colorPeaksBasedOnReferenceLines( true ),
  m_currentColorThemeCssFile(),
  m_colorTheme( nullptr ),
  m_colorThemeChanged(),
  m_hintPeaksSet(),
  m_externalRidResultsRecieved(),
  m_infoNotificationsMade{}
{
  //Initialization of the app (this function) takes about 11ms on my 2.6 GHz
  //  Intel Core i7, as of (20150316).
  
  addStyleClass( "InterSpec" );
  
  //Setting setLayoutSizeAware doesnt seem to add any appreciable network
  //  overhead, at least according to the chrome inspection panel when running
  //  locally
  setLayoutSizeAware( true );

  auto app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  assert( app );
  //make it so InterSpec::instance() wont return nullptr for calls from within this constructor
  app->m_viewer = this;
    
  // For electron/wxWidgets builds, mark the toast container to offset below the in-app titlebar.
  // The container itself is created by InterSpecToast.js on first use.
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
  app->doJavaScript( "InterSpecToast.addContainerClass('belowMenu');" );
#endif
  
  app->hotkeySignal().connect( this, [this]( const unsigned int key ){ hotKeyPressed( key ); } );
  
  // Try to grab the username.
  string username = app->getUserNameFromEnvironment();

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  if( username == "" )
    username = InterSpecApp::userNameFromOS();
#endif
  
  //If they don't have a username, grab their stored UUID.
  if( username == "" )
  {
    // In Wt4, getCookie returns const std::string* (null if not found), rather than throwing
    const std::string *cookie_val = wApp->environment().getCookie( "SpectrumViewerUUID" );
    if( cookie_val )
    {
      username = *cookie_val;
    }else
    {
      // We'll set the user name to be a combination of the initial time, and a hash of the
      //  Wt session ID to make sure its unique-enough, without bringing in anything heavyweight
      auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
      username = "user-" + SpecUtils::to_iso_string(now)
                 + "-" + std::to_string( std::hash<std::string>{}(wApp->sessionId()) );
      const Wt::Http::Cookie cookie( "SpectrumViewerUUID", username, std::chrono::seconds(3600*24*365) );
      wApp->setCookie( cookie );
    }//if( cookie_val ) / else
  }//if( no username )

  
#if( BUILD_FOR_WEB_DEPLOYMENT )
  // Web deployments keep a user per device type (as all builds did before database schema 16).
  if( app->isPhone() )
    username += "_phone";
  else if( app->isTablet() )
    username += "_tablet";
#endif

// Set up the session; open the database.
  m_sql.reset( new DataBaseUtils::DbSession() );
  
  
  // Try to find the user in the database, if not, make a new entry
  {//begin interacting with DB
    DataBaseUtils::DbTransaction transaction( *m_sql );
#if( BUILD_FOR_WEB_DEPLOYMENT )
    m_user = m_sql->session()->find< InterSpecUser >().where( "userName = ?" )
                         .bind( username ).limit(1).resultValue();
#else
    // One user for all device types; the database upgrade merged the "_phone"/"_tablet" users older
    //  versions made, and if that has not happened, this picks the one last used.
    m_user = InterSpecUser::findForLogin( *m_sql->session(), username );
#endif
    
    if( m_user )
    {
      
    }else
    {
      // Only web deployments still make users per device type; elsewhere a user is for every device, so is
      //  marked as a desktop one, so it is never taken for a per-device user older versions made (see
      //  DataBaseVersionUpgrade::mergeDeviceSplitUsers).
      InterSpecDeviceType type = InterSpecDeviceType::Desktop;
#if( BUILD_FOR_WEB_DEPLOYMENT )
      if( app->isPhone() )
        type = InterSpecDeviceType::Phone;
      else if( app->isTablet() )
        type = InterSpecDeviceType::Tablet;
#endif
    
      m_user = m_sql->session()->add( std::make_unique<InterSpecUser>( username, type ) );
    }//if( m_user ) / else
  
    m_preferences = addChild( std::make_unique<UserPreferences>( this ) );
    
    m_user.modify()->startingNewSession();
    
    transaction.commit();
  }//end interacting with DB
  
  detectClientDeviceType();

  const string langPref = UserPreferences::preferenceValue<string>("Language", this);
  if( !langPref.empty() )
    wApp->setLocale( WLocale(langPref) );
      
  app->useMessageResourceBundle( "InterSpec" );
    
  // Now that we have m_sql and m_user setup, we can create the undo/redo manager, if we
  //  are using the desktop interface.  We will create this manager before any our widgets
  //
  // We wont enable undo/redo when we are using mobile-menu (i.e., phones, or tablets that dont
  //  have desktop interface enabled).
  std::unique_ptr<UndoRedoManager::BlockUndoRedoInserts> undo_blocker;
  if( (UndoRedoManager::maxUndoRedoSteps() >= 0)
      /* && !app->isPhone()
      && (!app->isTablet() || UserPreferences::preferenceValue<bool>("TabletUseDesktopMenus", this)) */ )
  {
    m_undo = addChild( std::make_unique<UndoRedoManager>( this ) );
    undo_blocker = std::unique_ptr<UndoRedoManager::BlockUndoRedoInserts>();
  }//if( desktop interface )
    
  m_peakModel = PeakModel::create();
  m_spectrum   = new D3SpectrumDisplayDiv();
  m_timeSeries = new D3TimeChart();
  
  if( app->isMobile() )
  {
    //TODO: layoutSizeChanged(...) will trigger the compact axis anyway, but need to check if doing it here saves a roundtrip
    m_spectrum->setCompactAxis( true );
    m_timeSeries->setCompactAxis( true );
    
    LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsDoOrientationChange);
    
    const char *js = INLINE_JAVASCRIPT(
      window.addEventListener("orientationchange", Wt.WT.DoOrientationChange );
      setTimeout( Wt.WT.DoOrientationChange, 0 );
      setTimeout( Wt.WT.DoOrientationChange, 250 );  //JIC - doesnt look necessary
      setTimeout( Wt.WT.DoOrientationChange, 1000 );
    );
    
    doJavaScript( js );
  }//if( isMobile() )
  
  m_spectrum->setPeakModel( m_peakModel );
  m_spectrum->existingRoiEdgeDragUpdate().connect( m_spectrum, &D3SpectrumDisplayDiv::performExistingRoiEdgeDragWork );
  m_spectrum->dragCreateRoiUpdate().connect( m_spectrum, &D3SpectrumDisplayDiv::performDragCreateRoiWork );
  
  m_nuclideSearch = addChild( std::make_unique<IsotopeSearchByEnergy>( this, m_spectrum ) );
  m_nuclideSearch->setLoadLaterWhenInvisible(true);

  m_warnings = addChild( std::make_unique<WarningWidget>( this ) );

  // Set up the energy calibration tool
  m_energyCalTool = addChild( std::make_unique<EnergyCalTool>( this, m_peakModel ) );
  m_spectrum->rightMouseDragg().connect( m_energyCalTool.get(), &EnergyCalTool::handleGraphicalRecalRequest );
  displayedSpectrumChanged().connect( m_energyCalTool.get(), &EnergyCalTool::displayedSpecChangedCallback );
  m_fileManager = addChild( std::make_unique<SpecMeasManager>( this ) );

  m_peakInfoDisplay = addChild( std::make_unique<PeakInfoDisplay>( this, m_spectrum, m_peakModel ) );

  if( !MaterialDB::initialized() )
  {
    const string &err = MaterialDB::init_error();
    if( !err.empty() )
      passMessage( WString::fromUTF8( "Error initializing material database: " + err ),
                   WarningWidget::WarningMsgHigh );
  }

  // Check that the reaction database initialized, before we use it in RefLineDynamic
  if( !ReactionGammaServer::database() && ReactionGammaServer::init_error() )
    throw runtime_error( ReactionGammaServer::init_error() );
  
  m_refLineDynamic = addChild( std::make_unique<RefLineDynamic>( m_spectrum, this ) );
  
#if( ELECTRON_NATIVE_APP_MENU )
  // The native menu bar comes with a real window frame, so InterSpec draws no titlebar of its own,
  //  and its "File" menu becomes the application menu - just like the macOS app build.
  const bool isAppTitlebar = false;
#elif( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
  const bool isAppTitlebar = InterSpecApp::isPrimaryWindowInstance();
#else
  const bool isAppTitlebar = false; // !isMobile()
#endif
  
  
  WWidget *menuWidget = NULL;
    
  if( isMobile() )
  {
    m_mobileMenuButton = static_cast<WContainerWidget *>(wApp->domRoot())->addNew<WPushButton>( "" );

    m_mobileMenuButton->addStyleClass( "MobileMenuButton btn" );
    //Need to set z-index inline rather than in css so AuxWindows loaded before
    //  the CSS can be forced above the button
    m_mobileMenuButton->setZIndex( 8388635 );
   
    //hamburger
    PopupDivMenu *popup = makeAppLevelMenu( m_mobileMenuButton.get() );
    m_mobileMenuButton->removeStyleClass( "Wt-btn" );
    menuWidget = popup;
    
#if( !SpecUtils_ENABLE_D3_CHART )
    m_spectrum->setAvoidMobileMenu( true );
#endif
    
    //Add this transparent overlay when mobile left menu slides in, so that
    // we can capture the click to hide the menu.  If this is not there, the
    // canvas will take over and not propagate the event to close the menu down.
    doJavaScript( "document.body.insertAdjacentHTML('beforeend','<div class=\"mobilePopupMenuOverlay\" style=\"display: none;\"></div>');" );
    
    m_mobileBackButton = static_cast<WContainerWidget *>(wApp->domRoot())->addNew<WContainerWidget>();
    m_mobileBackButton->addStyleClass( "MobilePrevSample btn" );
    m_mobileBackButton->setZIndex( 8388635 );
    m_mobileBackButton->clicked().connect( this, [this](){ handleUserIncrementSampleNum( SpecUtils::SpectrumType::Foreground, false ); } );
    m_mobileBackButton->setHidden(true);

    m_mobileForwardButton = static_cast<WContainerWidget *>(wApp->domRoot())->addNew<WContainerWidget>();
    m_mobileForwardButton->addStyleClass( "MobileNextSample btn" );
    m_mobileForwardButton->setZIndex( 8388635 );
    m_mobileForwardButton->clicked().connect( this, [this](){ handleUserIncrementSampleNum( SpecUtils::SpectrumType::Foreground, true ); } );
    m_mobileForwardButton->setHidden(true);
  }else  //if( isMobile() )
  {
    m_menuDiv = new WContainerWidget();
    m_menuDiv->addStyleClass( "MenuBar" );

    if( !isAppTitlebar )
    {
      menuWidget = m_menuDiv;
      m_menuDiv->addStyleClass( "WebMenuBar" );
      
      WImage *snlLogo = m_menuDiv->addNew<WImage>( "InterSpec_resources/images/SNL_Stacked_Black_Blue_tiny.png" );
      snlLogo->addStyleClass("SnlWebMenuBarLogo");
    }else
    {
      // If we're here, BUILD_AS_ELECTRON_APP is true, but leaving the compile switch easy to comment out for
      //  development purposes (i.e., there are redundant nested #if statements we can clear up once AppHtmlMenu.js
      //  development is more clear).
      
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
      app->useStyleSheet( "InterSpec_resources/AppHtmlMenu.css" );
      m_menuDiv->addStyleClass( "app-titlebar" );
      m_menuDiv->setHeight( 30 );
      
      WContainerWidget *dragRegion = m_menuDiv->addNew<WContainerWidget>();
      dragRegion->addStyleClass( "app-titlebar-drag-region" );

      //Add InterSpec icon to left side of menubar
      WContainerWidget *appIcon = m_menuDiv->addNew<WContainerWidget>();
      appIcon->addStyleClass( "window-appicon" );

      menuWidget = m_menuDiv->addNew<WContainerWidget>();
      menuWidget->addStyleClass( "AppMenuBtns" );
      menuWidget->setAttributeValue( "role", "menubar" );

      WText *menuTitle = m_menuDiv->addNew<WText>( "InterSpec" );
      menuTitle->setInline( false );
      menuTitle->addStyleClass( "window-title" );

      WContainerWidget *titleStretcher = m_menuDiv->addNew<WContainerWidget>();
      titleStretcher->addStyleClass( "titlebar-stretcher" );

      WContainerWidget *windowControls = m_menuDiv->addNew<WContainerWidget>();
      windowControls->addStyleClass( "window-controls-container" );

      WContainerWidget *iconDiv = windowControls->addNew<WContainerWidget>();
      iconDiv->addStyleClass( "window-icon-bg" );
      WContainerWidget *minimizeIcon = iconDiv->addNew<WContainerWidget>();
      minimizeIcon->addStyleClass( "window-icon window-minimize InvertInDark" );

      iconDiv = windowControls->addNew<WContainerWidget>();
      iconDiv->addStyleClass( "window-icon-bg" );
      WContainerWidget *maximizeIcon = iconDiv->addNew<WContainerWidget>();
      maximizeIcon->addStyleClass( "window-icon window-max-restore window-maximize InvertInDark" );

      iconDiv = windowControls->addNew<WContainerWidget>();
      iconDiv->addStyleClass( "window-icon-bg" );
      WContainerWidget *closeIcon = iconDiv->addNew<WContainerWidget>();
      closeIcon->addStyleClass( "window-icon window-close InvertInDark" );

      WContainerWidget *resizer = m_menuDiv->addNew<WContainerWidget>();
      resizer->addStyleClass( "resizer top" );

      resizer = m_menuDiv->addNew<WContainerWidget>();
      resizer->addStyleClass( "resizer left" );
      
      LOAD_JAVASCRIPT(wApp, "src/js_inline/AppHtmlMenu.js", "AppHtmlMenu", wtjsSetupAppTitleBar);
      LOAD_JAVASCRIPT(wApp, "src/js_inline/AppHtmlMenu.js", "AppHtmlMenu", wtjsTitleBarChangeMaximized);
      
      doJavaScript( "Wt.WT.SetupAppTitleBar();" );
      
#if( BUILD_AS_WX_WIDGETS_APP )
      if(InterSpecApp::isPrimaryWindowInstance())
      {
        //The Edge WebView2 doesnt respect the "-webkit-app-region: drag" property, so we will
        //  do a workaround to have wxWidgets capture the mouse when titlebar is clicked on
        const string js = "function(el,evt){"
          // Make sure its left mouse button, and for `m_menuDiv`, make sure element clicked on was not a descendant (like a menu button)
          "if( (evt.button!==0) || (el.id !== evt.target.id)) return;"
          + wApp->javaScriptClass() + ".StartWindowDrag(evt);" // declared in InterSpecApp.cpp
          "evt.stopPropagation();"
          "evt.preventDefault();"
          "}";

        //titleStretcher doesnt work for this since it is all margin, and no actual width
        dragRegion->mouseWentDown().connect(js); //Doesnt seem to be useful; havent checked out why
        menuTitle->mouseWentDown().connect(js);
        appIcon->mouseWentDown().connect(js);
        m_menuDiv->mouseWentDown().connect(js);

        // Should we also send wxWidgets a mouse up signal, e.g., ` m_menuDiv->mouseWentUp().connect(...)`?
      }//if( primary wxWidgets instance )
#endif
      
      
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP)
      if (InterSpecApp::isPrimaryWindowInstance())
      {
#if( BUILD_AS_ELECTRON_APP )
        auto toggleMaximize = []() {
            ElectronUtils::send_nodejs_message("ToggleMaximizeWindow", "");
        };//doMaximize

        maximizeIcon->clicked().connect( this, toggleMaximize );
        appIcon->doubleClicked().connect( this, toggleMaximize );
        dragRegion->doubleClicked().connect( this, toggleMaximize );
        menuTitle->doubleClicked().connect( this, toggleMaximize );
#elif( BUILD_AS_WX_WIDGETS_APP )
        const string js = "function(){window.wx.postMessage('ToggleMaximizeWindow');}";
        maximizeIcon->clicked().connect(js);
        // On Windows none of the below double-click events seem to work (the mouse capture on
        //  mousedown eats them); on Linux they do, so only the element double-clicked on reacts -
        //  otherwise the event bubbling up to m_menuDiv would toggle maximization a second time.
        const string dblclick_js = "function(el,evt){"
          "if(el.id !== evt.target.id) return;"
          "window.wx.postMessage('ToggleMaximizeWindow');"
        "}";
        appIcon->doubleClicked().connect(dblclick_js);
        dragRegion->doubleClicked().connect(dblclick_js);
        menuTitle->doubleClicked().connect(dblclick_js);
        m_menuDiv->doubleClicked().connect(dblclick_js);
#endif
      }
      else
      {
#endif
        const char* toggleMaxJs =
          "function(){let elem = document.querySelector(\".Wt-domRoot\");"
          "if (!document.fullscreenElement) {"
          "  elem.requestFullscreen().catch(err => {"
          "    console.log( 'Error attempting to enable full-screen mode' );"
          "  });"
          "} else {"
          "  document.exitFullscreen();"
          "}"
          "}";

        maximizeIcon->clicked().connect(toggleMaxJs);
        appIcon->doubleClicked().connect(toggleMaxJs);
        dragRegion->doubleClicked().connect(toggleMaxJs);
        menuTitle->doubleClicked().connect(toggleMaxJs);
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP)
      }
#endif

#if( BUILD_AS_ELECTRON_APP )
      minimizeIcon->clicked().connect( this, [](){
        ElectronUtils::send_nodejs_message( "MinimizeWindow", "" );
      } );

      closeIcon->clicked().connect( this, [](){
        ElectronUtils::send_nodejs_message( "CloseWindow", "" );
      } );
#endif //BUILD_AS_ELECTRON_APP

#if( BUILD_AS_WX_WIDGETS_APP )
      minimizeIcon->clicked().connect( "function(){ window.wx.postMessage('MinimizeWindow'); }" );
      closeIcon->clicked().connect( "function(){ window.wx.postMessage('CloseWindow'); }" );
#endif //BUILD_AS_WX_WIDGETS_APP


#else //#if( BUILD_AS_ELECTRON_APP - for dev purposes )
      assert( 0 );
#endif //#if( BUILD_AS_ELECTRON_APP - for dev pupropses )
    }//if( !isAppTitlebar ) / else
  }//if( isMobile() ) / else

  addFileMenu( menuWidget, isAppTitlebar );
  addEditMenu( menuWidget );
  addViewMenu( menuWidget );
  addToolsMenu( menuWidget );
  addAboutMenu( menuWidget );

  
  /* Set the loading indicator so that it's the highest z-index, so always visible  */
  auto indicator = std::make_unique<Wt::WDefaultLoadingIndicator>();
  indicator->addStyleClass( "LoadingIndicator" );
  app->setLoadingIndicator( std::move(indicator) );
   
  
  m_charts = new WContainerWidget();

  m_charts->addWidget( std::unique_ptr<WWidget>(m_spectrum) );
  m_charts->addStyleClass( "charts" );
  m_chartResizer = m_charts->addNew<WContainerWidget>();
  m_chartResizer->addStyleClass( "Wt-hrh2" );
  m_chartResizer->setHeight( isMobile() ? 10 : 5 );
  m_charts->addWidget( std::unique_ptr<WWidget>(m_timeSeries) );
  
  m_chartResizer->setHidden( m_timeSeries->isHidden() );
  
  LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsInitFlexResizer);
  m_charts->doJavaScript( "Wt.WT.InitFlexResizer('" + m_chartResizer->id() + "','" + m_timeSeries->id() + "');" );

  // Wt (>= 4.14) anchors suggestion popups to their edit with CSS anchor positioning, but only in
  //  browsers that support it (Chrome 125+, Safari/WKWebView 26+); in others (e.g., the macOS 12-15
  //  WKWebView) it still re-parents a popup into the nearest scrolling panel, which then clips it
  //  (see UnclipSuggestionPopups in js_inline/InterSpec.js).
#if( WT_VERSION >= 0x040E0000 )
  if( !app->environment().positionAnchorSupported() )
#endif
  {
    LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsUnclipSuggestionPopups);
    doJavaScript( "Wt.WT.UnclipSuggestionPopups();" );
  }
  
  m_layout = setLayout( std::make_unique<WGridLayout>() );
  m_layout->setContentsMargins( 0, 0, 0, 0 );
  m_layout->setHorizontalSpacing( 0 );
  m_layout->setVerticalSpacing( 0 );

  // Wt < 4.13.3 leaks 5px out of the bottom of the layout for the charts/tool-tabs splitter.
  WidgetUtils::compensateRowHandleLeak( this );

  if( m_menuDiv )
    m_layout->addWidget( std::unique_ptr<WWidget>(m_menuDiv), m_layout->rowCount(), 0 );
  m_layout->addWidget( std::unique_ptr<WWidget>(m_charts), m_layout->rowCount(), 0 );
  m_layout->setRowStretch( m_layout->rowCount() - 1, 1 );
  
  // No need to updated the default axis titles
  //m_timeSeries->setY1AxisTitle( "Gamma CPS" );
  //m_timeSeries->setY2AxisTitle( "Neutron CPS" );
  //m_timeSeries->setXAxisTitle( "Time of Measurement (seconds)", "Time (seconds)" );
  
  m_timeSeries->chartDragged().connect( this, &InterSpec::timeChartDragged );
  m_timeSeries->chartClicked().connect( this, &InterSpec::timeChartClicked );
  
  m_spectrum->enableLegend();
  m_spectrum->showHistogramIntegralsInLegend( true );
  m_spectrum->shiftAltKeyDragged().connect( this, &InterSpec::handleShiftAltDrag );

  // Set up reference line thickness and preference change callbacks for the spectrum display
  m_preferences->addIntCallbackWhenChanged( "RefLineThickness", m_spectrum,
                                        &D3SpectrumDisplayDiv::handleRefLineThicknessPreferenceChangeCallback );
  const int ref_line_thick = std::max(0, std::min(3, UserPreferences::preferenceValue<int>( "RefLineThickness", this) ));
  m_spectrum->setRefLineThickness( static_cast<D3SpectrumDisplayDiv::RefLineThickness>(ref_line_thick) );

  // Set up reference line verbosity and preference change callbacks for the spectrum display  
  m_preferences->addIntCallbackWhenChanged( "RefLineVerbosity", m_spectrum,
                                        &D3SpectrumDisplayDiv::handleRefLineVerbosityPreferenceChangeCallback );
  const int ref_line_verbosity = std::max(0, std::min(2, UserPreferences::preferenceValue<int>( "RefLineVerbosity", this) ));
  m_spectrum->setRefLineVerbosity( static_cast<D3SpectrumDisplayDiv::RefLineVerbosity>(ref_line_verbosity) );
  
//  m_spectrum->rightClicked().connect( boost::bind( &InterSpec::createPeakEdit, this, boost::placeholders::_1) );
  m_rightClickMenu = std::make_unique<PopupDivMenu>();
  m_rightClickMenu->aboutToHide().connect( this, &InterSpec::rightClickMenuClosed );
  
  if( m_rightClickMenu->isMobile() )
  {
    m_rightClickMenu->addPhoneBackItem( nullptr );
  }else
  {
    m_rightClickMenu->setPositionScheme( Wt::PositionScheme::Absolute );
    m_rightClickMenu->addStyleClass( " Wt-popupmenu Wt-outset" );
  }
  
  for( RightClickItems i = RightClickItems(0);
       i < kNumRightClickItems; i = RightClickItems(i+1) )
  {
    switch( i )
    {
      case kPeakEdit:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-peak-editor") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::peakEditFromRightClick );
        break;
      case kRefitPeakStandard:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-refit-peak") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::Standard ); } );
        break;
      case kRefitPeakWithDrfFwhm:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-use-drf-fwhm") );
        m_rightClickMenutItems[i]->setToolTip( WString::tr("rclick-mi-tt-use-drf-fwhm") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::WithDrfFwhm ); } );
        break;
      case kSetMeanToNucOrRefLinePhotopeak:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-fix-mean") );
        m_rightClickMenutItems[i]->setToolTip( WString::tr("rclick-mi-tt-fix-mean") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::setMeanToRefPhotopeak );
        break;
      case kRefitRoiStandard:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-refit-roi") );
        m_rightClickMenutItems[i]->setToolTip( WString::tr("rclick-mi-tt-refit-roi") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::Standard ); } );
        break;
      case kRefitRoiAgressive:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-refit-roi-aggressive") );
        m_rightClickMenutItems[i]->setToolTip( WString::tr("rclick-mi-tt-refit-roi-aggressive") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::RoiAgressive ); } );
        break;
      case kDeletePeak:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-delete-peak") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::deletePeakFromRightClick );
        break;
      case kChangeNuclide:
        m_rightClickNuclideSuggestMenu = m_rightClickMenu->addPopupMenuItem( WString::tr("rclick-mi-change-nuc") );
        m_rightClickMenutItems[i] = m_rightClickNuclideSuggestMenu->parentItem();
        break;
      case kChangeContinuum:
      {
        m_rightClickChangeContinuumMenu = m_rightClickMenu->addPopupMenuItem( WString::tr("rclick-mi-change-cont") );
        m_rightClickMenutItems[i] = m_rightClickChangeContinuumMenu->parentItem();
        
        for( auto type = PeakContinuum::OffsetType(0);
            type <= PeakContinuum::External; type = PeakContinuum::OffsetType(type+1) )
        {
          WMenuItem *item = m_rightClickChangeContinuumMenu->addItem( WString::tr( PeakContinuum::offset_type_label_tr(type) ) );
          item->triggered().connect( this, [this, type](){ handleChangeContinuumTypeFromRightClick( type ); } );
        }//for( loop over PeakContinuum::OffsetTypes )
        break;
      }//case kChangeContinuum:
        
      case kChangeSkew:
      {
        m_rightClickChangeSkewMenu = m_rightClickMenu->addPopupMenuItem( WString::tr("rclick-mi-skew-type") );
        m_rightClickMenutItems[i] = m_rightClickChangeSkewMenu->parentItem();
        for( auto type = PeakDef::SkewType(0); type < PeakDef::NumSkewType; type = PeakDef::SkewType(type+1) )
        {
          WMenuItem *item = m_rightClickChangeSkewMenu->addItem( PeakDef::to_label(type) );
          item->triggered().connect( this, [this, type](){ handleChangeSkewTypeFromRightClick( static_cast<int>(type) ); } );
        }//for( loop over PeakDef::SkewType )
        break;
      }
        
      case kAddPeakToRoi:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-add-peak") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::addPeakFromRightClick );
        break;
      case kShareContinuumWithLeftPeak:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-combine-cont-left") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ shareContinuumWithNeighboringPeak( true ); } );
        break;
      case kShareContinuumWithRightPeak:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-combine-cont-right") );
        m_rightClickMenutItems[i]->triggered().connect( this, [this](){ shareContinuumWithNeighboringPeak( false ); } );
        break;
        
      case kMakeOwnContinuum:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-own-cont") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::makePeakFromRightClickHaveOwnContinuum );
        break;
        
      // The next three are no-peak items, but are general-purpose (fit/add/search) and
      // are always built regardless of USE_DETECTION_LIMIT_TOOL.
      case kFitNewPeakNotInRoi:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-fit-new-peak") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::fitNewPeakNotInRoiFromRightClick );
      break;
      case kAddPeakNotInRoi:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-add-new-peak") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::startAddPeakFromRightClick );
      break;
      case kSearchEnergy:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-mi-search-energy") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::searchOnEnergyFromRightClick );
      break;

#if( USE_DETECTION_LIMIT_TOOL )
      case kSimpleMda:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-simple-mda") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::startSimpleMdaFromRightClick );
      break;
      case kSimpleActivityCalc:
        m_rightClickMenutItems[i] = m_rightClickMenu->addMenuItem( WString::tr("rclick-simple-activity-calc") );
        m_rightClickMenutItems[i]->triggered().connect( this, &InterSpec::startSimpleActivityCalcFromRightClick );
      break;
#endif
        
      case kNumRightClickItems:
        break;
    }//switch( i )
  }//for( loop over right click menu items )

  // Wt 4 workaround: add a hidden sentinel item at the end of the menu.
  //  Without this, the last visible PopupDivMenuItem may not trigger its click signal,
  //  possibly due to how WPopupMenu handles event delegation with hidden items.
  {
    PopupDivMenuItem *sentinel = m_rightClickMenu->addMenuItem( "" );
    sentinel->setHidden( true );
  }

  // For touch devices, give an obvious way to close the right-click menu since they cant simply
  //  leave with the mouse (although they could just tap somewhere).
  if( app && app->isMobile() && !m_rightClickMenu->isMobile() )
    m_rightClickMenu->addMenuItem( WString::tr("Cancel") );
    
  m_spectrum->rightClicked().connect( this, [this]( const double a1, const double a2, const int a3, const int a4, const std::string &a5 ){
    handleRightClick( a1, a2, a3, a4, a5 );
  } );
  m_spectrum->chartClicked().connect( this, [this]( const double a1, const double a2, const int a3, const int a4, const std::string &a5 ){
    handleLeftClick( a1, a2, a3, a4, a5 );
  } );
  
  m_spectrum->shiftKeyDragged().connect( this, [this]( const double a1, const double a2, const SpecUtils::SpectrumType a3 ){
    excludePeaksFromRange( a1, a2, a3 );
  } );
  m_spectrum->doubleLeftClick().connect( this, [this]( const double a1, const double /*a2*/,
                                                const std::string &a3,
                                                const Wt::WFlags<Wt::KeyboardModifier> a4 ){
    searchForSinglePeak( a1, a3, a4 );
  } );
  m_spectrum->xRangeChanged().connect( this, [this]( const double a1, const double a2, const double a3,
                                              const double a4, const bool a5 ){
    handleSpectrumChartXRangeChange( a1, a2, a3, a4, a5 );
  } );
      
  m_spectrum->yAxisScaled().connect( this, [this]( const double a1, const double a2,
                                            const SpecUtils::SpectrumType a3 ){
    handleDisplayScaleFactorChangeFromSpectrum( a1, a2, a3 );
  } );
    
  m_spectrum->legendDisabled().connect( this, [this](){
    if( m_undo && !m_undo->isInUndoOrRedo() )
      m_undo->addUndoRedoStep( [this](){ m_spectrum->enableLegend(); },
                               [this](){ m_spectrum->disableLegend(); },
                              "Hide spectrum legend." );
    } );

  m_spectrum->legendEnabled().connect( this, [this](){
    if( m_undo && !m_undo->isInUndoOrRedo() )
      m_undo->addUndoRedoStep( [this](){ m_spectrum->disableLegend(); },
                               [this](){ m_spectrum->enableLegend(); },
                              "Show spectrum legend." );
    } );
    
    
  m_timeSeries->setHidden( true );
  m_chartResizer->setHidden( m_timeSeries->isHidden() );
  
#if( USE_OSX_NATIVE_MENU || USING_ELECTRON_NATIVE_MENU )
  if( InterSpecApp::isPrimaryWindowInstance() )
    m_menuDiv->hide();
#endif
  
  if( !isPhone() )
  {
    setToolTabsVisible( true );
  }else
  {
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    const WEnvironment &env = wApp->environment();
    const bool isVertical = (env.screenWidth() < env.screenHeight());
    setToolTabsVisible( !isVertical );
#else
    //Disallow showing tool tabs when on a phone
    m_toolTabsVisibleItems[1]->setHidden(true);
    
    //Add Ref photopeaks, etc. to tool menu
    addToolsTabToMenuItems();
#endif //#endif InterSpec_PHONE_ROTATE_FOR_TABS
  }//If( start with tool tabs showing ) / else
 
  initDragNDrop();
  
#if( USE_DB_TO_STORE_SPECTRA )
  updateSaveWorkspaceMenu();
#endif
  
#if( APPLY_OS_COLOR_THEME_FROM_JS && !BUILD_AS_OSX_APP && !BUILD_AS_ELECTRON_APP )
  initOsColorThemeChangeDetect();
#endif

  applyColorTheme( nullptr );

#if( APPLY_OS_COLOR_THEME_FROM_JS && !BUILD_AS_OSX_APP && !BUILD_AS_ELECTRON_APP )
  // Wt reports the browsers preferred color scheme when the session starts, so the dark theme can be
  //  in the first render, instead of switched to once the page asks (see initOsColorThemeChangeDetect()).
#if( WT_VERSION >= 0x040E0000 )
  const string preferredScheme = app->environment().preferredColorScheme();
  if( !preferredScheme.empty() )
    osThemeChange( preferredScheme );
#endif
#endif

#if( APP_MENU_STATELESS_FIX )
  // Make sure the menus get pre-loaded
  PopupDivMenu::pre_render(m_fileMenuPopup.get());
  PopupDivMenu::pre_render(m_editMenuPopup.get());
  PopupDivMenu::pre_render(m_toolsMenuPopup.get());
  PopupDivMenu::pre_render(m_helpMenuPopup.get());
  PopupDivMenu::pre_render(m_displayOptionsPopupDiv.get());
#endif
}//InterSpec( constructor )


InterSpec *InterSpec::instance()
{
  auto app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( !app )
    return nullptr;
  return app->viewer();
}//instance()


void InterSpec::setStaticDataDirectory( const std::string &dir )
{
  std::lock_guard<std::mutex> lock( ns_staticDataDirectoryMutex );
  
  if( !SpecUtils::is_directory(dir) )
    throw runtime_error( "InterSpec::setStaticDataDirectory(): " + dir + " is not a directory." );
  
  ns_staticDataDirectory = dir;
  sm_haveSetStaticDataDirectory = true;

  const string rctn_xml_file = SpecUtils::append_path( dir, "sandia.reactiongamma.xml" );
  if( !SpecUtils::is_file(rctn_xml_file) )
    throw runtime_error( "InterSpec::setStaticDataDirectory(): " + dir + " does not contain a sandia.reactiongamma.xml file." );
  ReactionGammaServer::set_xml_file_location( rctn_xml_file );
  
  const string decay_xml_file = SpecUtils::append_path( dir, "sandia.decay.xml" );
  if( !SpecUtils::is_file(decay_xml_file) )
    throw runtime_error( "InterSpec::setStaticDataDirectory(): " + dir + " does not contain a sandia.decay.xml file." );
  DecayDataBaseServer::setDecayXmlFile( decay_xml_file );
  
  IsotopeId::setDataDirectory( dir );
}//void setStaticDataDirectory( const std::string &dir )


std::string InterSpec::staticDataDirectory()
{
  std::lock_guard<std::mutex> lock( ns_staticDataDirectoryMutex );
  return ns_staticDataDirectory;
}

bool InterSpec::haveSetStaticDataDirectory()
{
  std::lock_guard<std::mutex> lock( ns_staticDataDirectoryMutex );
  return sm_haveSetStaticDataDirectory;
}

#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP || BUILD_AS_UNIT_TEST_SUITE )
void InterSpec::setWritableDataDirectory( const std::string &dir )
{
  std::lock_guard<std::mutex> lock( ns_writableDataDirectoryMutex );
  
  if( !dir.empty() && !SpecUtils::is_directory(dir) )
    throw runtime_error( "InterSpec::setWritableDataDirectory(): " + dir + " is not a directory." );
  
  //Set the serial to module database file, if the user has one in thier
  //  application data directory.
  //Currently this is being done in the target specific code; it should all be
  //  moved here probably.
  //const vector<string> serial_db = SpecUtils::ls_files_in_directory( dir, "serial_to_model.csv" );
  //if( !serial_db.empty() )
  //  SerialToDetectorModel::set_detector_model_input_csv( serial_db[0] );
  
  ns_writableDataDirectory = dir;
}//setWritableDataDirectory( const std::string &dir )

std::string InterSpec::writableDataDirectory()
{
  std::lock_guard<std::mutex> lock( ns_writableDataDirectoryMutex );
  
  if( ns_writableDataDirectory.empty() )
    throw runtime_error( "writableDataDirectory hasnt been set." );
  
  return ns_writableDataDirectory;
}//string writableDataDirectory()
#endif  //if( not a webapp )



InterSpec::~InterSpec() noexcept(true)
{
  // The DOM root may not actually being deleted, most likely if the "Clear Session..." option
  //  was invoked.  WPopupWidget descendants, except for AuxWindow, SimpleDialog, and any
  //  WPopupWidget-derived widget explicitly given a parent, will not be deleted, so we'll do
  //  some manual cleanup here (as of 20220917 when AuxWindow and SimpleDialog where explicitly
  //  parented by the current InterSpec instance, we are doing much more cleanup than necessary).

#if( !BUILD_AS_UNIT_TEST_SUITE )
  Wt::log("info") << "Destructing InterSpec from session '" << (wApp ? wApp->sessionId() : string("")) << "'";
#endif

  // Fail any image requests in progress now, while the charts, LLM interface, etc. still exist, and
  //  make sure no new rasterizer gets created by anything torn down below.
  m_beingDestructed = true;
  m_clientImageRasterizer.reset();

  // Signal any in-flight automated peak search workers to abort.  The SpecMeas
  //  objects may outlive this InterSpec (they're owned by SpecMeasManager and
  //  by the worker), so we flip the cancel token here too rather than relying
  //  solely on `~SpecMeas` to do it.  The Ceres `IterationCallback` and the
  //  outer-loop check in `search_for_peaks_*` see the change within one LM
  //  iteration, so the io_service drains promptly and `WServer::stop()` on
  //  the wxWidgets shutdown path doesn't hang.
  for( const shared_ptr<SpecMeas> &m : { m_dataMeasurement, m_secondDataMeasurement, m_backgroundMeasurement } )
  {
    if( m )
      m->cancel_in_progress_peak_search();
  }

  // Get rid of undo/redo, so we dont insert anything into them
  if( m_undo )
    removeChild( m_undo.get() );
  AuxWindow::deleteAuxWindow( m_licenseWindow.get() );
  AuxWindow::deleteAuxWindow( m_colorThemeWindow.get() );
#if( USE_USER_LIBRARY )
  closeUserLibrary();
#endif
  
  try
  {
    closeShieldingSourceFit();
  }catch(...)
  {
    cerr << "Caught exception closing shielding source window - shouldnt have happened" << endl;
  }

#if( USE_REL_ACT_TOOL )
  if( m_relActAutoGui )
    handleRelActAutoClose();
  if( m_relActManualGui )
    handleRelActManualClose();
#endif


  // Moveable widgets may be in a widget parent (tabs, window, domRoot) or free-standing
  //  (after .release()). If parented, removeFromParent deletes them. If free-standing,
  //  delete directly. observing_ptr auto-nulls in both cases.
  AuxWindow::deleteAuxWindow( m_peakInfoWindow.get() );

  AuxWindow::deleteAuxWindow( m_energyCalWindow.get() );
  AuxWindow::deleteAuxWindow( m_shieldingSourceFitWindow.get() );

  AuxWindow::deleteAuxWindow( m_nuclideSearchWindow.get() );
  
  if( m_referencePhotopeakLines )
  {
    try
    {
      m_referencePhotopeakLines->clearAllLines();
    }catch(...)
    {
      cerr << "Caught exception clearing reference lines - shouldnt have happened" << endl;
    }
    
    if( m_toolsTabs && m_toolsTabs->indexOf(m_referencePhotopeakLines.get()) >= 0 )
      safeRemoveTab( m_toolsTabs, m_referencePhotopeakLines.get(), false );
    else
    {
      assert( m_referencePhotopeakLines->parent() );
      m_referencePhotopeakLines->removeFromParent();
    }
    assert( !m_referencePhotopeakLines );
  }//if( m_referencePhotopeakLines )

  AuxWindow::deleteAuxWindow( m_referencePhotopeakLinesWindow.get() );
  
  handleWarningsWindowClose();

  deletePeakEdit();
  closeFitSkewParamsWindow();
  closeAddPeakDialog();
  deleteGammaCountDialog();

  // Every remaining tool window/dialog.  These are *not* our children: `AuxWindow::make<T>()` and
  //  `SimpleDialog::make<T>()` hand ownership to `wApp` (see AuxWindow.h / SimpleDialog.h), and
  //  `WPopupWidget` parents them under `domRoot_` - neither of which `InterSpecApp::setupWidgets()`
  //  touches when it does `root()->clear()` for "Clear Session...".  So anything not torn down here
  //  stays on screen and clickable while holding a dangling `InterSpec*` (or a dangling pointer to a
  //  tool inside us).  If you add a new tool window member, add it here too.
  //
  //  Use the raw `deleteAuxWindow`/`deleteSimpleDialog` primitives rather than the tools' usual
  //  `closeXxx()` handlers: at this point we only want the window gone, and the handlers' side
  //  effects are hazards - several register undo/redo steps (`m_undo` is already destroyed above),
  //  some re-encode state off a dying InterSpec, and the `programmatically*Close*()`/`accept()`
  //  paths call `done()`, which synchronously re-enters `finished()` handlers bound to `this`.
  //  (Wt cuts those tracked connections in `~observable`, i.e. *after* this body runs.)
  //  The exceptions are the tools that persist user state on close - handled above (shielding/
  //  rel-act) or just below (LLM history).
#if( USE_LLM_INTERFACE )
  // In a tab or the side panel, the tool is in our layout, so goes with it; just save the
  //  conversation (handleLlmToolClose() would also rearrange the layout, which, mid-teardown, gives
  //  a client-side layout exception).
  if( m_llmToolWindow )
    closeLlmTool();   //syncs conversation history into the SpecMeas before deleting
  else if( m_llmTool )
    syncLlmHistoryToSpecMeas();
#endif

  AuxWindow::deleteAuxWindow( m_specFileQueryDialog.get() );
  AuxWindow::deleteAuxWindow( m_featureMarkersWindow.get() );
  AuxWindow::deleteAuxWindow( m_gammaXsToolWindow.get() );
  AuxWindow::deleteAuxWindow( m_doseCalcWindow.get() );
  AuxWindow::deleteAuxWindow( m_1overR2Calc.get() );
  AuxWindow::deleteAuxWindow( m_unitsConverter.get() );
  AuxWindow::deleteAuxWindow( m_fluxTool.get() );
  AuxWindow::deleteAuxWindow( m_makeDrfTool.get() );
  AuxWindow::deleteAuxWindow( m_fileMetaInfoWindow.get() );
  AuxWindow::deleteAuxWindow( m_simpleActivityCalcWindow.get() );
  AuxWindow::deleteAuxWindow( m_helpWindow.get() );
  AuxWindow::deleteAuxWindow( m_useInfoWindow.get() );
  AuxWindow::deleteAuxWindow( m_decayInfoWindow.get() );
  AuxWindow::deleteAuxWindow( m_decayBatchCalc.get() );
  AuxWindow::deleteAuxWindow( m_addFwhmTool.get() );
  AuxWindow::deleteAuxWindow( m_preserveCalibWindow.get() );
  AuxWindow::deleteAuxWindow( m_drfSelectWindow.get() );
  AuxWindow::deleteAuxWindow( m_mcResponseTool.get() );
  AuxWindow::deleteAuxWindow( m_drfModifyWindow.get() );

  SimpleDialog::deleteSimpleDialog( m_exportSpecFileWindow.get() );
  SimpleDialog::deleteSimpleDialog( m_multimedia.get() );
  SimpleDialog::deleteSimpleDialog( m_enterUri.get() );
  SimpleDialog::deleteSimpleDialog( m_riidDisplay.get() );

#if( USE_LEAFLET_MAP )
  SimpleDialog::deleteSimpleDialog( m_leafletWarning.get() );
  AuxWindow::deleteAuxWindow( m_leafletWindow.get() );
#endif

#if( USE_TERMINAL_WIDGET )
  AuxWindow::deleteAuxWindow( m_terminalWindow.get() );
#endif

#if( USE_REMOTE_RID )
  SimpleDialog::deleteSimpleDialog( m_autoRemoteRidResultDialog.get() );
  SimpleDialog::deleteSimpleDialog( m_remoteRidWarning.get() );
  AuxWindow::deleteAuxWindow( m_remoteRidWindow.get() );
#endif

#if( USE_DETECTION_LIMIT_TOOL )
  AuxWindow::deleteAuxWindow( m_simpleMdaWindow.get() );
  AuxWindow::deleteAuxWindow( m_detectionLimitWindow.get() );
#endif

#if( USE_SEARCH_MODE_3D_CHART )
  AuxWindow::deleteAuxWindow( m_3dViewWindow.get() );
#endif

  // The Spectrum Manager window holds the file managers table while open; this hands it back to
  //  the file manager (no undo step is added, as `m_undo` is already gone).
  if( m_fileManager )
    m_fileManager->deleteSpectrumManager();

  // Backstop for every dialog the named teardowns above do not cover.  Most tool dialogs are
  //  created *locally* with no member holding them (the External RID warning, the Peak Editor,
  //  ...), yet their handlers capture an `InterSpec *` just the same - and since `AuxWindow::make`
  //  gives ownership to `wApp`, nothing else would ever destroy them.  Both factories register here
  //  via `WidgetUtils::trackSessionDialog`, so this catches those, and any window added in future.
  //
  //  Swap the list out first: tearing a dialog down can, in principle, register another one, and we
  //  do not want to invalidate the iteration (anything registered from here on has no owner to
  //  outlive anyway).  Entries for dialogs already destroyed are null and skipped.
  std::vector<Wt::Core::observing_ptr<Wt::WDialog>> tracked;
  tracked.swap( m_trackedDialogs );

  for( const Wt::Core::observing_ptr<Wt::WDialog> &dialog : tracked )
  {
    if( !dialog )
      continue;

#if( PERFORM_DEVELOPER_CHECKS )
    // Not an assert: the dialogs that reach here are a known, non-empty set until each is given a
    //  proper owner.  A log line keeps new ones visible without aborting the app.
    log("info") << "~InterSpec: backstop tearing down an untracked-by-member dialog of type '"
                << typeid(*dialog.get()).name() << "' - consider giving it an explicit owner.";
#endif

    if( AuxWindow * const window = dynamic_cast<AuxWindow *>( dialog.get() ) )
      AuxWindow::deleteAuxWindow( window );
    else if( SimpleDialog * const simple = dynamic_cast<SimpleDialog *>( dialog.get() ) )
      SimpleDialog::deleteSimpleDialog( simple );
    else if( WApplication * const app = WApplication::instance() )
      app->removeChild( dialog.get() );   //shouldnt happen - only those two factories register
  }//for( loop over tracked dialogs )

  // The following are parented by app->domRoot()
  if( m_mobileMenuButton )
    m_mobileMenuButton->removeFromParent();
  if( m_mobileBackButton )
    m_mobileBackButton->removeFromParent();
  if( m_mobileForwardButton )
    m_mobileForwardButton->removeFromParent();
  if( m_fileManager )
    removeChild( m_fileManager.get() );
  // Popup menus: on desktop path, registered via addChild → removeChild.
  //  On mobile path, owned by parent menu → removeFromParent.
  if( m_displayOptionsPopupDiv )
  {
    if( m_displayOptionsPopupDiv->parent() )
      m_displayOptionsPopupDiv->removeFromParent();
    else
      removeChild( m_displayOptionsPopupDiv.get() );
  }
  if( m_fileMenuPopup )
  {
    if( m_fileMenuPopup->parent() )
      m_fileMenuPopup->removeFromParent();
    else
      removeChild( m_fileMenuPopup.get() );
  }
  if( m_editMenuPopup )
  {
    if( m_editMenuPopup->parent() )
      m_editMenuPopup->removeFromParent();
    else
      removeChild( m_editMenuPopup.get() );
  }
  if( m_toolsMenuPopup )
  {
    if( m_toolsMenuPopup->parent() )
      m_toolsMenuPopup->removeFromParent();
    else
      removeChild( m_toolsMenuPopup.get() );
  }
  if( m_helpMenuPopup )
  {
    if( m_helpMenuPopup->parent() )
      m_helpMenuPopup->removeFromParent();
    else
      removeChild( m_helpMenuPopup.get() );
  }
  if( m_menuDiv )
    m_menuDiv->removeFromParent();
  if( m_charts )
    m_charts->removeFromParent();
  
  // UserPreferences holds Dbo::ptr's into m_sql's session.  As a child WObject it would only be
  //  deleted by ~WObject, after m_sql is released below - by when a worker still holding the
  //  DbSession (e.g., loadDetectorResponseFunction, from setSpectrum) may be destroying the session
  //  on another thread.  So release it, and m_user, while we still hold the session, under its lock.
  try
  {
    std::unique_ptr<DataBaseUtils::DbTransaction> transaction;
    if( m_sql )
      transaction = std::make_unique<DataBaseUtils::DbTransaction>( *m_sql );

    if( m_preferences )
      removeChild( m_preferences.get() );

#if( BUILD_AS_MCP_HTTP_SERVER )
    // Each session has its own database user, which is never used again; remove it, and with it
    //  (by cascade) its preferences and detector-response rows, or the database grows with every
    //  session.
    if( m_user )
      m_user.remove();
#endif
    m_user.reset();

    if( transaction )
      transaction->commit();
  }catch( ... )
  {
    cerr << "Caught unexpected exception releasing preferences and m_user" << endl;
  }

  try
  {
    m_sql.reset();
  }catch( ... )
  {
    cerr << "Caught unexpected exception doing m_sql.reset()" << endl;
  }
}//InterSpec destructor



#if( SpecUtils_ENABLE_D3_CHART )


D3SpectrumExport::D3SpectrumChartOptions InterSpec::getD3SpectrumOptions() const
{
  double xMin, xMax, yMin, yMax;
  displayedSpectrumRange(xMin, xMax, yMin, yMax);
  
  map<string,string> referc_line_json;
  
  if( m_referencePhotopeakLines )
    referc_line_json = m_referencePhotopeakLines->jsonReferenceLinesMap();

  const string title = "Interactive Spectrum Development";
  const string xAxisTitle = WString::tr("Energy").toUTF8();
  const string yAxisTitle = WString::tr("Counts").toUTF8();
  const string dataTitle = (m_spectrum->data() ? m_spectrum->data()->title() :
                            m_spectrum->background() ? m_spectrum->background()->title() :
                            m_spectrum->secondData() ? m_spectrum->secondData()->title() :
                            WString::tr("Foreground").toUTF8());
  const bool useLogYAxis = m_spectrum->yAxisIsLog();
  const bool showVerticalGridLines = m_spectrum->verticalLinesShowing();
  const bool showHorizontalGridLines = m_spectrum->horizontalLinesShowing();
  const bool legendEnabled = m_spectrum->legendIsEnabled();
  const bool compactXAxis = m_spectrum->isAxisCompacted();
  const bool showPeakUserLabels = m_spectrum->showingPeakLabel( PeakLabelType::ShowPeakUserLabel );
  const bool showPeakEnergyLabels = m_spectrum->showingPeakLabel( PeakLabelType::ShowPeakEnergyLabel );
  const bool showPeakNuclideLabels = m_spectrum->showingPeakLabel( PeakLabelType::ShowPeakNuclideLabel );
  const bool showPeakNuclideEnergyLabels = m_spectrum->showingPeakLabel( PeakLabelType::ShowPeakNuclideEnergies );
  const bool showEscapePeakMarker = (m_featureMarkersWindow && m_featureMarkersShown[static_cast<int>(FeatureMarkerType::EscapePeakMarker)]);
  const bool showComptonPeakMarker = (m_featureMarkersWindow && m_featureMarkersShown[static_cast<int>(FeatureMarkerType::ComptonPeakMarker)]);
  const bool showComptonEdgeMarker = (m_featureMarkersWindow && m_featureMarkersShown[static_cast<int>(FeatureMarkerType::ComptonEdgeMarker)]);
  const bool showSumPeakMarker = (m_featureMarkersWindow && m_featureMarkersShown[static_cast<int>(FeatureMarkerType::SumPeakMarker)]);
  const bool backgroundSubtract = m_spectrum->backgroundSubtract();
  
  
  D3SpectrumExport::D3SpectrumChartOptions options( title, xAxisTitle, yAxisTitle, dataTitle,
      useLogYAxis, showVerticalGridLines, showHorizontalGridLines, legendEnabled, compactXAxis,
      showPeakUserLabels, showPeakEnergyLabels, showPeakNuclideLabels, showPeakNuclideEnergyLabels,
      showEscapePeakMarker, showComptonPeakMarker, showComptonEdgeMarker, showSumPeakMarker,
      backgroundSubtract, xMin, xMax,
      referc_line_json
  );
  options.m_legendShowsTitles = m_spectrum->legendShowsTitles();
  options.m_compactLegend = m_spectrum->compactLegend();
  

  return options;
}
#endif //#if( SpecUtils_ENABLE_D3_CHART )

/**
 Calls CompactFileManager's refactored and static method handleUserIncrementSampleNum
 */
void InterSpec::handleUserIncrementSampleNum( SpecUtils::SpectrumType type,
                                                      bool increment)
{
    CompactFileManager::handleUserIncrementSampleNum( type, increment, this, nullptr );
}

std::shared_ptr<DataBaseUtils::DbSession> InterSpec::sql()
{
  return m_sql;
};


void InterSpec::layoutSizeChanged( int w, int h )
{
  m_renderedWidth = w;
  m_renderedHeight = h;

#if( USE_LLM_INTERFACE )
  // A side panel shown before we were laid out was sized from the screen width; now size it right.
  if( m_llmSidePanel && m_llmSidePanelWidthGuessed && (w > 100) )
  {
    m_llmSidePanelWidth = llmSidePanelInitialWidth();
    m_llmSidePanel->setWidth( WLength( m_llmSidePanelWidth, WLength::Unit::Pixel ) );
    updateMobileButtonsForLlmSidePanel( true );
  }
#endif

#if( InterSpec_PHONE_ROTATE_FOR_TABS )
  if( isPhone() )
  {
    if( (w <= 20) || (h <= 20) )
    {
      w = wApp->environment().screenWidth();
      h = wApp->environment().screenHeight();
    }
    
    if( (w > 20) && (h > 20) )
    {
      const bool isVertical = (h > w);
      
      // If we are changing orientation - close all the open windows
      //  TODO: close are restore all the windows, instead of just closing them
      if( static_cast<bool>(m_toolsTabs) != isVertical )
      {
        //m_energyCalWindow and m_nuclideSearchWindow will get closed by `setToolTabsVisible(...)`
        if( m_gammaCountDialog )
          deleteGammaCountDialog();
        
        if( m_shieldingSourceFitWindow )
          closeShieldingSourceFit();
        
#if( USE_REL_ACT_TOOL )
        if( m_relActAutoWindow )
          m_relActAutoWindow->hide(); //rejects if, calling `handleRelActAutoClose()`
        if( m_relActManualWindow )
          m_relActManualWindow->hide(); //rejects if, calling `handleRelActManualClose()`
#endif
        
        if( m_multimedia )
          programmaticallyCloseMultimediaWindow();
        
#if( USE_REMOTE_RID )
        if( m_autoRemoteRidResultDialog )
          programaticallyCloseAutoRemoteRidResultDialog();
#endif
        if( m_gammaXsToolWindow )
          m_gammaXsToolWindow->hide(); //calls deleteGammaXsTool
        if( m_doseCalcWindow )
          deleteDoseCalcTool();
        if( m_1overR2Calc )
          deleteOneOverR2Calc();
        if( m_unitsConverter )
          deleteUnitsConverterTool();
        if( m_fluxTool )
          deleteFluxTool();
        if( m_makeDrfTool )
          handleCloseMakeDrfWindow( m_makeDrfTool.get() );
#if( USE_LEAFLET_MAP )
        if( m_leafletWindow )
          programmaticallyCloseLeafletMap();
#endif
        if( m_enterUri )
          m_enterUri->accept();
        assert( !m_enterUri );
#if( USE_TERMINAL_WIDGET )
        if( m_terminalWindow )
          m_terminalWindow->hide();
#endif
#if( USE_REMOTE_RID )
        if( m_remoteRidWindow )
          deleteRemoteRidWindow();
#endif
#if( USE_DETECTION_LIMIT_TOOL )
        if( m_simpleMdaWindow )
          handleSimpleMdaWindowClose();
        if( m_detectionLimitWindow )
          handleDetectionLimitWindowClose();
#endif
        // The help window is kept open (it is often read alongside the app), just re-fit to the screen.
        if( m_helpWindow )
          m_helpWindow->refitPhoneFullScreen();
        if( m_fileMetaInfoWindow )
          m_fileMetaInfoWindow->refitPhoneFullScreen();
        if( m_licenseWindow )
          deleteLicenseAndDisclaimersWindow();
        if( m_useInfoWindow )
          deleteWelcomeDialog( true );
        if( m_decayInfoWindow )
          deleteDecayInfoWindow();
        if( m_decayBatchCalc )
          deleteDecayBatchCalcWindow();
        if( m_addFwhmTool )
          deleteFwhmFromForegroundWindow();
        if( m_mcResponseTool )
          deleteMcResponseWindow();
        if( m_preserveCalibWindow )
          deleteEnergyCalPreserveWindow();
#if( USE_SEARCH_MODE_3D_CHART )
        if( m_3dViewWindow )
          handle3DSearchModeChartClose( m_3dViewWindow.get() );
#endif
        if( m_riidDisplay )
          programmaticallyCloseRiidResults();
        if( m_drfSelectWindow )
          closeDrfSelectWindow();

#if( USE_LLM_INTERFACE )
        // The assistant is deliberately kept open across rotation (closing it would drop any
        //  request in flight); its full-screen windows just need re-fitting to the new screen.
        if( m_llmToolWindow )
          m_llmToolWindow->refitPhoneFullScreen();
        if( m_llmTool )
          m_llmTool->refitPhoneWindows();
#endif
      }//if( we are changing orientation )
      
      setToolTabsVisible( isVertical );
    }//if( (w > 20) && (h > 20) )
  }//if( isPhone() )
#endif
  
  // A SimpleDialog limits its scrollable body to the window height from C++ (the value cannot come
  //  from a stylesheet - see SimpleDialog::updateBodySizeForWindow), so the arithmetic has to be
  //  redone every time the window changes size.  AuxWindows look after themselves in JavaScript.
  for( const Wt::Core::observing_ptr<Wt::WDialog> &dialog : m_trackedDialogs )
  {
    SimpleDialog * const simpleDialog = dialog ? dynamic_cast<SimpleDialog *>( dialog.get() ) : nullptr;
    if( simpleDialog )
      simpleDialog->updateBodySizeForWindow();
  }//for( each dialog we are tracking )


  const bool comactX = (h <= 420); //Apple iPhone 6+, 6s+, 7+, 8+
  if( (h > 20) && (comactX != m_spectrum->isAxisCompacted()) )
  {
    //Only set axis compact if it isnt already; dont ever set non-compact
    //  ToDo: For case screen is made small, so axis goes compact, then user
    //        makes screen large, currently wont un-compactify axis, even if
    //        user wants this; should evaluate if its worth checking the user
    //        preference about this.
    //const bool makeCompact = UserPreferences::preferenceValue<bool>( "CompactXAxis", this );
    
    if( comactX && !m_spectrum->isAxisCompacted() )
      m_spectrum->setCompactAxis( comactX );
    
    if( comactX && !m_timeSeries->isAxisCompacted() )
      m_timeSeries->setCompactAxis( comactX );
  }
}//void layoutSizeChanged( int w, int h )


bool InterSpec::isMobile() const
{
  return (m_clientDeviceType & MobileClient);
}

bool InterSpec::isPhone() const
{
  return (m_clientDeviceType & PhoneClient);
}

bool InterSpec::isTablet() const
{
  return (m_clientDeviceType & TabletClient);
}

bool InterSpec::isDesktop() const
{
  return (m_clientDeviceType & DesktopBrowserClient);
}

bool InterSpec::isDedicatedApp() const
{
  return (m_clientDeviceType & DedicatedAppClient);
}

bool InterSpec::isAndroid() const
{
  return (m_clientDeviceType & ClientDeviceType::AndroidClient);
}

void InterSpec::detectClientDeviceType()
{
  m_clientDeviceType= 0x0;

  InterSpecApp *app= dynamic_cast<InterSpecApp *>( wApp );
  if( !app )
    return;

  const bool phone  = app->isPhone();
  bool tablet = app->isTablet();
  bool mobile = app->isMobile();
  if( mobile && !phone && tablet )
    tablet = mobile = !UserPreferences::preferenceValue<bool>("TabletUseDesktopMenus", this);

  for( ClientDeviceType type= ClientDeviceType( 0x1 );
       type < NumClientDeviceType; type= ClientDeviceType( type << 1 ) )
  {
    switch( type )
    {
      case DesktopBrowserClient:
        if( !phone && !tablet && !mobile )
          m_clientDeviceType |= type;
        break;

      case PhoneClient:
        if( phone )
          m_clientDeviceType |= type;
        break;

      case TabletClient:
        if( tablet )
          m_clientDeviceType |= type;
        break;

      case MobileClient:
        if( mobile )
          m_clientDeviceType |= type;
        break;

      case DedicatedAppClient:
#if( !BUILD_FOR_WEB_DEPLOYMENT )
        m_clientDeviceType |= type;
#endif
        break;

      case AndroidClient:
        if( app->isAndroid() )
          m_clientDeviceType |= type;
        break;
        
      case NumClientDeviceType:
        break;
    }// switch( type )
  }// for( loop over ClientDeviceType enums )
}// void detectClientDeviceType()


void InterSpec::changeLocale( std::string languageCode )
{
  const string prevLangPref = UserPreferences::preferenceValue<string>("Language", this);
  //if( prevLangPref == local )
  //  return;
  
  const set<string> &languages = InterSpecApp::languagesAvailable();
  if( !languages.count(languageCode) && !languageCode.empty() )
  {
    passMessage( WString::tr("err-invalid-language").arg(languageCode),
                WarningWidget::WarningMsgHigh );
    return;
  }//if( !languages.count(languageCode) )
  
  UserPreferences::setPreferenceValue( "Language", languageCode, this );
  
  // Add the style class to the item selected
  if( m_languagesSubMenu )
  {
    for( WMenuItem *item : m_languagesSubMenu->items() )
    {
      item->removeStyleClass( "CurrentLanguage" );
      const string label = item->text().toUTF8();
      if( (label == languageCode)
         || (languageCode.empty() && (label == "Default")) )
      {
        item->addStyleClass( "CurrentLanguage" );
      }
    }//for( WMenuitem *item : m_languagesSubMenu->items() )
  }//if( m_languagesSubMenu )
  
  
  if( languageCode.empty() )
  {
    wApp->setLocale( WLocale() ); // the default locale is chosen.
  }else
  {
    wApp->setLocale( WLocale( languageCode ) );
    
    // Validation of distance/activity/whatever will not get updated, and ther are some strings
    //  like `WString("{1}: ").arg(WString::tr("some-localized-str"))` that wont update.
    passMessage( WString::tr("warn-language-restart"), WarningWidget::WarningMsgHigh );
  }
  
  WidgetUtils::updateThousandsCommas();
  
  // The legend tooltips are made here, in the session's language
  updateLegendInfo( SpecUtils::SpectrumType::Foreground );
  updateLegendInfo( SpecUtils::SpectrumType::SecondForeground );
  updateLegendInfo( SpecUtils::SpectrumType::Background );
}//void changeLocale( std::string locale );


void InterSpec::initDragNDrop()
{
  LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsFileUploadFcn);
  
  doJavaScript( "window._IS.ForegroundUpUrl='" +
               m_fileManager->foregroundDragNDrop()->url() + "';" );

  doJavaScript( "window._IS.BackgroundUpUrl='" +
               m_fileManager->backgroundDragNDrop()->url() + "';" );

  doJavaScript( "window._IS.SecondUpUrl='" +
               m_fileManager->secondForegroundDragNDrop()->url() + "';" );

  doJavaScript( "window._IS.DrfUpUrl='" + m_fileManager->drfDragNDrop()->url() + "';" );

#if( USE_BATCH_GUI_TOOLS )
  doJavaScript( "window._IS.BatchUploadEnabled=true;" );
  doJavaScript( "window._IS.BatchUpUrl='" +
               m_fileManager->batchDragNDrop()->url() + "';" );
#endif
  doJavaScript( "Wt.WT.FileUploadFcn();" );
}//void InterSpec::initDragNDrop()


void InterSpec::hotKeyPressed( const unsigned int value )
{
  if( m_toolsTabs )
  {
    //string expectedTxt;
    switch( value )
    {
      case '1': case '2': case '3': case '4': case '5': case '6': case '7':
      {
        const int tabIndex = value - '1';
        
        if( tabIndex < m_toolsTabs->count() )
        {
          m_toolsTabs->setCurrentIndex( tabIndex );
          handleToolTabChanged( tabIndex );
        }
        
        break;
      }// case '1' through '7'
        
        
      case 'h': case 'H':
        HelpSystem::createHelpWindow( "getting-started" );
        break;
      
      case 'k': case 'K':
        // TODO: decide how to handle this if the current reference lines are from the
        //       "Nuclide Search" tool
        if( m_referencePhotopeakLines )
          m_referencePhotopeakLines->clearAllLines();
        break;
      
      case 'l': case 'L':
        setLogY( !m_spectrum->yAxisIsLog() );
        break;
        
#if( USE_DB_TO_STORE_SPECTRA )
      case 's': case 'S':
        stateSave();
        break;
#endif

      case 'e': case 'E':
        createExportSpectrumFileDialog();
        break;
        
      case 'z':
        if( m_undo )
          m_undo->executeUndo();
        break;
        
      case 'Z':
        if( m_undo )
          m_undo->executeRedo();
        break;
    }//switch( value )
  }else
  {
    switch( value )
    {
      case '1': showCompactFileManagerWindow();       break;
      case '2': showPeakInfoWindow();                 break;
      case '3': showGammaLinesWindow();               break;
      case '4': showEnergyCalWindow();                break;
      case '5': showNuclideSearchWindow();            break;
      case 'l': setLogY( !m_spectrum->yAxisIsLog() ); break;
    }//switch( value )
  }//if( tool tabs visible ) / else
}//void hotKeyPressed( const int value )


void InterSpec::rightClickMenuClosed()
{
  m_rightClickEnergy = -DBL_MAX;
  m_rightClickRefLineHint.clear();
}//void rightClickMenuClosed()


void InterSpec::peakEditFromRightClick()
{
  if( m_rightClickEnergy < -99999.9 )
    return;
  createPeakEdit( m_rightClickEnergy );
}//void peakEditFromRightClick()


std::shared_ptr<const PeakDef> InterSpec::nearestPeak( const double energy ) const
{
  // Why not just call m_peakModel->nearestPeak(energy)
  std::shared_ptr<const PeakDef> nearPeak;
  double minDE = std::numeric_limits<double>::infinity();
  
  const int nrow = m_peakModel->rowCount();
  for( int row = 0; row < nrow; ++row )
  {
    WModelIndex index = m_peakModel->index( row, 0 );
    const PeakModel::PeakShrdPtr &peak = m_peakModel->peak( index );
    const double dE = fabs( peak->mean() - energy );
    if( (dE < minDE)
        && ((energy > peak->lowerX()) && (energy < peak->upperX())) )
    {
      minDE = dE;
      nearPeak = peak;
    }//if( dE < minDE )
  }//for( int row = 0; row < nrow; ++row )

#if( PERFORM_DEVELOPER_CHECKS )
  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_peakModel->peaks();
  assert( !nearPeak || !peaks || (std::find(begin(*peaks), end(*peaks), nearPeak) != end(*peaks)) );
#endif

  return nearPeak;
}//std::shared_ptr<const PeakDef> nearestPeak() const


void InterSpec::refitPeakFromRightClick( const PeakSearchGuiUtils::RefitPeakType type )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  PeakSearchGuiUtils::refit_peaks_from_right_click( this, m_rightClickEnergy, type );
}//void refitPeakFromRightClick()


void InterSpec::setMeanToRefPhotopeak()
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  PeakSearchGuiUtils::refit_peak_with_photopeak_mean( this, m_rightClickEnergy, m_rightClickRefLineHint );
}//void setMeanToRefPhotopeak()


void InterSpec::addPeakFromRightClick()
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  PeakSearchGuiUtils::add_peak_from_right_click( this, m_rightClickEnergy, m_rightClickRefLineHint );
}//void addPeakFromRightClick()


void InterSpec::makePeakFromRightClickHaveOwnContinuum()
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  const std::shared_ptr<const SpecUtils::Measurement> data = m_spectrum->data();
  std::shared_ptr<const PeakDef> peak = nearestPeak( m_rightClickEnergy );
  if( !peak || !data
      || m_rightClickEnergy < peak->lowerX()
      || m_rightClickEnergy > peak->upperX() )
  {
    passMessage( WString::tr("err-no-roi-to-add-peak"), WarningWidget::WarningMsgInfo );
    return;
  }//if( !peak )
  
  std::shared_ptr<const PeakContinuum> oldcont = peak->continuum();
  
  PeakDef newpeak(*peak);
  std::shared_ptr<PeakContinuum> cont
                                = std::make_shared<PeakContinuum>( *oldcont );
  newpeak.setContinuum( cont );
  
  const bool isHPGe = PeakFitUtils::is_likely_high_res( this );
  
  // A region peak does not have a width to get a range from, and is not fit, so stays as it is
  if( newpeak.gausPeak() )
  {
    cont->setRange( -1.0, -1.0 );
    const size_t lowbin = findROILimit( newpeak, data, false, isHPGe );
    const size_t upbin  = findROILimit( newpeak, data, true, isHPGe );
    cont->setRange( data->gamma_channel_lower( lowbin ), data->gamma_channel_upper( upbin ) );
  }//if( newpeak.gausPeak() )
  
  m_peakModel->removePeak( peak );
  addPeak( newpeak, true, SpecUtils::SpectrumType::Foreground );
  
  if( newpeak.gausPeak() )
    refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::Standard );
  
  //Now we gotta refit the peaks that have the continuum we took this peak from
  std::shared_ptr<const std::deque< PeakModel::PeakShrdPtr > > peaks;
  peaks = m_peakModel->peaks();
  if( !peaks )
    return;
  
  // The peaks left in the ROI get a new continuum too: the old one is that of the peaks undo brings back
  const std::shared_ptr<PeakContinuum> neighborcont = std::make_shared<PeakContinuum>( *oldcont );
  neighborcont->setRange( -1.0, -1.0 );
  
  double minx = std::numeric_limits<double>::infinity();
  double maxx = -std::numeric_limits<double>::infinity();
  bool have_gaus_neighbor = false;
  vector<PeakModel::PeakShrdPtr > oldneighbors;
  vector<PeakDef> newneighbors;
  for( deque< PeakModel::PeakShrdPtr >::const_iterator iter = peaks->begin();
       iter != peaks->end(); ++iter )
  {
    if( (*iter)->continuum() == oldcont )
    {
      oldneighbors.push_back( *iter );
      newneighbors.push_back( *(*iter) );
      newneighbors.back().setContinuum( neighborcont );
      
      double a = (*iter)->lowerX(), z = (*iter)->upperX();  //of a region peak, see above
      if( (*iter)->gausPeak() )
      {
        have_gaus_neighbor = true;
        const size_t lowbin = findROILimit( newneighbors.back(), data, false, isHPGe );
        const size_t upbin  = findROILimit( newneighbors.back(), data, true, isHPGe );
        a = data->gamma_channel_lower( lowbin );
        z = data->gamma_channel_upper( upbin );
      }//if( (*iter)->gausPeak() )
      minx = std::min( minx, a );
      maxx = std::max( maxx, z );
    }//if( (*iter)->continuum() == oldcont )
  }//for( iterate over peaks )
  
  if( oldneighbors.empty() )
    return;
  
  neighborcont->setRange( minx, maxx );
  for( PeakDef &neighbor : newneighbors )
    neighbor.setAreaFromData( data );  //only for a region peak; the others are fit
  m_peakModel->updatePeaks( oldneighbors, newneighbors );
  if( !have_gaus_neighbor )
    return;
  
  const double oldenergy = m_rightClickEnergy;
  m_rightClickEnergy = oldneighbors[0]->mean();
  refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::Standard );
  m_rightClickEnergy = oldenergy;
}//void makePeakFromRightClickHaveOwnContinuum()


void InterSpec::handleChangeContinuumTypeFromRightClick( const int continuum_type )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  PeakSearchGuiUtils::change_continuum_type_from_right_click( this, m_rightClickEnergy,
                                                             continuum_type );
}//InterSpec::handleChangeContinuumTypeFromRightClick(...)


void InterSpec::handleChangeSkewTypeFromRightClick( const int peak_skew_type )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  PeakSearchGuiUtils::change_skew_type_from_right_click( this, m_rightClickEnergy,
                                                        peak_skew_type );
}//void handleChangeSkewTypeFromRightClick( const int peak_continuum_offset_type )


void InterSpec::shareContinuumWithNeighboringPeak( const bool shareWithLeft )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  std::shared_ptr<const PeakDef> peak = nearestPeak( m_rightClickEnergy );
  if( !peak || m_rightClickEnergy < peak->lowerX() || m_rightClickEnergy > peak->upperX() )
  {
    passMessage( WString::tr("err-no-roi-to-add-peak"), WarningWidget::WarningMsgInfo );
    return;
  }//if( !peak )
  
  std::shared_ptr<const std::deque< PeakModel::PeakShrdPtr > > peaks;
  peaks = m_peakModel->peaks();
  
  if( !peaks )
    return;
  
  std::shared_ptr<const PeakDef> peaktoshare;
  deque<PeakModel::PeakShrdPtr >::const_iterator iter;
  
//  std::function<bool(const PeakModel::PeakShrdPtr &, const PeakModel::PeakShrdPtr &)> meansort;
//  meansort = boost::bind( &PeakModel::compare, boost::placeholders::_1, boost::placeholders::_2, PeakModel::kMean, Wt::SortOrder::Ascending );
//  iter = lower_bound( peaks->begin(), peaks->end(), peak, meansort );
  iter = std::find( peaks->begin(), peaks->end(), peak );
  
  if( iter==peaks->end() || (*iter)!=peak )
    throw runtime_error( "shareContinuumWithNeighboringPeak: "
                         "error searching for peak I should have found" );
  
  if( shareWithLeft )
  {
    if( iter == peaks->begin() )
      return;
    peaktoshare = *(iter-1);
  }else
  {
    if( (iter+1) == peaks->end() )
      return;
    peaktoshare = *(iter+1);
  }//if( shareWithLeft ) / else
  
  if( peak->continuum() == peaktoshare->continuum() )
    return;
  
  if( !peaktoshare->continuum()->isPolynomial() || !peaktoshare->gausPeak() )
    return;
  
  vector<PeakModel::PeakShrdPtr> leftpeaks, rightpeaks;
  vector<PeakModel::PeakShrdPtr> &pp = (shareWithLeft ? rightpeaks : leftpeaks);
  vector<PeakModel::PeakShrdPtr> &op = (shareWithLeft ? leftpeaks : rightpeaks);
  
  for( auto iter = peaks->begin(); iter != peaks->end(); ++iter )
  {
    if( (*iter)->continuum() == peak->continuum() )
      pp.push_back( *iter );
    else if( (*iter)->continuum() == peaktoshare->continuum() )
      op.push_back( *iter );
  }//for( iterate over peaks )
  
  
  std::shared_ptr<const PeakContinuum> oldcontinuum = peaktoshare->continuum();
  std::shared_ptr<PeakContinuum> continuum = std::make_shared<PeakContinuum>( *oldcontinuum );
  
  const double minx = min( leftpeaks[0]->lowerX(), rightpeaks[0]->lowerX() );
  const double maxx = max( leftpeaks[0]->upperX(), rightpeaks[0]->upperX() );
  continuum->setRange( minx, maxx );
  
  //Make sure the order polynomial is at least the minimum of either side
  if( leftpeaks[0]->continuum()->isPolynomial()
      && continuum->type() < leftpeaks[0]->continuum()->type() )
    continuum->setType( leftpeaks[0]->continuum()->type() );
  
  if( rightpeaks[0]->continuum()->isPolynomial()
     && continuum->type() < rightpeaks[0]->continuum()->type() )
    continuum->setType( rightpeaks[0]->continuum()->type() );
  
  
  for( PeakModel::PeakShrdPtr &p : leftpeaks )
  {
    PeakDef newpeak( *p );
    newpeak.setContinuum( continuum );
    m_peakModel->removePeak( p );
    addPeak( newpeak, false, SpecUtils::SpectrumType::Foreground );
  }//for( PeakModel::PeakShrdPtr &p : leftpeaks )
  
  for( PeakModel::PeakShrdPtr &p : rightpeaks )
  {
    PeakDef newpeak( *p );
    newpeak.setContinuum( continuum );
    m_peakModel->removePeak( p );
    addPeak( newpeak, false, SpecUtils::SpectrumType::Foreground );
  }//for( PeakModel::PeakShrdPtr &p : leftpeaks )

  
//Instead of the more computationally expensive stuff (lots of signals get
//  emmitted, tables re-rendered, and charts re-drawn - although hopefully
//  mostly lazili) above, you could do the following not very nice const casts
//  std::shared_ptr<PeakContinuum> continuum;
//  continuum = boost::const_pointer_cast<PeakContinuum>( peaktoshare->continuum() );
//  if( shareWithLeft )
//    continuum->setRange( peaktoshare->lowerX(), peak->upperX() );
//  else
//    continuum->setRange( peak->lowerX(), peaktoshare->upperX() );
//  boost::const_pointer_cast<PeakDef>(peak)->setContinuum( continuum );

  refitPeakFromRightClick( PeakSearchGuiUtils::RefitPeakType::Standard );
}//void shareContinuumWithNeighboringPeak( const bool shareWithLeft )


void InterSpec::deletePeakFromRightClick()
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  std::shared_ptr<const PeakDef> peak = nearestPeak( m_rightClickEnergy );
  if( !peak )
  {
    passMessage( WString::tr("err-no-peak-to-del"), WarningWidget::WarningMsgInfo );
    return;
  }

  m_peakModel->removePeak( peak );
}//void deletePeakFromRightClick()




void InterSpec::setPeakNuclide( const std::shared_ptr<const PeakDef> peak,
                                     std::string nuclide )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  //TODO: should probably add in some error logging or something
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  if( !peak || nuclide.empty() || !db )
  {
    cerr << "InterSpec::setPeakNuclide(): invalid input" << endl;
    return;
  }//if( !peak || nuclide.empty() || !db )
  
  WModelIndex index = m_peakModel->indexOfPeak( peak );
  if( !index.isValid() )
  {
    cerr << "InterSpec::setPeakNuclide(): couldnt find index for peak"
         << endl;
    return;
  }//if( !index.isValid() )
  
  index = m_peakModel->index( index.row(), PeakModel::kIsotope );
  
  m_peakModel->setData( index, Wt::cpp17::any(WString(nuclide)) );
  
  const PeakModel::PeakShrdPtr &p = m_peakModel->peak(index);
  
  //Reactions not implemented yet.
  if( !p || !p->hasSourceGammaAssigned() )
    return;
  
  //Check if source is same as showing reference line, if so, set peak color to that.
  //ToDo: implement this if the user types into the Peak Manager.
  vector<ReferenceLineInfo> refLines;
  if( m_referencePhotopeakLines )
    refLines = m_referencePhotopeakLines->showingNuclides();
  
  // Try for a simple match - that is if the ref lines were for a nuclide, element, or reaction
  for( const auto &lines : refLines )
  {
    if( (lines.m_nuclide && (lines.m_nuclide==p->parentNuclide()))
       || (lines.m_element && (lines.m_element==p->xrayElement()))
       || (p->reaction() && lines.m_reactions.count(p->reaction()))
      )
    {
      index = m_peakModel->index( index.row(), PeakModel::kPeakLineColor );
      m_peakModel->setData( index, Wt::cpp17::any(WString(lines.m_input.m_color.cssText())) );
      
      return;
    }
  }//for( const auto &lines : refLines )
  
  // Lets try check each of the lines
  for( const auto &lines : refLines )
  {
    if( lines.m_nuclide || lines.m_element || !lines.m_reactions.empty() )
      continue;
    
    for( const ReferenceLineInfo::RefLine &line : lines.m_ref_lines )
    {
      if( (line.m_parent_nuclide && (line.m_parent_nuclide == p->parentNuclide()))
         || (line.m_element && (line.m_element == p->xrayElement()))
         || (line.m_reaction && (line.m_reaction == p->reaction()))
         )
      {
        index = m_peakModel->index( index.row(), PeakModel::kPeakLineColor );
        m_peakModel->setData( index, Wt::cpp17::any(WString(lines.m_input.m_color.cssText())) );
        
        return;
      }
    }//for( const ReferenceLineInfo::RefLine &line : lines.m_ref_lines )
      
  }//for( const auto &lines : refLines )
  
}//void setPeakNuclide(...)


void InterSpec::updateRightClickNuclidesMenu(
                                  const std::shared_ptr<const PeakDef> peak,
                                  std::shared_ptr< std::vector<std::string> > nuclides )
{
  //TODO: should probably add in some error logging or something
  PopupDivMenu *menu = m_rightClickNuclideSuggestMenu;
  
  if( !peak || !nuclides || m_rightClickEnergy < 0.0 ||!menu )
    return;
  
  // In Wt 4, we cant `delete` menu items directly; use removeItem() which returns
  //  a unique_ptr that will auto-delete when it goes out of scope.
  {
    vector<WMenuItem *> toRemove;
    for( WMenuItem *item : menu->items() )
    {
      if( !item->hasStyleClass("PhoneMenuBack") && !item->hasStyleClass("PhoneMenuClose") )
        toRemove.push_back( item );
    }
    for( WMenuItem *item : toRemove )
      menu->removeItem( item );
  }

  
  for( size_t i = 0; i < nuclides->size(); ++i )
  {
    const std::string &nuc = (*nuclides)[i];
    
    if( i==0 && nuc.size()
        && (peak->parentNuclide() || peak->reaction() || peak->xrayElement())  )
    {
      PopupDivMenuItem *item = menu->addMenuItem( nuc, "", true );
      item->addStyleClass( "PopupMenuHeaderItem" );
    }else if( nuc.size() )
    {
      PopupDivMenuItem *item = menu->addMenuItem( nuc, "", true );
      
      if( nuc[0]=='(' && nuc[nuc.size()-1]==')' )
        item->disable();
      else
        item->triggered().connect( this, [this, peak, nuc](){ setPeakNuclide( peak, nuc ); } );
    }else if( i != (nuclides->size()-1) )
    {
      menu->addSeparator();
    }
  }//for( size_t i = 0; i < nuclides->size(); ++i )
  
  //Adjust the menu so its all visible, since it may be larger now, but first
  //  check to make sure the menu is still visible.  We have to do this client
  //  side since the server is unaware whats hidden/visible.
  WMenuItem *parentItem = menu->parentItem();
  WMenu *parentMenu = (parentItem ? parentItem->parentMenu() : (WMenu *)0);
  if( !isMobile() && parentMenu )
  {
    //The positioning margin is copied from WPopupMenu.js and could change in
    //  future versions of Wt (current 3.3.4).  The AdjustTopPos(...) function
    //  is from PopupDiv.cpp, and makes sure Wts positioning is reasonable.
    doJavaScript(  "setTimeout(function(){try{"
                     "var u=" + menu->jsRef() + ", p=" + parentItem->jsRef() + ";"
                     "if(u.style.display==='block'){"
                       "var m=Wt.WT.px(u,'paddingTop')+Wt.WT.px(u,'borderTopWidth');"
                       "Wt.WT.positionAtWidget(u.id,p.id, Wt.WT.Horizontal,-m);"
                       "Wt.WT.AdjustTopPos(u.id);"
                     "}"
                   "}catch(e){console.log('Failed re-positioning menu');}},0);" );
  }//if( !isMobile() && parentMenu )
  
  if( nuclides->empty() )
  {
    PopupDivMenuItem *item = menu->addMenuItem( WString::tr("rclick-mi-no-nuc-suggestions"), "", true );
    item->addStyleClass( "PopupMenuHeaderItem" );
  }
  
  WApplication *app = wApp;
  if( app )
    app->triggerUpdate();
}//updateRightClickNuclidesMenu()


void InterSpec::handleLeftClick( double energy, double counts,
                                double pageX, double pageY,
                                const std::string &ref_line_info )
{
  // For touch screen non-mobile devices, the right-click menu may be showing
  //  since when it is touch activated (by holding down for >600ms), there is
  //  no mouse-leave signal to cause it to leave.
  //  Note: I dont think m_rightClickMenu is ever null, but we'll check JIC
  if( m_rightClickMenu && !m_rightClickMenu->isHidden() )
    m_rightClickMenu->hide();

  if( (m_toolsTabs && (m_currentToolsTab == m_toolsTabs->indexOf(m_nuclideSearchContainer)))
      || m_nuclideSearchWindow )
  {
    setIsotopeSearchEnergy( energy );
    return;
  }
  
#if( USE_TERMINAL_WIDGET )
  if( m_toolsTabs && m_terminal
      && (m_toolsTabs->currentIndex() == m_toolsTabs->indexOf(m_terminal.get())) )
  {
    m_terminal->chartClicked(energy,counts,pageX,pageY);
  }
#endif
  
  if( (m_toolsTabs && (m_currentToolsTab == m_toolsTabs->indexOf(m_peakInfoDisplay.get())))
     || m_peakInfoWindow )
  {
    m_peakInfoDisplay->handleChartLeftClick( energy );
    return;
  }
}//void handleLeftClick(...)




void InterSpec::handleRightClick( double energy, double counts,
                                  double pageX, double pageY,
                                 const std::string &ref_line_info )
{
  if( !m_dataMeasurement )
    return;
  
  const std::shared_ptr<const PeakDef> peak = nearestPeak( energy );
  m_rightClickEnergy = energy;
  m_rightClickRefLineHint = ref_line_info;
  
  shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_peakModel->peaks();

  // The no-peak menu items (kFitNewPeakNotInRoi, kAddPeakNotInRoi, kSearchEnergy) are
  // always built; kSimpleMda/kSimpleActivityCalc are built only when USE_DETECTION_LIMIT_TOOL
  // is on.  Bail only when there's truly nothing meaningful to show.
  if( !peaks )
    return;
  
  //We actually need to make a copy of peaks since we will post to outside the
  //  main thread where the deque is expected to remain constant, however, the
  //  PeakModel deque may get changed by like the user deleting a peak.
  if( peaks )
    peaks = make_shared< std::deque<shared_ptr<const PeakDef>>>( begin(*peaks), end(*peaks) );
  else
    peaks = make_shared<std::deque<shared_ptr<const PeakDef>>>();
  
  char energy_str[32] = { '\0' };
  snprintf( energy_str, sizeof(energy_str), "%.1f", energy );
  
  // Get just the parent name of the ref lines (for now we will assume ref_line_name could be of
  //  the form "Th232;S.E. of 2614.5 keV".
  string parent = ref_line_info;
  const SandiaDecay::Nuclide *ref_nuc = nullptr;
  
  if( !parent.empty() )
  {
    const size_t pos = parent.find(';');
    if( pos != string::npos )
      parent = parent.substr(0,pos);
    SpecUtils::trim(parent);
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    ref_nuc = db->nuclide(parent);
  }//if( !parent.empty() )
  
  
  //see how many other peaks share ROI
  size_t npeaksInRoi = 0;
  if( peak )
  {
    for( const PeakModel::PeakShrdPtr &p : *peaks )
      npeaksInRoi += (p->continuum() == peak->continuum());
  }//if( peak )
  
  for( RightClickItems i = RightClickItems(0);
      i < kNumRightClickItems; i = RightClickItems(i+1) )
  {
    switch( i )
    {
      case kPeakEdit: 
      case kDeletePeak:
      case kAddPeakToRoi:
        m_rightClickMenutItems[i]->setHidden( !peak );
      break;
      
      case kRefitPeakStandard:
        m_rightClickMenutItems[i]->setHidden( !peak || !peak->gausPeak() || (npeaksInRoi > 1) );
      break;
        
      case kRefitRoiStandard:
      case kRefitRoiAgressive:
        m_rightClickMenutItems[i]->setHidden( !peak || !peak->gausPeak() || (npeaksInRoi < 2) );
      break;
        
      case kRefitPeakWithDrfFwhm:
        m_rightClickMenutItems[i]->setHidden( !peak || !peak->gausPeak() );
      break;
        
      case kChangeContinuum:
      {
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peak && m_rightClickChangeContinuumMenu )
        {
          // Disable current continuum type, enable all others
          const vector<WMenuItem *> items = m_rightClickChangeContinuumMenu->items();
          const char *labelTxt = PeakContinuum::offset_type_label_tr( peak->continuum()->type() );
          for( WMenuItem *item : items )
            item->setDisabled( item->text().key() == labelTxt );
        }//if( peak )
        
        break;
      }//case kChangeContinuum:
        
      case kChangeSkew:
      {
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peak && m_rightClickChangeSkewMenu )
        {
          // Disable current skew type, enable all others
          const vector<WMenuItem *> items = m_rightClickChangeSkewMenu->items();
          const char *labelTxt = PeakDef::to_label( peak->skewType() );
          for( WMenuItem *item : items )
            item->setDisabled( item->text() == labelTxt );
        }//if( peak && m_rightClickChangeSkewMenu )
      }//case kChangeSkew:
        
      case kChangeNuclide:
      {
        assert( m_rightClickNuclideSuggestMenu );
        
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peak && m_rightClickNuclideSuggestMenu )
        {
          // In Wt 4, we cant `delete` menu items directly; use removeItem()
          {
            vector<WMenuItem *> toRemove;
            for( WMenuItem *item : m_rightClickNuclideSuggestMenu->items() )
            {
              if( !item->hasStyleClass("PhoneMenuBack")
                  && !item->hasStyleClass("PhoneMenuClose") )
                toRemove.push_back( item );
            }
            for( WMenuItem *item : toRemove )
              m_rightClickNuclideSuggestMenu->removeItem( item );
          }
          
          m_rightClickNuclideSuggestMenu->addMenuItem( WString::tr("rclick-mi-calc-status"),
                                                       "", false );
          
          Wt::WServer *server = Wt::WServer::instance();
          assert( server );
          if( server )  //this should always be true
          {
            Wt::WIOService &io = server->ioService();
            std::shared_ptr< vector<string> > candidates
                                       = std::make_shared<vector<string> >();
            // populateCandidateNuclides runs on a worker, then posts `updater` to this session.
            //  "Clear Session..." may have destroyed this InterSpec by then, so name it by widget id
            //  (an inert string, safe to copy on the worker) rather than capturing `this`.
            const WidgetUtils::WidgetHandle viewerHandle( this );
            std::function<void(void)> updater = [viewerHandle, peak, candidates](){
              InterSpec * const viewer = viewerHandle.resolve_as<InterSpec>();
              if( viewer )
                viewer->updateRightClickNuclidesMenu( peak, candidates );
            };
            
            std::shared_ptr<const SpecUtils::Measurement> hist = displayedHistogram( SpecUtils::SpectrumType::Foreground );
            std::shared_ptr<const SpecMeas> meas = measurment( SpecUtils::SpectrumType::Foreground );
            std::shared_ptr<const DetectorPeakResponse> detector;
            if( !!meas )
              detector = meas->detector();
        
            shared_ptr<const deque<shared_ptr<const PeakDef>>> hintpeaks;
            if( m_dataMeasurement )
              hintpeaks = m_dataMeasurement->automatedSearchPeaks( m_displayedSamples );
//            if( !hintpeaks || (!!peaks && hintpeaks->size() <= peaks->size()) )
//              hintpeaks = peaks;
            
            //Make a copy of hintpeaks deque since we will be posting to outside
            //  the main thread, where the original deque could actually get
            //  modified by another call, but what we're posting to expected it
            //  to remain constant.
            if( hintpeaks )
              hintpeaks = make_shared< std::deque< PeakModel::PeakShrdPtr > >( begin(*hintpeaks), end(*hintpeaks) );
            
            vector<ReferenceLineInfo> refLines;
            if( m_referencePhotopeakLines )
              refLines = m_referencePhotopeakLines->showingNuclides();
            
            if( parent.empty() && m_refLineDynamic && m_refLineDynamic->isActive() )
            {
              bool parentIsInRef = false;
              for( size_t i = 0; !parentIsInRef && (i < refLines.size()); ++i )
                parentIsInRef = SpecUtils::iequals_ascii(refLines[i].m_input.m_input_txt, parent);
              shared_ptr<vector<pair<double,ReferenceLineInfo>>> dynamic_lines = m_refLineDynamic->current_lines();
              for( size_t i = 0; !parentIsInRef && dynamic_lines && (i < dynamic_lines->size()); ++i )
              {
                parentIsInRef = SpecUtils::iequals_ascii( (*dynamic_lines)[i].second.m_input.m_input_txt, parent );
                if( parentIsInRef )
                  refLines.insert( begin(refLines), (*dynamic_lines)[i].second );
              }
            }//if( !ref_nuc.empty() )
            
            const string session_id = wApp->sessionId();

            const std::shared_ptr<const PeakFitDetPrefs> fitPrefs = meas ? meas->peakFitDetPrefs() : nullptr;
            assert( fitPrefs );
            const PeakFitUtils::CoarseResolutionType det_type
              = PeakFitUtils::effective_det_type( fitPrefs, hist, meas );

            std::function<void(void)> worker = [=](){
              IsotopeId::populateCandidateNuclides( hist, peak, hintpeaks,
                      peaks, refLines, detector, det_type, session_id, candidates, updater );
            };
            
            boost::asio::post( io, worker );
          }//if( server )
        }//if( peak && m_rightClickNuclideSuggestMenu )
        
        break;
      }//case kChangeNuclide:
        
      case kSetMeanToNucOrRefLinePhotopeak:
      {
        const float src_energy = peak ? PeakSearchGuiUtils::source_or_reference_line_near_peak_energy( this, *peak, ref_line_info ) : 0.0;
        const bool hide = (!peak || (src_energy < 10.0f));
        
        m_rightClickMenutItems[i]->setHidden( hide );
        if( !hide )
        {
          char src_energy_str[32] = { '\0' };
          snprintf( src_energy_str, sizeof(src_energy_str), "%.1f", src_energy );
          m_rightClickMenutItems[i]->setText( WString::tr("rclick-mi-fix-energy").arg( src_energy_str ) );
        }//if( !hide )
        
        break;
      }//case kSetMeanToNucOrRefLinePhotopeak:
        
      case kShareContinuumWithLeftPeak:
      {
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peaks && peak )
        {
          auto iter = std::find( peaks->begin(), peaks->end(), peak );
          if( iter == peaks->begin() )
          {
            m_rightClickMenutItems[i]->setHidden( true );
            break;
          }//if( iter == peaks.begin() )
          
          if( iter==peaks->end() || (*iter)!=peak )
            throw runtime_error( "InterSpec::handleRightClick: "
                                "error searching for peak I should have found 1" );
          
          PeakModel::PeakShrdPtr leftpeak = *(iter - 1);
          if( leftpeak->continuum() == peak->continuum()
             || !leftpeak->continuum()->isPolynomial() )
          {
            m_rightClickMenutItems[i]->setHidden( true );
            break;
          }//if( it alread shares a continuum with the left peak )
          
          const double leftupper = leftpeak->upperX();
          const double rightlower = peak->lowerX();
          const double rightupper = peak->upperX();
          
          //The below 2.0 is arbitrary
          const bool show = ((rightlower-leftupper) < 2.0*(rightupper-rightlower));
          m_rightClickMenutItems[i]->setHidden( !show );
        }//if( peak )
        
        break;
      }//case kShareContinuumWithLeftPeak:
        
        
      case kShareContinuumWithRightPeak:
      {
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peaks && peak )
        {
          auto iter = std::find( peaks->begin(), peaks->end(), peak );
          
          if( iter==peaks->end() || (*iter)!=peak )
            throw runtime_error( "InterSpec::handleRightClick: "
                                "error searching for peak I should have found 2" );
          
          if( (iter+1) == peaks->end() )
          {
            m_rightClickMenutItems[i]->setHidden( true );
            break;
          }//if( iter == peaks.begin() )
          
          
          PeakModel::PeakShrdPtr rightpeak = *(iter + 1);
          if( rightpeak->continuum() == peak->continuum()
             || !rightpeak->continuum()->isPolynomial() )
          {
            m_rightClickMenutItems[i]->setHidden( true );
            break;
          }//if( it already shares a continuum with the left peak )
          
          const double rightlower = rightpeak->lowerX();
          const double leftlower = peak->lowerX();
          const double leftupper = peak->upperX();
          
          //The below 2.0 is arbitrary
          const bool show = ((rightlower-leftupper) < 2.0*(leftupper-leftlower));
          m_rightClickMenutItems[i]->setHidden( !show );
        }//if( peaks && peak )
        
        break;
      }//case kShareContinuumWithRightPeak:
      
      
      case kMakeOwnContinuum:
      {
        m_rightClickMenutItems[i]->setHidden( !peak );
        
        if( peaks && peak )
        {
          bool shares = false;
          std::shared_ptr<const PeakContinuum> cont = peak->continuum();
          for( PeakModel::PeakShrdPtr p : *peaks )
            shares = (shares || (p!=peak && p->continuum()==cont) );
          m_rightClickMenutItems[i]->setHidden( !shares );
        }//if( peaks && peak )
        
        break;
      }//kMakeOwnContinuum
        
      // General-purpose no-peak items (always built):
      case kFitNewPeakNotInRoi:
      {
        m_rightClickMenutItems[i]->setHidden( !!peak );

        if( !peak )
          m_rightClickMenutItems[i]->setText( WString::tr("rclick-mi-fit-new-peak").arg(energy_str) );

        break;
      }//case kFitNewPeakNotInRoi:

      case kAddPeakNotInRoi:
      {
        m_rightClickMenutItems[i]->setHidden( !!peak ); //"Add peak..."
        break;
      }//case kAddPeakNotInRoi:

      case kSearchEnergy:
      {
        m_rightClickMenutItems[i]->setHidden( !!peak );

        if( !peak )
          m_rightClickMenutItems[i]->setText( WString::tr("rclick-mi-search-energy").arg(energy_str) ); //"Search near {1} keV"

        break;
      }//case kSearchEnergy:

#if( USE_DETECTION_LIMIT_TOOL )
      case kSimpleMda:
      {
        m_rightClickMenutItems[i]->setHidden( !!peak );
        
        if( !peak )
        {
          WString target_txt;
          const tuple<const SandiaDecay::Nuclide *, double, float> near_line
                                = PeakSearchGuiUtils::nuclide_reference_line_near( this, energy, parent );
          const SandiaDecay::Nuclide *ref_nuc = get<0>(near_line);
          const float ref_energy = get<2>(near_line);
            
          
          
          
          if( ref_nuc && (ref_energy > 10.0) )
          {
            char buffer[64] = { '\0' };
            snprintf( buffer, sizeof(buffer), "%s, %.1f keV", ref_nuc->symbol.c_str(), ref_energy );
            target_txt = WString::fromUTF8( buffer );
          }//if( ref_energy > 10.0 )
          
          if( target_txt.empty() )
            target_txt = WString("{1} keV").arg(energy_str);
          
          m_rightClickMenutItems[i]->setText( WString::tr("rclick-simple-mda").arg(target_txt) ); //"Quick MDA {1}..."
        }//if( !peak )
        
        break;
      }//case kSimpleMda:
        
      case kSimpleActivityCalc:
      {
        const bool showItem = (peak && peak->parentNuclide());
        m_rightClickMenutItems[i]->setHidden( !showItem );
        
        if( showItem )
        {
          const SandiaDecay::Nuclide *nuc = peak->parentNuclide();
          m_rightClickMenutItems[i]->setText( WString::tr("rclick-simple-activity-calc").arg( nuc->symbol ) );
        }//if( showItem )
        
        break;
      }//case kSimpleActivityCalc:
#endif  //USE_DETECTION_LIMIT_TOOL
        
        
      case kNumRightClickItems:
      break;
    }//switch( i )
  }//for( loop over right click menu items )
  
  if( m_rightClickMenu->isMobile() )
    m_rightClickMenu->showMobile();
  else
    m_rightClickMenu->popup( WPoint(pageX,pageY) );
}//void handleRightClick(...)


void InterSpec::createPeakEdit( double energy )
{
  auto create_editor = [this]( double ene ){
    m_peakEditWindow = AuxWindow::make<PeakEditWindow>( ene, m_peakModel, this );
    m_peakEditWindow->editingDone().connect( this, &InterSpec::deletePeakEdit );
    m_peakEditWindow->finished().connect( this, &InterSpec::deletePeakEdit );
    m_peakEditWindow->resizeToFitOnScreen();
    
    PeakEdit *editor = m_peakEditWindow->peakEditor();
    if( !editor->isEditingValidPeak() )
    {
      if( m_peakEditWindow ) AuxWindow::deleteAuxWindow( m_peakEditWindow.get() );
      assert( !m_peakEditWindow );
      return;
    }//if( !editor->isEditingValidPeak() )
  };//
  
  auto change_peak = [this,create_editor]( double ene ){
    if( m_peakEditWindow )
    {
      PeakEdit *editor = m_peakEditWindow->peakEditor();
      editor->changePeak( ene );
    }else
    {
      create_editor( ene );
    }
  };//change_peak
  
  
  if( m_peakEditWindow )
  {
    PeakEdit *editor = m_peakEditWindow->peakEditor();
    const double prev_energy = editor->currentPeakEnergy();
    
    change_peak( energy );
    
    auto undo = [prev_energy,change_peak](){ change_peak( prev_energy ); };
    auto redo = [energy,change_peak](){ change_peak( energy ); };
    if( m_undo )
      m_undo->addUndoRedoStep( undo, redo, "Change peak editor peak." );
  }else
  {
    create_editor( energy );
    
    auto undo = [this](){
      if( m_peakEditWindow )
      {
        AuxWindow::deleteAuxWindow( m_peakEditWindow.get() );
        assert( !m_peakEditWindow );
      }
    };
    
    auto redo = [energy,change_peak](){ change_peak( energy ); };
    if( m_undo )
      m_undo->addUndoRedoStep( undo, redo, "Open peak editor." );
  }//if( m_peakEditWindow ) / else
}//void createPeakEdit( Wt::WMouseEvent event )


PeakEditWindow *InterSpec::peakEdit()
{
  return m_peakEditWindow.get();
}


void InterSpec::deletePeakEdit()
{
  if( !m_peakEditWindow )
    return;
  
  PeakEdit *editor = m_peakEditWindow->peakEditor();
  assert( editor );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    const double currentEnergy = editor ? editor->currentPeakEnergy() : 0.0;
    
    auto undo = [this, currentEnergy](){
      m_peakEditWindow = AuxWindow::make<PeakEditWindow>( currentEnergy, m_peakModel, this );
      m_peakEditWindow->editingDone().connect( this, &InterSpec::deletePeakEdit );
      m_peakEditWindow->finished().connect( this, &InterSpec::deletePeakEdit );
      m_peakEditWindow->resizeToFitOnScreen();
    };//auto undo
    
    auto redo = [this](){
      deletePeakEdit();
    };
    
    m_undo->addUndoRedoStep( undo, redo, "Close peak editor." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
  
  if( m_peakEditWindow ) AuxWindow::deleteAuxWindow( m_peakEditWindow.get() );
  assert( !m_peakEditWindow );
}//void deletePeakEdit()


void InterSpec::showFitSkewParamsWindow()
{
  // When the (modal) "Create Detector Response Function" tool is open, it is what opened us, so the
  //  skew is fit across the spectra it is using.
  vector<FitSkewSpectrumInput> drfSpectra;
  if( m_makeDrfTool && m_makeDrfTool->tool() )
    drfSpectra = m_makeDrfTool->tool()->skewFitSpectra();

  if( m_fitSkewParamsWindow )
  {
    FitSkewParamsTool * const tool = m_fitSkewParamsWindow->tool();
    if( tool && (tool->isDrfMode() == !drfSpectra.empty()) )
    {
      m_fitSkewParamsWindow->show();
      return;
    }

    // Opened for the other mode - start over (without an undo step for closing it)
    AuxWindow::deleteAuxWindow( m_fitSkewParamsWindow.get() );
    assert( !m_fitSkewParamsWindow );
  }//if( m_fitSkewParamsWindow )

  m_fitSkewParamsWindow = AuxWindow::make<FitSkewParamsWindow>( this, std::move(drfSpectra) );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ closeFitSkewParamsWindow(); };
    auto redo = [this](){ showFitSkewParamsWindow(); };
    m_undo->addUndoRedoStep( undo, redo, "Open fit skew params tool." );
  }
}//void showFitSkewParamsWindow()


void InterSpec::closeFitSkewParamsWindow()
{
  if( !m_fitSkewParamsWindow )
    return;

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ showFitSkewParamsWindow(); };
    auto redo = [this](){ closeFitSkewParamsWindow(); };
    m_undo->addUndoRedoStep( undo, redo, "Close fit skew params tool." );
  }

  if( m_fitSkewParamsWindow ) AuxWindow::deleteAuxWindow( m_fitSkewParamsWindow.get() );
  assert( !m_fitSkewParamsWindow );
}//void closeFitSkewParamsWindow()


void InterSpec::acceptFitSkewParamsWindow()
{
  if( !m_fitSkewParamsWindow )
    return;

  FitSkewParamsTool *tool = m_fitSkewParamsWindow->tool();
  if( !tool || !tool->canAccept() ) // e.g., an Accept click queued before the fit started
    return;

  // Capture old state for undo
  shared_ptr<SpecMeas> meas = measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const PeakFitDetPrefs> oldPrefs = meas ? meas->peakFitDetPrefs() : nullptr;

  const std::shared_ptr<PeakModel> pm = peakModel();
  const shared_ptr<const deque<PeakModel::PeakShrdPtr>> oldPeaksDeque = pm ? pm->peaks() : nullptr;
  vector<shared_ptr<const PeakDef>> oldPeaks;
  if( oldPeaksDeque )
    oldPeaks.assign( oldPeaksDeque->begin(), oldPeaksDeque->end() );

  // Apply results, suppressing inner undo/redo steps so we can create a single combined step
  {
    UndoRedoManager::BlockUndoRedoInserts block;
    tool->acceptResults();

    // The DRF tool's peaks, refit with the new skew (the DRF tool blocks undo/redo while open)
    if( !tool->drfPeakReplacements().empty() && m_makeDrfTool && m_makeDrfTool->tool() )
      m_makeDrfTool->tool()->replacePeaks( tool->drfPeakReplacements() );
  }

  // Capture new state
  const shared_ptr<const PeakFitDetPrefs> newPrefs = meas ? meas->peakFitDetPrefs() : nullptr;
  vector<shared_ptr<const PeakDef>> newPeaks;
  if( pm )
  {
    const shared_ptr<const deque<PeakModel::PeakShrdPtr>> newPeaksDeque = pm->peaks();
    if( newPeaksDeque )
      newPeaks.assign( newPeaksDeque->begin(), newPeaksDeque->end() );
  }

  // Create combined undo/redo step for both prefs and peak changes
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    weak_ptr<SpecMeas> weakMeas = meas;

    auto doUndoOrRedo = make_shared<function<void(bool)>>(
      [weakMeas, oldPrefs, newPrefs, oldPeaks, newPeaks]( const bool is_undo ){
        shared_ptr<SpecMeas> m = weakMeas.lock();
        if( m )
          m->setPeakFitDetPrefs( is_undo ? oldPrefs : newPrefs );

        InterSpec *viewer = InterSpec::instance();
        if( viewer )
        {
          viewer->peakFitDetPrefsChanged().emit();
          const std::shared_ptr<PeakModel> peakModel = viewer->peakModel();
          if( peakModel )
            peakModel->setPeaks( is_undo ? oldPeaks : newPeaks );
        }
      }
    );

    auto undo = [doUndoOrRedo](){ (*doUndoOrRedo)( true ); };
    auto redo = [doUndoOrRedo](){ (*doUndoOrRedo)( false ); };

    m_undo->addUndoRedoStep( undo, redo, "Accept fit skew params." );
  }

  // Close the window without adding another undo step
  if( m_fitSkewParamsWindow ) AuxWindow::deleteAuxWindow( m_fitSkewParamsWindow.get() );
  assert( !m_fitSkewParamsWindow );
}//void acceptFitSkewParamsWindow()


void InterSpec::setIsotopeSearchEnergy( double energy )
{
  if( !m_nuclideSearch )
    return;
  
  double sigma = -1.0;

  if( m_toolsTabs )
  {
    if( m_currentToolsTab != m_toolsTabs->indexOf(m_nuclideSearchContainer) )
      return;
  }else if( !m_nuclideSearchWindow )
  {
    return;
  }
  
  //check to see if this is within 3.0 sigma of a peak, and if so, set the
  //  energy to the mean of that peak
  PeakModel::PeakShrdPtr peak = m_peakModel->nearestPeak( energy );
  
  if( !!peak )
  {
    const double width = peak->gausPeak() ? peak->fwhm() : 0.5*peak->roiWidth();
    if( (fabs(peak->mean()-energy) < (3.0/2.35482)*width) )
    {
      energy = peak->mean();
      sigma = width;
      
      //For low res spectra make relatively less wide
      const auto spectrum = displayedHistogram(SpecUtils::SpectrumType::Foreground);
      if( m_dataMeasurement && spectrum && !PeakFitUtils::is_likely_high_res(this) )
      {
        sigma *= 0.35;
      }
    }//if( within 3 sigma of peak )
  }//if( !!peak )
  
  m_nuclideSearch->setNextSearchEnergy( energy, sigma );
}//void setIsotopeSearchEnergy( double energy );



void InterSpec::setFeatureMarkerOption( const FeatureMarkerType option, const bool show )
{
  const bool wasShown = m_featureMarkersShown[static_cast<int>(option)];
  
  m_featureMarkersShown[static_cast<int>(option)] = show;
  m_spectrum->setFeatureMarkerOption( option, show );
  
  if( m_undo && m_undo->canAddUndoRedoNow() && (show != wasShown) )
  {
    auto undo = [this,option,show](){
      FeatureMarkerWidget *tool = m_featureMarkersWindow ? m_featureMarkersWindow->tool() : nullptr;
      if( !tool && m_referencePhotopeakLines )
        tool = m_referencePhotopeakLines->featureMarkerTool();
        
      if( tool )
        tool->setFeatureMarkerChecked( option, !show );
      setFeatureMarkerOption( option, !show );
    };
    auto redo = [this,option,show](){
      FeatureMarkerWidget *tool = m_featureMarkersWindow ? m_featureMarkersWindow->tool() : nullptr;
      if( !tool && m_referencePhotopeakLines )
        tool = m_referencePhotopeakLines->featureMarkerTool();
      
      if( tool )
        tool->setFeatureMarkerChecked( option, show );
      setFeatureMarkerOption( option, show );
    };
    
    m_undo->addUndoRedoStep( undo, redo, "Toggle feature marker" );
  }//if( m_undo && (show != wasShown) )
}//setFeatureMarkerOption(...)


bool InterSpec::showingFeatureMarker( const FeatureMarkerType option )
{
  return m_featureMarkersShown[static_cast<int>(option)];
}


void InterSpec::setComptonPeakAngle( const int angle )
{
  const int prev_angle = m_spectrum->comptonPeakAngle();
  m_spectrum->setComptonPeakAngle( angle );
  
  if( m_undo && m_undo->canAddUndoRedoNow() && (prev_angle != angle) )
  {
    auto undo = [this,prev_angle](){
      FeatureMarkerWidget *tool = m_featureMarkersWindow ? m_featureMarkersWindow->tool() : nullptr;
      if( !tool && m_referencePhotopeakLines )
        tool = m_referencePhotopeakLines->featureMarkerTool();
      
      if( tool )
        tool->setDisplayedComptonPeakAngle( prev_angle );
      m_spectrum->setComptonPeakAngle( prev_angle );
    };
    auto redo = [this,angle](){
      FeatureMarkerWidget *tool = m_featureMarkersWindow ? m_featureMarkersWindow->tool() : nullptr;
      if( !tool && m_referencePhotopeakLines )
        tool = m_referencePhotopeakLines->featureMarkerTool();
      
      if( tool )
        tool->setDisplayedComptonPeakAngle( angle );
      m_spectrum->setComptonPeakAngle( angle );
    };
    
    m_undo->addUndoRedoStep( undo, redo, "Change Compton angle" );
  }//if( m_undo && (prev_angle != angle) )
}//void setComptonPeakAngle( const float angle );


void InterSpec::toggleFeatureMarkerWindow()
{
  const bool showing = (m_featureMarkersWindow
                  || (m_referencePhotopeakLines && m_referencePhotopeakLines->featureMarkerTool()));
  
  displayFeatureMarkerWindow( !showing );
}//void toggleFeatureMarkerWindow()


void InterSpec::displayFeatureMarkerWindow( const bool show )
{
  if( m_undo && m_undo->canAddUndoRedoNow() )
    m_undo->addUndoRedoStep( [this,show](){ displayFeatureMarkerWindow(!show); },
                            [this,show](){ displayFeatureMarkerWindow(show); },
                            "Show feature marker window" );
  
  const bool showing = (m_featureMarkersWindow
                  || (m_referencePhotopeakLines && m_referencePhotopeakLines->featureMarkerTool()));
  
  if( showing == show )
  {
    if( m_referencePhotopeakLines && m_referencePhotopeakLines->featureMarkerTool() )
    {
      assert( m_toolsTabs );
      if( m_toolsTabs )
      {
        const int index = m_toolsTabs->indexOf(m_referencePhotopeakLines.get());
        m_toolsTabs->setCurrentIndex( index );
        m_currentToolsTab = index;
      }
      m_referencePhotopeakLines->emphasizeFeatureMarker();
    }//if( reference photopeak tool is showing feature marker options )
    
    return;
  }//if( showing == show )
  
  if( !show )
  {
    if( m_featureMarkersWindow )
    {
      AuxWindow::deleteAuxWindow( m_featureMarkersWindow.get() );
      assert( !m_featureMarkersWindow );
    }else
    {
      assert( m_referencePhotopeakLines && m_referencePhotopeakLines->featureMarkerTool() );
      m_referencePhotopeakLines->removeFeatureMarkerTool();
    }
    
    for( FeatureMarkerType i = FeatureMarkerType(0);
         i < FeatureMarkerType::NumFeatureMarkers;
         i = FeatureMarkerType(static_cast<int>(i)+1) )
    {
      if( m_featureMarkersShown[static_cast<int>(i)] )
        m_spectrum->setFeatureMarkerOption( i, false );
    }
    
    m_featureMarkerMenuItem->setMenuText( WString::tr("app-mi-view-feature-markers") );
    
    return;
  }//if( !show )
  
  
  m_featureMarkerMenuItem->setMenuText( WString::tr("app-mi-view-hide-feature-markers") );
  
  // Initing the feature marker tool can add some undo/redo steps, by calling into
  //  `InterSpec::setComptonPeakAngle(...)` or `InterSpec::displayFeatureMarkerWindow(bool)`
  //  - lets block these calls.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;
  
  FeatureMarkerWidget *widget = nullptr;
  if( toolTabsVisible() && m_referencePhotopeakLines )
  {
    widget = m_referencePhotopeakLines->showFeatureMarkerTool();
    assert( m_toolsTabs );
    if( m_toolsTabs )
      m_toolsTabs->setCurrentIndex( m_toolsTabs->indexOf(m_referencePhotopeakLines.get()) );
    m_referencePhotopeakLines->emphasizeFeatureMarker();
  }else
  {
    m_featureMarkersWindow = AuxWindow::make<FeatureMarkerWindow>( this );
    m_featureMarkersWindow->finished().connect( this, [this](){ displayFeatureMarkerWindow( false ); } );
    
    widget = m_featureMarkersWindow->tool();
  }//if( toolTabsVisible() && m_referencePhotopeakLines ) / else
  
  // Restore the widget state to previous opened state.
  for( FeatureMarkerType i = FeatureMarkerType(0);
      i < FeatureMarkerType::NumFeatureMarkers;
      i = FeatureMarkerType(static_cast<int>(i)+1) )
  {
    const bool show = m_featureMarkersShown[static_cast<int>(i)];
    m_spectrum->setFeatureMarkerOption( i, show );
    widget->setFeatureMarkerChecked( i, show );
  }//for( set FeatureMarkers to the last state of the window )
}//void displayFeatureMarkerWindow()



Wt::Signal<SpecUtils::SpectrumType,std::shared_ptr<SpecMeas>, std::set<int>, vector<string> > &
                                      InterSpec::displayedSpectrumChanged()
{
  return m_displayedSpectrumChangedSignal;
}


Wt::Signal<SpecUtils::SpectrumType,double> &InterSpec::spectrumScaleFactorChanged()
{
  return m_spectrumScaleFactorChanged;
}

Wt::Signal<SpecUtils::SpectrumType> &InterSpec::hintPeaksSet()
{
  return m_hintPeaksSet;
}

Wt::Signal<std::shared_ptr<const ExternalRidResults>> &InterSpec::externalRidResultsRecieved()
{
  return m_externalRidResultsRecieved;
}

WModelIndex InterSpec::addPeak( PeakDef peak,
                                const bool associateShowingNuclideXrayRctn,
                               const SpecUtils::SpectrumType spec_type,
                               const std::string &ref_line_name )
{
  if( (fabs(peak.mean()) < 0.1) && (fabs(peak.amplitude()) < 0.1) )
    return WModelIndex();
  
  shared_ptr<SpecMeas> meas = measurment(spec_type);
  if( !meas )
    return WModelIndex();
  const set<int> &sample_nums = displayedSamples(spec_type);
  shared_ptr<deque<shared_ptr<const PeakDef>>> peaks = meas->peaks(sample_nums);
  assert( peaks );
  if( !peaks && (spec_type != SpecUtils::SpectrumType::Foreground) )
    return WModelIndex();

  // The PeakModel takes care of if this spectrum is also displayed as another type, and of redrawing the peaks
  const auto add_non_foreground_peak = [this, &peaks, spec_type]( const PeakDef &p ){
    const auto new_peak = make_shared<const PeakDef>( p );
    deque<shared_ptr<const PeakDef>> new_peaks = *peaks;
    const auto insert_pos = lower_bound( begin(new_peaks), end(new_peaks), new_peak, &PeakDef::lessThanByMeanShrdPtr );
    new_peaks.insert( insert_pos, new_peak );
    m_peakModel->setPeaks( new_peaks, spec_type );
  };//add_non_foreground_peak lambda

  if( !associateShowingNuclideXrayRctn || (!m_referencePhotopeakLines && ref_line_name.empty()) || peak.hasSourceGammaAssigned() )
  {
    if( spec_type == SpecUtils::SpectrumType::Foreground )
      return m_peakModel->addNewPeak( peak );

    add_non_foreground_peak( peak );
    return WModelIndex();
  }
    
  const bool showingEscape = showingFeatureMarker(FeatureMarkerType::EscapePeakMarker);
  auto spectrum = displayedHistogram(spec_type);

  const bool wasDefaultColor = peak.lineColor().isDefault();
  

  auto assign_from_ref_lines = [&]( const vector<ReferenceLineInfo> &ref_lines, const bool is_dynamic_line ){
    if( ref_lines.empty() )
      return;

    const string source_name = ref_lines.front().m_input.m_input_txt;
    
    const bool useColor = ((!is_dynamic_line) && m_colorPeaksBasedOnReferenceLines);
    
    unique_ptr<pair<shared_ptr<const PeakDef>,string>> addswap
       = PeakSearchGuiUtils::assign_nuc_from_ref_lines( peak, peaks, spectrum, ref_lines, useColor, showingEscape );

    if( spec_type == SpecUtils::SpectrumType::Foreground )
    {
      WModelIndex prevpeakind = addswap ? m_peakModel->indexOfPeak( addswap->first ) : WModelIndex();
      if( prevpeakind.isValid() )
      {
        prevpeakind = m_peakModel->index(prevpeakind.row(), PeakModel::kIsotope);
        m_peakModel->setData( prevpeakind, WString(addswap->second) );
      }
    }else
    {
      if( addswap && addswap->first )
      {
        shared_ptr<PeakDef> new_peak = make_shared<PeakDef>( *addswap->first );
        PeakModel::SetGammaSource status = PeakModel::setNuclideXrayReaction( *new_peak, addswap->second, 4.0 );
        if( status != PeakModel::SetGammaSource::FailedSourceChange )
        {
          // Replace the previous peak with the new peak
          auto pos = std::find(begin(*peaks), end(*peaks), addswap->first);
          if( pos != end(*peaks) )
            *pos = new_peak;
        }
      }//if( addswap && addswap->first )
    }//if( spec_type == SpecUtils::SpectrumType::Foreground ) / else
    
    if( wasDefaultColor && peak.hasSourceGammaAssigned() && m_referencePhotopeakLines )
    {
      Wt::WColor color;
      
      // Check in with ReferencePhotopeakLines widget (it will check for other peaks with this source)
      if( color.isDefault() )
        color = m_referencePhotopeakLines->suggestColorForSource( source_name );
      
      // Check the color theme
      if( color.isDefault() && m_colorTheme )
      {
        const auto pos = m_colorTheme->referenceLineColorForSources.find(source_name);
        if( pos != end(m_colorTheme->referenceLineColorForSources) )
          color = pos->second;
      }//if( color.isDefault() )
      
      // Finally, generate a new color
      if( color.isDefault() )
      {
        color = m_referencePhotopeakLines->nextGenericSourceColor();
        m_referencePhotopeakLines->updateColorCacheForSource( source_name, color );
      }//if( color.isDefault() )
      
      if( !color.isDefault() )
        peak.setLineColor( color );
    }//if( we should assign a color )
  };//assign_from_ref_lines lambda


  if( !ref_line_name.empty() )
  {
    // First, get just the parent name of the ref lines (for now we will assume ref_line_name could be of
    //  the form "Th232;S.E. of 2614.5 keV".
    string parent = ref_line_name;
    const size_t pos = parent.find(';');
    if( pos != string::npos )
      parent = parent.substr(0,pos);
    SpecUtils::trim(parent);
    
    bool is_dynamic_line = false;
    vector<ReferenceLineInfo> matching_ref_lines;
  
    // First try to get this reference line from the ReferenceLines
    if( m_referencePhotopeakLines )
    {
      const ReferenceLineInfo &current_ref_lines = m_referencePhotopeakLines->currentlyShowingNuclide();
      if( current_ref_lines.m_validity == ReferenceLineInfo::InputValidity::Valid )
      {
        if( SpecUtils::iequals_ascii( parent, current_ref_lines.m_input.m_input_txt ) )
          matching_ref_lines.push_back( current_ref_lines );
      }

      const vector<ReferenceLineInfo> &persisted = m_referencePhotopeakLines->persistedNuclides();
      for( size_t i = 0; matching_ref_lines.empty() && (i < persisted.size()); ++i )
      {
        if( persisted[i].m_validity == ReferenceLineInfo::InputValidity::Valid )
        {
          if( SpecUtils::iequals_ascii( parent, persisted[i].m_input.m_input_txt ) )
            matching_ref_lines.push_back( persisted[i] );
        }
      }//
    }//if( m_referencePhotopeakLines )
    
    if( matching_ref_lines.empty() && m_refLineDynamic && m_refLineDynamic->current_lines() )
    {
      const shared_ptr<vector<pair<double,ReferenceLineInfo>>> dynamic_ref_lines = m_refLineDynamic->current_lines();
      for( size_t i = 0; matching_ref_lines.empty() && (i < dynamic_ref_lines->size()); ++i )
      {
        const ReferenceLineInfo &info = (*dynamic_ref_lines)[i].second;
        
        if( SpecUtils::iequals_ascii( parent, info.m_input.m_input_txt ) )
        {
          is_dynamic_line = true;
          matching_ref_lines.push_back( info );
        }
      }//for( loop over dynamic_ref_lines )
    }//if( ref_lines.empty() && m_refLineDynamic )
    
    assign_from_ref_lines( matching_ref_lines, is_dynamic_line );
  }//if( !ref_line_name.empty() )
  
  if( spec_type == SpecUtils::SpectrumType::Foreground )
  {
    if( !peak.hasSourceGammaAssigned() )
    {
      PeakSearchGuiUtils::assign_nuclide_from_reference_lines( peak, m_peakModel,
                                                               spectrum, m_referencePhotopeakLines.get(),
                                                              m_colorPeaksBasedOnReferenceLines, showingEscape );
    }//if( !peak.hasSourceGammaAssigned() )
  
    WModelIndex newpeakindex = m_peakModel->addNewPeak( peak );
  
    PeakModel::PeakShrdPtr newpeak = m_peakModel->peak(newpeakindex);
    try_update_hint_peak( newpeak, m_dataMeasurement, m_displayedSamples );

    return newpeakindex;
  }else
  {
    vector<ReferenceLineInfo> all_ref_lines;
  
    if( m_referencePhotopeakLines )
    {
      const ReferenceLineInfo &current_ref_lines = m_referencePhotopeakLines->currentlyShowingNuclide();
      if( current_ref_lines.m_validity == ReferenceLineInfo::InputValidity::Valid )
        all_ref_lines.push_back( current_ref_lines );      
      for( const ReferenceLineInfo &info : m_referencePhotopeakLines->persistedNuclides() )
        all_ref_lines.push_back( info );
    }//if( m_referencePhotopeakLines )

    assign_from_ref_lines( all_ref_lines, false );

    add_non_foreground_peak( peak );
    return WModelIndex();
  }

  return WModelIndex();
}//WModelIndex addPeak( PeakDef peak )


void InterSpec::setPeaks( const SpecUtils::SpectrumType spectrum, std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks )
{
  if( !peaks )
    throw runtime_error( "InterSpec::setPeaks: peaks deque may not be null" );
  
  std::shared_ptr<SpecMeas> meas = measurment( spectrum );
  if( !meas )
    throw runtime_error( "InterSpec::setPeaks: spectrum type requested not loaded" );
  
  shared_ptr<const SpecUtils::Measurement> histogram = displayedHistogram( spectrum );
  if( !histogram )
    throw runtime_error( "InterSpec::setPeaks: spectrum type requested not displayed" );
  
  const set<int> &sample_nums = displayedSamples( spectrum );
  
  const std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> current_peaks = meas->peaks(sample_nums);

  if( current_peaks.get() == peaks.get() )
    throw runtime_error( "InterSpec::setPeaks: peaks deque can not be same as current" );

  // Snapshot the current peaks: `current_peaks` is the SpecMeas's own deque, which
  //  PeakModel::setPeaks clears and refills in place, so holding it would leave undo nothing to go
  //  back to.  (The PeakDefs themselves are const, so sharing them is fine.)
  const auto orig_peaks = make_shared<const deque<shared_ptr<const PeakDef>>>(
                            current_peaks ? *current_peaks : deque<shared_ptr<const PeakDef>>{} );

  auto set_peaks = [spectrum]( const std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> &new_peaks ){
    InterSpec *viewer = InterSpec::instance();
    if( !viewer || !viewer->m_peakModel )
      return;
    UndoRedoManager::BlockUndoRedoInserts undo_blocker;
    viewer->m_peakModel->setPeaks( (new_peaks ? *new_peaks : deque<std::shared_ptr<const PeakDef>>{}), spectrum );
  };

  {
    UndoRedoManager::BlockUndoRedoInserts undo_blocker;
    m_peakModel->setPeaks( *peaks, spectrum );
  }

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [set_peaks,orig_peaks](){ set_peaks(orig_peaks); };
    auto redo = [set_peaks,peaks](){ set_peaks(peaks); };
    m_undo->addUndoRedoStep( undo, redo, "Set peaks." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void setPeaks( const SpecUtils::SpectrumType spectrum, std::shared_ptr<std::deque<std::shared_ptr<const PeakDef>>> peaks );



#if( USE_DB_TO_STORE_SPECTRA )
std::vector<std::shared_ptr<SpecMeas>> InterSpec::saveStateToDb( Wt::Dbo::ptr<UserState> entry,
                                   const std::vector<std::shared_ptr<SpectraFileHeader>> &otherFileHeaders,
                                   const bool skipUnstorableOtherFiles )
{
  if( !entry || (entry->user != m_user) || !m_user.session() )
    throw runtime_error( "Invalid input to saveStateToDb()" );

  // Only an explicitly stored, top-level, state has its spectrum files updated in place; tags,
  //  auto-saved work, and end-of-session states always get their own new copies of the files.
  //  A state never writes to a file row that belongs to another state.
  const bool isHead = ((entry->stateType == UserState::kUserSaved) && !entry->snapshotTagParent);

  // A spectrum file to write to the database for this state, along with its serialization.
  struct FileToWrite
  {
    std::shared_ptr<const SpecMeas> meas;
    std::unique_ptr<UserFileInDbData> data;
    long long int rolePrevId = -1;  //This states previous row for the same role (fg/bg/sec), if any
    bool isOther = false;           //An other (not displayed) file of the state
    Dbo::ptr<UserFileInDb> row;     //The row written to
  };//struct FileToWrite

  // Serialize the spectra before changing anything in the database, as this is what is most likely
  //  to fail (e.g., a file too large to store); `Wt::Dbo` doesnt cleanly undo changes to already
  //  persisted objects when a transaction is rolled back.
  const auto serialize = []( const std::shared_ptr<const SpecMeas> &meas ) -> std::unique_ptr<UserFileInDbData> {
    std::unique_ptr<UserFileInDbData> data = std::make_unique<UserFileInDbData>();
    data->setFileData( meas, UserFileInDbData::sm_defaultSerializationFormat ); //throws if file too large
    return data;
  };//serialize lambda

  // The other files are prepared first (and so before any database changes), so the errors about them
  //  reach the user as-is.  Files not in memory are read back in from their temporary files.
  vector<std::shared_ptr<SpecMeas>> otherFiles;
  vector<std::unique_ptr<UserFileInDbData>> otherData;
  const size_t numDisplayed = set<std::shared_ptr<SpecMeas>>{ m_dataMeasurement, m_backgroundMeasurement,
                                                            m_secondDataMeasurement, nullptr }.size() - 1;
  for( const std::shared_ptr<SpectraFileHeader> &header : otherFileHeaders )
  {
    if( !header )
      continue;

    std::shared_ptr<SpecMeas> meas;
    try
    {
      meas = header->parseFile();
    }catch( std::exception &e )
    {
      Wt::log("error") << "saveStateToDb(): failed to read in '" << header->displayName().toUTF8() << "': " << e.what();
      if( !skipUnstorableOtherFiles )
        throw runtime_error( WString::tr("db-err-other-file-unreadable")
                              .arg( Wt::Utils::htmlEncode( header->displayName().toUTF8() ) ).toUTF8() );
      continue;
    }//try / catch

    if( !meas || (meas == m_dataMeasurement) || (meas == m_secondDataMeasurement)
       || (meas == m_backgroundMeasurement)
       || (std::find( begin(otherFiles), end(otherFiles), meas ) != end(otherFiles)) )
      continue;

    // The cap is on the total number of files of the state (so a displayed file becoming an other file, e.g.,
    //  by no longer showing a background, doesnt push an existing state over it).
    if( (otherFiles.size() + numDisplayed) >= (3 + UserState::sm_maxOtherFiles) )
    {
      if( !skipUnstorableOtherFiles )
        throw runtime_error( WString::tr("db-err-too-many-other-files")
                              .arg( static_cast<int>(3 + UserState::sm_maxOtherFiles) ).toUTF8() );
      Wt::log("info") << "saveStateToDb(): only saving the first " << UserState::sm_maxOtherFiles
                      << " other files with the state.";
      break;
    }//if( too many other files )

    try
    {
      otherData.push_back( serialize( meas ) );
      otherFiles.push_back( meas );
    }catch( FileToLargeForDbException &e )
    {
      if( !skipUnstorableOtherFiles )
        throw;
      Wt::log("info") << "saveStateToDb(): not saving '" << meas->filename() << "' with the state: " << e.what();
    }//try / catch
  }//for( loop over other files )

  // The file rows written to; if saving fails, we will discard our changes to these (and `entry`)
  vector<Dbo::ptr<UserFileInDb>> touchedRows;
  vector<Dbo::ptr<UserFileInDbData>> touchedData;

  // The file rows this state used before, but no longer does; removed after the state is committed.
  vector<long long int> unusedRowIds;

  const auto discardChanges = [&](){
    DataBaseUtils::forgetChanges( entry );
    for( const Dbo::ptr<UserFileInDb> &row : touchedRows )
      DataBaseUtils::forgetChanges( row );
    for( const Dbo::ptr<UserFileInDbData> &data : touchedData )
      DataBaseUtils::forgetChanges( data );
  };//discardChanges

  try
  {
    syncAllToolStateToForegroundSpecMeas();

    const std::shared_ptr<const SpecMeas> foreground = measurment( SpecUtils::SpectrumType::Foreground );
    const std::shared_ptr<const SpecMeas> second = measurment( SpecUtils::SpectrumType::SecondForeground );
    const std::shared_ptr<const SpecMeas> background = measurment( SpecUtils::SpectrumType::Background );

    // The files to write: each distinct displayed file once (the same file may fill more than one
    //  role), then the other files.
    vector<FileToWrite> toWrite;
    const auto addDisplayed = [&]( const std::shared_ptr<const SpecMeas> &meas, const int rolePrevId ){
      for( const FileToWrite &f : toWrite )
      {
        if( f.meas == meas )
          return;
      }
      FileToWrite f;
      f.meas = meas;
      f.data = serialize( meas );
      f.rolePrevId = rolePrevId;
      toWrite.push_back( std::move(f) );
    };//addDisplayed lambda

    if( foreground )
      addDisplayed( foreground, entry->foregroundId );
    if( second )
      addDisplayed( second, entry->secondForegroundId );
    if( background )
      addDisplayed( background, entry->backgroundId );

    for( size_t i = 0; i < otherFiles.size(); ++i )
    {
      FileToWrite f;
      f.meas = otherFiles[i];
      f.data = std::move( otherData[i] );
      f.isOther = true;
      toWrite.push_back( std::move(f) );
    }//for( size_t i = 0; i < otherFiles.size(); ++i )

    DataBaseUtils::DbTransaction transaction( *m_sql );
    Wt::Dbo::Session &session = *m_sql->session();

    // A new state (i.e., from "Store As...", "Tag...", or auto-saving) is only added to the database
    //  now, after the spectra were successfully serialized.
    if( !entry.session() )
      entry = session.add( entry );

    entry.modify()->serializeTime = WDateTime::currentDateTime();

    if( !entry->creationTime.isValid() )
      entry.modify()->creationTime = entry->serializeTime;

    session.flush(); //Make sure `entry` has been assigned an id

    const string sessionId = wApp ? wApp->sessionId() : string();

    // The rows this state used before: its displayed files, and its other files.
    set<long long int> prevFileIds;
    for( const int id : { entry->foregroundId, entry->backgroundId, entry->secondForegroundId } )
    {
      if( id >= 0 )
        prevFileIds.insert( id );
    }

    {//begin get previous other files
      // (Copied out, before any other queries are made, which could reset the collections statement.)
      const vector<Dbo::ptr<UserFileInDb>> prevOther( entry->otherFiles.begin(), entry->otherFiles.end() );
      for( const Dbo::ptr<UserFileInDb> &row : prevOther )
        prevFileIds.insert( row.id() );
    }//end get previous other files

    // When explicitly storing a state, its previous rows (that only it uses) are rewritten in place: matched
    //  to the files by UUID (as files may change roles; e.g., an other file is now the foreground), and
    //  otherwise by role (e.g., a different file is now the background).  Everything else gets new rows.
    set<long long int> keptIds; //Previous rows, of files that arent open, kept as they are
    if( isHead )
    {
      vector<Dbo::ptr<UserFileInDb>> pool;
      for( const long long int id : prevFileIds )
      {
        const Dbo::ptr<UserFileInDb> row = session.find<UserFileInDb>().where( "id = ?" ).bind( id ).resultValue();

        // Due to historical bugs, a row may be shared with another state; if so, we'll make a new row
        if( row && (row->user == m_user) && (UserFileInDb::numStatesUsingFile( session, id, entry.id() ) == 0) )
          pool.push_back( row );
      }//for( const long long int id : prevFileIds )

      for( FileToWrite &f : toWrite )
      {
        const string uuid = f.meas->uuid().substr( 0, UserFileInDb::sm_maxUuidLength );
        for( auto iter = begin(pool); !uuid.empty() && (iter != end(pool)); ++iter )
        {
          if( (*iter)->uuid == uuid )
          {
            f.row = *iter;
            pool.erase( iter );
            break;
          }
        }//for( loop over previous rows )
      }//for( FileToWrite &f : toWrite )

      for( FileToWrite &f : toWrite )
      {
        for( auto iter = begin(pool); !f.row && (f.rolePrevId >= 0) && (iter != end(pool)); ++iter )
        {
          if( iter->id() == f.rolePrevId )
          {
            f.row = *iter;
            pool.erase( iter );
            break;
          }
        }//for( loop over previous rows )
      }//for( FileToWrite &f : toWrite )

      // The rows left are of this states files that are not open now.  Only those the user removed from the
      //  file manager are dropped from the state; any others (e.g., a file that failed to load, or was left
      //  out of the auto-saved work or end-of-session state it was resumed from) are kept as they were last
      //  stored, as other files of the state.
      const map<long long int,set<string>>::const_iterator removed_pos = m_removedStateFileUuids.find( entry.id() );
      for( Dbo::ptr<UserFileInDb> &row : pool )
      {
        if( (removed_pos != end(m_removedStateFileUuids)) && removed_pos->second.count( row->uuid ) )
          continue;

        if( row->otherFileOfState != entry )
        {
          touchedRows.push_back( row );
          row.modify()->otherFileOfState = entry;
        }
        keptIds.insert( row.id() );
      }//for( Dbo::ptr<UserFileInDb> &row : pool )
    }//if( isHead )

    // Writes a file (already serialized) to the row picked for it, or a new row
    const auto writeSpectrum = [&]( FileToWrite &f ){
      assert( f.meas && f.data );
      Dbo::ptr<UserFileInDb> row = f.row;
      Dbo::ptr<UserFileInDbData> data;
      if( row )
      {
        // There should be exactly one `UserFileInDbData` per `UserFileInDb` (its id is the file row)
        if( !row->filedata.empty() )
          data = row->filedata.front();
      }else
      {
        row = session.add( std::make_unique<UserFileInDb>() );
      }
      touchedRows.push_back( row );

      UserFileInDb * const rowobj = row.modify();
      rowobj->setInfoForSaveState( *f.meas, m_user, sessionId );
      if( f.isOther )
        rowobj->otherFileOfState = entry;
      else
        rowobj->otherFileOfState.reset();

      if( data )
      {
        UserFileInDbData *dataobj = data.modify();
        dataobj->gzipCompressed = f.data->gzipCompressed;
        dataobj->fileFormat = f.data->fileFormat;
        dataobj->fileData = std::move( f.data->fileData );
      }else
      {
        f.data->fileInfo = row;
        data = session.add( std::move(f.data) );
      }
      touchedData.push_back( data );

      session.flush(); //So `row.id()` is valid
      f.row = row;
    };//writeSpectrum lambda

    set<long long int> claimedIds; //The file rows written for this state
    for( FileToWrite &f : toWrite )
    {
      writeSpectrum( f );
      claimedIds.insert( f.row.id() );
    }

    const auto rowIdOf = [&toWrite]( const std::shared_ptr<const SpecMeas> &meas ) -> int {
      for( const FileToWrite &f : toWrite )
      {
        if( meas && (f.meas == meas) )
          return static_cast<int>( f.row.id() );
      }
      return -1;
    };//rowIdOf lambda

    entry.modify()->foregroundId = rowIdOf( foreground );
    entry.modify()->backgroundId = rowIdOf( background );
    entry.modify()->secondForegroundId = rowIdOf( second );

    // File rows this state used to own, but no longer uses, will be removed once this state is committed;
    //  a no-longer-used other file is unlinked from the state now, so the state wont keep it if that fails.
    for( const long long int oldId : prevFileIds )
    {
      if( claimedIds.count(oldId) || keptIds.count(oldId) )
        continue;

      unusedRowIds.push_back( oldId );

      Dbo::ptr<UserFileInDb> old = session.find<UserFileInDb>().where( "id = ?" ).bind( oldId ).resultValue();
      if( old && (old->otherFileOfState == entry) )
      {
        touchedRows.push_back( old );
        old.modify()->otherFileOfState.reset();
      }
    }//for( const long long int oldId : prevFileIds )
    
    
    {
      string &str = (entry.modify()->foregroundSampleNumsCsvIds);
      str.clear();
      for( const int i : m_displayedSamples )
        str += (str.empty() ? "" : ",") + std::to_string( i );
    }
    
    {
      string &str = (entry.modify()->backgroundSampleNumsCsvIds);
      str.clear();
      for( const int i : m_backgroundSampleNumbers )
        str += (str.empty() ? "" : ",") + std::to_string( i );
    }
    
    {
      string &str = (entry.modify()->secondForegroundSampleNumsCsvIds);
      str.clear();
      for( const int i : m_sectondForgroundSampleNumbers )
        str += (str.empty() ? "" : ",") + std::to_string( i );
    }
    
    {
      const vector<string> dispDet = detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
      const vector<string> det_names = foreground ? foreground->detector_names() : vector<string>();
      const vector<int>  detNums = foreground ? foreground->detector_numbers() : vector<int>();
      
      string &str = (entry.modify()->showingDetectorNumbersCsv);
      str.clear();
      for( const auto &det : dispDet )
      {
        auto pos = std::find( begin(det_names), end(det_names), det );
        const auto index = pos - begin(det_names);
        if( index < static_cast<int>(detNums.size()) )
          str += (str.empty() ? "" : ",") + to_string(detNums[index]);
      }
    }
    
    entry.modify()->energyAxisMinimum = m_spectrum->xAxisMinimum();
    entry.modify()->energyAxisMaximum = m_spectrum->xAxisMaximum();
    entry.modify()->countsAxisMinimum = m_spectrum->yAxisMinimum();
    entry.modify()->countsAxisMaximum = m_spectrum->yAxisMaximum();
    entry.modify()->displayBinFactor = 0;
    
    // TODO: should add time chart limits here - if showing
    
    entry.modify()->shownDisplayFeatures = 0x0;
    if( toolTabsVisible() )
      entry.modify()->shownDisplayFeatures |= UserState::kDockedWindows;
    if( m_spectrum->yAxisIsLog() )
      entry.modify()->shownDisplayFeatures |= UserState::kLogSpectrumCounts;
    
    try
    {
      if( UserPreferences::preferenceValue<bool>( "ShowVerticalGridlines", this ) )
        entry.modify()->shownDisplayFeatures |= UserState::kVerticalGridLines;
      
      if( UserPreferences::preferenceValue<bool>( "ShowHorizontalGridlines", this ) )
        entry.modify()->shownDisplayFeatures |= UserState::kHorizontalGridLines;
    }catch(...)
    {
      // We shouldnt get here
      assert( 0 );
    }
    
    if( m_spectrum->legendIsEnabled() )
      entry.modify()->shownDisplayFeatures |= UserState::kSpectrumLegend;
    
    if( m_shieldingSourceFit )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingShieldSourceFit;
    
#if( USE_TERMINAL_WIDGET )
    if( m_terminal )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingTerminalWidget;
#endif
    
#if( USE_REL_ACT_TOOL )
    if( m_relActManualGui )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingRelActManual;
    
    if( m_relActAutoGui )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingRelActAuto;
#endif
    
    if( m_multimedia )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingMultimedia;
    
    if( m_gammaXsToolWindow && m_gammaXsToolWindow->xstool() )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingGammaXsTool;
      entry.modify()->gammaXsToolUri = m_gammaXsToolWindow->xstool()->encodeStateToUrl();
    }
    
    if( m_doseCalcWindow && m_doseCalcWindow->tool() )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingDoseCalcTool;
      entry.modify()->doseCalcToolUri = m_doseCalcWindow->tool()->encodeStateToUrl();
    }
    
    if( m_1overR2Calc )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowing1OverR2Tool;
      entry.modify()->oneOverR2ToolUri = m_1overR2Calc->encodeStateToUrl();
    }
    
    if( m_fluxTool )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingFluxTool;
      entry.modify()->fluxToolUri = m_fluxTool->encodeStateToUrl();
    }//if( m_fluxTool )
    
    if( m_unitsConverter )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingUnitConvertTool;
      entry.modify()->unitsConverterToolUri = m_unitsConverter->encodeStateToUrl();
    }
    
    if( m_decayInfoWindow )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingNucDecayInfo;
      entry.modify()->nucDecayInfoUri = m_decayInfoWindow->encodeStateToUrl();
    }

    if( m_decayBatchCalc )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingDecayBatch;
      entry.modify()->decayBatchUri = m_decayBatchCalc->encodeStateToUrl();
    }
    
    if( m_gammaCountDialog )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingEnergyRangeSum;
      entry.modify()->energyRangeSumUri = m_gammaCountDialog->encodeStateToUrl();
    }
    
#if( USE_DETECTION_LIMIT_TOOL )
    if( m_detectionLimitWindow )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingDetectionSens;
      entry.modify()->detectionSensitivityToolUri = m_detectionLimitWindow->tool()->encodeStateToUrl();
    }//if( m_detectionLimitWindow )
    
    if( m_simpleMdaWindow )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingSimpleMda;
      entry.modify()->simpleMdaUri = m_simpleMdaWindow->tool()->encodeStateToUrl();
    }//if( m_simpleMdaWindow )
#endif
    
#if( USE_LLM_INTERFACE )
    if( m_llmTool )
      entry.modify()->shownDisplayFeatures |= UserState::kShowingLlmAssistant;
#endif
    
    entry.modify()->backgroundSubMode = UserState::kNoSpectrumSubtract;
    if( m_spectrum->backgroundSubtract() )
      entry.modify()->backgroundSubMode = UserState::kBackgorundSubtract;
    
    entry.modify()->currentTab = UserState::kNoTabs;
    if( m_toolsTabs )
    {
      const WString &txtKey = m_toolsTabs->tabText( m_toolsTabs->currentIndex() ).key();
      if( txtKey == PeakInfoTabTitleKey )
        entry.modify()->currentTab = UserState::kPeakInfo;
      else if( txtKey == GammaLinesTabTitleKey )
        entry.modify()->currentTab = UserState::kGammaLines;
      else if( txtKey == CalibrationTabTitleKey )
        entry.modify()->currentTab = UserState::kCalibration;
      else if( txtKey == NuclideSearchTabTitleKey )
        entry.modify()->currentTab = UserState::kIsotopeSearch;
      else if( txtKey == FileTabTitleKey )
        entry.modify()->currentTab = UserState::kFileTab;
#if( USE_TERMINAL_WIDGET )
      else if( txtKey == TerminalTabTitleKey )
        entry.modify()->currentTab = UserState::kTerminalTab;
#endif
#if( USE_REL_ACT_TOOL )
      else if( txtKey == RelActManualTitleKey )
        entry.modify()->currentTab = UserState::kRelActManualTab;
#endif
#if( USE_LLM_INTERFACE )
      else if( txtKey == LlmAssistantTabTitleKey )
        entry.modify()->currentTab = UserState::kLlmAssistantTab;
#endif
    }//if( m_toolsTabs )
    
    entry.modify()->showingMarkers = 0x0;
    
    entry.modify()->disabledNotifications = 0x0;

    for( WarningWidget::WarningMsgLevel level = WarningWidget::WarningMsgLevel(0);
        level <= WarningWidget::WarningMsgHigh;
        level = WarningWidget::WarningMsgLevel(level+1) )
    {
      if( !m_warnings->active( level ) )
        entry.modify()->disabledNotifications |= (0x1<<level);
    }
    
    // A bit for each label showing, at the `PeakLabelType` value
    entry.modify()->showingPeakLabels = 0x0;
    for( int label = 0; label < static_cast<int>(PeakLabelType::NumPeakLabels); ++label )
    {
      if( m_spectrum->showingPeakLabel( PeakLabelType(label) ) )
        entry.modify()->showingPeakLabels |= (0x1<<label);
    }

    entry.modify()->showingWindows = 0x0;
    //m_warningsWindow
    //m_peakInfoWindow
    //m_energyCalWindow
    //m_shieldingSourceFitWindow
    //m_referencePhotopeakLinesWindow
//    m_nuclideSearchWindow
//    enum ShowingWindows
//    {
//      kEnergyCalibration = 0x1, DrfSelectSelect = 0x2 //etc..
//    };
  
    entry.modify()->isotopeSearchEnergiesXml.clear();
    if( m_nuclideSearch )
      m_nuclideSearch->serialize( entry.modify()->isotopeSearchEnergiesXml );
    
    if( !toolTabsVisible() && m_nuclideSearchWindow )
    {
      entry.modify()->shownDisplayFeatures |= UserState::kShowingEnergySearch;
      entry.modify()->currentTab = UserState::kIsotopeSearch;
    }
  
   
    entry.modify()->gammaLinesXml.clear();
    if( m_referencePhotopeakLines )
      m_referencePhotopeakLines->serialize( entry.modify()->gammaLinesXml );
    
  /*
   enum FeatureMarkers
   {
   kEscapePeaks = 0x1, kCompPeak = 0x2, kComptonEdge = 0x4, kSumPeak = 0x8
   };
   */

    Json::Array userOptions;
    const Wt::Dbo::collection< Wt::Dbo::ptr<UserOption> > &prefs
                                                     = m_user->m_dbPreferences;
    
    vector< Dbo::ptr<UserOption> > options;
    std::copy( prefs.begin(), prefs.end(), std::back_inserter(options) );
    
    for( vector< Dbo::ptr<UserOption> >::const_iterator iter = options.begin();
        iter != options.end(); ++iter )
    {
      Dbo::ptr<UserOption> option = *iter;
      Json::Value val( Json::Type::Object );
      Json::Object &obj = val;
      obj["type"]  = int(option->m_type);
      obj["name"]  = WString(option->m_name);
      
      switch( option->m_type )
      {
        case UserOption::String:
          obj["value"] = WString( option->m_value );
        break;
        
        case UserOption::Decimal:
          obj["value"] = std::stod( option->m_value );
          
        break;
        
        case UserOption::Integer:
          obj["value"] = std::stoi( option->m_value );
        break;
        
        case UserOption::Boolean:
          obj["value"] = (option->m_value== "true" || option->m_value=="1");
        break;
      }//switch( m_type )
      
      userOptions.push_back( val );
    }//for( loop over DB entries )
  
    entry.modify()->userOptionsJson = Json::serialize( userOptions, 0 );
    
    //The color theme, if anything other than default is being used.
    //  (I guess we could serialize the default, but whateer for now)
    try
    {
      Wt::Dbo::ptr<ColorThemeInfo> theme;
      const int colorThemIndex = UserPreferences::preferenceValue<int>("ColorThemeIndex", this);
      if( colorThemIndex > 0 )
        theme = m_user->m_colorThemes.find().where( "id = ?" ).bind( colorThemIndex ).resultValue();
      if( theme )
        entry.modify()->colorThemeJson = theme->json_data;

#if( USE_USER_LIBRARY )
      // A theme from a file is in use instead.
      const shared_ptr<ColorTheme> file_theme
            = ColorThemeWindow::themeFromFile( UserPreferences::preferenceValue<string>( "ColorThemeFile", this ) );
      if( file_theme )
        entry.modify()->colorThemeJson = ColorTheme::toJson( *file_theme );
#endif
    }catch(...)
    {
      //Probably shouldnt ever happen
      cerr << "saveStateToDb(): Caught exception retrieving color theme from database" << endl;
    }//try / catch
    
    transaction.commit();
  }catch( FileToLargeForDbException &e )
  {
    cerr << "Caught: " << e.what() << endl;
    discardChanges();
    throw;
  }catch( std::exception &e )
  {
    cerr << "saveStateToDb(...) caught: " << e.what() << endl;
    discardChanges();
    string errmsg = e.what();
    errmsg = Wt::Utils::htmlEncode( errmsg, WFlags<Wt::Utils::HtmlEncodingFlag>{} );
    throw runtime_error( WString::tr("err-save-sate-to-db").arg(errmsg).toUTF8() );
  }//try / catch
  
  // Now that the state is committed, remove the file rows it no longer uses and, if the user explicitly
  //  stored the state, its `kUserStateAutoSavedWork` states, as they would now be behind the state the
  //  user is saving.  This is done separately so a failure here only leaves unneeded entries in the
  //  database (`UserState::removeFromDatabase` will not remove rows used by another state).
  if( !unusedRowIds.empty() || isHead )
  {
    try
    {
      DataBaseUtils::DbTransaction transaction( *m_sql );
      Wt::Dbo::Session &session = *m_sql->session();
      
      for( const long long int oldId : unusedRowIds )
      {
        if( UserFileInDb::numStatesUsingFile( session, oldId ) > 0 )
          continue;
        
        Dbo::ptr<UserFileInDb> old = session.find<UserFileInDb>().where( "id = ?" ).bind( oldId ).resultValue();
        if( old && old->isPartOfSaveState && (old->user == m_user) )
          old.remove();
      }//for( const long long int oldId : unusedRowIds )
      
      if( isHead )
      {
        vector<Dbo::ptr<UserState>> autoSaved;
        Dbo::collection<Dbo::ptr<UserState>> autoSavedQuery = session.find<UserState>()
          .where( "SnapshotTagParent_id = ? AND StateType = ?" )
          .bind( entry.id() )
          .bind( int(UserState::UserStateType::kUserStateAutoSavedWork) );
        std::copy( autoSavedQuery.begin(), autoSavedQuery.end(), std::back_inserter(autoSaved) );
        
        for( const Dbo::ptr<UserState> &autoSavedState : autoSaved )
          UserState::removeFromDatabase( autoSavedState, *m_sql );
      }//if( isHead )
      
      transaction.commit();
    }catch( std::exception &e )
    {
      Wt::log("error") << "saveStateToDb(): error cleaning up after saving state: " << e.what();
    }//try / catch
  }//if( !unusedRowIds.empty() || isHead )
  
  // The user has explicitly saved their work, so the files no longer have un-saved changes
  //  (this keeps a redundant `kUserStateAutoSavedWork` state from being created later).
  if( isHead )
  {
    for( const std::shared_ptr<SpecMeas> &meas : { m_dataMeasurement, m_backgroundMeasurement, m_secondDataMeasurement } )
    {
      if( meas )
        meas->reset_modified();
    }

    for( const std::shared_ptr<SpecMeas> &meas : otherFiles )
      meas->reset_modified();

    // The files the user removed are no longer part of the state
    m_removedStateFileUuids.erase( entry.id() );
  }//if( isHead )

  return otherFiles;
}//saveStateToDb(...)


void InterSpec::loadStateFromDb( Wt::Dbo::ptr<UserState> entry )
{
  //This function takes about 5 ms (to load the previous HPGe state, on new app
  //  construction) on my 2.6 GHz Intel Core i7, as of (20150316).
  if( !entry )
    throw runtime_error( "UserState was invalid" );

  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  // The states other (not displayed) files, once loaded; kept in memory until they are connected to the state.
  vector<std::shared_ptr<SpecMeas>> otherFiles;

  // Any files removed (by the user) from previously open states no longer matter.
  m_removedStateFileUuids.clear();

  try
  {
    // Store current work to the database (if applicable).  We pass in `entry`, so if it is the
    //  `kUserStateAutoSavedWork` state of the currently connected state, it wont get removed.
    saveStateAtForegroundChange( false, entry.id() );
    
    // Disconnect ourselves from the state
    if( m_dataMeasurement )
      m_dataMeasurement->setDbStateId( -1 );
    
    // Reset the state of the app (mostly/essentually)
    closeShieldingSourceFit();
#if( USE_REL_ACT_TOOL )
    if( m_relActAutoGui )
      handleRelActAutoClose();
    if( m_relActManualGui )
      handleRelActManualClose();
#endif
    programmaticallyCloseMultimediaWindow();
    assert( !m_multimedia );
    
    m_fileManager->removeAllFiles();
    if( m_referencePhotopeakLines )
      m_referencePhotopeakLines->clearAllLines();
    
    deletePeakEdit();
    deleteGammaCountDialog();
    closeNuclideSearchWindow();
    
    setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Foreground, {} );
    setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Background, {} );
    setSpectrum( nullptr, {}, SpecUtils::SpectrumType::SecondForeground, {} );
    
    switch( entry->stateType )
    {
      case UserState::kEndOfSessionTemp:
      case UserState::kUserSaved:
      case UserState::kForTest:
      case UserState::kUndefinedStateType:
      case UserState::kUserStateAutoSavedWork:
      break;
    }//switch( entry->stateType )

    DataBaseUtils::DbTransaction transaction( *m_sql );
    
    // The state "Store" will update: the top-level user-saved state this entry is, or is a child of
    //  (a tag, auto-saved work, or end-of-session state).  An end-of-session state that wasnt
    //  connected to a user-saved state leaves us unconnected.
    Wt::Dbo::ptr<UserState> linkState = entry;
    while( linkState && linkState->snapshotTagParent )
      linkState = linkState->snapshotTagParent;
    if( linkState && ((linkState->stateType != UserState::kUserSaved) || (linkState->user != m_user)) )
      linkState.reset();
    
    const auto findFile = [this]( const int id ) -> Dbo::ptr<UserFileInDb> {
      if( id < 0 )
        return Dbo::ptr<UserFileInDb>();
      return m_sql->session()->find<UserFileInDb>().where( "id = ?" ).bind( id ).resultValue();
    };//findFile lambda
    
    Dbo::ptr<UserFileInDb> dbforeground, dbsecond, dbbackground;
    dbforeground = findFile( entry->foregroundId );
    
    if( (entry->backgroundId >= 0) && (entry->backgroundId == entry->foregroundId) )
      dbbackground = dbforeground;
    else
      dbbackground = findFile( entry->backgroundId );
    
    if( (entry->secondForegroundId >= 0) && (entry->secondForegroundId == entry->foregroundId) )
      dbsecond = dbforeground;
    else if( (entry->secondForegroundId >= 0) && (entry->secondForegroundId == entry->backgroundId) )
      dbsecond = dbbackground;
    else
      dbsecond = findFile( entry->secondForegroundId );

    if( entry->foregroundId >= 0
        && (!dbforeground || !dbforeground->filedata.size()) )
      throw runtime_error( "Unable to locate foreground in database" );
    if( entry->backgroundId >= 0
        && (!dbbackground || !dbbackground->filedata.size()) )
      throw runtime_error( "Unable to locate background in database" );
    if( entry->secondForegroundId >= 0
        && (!dbsecond || !dbsecond->filedata.size()) )
      throw runtime_error( "Unable to locate second foreground in database" );
    
    // Load the spectra from this states own database entries.  The file headers will refer to these
    //  entries, but `SpectraFileHeader` never writes to (or deletes) entries owned by a state, and
    //  "Store" writes to the linked states own entries, so nothing here modifies the database.
    std::shared_ptr<SpecMeas> foreground, second, background;
    std::shared_ptr<SpectraFileHeader> header;
    
    if( dbforeground )
      m_fileManager->setDbEntry( dbforeground, header, foreground, false );
    
    if( dbbackground )
    {
      if( dbbackground == dbforeground )
        background = foreground;
      else
        m_fileManager->setDbEntry( dbbackground, header, background, false );
    }//if( dbbackground )
    
    if( dbsecond )
    {
      if( dbsecond == dbforeground )
        second = foreground;
      else if( dbsecond == dbbackground )
        second = background;
      else
        m_fileManager->setDbEntry( dbsecond, header, second, false );
    }//if( dbsecond )
    
    const auto csvToInts = []( const string &str ) -> set<int> {
      vector<int> values;
      SpecUtils::split_to_ints( str.c_str(), str.size(), values );
      return set<int>( begin(values), end(values) );
    }; //csvToInts lambda
    
    const set<int> foregroundNums = csvToInts( entry->foregroundSampleNumsCsvIds );
    const set<int> secondNums     = csvToInts( entry->secondForegroundSampleNumsCsvIds );
    const set<int> backgroundNums = csvToInts( entry->backgroundSampleNumsCsvIds );
    
    
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    bool wasDocked = (entry->shownDisplayFeatures & UserState::kDockedWindows);
    if( isPhone() )
    {
      wasDocked = (m_toolsTabs != nullptr);
    }else if( toolTabsVisible() != wasDocked )
    {
      setToolTabsVisible( wasDocked );
    }
#else
    bool wasDocked = (entry->shownDisplayFeatures & UserState::kDockedWindows);
    if( toolTabsVisible() != wasDocked )
      setToolTabsVisible( wasDocked );
#endif
    
    
    Wt::WFlags<SetSpectrumOptions> options;
#if( USE_REMOTE_RID )
    if( background || second )
      options |= SetSpectrumOptions::SkipExternalRid;
#endif
    
    setSpectrum( foreground, foregroundNums, SpecUtils::SpectrumType::Foreground, options );
    if( foreground )
    {
      //If we dont have a foreground, we probably shouldnt be loading the state, but...
#if( USE_REMOTE_RID )
      if( !second )
        options.clear( SetSpectrumOptions::SkipExternalRid );
#endif
      setSpectrum( background, backgroundNums, SpecUtils::SpectrumType::Background, options );
      
#if( USE_REMOTE_RID )
      options.clear( SetSpectrumOptions::SkipExternalRid );
#endif
      setSpectrum( second, secondNums, SpecUtils::SpectrumType::SecondForeground, options );
    }//if( foreground )
    
    
    // Put the other files of the state (open, but not displayed, when it was saved) back into memory,
    //  without displaying them.  A file that fails to load doesnt fail loading the state.
    {//begin load other files
      // (Copied out, before any other queries are made, which could reset the collections statement.)
      Dbo::collection<Dbo::ptr<UserFileInDb>> otherQuery = entry->otherFiles.find().orderBy( "id" );
      const vector<Dbo::ptr<UserFileInDb>> otherRows( otherQuery.begin(), otherQuery.end() );
      
      vector<string> failedFiles;
      for( const Dbo::ptr<UserFileInDb> &dbfile : otherRows )
      {
        try
        {
          if( !dbfile || dbfile->filedata.empty() )
            throw runtime_error( "missing from database" );
          
          std::shared_ptr<SpecMeas> meas;
          std::shared_ptr<SpectraFileHeader> otherHeader;
          m_fileManager->setDbEntry( dbfile, otherHeader, meas, false );
          if( meas )
            otherFiles.push_back( meas );
        }catch( std::exception &e )
        {
          Wt::log("error") << "loadStateFromDb(): failed to load other file '"
                           << (dbfile ? dbfile->filename : string()) << "': " << e.what();
          failedFiles.push_back( dbfile ? dbfile->filename : string() );
        }//try / catch
      }//for( const Dbo::ptr<UserFileInDb> &dbfile : otherRows )
      
      if( !failedFiles.empty() )
      {
        string names;
        for( const string &name : failedFiles )
          names += (names.empty() ? "" : ", ") + Wt::Utils::htmlEncode( name );
        passMessage( WString::tr("db-err-loading-other-files").arg( names ), WarningWidget::WarningMsgHigh );
      }//if( !failedFiles.empty() )
    }//end load other files
    
    //Load the ShieldingSourceModel
    //  20250303: for a long time (10 years?) we've just stored the ShieldingSourceModel as part of
    //            `SpecMeas`, and we arent doing a great job of actually loading the associated
    //            model, so lets just not.  I guess we could/should set `fitmodel->xmlData` to
    //            `foreground->setToolState(...)`, but this would require testing I dont
    //            think I can do easily, so we'll just ignore this.
    //Dbo::ptr<ShieldingSourceModel> fitmodel;
    //if( entry->shieldSourceModelId >= 0 )
    //  fitmodel = m_sql->session()->find<ShieldingSourceModel>()
    //                     .where( "id = ?" ).bind( entry->shieldSourceModelId );
    //
    //if( fitmodel )
    //{
    //  cerr << "When loading state from DB, not loading Shielding/Source Fit"
    //  << " model, due to lame GUI ish" << endl;
//  //    if( !m_shieldingSourceFit )
//  //      shieldingSourceFit();
    //  if( m_shieldingSourceFit )
    //    m_shieldingSourceFit->loadModelFromDb( fitmodel );
    //}//if( fitmodel )
    //
    //if( m_shieldingSourceFitWindow )
    //  m_shieldingSourceFitWindow->hide();
    
    
    float xmin = entry->energyAxisMinimum;
    float xmax = entry->energyAxisMaximum;
    std::shared_ptr<const SpecUtils::Measurement> hist = m_spectrum->data();
    
    if( hist && (xmin != xmax) && (xmax > xmin)
        && !IsInf(xmin) && !IsInf(xmax) && !IsNan(xmin) && !IsNan(xmax) )
    {
      const size_t nbin = hist->num_gamma_channels();
      xmin = std::max( xmin, hist->gamma_channel_lower( 0 ) );
      xmax = std::min( xmax, hist->gamma_channel_upper( nbin - 1 ) );
      m_spectrum->setXAxisRange( xmin, xmax );
    }//if( xmin != xmax )
        
    
    if( foreground )
    {
      const bool vertGridLines = (entry->shownDisplayFeatures & UserState::kVerticalGridLines);
      const bool horizontalGridLines = (entry->shownDisplayFeatures & UserState::kHorizontalGridLines);
      m_spectrum->showVerticalLines( vertGridLines );
      m_spectrum->showHorizontalLines( horizontalGridLines );
      m_timeSeries->showVerticalLines( vertGridLines );
      m_timeSeries->showHorizontalLines( horizontalGridLines );
      
      if( (entry->shownDisplayFeatures & UserState::kSpectrumLegend) )
      {
        m_spectrum->enableLegend();
      }else
      {
        m_spectrum->disableLegend();
      }
    }//if( foreground )
    
    setBackgroundSub( m_backgroundMeasurement && (entry->backgroundSubMode == UserState::kBackgorundSubtract) );
    
    if( (entry->shownDisplayFeatures & UserState::kShowingShieldSourceFit) )
    {
      shieldingSourceFit();
      
      const double windowWidth = 0.95 * renderedWidth();
      const double windowHeight = 0.95 * renderedHeight();
      m_shieldingSourceFitWindow->resizeWindow( windowWidth, windowHeight );
      
      m_shieldingSourceFitWindow->resizeToFitOnScreen();
      m_shieldingSourceFitWindow->show();
      m_shieldingSourceFitWindow->centerWindow();
    }
    
#if( USE_TERMINAL_WIDGET )
    if( (entry->shownDisplayFeatures & UserState::kShowingTerminalWidget) )
      createTerminalWidget();
#endif
    
#if( USE_REL_ACT_TOOL )
    // Phones do not have the "Isotopics from peaks" tool (see #addToolsMenu), but may be restoring a
    //  state that was saved on another type of device.
    if( (entry->shownDisplayFeatures & UserState::kShowingRelActManual) && !isPhone() )
      createRelActManualWidget();
    
    if( (entry->shownDisplayFeatures & UserState::kShowingRelActAuto) )
      relActAutoWindow(true);
#endif
    
#if( USE_LLM_INTERFACE )
    if( (entry->shownDisplayFeatures & UserState::kShowingLlmAssistant)
       && LlmToolGui::llmToolIsConfigured() )
    {
      createLlmTool();
    }
#endif
    
    if( (entry->shownDisplayFeatures & UserState::kShowingMultimedia) )
      showMultimedia( SpecUtils::SpectrumType::Foreground );
    
    
    if( (entry->shownDisplayFeatures & UserState::kShowingGammaXsTool)
       && !entry->gammaXsToolUri.empty() )
    {
      try
      {
        GammaXsWindow *w = showGammaXsTool();
        if( w && w->xstool() )
          w->xstool()->handleAppUrl( entry->gammaXsToolUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to xs tool GUI state with error: " << e.what() << endl;
      }
    }//if( show XS tool )
    
    
    if( (entry->shownDisplayFeatures & UserState::kShowingDoseCalcTool)
       && !entry->doseCalcToolUri.empty() )
    {
      try
      {
        DoseCalcWindow *w = showDoseTool();
        DoseCalcWidget *tool = w ? w->tool() : nullptr;
        if( tool )
        {
          string path, uri = entry->doseCalcToolUri;
          const auto pos = uri.find('?');
          if( pos != string::npos )
          {
            path = uri.substr(0,pos);
            uri = uri.substr(pos+1);
          }
          tool->handleAppUrl( path, uri );
        }//if( tool )
      }catch( std::exception &e )
      {
        cerr << "Failed to set dose calc GUI state with error: " << e.what() << endl;
      }
    }//if( show dose calc window )
    
    if( (entry->shownDisplayFeatures & UserState::kShowing1OverR2Tool)
       && !entry->oneOverR2ToolUri.empty() )
    {
      try
      {
        OneOverR2Calc *calc = createOneOverR2Calculator();
        if( calc )
          calc->handleAppUrl( entry->oneOverR2ToolUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set 1/r2 calc GUI state with error: " << e.what() << endl;
      }
    }//if( show 1/r2 calculator )
    
    if( (entry->shownDisplayFeatures & UserState::kShowingFluxTool)
       && !entry->fluxToolUri.empty() )
    {
      try
      {
        FluxToolWindow *tool = createFluxTool();
        if( tool )
          tool->handleAppUrl( entry->fluxToolUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set flux tool GUI state with error: " << e.what() << endl;
      }
    }//if( m_fluxTool )
    
    if( (entry->shownDisplayFeatures & UserState::kShowingUnitConvertTool)
       && !entry->unitsConverterToolUri.empty() )
    {
      try
      {
        UnitsConverterTool *converter = createUnitsConverterTool();
        if( converter )
          converter->handleAppUrl( entry->unitsConverterToolUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set unit converter GUI state with error: " << e.what() << endl;
      }
    }
    
    if( (entry->shownDisplayFeatures & UserState::kShowingNucDecayInfo)
       && !entry->nucDecayInfoUri.empty() )
    {
      try
      {
        DecayWindow *decay = createDecayInfoWindow();
        if( decay )
          decay->handleAppUrl( entry->nucDecayInfoUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set decay info GUI state with error: " << e.what() << endl;
      }
    }//if( show nuclide decay window )

    if( (entry->shownDisplayFeatures & UserState::kShowingDecayBatch)
       && !entry->decayBatchUri.empty() )
    {
      try
      {
        DecayBatchCalcWindow *batch = createDecayBatchCalcWindow();
        if( batch )
          batch->handleAppUrl( entry->decayBatchUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set batch decay GUI state with error: " << e.what() << endl;
      }
    }//if( show batch decay window )
    
    if( (entry->shownDisplayFeatures & UserState::kShowingEnergyRangeSum)
       && !entry->energyRangeSumUri.empty() )
    {
      try
      {
        GammaCountDialog *dialog = showGammaCountDialog();
        if( dialog )
          dialog->handleAppUrl( entry->energyRangeSumUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set gamma count GUI state with error: " << e.what() << endl;
      }
    }//if( showing energy range sum )
    
    
#if( USE_DETECTION_LIMIT_TOOL )
    if( (entry->shownDisplayFeatures & UserState::kShowingDetectionSens)
       && !entry->detectionSensitivityToolUri.empty() )
    {
      try
      {
        showDetectionLimitTool( entry->detectionSensitivityToolUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set detection limit tool state with error: " << e.what() << endl;
      }
    }//if( m_detectionLimitWindow )
    
    if( (entry->shownDisplayFeatures & UserState::kShowingSimpleMda)
       && !entry->simpleMdaUri.empty() )
    {
      try
      {
        auto dialog = showSimpleMdaWindow();
        if( dialog )
          dialog->tool()->handleAppUrl( entry->simpleMdaUri );
      }catch( std::exception &e )
      {
        cerr << "Failed to set MDA GUI state with error: " << e.what() << endl;
      }
    }//if( m_simpleMdaWindow )
#endif
    
    
    if( wasDocked )
    {
      WString titleKey;
      switch( entry->currentTab )
      {
        case UserState::kPeakInfo:        titleKey = PeakInfoTabTitleKey;      break;
        case UserState::kGammaLines:      titleKey = GammaLinesTabTitleKey;    break;
        case UserState::kCalibration:     titleKey = CalibrationTabTitleKey;   break;
        case UserState::kIsotopeSearch:   titleKey = NuclideSearchTabTitleKey; break;
        case UserState::kFileTab:         titleKey = FileTabTitleKey;          break;
#if( USE_TERMINAL_WIDGET )
        case UserState::kTerminalTab:     titleKey = TerminalTabTitleKey;      break;
#endif
#if( USE_REL_ACT_TOOL )
        case UserState::kRelActManualTab: titleKey = RelActManualTitleKey;     break;
#endif
#if( USE_LLM_INTERFACE )
        case UserState::kLlmAssistantTab: titleKey = LlmAssistantTabTitleKey;  break;
#endif
        case UserState::kNoTabs:                                               break;
      };//switch( entry->currentTab )
      
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
      if( isPhone() )
      {
        switch( entry->currentTab )
        {
          case UserState::kPeakInfo:
            m_toolsTabs->setCurrentIndex( 1 ); //m_peakInfoDisplay
            break;
          case UserState::kGammaLines:
            m_toolsTabs->setCurrentIndex( 2 ); //m_referencePhotopeakLines
            break;
          case UserState::kCalibration:
            m_toolsTabs->setCurrentIndex( 3 ); //m_energyCalTool
            break;
          case UserState::kIsotopeSearch:  
            m_toolsTabs->setCurrentIndex( 4 ); //m_nuclideSearchContainer
            break;
          case UserState::kFileTab:
            m_toolsTabs->setCurrentIndex( 0 ); //CompactFileManager
            break;
  #if( USE_TERMINAL_WIDGET )
          case UserState::kTerminalTab:
            if( m_terminal )
              m_toolsTabs->setCurrentWidget( m_terminal.get() );
            break;
  #endif
  #if( USE_REL_ACT_TOOL )
          case UserState::kRelActManualTab: 
            if( m_relActManualGui )
              m_toolsTabs->setCurrentWidget( m_relActManualGui.get() );
            break;
  #endif
  #if( USE_LLM_INTERFACE )
          case UserState::kLlmAssistantTab:
            if( m_llmTool && (m_toolsTabs->indexOf( m_llmTool.get() ) >= 0) )
              m_toolsTabs->setCurrentWidget( m_llmTool.get() );
            break;
  #endif
          case UserState::kNoTabs:  
            // Leave it where it was
            break;
        };//switch( entry->currentTab )
      }else
      {
        for( int tab = 0; tab < m_toolsTabs->count(); ++tab )
        {
          if( m_toolsTabs->tabText(tab).key() == titleKey )
          {
            // Note: this causes handleToolTabChanged(...) to be called
            m_toolsTabs->setCurrentIndex( tab );
            m_currentToolsTab = tab;
            break;
          }//if( m_toolsTabs->tabText( tab ) == title )
        }//for( int tab = 0; tab < m_toolsTabs->count(); ++tab )
      }
#else
      for( int tab = 0; tab < m_toolsTabs->count(); ++tab )
      {
        if( m_toolsTabs->tabText(tab).key() == titleKey )
        {
          // Note: this causes handleToolTabChanged(...) to be called
          m_toolsTabs->setCurrentIndex( tab );
          m_currentToolsTab = tab;
          break;
        }//if( m_toolsTabs->tabText( tab ) == title )
      }//for( int tab = 0; tab < m_toolsTabs->count(); ++tab )
#endif
    }//if( wasDocked )
    
    
    //Should take care of entry->showingWindows here, so we can rely on it below
    if( entry->gammaLinesXml.size() )
    {
      try
      {
        bool toolTabsHidden = false;
        if( !m_referencePhotopeakLines )    //tool tabs must be hidden, so lets show the window
        {
          showGammaLinesWindow();//if entry->showingWindows was implemented
          toolTabsHidden = true;
          assert( m_referencePhotopeakLines );
        }
        
        string data = entry->gammaLinesXml;
        m_referencePhotopeakLines->deSerialize( data );
        
        // With the tool tabs hidden, the lines last only as long as this window (which on phones is only
        //  hidden when closed), so leave it open if there are lines to show.
        const ReferenceLineInfo &lines = m_referencePhotopeakLines->currentlyShowingNuclide();
        const bool hasLines = ((lines.m_validity == ReferenceLineInfo::InputValidity::Valid)
                                || m_referencePhotopeakLines->persistedNuclides().size());
        if( toolTabsHidden && (isPhone() || !hasLines) )
          closeGammaLinesWindow();
      }catch( std::exception &e )
      {
        cerr << "Failed to set reference lines GUI state with error: " << e.what() << endl;
      }
    }//if( entry->gammaLinesXml.size() )
    
    if( m_nuclideSearch && entry->isotopeSearchEnergiesXml.size() )
    {
      try
      {
        string data = entry->isotopeSearchEnergiesXml;
        
        // (`currentTab` isnt always the tab now showing, e.g., phones dont save it)
        bool display = (m_toolsTabs && (m_toolsTabs->currentWidget() == m_nuclideSearchContainer));
        
        if( !wasDocked )
        {
          display = (entry->shownDisplayFeatures & UserState::kShowingEnergySearch);
          if( display )
            showNuclideSearchWindow();
        }//if( !wasDocked )
        
        m_nuclideSearch->deSerialize( data, display );
      }catch( std::exception &e )
      {
        cerr << "Failed to set nuclide search GUI state with error: " << e.what() << endl;
      }
    }//if( m_nuclideSearch && entry->isotopeSearchEnergiesXml.size() )

    for( int label = 0; label < static_cast<int>(PeakLabelType::NumPeakLabels); ++label )
    {
      const bool showing = (entry->showingPeakLabels & (0x1<<label));
      m_spectrum->setShowPeakLabel( PeakLabelType(label), showing );
    }//for( loop over peak labels )

    // We wont change user preferences if this state was an end of session state.
    //  This is mostly for development: when developing we often kill process so
    //  the state doesnt get saved, but then any preferences we've updated will
    //  essentially get lost when auto-loading previous end of session state,
    //  which is a bit annoying
    if( entry->userOptionsJson.size()
       && (entry->stateType != UserState::kEndOfSessionTemp) )
    {
      try
      {
        // Cap at 256 KB - this blob holds a small number of named user prefs,
        //  not arbitrary data, so legitimate sizes are well under 1 KB.  The
        //  limit prevents a malicious or corrupted DB row from spinning the
        //  JSON parser on a multi-MB string.
        if( entry->userOptionsJson.size() > 256 * 1024 )
          throw runtime_error( "userOptionsJson is too large to parse" );

        Json::Value userOptionsVal( Json::Type::Array );
        Json::parse( entry->userOptionsJson, userOptionsVal );
        //cerr << "Parsed User Options, but not doing anything with them" << endl;
        
        const Json::Array &userOptions = userOptionsVal;
        for( size_t i = 0; i < userOptions.size(); ++i )
        {
          const Json::Object &obj = userOptions[i];
          const WString &name_wstr = obj.get("name");
          const string name = name_wstr.toUTF8();
          
          // Users probably wont expect loading a state to mess up preferences for how they
          //  currently like things, so we we'll only set the ones that notably impact presentation
          //  of the data, and are hopefully obvious
          static const std::string prefs_to_load[] = {
            "LogY", "ShowVerticalGridlines", "ShowHorizontalGridlines",
            "ColorThemeIndex", "ColorThemeFile", "ShowXAxisSlider", "CompactXAxis",
            "ShowYAxisScalers", "DisplayBecquerel", "LegendShowsTitles", "CompactLegend"
          };
          
          if( std::find(begin(prefs_to_load), end(prefs_to_load), name) == end(prefs_to_load) )
            continue;
          
          // Validate the int is a known UserOption::DataType before casting --
          // out-of-range cast to an unscoped enum is UB.  The validation switch
          // and the dispatch switch below both list every enumerator: if a new
          // DataType is added, -Wswitch will flag the dispatch switch (since
          // it has no default), and unknown values from the DB will be rejected
          // here at load time.
          const int type = obj.get("type");
          UserOption::DataType datatype;
          switch( type )
          {
            case UserOption::String:  datatype = UserOption::String;  break;
            case UserOption::Decimal: datatype = UserOption::Decimal; break;
            case UserOption::Integer: datatype = UserOption::Integer; break;
            case UserOption::Boolean: datatype = UserOption::Boolean; break;
            default:
              throw runtime_error( "invalid UserOption type " + std::to_string(type) );
          }

          switch( datatype )
          {
            case UserOption::String:
            {
              const std::string value = obj.get("value");
              UserPreferences::setPreferenceValue( name, value, this );
              break;
            }//case UserOption::String:

            case UserOption::Decimal:
            {
              const double value = obj.get("value");
              UserPreferences::setPreferenceValue( name, value, this );
              break;
            }//case UserOption::Decimal:

            case UserOption::Integer:
            {
              const int value = obj.get("value");
              UserPreferences::setPreferenceValue( name, value, this );
              break;
            }//case UserOption::Integer:

            case UserOption::Boolean:
            {
              const bool value = obj.get("value");
              UserPreferences::setPreferenceValue( name, value, this );
              break;
            }//case UserOption::Boolean:
          }//switch( datatype )
        }//for( size_t i = 0; i < userOptions.size(); ++i )
      }catch( std::exception &e )
      {
        cerr << "Failed to parse JSON user preference with error: "
        << e.what() << endl;
        //well let this error slide (happens on OSX, Wt::JSON claims boost isnt
        //  new enough)
      }//try / catch
    }//if( entry->userOptionsJson.size() )
    
    
    if( entry->colorThemeJson.size() > 32 )  //32 is arbitrary
    {
      try
      {
        auto theme = make_shared<ColorTheme>();
        ColorTheme::fromJson( entry->colorThemeJson, *theme );
        applyColorTheme( theme );
      }catch(...)
      {
        cerr << "loadStateFromDb(): Caught exception to set hte color them" << endl;
      }//try / catch to load ColorTheme.
    }//if( its reasonable we might have color theme information )
    
//  int showingMarkers;        //bitwise or of FeatureMarkers
//  int showingWindows;
    
    transaction.commit();
    
    // Every file of the state (displayed, or not) belongs to the state "Store" will update.
    const long long int linkId = linkState ? linkState.id() : -1;
    for( const std::shared_ptr<SpecMeas> &meas : { foreground, background, second } )
    {
      if( meas )
        meas->setDbStateId( linkId );
    }
    for( const std::shared_ptr<SpecMeas> &meas : otherFiles )
      meas->setDbStateId( linkId );
    
    updateSaveWorkspaceMenu();
    
    // If this is a user-saved state, with more recent auto-saved work, let the user know.
    if( linkState && (linkState == entry) )
      notifyOfAutoSavedWork( entry );
  }catch( std::exception &e )
  {
    if( m_dataMeasurement )
      m_dataMeasurement->setDbStateId( -1 );
    for( const std::shared_ptr<SpecMeas> &meas : otherFiles )
      meas->setDbStateId( -1 );
    
    updateSaveWorkspaceMenu();
    cerr << "\n\n\n\nloadStateFromDb(...) caught: " << e.what() << endl;
    throw runtime_error( e.what() );
  }//try / catch
}//void loadStateFromDb( Wt::Dbo::ptr<UserState> entry )


//Whenever `m_dataMeasurement->dbStateId()` changes value, or the foreground changes, we need to
//  update the menu!
void InterSpec::updateSaveWorkspaceMenu()
{
  m_saveStateAs->setDisabled( !m_dataMeasurement );
  
  bool connected = false;
  try
  {
    connected = !!connectedUserState();
  }catch( std::exception &e )
  {
    Wt::log("error") << "updateSaveWorkspaceMenu() caught: " << e.what();
  }//try / catch
  
  m_saveState->setDisabled( !connected );
  m_createTag->setDisabled( !connected );
}//void updateSaveWorkspaceMenu()


long long int InterSpec::currentAppStateDbId()
{
  return m_dataMeasurement ? m_dataMeasurement->dbStateId() : static_cast<long long int>(-1);
}//int currentAppStateDbId()


void InterSpec::resetCurrentAppStateDbId()
{
  const long long int stateId = currentAppStateDbId();
  if( m_dataMeasurement )
    m_dataMeasurement->setDbStateId( -1 );
  disconnectFilesFromState( stateId ); //Also updates the menu
}//void resetCurrentAppStateDbId()


std::vector<std::shared_ptr<SpectraFileHeader>> InterSpec::nonDisplayedFiles()
{
  vector<std::shared_ptr<SpectraFileHeader>> answer;
  SpectraFileModel * const model = m_fileManager ? m_fileManager->model() : nullptr;
  if( !model )
    return answer;
  
  const int nrows = model->rowCount();
  for( int row = 0; row < nrows; ++row )
  {
    const std::shared_ptr<SpectraFileHeader> header = model->fileHeader( row );
    if( !header )
      continue;
    
    const std::shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
    if( meas && ((meas == m_dataMeasurement) || (meas == m_backgroundMeasurement)
                 || (meas == m_secondDataMeasurement)) )
      continue;
    
    answer.push_back( header );
  }//for( int row = 0; row < nrows; ++row )
  
  return answer;
}//nonDisplayedFiles()


std::vector<std::shared_ptr<SpectraFileHeader>> InterSpec::stateMemberFiles( const long long int stateId )
{
  vector<std::shared_ptr<SpectraFileHeader>> answer;
  if( stateId < 0 )
    return answer;
  
  for( const std::shared_ptr<SpectraFileHeader> &header : nonDisplayedFiles() )
  {
    if( header->dbStateId() == stateId )
      answer.push_back( header );
  }
  
  return answer;
}//stateMemberFiles(...)


void InterSpec::disconnectFilesFromState( const long long int stateId )
{
  SpectraFileModel * const model = (m_fileManager && (stateId >= 0)) ? m_fileManager->model() : nullptr;
  const int nrows = model ? model->rowCount() : 0;
  for( int row = 0; row < nrows; ++row )
  {
    const std::shared_ptr<SpectraFileHeader> header = model->fileHeader( row );
    if( header && (header->dbStateId() == stateId) )
      header->setDbStateId( -1 );
  }//for( int row = 0; row < nrows; ++row )
  
  for( const std::shared_ptr<SpecMeas> &meas : { m_dataMeasurement, m_backgroundMeasurement, m_secondDataMeasurement } )
  {
    if( meas && (stateId >= 0) && (meas->dbStateId() == stateId) )
      meas->setDbStateId( -1 );
  }
  
  updateSaveWorkspaceMenu();
}//void disconnectFilesFromState( const long long int stateId )


void InterSpec::stateFileRemoved( const std::shared_ptr<SpectraFileHeader> &header )
{
  const long long int stateId = header ? header->dbStateId() : -1;
  if( (stateId >= 0) && !header->m_uuid.empty() )
    m_removedStateFileUuids[stateId].insert( header->m_uuid );
}//void stateFileRemoved( const std::shared_ptr<SpectraFileHeader> &header )


void InterSpec::setStateMembership( const long long int stateId,
                                    const std::vector<std::shared_ptr<SpecMeas>> &savedOtherFiles,
                                    const long long int previousStateId )
{
  vector<std::shared_ptr<SpecMeas>> saved = savedOtherFiles;
  for( const std::shared_ptr<SpecMeas> &meas : { m_dataMeasurement, m_backgroundMeasurement, m_secondDataMeasurement } )
  {
    if( meas )
      saved.push_back( meas );
  }
  
  // The states the files belonged to, before this save
  set<long long int> formerStates;
  if( previousStateId >= 0 )
    formerStates.insert( previousStateId );
  for( const std::shared_ptr<SpecMeas> &meas : saved )
  {
    if( meas->dbStateId() >= 0 )
      formerStates.insert( meas->dbStateId() );
  }
  formerStates.erase( stateId );
  
  for( const std::shared_ptr<SpecMeas> &meas : saved )
    meas->setDbStateId( stateId );
  
  if( !formerStates.empty() )
  {
    SpectraFileModel * const model = m_fileManager ? m_fileManager->model() : nullptr;
    const int nrows = model ? model->rowCount() : 0;
    for( int row = 0; row < nrows; ++row )
    {
      const std::shared_ptr<SpectraFileHeader> header = model->fileHeader( row );
      if( header && formerStates.count( header->dbStateId() ) )
        header->setDbStateId( -1 );
    }//for( int row = 0; row < nrows; ++row )
  }//if( !formerStates.empty() )
  
  updateSaveWorkspaceMenu();
}//void setStateMembership(...)


Wt::Dbo::ptr<UserState> InterSpec::connectedUserState()
{
  const long long int db_index = currentAppStateDbId();
  if( db_index < 0 )
    return Dbo::ptr<UserState>();
  
  DataBaseUtils::DbTransaction transaction( *m_sql );
  Dbo::ptr<UserState> state = m_sql->session()->find<UserState>()
                                  .where( "id = ?" ).bind( db_index ).resultValue();
  transaction.commit();
  
  if( !state
     || (state->stateType != UserState::kUserSaved)
     || state->snapshotTagParent
     || (state->user != m_user) )
  {
    return Dbo::ptr<UserState>();
  }
  
  return state;
}//Wt::Dbo::ptr<UserState> connectedUserState()


Wt::Dbo::ptr<UserState> InterSpec::newestAutoSavedWork( const long long int stateId )
{
  if( stateId < 0 )
    return Dbo::ptr<UserState>();
  
  DataBaseUtils::DbTransaction transaction( *m_sql );
  Dbo::ptr<UserState> answer = m_sql->session()->find<UserState>()
    .where( "SnapshotTagParent_id = ? AND StateType = ? AND InterSpecUser_id = ?" )
    .bind( stateId )
    .bind( int(UserState::kUserStateAutoSavedWork) )
    .bind( m_user.id() )
    .orderBy( "id desc" )
    .limit( 1 )
    .resultValue();
  transaction.commit();
  
  return answer;
}//Wt::Dbo::ptr<UserState> newestAutoSavedWork( const long long int stateId )


void InterSpec::notifyOfAutoSavedWork( const Wt::Dbo::ptr<UserState> &state )
{
  try
  {
    const Dbo::ptr<UserState> autoSaved = state ? newestAutoSavedWork( state.id() ) : Dbo::ptr<UserState>();
    if( !autoSaved )
      return;
    
    const int secondsOffset = wApp ? 60*static_cast<int>( wApp->environment().timeZoneOffset().count() ) : 0;
    const WString when = autoSaved->serializeTime.addSecs( secondsOffset ).toString( DATE_TIME_FORMAT_STR );
    
    // Note: the state id is looked up again when the user clicks the link, so we dont hold onto it here.
    const WString msg = WString(
      "{1}"
      "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'loadAutoSavedState-{2}');"
      "try{this.parentElement.parentElement.remove();}catch(e){} return false;\" class=\"clearsession\">"
        "<span class=\"clearsessiontxt\">{3}</span>"
      "</div>" )
      .arg( WString::tr("db-newer-auto-saved-work").arg( when ) )
      .arg( std::to_string( state.id() ) )
      .arg( WString::tr("db-load-auto-saved-work") );
    
    m_warnings->addMessageUnsafe( msg, WarningWidget::WarningMsgInfo, 20000 );
  }catch( std::exception &e )
  {
    Wt::log("error") << "notifyOfAutoSavedWork() caught: " << e.what();
  }//try / catch
}//void notifyOfAutoSavedWork( const Wt::Dbo::ptr<UserState> &state )


void InterSpec::loadNewestAutoSavedWork( const long long int stateId )
{
  try
  {
    const Dbo::ptr<UserState> autoSaved = newestAutoSavedWork( stateId );
    if( !autoSaved )
    {
      passMessage( WString::tr("db-no-auto-saved-work"), WarningWidget::WarningMsgMedium );
      return;
    }
    
    loadStateFromDb( autoSaved );
  }catch( std::exception &e )
  {
    passMessage( WString::tr("db-err-loading-auto-saved-work"), WarningWidget::WarningMsgHigh );
    Wt::log("error") << "loadNewestAutoSavedWork() caught: " << e.what();
  }//try / catch
}//void loadNewestAutoSavedWork( const long long int stateId )
#endif //#if( USE_DB_TO_STORE_SPECTRA )


std::shared_ptr<const ColorTheme> InterSpec::getColorTheme()
{
  if( m_colorTheme )
    return m_colorTheme;
  
  auto theme = make_shared<ColorTheme>();

#if( USE_USER_LIBRARY )
  // A theme from a file (a package's, or in the user data folder), if one was chosen and is still there.
  try
  {
    const shared_ptr<ColorTheme> file_theme
          = ColorThemeWindow::themeFromFile( UserPreferences::preferenceValue<string>( "ColorThemeFile", this ) );
    if( file_theme )
    {
      m_colorTheme = file_theme;
      return file_theme;
    }
  }catch( std::exception & )
  {
  }
#endif
  
  try
  {
    const int colorThemIndex = UserPreferences::preferenceValue<int>("ColorThemeIndex", this);
    if( colorThemIndex < 0 )
    {
      auto deftheme = ColorTheme::predefinedTheme( ColorTheme::PredefinedColorTheme(-colorThemIndex) );
      if( deftheme )
        theme.reset( deftheme.release() );
    }else
    {
      DataBaseUtils::DbTransaction transaction( *m_sql );
      auto themeFromDb = m_user->m_colorThemes.find().where( "id = ?" ).bind( colorThemIndex ).resultValue();
      transaction.commit();
   
      theme->setFromDataBase( *themeFromDb );
    }
  }catch(...)
  {
    //We'll get the default color theme here.
  }//try / catch
  
  m_colorTheme = theme;
  
  return theme;
}//Wt::Dbo<ColorTheme> getColorTheme()


void InterSpec::setReferenceLineColors( std::shared_ptr<const ColorTheme> theme )
{
  if( !m_referencePhotopeakLines )
    return;
  
  if( !theme )
    theme = getColorTheme();
  
  m_referencePhotopeakLines->setPeaksGetAssignedRefLineColor( theme->peaksTakeOnReferenceLineColor );
  m_referencePhotopeakLines->setColors( theme->referenceLineColor );
  m_referencePhotopeakLines->setColorsForSpecificSources( theme->referenceLineColorForSources );
}//void setReferenceLineColors( Wt::Dbo<ColorTheme> ptr )


void InterSpec::applyColorTheme( shared_ptr<const ColorTheme> theme )
{
  //20190324: This function, called with a nullptr, takes 30us on my 2018 mbp.
  if( !theme )
    theme = getColorTheme();
  m_colorTheme = theme;

  m_colorPeaksBasedOnReferenceLines = theme->peaksTakeOnReferenceLineColor;

  // Apply global D3 spectrum colors (static call, affects all instances in this app)
  D3SpectrumDisplayDiv::applyColorTheme( theme );

  m_timeSeries->applyColorTheme( theme );

  // Publish the theme's explicit app-colour overrides as CSS tokens.  The themes' own values
  //  live in InterSpec_resources/themes/*/*.css; only what this theme explicitly sets goes here.
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( wApp );
  if( app )
  {
    for( const ColorTheme::AppColorToken &token : ColorTheme::appColorTokens() )
    {
      const string rulename = "global_interspec_" + string(token.name);
      const map<string,WColor>::const_iterator pos = theme->appColors.find( token.name );

      if( (pos == end(theme->appColors)) || pos->second.isDefault() )
      {
        app->removeGlobalCssRule( rulename );
      }else
      {
        // Wt renders its internal stylesheet (where these rules live) before every linked
        //  stylesheet, so a plain `:root` rule would lose to the `:root` token blocks in
        //  themes/default/default.css and themes/<name>/<name>.css at equal specificity.
        //  `html:root` is more specific, so the user's explicit colours always win.
        app->setGlobalCssRule( rulename, "html:root",
                          "--interspec-" + string(token.name) + ": " + pos->second.cssText() + ";" );
      }
    }//for( const ColorTheme::AppColorToken &token : ColorTheme::appColorTokens() )
  }//if( app )

  setReferenceLineColors( theme );
  
  string cssfile;
  if( !theme->nonChartAreaTheme.empty() )
    cssfile = "InterSpec_resources/themes/" + theme->nonChartAreaTheme + "/" + theme->nonChartAreaTheme + ".css";
  
  
  if( !m_currentColorThemeCssFile.empty() && (m_currentColorThemeCssFile != cssfile) )
  {
    wApp->removeStyleSheet( m_currentColorThemeCssFile );
    m_currentColorThemeCssFile.clear();
  }
  
  if( (m_currentColorThemeCssFile != cssfile)
      && !SpecUtils::iequals_ascii(theme->nonChartAreaTheme, "default") )
  {
    // We'll explicitly check if the CSS file exists on disk... and we'll generous and check both
    //  from the CWD, and the docRoot() directory (e.g., InterSpec_resources), although I guess
    //  we should only do the latter.
    //  Also, we "know" we should have the dark theme, so we wont touch disk for this.
    if( (theme->nonChartAreaTheme == "dark")
        || SpecUtils::is_file( SpecUtils::append_path(wApp->docRoot(), cssfile) )
        || SpecUtils::is_file(cssfile) )
    {
      wApp->useStyleSheet( cssfile );
      m_currentColorThemeCssFile = cssfile;
    }else
    {
      passMessage( "Could not load the non-peak-area theme '" + theme->nonChartAreaTheme + "'",
                  WarningWidget::WarningMsgLow );
    }
  }//if( should load CSS file )
  
  m_colorThemeChanged.emit( theme );
}//void InterSpec::applyColorTheme()


Wt::Signal< std::shared_ptr<const ColorTheme> > &InterSpec::colorThemeChanged()
{
  return m_colorThemeChanged;
}


#if( BUILD_AS_OSX_APP || APPLY_OS_COLOR_THEME_FROM_JS || IOS || BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
void InterSpec::osThemeChange( std::string name )
{
  SpecUtils::to_lower_ascii(name);
  if( name != "light" && name != "dark" && name != "default" && name != "no-preference" && name != "no-support" )
  {
    cerr << "InterSpec::osThemeChange('" << name << "'): unknown OS theme." << endl;
    return;
  }
  
  //TODO: if( name == "no-support" ), then should hide widgets associated with "AutoDarkFromOs"
  
  try
  {
    const bool autoDark = UserPreferences::preferenceValue<bool>( "AutoDarkFromOs", this );
    
    if( autoDark && (name == "dark") )
    {
      //Check to see if we already have dark applied
      if( m_colorTheme && SpecUtils::icontains( m_colorTheme->theme_name.toUTF8(), "Dark") )
        return;
     
      unique_ptr<ColorTheme> theme = ColorTheme::predefinedTheme( ColorTheme::PredefinedColorTheme::DarkColorTheme );
      assert( theme );
      if( theme )
        applyColorTheme( make_shared<ColorTheme>(*theme) );
    }else if( !autoDark || name == "light" || name == "default" || name == "no-preference" || name == "no-support" )
    {
      if( m_colorTheme
         && (m_colorTheme->dbIndex < 0)
         && (ColorTheme::PredefinedColorTheme(-m_colorTheme->dbIndex) == ColorTheme::PredefinedColorTheme::DarkColorTheme) )
      {
        cout << "Will set to default or user specified color theme, from \"Dark\"." << endl;
        
        m_colorTheme = nullptr;
        applyColorTheme( nullptr );
      }else
      {
        cout << "Current theme is not \"Dark\", so not setting color theme." << endl;
      }
    }
  }catch( std::exception &e )
  {
    cerr << "InterSpec::osThemeChange() caught exception - not doing anything:" << e.what() << endl;
  }
}//void osThemeChange( std::string name )
#endif


#if( USE_USER_LIBRARY )
UserLibraryWindow *InterSpec::showUserLibrary()
{
  if( m_userLibraryWindow )
  {
    m_userLibraryWindow->show();
    m_userLibraryWindow->centerWindowHeavyHanded();
    return m_userLibraryWindow.get();
  }

  m_userLibraryWindow = AuxWindow::make<UserLibraryWindow>( this );
  m_userLibraryWindow->finished().connect( this, &InterSpec::closeUserLibrary );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->closeUserLibrary();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->showUserLibrary();
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Packages window." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )

  return m_userLibraryWindow.get();
}//UserLibraryWindow *showUserLibrary()


void InterSpec::closeUserLibrary()
{
  if( !m_userLibraryWindow )
    return;

  AuxWindow::deleteAuxWindow( m_userLibraryWindow.get() );
  assert( !m_userLibraryWindow );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->showUserLibrary();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->closeUserLibrary();
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Packages window." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void closeUserLibrary()
#endif


Wt::Signal<> &InterSpec::userLibraryChanged()
{
  return m_userLibraryChanged;
}


ColorThemeWindow *InterSpec::showColorThemeWindow()
{
  if( m_colorThemeWindow )
  {
    // It may be hidden, waiting on its "Save changes?" prompt from being closed.
    m_colorThemeWindow->dismissSaveChangesPrompt();
    m_colorThemeWindow->show();
    m_colorThemeWindow->centerWindowHeavyHanded();
    return m_colorThemeWindow.get();
  }

  //Takes ~5ms (on the server) to create a ColorThemeWindow.
  m_colorThemeWindow = AuxWindow::make<ColorThemeWindow>(this);
  
  m_colorThemeWindow->addChild( std::make_unique<UndoRedoManager::BlockGuiUndoRedo>() ); // BlockGuiUndoRedo is WObject, so this `new` doesnt leak

  return m_colorThemeWindow.get();
}//ColorThemeWindow *showColorThemeWindow()


void InterSpec::showLicenseAndDisclaimersWindow()
{
  if( m_licenseWindow )
  {
    m_licenseWindow->show();
    return;
  }
  
  m_licenseWindow = AuxWindow::make<LicenseAndDisclaimersWindow>( this );
  
  m_licenseWindow->finished().connect( this, &InterSpec::deleteLicenseAndDisclaimersWindow );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // `m_licenseWindow` is an observing_ptr that auto-nulls on dialog destruction, so the
    // undo must guard against it before dereferencing — the user can close the dialog
    // before triggering undo.
    auto undo = [this](){ if( m_licenseWindow ) m_licenseWindow->accept(); };
    // We wont have redo show the dialog again, because then the closer functionoid wont work, and
    //  it isnt worth making the SimpleDialog a member variable of the InterSpec class.
    m_undo->addUndoRedoStep( std::move(undo), nullptr, "Show disclaimers, credits, and contact window." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void showLicenseAndDisclaimersWindow()


void InterSpec::startClearSession()
{
  auto app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( !app )
    return;
  
  SimpleDialog *window = SimpleDialog::make( WString::tr("clear-session"),
                                           WString::tr("clear-session-msg") );
  
  WPushButton *button = window->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  button->clicked().connect( app, &InterSpecApp::clearSession );
  
  button = window->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
  button->setFocus();
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Capture an observing_ptr so the undo is a no-op if the dialog has been dismissed
    // (SimpleDialog self-destructs on `finished()` once any button is clicked).
    Wt::Core::observing_ptr<SimpleDialog> win_obs( window );
    auto closer = [win_obs](){ if( win_obs ) win_obs->accept(); };
    // We wont have redo show the dialog again, because then the closer functionoid wont work, and
    //  it isnt worth making the SimpleDialog a member variable of the InterSpec class.
    m_undo->addUndoRedoStep( closer, nullptr, "Show clear session dialog" );
  }//if( undo )
}//void startClearSession()


UserPreferences *InterSpec::preferences()
{
  return m_preferences.get();
}


const Wt::Dbo::ptr<InterSpecUser> &InterSpec::user()
{
  return m_user;
}

void InterSpec::reReadUserInfoFromDb()
{
  m_user.reread();
}

void InterSpec::deleteLicenseAndDisclaimersWindow()
{ 
  if( !m_licenseWindow )
    return;
  
  AuxWindow::deleteAuxWindow( m_licenseWindow.get() );
  assert( !m_licenseWindow );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ showLicenseAndDisclaimersWindow(); };
    auto redo = [this](){ deleteLicenseAndDisclaimersWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo),
                            "Close disclaimers, credits, and contact window." );
  }//if( add undo step )
}//void deleteLicenseAndDisclaimersWindow()


void InterSpec::showWelcomeDialogWorker( const bool force )
{
  if( m_useInfoWindow )
    return;
  
#if( USE_BATCH_GUI_TOOLS )
  // InterSpec may have been started with files for the batch tool, which wouldnt react while another modal window is open
  if( !force && m_fileManager && m_fileManager->isBatchDialogShown() )
    return;
#endif
  
  std::function<void(bool)> dontShowAgainCallback;
  if( !force )
  {
    dontShowAgainCallback = [this](bool value){
      UserPreferences::setPreferenceValue( "ShowSplashScreen", value, this );
    };
  }//if( !force )
  
  m_useInfoWindow = AuxWindow::make<UseInfoWindow>( dontShowAgainCallback , this );

  m_useInfoWindow->finished().connect( this, [this, force](){ deleteWelcomeDialog( force ); } );
  
  if( force && m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ deleteWelcomeDialog(false); };
    auto redo = [this,force](){ showWelcomeDialog(true); };
    m_undo->addUndoRedoStep( undo, redo, "Show welcome dialog." );
  }//if( force && m_undo && m_undo->canAddUndoRedoNow() )
  
  wApp->triggerUpdate();
}//void showWelcomeDialogWorker( bool force );


void InterSpec::showWelcomeDialog( const bool force )
{
  if( m_useInfoWindow )
  {
    m_useInfoWindow->show();
    m_useInfoWindow->resizeToFitOnScreen();
    m_useInfoWindow->centerWindowHeavyHanded();
    return;
  }//if( m_useInfoWindow )
  
  try
  {
    if( !force && !UserPreferences::preferenceValue<bool>("ShowSplashScreen", this) )
      return;
  }catch(...)
  {
    assert(0);
    //m_user didnt have preference "ShowSplashScreen" for some reason
    if( !force )
      return;
  }
  
  if( force )
  {
    showWelcomeDialogWorker( force );
  }else
  {
    /*
     For Android, showing this useInfoWindow at startup causes some exceptions
     in the JavaScript whenever the loading indicator is shown.  I'm pretty
     confused by it.
     I tried setting a new loading indicator in deleteWelcomeDialog(), but it didnt work
     */
    const WidgetUtils::WidgetHandle viewer_handle( this );  //"Clear Session..." may delete us before then
    WServer::instance()->post( wApp->sessionId(), [viewer_handle, force](){
      InterSpec * const viewer = viewer_handle.resolve_as<InterSpec>();
      if( viewer )
        viewer->showWelcomeDialogWorker( force );
    } );
  }
}//void showWelcomeDialog()


void InterSpec::deleteWelcomeDialog( const bool addUndoRedoStep )
{
  if( !m_useInfoWindow )
    return;

  AuxWindow::deleteAuxWindow( m_useInfoWindow.get() );
  assert( !m_useInfoWindow );
  
  if( addUndoRedoStep && m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ showWelcomeDialog(true); };
    auto redo = [this](){ deleteWelcomeDialog(false); };
    m_undo->addUndoRedoStep( undo, redo, "Close welcome dialog." );
  }//if( force && m_undo && m_undo->canAddUndoRedoNow() )
}//void deleteWelcomeDialog()


void InterSpec::deleteEnergyCalPreserveWindow()
{
  if( m_preserveCalibWindow )
  {
    if( m_preserveCalibWindow ) AuxWindow::deleteAuxWindow( m_preserveCalibWindow.get() );
    assert( !m_preserveCalibWindow );
  }
}//void deleteEnergyCalPreserveWindow()



ExportSpecFileWindow *InterSpec::createExportSpectrumFileDialog()
{
  assert( !m_exportSpecFileWindow || (m_undo && m_undo->isInUndoOrRedo()) );
  
  if( m_exportSpecFileWindow )
    return m_exportSpecFileWindow.get();

  m_exportSpecFileWindow = SimpleDialog::make<ExportSpecFileWindow>( this );
  m_exportSpecFileWindow->finished().connect( this, &InterSpec::handleExportSpectrumFileDialogClose );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){
      if( m_exportSpecFileWindow )
        m_exportSpecFileWindow->accept();
    };

    auto redo = [this](){
      createExportSpectrumFileDialog();
    };

    m_undo->addUndoRedoStep( undo, redo, "Show spectrum file export tool." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )

  return m_exportSpecFileWindow.get();
}//void createExportSpectrumFileDialog()


void InterSpec::handleExportSpectrumFileDialogClose()
{
  assert( m_exportSpecFileWindow );
  if( !m_exportSpecFileWindow )
    return;
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    const string uri = m_exportSpecFileWindow->encodeStateToUrl();
    auto undo = [this,uri](){
      createExportSpectrumFileDialog();
      if( m_exportSpecFileWindow )
        m_exportSpecFileWindow->handleAppUrl( uri );
    };
    
    auto redo = [this](){
      if( m_exportSpecFileWindow )
        m_exportSpecFileWindow->accept();
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close spectrum file export tool." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
  
  m_exportSpecFileWindow = nullptr;
}


GammaCountDialog *InterSpec::showGammaCountDialog()
{
  if( m_gammaCountDialog )
    return m_gammaCountDialog.get();

  m_gammaCountDialog = AuxWindow::make<GammaCountDialog>( this );
  m_gammaCountDialog->finished().connect( this, &InterSpec::deleteGammaCountDialog );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    m_undo->addUndoRedoStep( [this](){deleteGammaCountDialog();},
                            [this](){showGammaCountDialog();},
                            "Show Energy Range Sum." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
  
  return m_gammaCountDialog.get();
}//GammaCountDialog *showGammaCountDialog()


void InterSpec::deleteGammaCountDialog()
{
  if( !m_gammaCountDialog )
    return;
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    const string uri = m_gammaCountDialog->encodeStateToUrl();
    auto undo = [this,uri](){
      GammaCountDialog *dialog = showGammaCountDialog();
      if( dialog )
        dialog->handleAppUrl( uri );
    };
    
    auto redo = [this](){ deleteGammaCountDialog(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Energy Range Sum." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
  
  AuxWindow::deleteAuxWindow( m_gammaCountDialog.get() );
  assert( !m_gammaCountDialog );
}//void deleteGammaCountDialog()




#if( USE_SPECRUM_FILE_QUERY_WIDGET )
void InterSpec::showFileQueryDialog()
{
  if( m_specFileQueryDialog )
    return;
  
  
  m_specFileQueryDialog = AuxWindow::make( WString::tr("window-title-spec-file-query"), 
                                        AuxWindowProperties::TabletNotFullScreen | AuxWindowProperties::SetCloseable );
  //set min size so setResizable call before setResizable so Wt/Resizable.js wont cause the initial
  //  size to be the min-size
  m_specFileQueryDialog->setMinimumSize( 640, 480 );
  m_specFileQueryDialog->setResizable( true );
  //m_specFileQueryDialog->disableCollapse();
  
  SpecFileQueryWidget *qw = new SpecFileQueryWidget( this );
  
  WGridLayout *stretcher = m_specFileQueryDialog->stretcher();
  stretcher->addWidget( std::unique_ptr<WWidget>(qw), 0, 0 );
  stretcher->setContentsMargins( 0, 0, 0, 0 );
  stretcher->setVerticalSpacing( 0 );
  stretcher->setHorizontalSpacing( 0 );
  
  WPushButton *closeButton = m_specFileQueryDialog->addCloseButtonToFooter( WString::tr("Close"));
  closeButton->clicked().connect( this, [this](){ m_specFileQueryDialog->hide(); } );
  
  m_specFileQueryDialog->finished().connect( this, &InterSpec::deleteFileQueryDialog );
  
  if( m_renderedWidth > 100 && m_renderedHeight > 100 && !isPhone() )
  {
    m_specFileQueryDialog->resize( 0.85*m_renderedWidth, 0.85*m_renderedHeight );
    m_specFileQueryDialog->centerWindow();
  }
  
  AuxWindow::addHelpInFooter( m_specFileQueryDialog->footer(), "spectrum-file-query" );
  
  m_specFileQueryDialog->addChild( std::make_unique<UndoRedoManager::BlockGuiUndoRedo>() ); // BlockGuiUndoRedo is WObject, so this `new` doesnt leak
}//void showFileQueryDialog()


void InterSpec::deleteFileQueryDialog()
{
  if( !m_specFileQueryDialog )
    return;
  if( m_specFileQueryDialog ) AuxWindow::deleteAuxWindow( m_specFileQueryDialog.get() );
  m_specFileQueryDialog = 0;
}//void deleteFileQueryDialog()
#endif




PopupDivMenu * InterSpec::displayOptionsPopupDiv()
{
  return m_displayOptionsPopupDiv.get();
}//WContainerWidget *displayOptionsPopupDiv()


void InterSpec::logMessage( const Wt::WString& message, int priority )
{
#if( PERFORM_DEVELOPER_CHECKS )
  static std::mutex s_message_mutex;
  
  {//begin codeblock to logg message
    std::lock_guard<std::mutex> file_gaurd( s_message_mutex );
    ofstream output( "interspec_messages_to_users.txt", ios::out | ios::app );
    auto now = std::chrono::time_point_cast<std::chrono::microseconds>(std::chrono::system_clock::now());
    output << "Message " << SpecUtils::to_iso_string( now ) << " ";
    output << "[" << priority << "]: ";
    output << message.toUTF8() << endl << endl;
  }//end codeblock to logg message
#endif
  
  if( wApp )
  {
    m_messageLogged.emit( message, priority );
//    wApp->triggerUpdate();
  }else
  {
    auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
    cerr << "Message " << SpecUtils::to_iso_string( now ) << " ";
    cerr << "[" << priority << "]: ";
    cerr << message.toUTF8() << endl << endl;
  }
}//void InterSpec::logMessage(...)


WarningWidget *InterSpec::warningWidget()
{
  return m_warnings.get();
}

Wt::Signal< Wt::WString, int > &InterSpec::messageLogged()
{
  return m_messageLogged;
}


Wt::WContainerWidget *InterSpec::menuDiv()
{
  return m_menuDiv;
}


void InterSpec::showWarningsWindow()
{
  m_warnings->createContent();
  
  if( !m_warningsWindow )
  {
    m_warningsWindow = AuxWindow::make( WString::tr("window-title-notification-log"),
                  (AuxWindowProperties::TabletNotFullScreen
                   | AuxWindowProperties::DisableCollapse
                   | AuxWindowProperties::EnableResize
                   | AuxWindowProperties::SetCloseable) );
    m_warningsWindow->contents()->setOffsets( WLength(0, WLength::Unit::Pixel), Wt::Side::Left | Wt::Side::Top );
    m_warningsWindow->rejectWhenEscapePressed();
    std::unique_ptr<WarningWidget> warnings_taken = removeChild( m_warnings.get() );
    assert( warnings_taken );
    m_warningsWindow->stretcher()->addWidget( std::move(warnings_taken), 0, 0, 1, 1 );
    m_warnings->setHidden( false );
    m_warningsWindow->stretcher()->setContentsMargins(0,0,0,0);
    //set min size so setResizable call before setResizable so Wt/Resizable.js wont cause the initial
    //  size to be the min-size
    m_warningsWindow->setMinimumSize( 640, 480 );
    m_warningsWindow->finished().connect( this, [this](){ handleWarningsWindowClose(); } );
        
      
    WPushButton *clearButton = m_warningsWindow->footer()->addNew<WPushButton>( WString::tr("notification-log-clear") );
    WidgetUtils::applyButtonRole( clearButton, WidgetUtils::ButtonRole::Destructive );
    clearButton->clicked().connect( this, [this](){ m_warnings->clearMessages(); } );
    clearButton->addStyleClass( "BinIcon" );
    if( isMobile() )
      clearButton->setFloatSide( Wt::Side::Right );
    WPushButton *closeButton = m_warningsWindow->addCloseButtonToFooter();
    closeButton->clicked().connect( this, [this](){ m_warningsWindow->hide(); } );
  }//if( !m_warningsWindow )
  
  m_warningsWindow->show();
  m_warningsWindow->resizeScaledWindow(0.75, 0.75);
  m_warningsWindow->centerWindow();
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ handleWarningsWindowClose(); };
    auto redo = [this](){ showWarningsWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show notifications window" );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void showWarningsWindow()


void InterSpec::handleWarningsWindowClose()
{
  if( m_warningsWindow )
  {
    addChild( m_warningsWindow->stretcher()->removeWidget( m_warnings.get() ) );
    AuxWindow::deleteAuxWindow( m_warningsWindow.get() );
    assert( !m_warningsWindow );
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){ showWarningsWindow(); };
      auto redo = [this](){ handleWarningsWindowClose(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close notifications window" );
    }//if( m_undo && m_undo->canAddUndoRedoNow() )
  }//if( m_warningsWindow )
}//void handleWarningsWindowClose( bool )


void InterSpec::showPeakInfoWindow()
{
  if( m_toolsTabs )
  {
    // We get here when user does hotkey (CNTRL, or Command)-2 (
    m_toolsTabs->setCurrentWidget( m_peakInfoDisplay.get() );
    m_currentToolsTab = m_toolsTabs->currentIndex();
    return;
  }//if( m_toolsTabs )
  
  if( !m_peakInfoWindow )
  {
    m_peakInfoWindow = AuxWindow::make( WString::tr("window-title-peak-manager"), AuxWindowProperties::SetCloseable );
    m_peakInfoWindow->rejectWhenEscapePressed();
    WGridLayout *layout = m_peakInfoWindow->stretcher();
    layout->setContentsMargins( 0, 0, 0, 0 );
    std::unique_ptr<PeakInfoDisplay> taken = removeChild( m_peakInfoDisplay.get() );
    assert( taken );
    layout->addWidget( std::move(taken), 0, 0 );
    // If the "Peak Manager" tab hasnt been explicitly shown yet, then `m_peakInfoDisplay` will
    //  be hidden, so we need to explicitly show it.
    m_peakInfoDisplay->show();
    WContainerWidget *footer = m_peakInfoWindow->footer();
    WPushButton *closeButton = m_peakInfoWindow->addCloseButtonToFooter(WString::tr("Close"));
    closeButton->clicked().connect( this, [this](){ m_peakInfoWindow->hide(); } );
    
    WPushButton *b = footer->addNew<WPushButton>( WString::tr(CalibrationTabTitleKey) );
    WidgetUtils::applyButtonRole( b, WidgetUtils::ButtonRole::Neutral );
    b->clicked().connect( this, &InterSpec::showEnergyCalWindow );
    b->setFloatSide(Wt::Side::Right);

    b = footer->addNew<WPushButton>( WString::tr(GammaLinesTabTitleKey) );
    WidgetUtils::applyButtonRole( b, WidgetUtils::ButtonRole::Neutral );
    b->clicked().connect( this, &InterSpec::showGammaLinesWindow );
    b->setFloatSide(Wt::Side::Right);
      
    AuxWindow::addHelpInFooter( footer, "peak-manager" );
      
    m_peakInfoWindow->resizeScaledWindow( 0.75, 0.5 );
    m_peakInfoWindow->centerWindow();
    m_peakInfoWindow->setResizable( true );
    m_peakInfoWindow->finished().connect( this, &InterSpec::handlePeakInfoClose );
  }//if( !m_peakInfoWindow )

  m_peakInfoWindow->show();
}//void showPeakInfoWindow()


void InterSpec::handlePeakInfoClose()
{
  if( !m_peakInfoWindow )
    return;

  auto removed_ptr = m_peakInfoWindow->stretcher()->removeWidget( m_peakInfoDisplay.get() );
  assert( removed_ptr != nullptr );

  if( m_toolsTabs )
  {
    if( m_toolsTabs->indexOf(m_peakInfoDisplay.get()) < 0 )
    {
      m_toolsTabs->addTab( std::move(removed_ptr), WString::tr(PeakInfoTabTitleKey), TabLoadPolicy );
      m_toolsTabs->setCurrentIndex( m_toolsTabs->indexOf(m_peakInfoDisplay.get()) );
    }//if( m_toolsTabs->indexOf(m_peakInfoDisplay.get()) < 0 )
    m_currentToolsTab = m_toolsTabs->currentIndex();
  }else
  {
    // Park in domRoot when no tabs present
    addChild( std::move(removed_ptr) );
  }//if( m_toolsTabs )
  
  if( m_peakInfoWindow ) AuxWindow::deleteAuxWindow( m_peakInfoWindow.get() );
  assert( !m_peakInfoWindow );
}//void handlePeakInfoClose()


#if( USE_DB_TO_STORE_SPECTRA )
void InterSpec::finishStoreStateInDb( const WString &name,
                                      const WString &desc,
                                      Dbo::ptr<UserState> parent,
                                      const std::vector<std::shared_ptr<SpectraFileHeader>> &otherFiles )
{
  if( name.empty() )
  {
    passMessage( WString::tr("db-error-no-name"), WarningWidget::WarningMsgHigh );
    return;
  }//if( name.empty() )
  
  
  Dbo::ptr<UserState> answer;
  
  // The state we were connected to before; for "Store As...", its files we dont save with the new state will
  //  no longer belong to it (see #setStateMembership).
  const long long int previousStateId = currentAppStateDbId();
  vector<std::shared_ptr<SpecMeas>> savedOtherFiles;
  
  try
  {
    {//Making sure we get the main parent
      DataBaseUtils::DbTransaction transaction( *m_sql );
      while( parent && parent->snapshotTagParent )
        parent = parent->snapshotTagParent;
      transaction.commit();
    }
    
    // A tag gets the other open files of its parent state, so loading it gives the state as it was.
    const vector<std::shared_ptr<SpectraFileHeader>> toSave = parent ? stateMemberFiles( parent.id() ) : otherFiles;
    
    std::unique_ptr<UserState> state = std::make_unique<UserState>();
    state->user = m_user;
    state->stateType = UserState::kUserSaved;
    state->creationTime = WDateTime::currentDateTime();
    state->name = name;
    state->description = desc;
    state->snapshotTagParent = parent;
    
    // `saveStateToDb` adds the state to the database only once everything has been successfully
    //  serialized, and if saving fails, the state isnt left in the database.
    answer = Dbo::ptr<UserState>( std::move(state) );
    savedOtherFiles = saveStateToDb( answer, toSave, false );
  }catch( FileToLargeForDbException &e )
  {
    passMessage( e.message(), WarningWidget::WarningMsgHigh );
    return;
  }catch( std::exception &e )
  {
    passMessage( e.what(), WarningWidget::WarningMsgHigh );
    return;
  }
  
#if( PERFORM_DEVELOPER_CHECKS )
  {// Begin check if we are leaving any orphaned spectra that were part of a user state
    DataBaseUtils::DbTransaction transaction( *m_sql );
    
    Dbo::collection< Dbo::ptr<UserFileInDb> > query;
    const char *stateQueryTxt = "A.InterSpecUser_id = ? AND A.StateType = ? AND A.SnapshotTagParent_id IS NULL";
    query = m_sql->session()->query<Dbo::ptr<UserFileInDb>>(
              "SELECT ufd FROM UserFileInDb ufd"
              " LEFT JOIN UserState us ON (ufd.id IN (us.ForegroundId, us.BackgroundId, us.SecondForegroundId)"
              "                            OR us.id = ufd.OtherFileOfState_id)"
              " WHERE us.id IS NULL AND ufd.IsPartOfSaveState = 1 AND ufd.InterSpecUser_id = ?" ).bind( m_user.id() );
    
    const size_t num_dangling = query.size();
    if( num_dangling )
    {
      // I think this can happen for end-of-session states - but not really sure
      cerr << "There are " << query.size() << " dangling files" << endl;
      for( auto iter = query.begin(); iter != query.end(); ++iter )
        cerr << (*iter)->filename << endl;
      
      cerr << endl;
      
      //The following query is untested - but I think it would cleanup the database of dangling files.
      //m_sql->session()->execute(
      //  "DELETE FROM UserFileInDb WHERE id IN ("
      //    " SELECT ufd.id FROM UserFileInDb ufd LEFT JOIN UserState us"
      //    " ON ufd.id IN (us.ForegroundId, us.BackgroundId, us.SecondForegroundId)"
      //    " WHERE us.id IS NULL AND ufd.IsPartOfSaveState = 1 AND ufd.InterSpecUser_id = ?"
      //  ")"
      //).bind( m_user.id() );
    }//if( num_dangling )
    transaction.commit();
  }// End check if we are leaving any orphaned spectra that were part of a user state
#endif //#if( PERFORM_DEVELOPER_CHECKS )
  
  if( parent )
  {
    // Names are user text, shown in an XHTML message: escape them (a '&' would otherwise not parse).
    WString msg = WString::tr("db-new-tag");
    passMessage( msg.arg( Wt::Utils::htmlEncode(name) ).arg( Wt::Utils::htmlEncode(parent.get()->name) ),
                 WarningWidget::WarningMsgInfo );
  }else
  {
    WString msg = WString::tr("db-new-snapshot");
    passMessage( msg.arg( Wt::Utils::htmlEncode(name) ), WarningWidget::WarningMsgSave );
  }
  
  // Connect to the new state; for a new tag, we stay connected to its parent state (and the files
  //  belonging to it are unchanged).
  if( parent )
    updateSaveWorkspaceMenu();
  else
    setStateMembership( answer.id(), savedOtherFiles, previousStateId );
}//void finishStoreStateInDb()


#if( INCLUDE_ANALYSIS_TEST_SUITE )
void InterSpec::storeTestStateToN42( const Wt::WString name, const Wt::WString descr  )
{
  try
  {
    if( !m_dataMeasurement )
      throw runtime_error( "No valid foreground file" );
    
    // Open the output stream
    string filepath = SpecUtils::append_path(TEST_SUITE_BASE_DIR, "analysis_tests");
      
    if( !SpecUtils::is_directory( filepath ) )
      throw runtime_error( "CWD didnt contain a 'analysis_tests' folder as expected" );
      
    auto localtime = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
    localtime += wApp->environment().timeZoneOffset();
    
    string timestr = SpecUtils::to_iso_string( localtime );
    string::size_type period_pos = timestr.find_last_of( '.' );
    timestr = timestr.substr( 0, period_pos );
    
    string filename = name.toUTF8() + "_" + timestr + ".n42";
    SpecUtils::erase_any_character( filename, "\\/:?\"<>|" );
    
    if( name.empty() )
      throw runtime_error( "Name must NOT be empty." );
    
    filename += "_" + timestr + ".n42";
    
    filepath = SpecUtils::append_path( filepath, filename );
      
  #ifdef _WIN32
    const std::wstring wfilepath = SpecUtils::convert_from_utf8_to_utf16(filepath);
    ofstream output( wfilepath.c_str(), ios::binary|ios::out );
  #else
    ofstream output( filepath.c_str(), ios::binary|ios::out );
  #endif
    if( !output.is_open() )
      throw runtime_error( "Couldnt open test file output '" + filepath + "'" );
    
    syncAllToolStateToForegroundSpecMeas();

    SpecMeas meas;
    meas.uniqueCopyContents( *m_dataMeasurement );
    
    
#if( PERFORM_DEVELOPER_CHECKS )
    try
    {
      SpecMeas::equalEnough( meas, *m_dataMeasurement );
    }catch( std::exception &e )
    {
      log_developer_error( __func__, e.what() );
    }
#endif
    
    const set<int> foregroundsamples = displayedSamples( SpecUtils::SpectrumType::Foreground );
    const set<int> backgroundsamples = displayedSamples( SpecUtils::SpectrumType::Background );
    set<int> newbacksamples;
    
    for( const std::shared_ptr<const SpecUtils::Measurement> &p : meas.measurements() )
    {
      const int samplenum = p->sample_number();
      if( foregroundsamples.count(samplenum) )
        meas.set_source_type( SpecUtils::SourceType::Foreground, p );
      else
        meas.remove_measurement( p, false );
    }//for( const std::shared_ptr<const SpecUtils::Measurement> &p : meas.measurements() )
    
    
    std::shared_ptr< std::deque< std::shared_ptr<const PeakDef> > >
    foregroundpeaks, backgroundpeaks;
    foregroundpeaks = meas.peaks( foregroundsamples );
    
    if( !!m_backgroundMeasurement )
    {
      backgroundpeaks = m_backgroundMeasurement->peaks( backgroundsamples );
      
      std::vector< std::shared_ptr<const SpecUtils::Measurement> > backgrounds = m_backgroundMeasurement->measurements();
      for( const std::shared_ptr<const SpecUtils::Measurement> &p : backgrounds )
      {
        if( !backgroundsamples.count( p->sample_number()) )
          continue;
        
        std::shared_ptr<SpecUtils::Measurement> backmeas = std::make_shared<SpecUtils::Measurement>( *p );
        meas.add_measurement( backmeas, false );
        meas.set_source_type( SpecUtils::SourceType::Background, backmeas );
        newbacksamples.insert( backmeas->sample_number() );
      }//for( const std::shared_ptr<const SpecUtils::Measurement> &p : m_backgroundMeasurement->measurements() )
    }//if( !!m_backgroundMeasurement )
 
    //Now remove all peaks not for the currently displayed samples.
    meas.removeAllPeaks();
    
    //But add back in peaks for just the displayed foreground and background
    if( !!foregroundpeaks && foregroundpeaks->size() )
      meas.setPeaks( *foregroundpeaks, foregroundsamples );
    if( !!backgroundpeaks && backgroundpeaks->size() )
      meas.setPeaks( *backgroundpeaks, newbacksamples );
    
    using namespace ::rapidxml;
    std::shared_ptr< xml_document<char> > n42doc;
    n42doc = meas.create_2012_N42_xml();
    
    if( !n42doc )
      throw runtime_error( "Failed to create 2012 N42 XML document" );
    
    xml_node<char> *RadInstrumentData = n42doc->first_node( "RadInstrumentData", 17 );
    
    if( !RadInstrumentData )
      throw runtime_error( "Logic error trying to retrieve RadInstrumentData node" );
    
    xml_node<char> *InterSpecNode = RadInstrumentData->first_node( "DHS:InterSpec", 13 );
    if( !InterSpecNode )
      throw runtime_error( "Logic error trying to retrieve DHS:InterSpec node" );
    
    //Make a note that this contains information for testing as well
    xml_attribute<char> *attr = n42doc->allocate_attribute( "ForTesting", "true" );
    InterSpecNode->append_attribute( attr );
    
    //Add user options into the XML
    preferences()->userOptionsToXml( InterSpecNode, this );
    
    if( newbacksamples.size() )
    {
      vector<int> backsamples( newbacksamples.begin(), newbacksamples.end() );
      stringstream backsamplesstrm;
      for( size_t i = 0; i < backsamples.size(); ++i )
        backsamplesstrm << (i?" ":"") << backsamples[i];
      const char *val = n42doc->allocate_string( backsamplesstrm.str().c_str() );
      xml_node<char> *backgroundsamples_node
                    = n42doc->allocate_node( node_element,
                                      "DisplayedBackgroundSampleNumber", val );
      InterSpecNode->append_node( backgroundsamples_node );
    }//if( newbacksamples.size() )
    
    const char *val = n42doc->allocate_string( timestr.c_str(), timestr.size()+1 );
    xml_node<char> *node = n42doc->allocate_node( node_element, "TestSaveDateTime", val );
    InterSpecNode->append_node( node );
    
    if( !name.empty() )
    {
      const string txt = name.toUTF8();
      val = n42doc->allocate_string( txt.c_str(), txt.size()+1 );
      node = n42doc->allocate_node( node_element, "TestName", val );
      InterSpecNode->append_node( node );
    }//if( name.size() )
    
    if( !descr.empty() )
    {
      const string txt = descr.toUTF8();
      val = n42doc->allocate_string( txt.c_str(), txt.size()+1 );
      node = n42doc->allocate_node( node_element, "TestDescription", val );
      InterSpecNode->append_node( node );
    }//if( name.size() )
    
    string xml_data;
    rapidxml::print( std::back_inserter(xml_data), *n42doc, 0 );
    
    if( !output.write( xml_data.c_str(), xml_data.size() ) )
      throw runtime_error( "writing to file failed." );
  }catch( std::exception &e )
  {
    string msg = "Failed to save test state to N42 file: ";
    msg += e.what();
    passMessage( msg, WarningWidget::WarningMsgHigh );
  }//try / catch
}//void storeTestStateToN42( const std::string &name )



void InterSpec::loadTestStateFromN42( const std::string filename )
{
  using namespace rapidxml;
  try
  {
    std::shared_ptr<SpecMeas> meas = std::make_shared<SpecMeas>();
    
    // Note: we can't just call load_from_N42_document(...) on the XML parsed below, as that skips
    //       SpecMeas::load_N42_from_doc(...), which marks the file as written by InterSpec (so its
    //       sample numbers are kept) and reconciles the sample numbers with the ones the
    //       <DHS:InterSpec> info is keyed by - without these, peaks and displayed samples may not
    //       line up.  So we parse the file twice.
    //const bool loaded = meas->load_from_N42_document( doc_node );
    const bool loaded = meas->load_file( filename, SpecUtils::ParserType::N42_2012, ".n42" );
    
    if( !loaded )
      throw runtime_error( "Failed to load SpecMeas from XML document" );
    
    
    std::vector<char> data;
    SpecUtils::load_file_data( filename.c_str(), data );
    
    xml_document<char> doc;
    char * const data_start = &data.front();
    char * const data_end = data_start + data.size();
    doc.parse<rapidxml::parse_trim_whitespace|rapidxml::allow_sloppy_parse>( data_start, data_end );
    xml_node<char> *doc_node = doc.first_node();
    
    const xml_node<char> *RadInstrumentData = doc.first_node( "RadInstrumentData", 17 );
    
    if( !RadInstrumentData )
      throw runtime_error( "Error trying to retrieve RadInstrumentData node" );
    
    const xml_node<char> *InterSpecNode = RadInstrumentData->first_node( "DHS:InterSpec", 13 );
    if( !InterSpecNode )
      throw runtime_error( "Error trying to retrieve DHS:InterSpec node" );

    //meas->decodeSpecMeasStuffFromXml( InterSpecNode );
    
    const xml_attribute<char> *attr = InterSpecNode->first_attribute( "ForTesting" );
    if( !attr || !attr->value()
        || !rapidxml::internal::compare(attr->value(), attr->value_size(), "true", 4, true) )
      throw runtime_error( "Input N42 file doesnt look to be a test state" );
    
    set<int> backgroundsamplenums;
    const xml_node<char> *backsample_node
               = InterSpecNode->first_node( "DisplayedBackgroundSampleNumber" );
    
    if( backsample_node && backsample_node->value_size() )
    {
      std::vector<int> results;
      const bool success = SpecUtils::split_to_ints(
                                      backsample_node->value(),
                                      backsample_node->value_size(), results );
      if( !success )
        throw runtime_error( "Error parsing background sample numbers" );
      backgroundsamplenums.insert( results.begin(), results.end() );
    }//if( backsample_node && backsample_node->value_size() )
    
    
    const xml_node<char> *preferences = InterSpecNode->first_node( "preferences" );
    if( preferences )
      UserPreferences::restoreUserPrefsFromXml( preferences, this );
    else
      cerr << "Warning, couldnt find preferences in the XML"
              " when restoring state from XML" << endl;
    
    
//    {
//      std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > peaks;
//      peaks = meas->peaks( meas->displayedSampleNumbers() );
//      if( !!peaks )
//        cerr << "There were NO peaks for displayed sample numbers" << endl;
//      else
//        cerr << "There were " << peaks->size() << " peaks for displayed sample numbers" << endl;
//    
//      cerr << "Displaying sample numbers: ";
//      for( int i : meas->displayedSampleNumbers() )
//        cerr << i << ", ";
//      cerr << endl;
      
//      std::set<std::set<int> > samps = meas->sampleNumsWithPeaks();
//      cerr << "There are samps.size()=" << samps.size() << endl;
//      for( auto a : samps )
//      {
//        cerr << "Set: ";
//        for( auto b : a )
//          cerr << b << " ";
//        cerr << endl;
//      }
//    }
    
    
    
    const xml_node<char> *name = InterSpecNode->first_node( "TestName" );
    const xml_node<char> *descrip = InterSpecNode->first_node( "TestDescription" );
    const xml_node<char> *savedate = InterSpecNode->first_node( "TestSaveDateTime" );
    
    
    std::shared_ptr<SpecMeas> dummy;
    setSpectrum( dummy, {}, SpecUtils::SpectrumType::Background, {} );
    setSpectrum( dummy, {}, SpecUtils::SpectrumType::SecondForeground, {} );
    
    string filename = meas->filename();
    if( name && name->value_size() )
      filename = name->value();
    
    std::shared_ptr<SpectraFileHeader> header;
    header = m_fileManager->addFile( filename, meas );
    
    const std::set<int> &dispsamples = meas->displayedSampleNumbers();
    
    setSpectrum( meas, dispsamples, SpecUtils::SpectrumType::Foreground, {} );

    if( backgroundsamplenums.size() )
      setSpectrum( meas, backgroundsamplenums, SpecUtils::SpectrumType::Background, {} );
    
    const xml_node<char> *sourcefit = InterSpecNode->first_node( "ShieldingSourceFit" );
    if( sourcefit )
    {
      shieldingSourceFit();
      m_shieldingSourceFit->deSerialize( sourcefit, ShieldingSourceDisplay::UpdatePeaksUseForFittingFromState );
      closeShieldingSourceFit();
    }//if( sourcefit )
    
    stringstream msg;
    msg << "Loaded test state";
    if( name && name->value_size() )
      msg << " named '" << name->value() << "'";
    if( savedate && savedate->value_size() )
      msg << " saved " << savedate->value();
    if( descrip && descrip->value_size() )
      msg << " with description " << descrip->value();
    
    passMessage( msg.str(), WarningWidget::WarningMsgInfo );
  }catch( std::exception &e )
  {
    string msg = "InterSpec::loadTestStateFromN42: ";
    msg += e.what();
    passMessage( msg, WarningWidget::WarningMsgHigh );
  }//try / catch
}//void InterSpec::loadTestStateFromN42()

namespace
{
  void doTestStateLoad( WSelectionBox *filesbox, AuxWindow *window, InterSpec *viewer )
  {
    const string path_to_tests = SpecUtils::append_path( TEST_SUITE_BASE_DIR, "analysis_tests" );
    const string filename = SpecUtils::append_path( path_to_tests, filesbox->currentText().toUTF8() );
    viewer->loadTestStateFromN42( filename );
    if( window ) AuxWindow::deleteAuxWindow( window );
  }
}

void InterSpec::startN42TestStates()
{
  const string path_to_tests = SpecUtils::append_path( TEST_SUITE_BASE_DIR, "analysis_tests" );
  const vector<string> files = SpecUtils::recursive_ls( path_to_tests, ".n42" );
  
  if( files.empty() )
  {
    passMessage( "There are no test files to load in the 'analysis_tests' "
                 "directory", WarningWidget::WarningMsgHigh );
    return;
  }//if( files.empty() )
  
  AuxWindow *window = AuxWindow::make( "Test State N42 Files", 
                                    AuxWindowProperties::SetCloseable | AuxWindowProperties::DisableCollapse );
  window->resizeWindow( 450, 400 );
  
  WGridLayout *layout = window->stretcher();
  WSelectionBox *filesbox = new WSelectionBox();
  layout->addWidget( std::unique_ptr<WWidget>(filesbox), 0, 0, 1, 2 );

  //Lets display files by alphabetical name
  vector<string> dispfiles;
  for( const string &p : files )
    dispfiles.push_back( SpecUtils::fs_relative( path_to_tests, p ) );

  std::sort( begin(dispfiles), end(dispfiles) );

  for( const string &name : dispfiles )
    filesbox->addItem( name );

  WPushButton *button = new WPushButton( WString::tr("Cancel") );
  layout->addWidget( std::unique_ptr<WWidget>(button), 1, 0, Wt::AlignmentFlag::Center );
  button->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

  button = new WPushButton( WString::tr("Load") );
  button->disable();
  button->clicked().connect( this, [filesbox, window, this](){ doTestStateLoad( filesbox, window, this ); } );

  layout->addWidget( std::unique_ptr<WWidget>(button), 1, 1, Wt::AlignmentFlag::Center );
  filesbox->activated().connect( button, &WPushButton::enable );
  
  layout->setRowStretch( 0, 1 );
  
  window->show();
  window->centerWindow();
}//void startN42TestStates()



void InterSpec::startStoreTestState()
{
  AuxWindow *window = AuxWindow::make( "Store app test state to N42",
                                    (AuxWindowProperties::IsModal
                                     | AuxWindowProperties::TabletNotFullScreen
                                     | AuxWindowProperties::DisableCollapse) );
  window->rejectWhenEscapePressed();
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->setClosable( false );
  WGridLayout *layout = window->stretcher();
  WLineEdit *edit = new WLineEdit();
  edit->setPlaceholderText( WString::tr("db-name-empty-txt") );

#if( BUILD_AS_OSX_APP || IOS )
  edit->setAttributeValue( "autocorrect", "off" );
  edit->setAttributeValue( "spellcheck", "off" );
#endif

  WLabel *label = new WLabel( WString::tr("Name") );
  layout->addWidget( std::unique_ptr<WWidget>(label), 0, 0 );
  layout->addWidget( std::unique_ptr<WWidget>(edit), 0, 1 );
  label->setBuddy( edit );

  if( !!m_dataMeasurement && m_dataMeasurement->filename().size() )
    edit->setText( m_dataMeasurement->filename() );

  WTextArea *summary = new WTextArea();
  label = new WLabel( WString::tr("Desc.") );
  label->setBuddy( summary );
  summary->setPlaceholderText( WString::tr("db-dec-empty-txt") );
  layout->addWidget( std::unique_ptr<WWidget>(label), 1, 0 );
  layout->addWidget( std::unique_ptr<WWidget>(summary), 1, 1 );
  layout->setColumnStretch( 1, 1 );
  layout->setRowStretch( 1, 1 );
  
  
  WPushButton *closeButton = window->addCloseButtonToFooter( WString::tr("Cancel"));
  closeButton->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

  WPushButton *save = window->footer()->addNew<WPushButton>( WString::tr("Create") );
  WidgetUtils::applyButtonRole( save, WidgetUtils::ButtonRole::Affirm );
  save->setIcon( "InterSpec_resources/images/disk2.png" );
  
  save->clicked().connect( this, [this, edit, summary, window](){
    const WString name = edit ? edit->text() : WString();
    const WString sumtxt = summary ? summary->text() : WString();
    storeTestStateToN42( name, sumtxt );
    window->hide();
  } );
  
  window->setMinimumSize(WLength(450), WLength(250));
  
  window->centerWindow();
  window->show();
}//void startStoreTestState()
#endif //#if( INCLUDE_ANALYSIS_TEST_SUITE )


void InterSpec::stateSave()
{
  Dbo::ptr<UserState> state;
  try
  {
    state = connectedUserState();
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpec::stateSave() caught: " << e.what();
  }//try / catch
  
  if( !state )
  {
    // We shouldnt get here, as the "Store" menu item should be disabled, but jic
    resetCurrentAppStateDbId();
    stateSaveAs();
    return;
  }//if( !state )
  
  try
  {
    // Saves the states other files that are still open; any the user has closed are no longer part of it.
    const vector<std::shared_ptr<SpecMeas>> saved = saveStateToDb( state, stateMemberFiles( state.id() ), false );
    setStateMembership( state.id(), saved, state.id() );
    passMessage( WString::tr("db-updated-state").arg( Wt::Utils::htmlEncode( state->name ) ), WarningWidget::WarningMsgSave );
  }catch( FileToLargeForDbException &e )
  {
    passMessage( e.message(), WarningWidget::WarningMsgHigh );
  }catch( std::exception &e )
  {
    passMessage( e.what(), WarningWidget::WarningMsgHigh );
  }
}//void stateSave()


void InterSpec::stateSaveAs()
{
  AuxWindow *window = AuxWindow::make( WString::tr("window-title-store-state-as"),
    (AuxWindowProperties::IsModal
      | AuxWindowProperties::TabletNotFullScreen
      | AuxWindowProperties::DisableCollapse) );
  window->rejectWhenEscapePressed();
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->setClosable( false );
  window->disableCollapse(); //Not sure why the property flags dont get this
  
  // The contents are laid out with CSS (not a WGridLayout), so the dialog grows when the list of other
  //  files is shown.
  WContainerWidget *contents = window->contents();
  contents->addStyleClass( "StoreStateAs" );
  
  WContainerWidget *fields = contents->addNew<WContainerWidget>();
  fields->addStyleClass( "StoreStateAsFields" );
  
  fields->addNew<WText>( WString::tr("Name") );
  WLineEdit *edit = fields->addNew<WLineEdit>();
  edit->setPlaceholderText( WString::tr("db-name-empty-txt") );
  
#if( BUILD_AS_OSX_APP || IOS )
  edit->setAttributeValue( "autocorrect", "off" );
  edit->setAttributeValue( "spellcheck", "off" );
#endif
  
  if( !!m_dataMeasurement && m_dataMeasurement->filename().size() )
    edit->setText( m_dataMeasurement->filename() );
  
  fields->addNew<WText>( WString::tr("Desc.") );
  WTextArea *summary = fields->addNew<WTextArea>();
  summary->setPlaceholderText( WString::tr("db-dec-empty-txt") );
  
  WText *label = contents->addNew<WText>( WString::tr("db-dec-export-msg") );
  label->setInline( false );
  label->addStyleClass( "StoreStateAsMsg" );
  
  // Optionally also save the other open (not displayed) files with the state.  If we are connected to a
  //  state that has other files, start with exactly those selected, so storing keeps the group together;
  //  otherwise the option starts off, with all files selected once it is turned on.
  typedef std::pair<WCheckBox *, std::weak_ptr<SpectraFileHeader>> FileCheckBox_t;
  auto fileCheckBoxes = std::make_shared<vector<FileCheckBox_t>>();
  WCheckBox *saveOthersCb = nullptr;
  
  const vector<std::shared_ptr<SpectraFileHeader>> others = nonDisplayedFiles();
  if( !others.empty() )
  {
    const vector<std::shared_ptr<SpectraFileHeader>> members = stateMemberFiles( currentAppStateDbId() );
    
    saveOthersCb = contents->addNew<WCheckBox>( WString::tr("db-save-other-files-cb").arg( static_cast<int>(others.size()) ) );
    saveOthersCb->setInline( false );
    saveOthersCb->setToolTip( WString::tr("db-save-other-files-tt") );
    saveOthersCb->setChecked( !members.empty() );
    
    WContainerWidget *filesDiv = contents->addNew<WContainerWidget>();
    filesDiv->addStyleClass( "StoreOtherFiles" );
    filesDiv->setHidden( members.empty() );
    
    if( others.size() > 1 )
    {
      WContainerWidget *btnsDiv = filesDiv->addNew<WContainerWidget>();
      btnsDiv->addStyleClass( "StoreOtherFilesBtns" );
      WPushButton *allBtn = btnsDiv->addNew<WPushButton>( WString::tr("db-other-files-all") );
      allBtn->addStyleClass( "LinkBtn" );
      WPushButton *noneBtn = btnsDiv->addNew<WPushButton>( WString::tr("db-other-files-none") );
      noneBtn->addStyleClass( "LinkBtn" );
      
      const auto setAll = [fileCheckBoxes]( const bool checked ){
        for( const FileCheckBox_t &cb : *fileCheckBoxes )
          cb.first->setChecked( checked );
      };
      allBtn->clicked().connect( std::bind( setAll, true ) );
      noneBtn->clicked().connect( std::bind( setAll, false ) );
    }//if( others.size() > 1 )
    
    WContainerWidget *listDiv = filesDiv->addNew<WContainerWidget>();
    listDiv->addStyleClass( "StoreOtherFilesList" );
    for( const std::shared_ptr<SpectraFileHeader> &header : others )
    {
      const int nsamples = header->numSamples();
      const WString txt = (nsamples > 1) ? WString::tr("db-other-file-label").arg( header->displayName() ).arg( nsamples )
                                         : header->displayName();
      WCheckBox *cb = listDiv->addNew<WCheckBox>( txt ); //Plain text, as the name is user data
      cb->setInline( false );
      cb->setChecked( members.empty()
                      || (std::find( begin(members), end(members), header ) != end(members)) );
      fileCheckBoxes->push_back( FileCheckBox_t{ cb, header } );
    }//for( const std::shared_ptr<SpectraFileHeader> &header : others )
    
    saveOthersCb->changed().connect( [saveOthersCb, filesDiv, window](){
      filesDiv->setHidden( !saveOthersCb->isChecked() );
      window->resizeToFitOnScreen();
    } );
  }//if( !others.empty() )
  
  WPushButton *closeButton = window->addCloseButtonToFooter( WString::tr("Cancel"));
  closeButton->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

  WPushButton *save = window->footer()->addNew<WPushButton>( WString::tr("Save") );
  WidgetUtils::applyButtonRole( save, WidgetUtils::ButtonRole::Affirm );
  save->setIcon( "InterSpec_resources/images/disk2.png" );

  save->clicked().connect( this, [this, edit, summary, window, saveOthersCb, fileCheckBoxes](){
    vector<std::shared_ptr<SpectraFileHeader>> otherFiles;
    if( saveOthersCb && saveOthersCb->isChecked() )
    {
      for( const FileCheckBox_t &cb : *fileCheckBoxes )
      {
        const std::shared_ptr<SpectraFileHeader> header = cb.second.lock();
        if( header && cb.first->isChecked() )
          otherFiles.push_back( header );
      }
    }//if( saving other files )
    
    stateSaveAsFinish( edit, summary, window, otherFiles );
  } );

  window->setMinimumSize(WLength(450), WLength(250));

  window->centerWindow();
  window->show();

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Capture an observing_ptr so the undo is a no-op if the dialog has already been
    // closed (Cancel/Save both call `AuxWindow::deleteAuxWindow(window)`).
    Wt::Core::observing_ptr<AuxWindow> win_obs( window );
    auto closer = [win_obs](){ if( win_obs ) win_obs->hide(); };
    m_undo->addUndoRedoStep( closer, nullptr, "Show save-as dialog." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void stateSaveAs()


//New method to save tag for snapshot
void InterSpec::stateSaveTag()
{
  AuxWindow *window = AuxWindow::make( WString::tr("window-title-tag-state"),
                                    (AuxWindowProperties::IsModal | AuxWindowProperties::TabletNotFullScreen) );
  window->rejectWhenEscapePressed();
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  window->setClosable( false );
  window->disableCollapse();
  WGridLayout *layout = window->stretcher();

  WLineEdit *edit = new WLineEdit();

#if( BUILD_AS_OSX_APP || IOS )
  edit->setAttributeValue( "autocorrect", "off" );
  edit->setAttributeValue( "spellcheck", "off" );
#endif

  if( !isMobile() )
    edit->setFocus(true);
  WText *label = new WText( WString::tr("Name") );
  layout->addWidget( std::unique_ptr<WWidget>(label), 2, 0 );
  layout->addWidget( std::unique_ptr<WWidget>(edit), 2, 1 );

  layout->setColumnStretch( 1, 1 );
  layout->setRowStretch( 2, 1 );

  WPushButton *closeButton = window->addCloseButtonToFooter( WString::tr("Cancel"));
  closeButton->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

  WPushButton *save = window->footer()->addNew<WPushButton>( WString::tr("db-Tag") );
  WidgetUtils::applyButtonRole( save, WidgetUtils::ButtonRole::Affirm );
  //save->setIcon( "InterSpec_resources/images/disk2.png" );

  save->clicked().connect( this, [this, edit, window](){ stateSaveTagFinish( edit, window ); } );

  window->setMinimumSize(WLength(450), WLength::Auto);

  window->centerWindow();
  window->show();

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Capture an observing_ptr so the undo is a no-op if the dialog has already been
    // closed (Cancel/Tag both call `AuxWindow::deleteAuxWindow(window)`).
    Wt::Core::observing_ptr<AuxWindow> win_obs( window );
    auto closer = [win_obs](){ if( win_obs ) win_obs->hide(); };
    m_undo->addUndoRedoStep( closer, nullptr, "Show save-tag dialog." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void stateSaveTag()


void InterSpec::stateSaveTagFinish( WLineEdit *nameedit, AuxWindow *window )
{
  Dbo::ptr<UserState> state;
  try
  {
    state = connectedUserState();
  }catch( std::exception &e )
  {
    Wt::log("error") << "stateSaveTagFinish() caught: " << e.what();
  }//try / catch
    
  //Save Snapshot/environment
  if( state )
  {
    WString name = nameedit ? nameedit->text() : WString();
    finishStoreStateInDb( name, "", state );
  }else
  {
    // Shouldnt ever get here
    passMessage( "You must first save a state before creating a snapshot.",
                WarningWidget::WarningMsgHigh );
  }
      
  //close window
  AuxWindow::deleteAuxWindow( window );
}//stateSaveTagFinish()


void InterSpec::stateSaveAsFinish( WLineEdit *nameedit,
                                      WTextArea *descriptionarea,
                                      AuxWindow *window,
                                      const std::vector<std::shared_ptr<SpectraFileHeader>> &otherFiles )
{
  // Note: `finishStoreStateInDb(...)` --> `saveStateToDb(...)` will create new database entries for
  //  the spectrum files of the new state - it never writes to entries of other states.
  
  //Save Snapshot
  const WString name = nameedit->text();
  const WString description = descriptionarea ? descriptionarea->text() : WString();
  
  finishStoreStateInDb( name, description, Dbo::ptr<UserState>(), otherFiles );
    
  //close window
  AuxWindow::deleteAuxWindow(window);
}//stateSaveAsFinish()


void InterSpec::saveStateAtForegroundChange( const bool doAsync, const long long int keepStateId )
{
  const bool saveState = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", this );
  if( !saveState || !m_dataMeasurement )
  {
    syncAllToolStateToForegroundSpecMeas();

    return;
  }//if( !saveState || !m_dataMeasurement )
  
  Wt::log( "info" ) << "Auto-saving state for foreground change for file: '" << m_dataMeasurement->filename() << "'.";

  // TODO: possibly check file size, and if we dont have a hope of saving to DB, i.e.,
  //        if( m_dataMeasurement->memmorysize() > UserFileInDb::sm_maxFileSizeBytes )
  //          return;
  
  const chrono::minutes offset = wApp->environment().timeZoneOffset();
  WString desc = "Working Point";
  const auto now = chrono::system_clock::now() + offset;
  WString name = SpecUtils::to_common_string( chrono::time_point_cast<chrono::microseconds>(now), true ); //"9-Sep-2014 15:02:15"
  
  try
  {
    const Wt::Dbo::ptr<UserState> parentState = connectedUserState();
    
    // If we are connected to a user-saved state in the database, we'll save a
    //  `kUserStateAutoSavedWork` state, otherwise, we'll save just the files to the database
    if( parentState )
    {
      // Make sure tool states that only exist in the GUI (Act/Shield fit, Rel. Eff.) are in the
      //  `SpecMeas`, so changes to them count as unsaved work.  These only mark the file as modified if
      //  something actually changed.  (LLM history is synced when saving, but as its sync always marks
      //  the file as modified, it isnt done here.)
      saveShieldingSourceModelToForegroundSpecMeas();
#if( USE_REL_ACT_TOOL )
      saveRelActManualStateToForegroundSpecMeas();
      saveRelActAutoStateToForegroundSpecMeas();
#endif
      
      // The states other files that are open; work on them (e.g., while they were the foreground) is
      //  saved with the state too.  (A file that was removed from memory, and read back in, no longer
      //  knows it was modified - but its changes are saved whenever the foreground changes.)
      const vector<std::shared_ptr<SpectraFileHeader>> members = stateMemberFiles( parentState.id() );
      bool memberModified = false;
      for( const std::shared_ptr<SpectraFileHeader> &header : members )
      {
        const std::shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
        memberModified = memberModified || (meas && meas->modified());
      }
      
      // The displayed background and secondary are saved with the state too
      for( const std::shared_ptr<SpecMeas> &meas : { m_backgroundMeasurement, m_secondDataMeasurement } )
        memberModified = memberModified || (meas && meas->modified());
      
      // We will only save a state if the foreground file (or other files of the state) has been modified
      //  since it was stored, or last auto-saved; we wont remove any previous auto-saved work, until we
      //  have saved newer work.
      if( m_dataMeasurement->modified() || memberModified )
      {
        vector<Dbo::ptr<UserState>> prevAutoSaved;
        {//begin interaction with database
          DataBaseUtils::DbTransaction transaction( *m_sql );
          Dbo::collection<Dbo::ptr<UserState>> prevAutoSavedQuery = m_sql->session()->find<UserState>()
            .where( "SnapshotTagParent_id = ? AND StateType = ?" )
            .bind( parentState.id() )
            .bind( int(UserState::UserStateType::kUserStateAutoSavedWork) );
          for( auto iter = prevAutoSavedQuery.begin(); iter != prevAutoSavedQuery.end(); ++iter )
          {
            if( iter->id() != keepStateId )
              prevAutoSaved.push_back( *iter );
          }
          transaction.commit();
        }//end interaction with database
        
        std::unique_ptr<UserState> state = std::make_unique<UserState>();
        state->user = m_user;
        state->stateType = UserState::kUserStateAutoSavedWork;
        state->creationTime = WDateTime::currentDateTime();
        state->name = name;
        state->description = desc;
        state->snapshotTagParent = parentState;
        
        // Added to the database by `saveStateToDb`, only if saving succeeds (otherwise throws).  An other
        //  file too large for the database is left out, rather than keeping all the work from being saved.
        Wt::Dbo::ptr<UserState> dbstate( std::move(state) );
        const vector<std::shared_ptr<SpecMeas>> savedMembers = saveStateToDb( dbstate, members, true );
        
        // The current work is now saved in the database (as the auto-saved work of the connected
        //  state), so mark the files as unmodified, so we wont save the same work again (e.g., when the
        //  files are removed from memory, or at the end of the session).
        for( const std::shared_ptr<SpecMeas> &meas : { m_dataMeasurement, m_backgroundMeasurement, m_secondDataMeasurement } )
        {
          if( meas )
            meas->reset_modified();
        }
        for( const std::shared_ptr<SpecMeas> &meas : savedMembers )
          meas->reset_modified();
        
        // Now that newer work is saved, remove the previous auto-saved work; a failure here just
        //  leaves the older work in the database.
        try
        {
          DataBaseUtils::DbTransaction transaction( *m_sql );
          for( const Dbo::ptr<UserState> &prev : prevAutoSaved )
            UserState::removeFromDatabase( prev, *m_sql );
          transaction.commit();
        }catch( std::exception &e )
        {
          Wt::log("error") << "saveStateAtForegroundChange(): error removing previous auto-saved work: " << e.what();
        }
        
        Wt::log("debug") << "saveStateAtForegroundChange(): Saved kUserStateAutoSavedWork"
        " state to database";
      }else
      {
        Wt::log("debug") << "saveStateAtForegroundChange(): not saving kUserStateAutoSavedWork"
        " state to database, since there are no changes since last user save.";
      }//if( we have done work we might want to save )
    }else
    {
      syncAllToolStateToForegroundSpecMeas();
      
      // Get foreground/background/secondary files, and update them to the database..
      SpectraFileModel *filemodel = m_fileManager->model();
      shared_ptr<SpectraFileHeader> forehdr, backhdr, secohdr;
      
      forehdr = filemodel->fileHeader( m_dataMeasurement );
      if( m_backgroundMeasurement != m_dataMeasurement )
        backhdr = filemodel->fileHeader( m_backgroundMeasurement );
      if( (m_secondDataMeasurement != m_backgroundMeasurement)
         && (m_secondDataMeasurement != m_dataMeasurement) )
        secohdr = filemodel->fileHeader( m_secondDataMeasurement );
      
      auto save_to_db = [doAsync]( std::weak_ptr<SpectraFileHeader> wk_ptr, std::shared_ptr<SpecMeas> meas ){
        auto call_save = [wk_ptr, meas](){
          shared_ptr<SpectraFileHeader> hdr = wk_ptr.lock();
          
          if( !hdr )
          {
            cerr << "SpectraFileHeader no longer in memory - not writing to DB." << endl;
            return;
          }
          
          try
          {
            hdr->saveToDatabase( meas );
          }catch( FileToLargeForDbException &e )
          {
            // Expected problem - dont give an error message
          }catch( std::exception &e )
          {
            Wt::log("error") << "InterSpec::saveStateAtForegroundChange() async error: " << e.what();
          }
        };//call_save lambda
        
        assert( wk_ptr.lock() );
        if( doAsync )
        {
          WServer::instance()->schedule( std::chrono::milliseconds(25), wApp->sessionId(), call_save, [](){
            cerr << "Failed to save spectrum to DB in worker (session dead?)." << endl;
            assert( 0 );
          } );
        }else
        {
          call_save();
        }
      };//save_to_db lambda
      
      // If we load a spectrum file, and get the dialog that lets us pick back up from a
      //  previous working of the file, and we do, `forehdr` may be nullptr, because
      //  #SpectraFileHeader::setDbEntry has not been called for the original file yet
      if( forehdr )
        save_to_db( forehdr, m_dataMeasurement );
      
      if( backhdr )
        save_to_db( backhdr, m_backgroundMeasurement );
      
      if( secohdr )
        save_to_db( secohdr, m_secondDataMeasurement );
      
      Wt::log("debug") << "saveStateAtForegroundChange(): Instead kUserStateAutoSavedWork state,"
      " saved spectrum files to database since not in a user save-state.";
    }//if( parentState ) / else
  }catch( FileToLargeForDbException &e )
  {
    // Expected problem (e.g., a file too large to store) - dont give an error message
    //  (`saveStateToDb` has already discarded its changes)
    Wt::log("info") << "InterSpec::saveStateAtForegroundChange() Not saving state: " << e.what();
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpec::saveStateAtForegroundChange() error: " << e.what();
  }
}//void saveStateAtForegroundChange()


void InterSpec::saveStateForEndOfSession()
{
  const bool saveState = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", this );
  Wt::log( "info" ) << "Will auto-save state for session-id: '" << wApp->sessionId() << "' at end of session.";

  const chrono::minutes offset = wApp->environment().timeZoneOffset();
  WString desc = "End of Session";
  const auto now = chrono::system_clock::now() + offset;
  WString name = SpecUtils::to_common_string( chrono::time_point_cast<chrono::microseconds>(now), true ); //"9-Sep-2014 15:02:15"
  
  
  // Remove existing end-of-session state
  try
  {
    DataBaseUtils::DbTransaction transaction( *m_sql );
    Dbo::collection<Dbo::ptr<UserState>> prevEosStates = m_sql->session()->find<UserState>()
      .where( "InterSpecUser_id = ? AND StateType = ?" )
      .bind( m_user.id() )
      .bind( int(UserState::kEndOfSessionTemp) );
    
    try
    {
      for( auto iter = prevEosStates.begin(); iter != prevEosStates.end(); ++iter )
        UserState::removeFromDatabase( *iter, *m_sql );
    }catch( std::exception &e )
    {
      Wt::log("error") << "InterSpec::saveStateForEndOfSession() error removing last state: " << e.what();
    }
    
    transaction.commit();
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpec::saveStateForEndOfSession() error getting last state: " << e.what();
    return;
  }
  
  // I we dont want to save states, or there is no foreground - nothing more to do here
  if( !saveState || !m_dataMeasurement )
    return;
  
  try
  {
    // Check if we are connected with a user-saved database state
    const Wt::Dbo::ptr<UserState> parentState = connectedUserState();
    
    std::unique_ptr<UserState> state = std::make_unique<UserState>();
    state->user = m_user;
    state->stateType = UserState::kEndOfSessionTemp;
    state->creationTime = WDateTime::currentDateTime();
    state->name = name;
    state->description = desc;
    state->snapshotTagParent = parentState;
    
    // Added to the database by `saveStateToDb`, only if saving succeeds (otherwise throws).  When connected
    //  to a state, its other open files are saved too (so resuming the session brings them back).
    const vector<std::shared_ptr<SpectraFileHeader>> members = parentState ? stateMemberFiles( parentState.id() )
                                                     : vector<std::shared_ptr<SpectraFileHeader>>{};
    Wt::Dbo::ptr<UserState> dbstate( std::move(state) );
    saveStateToDb( dbstate, members, true );

    Wt::log("debug") << "Saved end of session app state to database";
  }catch( std::exception &e )
  {
    Wt::log("error") << "InterSpec::saveStateForEndOfSession() error: " << e.what();
  }
}//void saveStateForEndOfSession()
#endif //#if( USE_DB_TO_STORE_SPECTRA )


#if( USE_DB_TO_STORE_SPECTRA && INCLUDE_ANALYSIS_TEST_SUITE )
void InterSpec::startStateTester()
{
  AuxWindow::make<SpectrumViewerTesterWindow>( this );
}//void startStateTester()
#endif  //#if( INCLUDE_ANALYSIS_TEST_SUITE )




void InterSpec::addFileMenu( WWidget *parent, const bool isAppTitlebar )
{
  if( m_fileMenuPopup )
    return;

  const bool mobile = isMobile();
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  
  PopupDivMenu *parentMenu = dynamic_cast<PopupDivMenu *>( parent );
  WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>( parent );
  if( !parentMenu && !menuDiv )
    throw runtime_error( "InterSpec::addFileMenu(): parent passed in must"
                         " be a PopupDivMenu  or WContainerWidget" );

  WString menuname = WString::tr( mobile ? "app-menu-spectra" : (isAppTitlebar ? "app-menu-file" : "interspec") );
  
  if( menuDiv )
  {
    WPushButton *button = menuDiv->addNew<WPushButton>( menuname );
    button->addStyleClass( "MenuLabel" );
    m_fileMenuPopup = makeAppLevelMenu( button );
  }else
  {
    m_fileMenuPopup = parentMenu->addPopupMenuItem( menuname );
  }//if( menuDiv ) / else

#if( ELECTRON_NATIVE_APP_MENU )
  //This menu *is* the application menu; the main process appends the Services/Hide/Quit block.
  m_fileMenuPopup->setNativeMenuRole( "app" );
#endif

  PopupDivMenuItem *item = (PopupDivMenuItem *)0;
  
#if( BUILD_AS_OSX_APP || ELECTRON_NATIVE_APP_MENU )
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-about") );
    item->triggered().connect( this, &InterSpec::showLicenseAndDisclaimersWindow );
    m_fileMenuPopup->addSeparator();  //doesnt seem to be showing up for some reason... owe well.
  }//if( InterSpecApp::isPrimaryWindowInstance() )
#endif
  
  
#if( USE_DB_TO_STORE_SPECTRA )
  if( m_fileManager )
  {
    if( mobile )
    {
      item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-open") );
#if( ANDROID )
      item->triggered().connect( this, [this](){
        doJavaScript( "window.interspecJava.startBrowseToOpenFile();" );
      } );
#else
      item->triggered().connect( this, [this](){ m_fileManager->startQuickUpload(); } );
#endif

      item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-loaded-spec") );
      item->triggered().connect( this, &InterSpec::showCompactFileManagerWindow );
    }//if( mobile )
    
    
    item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-manager"), "InterSpec_resources/images/file_manager_small.png" );
    HelpSystem::attachToolTipOn(item, WString::tr("app-mi-tt-file-manager"), showToolTips );
    
    item->triggered().connect( m_fileManager.get(), &SpecMeasManager::startSpectrumManager );
    
    m_fileMenuPopup->addSeparator();
    
    // --- new save menu ---
    m_saveState = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-store") );
    m_saveState->setNativeAccelerator( "CmdOrCtrl+S" );
    m_saveState->triggered().connect( this, [this](){ stateSave(); } );
    HelpSystem::attachToolTipOn(m_saveState, WString::tr("app-mi-tt-file-store"), showToolTips );
    
    
    // --- new save as menu ---
    m_saveStateAs = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-store-as") );
    m_saveStateAs->triggered().connect( this, [this](){ stateSaveAs(); } );
    HelpSystem::attachToolTipOn(m_saveStateAs, WString::tr("app-mi-tt-file-store-as"), showToolTips );
    m_saveStateAs->setDisabled( true );
    
    // --- new save tag menu ---
    m_createTag = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-tag"), "InterSpec_resources/images/stop_time_small.png");
    m_createTag->triggered().connect( this, [this](){ stateSaveTag(); } );
    
    HelpSystem::attachToolTipOn(m_createTag, WString::tr("app-mi-tt-file-tag"), showToolTips );
    
#if( PERFORM_DEVELOPER_CHECKS || !defined(NDEBUG) )
    // During development the app often gets killed by the IDE, before the state can
    //  be updated - lets add in a way to trigger updating the on-load app state
    item = m_fileMenuPopup->addMenuItem( "Store EoS" );
    HelpSystem::attachToolTipOn(item,
      "For development purposes - Stores current state as your end of session state, "
      "for loading on next launch.", showToolTips );
    item->triggered().connect( this, &InterSpec::saveStateForEndOfSession );
#endif
    
    m_fileMenuPopup->addSeparator();
    
    item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-prev") , "InterSpec_resources/images/db_small.png");
    item->triggered().connect( m_fileManager.get(), &SpecMeasManager::browsePrevSpectraAndStatesDb );
    HelpSystem::attachToolTipOn(item, WString::tr("app-mi-tt-file-prev"), showToolTips );
    
    m_fileMenuPopup->addSeparator();
  }//if( m_fileManager )
#endif  //USE_DB_TO_STORE_SPECTRA


  item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-clear") );
  item->triggered().connect( this, &InterSpec::startClearSession );
  HelpSystem::attachToolTipOn(item, WString::tr("app-mi-tt-file-clear"), showToolTips );
  m_fileMenuPopup->addSeparator();
  
  PopupDivMenu *subPopup = nullptr;
  subPopup = m_fileMenuPopup->addPopupMenuItem( WString::tr("app-mi-samples") );
  
  const string docroot = wApp->docRoot();
  
  item = subPopup->addMenuItem( WString::tr("app-mi-samples-ba133") );
  {
    const string path = SpecUtils::append_path( docroot, "example_spectra/ba133_source_640s_20100317.n42" );
    item->triggered().connect( this, [this, path](){ m_fileManager->loadFromFileSystem( path, SpecUtils::SpectrumType::Foreground, SpecUtils::ParserType::N42_2006 ); } );
  }
  if( mobile )
    item = subPopup->addMenuItem( WString::tr("app-mi-samples-passthrough-mobile") );
  else
    item = subPopup->addMenuItem( WString::tr("app-mi-samples-passthrough") );
  {
    const string path = SpecUtils::append_path( docroot, "example_spectra/passthrough.n42" );
    item->triggered().connect( this, [this, path](){ m_fileManager->loadFromFileSystem( path, SpecUtils::SpectrumType::Foreground, SpecUtils::ParserType::N42_2006 ); } );
  }

  item = subPopup->addMenuItem( WString::tr("app-mi-samples-background") );
  {
    const string path = SpecUtils::append_path( docroot, "example_spectra/background_20100317.n42" );
    item->triggered().connect( this, [this, path](){ m_fileManager->loadFromFileSystem( path, SpecUtils::SpectrumType::Background, SpecUtils::ParserType::N42_2006 ); } );
  }

  item = subPopup->addMenuItem( WString::tr("app-mi-samples-reference") );
  item->triggered().connect( this, [](){ RefSpectraDialog::createDialog( RefSpectraInitialBehaviour::LastUserSelectedSpectra, SpecUtils::SpectrumType::Foreground ); } );
  
  
  if( !mobile )
  { 
    item = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-file-open") );
    item->setNativeAccelerator( "CmdOrCtrl+O" );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-file-open"), showToolTips );
    
#if( ANDROID )
    item->triggered().connect( this, [this](){
      doJavaScript( "window.interspecJava.startBrowseToOpenFile();" );
    } );
#else
    item->triggered().connect( this, [this](){ m_fileManager->startQuickUpload(); } );
#endif
  }//if( !mobile )
  
  m_exportSpecFileMenu = m_fileMenuPopup->addMenuItem( WString::tr("app-mi-export-file") );
  m_exportSpecFileMenu->setNativeAccelerator( "CmdOrCtrl+E" );
  m_exportSpecFileMenu->triggered().connect( this, [this](){ createExportSpectrumFileDialog(); } );
  m_exportSpecFileMenu->disable();

#if( USE_DB_TO_STORE_SPECTRA )
  assert( !m_fileManager || m_saveStateAs );
  assert( !m_fileManager || m_saveState );
#endif //#if( USE_DB_TO_STORE_SPECTRA )
  
  
#if( INCLUDE_ANALYSIS_TEST_SUITE )
  m_fileMenuPopup->addSeparator();
  PopupDivMenu* testing = m_fileMenuPopup->addPopupMenuItem( "Testing" , "InterSpec_resources/images/testing.png");
  item = testing->addMenuItem( "Store App Test State..." );
  item->triggered().connect( this, [this](){ startStoreTestState(); } );
  HelpSystem::attachToolTipOn(item,"Stores app state as part of the automated test suite", showToolTips );
  
  item = testing->addMenuItem( "Load N42 Test State..." );
  item->triggered().connect( this, [this](){ startN42TestStates(); } );
  HelpSystem::attachToolTipOn(item, "Loads a InterSpec specific variant of a "
                                    "2012 N42 file that contains Foreground, "
                                    "Background, User Settings, and Shielding/"
                                    "Source model.", showToolTips );
  
  item = testing->addMenuItem( "Show Testing Widget..." );
  item->triggered().connect( this, [this](){ startStateTester(); } );
#endif //#if( INCLUDE_ANALYSIS_TEST_SUITE )


#if( USE_OSX_NATIVE_MENU )
    //Add a separtor before Quit InterSpec
    m_fileMenuPopup->addSeparator();
#endif

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
//When the native menu bar has an application menu, Quit lives there instead of File->Exit.
#if( BUILD_AS_ELECTRON_APP && !ELECTRON_NATIVE_APP_MENU )
  m_fileMenuPopup->addSeparator();
  PopupDivMenuItem *exitItem = m_fileMenuPopup->addMenuItem( WString::tr("Exit") );
  exitItem->triggered().connect( this, []{
    ElectronUtils::send_nodejs_message( "CloseWindow", "" );
  } );
#elif(BUILD_AS_WX_WIDGETS_APP)
    m_fileMenuPopup->addSeparator();
    PopupDivMenuItem* exitItem = m_fileMenuPopup->addMenuItem( WString::tr("Exit") );
    exitItem->triggered().connect( this, [] {
      wApp->doJavaScript("window.wx.postMessage('CloseWindow');");
    } );
#endif
  }//if( InterSpecApp::isPrimaryWindowInstance() )
#endif //  || BUILD_AS_WX_WIDGETS_APP
}//void addFileMenu( WContainerWidget *menuDiv, bool show_examples )


void InterSpec::addEditMenu( Wt::WWidget *parent )
{
  PopupDivMenu *parentMenu = dynamic_cast<PopupDivMenu *>( parent );
  WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>( parent );
  if( !parentMenu && !menuDiv )
    throw runtime_error( "InterSpec::addEditMenu(): parent passed in must"
                         " be a PopupDivMenu or WContainerWidget" );

  const WString menuname = WString::tr( "app-menu-edit" );
  
  if( menuDiv )
  {
    WPushButton *button = menuDiv->addNew<WPushButton>( menuname );
    button->addStyleClass( "MenuLabel" );
    m_editMenuPopup = makeAppLevelMenu( button );
#if( USING_ELECTRON_NATIVE_MENU )
    //The native menu bar supplies the cut/copy/paste items for this menu.
    m_editMenuPopup->setNativeMenuRole( "edit" );
#endif
  }else
  {
    m_editMenuPopup = parentMenu->addPopupMenuItem( menuname );
  }//if( menuDiv ) / else
  
  int menuindex = -1;
  if( m_undo )
  {
#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 0;
#endif
    
    PopupDivMenuItem *undoMenu = m_editMenuPopup->insertMenuItem( menuindex, WString::tr("app-mi-edit-undo"), "", true );
    undoMenu->setNativeAccelerator( "CmdOrCtrl+Z" );
    undoMenu->setDisabled( true );
    undoMenu->triggered().connect( m_undo.get(), &UndoRedoManager::executeUndo );

#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 1;
#endif
    
    PopupDivMenuItem *redoMenu = m_editMenuPopup->insertMenuItem( menuindex, WString::tr("app-mi-edit-redo"), "", true );
    redoMenu->setNativeAccelerator( "Shift+CmdOrCtrl+Z" );
    redoMenu->setDisabled( true );
    redoMenu->triggered().connect( m_undo.get(), &UndoRedoManager::executeRedo );
    
    m_undo->undoMenuDisableUpdate().connect( undoMenu, [undoMenu]( const bool v ){ undoMenu->setDisabled( v ); } );
    m_undo->redoMenuDisableUpdate().connect( redoMenu, [redoMenu]( const bool v ){ redoMenu->setDisabled( v ); } );
    m_undo->undoMenuToolTipUpdate().connect( undoMenu, [undoMenu]( const WString &v ){ undoMenu->setToolTip( v, TextFormat::Plain ); } );
    m_undo->redoMenuToolTipUpdate().connect( redoMenu, [redoMenu]( const WString &v ){ redoMenu->setToolTip( v, TextFormat::Plain ); } );
  }//if( m_undo )
  
#if( !ANDROID )
    // TODO: On Android we dont currently catch the download for these downloads with the content encoded in the URI, so we will just disable these for now there.
  
#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 2;
#endif
  m_editMenuPopup->addSeparatorAt( (m_undo ? menuindex : -1) );

#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 3;
#endif
  
  auto saveitem = m_editMenuPopup->insertMenuItem( (m_undo ? 3 : -1), WString::tr("app-mi-edit-save-png"), "", true );
  saveitem->triggered().connect( this, [this](){ saveChartToImg( true, true ); } );

#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 4;
#endif

  saveitem = m_editMenuPopup->insertMenuItem( (m_undo ? 4 : -1), WString::tr("app-mi-edit-save-svg"), "", true );
  saveitem->triggered().connect( this, [this](){ saveChartToImg( true, false ); } );

  m_saveTimeChartPng = m_editMenuPopup->addMenuItem( WString::tr("app-mi-edit-save-tc-png") );
  m_saveTimeChartPng->triggered().connect( this, [this](){ saveChartToImg( false, true ); } );
  m_saveTimeChartPng->setHidden( true );

  m_saveTimeChartSvg = m_editMenuPopup->addMenuItem( WString::tr("app-mi-edit-save-tc-svg") );
  m_saveTimeChartSvg->triggered().connect( this, [this](){ saveChartToImg( false, false ); } );
  m_saveTimeChartSvg->setHidden( true );
#endif
  
#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 5;
#endif
  m_editMenuPopup->addSeparatorAt( (m_undo ? menuindex : -1) );
  
#if( BUILD_AS_OSX_APP )
  if( InterSpecApp::isPrimaryWindowInstance() )
    menuindex = 6;
#endif
  
  PopupDivMenuItem *uriItem = m_editMenuPopup->insertMenuItem( (m_undo ? menuindex : -1), WString::tr("app-mi-edit-enter-url"), "", true );
  uriItem->triggered().connect( this, [this](){ makeEnterAppUrlWindow(); } );
  
#if( BUILD_AS_OSX_APP )
  // All the macOS native menu stuff (copy/paste/select/etc) will be below our stuff
  if( InterSpecApp::isPrimaryWindowInstance() )
    m_editMenuPopup->addSeparatorAt( (m_undo ? 7 : -1) );
#endif
}//void addEditMenu( Wt::WWidget *menuDiv )


bool InterSpec::toolTabsVisible() const
{
  return m_toolsTabs;
}


#if( InterSpec_PHONE_ROTATE_FOR_TABS )
void InterSpec::toolTabContentHeightChanged( int height )
{
  m_toolsTabsContentHeight = height;
}
#endif


void InterSpec::addToolsTabToMenuItems()
{
  if( !m_toolsMenuPopup )
    return;
  
  if( m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::RefPhotopeaks)] )
    return;
  
  bool showToolTips = false;
  
  try
  {
    showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  }catch(...)
  {
  }
  
  const int index_offest = isMobile() ? 1 : 0;
  
  Wt::WMenuItem *item = nullptr;
  WString tooltip;
  const char *icon = nullptr;
  
  icon = "InterSpec_resources/images/reflines.svg";
  item = m_toolsMenuPopup->insertMenuItem( index_offest + 0, WString::tr(GammaLinesTabTitleKey), icon , true );
  item->triggered().connect( this, [this](){ showGammaLinesWindow(); } );

  tooltip = WString::tr("app-tab-tt-ref-photopeak");
  HelpSystem::attachToolTipOn( item, tooltip, showToolTips );
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::RefPhotopeaks)] = item;
  
  icon = "InterSpec_resources/images/peakmanager.svg";
  item = m_toolsMenuPopup->insertMenuItem( index_offest + 1, WString::tr(PeakInfoTabTitleKey), icon, true );
  item->triggered().connect( this, &InterSpec::showPeakInfoWindow );
  tooltip = WString::tr("app-tab-tt-peak-manager");
  HelpSystem::attachToolTipOn( item, tooltip, showToolTips );
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::PeakManager)] = item;
  
  icon = "InterSpec_resources/images/calibrate.svg";
  item = m_toolsMenuPopup->insertMenuItem( index_offest + 2, WString::tr(CalibrationTabTitleKey), icon, true );
  item->triggered().connect( this, &InterSpec::showEnergyCalWindow );
  tooltip = WString::tr("app-tab-tt-energy-cal");
  HelpSystem::attachToolTipOn( item, tooltip, showToolTips );
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::EnergyCal)] = item;
  
  icon = "InterSpec_resources/images/magnifier_black.svg";
  item = m_toolsMenuPopup->insertMenuItem( index_offest + 3, WString::tr(NuclideSearchTabTitleKey), icon, true );
  item->triggered().connect( this, &InterSpec::showNuclideSearchWindow);
  tooltip = WString::tr("app-tab-tt-nuc-search");
  HelpSystem::attachToolTipOn( item, tooltip, showToolTips );
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::NuclideSearch)] = item;

  icon = "InterSpec_resources/images/auto_peak_search.png";
  item = m_toolsMenuPopup->insertMenuItem( index_offest + 4, WString::tr("app-tab-tt-auto-search"), icon, true );
  item->triggered().connect( this, [this](){ PeakSearchGuiUtils::automated_search_for_peaks( this, true ); } );
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::AutoPeakSearch)] = item;  
  
  item = m_toolsMenuPopup->addSeparatorAt( index_offest + 5 );
  
  m_tabToolsMenuItems[static_cast<int>(ToolTabMenuItems::Seperator)] = item;
}//void addToolsTabToMenuItems()


void InterSpec::removeToolsTabToMenuItems()
{
  if( !m_toolsMenuPopup )
    return;
  
  for( int i = 0; i < static_cast<int>(ToolTabMenuItems::NumItems); ++i )
  {
    if( !m_tabToolsMenuItems[i] )
      continue;
 
    // removeSeperator() removes *and destroys* the item, so the pointer is dangling afterwards -
    //  only the non-separator items still need removeFromParent().
    if( m_tabToolsMenuItems[i]->isSeparator() )
      m_toolsMenuPopup->removeSeperator( m_tabToolsMenuItems[i] );
    else
      m_tabToolsMenuItems[i]->removeFromParent();
    
    m_tabToolsMenuItems[i] = nullptr;
  }
  
}//void removeToolsTabToMenuItems()


void InterSpec::setToolTabsVisible( bool showToolTabs )
{
  if( static_cast<bool>(m_toolsTabs) == showToolTabs )
    return;
  
  unique_ptr<UndoRedoManager::BlockUndoRedoInserts> undo_sentry;
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this, showToolTabs]{ setToolTabsVisible( !showToolTabs ); };
    auto redo = [this, showToolTabs]{ setToolTabsVisible( showToolTabs ); };
    m_undo->addUndoRedoStep( undo, redo, "Toggle show tool tabs" );
    
    undo_sentry = make_unique<UndoRedoManager::BlockUndoRedoInserts>();
  }//if( m_undo )
  
  // If feature marker window, or column in "Reference Photopeak" tab is open, then we will close
  //  this tool.  We will not open it up at the end of this function, because that seems a little
  //  confusing (and also, it causes a JS exception....)
  const bool showingFeatureMarkers = (m_featureMarkersWindow
                || (m_referencePhotopeakLines && m_referencePhotopeakLines->featureMarkerTool()));
  if( showingFeatureMarkers )
    displayFeatureMarkerWindow( false );
  
  m_toolTabsVisibleItems[0]->setHidden( showToolTabs );
  m_toolTabsVisibleItems[1]->setHidden( !showToolTabs );
  
  if( showToolTabs )
    removeToolsTabToMenuItems();
  else
    addToolsTabToMenuItems();

  string refNucXmlState;
  if( m_referencePhotopeakLines
      && ((m_referencePhotopeakLines->currentlyShowingNuclide().m_validity == ReferenceLineInfo::InputValidity::Valid)
           || m_referencePhotopeakLines->persistedNuclides().size()) )
  {
    m_referencePhotopeakLines->serialize( refNucXmlState );
  }
  
  const int layoutVertSpacing = isMobile() ? 10 : 5;

#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    const bool phone = isPhone();
#endif

#if( USE_LLM_INTERFACE )
  // The LLM side panel is part of m_layout, which is about to be replaced; hold onto the panel until
  //  the new layout is ready.
  std::unique_ptr<WWidget> llmSidePanel;
  if( m_llmSidePanel )
  {
    llmSidePanel = m_layout->removeWidget( m_llmSidePanel.get() );
    assert( llmSidePanel );
  }
#endif

  if( showToolTabs )
  { //We are showing the tool tabs
    if( m_menuDiv )
      m_layout->removeWidget( m_menuDiv ).release();

    m_layout->removeWidget( m_charts ).release();
    // No need to call clear() - setLayout(unique_ptr) below will destroy the old layout

    //We have to completely replace m_layout or else the vertical spacing
    //  changes wont quite trigger.  In Wt4, setLayout(unique_ptr) handles cleanup of old layout.
    m_layout = setLayout( std::make_unique<WGridLayout>() );
    m_layout->setContentsMargins( 0, 0, 0, 0 );
    m_layout->setHorizontalSpacing( 0 );
    
    const bool wasShowingPeakManager = !!m_peakInfoWindow;
    handlePeakInfoClose();
    closeGammaLinesWindow();
    
    if( m_energyCalWindow )
    {
      addChild( m_energyCalWindow->stretcher()->removeWidget( m_energyCalTool.get() ) );
      AuxWindow::deleteAuxWindow( m_energyCalWindow.get() );
      assert( !m_energyCalWindow );
    }//if( m_energyCalWindow )
    
    m_toolsTabs = new WTabWidget();
    m_toolsTabs->addStyleClass( "ToolsTabs" );
    
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    const CompactFileManager::DisplayMode cfmDispMode = phone ? CompactFileManager::Tabbed : CompactFileManager::LeftToRight;
    CompactFileManager *compact = new CompactFileManager( m_fileManager.get(), this, cfmDispMode );
    WString tabTitle = phone ? WString() : WString::tr(FileTabTitleKey);
    WMenuItem *fileTab = m_toolsTabs->addTab( std::unique_ptr<WWidget>(compact), tabTitle, TabLoadPolicy );
    if( phone )
      fileTab->setIcon( "InterSpec_resources/images/spec_files.svg" );
#else
    CompactFileManager *compact = new CompactFileManager( m_fileManager.get(), this, CompactFileManager::LeftToRight );
    m_toolsTabs->addTab( std::unique_ptr<WWidget>(compact), WString::tr(FileTabTitleKey), TabLoadPolicy );
#endif
    
    m_spectrum->yAxisScaled().connect( compact, [compact]( const double a1, const double a2,
                                                  const SpecUtils::SpectrumType a3 ){
      compact->handleSpectrumScale( a1, a2, a3 );
    } );
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    m_peakInfoDisplay->setNarrowPhoneLayout( phone );
    tabTitle = phone ? WString() : WString::tr(PeakInfoTabTitleKey);
    WMenuItem *peakManTab = m_toolsTabs->addTab( removeChild( m_peakInfoDisplay.get() ), tabTitle, TabLoadPolicy );
    if( phone )
      peakManTab->setIcon( "InterSpec_resources/images/peakmanager.svg" ); //
#else
    m_toolsTabs->addTab( removeChild( m_peakInfoDisplay.get() ), WString::tr(PeakInfoTabTitleKey), TabLoadPolicy );
#endif
//    WString tooltip = WString::tr("app-tab-tt-peak-manager");
//    HelpSystem::attachToolTipOn( peakManTab, tooltip, showToolTips );
    
    if( m_referencePhotopeakLines )
    {
      m_referencePhotopeakLines->clearAllLines();
      assert( m_referencePhotopeakLines->parent() );
      m_referencePhotopeakLines->removeFromParent();
      assert( !m_referencePhotopeakLines );
    }

    if( m_referencePhotopeakLinesWindow )
      AuxWindow::deleteAuxWindow( m_referencePhotopeakLinesWindow.get() );
    assert( !m_referencePhotopeakLinesWindow );

    std::unique_ptr<ReferencePhotopeakDisplay> refLines
      = std::make_unique<ReferencePhotopeakDisplay>( m_spectrum, this );
    m_referencePhotopeakLines = refLines.get();
    setReferenceLineColors( nullptr );

    m_externalRidResultsRecieved.connect( this, [this]( std::shared_ptr<const ExternalRidResults> v ){
      if( m_referencePhotopeakLines )
        m_referencePhotopeakLines->setExternalRidResults( v );
    } );

    //PreLoading is necessary on the m_referencePhotopeakLines widget, so that the
    //  "Isotope Search" widget will work properly when a nuclide is clicked
    //  on to display its photpeaks
    //XXX In Wt 3.3.4 at least, the contents of m_referencePhotopeakLines
    //  are not actually loaded to the client until the tab is clicked, and I
    //  cant seem to get this to actually happen.
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    m_referencePhotopeakLines->setNarrowPhoneLayout( phone );
    tabTitle = phone ? WString(): WString::tr(GammaLinesTabTitleKey);
    WMenuItem *refPhotoTab = m_toolsTabs->addTab( std::move(refLines), tabTitle, TabLoadPolicy );
    if( phone )
      refPhotoTab->setIcon( "InterSpec_resources/images/reflines.svg" );
#else
    m_toolsTabs->addTab( std::move(refLines), WString::tr(GammaLinesTabTitleKey), TabLoadPolicy );
#endif
//   WString tooltip = WString::tr("app-tab-tt-ref-photopeak");
//      HelpSystem::attachToolTipOn( refPhotoTab, tooltip, showToolTips );
      
    m_toolsTabs->currentChanged().connect( this, &InterSpec::handleToolTabChanged );
    
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    if( phone )
      m_energyCalTool->setTallLayout();
    else
      m_energyCalTool->setWideLayout();
      
    tabTitle = phone ? WString() : WString::tr(CalibrationTabTitleKey);
    WMenuItem *energyCalTab = m_toolsTabs->addTab( removeChild( m_energyCalTool.get() ), tabTitle, TabLoadPolicy );
    if( phone )
      energyCalTab->setIcon( "InterSpec_resources/images/calibrate.svg" );
#else
    m_energyCalTool->setWideLayout();
    m_toolsTabs->addTab( removeChild( m_energyCalTool.get() ), WString::tr(CalibrationTabTitleKey), TabLoadPolicy );
#endif
    
//  WString tooltip = WString::tr("app-tab-tt-energy-cal");
//  HelpSystem::attachToolTipOn( energyCalTab, tooltip, showToolTips );
    
    m_toolsLayout = new WGridLayout();
    m_toolsLayout->setContentsMargins( 0, 0, 0, 0 );
    m_toolsLayout->setVerticalSpacing( 0 );
    m_toolsLayout->setHorizontalSpacing( 0 );
    m_toolsLayout->addWidget( std::unique_ptr<WWidget>(m_toolsTabs), 0, 0 );

    int row = 0;
    if( m_menuDiv )
      m_layout->addWidget( std::unique_ptr<WWidget>(m_menuDiv), row++, 0 );

    m_layout->addWidget( std::unique_ptr<WWidget>(m_charts), row, 0 );
    m_layout->setRowResizable( row, true );
    m_layout->setRowStretch( row, 1 );
    
    m_layout->setVerticalSpacing( layoutVertSpacing );
    if( m_menuDiv && !m_menuDiv->isHidden() )  //get rid of a small amount of space between the menu bar and the chart
      m_charts->setMargin( -layoutVertSpacing, Wt::Side::Top );
    
#if( OPTIMIZE_D3TimeChart_HIDDEN_LOAD )
    // With out this next line the time chart wont show if we hide tool tabs, and then show
    //  them again.  I think it has something to do with the timechart div getting taken out
    //  of the DOM, and references lost.  Maybe.
    m_timeSeries->refreshJs();
#endif

    //Without using the wrapper below, the tabs widget will change height, even
    //  if it is explicitly set, when different tabs are clicked (unless a
    //  manual resize is performed by the user first)
    //m_layout->addLayout( toolsLayout,   ++row, 0 );
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    WContainerWidget *toolsWrapper = new ToolTabContentWrapper( this );
    toolsWrapper->setLayout( std::unique_ptr<WLayout>(m_toolsLayout) );
    if( (m_toolsTabsContentHeight <= 100)  //No height set yet (e.g., app is just loading), or user made way to small
       || (m_renderedHeight < 100)         //App is loading
       || ((m_renderedHeight > 0) && (m_toolsTabsContentHeight > (m_renderedHeight/2))) ) //No more than half the screen
    {
      if( phone )
      {
        m_toolsTabsContentHeight = 280;
        if( m_renderedHeight > 100 )
          m_toolsTabsContentHeight = std::max( 245, std::min( m_toolsTabsContentHeight, m_renderedHeight/2 ) );
        else
          m_toolsTabsContentHeight = std::max( 245, std::min( m_toolsTabsContentHeight, wApp->environment().screenHeight()/2 ) );
      }else
      {
        m_toolsTabsContentHeight = 245;
      }
    }
    toolsWrapper->setHeight( m_toolsTabsContentHeight );
#else
    WContainerWidget *toolsWrapper = new WContainerWidget();
    toolsWrapper->setHeight( 245 );
#endif
    
    m_layout->addWidget( std::unique_ptr<WWidget>(toolsWrapper), ++row, 0 );
    m_layout->setRowStretch( row, 0 );

#if( USE_LLM_INTERFACE )
    if( llmSidePanel )
      addLlmSidePanelToLayout( std::move(llmSidePanel) );
#endif

    std::unique_ptr<WWidget> nuclide_search_widget;
    if( m_nuclideSearchWindow )
    {
      m_nuclideSearch->clearSearchEnergiesOnClient();
      nuclide_search_widget = m_nuclideSearchWindow->stretcher()->removeWidget( m_nuclideSearch.get() );
      AuxWindow::deleteAuxWindow( m_nuclideSearchWindow.get() );
      assert( !m_nuclideSearchWindow );
    }//if( m_nuclideSearchWindow )

    if( !nuclide_search_widget )
      nuclide_search_widget = removeChild( m_nuclideSearch.get() );
    assert( nuclide_search_widget );

    assert( !m_nuclideSearchContainer );

    m_nuclideSearchContainer = new WContainerWidget();
    WGridLayout *isoSearchLayout = m_nuclideSearchContainer->setLayout( std::make_unique<WGridLayout>() );
    isoSearchLayout->setContentsMargins( 0, 0, 0, 0 );
    isoSearchLayout->addWidget( std::move(nuclide_search_widget), 0, 0 );
    m_nuclideSearchContainer->setMargin( 0 );
    m_nuclideSearchContainer->setPadding( 0 );
    isoSearchLayout->setRowStretch( 0, 1 );
    isoSearchLayout->setColumnStretch( 0, 1 );
    
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    m_nuclideSearch->setNarrowPhoneLayout( phone );
    tabTitle = phone ? WString() : WString::tr(NuclideSearchTabTitleKey);
    WMenuItem *nuclideTab = m_toolsTabs->addTab( std::unique_ptr<WWidget>(m_nuclideSearchContainer), tabTitle, TabLoadPolicy );
    if( phone )
      nuclideTab->setIcon( "InterSpec_resources/images/magnifier_black.svg" );
#else
    m_toolsTabs->addTab( std::unique_ptr<WWidget>(m_nuclideSearchContainer), WString::tr(NuclideSearchTabTitleKey), TabLoadPolicy );
#endif
//  WString tooltip = WString::tr("app-tab-tt-nuc-search");
//  HelpSystem::attachToolTipOn( nuclideTab, tooltip, showToolTips );
    
#if( USE_TERMINAL_WIDGET || USE_REL_ACT_TOOL || USE_LLM_INTERFACE )
    // Handle when the user closes the tab for the Math/Command terminal, the Manual Relative
    //  Activity tool, or the LLM Assistant
    m_toolsTabs->tabClosed().connect( this, [this]( const int a1 ){ handleToolTabClosed( a1 ); } );
#endif

#if( USE_TERMINAL_WIDGET )
    // If terminal was open before hiding tabs, re-add it to the new tab widget.
    //  When tabs are hidden m_terminal lives in m_terminalWindow's stretcher; take it back.
    if( m_terminal )
    {
      std::unique_ptr<WWidget> terminal_widget;
      if( m_terminalWindow )
      {
        terminal_widget = m_terminalWindow->stretcher()->removeWidget( m_terminal.get() );
        AuxWindow::deleteAuxWindow( m_terminalWindow.get() );
      }else
      {
        terminal_widget = removeChild( m_terminal.get() );
      }
      assert( terminal_widget );
      WMenuItem *termTab = m_toolsTabs->addTab( std::move(terminal_widget),
                                                 WString::tr(TerminalTabTitleKey), TabLoadPolicy );
      termTab->setCloseable( true );
    }
#endif
    
#if( USE_LLM_INTERFACE )
    // If the assistant was showing in its own window (no tab strip), dock it back into the strip;
    //  except on phones, where the tab strip is too short for a conversation, so it stays a
    //  full-screen window - but if the phone was rotated to portrait with the assistant docked
    //  beside the charts, it stays docked, now in the tab strip.  On desktop, the side panel stays.
    const bool llmMovedFromSidePanel = (m_llmTool && isPhone() && m_llmSidePanel);
    if( llmMovedFromSidePanel || (m_llmTool && !isPhone() && m_llmToolWindow) )
      addLlmToolTab( detachLlmTool(), llmMovedFromSidePanel );
#endif

#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    // If `m_currentToolsTab` is for `m_peakInfoDisplay`, and the floating peak info display
    //  window was showing when the user toggled to show tool tabs, then we get an exception:
    //    "Uncaught exception in event loop: 'WContainerWidget: error parsing: undefined'."
    //  Just switching to a different tab seems to fix this.  I dont really know why it happens.
    if( wasShowingPeakManager && (m_currentToolsTab == m_toolsTabs->indexOf(m_peakInfoDisplay.get())) )
      m_currentToolsTab = m_toolsTabs->indexOf(m_referencePhotopeakLines.get());
       
    if( (m_currentToolsTab >= 0) && (m_currentToolsTab < m_toolsTabs->count()) )
    {
      m_toolsTabs->setCurrentIndex( m_currentToolsTab );
    }else
    {
      //These next `setCurrentWidget(...)` lines will cause `handleToolTabChanged(...)` to be called
      if( phone || wasShowingPeakManager )
        m_toolsTabs->setCurrentWidget( m_referencePhotopeakLines.get() );
      else
        m_toolsTabs->setCurrentWidget( m_peakInfoDisplay.get() );
    }
#else
    //Make sure the current tab is the peak info display
    m_toolsTabs->setCurrentWidget( m_peakInfoDisplay.get() );
#endif

#if( USE_LLM_INTERFACE )
    // The user was just using the assistant, so keep it showing.
    if( llmMovedFromSidePanel && m_llmTool )
      m_toolsTabs->setCurrentWidget( m_llmTool.get() );
#endif

    if( m_referencePhotopeakLines && refNucXmlState.size() )
      m_referencePhotopeakLines->deSerialize( refNucXmlState );
  }else
  {
    //We are hiding the tool tabs
    m_layout->removeWidget( m_charts ).release();

    if( m_menuDiv )
      m_layout->removeWidget( m_menuDiv ).release();

    addChild( safeRemoveTab( m_toolsTabs, m_peakInfoDisplay.get(), false ) );
    addChild( safeRemoveTab( m_toolsTabs, m_energyCalTool.get(), false ) );

#if( USE_REL_ACT_TOOL )
    // Dont call handleRelActManualClose/handleRelActAutoClose during hide path — the Wt4
    //  removeTab bug causes use-after-free if we try to delete tab contents here. Instead,
    //  just re-enable menu items and let WTabWidget destruction clean up the widgets.
    if( m_relActManualGui )
    {
      if( !m_relActManualWindow && m_toolsTabs->indexOf(m_energyCalTool.get()) >= 0 )
        addChild( safeRemoveTab( m_toolsTabs, m_energyCalTool.get(), false ) );
      if( m_relActManualWindow )
        handleRelActManualClose();
      else if( m_relActManualMenuItem )
        m_relActManualMenuItem->enable();
    }//if( m_relActManualGui )

    if( m_relActAutoGui )
      handleRelActAutoClose();  // Uses AuxWindow::deleteAuxWindow, not removeTab — safe
#endif

#if( USE_TERMINAL_WIDGET )
    if( m_terminal )
    {
      safeRemoveTab( m_toolsTabs, m_terminal.get(), false );
      if( m_terminalMenuItem )
        m_terminalMenuItem->enable();
    }
#endif

#if( USE_LLM_INTERFACE )
    // If the assistant is in a tab, it moves beside the charts (once the new layout is made below),
    //  so the conversation stays in view; on phones this is the user, having docked the assistant,
    //  rotating to landscape.  It must be taken out now, else m_toolsTabs (and with it m_llmTool) is
    //  destroyed by the setLayout() below.
    std::unique_ptr<WWidget> llmToolFromTab;
    if( m_llmTool && (m_toolsTabs->indexOf(m_llmTool.get()) >= 0) )
      llmToolFromTab = safeRemoveTab( m_toolsTabs, m_llmTool.get(), false );
#endif

    m_nuclideSearch->clearSearchEnergiesOnClient();
    // Re-park m_nuclideSearch as a WObject child of InterSpec before destroying the container.
    addChild( m_nuclideSearchContainer->layout()->removeWidget( m_nuclideSearch.get() ) );
    // removeTab returns unique_ptr which deletes m_nuclideSearchContainer
    safeRemoveTab( m_toolsTabs, m_nuclideSearchContainer, false );
    m_nuclideSearchContainer = nullptr;
    
    
    m_toolsTabs = nullptr;
    
    if( m_referencePhotopeakLines )
    {
      m_referencePhotopeakLines->clearAllLines();
      assert( m_referencePhotopeakLines->parent() );
      m_referencePhotopeakLines->removeFromParent();
      assert( !m_referencePhotopeakLines );
    }

    if( m_referencePhotopeakLinesWindow )
      AuxWindow::deleteAuxWindow( m_referencePhotopeakLinesWindow.get() );
    assert( !m_referencePhotopeakLinesWindow );
    
    if( !refNucXmlState.empty() )
    {
      showGammaLinesWindow();
      if( m_referencePhotopeakLines )
        m_referencePhotopeakLines->deSerialize( refNucXmlState );
      if( phone && m_referencePhotopeakLinesWindow )
        m_referencePhotopeakLinesWindow->hide();
    }//if( !refNucXmlState.empty() )
    
    m_toolsLayout = nullptr;

    // No need to call clear() - setLayout(unique_ptr) below will destroy the old layout

    //We have to completely replace m_layout or else the vertical spacing
    //  changes wont quite trigger.  In Wt4, setLayout(unique_ptr) handles cleanup.
    m_layout = setLayout( std::make_unique<WGridLayout>() );
    m_layout->setContentsMargins( 0, 0, 0, 0 );
    m_layout->setHorizontalSpacing( 0 );

    int row = -1;
    if( m_menuDiv )
      m_layout->addWidget( std::unique_ptr<WWidget>(m_menuDiv), ++row, 0 );
    m_layout->addWidget( std::unique_ptr<WWidget>(m_charts), ++row, 0 );
    m_layout->setRowStretch( row, 1 );

#if( USE_LLM_INTERFACE )
    if( llmSidePanel )
      addLlmSidePanelToLayout( std::move(llmSidePanel) );
    else if( llmToolFromTab )
      showLlmToolInSidePanel( std::move(llmToolFromTab) );
#endif
  }//if( showToolTabs ) / else
  
  
  // I'm guessing when the charts were temporarily removed from the DOM (or changed or whatever),
  //  the bindings to watch for mousedown and touchstart were removed, so lets re-instate them.
  m_charts->doJavaScript( "Wt.WT.InitFlexResizer('" + m_chartResizer->id() + "','" + m_timeSeries->id() + "');" );
  
  if( m_toolsTabs )
    m_currentToolsTab = m_toolsTabs->currentIndex();
  //else
  //  m_currentToolsTab = -1;
  
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    if( phone )
    {
      const int w = (m_renderedWidth > 100) ? m_renderedWidth : wApp->environment().screenWidth();
      const int h = (m_renderedWidth > 100) ? m_renderedHeight : wApp->environment().screenHeight();
      if( w < h )
      {
        // On portrait phone, remove the scaler slider, without altering preference
        m_showYAxisScalerItems[0]->show();
        m_showYAxisScalerItems[1]->hide();
        m_spectrum->showYAxisScalers( false );
        
        // TODO: adjust padding in spectrum chart, e.g. in JS:
        //  SpectrumChartD3.padding.labelPad = 5
        //  SpectrumChartD3.padding.left = 5
        //  SpectrumChartD3.padding.right = 10
      }else
      {
        // The phone is landscape, restore showing scaler to user preference
        const bool showScalers = UserPreferences::preferenceValue<bool>( "ShowYAxisScalers", this );
        m_showYAxisScalerItems[0]->setHidden( showScalers );
        m_showYAxisScalerItems[1]->setHidden( !showScalers );
        m_spectrum->showYAxisScalers( showScalers );
      }
    }//if( phone )
#endif
  
  if( m_mobileBackButton && m_mobileForwardButton )
  {
    if( !toolTabsVisible() && m_dataMeasurement && !m_dataMeasurement->passthrough()
        && (m_dataMeasurement->sample_numbers().size() > 1) )
    {
      m_mobileBackButton->setHidden(false);
      m_mobileForwardButton->setHidden(false);
    }else
    {
      m_mobileBackButton->setHidden(true);
      m_mobileForwardButton->setHidden(true);
    }
  }//if( m_mobileBackButton && m_mobileForwardButton )
  
  //Not sure _why_ this next statement is needed, but it is, or else the
  //  spectrum chart shows up with no data
  m_spectrum->scheduleUpdateForeground();
  m_spectrum->scheduleUpdateBackground();
  m_spectrum->scheduleUpdateSecondData();
  
  m_timeSeries->scheduleRenderAll();

  // If we call `displayFeatureMarkerWindow(true);`, we'll get a JS exception - rather than
  //  figure this out, we'll just not re-open it.
  //if( showingFeatureMarkers )
  //  displayFeatureMarkerWindow( true );
}//void setToolTabsVisible( bool showToolTabs )


void InterSpec::addViewMenu( WWidget *parent )
{
  PopupDivMenu *parentMenu = dynamic_cast<PopupDivMenu *>( parent );
  WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>( parent );
  if( !parentMenu && !menuDiv )
    throw runtime_error( "InterSpec::addViewMenu(): parent passed in"
                        " must be a PopupDivMenu  or WContainerWidget" );
 
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  
  if( menuDiv )
  {
    WPushButton *button = menuDiv->addNew<WPushButton>( WString::tr("app-menu-view") );
    button->addStyleClass( "MenuLabel" );
    m_displayOptionsPopupDiv = makeAppLevelMenu( button );
  }else
  {
    m_displayOptionsPopupDiv = parentMenu->addPopupMenuItem( WString::tr("app-menu-view") );
  }//if( menuDiv ) / else
  
  m_toolTabsVisibleItems[0] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-show-tabs"),
                                                      "InterSpec_resources/images/dock_small.png" );
  m_toolTabsVisibleItems[1] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-hide-tabs"),
                                                    "InterSpec_resources/images/undock_small.png" );
  m_toolTabsVisibleItems[0]->triggered().connect( this, [this](){ setToolTabsVisible( true ); } );
  m_toolTabsVisibleItems[1]->triggered().connect( this, [this](){ setToolTabsVisible( false ); } );

  if( isPhone() )
  {
    //hide Dock mode on small phone screens
    m_toolTabsVisibleItems[0]->setHidden(true);
  } //isPhone
    
  m_toolTabsVisibleItems[1]->setHidden(true);
  
  m_displayOptionsPopupDiv->addSeparator();

  addDetectorMenu( m_displayOptionsPopupDiv.get() );
  
  m_displayOptionsPopupDiv->addSeparator();
  
  PopupDivMenu *chartmenu = m_displayOptionsPopupDiv->addPopupMenuItem( WString::tr("app-mi-view-chart-opts"),
                                              "InterSpec_resources/images/spec_settings_small.png");
  
  bool logypref = true;
  try{ logypref = UserPreferences::preferenceValue<bool>( "LogY", this ); }catch(...){}
  
  m_logYItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-logy") );
  m_logYItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-liny") );
  m_logYItems[0]->setHidden( logypref );
  m_logYItems[1]->setHidden( !logypref );
  m_logYItems[0]->triggered().connect( this, [this](){ setLogY( true ); } );
  m_logYItems[1]->triggered().connect( this, [this](){ setLogY( false ); } );
  m_spectrum->setYAxisLog( logypref );
  m_spectrum->yAxisLogLinChanged().connect( this, [this]( const bool v ){ setLogY( v ); } );
  m_preferences->addCallbackWhenChanged( "LogY", this, &InterSpec::setLogY );
  
  const bool verticleLines = UserPreferences::preferenceValue<bool>( "ShowVerticalGridlines", this );
  m_verticalLinesItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-show-vert"),
                                          "InterSpec_resources/images/sc_togglegridvertical.png");
  m_verticalLinesItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-hide-vert"),
                                          "InterSpec_resources/images/sc_togglegridvertical.png");
  m_verticalLinesItems[0]->triggered().connect( this, [this](){ setVerticalLines( true ); } );
  m_verticalLinesItems[1]->triggered().connect( this, [this](){ setVerticalLines( false ); } );
  m_verticalLinesItems[0]->setHidden( verticleLines );
  m_verticalLinesItems[1]->setHidden( !verticleLines );
  m_spectrum->showVerticalLines( verticleLines );
  m_timeSeries->showVerticalLines( verticleLines );
  m_preferences->addCallbackWhenChanged( "ShowVerticalGridlines", this, &InterSpec::setVerticalLines );
  
  const bool horizontalLines = UserPreferences::preferenceValue<bool>( "ShowHorizontalGridlines", this );
  m_horizantalLinesItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-show-horz"),
                                          "InterSpec_resources/images/sc_togglegridhorizontal.png");
  m_horizantalLinesItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-hide-horz"),
                                          "InterSpec_resources/images/sc_togglegridhorizontal.png");
  m_horizantalLinesItems[0]->triggered().connect( this, [this](){ setHorizantalLines( true ); } );
  m_horizantalLinesItems[1]->triggered().connect( this, [this](){ setHorizantalLines( false ); } );
  m_horizantalLinesItems[0]->setHidden( horizontalLines );
  m_horizantalLinesItems[1]->setHidden( !horizontalLines );
  m_spectrum->showHorizontalLines( horizontalLines );
  m_timeSeries->showHorizontalLines( horizontalLines );
  m_preferences->addCallbackWhenChanged( "ShowHorizontalGridlines", this, &InterSpec::setHorizantalLines );
  
  
  if( isPhone() )
  {
    m_compactXAxisItems[0] = m_compactXAxisItems[1] = nullptr;
  }else
  {
    const bool makeCompact = UserPreferences::preferenceValue<bool>( "CompactXAxis", this );
    m_spectrum->setCompactAxis( makeCompact );
    m_compactXAxisItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-compact-x"), "");
    m_compactXAxisItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-normal-x"), "");
    m_compactXAxisItems[0]->triggered().connect( this, [this](){ setXAxisCompact( true ); } );
    m_compactXAxisItems[1]->triggered().connect( this, [this](){ setXAxisCompact( false ); } );
    m_compactXAxisItems[0]->setHidden( makeCompact );
    m_compactXAxisItems[1]->setHidden( !makeCompact );
    m_preferences->addCallbackWhenChanged( "CompactXAxis", this, &InterSpec::setXAxisCompact );
  }
  
  //What we should do here is have a dialog that pops up that lets users  select
  //  colors for foreground, background, secondary, as well as the first number
  //  of reference lines.
  //  Probably also chart background, chart text, chart axis.  Should allow
  //  users to save these as "themes", as well as include a few by default...
  //Probably should also include an option to say whether fitted phtopeaks
  //  should adopt the color of the current refernce photopeak lines
  
  //With the below, it seems the color of the widget never actually gets
  //  changed... also, it wouldnt be supported on native menus.
  //chartmenu->addSeparator();
  //ColorSelect *color = new ColorSelect(ColorSelect::PrefferNative);
  //chartmenu->addWidget( color );
  //color->cssColorChanged().connect(<#const std::string &function#>)
  
  chartmenu->addSeparator();

  PopupDivMenuItem *item = chartmenu->addMenuItem( WString::tr("app-mi-view-show-leg") );
  m_spectrum->legendDisabled().connect( item, &PopupDivMenuItem::show );
  m_spectrum->legendEnabled().connect( item,  &PopupDivMenuItem::hide );
  
  item->triggered().connect( this, [this](){ m_spectrum->enableLegend(); } );
  
  item->hide(); //we are already showing the legend
  
  // If the legend labels spectra by their titles (or file names and sample numbers), or as "Foreground", etc
  const bool legendTitles = UserPreferences::preferenceValue<bool>( "LegendShowsTitles", this );
  m_legendTitlesItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-leg-titles"), "" );
  m_legendTitlesItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-leg-types"), "" );
  m_legendTitlesItems[0]->triggered().connect( this, [this](){ setLegendShowsTitles( true, true ); } );
  m_legendTitlesItems[1]->triggered().connect( this, [this](){ setLegendShowsTitles( false, true ); } );
  m_legendTitlesItems[0]->setHidden( legendTitles );
  m_legendTitlesItems[1]->setHidden( !legendTitles );
  m_spectrum->setLegendShowsTitles( legendTitles );
  m_spectrum->legendShowsTitlesChanged().connect( this, [this]( const bool v ){ setLegendShowsTitles( v, true ); } );
  m_preferences->addCallbackWhenChanged( "LegendShowsTitles", this,
                                         [this]( const bool v ){ setLegendShowsTitles( v, false ); } );
  
  // A compact legend has one line per spectrum, with the details shown on hover
  const bool compactLegend = UserPreferences::preferenceValue<bool>( "CompactLegend", this );
  m_compactLegendItems[0] = chartmenu->addMenuItem( WString::tr("app-mi-view-leg-compact"), "" );
  m_compactLegendItems[1] = chartmenu->addMenuItem( WString::tr("app-mi-view-leg-full"), "" );
  m_compactLegendItems[0]->triggered().connect( this, [this](){ setCompactLegend( true, true ); } );
  m_compactLegendItems[1]->triggered().connect( this, [this](){ setCompactLegend( false, true ); } );
  m_compactLegendItems[0]->setHidden( compactLegend );
  m_compactLegendItems[1]->setHidden( !compactLegend );
  m_spectrum->setCompactLegend( compactLegend );
  m_spectrum->compactLegendChanged().connect( this, [this]( const bool v ){ setCompactLegend( v, true ); } );
  m_preferences->addCallbackWhenChanged( "CompactLegend", this,
                                         [this]( const bool v ){ setCompactLegend( v, false ); } );
  
  addPeakLabelSubMenu( m_displayOptionsPopupDiv.get() ); //add Peak menu
  
  const bool showSlider = UserPreferences::preferenceValue<bool>( "ShowXAxisSlider", this );
  m_showXAxisSliderItems[0] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-show-slider"), "");
  m_showXAxisSliderItems[1] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-hide-slider"), "");
  m_showXAxisSliderItems[0]->triggered().connect( this, [this](){ setXAxisSlider( true, true ); } );
  m_showXAxisSliderItems[1]->triggered().connect( this, [this](){ setXAxisSlider( false, true ); } );
  m_showXAxisSliderItems[0]->setHidden( showSlider );
  m_showXAxisSliderItems[1]->setHidden( !showSlider );

  m_spectrum->showXAxisSliderChart( showSlider );
  m_spectrum->xAxisSliderShown().connect( this, [this]( const bool v ){ setXAxisSlider( v, true ); } );
  m_preferences->addCallbackWhenChanged( "ShowXAxisSlider", [this]( const bool v ){ setXAxisSlider( v, false ); } );
  
  const bool showScalers = UserPreferences::preferenceValue<bool>( "ShowYAxisScalers", this );
  m_spectrum->showYAxisScalers( showScalers );
  
  m_showYAxisScalerItems[0] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-show-scaler"), "");
  m_showYAxisScalerItems[1] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-hide-scaler"), "");
  m_showYAxisScalerItems[0]->triggered().connect( this, [this](){ setShowYAxisScalers( true ); } );
  m_showYAxisScalerItems[1]->triggered().connect( this, [this](){ setShowYAxisScalers( false ); } );
  m_showYAxisScalerItems[0]->setHidden( showScalers );
  m_showYAxisScalerItems[1]->setHidden( !showScalers );
  m_preferences->addCallbackWhenChanged( "ShowYAxisScalers", this, &InterSpec::setShowYAxisScalers );
  
  m_displayOptionsPopupDiv->addSeparator();
  
  m_backgroundSubItems[0] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-back-sub") );
  m_backgroundSubItems[1] = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-back-unsub") );
  m_backgroundSubItems[0]->triggered().connect( this, [this](){ setBackgroundSub( true ); } );
  m_backgroundSubItems[1]->triggered().connect( this, [this](){ setBackgroundSub( false ); } );
  m_backgroundSubItems[0]->disable();
  m_backgroundSubItems[1]->hide();
  
  
  m_hardBackgroundSub = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-hard-sub") );
  m_hardBackgroundSub->triggered().connect( this, &InterSpec::startHardBackgroundSub );
  m_hardBackgroundSub->disable();

  
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  m_mapMenuItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-map"),
                                                      "InterSpec_resources/images/map_small.png" );
  m_mapMenuItem->triggered().connect( this, [this](){ createMapWindow( SpecUtils::SpectrumType::Foreground, false ); } );
  m_mapMenuItem->disable();
  HelpSystem::attachToolTipOn( m_mapMenuItem, WString::tr("app-mi-tt-view-map"), showToolTips );
#endif
  
  /*
   // Example of having a menu-item that triggers opening google maps in an external Window
  auto mapsItem = m_displayOptionsPopupDiv->addMenuItem( "External Google Maps","InterSpec_resources/images/map_small.png" );
  auto dummyItem = m_displayOptionsPopupDiv->addMenuItem( "","" );
  dummyItem->setLink( WLink("#") );
  dummyItem->setLinkTarget( TargetNewWindow );
  
  mapsItem->triggered().connect( std::bind([this,dummyItem](){
    //
    dummyItem->setLink( WLink("https://www.google.com/maps/search/?api=1&query=47.5951518%2C-122.3316393") );
   
    if( dummyItem->anchor() )
    {
      WServer::instance()->schedule( std::chrono::milliseconds(100), wApp->sessionId(), [dummyItem](){
        const string jsclick = "try{document.getElementById('"+ dummyItem->anchor()->id() + "').click();}catch(e){}";
        wApp->doJavaScript( jsclick );
        wApp->triggerUpdate();
      });
    }else
    {
      cerr << "Unexpected error accessing the anchor for file downloading" << endl;
    }
  }) );
  */
  
  
#if( USE_SEARCH_MODE_3D_CHART )
  m_searchMode3DChart = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-3d"),"" );
  m_searchMode3DChart->triggered().connect( this, [this](){ create3DSearchModeChart(); } );
  m_searchMode3DChart->disable();
  HelpSystem::attachToolTipOn( m_searchMode3DChart, WString::tr("app-mi-tt-view-3d"), showToolTips );
#endif
  
  m_showRiidResults = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-rid"),"" );
  m_showRiidResults->triggered().connect( this, [this](){ showRiidResults( SpecUtils::SpectrumType::Foreground ); } );
  HelpSystem::attachToolTipOn( m_showRiidResults, WString::tr("app-mi-tt-view-rid"), showToolTips );
  m_showRiidResults->disable();
  
  m_showMultimedia = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-img"),"" );
  m_showMultimedia->triggered().connect( this, [this](){ showMultimedia( SpecUtils::SpectrumType::Foreground ); } );
  HelpSystem::attachToolTipOn( m_showMultimedia, WString::tr("app-mi-tt-view-img"), showToolTips );
  m_showMultimedia->disable();

  PopupDivMenuItem *fileMetaItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-file-meta"), "" );
  fileMetaItem->triggered().connect( this, [this](){ showFileMetaInfoTool( SpecUtils::SpectrumType::Foreground ); } );
  HelpSystem::attachToolTipOn( fileMetaItem, WString::tr("app-mi-tt-view-file-meta"), showToolTips );
  fileMetaItem->setDisabled( !m_dataMeasurement );
  displayedSpectrumChanged().connect( fileMetaItem, [this,fileMetaItem]( SpecUtils::SpectrumType,
                                     std::shared_ptr<SpecMeas>, std::set<int>, std::vector<std::string> ){
    fileMetaItem->setDisabled( !m_dataMeasurement );
  } );
  
  m_featureMarkerMenuItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-feature-markers"), "", true );
  HelpSystem::attachToolTipOn( m_featureMarkerMenuItem, WString::tr("app-mi-tt-view-feature-markers"),
                                showToolTips );
  m_featureMarkerMenuItem->triggered().connect( this, &InterSpec::toggleFeatureMarkerWindow );
  
  // Set up dynamic reference line menu items
  const bool dynamicRefLineEnabled = UserPreferences::preferenceValue<bool>( "DynamicRefLine", this );
  m_dynamicRefLineEnableMenuItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-enable-dynamic-ref-lines"), "", true );
  m_dynamicRefLineDisableMenuItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-disable-dynamic-ref-lines"), "", true );
  m_dynamicRefLineEnableMenuItem->setHidden( dynamicRefLineEnabled );
  m_dynamicRefLineDisableMenuItem->setHidden( !dynamicRefLineEnabled );
  const auto undo_redo_enable_kin_ref = [this](){
    if( !m_undo || !m_undo->canAddUndoRedoNow() )
      return;
    const auto toggle_kin_ref = [this](){
      const bool active = UserPreferences::preferenceValue<bool>("DynamicRefLine",this);
      m_preferences->setPreferenceValue<bool>( "DynamicRefLine", !active, this);
    };
    m_undo->addUndoRedoStep( toggle_kin_ref, toggle_kin_ref, "Toggle dynamic Reference Lines" );
  };
  m_dynamicRefLineEnableMenuItem->triggered().connect( this, [this,undo_redo_enable_kin_ref](){
    UserPreferences::setPreferenceValue<bool>("DynamicRefLine", true, this);
    undo_redo_enable_kin_ref();
  } );
  m_dynamicRefLineDisableMenuItem->triggered().connect( this, [this,undo_redo_enable_kin_ref](){
    UserPreferences::setPreferenceValue<bool>("DynamicRefLine", false, this);
    undo_redo_enable_kin_ref();
  } );
  m_preferences->addCallbackWhenChanged( "DynamicRefLine",
    [this]( const bool v ){ m_dynamicRefLineEnableMenuItem->setHidden( v, Wt::WAnimation() ); }
  );
  m_preferences->addCallbackWhenChanged( "DynamicRefLine",
    [this]( const bool v ){ m_dynamicRefLineDisableMenuItem->setHidden( !v, Wt::WAnimation() ); }
  );
  
  
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_WX_WIDGETS_APP )
  if (InterSpecApp::isPrimaryWindowInstance())
  {
    m_displayOptionsPopupDiv->addSeparator();

#if( BUILD_AS_ELECTRON_APP )
    auto newWindowItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-new-win") );
    newWindowItem->triggered().connect( this, []() {
      ElectronUtils::send_nodejs_message("NewAppWindow", "");
      } );
#endif

#if( BUILD_AS_WX_WIDGETS_APP )
    auto newWindowItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-new-win") );
    newWindowItem->triggered().connect( this, []() {
      wApp->doJavaScript("window.wx.postMessage('NewAppWindow');");
      } );
#endif

    auto browserItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-webbrowser") );
#if( BUILD_AS_ELECTRON_APP )
    browserItem->triggered().connect( this, []() {
      ElectronUtils::send_nodejs_message("OpenInExternalBrowser", "");
      } );
#endif

#if( BUILD_AS_OSX_APP )
    // A brief attempt at using javascript to open a browser window failed (probably because I wasnt
    //  doing it right or something), so I just implemented calling back to obj-c; see the
    //  didReceiveScriptMessage method in AppDelegate.mm.
    //  Alternatively we could have added something into macOsUtils.h and then called into there
    //  where we would have the obj-c open a browser window that way, but I wanted to try this
    //  method of communicating between JS and native code (but I shuld check if it introduces any
    //  notable overhead...).
    // A note for the future: should probably have tried to init the javascript:
    //    "try{document.getElementById('" + browserItem->anchor()->id() + "').click();}catch(e){}";
    //    after calling the following c++
    //      browserItem->setLink( WLink("http://localhost:port?restore=no&primary=no") );
    //      browserItem->setLinkTarget( AnchorTarget::TargetNewWindow );
    browserItem->triggered().connect( this, [=]() {
      doJavaScript("console.log('Will try to call back to obj-c');"
        "try{"
        "window.webkit.messageHandlers.interOp.postMessage({\"action\": \"ExternalInstance\"});"
        "}catch(error){"
        "console.warn('Failed to callback to the obj-c: ' + error );"
        "}");
      } );
#endif //BUILD_AS_OSX_APP

#if( BUILD_AS_WX_WIDGETS_APP )
    browserItem->triggered().connect( this, [=]() {doJavaScript("window.wx.postMessage('OpenInExternalBrowser');"); } );
#endif

  }//if( useNativeMenu )
#endif //BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP
  

#if( BUILD_AS_ELECTRON_APP || BUILD_AS_WX_WIDGETS_APP )
  if (InterSpecApp::isPrimaryWindowInstance())
  {
    m_displayOptionsPopupDiv->addSeparator();
    PopupDivMenuItem *fullScreenItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-full") );
#if( defined(__APPLE__) )
    fullScreenItem->setNativeAccelerator( "Control+Command+F" );
#else
    fullScreenItem->setNativeAccelerator( "F11" );
#endif
#if( BUILD_AS_ELECTRON_APP )
    // Note: the triggered() signal a Wt::Signal, which is C++ only, so we cant just hook it up to
    //       javascript for it to run - we have to make the round-trip JS -> C++ -> JS
    fullScreenItem->triggered().connect( this, [] {
      ElectronUtils::send_nodejs_message("ToggleFullScreen", "");
    } );
#else
    fullScreenItem->triggered().connect( this, [] {
      wApp->doJavaScript("window.wx.postMessage('ToggleMaximizeWindow');");
    } );
#endif
  }//if (InterSpecApp::isPrimaryWindowInstance())

  m_displayOptionsPopupDiv->addSeparator();
  PopupDivMenuItem *resetZoomItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-act-size") );
  PopupDivMenuItem *zoomInItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-zin") );
  PopupDivMenuItem *zoomOutItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-zout") );
  resetZoomItem->setNativeAccelerator( "CmdOrCtrl+0" );
  zoomInItem->setNativeAccelerator( "CmdOrCtrl+Plus" );
  zoomOutItem->setNativeAccelerator( "CmdOrCtrl+-" );

  LOAD_JAVASCRIPT(wApp, "src/js_inline/AppHtmlMenu.js", "AppHtmlMenu", wtjsResetPageZoom);
  LOAD_JAVASCRIPT(wApp, "src/js_inline/AppHtmlMenu.js", "AppHtmlMenu", wtjsIncreasePageZoom);
  LOAD_JAVASCRIPT(wApp, "src/js_inline/AppHtmlMenu.js", "AppHtmlMenu", wtjsDecreasePageZoom);
  
#if( BUILD_AS_ELECTRON_APP )
  // For the primary Electron window, real page zoom has to be done by the main process:
  //  webFrame is not reachable from the renderer under contextIsolation, so we make the same
  //  JS -> C++ -> JS round-trip the Full Screen item above does.  External-browser sessions of
  //  the Electron build fall through to the CSS-zoom path.
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    resetZoomItem->triggered().connect( this, []{
      ElectronUtils::send_nodejs_message( "ResetPageZoom", "" );
    } );

    zoomInItem->triggered().connect( this, []{
      ElectronUtils::send_nodejs_message( "IncreasePageZoom", "" );
    } );

    zoomOutItem->triggered().connect( this, []{
      ElectronUtils::send_nodejs_message( "DecreasePageZoom", "" );
    } );
  }else
#endif //BUILD_AS_ELECTRON_APP
  {
    resetZoomItem->triggered().connect( this, []{
      wApp->doJavaScript( "Wt.WT.ResetPageZoom();" );
    } );

    zoomInItem->triggered().connect( this, []{
      wApp->doJavaScript( "Wt.WT.IncreasePageZoom();" );
    } );

    zoomOutItem->triggered().connect( this, []{
      wApp->doJavaScript( "Wt.WT.DecreasePageZoom();" );
    } );
  }

#if( BUILD_AS_ELECTRON_APP )
#if( PERFORM_DEVELOPER_CHECKS )
  if( InterSpecApp::isPrimaryWindowInstance() )
  {
    m_displayOptionsPopupDiv->addSeparator();
    PopupDivMenuItem *devToolItem = m_displayOptionsPopupDiv->addMenuItem( WString::tr("app-mi-view-dev-tool") );
#if( defined(__APPLE__) )
    devToolItem->setNativeAccelerator( "Alt+Command+I" );
#else
    devToolItem->setNativeAccelerator( "Ctrl+Shift+I" );
#endif
    devToolItem->triggered().connect( this, []{
      ElectronUtils::send_nodejs_message( "ToggleDevTools", "" );
    } );
  }//if( InterSpecApp::isPrimaryWindowInstance() )
#endif
#endif
#endif
}//void addViewMenu( menuParentDiv )


void InterSpec::addDetectorMenu( WWidget *menuWidget )
{
  if( m_detectorToShowMenu )
    return;
  
  PopupDivMenu *parentPopup = dynamic_cast<PopupDivMenu *>( menuWidget );

  //TODO: Change "Detectors" to "Detectors Displayed"
  if( parentPopup )
  {
    m_detectorToShowMenu = parentPopup->addPopupMenuItem( WString::tr("app-mi-view-dets") ); //"InterSpec_resources/images/detector_small_white.png"
  }else
  {
    WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>(menuWidget);
    if( !menuDiv )
      throw runtime_error( "addDetectorMenu: serious error" );
    
    WPushButton *button = menuDiv->addNew<WPushButton>( WString::tr("app-mi-view-dets") );
    button->addStyleClass( "MenuLabel" );
    m_detectorToShowMenu = makeAppLevelMenu( button );
  }//if( parentPopup )
  
  if( m_detectorToShowMenu->parentItem() )
    m_detectorToShowMenu->parentItem()->disable();
//  PopupDivMenuItem *item = m_detectorToShowMenu->addMenuItem( "Energy Calibration" );
//  item->triggered().connect( boost::bind( &WDialog::setHidden, m_energyCalWindow, false, WAnimation() ) );
//  item->triggered().connect( boost::bind( &InterSpec::showEnergyCalWindow, this ) );
}//void addDetectorMenu( WContainerWidget *menuDiv )


void InterSpec::handEnergyCalWindowClose()
{
  if( !m_energyCalWindow || !m_energyCalTool )
    return;
  
  WGridLayout *layout = m_energyCalWindow->stretcher();
  auto removed_cal = layout->removeWidget( m_energyCalTool.get() );

  AuxWindow::deleteAuxWindow( m_energyCalWindow.get() );
  assert( !m_energyCalWindow );

  if( m_toolsTabs )
  {
    m_energyCalTool->setWideLayout();
    if( m_toolsTabs->indexOf(m_energyCalTool.get()) < 0 )
      m_toolsTabs->addTab( std::move(removed_cal), WString::tr(CalibrationTabTitleKey), TabLoadPolicy );

    m_currentToolsTab = m_toolsTabs->currentIndex();
  }else
  {
    // Park in domRoot when no tabs present
    addChild( std::move(removed_cal) );
  }//if( m_toolsTabs )
}//void handEnergyCalWindowClose()


EnergyCalTool *InterSpec::energyCalTool()
{
  return m_energyCalTool.get();
}


UndoRedoManager *InterSpec::undoRedoManager()
{
  return m_undo.get();
}//UndoRedoManager *undoRedoManager();


void InterSpec::showEnergyCalWindow()
{
  if( m_energyCalWindow && !m_toolsTabs )
  {
    m_energyCalWindow->show();
    return;
  }

  const int index = (m_toolsTabs ? m_toolsTabs->indexOf(m_energyCalTool.get()) : -1);

  std::unique_ptr<WWidget> calToolPtr;
  if( index >= 0 )
    calToolPtr = safeRemoveTab( m_toolsTabs, m_energyCalTool.get(), false );

  if( m_energyCalWindow )
  {
    if( !calToolPtr )
      calToolPtr = m_energyCalWindow->stretcher()->removeWidget( m_energyCalTool.get() );
    if( m_energyCalWindow ) AuxWindow::deleteAuxWindow( m_energyCalWindow.get() );
  }

  if( !calToolPtr )
    calToolPtr = removeChild( m_energyCalTool.get() );

  m_energyCalWindow = AuxWindow::make( WString::tr("window-title-energy-cal"),
                                    AuxWindowProperties::SetCloseable | AuxWindowProperties::TabletNotFullScreen );
  m_energyCalWindow->rejectWhenEscapePressed();
  m_energyCalWindow->stretcher()->addWidget( std::move(calToolPtr), 0, 0 );
  m_energyCalTool->setTallLayout();
  m_energyCalTool->show();
   
  //m_energyCalWindow->finished().connect(boost::bind( &AuxWindow::deleteAuxWindow, m_energyCalWindow ) );
  m_energyCalWindow->finished().connect( this, [this](){ handEnergyCalWindowClose(); } );

  if( (m_renderedWidth > 100) && (m_renderedHeight > 100) )
    m_energyCalWindow->setMaximumSize( 0.8*m_renderedWidth, 0.8*m_renderedHeight );
  m_energyCalWindow->setWidth( 380 );
  
  m_energyCalWindow->show();
  m_energyCalWindow->resizeToFitOnScreen();
  m_energyCalWindow->centerWindow();
  
  AuxWindow::addHelpInFooter( m_energyCalWindow->footer(), "energy-calibration" );
  Wt::WPushButton *closeButton = m_energyCalWindow->addCloseButtonToFooter("Close");
  closeButton->clicked().connect( this, [this](){ handEnergyCalWindowClose(); } );
  
  
  if( m_toolsTabs )
    m_currentToolsTab = m_toolsTabs->currentIndex();
}//void showEnergyCalWindow()



void InterSpec::setLogY( bool logy )
{
  const bool wasLogY = UserPreferences::preferenceValue<bool>( "LogY", this );
  
  UserPreferences::setPreferenceValue( "LogY", logy, this );
  m_logYItems[0]->setHidden( logy );
  m_logYItems[1]->setHidden( !logy );
  m_spectrum->setYAxisLog( logy );
  
  if( m_undo && (wasLogY != logy) )
  {
    m_undo->addUndoRedoStep( [this,logy](){ setLogY(!logy); },
                            [this,logy](){ setLogY(logy); },
                            "Toggle log-y" );
  }//if( m_undo && (wasLogY != logy) )
}//void setLogY( bool logy )


void InterSpec::setBackgroundSub( bool subtract )
{
  const bool wasBackSub = m_spectrum->backgroundSubtract();
  
  m_backgroundSubItems[0]->setHidden( subtract );
  m_backgroundSubItems[1]->setHidden( !subtract );
  m_spectrum->setBackgroundSubtract( subtract );
  
  if( m_undo && (wasBackSub != subtract) )
  {
    m_undo->addUndoRedoStep( [this,subtract](){ setBackgroundSub(!subtract); },
                            [this,subtract](){ setBackgroundSub(subtract); },
                            "Background subtract" );
  }//if( m_undo && (wasLogY != logy) )
}//void setBackgroundSub( bool sub )


void InterSpec::setVerticalLines( bool show )
{
  const bool wasShow = m_spectrum->verticalLinesShowing();
  
  UserPreferences::setPreferenceValue( "ShowVerticalGridlines", show, this );
  m_verticalLinesItems[0]->setHidden( show );
  m_verticalLinesItems[1]->setHidden( !show );
  m_spectrum->showVerticalLines( show );
  m_timeSeries->showVerticalLines( show );
  
  if( m_undo && (wasShow != show) )
  {
    m_undo->addUndoRedoStep( [this,show](){ setVerticalLines(!show); },
                            [this,show](){ setVerticalLines(show); },
                            "Show vertical lines" );
  }//if( m_undo && (wasLogY != logy) )
}//void setVerticalLines( bool show )


void InterSpec::setHorizantalLines( bool show )
{
  const bool wasShow = m_spectrum->horizontalLinesShowing();
  
  UserPreferences::setPreferenceValue( "ShowHorizontalGridlines", show, this );
  m_horizantalLinesItems[0]->setHidden( show );
  m_horizantalLinesItems[1]->setHidden( !show );
  m_spectrum->showHorizontalLines( show );
  m_timeSeries->showHorizontalLines( show );
  
  if( m_undo && (wasShow != show) )
  {
    m_undo->addUndoRedoStep( [this,show](){ setHorizantalLines(!show); },
                            [this,show](){ setHorizantalLines(show); },
                            "Show horizantal lines" );
  }//if( m_undo && (wasLogY != logy) )
}//void setHorizantalLines( bool show )


void InterSpec::startHardBackgroundSub()
{
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("window-title-hard-back-sub"),
                                          WString::tr("window-content-hard-back-sub") );
  
  // For some reason on Windows Electron version, the dialog does not expand out very wide - so lets
  //  force it
  const int ww = renderedWidth();
  if( ww > 500 )
    dialog->setWidth( std::min(ww/2, 800) );
  
  auto truncate_neg = make_shared<bool>(false);
  auto round_counts = make_shared<bool>(false);
  
  // "DialogOptions" separates the option check boxes from the prose with a hairline; it supplies
  //  the spacing, so no ad-hoc padding is needed here.
  WContainerWidget *optionsDiv = dialog->contents()->addNew<WContainerWidget>();
  optionsDiv->addStyleClass( "DialogOptions" );

  WCheckBox *cb = optionsDiv->addNew<WCheckBox>( WString::tr("window-hard-back-sub-truncate") );
  cb->setInline( false );
  cb->checked().connect( this, [=](){ *truncate_neg = true; } );
  cb->unChecked().connect( this, [=](){ *truncate_neg = false; } );

  cb = optionsDiv->addNew<WCheckBox>( WString::tr("window-hard-back-sub-round") );
  cb->setInline( false );
  cb->checked().connect( this, [=](){ *round_counts = true; } );
  cb->unChecked().connect( this, [=](){ *round_counts = false; } );
  
  
  WPushButton *button = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
  button->setFocus();
  button->clicked().connect( this, [this, truncate_neg, round_counts](){ finishHardBackgroundSub( truncate_neg, round_counts ); } );
  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );  //dont need to hook this to anything
}//void startHardBackgroundSub()


void InterSpec::finishHardBackgroundSub( std::shared_ptr<bool> truncate_neg, std::shared_ptr<bool> round_counts )
{
  const auto foreground = m_spectrum->data();
  const auto background = m_spectrum->background();
  const float sf = m_spectrum->displayScaleFactor(SpecUtils::SpectrumType::Background);
  
  const bool no_neg = truncate_neg ? *truncate_neg : false;
  const bool do_round = round_counts ? *round_counts : false;
  
  if( !foreground
     || !background
     || !m_dataMeasurement
     || (foreground->num_gamma_channels() < 7)
     || (background->num_gamma_channels() < 7)
     || IsInf(sf) || IsNan(sf) || (sf <= 0.0)
     || !foreground->channel_energies()  //should be covered by num_gamma_channels(), but whatever
     || !background->channel_energies()
     || !background->energy_calibration() //should always be true, but whatever
     || !foreground->energy_calibration()
     || !background->energy_calibration()->valid()
     || !foreground->energy_calibration()->valid()
     )
  {
    passMessage( "Error doing hard background subtraction."
                 " Foreground or background was not available, or background scale factor invalid.",
                 WarningWidget::WarningMsgHigh );
    return;
  }
  
  try
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> orig_peaks = m_peakModel->peaks();
    shared_ptr<const vector<float>> fore_counts = foreground->gamma_counts();
    shared_ptr<const vector<float>> back_counts = background->gamma_counts();
    
    // Make sure back_counts has the same energy calibration and fore_counts, so we can subtract
    //  on a bin-by-bin basis
    if( background->energy_calibration() != foreground->energy_calibration()
       && (*background->energy_calibration()) != (*foreground->energy_calibration()) )
    {
      auto new_backchan = make_shared<vector<float>>( fore_counts->size(), 0.0f );
      SpecUtils::rebin_by_lower_edge( *background->channel_energies(), *back_counts,
                                     *foreground->channel_energies(), *new_backchan );
      back_counts = new_backchan;
    }
    
    // Create what will be the background subtracted foreground
    auto back_sub_counts = make_shared<vector<float>>( *fore_counts );
    
    //back_counts and fore_counts should always be the same size, but we'll be a bit verbose anyway
    assert( back_counts->size() == fore_counts->size() );
    const size_t nchann = std::min( back_counts->size(), fore_counts->size() );
    
    // Do the actual background subtraction
    for( size_t i = 0; i < nchann; ++i )
    {
      float &val = (*back_sub_counts)[i];
      val -= sf*(*back_counts)[i];
      
      if( no_neg )
        val = std::max( 0.0f, val );
      
      if( do_round )
        val = std::round( val );
    }//for( size_t i = 0; i < nchann; ++i )
    
    // Create a new Measurement object, based on the old foreground
    auto newspec = make_shared<SpecUtils::Measurement>( *foreground );
    newspec->set_gamma_counts( back_sub_counts, foreground->live_time(), foreground->real_time() );
    vector<string> remarks = foreground->remarks();
    remarks.push_back( "This spectrum has been background subtracted in InterSpec" );
    newspec->set_remarks( remarks );
    newspec->set_sample_number( 1 );
    
    // The displayed foreground is titled "Foreground"; give the result the file's title, if it has one
    string title;
    try
    {
      title = m_dataMeasurement->meaningfulTitle( displayedSamples( SpecUtils::SpectrumType::Foreground ),
                                                  detectorsToDisplay( SpecUtils::SpectrumType::Foreground ) );
    }catch( std::exception & )
    {
    }
    newspec->set_title( title );
    
    // Create a new spectrum file object, and set new background subtracted Measurement as its only
    //  record
    auto newmeas = make_shared<SpecMeas>();
    
    // Copy just the SpecUtils::SpecFile stuff over to 'newmeas' so we dont copy things like
    //  displayed sample numbers, and uneeded peaks and stuff
    static_cast<SpecUtils::SpecFile &>(*newmeas) = static_cast<SpecUtils::SpecFile &>(*m_dataMeasurement);
    
    newmeas->remove_measurements( newmeas->measurements() );
    
    // Need to make sure UUID will get updated.
    newmeas->set_uuid( "" );
    
    // Update filename
    newmeas->set_filename( "bkgsub_" + newmeas->filename() );
    
    // Actually add the measurement
    newmeas->add_measurement( newspec, true );
    
    // Reset all displayed sample numbers and peaks and stuff
    //newmeas->clearInterSpecDisplayStuff();
    
    // Re-fit peaks and set them
    std::vector<PeakDef> refit_peaks;
    if( orig_peaks && orig_peaks->size() )
    {
      try
      {
        vector<PeakDef> input_peaks;
        
        for( const auto &i : *orig_peaks )
          input_peaks.push_back( *i );
        
        // Region peaks are not fit: their continuum, and area, are from the new spectrum
        unique_copy_continuum( input_peaks );
        for( PeakDef &peak : input_peaks )
        {
          if( peak.gausPeak() )
            continue;
          
          const std::shared_ptr<PeakContinuum> continuum = peak.continuum();
          const PeakContinuum::OffsetType type = continuum->type();
          if( type == PeakContinuum::External )
            continuum->setExternalContinuum( estimateContinuum( newspec ) );
          else if( continuum->isPolynomial() && PeakSearchGuiUtils::estimate_linear_continuum( peak, newspec ) )
            continuum->setType( type );
          peak.setAreaFromData( newspec );
        }//for( PeakDef &peak : input_peaks )
        
        std::shared_ptr<const SpecMeas> fore = measurment( SpecUtils::SpectrumType::Foreground );
        std::shared_ptr<const PeakFitDetPrefs> fitPrefs = fore ? fore->peakFitDetPrefs() : nullptr;
        assert( fitPrefs );
        const PeakFitUtils::CoarseResolutionType detType
          = PeakFitUtils::effective_det_type( fitPrefs, newspec, fore );

        const double lowE = newspec->gamma_energy_min();
        const double upE = newspec->gamma_energy_max();

        Wt::WFlags<PeakFitLM::PeakFitLMOptions> re_fit_options;
        //re_fit_options |= PeakFitLM::PeakFitLMOptions::MediumRefinementOnly;

        refit_peaks = fitPeaksInRange( lowE, upE, 0.0, 0.0, 0.0, input_peaks, newspec, re_fit_options, detType );
        
        // The fit only gives back the region peaks that share their ROI with a Gaussian peak
        for( const PeakDef &peak : input_peaks )
        {
          const bool have = peak.gausPeak()
                            || std::any_of( begin(refit_peaks), end(refit_peaks), [&peak]( const PeakDef &p ){
            return !p.gausPeak() && (p.mean() == peak.mean()) && (p.lowerX() == peak.lowerX()) && (p.upperX() == peak.upperX());
          } );
          if( !have )
            refit_peaks.push_back( peak );
        }//for( const PeakDef &peak : input_peaks )
        std::sort( begin(refit_peaks), end(refit_peaks), &PeakDef::lessThanByMean );
        
        std::deque<std::shared_ptr<const PeakDef> > peakdeque;
        for( const auto &p : refit_peaks )
          peakdeque.push_back( std::make_shared<const PeakDef>(p) );
        
        newmeas->setPeaks( peakdeque, {newspec->sample_number()} );
      }catch( std::exception &e )
      {
        cerr << "Unexpected exception re-fitting peaks doing hard background subtract: "
             << e.what() << endl;
      }//try / catch to fit peaks
    }//if( we need to refit peaks )

    // Carry over the analysis tool states the displayed foreground samples use (saving any changes
    //  first), as the background subtracted spectrum continues the same analysis.
    syncToolStatesToForegroundSpecMeas();
    const set<int> &fore_samples = displayedSamples( SpecUtils::SpectrumType::Foreground );
    for( int i = 0; i < static_cast<int>(SpecMeas::ToolState::NumToolStates); ++i )
    {
      const SpecMeas::ToolState type = static_cast<SpecMeas::ToolState>( i );
      const shared_ptr<const rapidxml::xml_document<char>> state = m_dataMeasurement->toolState( type, fore_samples );
      if( state && state->first_node() )
        newmeas->setToolState( type, {newspec->sample_number()}, SampleKeyedToolStates::cloneToDoc( state->first_node() ) );
    }//for( loop over tool types )

    // Get rid of the previously displayed background if there was one
    setSpectrum( nullptr, {}, SpecUtils::SpectrumType::Background, {} );
    
    
    auto header = m_fileManager->addFile( newmeas->filename(), newmeas );
    SpectraFileModel *filemodel = m_fileManager->model();
    auto index = filemodel->index( header );
    m_fileManager->displayFile( index.row(), newmeas,
                                SpecUtils::SpectrumType::Foreground,
                                false, false,
                                SpecMeasManager::VariantChecksToDo::None );
  }catch( std::exception &e )
  {
    passMessage( "There was an error loading the newly created spectrum file, sorry:"
                + string(e.what()),
                WarningWidget::WarningMsgHigh );
  }//try / catch
  
}//finishHardBackgroundSub();



void InterSpec::setXAxisSlider( const bool show, const bool addUndoRedo )
{
  UserPreferences::setPreferenceValue( "ShowXAxisSlider", show, this );
  m_showXAxisSliderItems[0]->setHidden( show );
  m_showXAxisSliderItems[1]->setHidden( !show );
  
  if( show )
  {
    //Default to compact x-axis.
    if( m_compactXAxisItems[0] )
      m_compactXAxisItems[0]->setHidden( true );
    if( m_compactXAxisItems[1] )
      m_compactXAxisItems[1]->setHidden( false );
    
    m_timeSeries->setCompactAxis( true );
  }else
  {
    //Go back to whatever the user wants/selects
    const bool makeCompact = UserPreferences::preferenceValue<bool>( "CompactXAxis", this );
    
    if( m_compactXAxisItems[0] )
      m_compactXAxisItems[0]->setHidden( makeCompact );
    if( m_compactXAxisItems[1] )
      m_compactXAxisItems[1]->setHidden( !makeCompact );
    
    m_spectrum->setCompactAxis( makeCompact ); // This shouldn't be necessary, but JIC
    m_timeSeries->setCompactAxis( makeCompact );
  }//show /hide
  
  m_spectrum->showXAxisSliderChart( show );
  
  
  if( addUndoRedo && m_undo )
  {
    m_undo->addUndoRedoStep( [this,show](){ setXAxisSlider(!show, false); },
                            [this,show](){ setXAxisSlider(show, false); },
                            "Show x-axis slider" );
  }//if( m_undo && (wasLogY != logy) )
}//void setXAxisSlider( bool show )


void InterSpec::setLegendShowsTitles( const bool show, const bool addUndoRedo )
{
  // The preference, not the chart, since the chart's header button changes the chart before calling this
  const bool wasShown = UserPreferences::preferenceValue<bool>( "LegendShowsTitles", this );
  UserPreferences::setPreferenceValue( "LegendShowsTitles", show, this );
  if( m_legendTitlesItems[0] )
    m_legendTitlesItems[0]->setHidden( show );
  if( m_legendTitlesItems[1] )
    m_legendTitlesItems[1]->setHidden( !show );
  m_spectrum->setLegendShowsTitles( show );
  
  if( addUndoRedo && m_undo && (wasShown != show) )
  {
    m_undo->addUndoRedoStep( [this,show](){ setLegendShowsTitles( !show, false ); },
                             [this,show](){ setLegendShowsTitles( show, false ); },
                             "Legend shows titles" );
  }//if( addUndoRedo && m_undo )
}//void setLegendShowsTitles( const bool show, const bool addUndoRedo )


void InterSpec::setCompactLegend( const bool compact, const bool addUndoRedo )
{
  const bool wasCompact = UserPreferences::preferenceValue<bool>( "CompactLegend", this );
  UserPreferences::setPreferenceValue( "CompactLegend", compact, this );
  if( m_compactLegendItems[0] )
    m_compactLegendItems[0]->setHidden( compact );
  if( m_compactLegendItems[1] )
    m_compactLegendItems[1]->setHidden( !compact );
  m_spectrum->setCompactLegend( compact );
  
  if( addUndoRedo && m_undo && (wasCompact != compact) )
  {
    m_undo->addUndoRedoStep( [this,compact](){ setCompactLegend( !compact, false ); },
                             [this,compact](){ setCompactLegend( compact, false ); },
                             "Compact legend" );
  }//if( addUndoRedo && m_undo )
}//void setCompactLegend( const bool compact, const bool addUndoRedo )


void InterSpec::setXAxisCompact( bool compact )
{
  const bool wasCompact = m_spectrum->isAxisCompacted();
  
  UserPreferences::setPreferenceValue( "CompactXAxis", compact, this );
  
  if( m_compactXAxisItems[0] )
    m_compactXAxisItems[0]->setHidden( compact );
  if( m_compactXAxisItems[1] )
    m_compactXAxisItems[1]->setHidden( !compact );
  
  m_spectrum->setCompactAxis( compact );
  m_timeSeries->setCompactAxis( compact );
  
  if( m_undo && (wasCompact != compact) )
  {
    m_undo->addUndoRedoStep( [this,compact](){ setXAxisCompact(!compact); },
                            [this,compact](){ setXAxisCompact(compact); },
                            "Set x-axis compact" );
  }//if( m_undo && (wasLogY != logy) )
}//void setXAxisCompact( bool compact )


void InterSpec::setShowYAxisScalers( bool show )
{
  const bool hasSecond = (m_secondDataMeasurement || m_backgroundMeasurement);
  
  assert( m_showYAxisScalerItems[0] );
  assert( m_showYAxisScalerItems[1] );
  
  m_showYAxisScalerItems[0]->setHidden( show );
  m_showYAxisScalerItems[1]->setHidden( !show );
  
  const bool wasShowing = m_spectrum->yAxisScalersIsVisible();
  m_spectrum->showYAxisScalers( show );
  
  try
  {
    UserPreferences::setPreferenceValue( "ShowYAxisScalers", show, this );
  }catch( std::exception &e )
  {
    cerr << "InterSpec::setShowYAxisScalers: Got exception setting pref: " << e.what() << endl;
    assert( 0 );
  }
  
  if( m_undo && (wasShowing != show) )
  {
    m_undo->addUndoRedoStep( [this,show](){ setShowYAxisScalers(!show); },
                            [this,show](){ setShowYAxisScalers(show); },
                            "Show y-axis scalers" );
  }//if( m_undo && (wasLogY != logy) )
}//void setShowYAxisScalers( bool show )



ReferencePhotopeakDisplay *InterSpec::referenceLinesWidget()
{
  return m_referencePhotopeakLines.get();
}

IsotopeSearchByEnergy *InterSpec::nuclideSearch()
{
  return m_nuclideSearch.get();
}//IsotopeSearchByEnergy *nuclideSearch();


PeakInfoDisplay *InterSpec::peakInfoDisplay()
{
  return m_peakInfoDisplay.get();
}//PeakInfoDisplay *peakInfoDisplay();


#if( defined(WIN32) && BUILD_AS_ELECTRON_APP )
  //When users drag files from Outlook on windows into the app
  //  you can call the following functions
void InterSpec::dragEventWithFileContentsStarted()
{
  //Set JS variable to indicate that this isnt a normal file drop on the browser
  doJavaScript( "window._IS.DropFileContents=true;" );
}


void InterSpec::dragEventWithFileContentsFinished()
{ 
  doJavaScript( "window._IS.DropFileContents=false;"
               "var u=document.getElementById('Uploader'); if(u) u.remove();"
               "window._IS.IsDragging=false;" );
}

#endif ///#if( defined(WIN32) && BUILD_AS_ELECTRON_APP )


void InterSpec::addPeakLabelSubMenu( PopupDivMenu *parentWidget )
{
  PopupDivMenu *menu = parentWidget->addPopupMenuItem( WString::tr("app-mi-view-peak-labels"),
                                                        "InterSpec_resources/images/tag.svg" );
  
  // Make a lamda to do work of connecting signals, and undo/redo
  auto setupLabelCbCallbacks = [this]( const PeakLabelType label, WCheckBox *cb ){
    
    cb->checked().connect( this, [this, label](){ m_spectrum->setShowPeakLabel( label, true ); } );
    cb->unChecked().connect( this, [this, label](){ m_spectrum->setShowPeakLabel( label, false ); } );
    
    // FIXME: for some reason undoing things wont change the checkbox state, for first undo, but if you undo/redo/undo it does/  Not totally sure why.
    const auto set_checked = [this,label,cb](){
      cb->setChecked( true );
      // emitting checked() signal, instead of calling `m_spectrum->setShowPeakLabel(label,true);`
      //  to keep `nuc_energy_cb` state consistent.
      cb->checked().emit();
    };
    
    const auto set_unchecked = [this,label,cb](){
      cb->setChecked( false );
      cb->unChecked().emit(); //See comment in `set_checked`
    };
    
    const auto undo_uncheck = [this,set_checked,set_unchecked](){
      if( m_undo )
        m_undo->addUndoRedoStep( set_checked, set_unchecked, "Hide peak label" );
    };
    const auto undo_check = [this,set_checked,set_unchecked](){
      if( m_undo )
        m_undo->addUndoRedoStep( set_unchecked, set_checked, "Show peak label" );
    };
    
    cb->checked().connect( this, undo_check );
    cb->unChecked().connect( this, undo_uncheck );
  };//auto setupLabelCbCallbacks
  
  WCheckBox *cb = new WCheckBox( WString::tr("app-mi-view-lbl-usr") );
  // We will show user labels by default.  Set before addWidget(), which is where a native menu
  //  reads the initial state from - setChecked() afterwards emits nothing for it to notice.
  cb->setChecked(true);
  PopupDivMenuItem *item = menu->addWidget( cb );
  m_spectrum->setShowPeakLabel( PeakLabelType::ShowPeakUserLabel, true );
  setupLabelCbCallbacks( PeakLabelType::ShowPeakUserLabel, cb );
  
  cb = new WCheckBox( WString::tr("app-mi-view-lbl-peak-en") );
  cb->setChecked(false);
  item = menu->addWidget( cb );
  setupLabelCbCallbacks( PeakLabelType::ShowPeakEnergyLabel, cb );
  
  cb = new WCheckBox( WString::tr("app-mi-view-lbl-nuc-nm") );
  cb->setChecked(false);
  item = menu->addWidget( cb );
  setupLabelCbCallbacks( PeakLabelType::ShowPeakNuclideLabel, cb );
  
  WCheckBox *nuc_energy_cb = new WCheckBox( WString::tr("app-mi-view-lbl-nuc-en") );
  nuc_energy_cb->setChecked(false);
  nuc_energy_cb->disable();  //before addWidget(), for the same reason as the check state above
  item = menu->addWidget( nuc_energy_cb );
  
  // enable()/disable()/setUnChecked() emit nothing, so a native menu item would not hear about any
  //  of this - hence syncNativeMenuCheckBox() (a no-op for the HTML menus).
  cb->checked().connect( nuc_energy_cb, [nuc_energy_cb](){
    nuc_energy_cb->enable();
    syncNativeMenuCheckBox( nuc_energy_cb );
  } );
  cb->unChecked().connect( nuc_energy_cb, [nuc_energy_cb](){
    nuc_energy_cb->setUnChecked();
    nuc_energy_cb->disable();
    syncNativeMenuCheckBox( nuc_energy_cb );
  } );
  setupLabelCbCallbacks( PeakLabelType::ShowPeakNuclideEnergies, nuc_energy_cb );
}//void addPeakLabelMenu( Wt::WContainerWidget *menuDiv )



void InterSpec::addAboutMenu( Wt::WWidget *parent )
{
  if( m_helpMenuPopup )
    return;
  
  PopupDivMenu *parentMenu = dynamic_cast<PopupDivMenu *>( parent );
  WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>( parent );
  if( !parentMenu && !menuDiv )
    throw runtime_error( "InterSpec::addAboutMenu(): parent passed in"
                         " must be a PopupDivMenu  or WContainerWidget" );

  if( menuDiv )
  {
    WPushButton *button = menuDiv->addNew<WPushButton>( WString::tr("app-menu-help") );
    button->addStyleClass( "MenuLabel" );
    m_helpMenuPopup = makeAppLevelMenu( button );
#if( USING_ELECTRON_NATIVE_MENU )
    //The native menu bar puts its Window menu just before this one.
    m_helpMenuPopup->setNativeMenuRole( "help" );
#endif
  }else
  {
    m_helpMenuPopup = parentMenu->addPopupMenuItem( WString::tr("app-menu-help") );
  }//if( menuDiv ) / else
  
  PopupDivMenuItem *item = m_helpMenuPopup->addMenuItem( WString::tr("app-mi-help-welcome") );
  item->triggered().connect( this, [this](){ showWelcomeDialog( true ); } );

  m_helpMenuPopup->addSeparator();
  
  item = m_helpMenuPopup->addMenuItem( WString::tr("app-mi-help-contents"),
                                      "InterSpec_resources/images/help_minimal.svg");
  
  item->triggered().connect( this, [](){ HelpSystem::createHelpWindow( string("getting-started") ); } );

  Wt::WMenuItem *notifications = m_helpMenuPopup->addMenuItem( WString::tr("app-mi-help-notif-log"),
                                                  "InterSpec_resources/images/log_file_small.png");
  notifications->triggered().connect( this, &InterSpec::showWarningsWindow );

  m_helpMenuPopup->addSeparator();
  PopupDivMenu *subPopup = m_helpMenuPopup->addPopupMenuItem( WString::tr("app-mi-help-opts"),
                                                      "InterSpec_resources/images/cog_small.png" );
    
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  
  // Note: we will associate the WCheckBox's with a option, to set their checked state,
  //       BEFORE adding to the menu - so this way macOS native menus will pickup the
  //       correct values.
  WCheckBox *cb = new WCheckBox( WString::tr("app-mi-help-pref-auto-store") );
  UserPreferences::associateWidget( "AutoSaveSpectraToDb", cb, this );
  item = subPopup->addWidget( cb );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-auto-store"), showToolTips );
  
  
  cb = new WCheckBox( WString::tr("app-mi-help-pref-check-prev") );
  UserPreferences::associateWidget( "CheckForPrevOnSpecLoad", cb, this );
  item = subPopup->addWidget( cb );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-check-prev"), showToolTips );
  
  
  if( !isMobile() )
  {
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-show-tt") );
    UserPreferences::associateWidget( "ShowTooltips", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-show-tt"),
                                true );
    checkbox->checked().connect( this, [this](){ toggleToolTip( true ); } );
    checkbox->unChecked().connect( this, [this](){ toggleToolTip( false ); } );
  }//if( !isMobile() )

  {//begin add "AskPropagatePeaks" to menu
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-prop-peak") );
    UserPreferences::associateWidget( "AskPropagatePeaks", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-prop-peak"),
                                 true );
  }//end add "AskPropagatePeaks" to menu


  {//begin add "AskPreserveEnergyCal" to menu
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-preserve-ene-cal") );
    UserPreferences::associateWidget( "AskPreserveEnergyCal", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-preserve-ene-cal"),
                                 true );
  }//end add "AskPreserveEnergyCal" to menu


  {//begin add "AutoAcceptFitSourcesPeaks"
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-auto-accept-fit-sources") );
    UserPreferences::associateWidget( "AutoAcceptFitSourcesPeaks", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-auto-accept-fit-sources"),
                                 showToolTips );
  }//end add "AutoAcceptFitSourcesPeaks"


  {//begin add "DisplayBecquerel"
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-disp-bq") );
    UserPreferences::associateWidget( "DisplayBecquerel", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-disp-bq"),
                                 true );
  }//end add "DisplayBecquerel"
    
  {//begin add "LoadDefaultDrf"
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-def-drfs") );
    UserPreferences::associateWidget( "LoadDefaultDrf", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-def-drfs"),
                                true );
  }//end add "LoadDefaultDrf"

  {//begin add "AutoDetectPeakSkew"
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-auto-skew") );
    UserPreferences::associateWidget( "AutoDetectPeakSkew", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-auto-skew"), true );
  }//end add "AutoDetectPeakSkew"
  
  InterSpecApp *app = dynamic_cast<InterSpecApp *>(wApp);
  if( app && app->isTablet() )
  {
    WCheckBox *checkbox = new WCheckBox( WString::tr("app-mi-help-pref-desktop") );
    UserPreferences::associateWidget( "TabletUseDesktopMenus", checkbox, this );
    item = subPopup->addWidget( checkbox );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-desktop"),
                                true );
    
    const WString msg = WString("{1}"
    "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id, {name:'miscSignal'}, 'clearSession');"
    "try{this.parentElement.parentElement.remove();}catch(e){}return false;\" "
    "class=\"clearsession\"><span class=\"clearsessiontxt\">{2}</span></div>")
      .arg( WString::tr("warn-desktop-disp-switch") )
      .arg( WString::tr("warn-desktop-disp-switch-refresh") );
    
    checkbox->checked().connect( this, [this, msg](){ m_warnings->addMessageUnsafe( msg, WarningWidget::WarningMsgShowOnBoardRiid, 5000 ); } );
    checkbox->unChecked().connect( this, [this, msg](){ m_warnings->addMessageUnsafe( msg, WarningWidget::WarningMsgShowOnBoardRiid, 5000 ); } );
  }//if( is tablet )
  
  WCheckBox *autoDarkCb = new WCheckBox( WString::tr("app-mi-help-pref-auto-dark") );
  UserPreferences::associateWidget( "AutoDarkFromOs", autoDarkCb, this );
  item = subPopup->addWidget( autoDarkCb );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-auto-dark"),
                              true );
  
  m_preferences->addCallbackWhenChanged( "AutoDarkFromOs", std::bind([](){
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
      viewer->doJavaScript( "try{ Wt.WT.DetectOsColorThemeJs('" + viewer->id() + "'); }"
                            "catch(e){ console.error('Error with DetectOsColorThemeJs:',e); }" );
  }) );
  
	item = subPopup->addMenuItem( WString::tr("app-mi-help-pref-theme") );
	item->triggered().connect( this, [this](){ showColorThemeWindow(); } );

#if( USE_USER_LIBRARY )
  // Packages of shared data (detector efficiencies, presets, templates, ...): not an everyday tool,
  //  so it lives with the options rather than in the main menus.
  if( UserLibrary::available() )
  {
    item = subPopup->addMenuItem( WString::tr("app-mi-help-pref-packages") );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-packages"), showToolTips );
    item->triggered().connect( this, [this](){ showUserLibrary(); } );
  }
#endif

#if( PROMPT_USER_BEFORE_LOADING_PREVIOUS_STATE )
  subPopup->addSeparator();
  WCheckBox *promptOnLoad = new WCheckBox( WString::tr("app-mi-help-pref-prompt-prev") );
  UserPreferences::associateWidget( "PromptStateLoadOnStart", promptOnLoad, this );
  item = subPopup->addWidget( promptOnLoad );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-prompt-prev"), showToolTips );
  
  WCheckBox *doLoad = new WCheckBox( WString::tr("app-mi-help-pref-load-prev") );
  UserPreferences::associateWidget( "LoadPrevStateOnStart", doLoad, this );
  item = subPopup->addWidget( doLoad );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-help-pref-load-prev"), showToolTips );
#endif
  
  
  //Check for multiple languages, and if so, add a menu to let the user select
  const set<string> &languages = InterSpecApp::languagesAvailable();
  if( languages.size() > 1 )
  {
    const string langPref = UserPreferences::preferenceValue<string>("Language", this);
      
    m_languagesSubMenu = m_helpMenuPopup->addPopupMenuItem( WString::tr("app-mi-help-language")  );
    
    item = m_languagesSubMenu->addMenuItem( WString::fromUTF8("Default") );
    if( langPref == "" )
      item->addStyleClass( "CurrentLanguage" );
    item->triggered().connect( this, [this](){ changeLocale( "" ); } );
    
    
    for( const string &lang : languages )
    {
      string label = lang;
      
      vector<string> parts;
      SpecUtils::split( parts, lang, "-" );
      
      const WLocale &currentLocale = wApp->locale();
      const string &lang_code = !parts.empty() ? parts[0] : lang;
      if( !lang_code.empty() )
      {
        const Wt::LocalizedString language
                = wApp->messageResourceBundle().resolveKey( currentLocale, "lang-" + lang_code );
        if( language.success )
          label = language.value;
      }//if( !lang_code.empty() )

      if( (parts.size() > 1) && !parts[1].empty() )
      {
        const Wt::LocalizedString country
                = wApp->messageResourceBundle().resolveKey( currentLocale, "country-" + parts[1] );
        if( country.success )
          label += ", " + country.value;
      }//if( (parts.size() > 1) && !parts[1].empty() )
      
      item = m_languagesSubMenu->addMenuItem( label );
      if( langPref == lang )
        item->addStyleClass( "CurrentLanguage" );
      item->triggered().connect( this, [this, lang](){ changeLocale( lang ); } );
    }//for( const string &lang : languages )
  }//if( languages.size() > 1 )
  
#if( BUILD_AS_OSX_APP || ELECTRON_NATIVE_APP_MENU )
  //When there is a native application menu, "About InterSpec" is in it instead.
  const bool addAboutInterSpec = !InterSpecApp::isPrimaryWindowInstance();
#else
    const bool addAboutInterSpec = true;
#endif
  
  if( addAboutInterSpec )
  {
    m_helpMenuPopup->addSeparator();
    item = m_helpMenuPopup->addMenuItem( WString::tr("app-mi-help-about") );
    item->triggered().connect( this, &InterSpec::showLicenseAndDisclaimersWindow );
  }

}//void addAboutMenu( Wt::WContainerWidget *menuDiv )


void InterSpec::toggleToolTip( const bool showToolTips )
{
  // Toggle all RespectPreference tooltips via client-side JS.
  // Widgets with 'canDisableTt' have Wt's ToolTip.js attached as el.toolTip;
  // setVisibilityParams(forceShow, showOnHover) controls visibility without server round-trips.
  wApp->doJavaScript(
    "document.querySelectorAll('.canDisableTt').forEach(function(el){"
      "if(el.toolTip){"
        "el.toolTip.setVisibilityParams(false,"
        + std::string( showToolTips ? "true" : "false" ) + ");"
      "}"
    "});"
  );
}//void toggleToolTip( const bool showToolTips )



const std::set<int> &InterSpec::displayedSamples( SpecUtils::SpectrumType type ) const
{
  static const std::set<int> empty;
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
    {
      if( !m_dataMeasurement )
        return empty;
      return m_displayedSamples;
    }//case SpecUtils::SpectrumType::Foreground:

    case SpecUtils::SpectrumType::SecondForeground:
    {
      if( !m_secondDataMeasurement )
        return empty;
      return m_sectondForgroundSampleNumbers;
    }//case SpecUtils::SpectrumType::SecondForeground:

    case SpecUtils::SpectrumType::Background:
    {
      if( !m_backgroundMeasurement )
        return empty;
      return m_backgroundSampleNumbers;
    }//case SpecUtils::SpectrumType::Background:
  }//switch( type )

  throw runtime_error( "InterSpec::displayedSamples(...) - Serious Badness" );

  return empty;  //keep compiler from complaining
}//const std::set<int> &displayedSamples( SpecUtils::SpectrumType spectrum_type ) const


std::shared_ptr<const SpecMeas> InterSpec::measurment( SpecUtils::SpectrumType type ) const
{
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      return m_dataMeasurement;
    case SpecUtils::SpectrumType::SecondForeground:
      return m_secondDataMeasurement;
    case SpecUtils::SpectrumType::Background:
      return m_backgroundMeasurement;
  }//switch( type )

  return std::shared_ptr<const SpecMeas>();
}//measurment(...)


std::shared_ptr<SpecMeas> InterSpec::measurment( SpecUtils::SpectrumType type )
{
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      return m_dataMeasurement;
    case SpecUtils::SpectrumType::SecondForeground:
      return m_secondDataMeasurement;
    case SpecUtils::SpectrumType::Background:
      return m_backgroundMeasurement;
  }//switch( type )

  return std::shared_ptr<SpecMeas>();
}//std::shared_ptr<SpecMeas> measurment( SpecUtils::SpectrumType spectrum_type )


#if( USE_DB_TO_STORE_SPECTRA )
Wt::Dbo::ptr<UserFileInDb> InterSpec::measurementFromDb( const SpecUtils::SpectrumType type,
                                                          const bool update )
{
  Wt::Dbo::ptr<UserFileInDb> answer;
  
  SpectraFileModel *fileModel = m_fileManager->model();
  std::shared_ptr<SpecMeas> meas = measurment( type );
  if( !meas )
    return answer;
  
  WModelIndex index = fileModel->index( meas );
  if( !index.isValid() )
    return answer;
    
  shared_ptr<SpectraFileHeader> header = fileModel->fileHeader( index.row() );
  if( !header )
    return answer;
  
  answer = header->dbEntry();
  
  // The entry may have been deleted from the database (e.g., the state it was part of was removed)
  if( answer && answer.isTransient() )
  {
    header->clearDbEntry();
    answer.reset();
  }
  
  if( answer && !meas->modified() )
    return answer;
    
  if( update )
    header->saveToDatabase( meas );
    
  return header->dbEntry();
}//Wt::Dbo::ptr<UserFileInDb> measurementFromDb( SpecUtils::SpectrumType type, bool update );
#endif //#if( USE_DB_TO_STORE_SPECTRA )

std::shared_ptr<const SpecUtils::Measurement> InterSpec::displayedHistogram( SpecUtils::SpectrumType spectrum_type ) const
{
  switch( spectrum_type )
  {
    case SpecUtils::SpectrumType::Foreground:
      return m_spectrum->data();
    case SpecUtils::SpectrumType::SecondForeground:
      return m_spectrum->secondData();
    case SpecUtils::SpectrumType::Background:
      return m_spectrum->background();
//  m_spectrum->continuum();
  }//switch( spectrum_type )

  throw runtime_error( "InterSpec::displayedHistogram(...): invalid input arg" );

  return std::shared_ptr<const SpecUtils::Measurement>();
}//displayedHistogram(...)


void InterSpec::saveChartToImg( const bool spectrum, const bool asPng )
{
  std::shared_ptr<const SpecMeas> spec = measurment(SpecUtils::SpectrumType::Foreground);
  string filename = (spec ? spec->filename() : string("spectrum"));
  const string ext = SpecUtils::file_extension(filename);
  if( !ext.empty() && (ext.size() <= filename.size()) )
    filename = filename.substr(0,filename.size()-ext.size());
  if( filename.empty() )
    filename = "spectrum";
  if( !spectrum )
    filename += "_timechart";
  
  auto localtime = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
  localtime += wApp->environment().timeZoneOffset();
  
  std::string timestr = SpecUtils::to_iso_string( localtime );
  auto ppos = timestr.find('.');
  if( ppos != string::npos )
    timestr = timestr.substr(0,ppos);
  filename += "_" + timestr + (asPng ? ".png" : ".svg");


  string illegal_chars = "\\/:?\"<>|";
  SpecUtils::erase_any_character( filename, illegal_chars.c_str() );

  if( spectrum )
  {
    m_spectrum->saveChartToImg( filename, asPng );
  }else
  {
    m_timeSeries->saveChartToImg( filename, asPng );
  }
}//saveSpectrumToPng()


namespace
{
  /** The developer switch documented at InterSpec::renderPaintedImage: "", "server", or "browser". */
  std::string dev_chart_image_path()
  {
    const char * const value = std::getenv( "INTERSPEC_CHART_IMAGE_PATH" );
    return value ? std::string( value ) : std::string();
  }


  /** If the chart captures should be drawn on the server rather than captured from the D3 charts:
   always in builds with no browser, else only by the developer switch.
   */
  bool paint_chart_images()
  {
#if( NO_WT_HTTP_SERVER )
    return true;
#else
    const std::string path = dev_chart_image_path();
    return (path == "server") || (path == "browser");
#endif
  }//paint_chart_images()


  /** The size of a server-drawn chart: about that of the chart in a desktop window, scaled down to
   `maxLongestSide` (if positive).
   */
  std::pair<int,int> painted_chart_size( const int maxLongestSide )
  {
    int width = 1200, height = 600;
    if( (maxLongestSide > 0) && (maxLongestSide < width) )
    {
      height = std::max( 1, (height * maxLongestSide) / width );
      width = maxLongestSide;
    }
    return { width, height };
  }//painted_chart_size(...)


  /** The color around a server-drawn chart: the theme's chart margin color, else its chart
   background, else white.
   */
  WColor chart_image_background( const ColorTheme *theme )
  {
    if( theme && ColorTheme::isVisible( theme->spectrumChartMargins ) )
      return theme->spectrumChartMargins;
    if( theme && ColorTheme::isVisible( theme->spectrumChartBackground ) )
      return theme->spectrumChartBackground;
    return WColor( 255, 255, 255 );
  }//chart_image_background(...)


  /** The theme to draw charts for images with; see ColorTheme::themeForImage(...). */
  std::shared_ptr<const ColorTheme> chart_image_theme( const std::shared_ptr<const ColorTheme> &theme )
  {
    return ColorTheme::themeForImage( theme, SpecUtils::append_path( wApp->docRoot(), "InterSpec_resources" ) );
  }//chart_image_theme(...)
}//namespace


ClientImageRasterizer *InterSpec::clientImageRasterizer()
{
  if( m_beingDestructed )
    return nullptr;

  if( !m_clientImageRasterizer )
    m_clientImageRasterizer = std::make_unique<ClientImageRasterizer>();
  return m_clientImageRasterizer.get();
}//clientImageRasterizer()


void InterSpec::renderPaintedImage( const int width, const int height, const std::string &format,
                                    const Wt::WColor &background,
                                    std::function<void( Wt::WPaintDevice & )> paint,
                                    SpectrumChartImage::ImageCallback callback )
{
  if( !callback )
    throw std::logic_error( "renderPaintedImage: no callback" );

  const auto fail = [&callback]( const std::string &message ){
    SpectrumChartImage::ImageResult result;
    result.error = message;
    callback( std::move( result ) );
  };

  if( !paint || (width <= 0) || (height <= 0) )
  {
    fail( "Invalid image request." );
    return;
  }

  // A raster renderer draws on the server, right here.  (The callback is called outside the try, so
  //  an exception from it can not lead to a second call.)
  const bool skip_renderer = (dev_chart_image_path() == "browser");
  if( (format != "svg") && SpectrumChartImage::canRenderRaster() && !skip_renderer )
  {
    std::optional<SpectrumChartImage::ImageResult> rendered;
    try
    {
      const std::string image = SpectrumChartImage::renderImage( width, height, format, paint, background );

      rendered.emplace();
      rendered->base64 = Wt::Utils::base64Encode( image, false );
      rendered->mime_type = (format == "jpeg") ? "image/jpeg" : "image/png";
      rendered->width = width;
      rendered->height = height;
    }catch( std::exception &e )
    {
      // E.g., Direct2D refusing to start on this thread; the browser may still be able to.
      Wt::log("error") << "Rendering a " << format << " image on the server failed: " << e.what();
      if( !ClientImageRasterizer::clientUnavailableReason().empty() )
      {
        fail( std::string( "Rendering the image failed: " ) + e.what() );
        return;
      }
    }//try / catch

    if( rendered )
    {
      callback( std::move( *rendered ) );
      return;
    }
  }//if( the server can draw this )

  // SVG, either as requested, or for the browser to rasterize; both go through the rasterizer, so
  //  they get the same checks and font default (an "svg" result needs no browser).
  ClientImageRasterizer * const rasterizer = clientImageRasterizer();
  if( !rasterizer )
  {
    fail( "The session is ending." );
    return;
  }

  std::string svg;
  try
  {
    svg = SpectrumChartImage::renderImage( width, height, "svg", paint );
  }catch( std::exception &e )
  {
    fail( std::string( "Drawing the image failed: " ) + e.what() );
    return;
  }

  rasterizer->rasterizeSvg( std::move( svg ), format, width, height, background, std::move( callback ) );
}//renderPaintedImage(...)


void InterSpec::captureSpectrumImage( const std::string &format, int maxLongestSide,
                                       std::optional<std::pair<double,double>> energyRange,
                                       std::optional<bool> yAxisLog,
                                       std::optional<bool> backgroundSubtract,
                                       SpectrumChartImage::ImageCallback callback )
{
  if( !m_spectrum )
    throw std::runtime_error( "captureSpectrumImage: no spectrum display available" );

  if( !paint_chart_images() )
  {
    m_spectrum->captureChartImage( format, maxLongestSide, energyRange, yAxisLog,
                                   backgroundSubtract, std::move( callback ) );
    return;
  }

  // Draw what the browser's chart would show.
  SpectrumChartImage::SpectrumOptions options;
  options.foreground = displayedHistogram( SpecUtils::SpectrumType::Foreground );
  options.background = displayedHistogram( SpecUtils::SpectrumType::Background );
  options.secondary = displayedHistogram( SpecUtils::SpectrumType::SecondForeground );
  options.background_scale = displayScaleFactor( SpecUtils::SpectrumType::Background );
  options.secondary_scale = displayScaleFactor( SpecUtils::SpectrumType::SecondForeground );
  options.peaks = m_peakModel ? m_peakModel->peaks() : nullptr;
  if( m_referencePhotopeakLines )
  {
    for( const ReferenceLineInfo &lines : m_referencePhotopeakLines->showingNuclides() )
      options.reference_lines.push_back( std::make_shared<ReferenceLineInfo>( lines ) );
  }

  if( energyRange )
  {
    options.energy_range = energyRange;
  }else
  {
    double xmin = 0.0, xmax = 0.0, ymin = 0.0, ymax = 0.0;
    displayedSpectrumRange( xmin, xmax, ymin, ymax );
    if( xmax > xmin )
      options.energy_range = std::make_pair( xmin, xmax );
  }

  options.log_y = yAxisLog.value_or( m_spectrum->yAxisIsLog() );
  options.background_subtract = backgroundSubtract.value_or( m_spectrum->backgroundSubtract() );
  options.theme = chart_image_theme( getColorTheme() );

  options.legend_shows_titles = m_spectrum->legendShowsTitles();
  options.compact_legend = m_spectrum->compactLegend();
  if( options.legend_shows_titles )
  {
    options.foreground_legend_title = spectrumLegendInfo( SpecUtils::SpectrumType::Foreground ).first;
    options.background_legend_title = spectrumLegendInfo( SpecUtils::SpectrumType::Background ).first;
    options.secondary_legend_title = spectrumLegendInfo( SpecUtils::SpectrumType::SecondForeground ).first;
  }//if( options.legend_shows_titles )

  const std::pair<int,int> size = painted_chart_size( maxLongestSide );
  renderPaintedImage( size.first, size.second, format, chart_image_background( options.theme.get() ),
                      [options]( Wt::WPaintDevice &device ){ SpectrumChartImage::paintSpectrum( device, options ); },
                      std::move( callback ) );
}//captureSpectrumImage(...)


void InterSpec::captureTimeChartImage( const std::string &format, int maxLongestSide,
                                       SpectrumChartImage::ImageCallback callback )
{
  if( !m_timeSeries )
    throw std::runtime_error( "captureTimeChartImage: no time chart available" );

  if( m_timeSeries->isHidden() )
    throw std::runtime_error( "captureTimeChartImage: time chart is not visible" );

  if( !paint_chart_images() )
  {
    m_timeSeries->captureChartImage( format, maxLongestSide, std::move( callback ) );
    return;
  }

  // Draw what the browser's chart would show.
  SpectrumChartImage::TimeSeriesOptions options;
  options.meas = measurment( SpecUtils::SpectrumType::Foreground );
  if( !options.meas )
    throw std::runtime_error( "captureTimeChartImage: no foreground is loaded" );
  options.detectors = detectorsToDisplay( SpecUtils::SpectrumType::Foreground );
  options.foreground_samples = displayedSamples( SpecUtils::SpectrumType::Foreground );
  if( measurment( SpecUtils::SpectrumType::Background ) == options.meas )
    options.background_samples = displayedSamples( SpecUtils::SpectrumType::Background );
  if( measurment( SpecUtils::SpectrumType::SecondForeground ) == options.meas )
    options.secondary_samples = displayedSamples( SpecUtils::SpectrumType::SecondForeground );
  options.theme = chart_image_theme( getColorTheme() );

  const std::pair<int,int> size = painted_chart_size( maxLongestSide );
  renderPaintedImage( size.first, size.second, format, chart_image_background( options.theme.get() ),
                      [options]( Wt::WPaintDevice &device ){ SpectrumChartImage::paintTimeSeries( device, options ); },
                      std::move( callback ) );
}//captureTimeChartImage(...)


double InterSpec::displayScaleFactor( SpecUtils::SpectrumType spectrum_type ) const
{
  return m_spectrum->displayScaleFactor( spectrum_type );
}//double displayScaleFactor( SpecUtils::SpectrumType spectrum_type ) const


void InterSpec::setDisplayScaleFactor( const double sf,
                                      const SpecUtils::SpectrumType spec_type,
                                      const bool addUndoRedoStep )
{
  const double prevSF = m_spectrum->displayScaleFactor( spec_type );
  
  m_spectrum->setDisplayScaleFactor( sf, spec_type );
  m_spectrumScaleFactorChanged.emit( spec_type, sf );
  
  if( !addUndoRedoStep || !m_undo || m_undo->isInUndoOrRedo() )
    return;
  
  auto undo = [this, prevSF, spec_type, sf](){
    setDisplayScaleFactor( prevSF, spec_type, false );
    m_spectrum->yAxisScaled().emit( prevSF, sf, spec_type ); // To update the compact file manager
  };
    
  auto redo = [this, sf, spec_type, prevSF](){
    setDisplayScaleFactor( sf, spec_type, false );
    m_spectrum->yAxisScaled().emit( sf, prevSF, spec_type ); // To update the compact file manager
  };
    
  m_undo->addUndoRedoStep( undo, redo, "Change y-axis scale factor" );
}//void setDisplayScaleFactor( const double sf, SpecUtils::SpectrumType spectrum_type );


void InterSpec::handleDisplayScaleFactorChangeFromSpectrum( const double sf, const double prevSF,
                                                           const SpecUtils::SpectrumType spec_type )
{
  // This function is called when the user slides the slider on the spectrum, through the
  //  D3SpectrumDisplayDiv::yAxisScaled() signal.

  // Tell the tools that show background-scaled numbers (Flux Tool, Energy Range Sum, ...).  The
  //  CompactFileManager also emits this when it is around (it calls setDisplayScaleFactor), but it
  //  isnt always - e.g., with the tool tabs hidden - and an extra emit is harmless.
  m_spectrumScaleFactorChanged.emit( spec_type, sf );
  
  if( !m_undo || m_undo->isInUndoOrRedo() )
    return;
  
  auto undo = [this, prevSF, spec_type, sf](){
    setDisplayScaleFactor( prevSF, spec_type, false );
    m_spectrum->yAxisScaled().emit( prevSF, sf, spec_type ); // To update the compact file manager
  };
  
  auto redo = [this, sf, spec_type, prevSF](){
    setDisplayScaleFactor( sf, spec_type, false );
    m_spectrum->yAxisScaled().emit( sf, prevSF, spec_type ); // To update the compact file manager
  };
  
  m_undo->addUndoRedoStep( undo, redo, "Change y-axis scale factor" );
}//void handleDisplayScaleFactorChangeFromSpectrum(...)


float InterSpec::liveTime( SpecUtils::SpectrumType type ) const
{
  if( !measurment(type) )
    return 0.0f;
  
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      return m_spectrum->foregroundLiveTime();
    case SpecUtils::SpectrumType::SecondForeground:
      return m_spectrum->secondForegroundLiveTime();
    case SpecUtils::SpectrumType::Background:
      return m_spectrum->backgroundLiveTime();
  }//switch( type )
  
  return 0.0f;
}//float liveTime( SpecUtils::SpectrumType type ) const


int InterSpec::renderedWidth() const
{
  return m_renderedWidth;
}


int InterSpec::renderedHeight() const
{
  return m_renderedHeight;
}


OneOverR2Calc *InterSpec::createOneOverR2Calculator()
{
  if( !m_1overR2Calc )
  {
    m_1overR2Calc = AuxWindow::make<OneOverR2Calc>();
    m_1overR2Calc->finished().connect( this, [this](){ deleteOneOverR2Calc(); } );
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){ deleteOneOverR2Calc(); };
      auto redo = [this](){ createOneOverR2Calculator(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show 1/r2 calculator" );
    }
  }//if( !m_1overR2Calc )
  
  m_1overR2Calc->show();
  m_1overR2Calc->resizeToFitOnScreen();
  m_1overR2Calc->centerWindowHeavyHanded();
  
  return m_1overR2Calc.get();
}//void createOneOverR2Calculator()


void InterSpec::deleteOneOverR2Calc()
{
  if( !m_1overR2Calc )
    return;
  
  const bool do_undo = (m_undo && m_undo->canAddUndoRedoNow());
  const string state_uri = do_undo ? m_1overR2Calc->encodeStateToUrl() : string();
  
  AuxWindow::deleteAuxWindow( m_1overR2Calc.get() );
  assert( !m_1overR2Calc );
  
  if( do_undo )
  {
    auto undo = [this,state_uri](){
      OneOverR2Calc *calc = createOneOverR2Calculator();
      if( calc )
        calc->handleAppUrl( state_uri );
    };
    auto redo = [this](){ deleteOneOverR2Calc(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Hide 1/r2 calculator" );
  }//if( do_undo )
}//void deleteOneOverR2Calc()


UnitsConverterTool *InterSpec::createUnitsConverterTool()
{
  if( !m_unitsConverter )
  {
    m_unitsConverter = AuxWindow::make<UnitsConverterTool>();
    m_unitsConverter->finished().connect( this, [this](){ deleteUnitsConverterTool(); } );
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){ deleteUnitsConverterTool(); };
      auto redo = [this](){ createUnitsConverterTool(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show units converter" );
    }//if( undo )
  }//if( !m_unitsConverter )
  
  m_unitsConverter->show();
  m_unitsConverter->resizeToFitOnScreen();
  m_unitsConverter->centerWindowHeavyHanded();
  
  return m_unitsConverter.get();
}//void createUnitsConverterTool()


void InterSpec::deleteUnitsConverterTool()
{
  if( !m_unitsConverter )
    return;
  
  const bool do_undo = (m_undo && m_undo->canAddUndoRedoNow());
  const string state_uri = do_undo ? m_unitsConverter->encodeStateToUrl() : string();
  
  AuxWindow::deleteAuxWindow( m_unitsConverter.get() );
  assert( !m_unitsConverter );
  
  if( do_undo )
  {
    auto undo = [this,state_uri](){
      UnitsConverterTool *tool = createUnitsConverterTool();
      if( tool )
        tool->handleAppUrl( state_uri );
    };
    auto redo = [this](){ deleteUnitsConverterTool(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Hide units converter" );
  }//if( do_undo )
}//void deleteUnitsConverterTool()


FluxToolWindow *InterSpec::createFluxTool()
{
  if( !m_fluxTool )
  {
    m_fluxTool = AuxWindow::make<FluxToolWindow>( this );
    m_fluxTool->finished().connect( this, [this](){ deleteFluxTool(); } );
  }
  
  m_fluxTool->show();
  m_fluxTool->resizeToFitOnScreen();
  m_fluxTool->centerWindowHeavyHanded();
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ deleteFluxTool(); };
    auto redo = [this](){ createFluxTool(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show flux tool" );
  }//if( undo )
  
  return m_fluxTool.get();
}//void createFluxTool()


void InterSpec::deleteFluxTool()
{
  if( !m_fluxTool )
    return;
  
  const bool do_undo = (m_undo && m_undo->canAddUndoRedoNow());
  const string state_uri = do_undo ? m_fluxTool->encodeStateToUrl() : string();
  
  AuxWindow::deleteAuxWindow( m_fluxTool.get() );
  assert( !m_fluxTool );
  
  if( do_undo )
  {
    auto undo = [this,state_uri](){
      FluxToolWindow *flux = createFluxTool();
      if( flux )
        flux->handleAppUrl( state_uri );
    };
    auto redo = [this](){ deleteFluxTool(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Hide flux tool" );
  }//if( do_undo )
}//void deleteFluxTool();


DecayWindow *InterSpec::createDecayInfoWindow()
{
  string initial_uri;
  
  if( m_decayInfoWindow )
  {
    initial_uri = m_decayInfoWindow->encodeStateToUrl();
    m_decayInfoWindow->show(); //Brings it to the front
  }else
  {
    m_decayInfoWindow = AuxWindow::make<DecayWindow>( this );
    m_decayInfoWindow->finished().connect( this, [this](){ deleteDecayInfoWindow(); } );
  }
  
  if( m_referencePhotopeakLines )
  {
    const ReferenceLineInfo &nuc = m_referencePhotopeakLines->currentlyShowingNuclide();
    if( nuc.m_nuclide )
    {
      m_decayInfoWindow->clearAllNuclides();
      
      // TODO: We could do a little better and check the Shielding/Source Fit widget and grab those activities (and ages) if they match
      
      const bool useBq = UserPreferences::preferenceValue<bool>("DisplayBecquerel", InterSpec::instance());
      const double act = useBq ? PhysicalUnits::MBq : (1.0E-6 * PhysicalUnits::curie);
      const string actStr = useBq ? "1 MBq" : "1 uCi";
      const double hl = nuc.m_nuclide->halfLife;
      double age = hl;
      try
      {
        age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( nuc.m_input.m_age, hl );
      }catch(exception &)
      {}
      
      m_decayInfoWindow->addNuclide( nuc.m_nuclide->atomicNumber,
                         nuc.m_nuclide->massNumber,
                         nuc.m_nuclide->isomerNumber,
                         act, !useBq,
                         0.0, actStr, 5.0*age );
    }//if( nuc.nuclide )
  }//if( m_referencePhotopeakLines )
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this,initial_uri](){
      if( initial_uri.empty() )
      {
        deleteDecayInfoWindow();
      }else
      {
        DecayWindow *dialog = createDecayInfoWindow();
        if( dialog )
          dialog->handleAppUrl( initial_uri );
      }
    };
    auto redo = [this](){ createDecayInfoWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show decay tool" );
  }//if( undo )
  
  return m_decayInfoWindow.get();
}//void createDecayInfoWindow()


MakeFwhmForDrfWindow *InterSpec::fwhmFromForegroundWindow( const bool use_auto_fit_peaks )
{
  if( m_addFwhmTool )
    return m_addFwhmTool.get();
  
  m_addFwhmTool = AuxWindow::make<MakeFwhmForDrfWindow>( use_auto_fit_peaks );
  m_addFwhmTool->tool()->updatedDrf().connect( m_addFwhmTool.get(), &AuxWindow::hide );
  m_addFwhmTool->finished().connect( this, [this](){ deleteFwhmFromForegroundWindow(); } );

  // The tool applies the detector to the session itself; record it under Detector Select ->
  //  "Previous" as well.  (Detector Select, when open, records it too - harmless: the row is keyed
  //  on the hash, and a repeat only moves its last-used time.)
  m_addFwhmTool->tool()->updatedDrf().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> drf ){
    if( drf )
      DrfSelect::updateLastUsedTimeOrAddToDb( drf, user().id(), sql() );
  } );

  // Detector Select may be closed (or opened) while this tool is up, so look it up when it fires.
  m_addFwhmTool->tool()->updatedDrf().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> drf ){
    if( m_drfSelectWindow )
      m_drfSelectWindow->widget()->handleFitFwhmFinished( drf );
  } );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ deleteFwhmFromForegroundWindow(); };
    auto redo = [this,use_auto_fit_peaks](){ fwhmFromForegroundWindow(use_auto_fit_peaks); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show fit FWHM from foreground tool" );
  }//if( undo )
  
  return m_addFwhmTool.get();
}//MakeFwhmForDrfWindow *fwhmFromForegroundWindow()


void InterSpec::deleteFwhmFromForegroundWindow()
{
  if( !m_addFwhmTool )
    return;
  
  shared_ptr<MakeFwhmForDrf::ToolState> state = m_addFwhmTool->tool()->currentState();
  
  AuxWindow::deleteAuxWindow( m_addFwhmTool.get() );
  assert( !m_addFwhmTool );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this,state](){
      MakeFwhmForDrfWindow *window = fwhmFromForegroundWindow(false);
      if( window )
        window->tool()->setState( state );
      
      shared_ptr<DetectorPeakResponse> drf = m_dataMeasurement ? m_dataMeasurement->detector() : nullptr;
      if( state->m_orig_drf != drf )
      {
        m_detectorChanged.emit(state->m_orig_drf);
      }
    };
    auto redo = [this](){ deleteFwhmFromForegroundWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close fit FWHM from foreground tool" );
  }//if( do_undo )
}//void deleteFwhmFromForegroundWindow()


MakeMcResponseForDrfWindow *InterSpec::showMcResponseWindow(
                          std::shared_ptr<const DetectorPeakResponse> seed_drf )
{
  // Stored: characterizing a Flat Disk detector starts from the shape it switched off.
  const std::shared_ptr<const ceelo::GeometryDescriptor> geometry
                                            = seed_drf ? seed_drf->storedGeometry() : nullptr;

  if( m_mcResponseTool )
  {
    // Already open; re-seed its geometry when the DRF carries one (e.g. a fresh
    //  ANGLE import) so the request isn't silently dropped.
    if( geometry && m_mcResponseTool->tool() )
      m_mcResponseTool->tool()->setGeometryFromDescriptor( *geometry );
    m_mcResponseTool->show();
    m_mcResponseTool->centerWindowHeavyHanded();
    return m_mcResponseTool.get();
  }//if( m_mcResponseTool )

  m_mcResponseTool = AuxWindow::make<MakeMcResponseForDrfWindow>( seed_drf );
  m_mcResponseTool->tool()->updatedDrf().connect( m_mcResponseTool.get(), &AuxWindow::hide );
  m_mcResponseTool->finished().connect( this, [this](){ deleteMcResponseWindow(); } );

  // As for the FWHM tool above: the tool applies the detector itself, so record it as a "Previous"
  //  detector here.
  m_mcResponseTool->tool()->updatedDrf().connect( this, [this]( std::shared_ptr<DetectorPeakResponse> drf ){
    if( drf )
      DrfSelect::updateLastUsedTimeOrAddToDb( drf, user().id(), sql() );
  } );

  m_mcResponseTool->tool()->updatedDrf().connect( this,
                      [this]( std::shared_ptr<DetectorPeakResponse> drf ){
    if( m_drfSelectWindow )
      m_drfSelectWindow->widget()->handleMcResponseFinished( drf );
  } );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ deleteMcResponseWindow(); };
    auto redo = [this,seed_drf](){ showMcResponseWindow( seed_drf ); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show characterize-by-MC tool" );
  }//if( undo )

  return m_mcResponseTool.get();
}//MakeMcResponseForDrfWindow *showMcResponseWindow(...)


void InterSpec::deleteMcResponseWindow()
{
  if( !m_mcResponseTool )
    return;

  AuxWindow::deleteAuxWindow( m_mcResponseTool.get() );
  assert( !m_mcResponseTool );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ showMcResponseWindow( nullptr ); };
    auto redo = [this](){ deleteMcResponseWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close characterize-by-MC tool" );
  }//if( undo )
}//void deleteMcResponseWindow()


DrfModifyWindow *InterSpec::showDrfModifyWindow( std::shared_ptr<DetectorPeakResponse> drf,
                                                 const bool blank_if_null )
{
  if( m_drfModifyWindow )
  {
    // The open window is editing whatever DRF it was constructed with, and this function cannot
    //  re-seat it - so a caller asking for a *different* detector must be refused rather than
    //  silently handed the wrong one.  The app-URL import then drives
    //  `DrfModifyWidget::startMcCharacterization` on what it is given, which would otherwise spend
    //  minutes of Monte Carlo on a detector the user did not just import.
    //  Refusing costs nothing: no window is created or destroyed, so no lifetime rule is touched.
    //  Closing and reopening would be worse - it discards whatever the user had typed, and kills an
    //  in-flight characterization, from a path they never associated with this dialog.
    //  Checked before showing: a refused request must leave the window exactly as it was, rather
    //  than pull an unrelated dialog to the front of whatever the user was doing.
    const DrfModifyWidget * const open_tool = m_drfModifyWindow->tool();
    const shared_ptr<const DetectorPeakResponse> open_drf = open_tool ? open_tool->originalDrf()
                                                                      : nullptr;
    if( drf && (drf != open_drf) )
    {
      // Several callers ignore the return value, so the message is what tells the user anything
      //  happened at all.
      passMessage( WString::tr("app-drf-modify-already-open"), WarningWidget::WarningMsgHigh );
      return nullptr;
    }

    m_drfModifyWindow->show();
    m_drfModifyWindow->centerWindowHeavyHanded();

    return m_drfModifyWindow.get();
  }//if( m_drfModifyWindow )

  if( !drf && !blank_if_null )
  {
    const shared_ptr<SpecMeas> foreground = measurment( SpecUtils::SpectrumType::Foreground );
    drf = foreground ? foreground->detector() : nullptr;
  }

  const std::shared_ptr<const DetectorPeakResponse> seed_drf = drf;

  m_drfModifyWindow = AuxWindow::make<DrfModifyWindow>( this, drf );
  m_drfModifyWindow->tool()->updatedDrf().connect( this,
                          [this]( std::shared_ptr<DetectorPeakResponse> new_drf ){
    if( !new_drf )
      return;

    const std::shared_ptr<SpecMeas> foreground = measurment( SpecUtils::SpectrumType::Foreground );
    const std::shared_ptr<DetectorPeakResponse> prev_drf = foreground ? foreground->detector()
                                                                      : nullptr;

    // Record it under Detector Select -> "Previous" too, the same as accepting from that dialog
    //  does; otherwise a detector finished here is gone the moment another one is chosen.
    DrfSelect::updateLastUsedTimeOrAddToDb( new_drf, user().id(), sql(), true );
    detectorChanged().emit( new_drf );

    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      // Values only - the same shape `DrfSelect::emitChangedSignal` uses.
      auto undo = [prev_drf](){ InterSpec::instance()->detectorChanged().emit( prev_drf ); };
      auto redo = [new_drf](){ InterSpec::instance()->detectorChanged().emit( new_drf ); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Modify DRF" );
    }//if( undo )
  } );
  m_drfModifyWindow->tool()->updatedDrf().connect( m_drfModifyWindow.get(), &AuxWindow::hide );
  m_drfModifyWindow->finished().connect( this, &InterSpec::deleteDrfModifyWindow );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ programmaticallyCloseDrfModifyWindow(); };
    // `blank_if_null` true: a null seed means this window was blank, not the foreground DRF.
    auto redo = [this,seed_drf](){
      showDrfModifyWindow( std::const_pointer_cast<DetectorPeakResponse>(seed_drf), true );
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show modify-DRF tool" );
  }//if( undo )

  return m_drfModifyWindow.get();
}//DrfModifyWindow *showDrfModifyWindow(...)


void InterSpec::deleteDrfModifyWindow()
{
  if( !m_drfModifyWindow )
    return;

  const std::shared_ptr<const DetectorPeakResponse> seed_drf
                                                  = m_drfModifyWindow->tool()->originalDrf();

  AuxWindow::deleteAuxWindow( m_drfModifyWindow.get() );
  assert( !m_drfModifyWindow );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // `blank_if_null` true: a null seed means this window was blank, not the foreground DRF.
    auto undo = [this,seed_drf](){
      showDrfModifyWindow( std::const_pointer_cast<DetectorPeakResponse>(seed_drf), true );
    };
    auto redo = [this](){ programmaticallyCloseDrfModifyWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close modify-DRF tool" );
  }//if( undo )
}//void deleteDrfModifyWindow()


void InterSpec::programmaticallyCloseDrfModifyWindow()
{
  if( !m_drfModifyWindow )
    return;

  // Null the member first, so `deleteDrfModifyWindow` (wired to `finished()`) early-returns rather
  //  than adding a second, recursive undo step.
  DrfModifyWindow *window = m_drfModifyWindow.get();
  m_drfModifyWindow = nullptr;
  AuxWindow::deleteAuxWindow( window );
}//void programmaticallyCloseDrfModifyWindow()


DrfModifyWidget *InterSpec::drfModifyWidget() const
{
  if( m_drfModifyWindow )
    return m_drfModifyWindow->tool();

  if( m_drfSelectWindow && m_drfSelectWindow->widget()
     && m_drfSelectWindow->widget()->modifyWindow() )
  {
    return m_drfSelectWindow->widget()->modifyWindow()->tool();
  }

  return nullptr;
}//DrfModifyWidget *drfModifyWidget() const


#if( USE_DETECTION_LIMIT_TOOL )
void InterSpec::showDetectionLimitTool( const std::string &query_str )
{
  // Choosing the already open tool in the menu leaves it as it is, but the state of a URL has to be used
  if( m_detectionLimitWindow && query_str.empty() )
    return;
  
  const string prev_state = m_detectionLimitWindow ? m_detectionLimitWindow->tool()->encodeStateToUrl() : string();
  
  auto tool = createDetectionLimitTool();
  if( tool && !query_str.empty() )
    tool->tool()->handleAppUrl( query_str );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this,prev_state](){
      if( prev_state.empty() )
        programmaticallyCloseDetectionLimit();
      else
        showDetectionLimitTool( prev_state );
    };
    auto redo = [this,query_str](){ showDetectionLimitTool(query_str); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show detection limit tool" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void InterSpec::showDetectionLimitTool()


DetectionLimitWindow *InterSpec::createDetectionLimitTool()
{
  if( !m_detectionLimitWindow )
  {
    m_detectionLimitWindow = AuxWindow::make<DetectionLimitWindow>( this );
    m_detectionLimitWindow->finished().connect( this, &InterSpec::handleDetectionLimitWindowClose );
  }//if( !m_detectionLimitWindow )
  
  return m_detectionLimitWindow.get();
}//DetectionLimitWindow *createDetectionLimitTool()

     
void InterSpec::handleDetectionLimitWindowClose()
{
  // In Wt4, WObject::sender() was removed; use m_detectionLimitWindow directly
  if( !m_detectionLimitWindow )
    return;

  DetectionLimitWindow * const dialog = m_detectionLimitWindow.get();
  m_detectionLimitWindow = nullptr;
  
  const bool canUndo = (m_undo && m_undo->canAddUndoRedoNow());
  
  string state_uri;
  if( canUndo )
    state_uri = dialog->tool()->encodeStateToUrl();
  
  AuxWindow::deleteAuxWindow( dialog );
  
  if( canUndo )
  {
    // We'll just assume results for the foreground was showing, so we dont have to pass this around
    auto undo = [this,state_uri](){
      DetectionLimitWindow *tool = createDetectionLimitTool();
      assert( tool );
      if( tool && tool->tool() )
        tool->tool()->handleAppUrl(state_uri);
    };
    auto redo = [this](){ programmaticallyCloseDetectionLimit(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Detection Limit Tool" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void handleDetectionLimitWindowClose()


void InterSpec::programmaticallyCloseDetectionLimit()
{
  if( !m_detectionLimitWindow )
    return;
  
  DetectionLimitWindow *dialog = m_detectionLimitWindow.get();
  m_detectionLimitWindow = nullptr; //Prevents undo/redo
  AuxWindow::deleteAuxWindow( dialog );
}//void programmaticallyCloseDetectionLimit()


DetectionLimitSimpleWindow *InterSpec::showSimpleMdaWindow()
{
  if( m_simpleMdaWindow )
    return m_simpleMdaWindow.get();

  m_simpleMdaWindow = AuxWindow::make<DetectionLimitSimpleWindow>( this );
  m_simpleMdaWindow->finished().connect( this, &InterSpec::handleSimpleMdaWindowClose );

  return m_simpleMdaWindow.get();
}//DetectionLimitSimpleWindow *showSimpleMdaWindow()


void InterSpec::programmaticallyCloseSimpleMda()
{
  if( !m_simpleMdaWindow )
    return;
  
  DetectionLimitSimpleWindow *dialog = m_simpleMdaWindow.get();
  m_simpleMdaWindow = nullptr; //Prevents undo/redo
  AuxWindow::deleteAuxWindow( dialog );
}//void programmaticallyCloseSimpleMda()


void InterSpec::handleSimpleMdaWindowClose()
{
  // In Wt4, WObject::sender() was removed; use m_simpleMdaWindow directly
  if( !m_simpleMdaWindow )
    return;

  DetectionLimitSimpleWindow * const dialog = m_simpleMdaWindow.get();
  m_simpleMdaWindow = nullptr;
  
  const string state_uri = dialog->tool()->encodeStateToUrl();
  
  AuxWindow::deleteAuxWindow( dialog );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // We'll just assume results for the foreground was showing, so we dont have to pass this around
    auto undo = [this,state_uri](){
      DetectionLimitSimpleWindow *tool = showSimpleMdaWindow();
      assert( tool );
      if( tool && tool->tool() )
        tool->tool()->handleAppUrl(state_uri);
    };
    auto redo = [this](){ programmaticallyCloseSimpleMda(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Simple MDA" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void handleSimpleMdaWindowClose()
#endif //USE_DETECTION_LIMIT_TOOL


// General-purpose right-click handlers — always available; do not depend on the
// detection-limit tool being built.
void InterSpec::fitNewPeakNotInRoiFromRightClick()
{
  searchForSinglePeak( m_rightClickEnergy, m_rightClickRefLineHint, {} );
}//void fitNewPeakNotInRoiFromRightClick()


void InterSpec::startAddPeakFromRightClick()
{
  const float energy = m_rightClickEnergy;
  const string ref_line_hint = m_rightClickRefLineHint;

  showAddPeakDialog( energy, ref_line_hint );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Look the dialog up at execution time via `closeAddPeakDialog` / `showAddPeakDialog` so
    // undo/redo always addresses the *current* dialog.  Capturing the dialog pointer here would go
    // stale across undo→redo→undo cycles, since `redo` creates a fresh instance.
    auto undo = [](){
      InterSpec *interspec = InterSpec::instance();
      if( interspec )
        interspec->closeAddPeakDialog();
    };
    auto redo = [energy, ref_line_hint](){
      InterSpec *interspec = InterSpec::instance();
      if( interspec )
        interspec->showAddPeakDialog( energy, ref_line_hint );
    };
    m_undo->addUndoRedoStep( undo, redo, "Start add peak dialog." );
  }//if( undo )
}//void startAddPeakFromRightClick()


AddNewPeakDialog *InterSpec::showAddPeakDialog( const float energy, std::string ref_line_hint )
{
  // One dialog per session: close any prior instance and create a fresh one seeded at the
  // requested energy.  We always recreate rather than re-use the existing dialog, so the seeded
  // energy / reference-line hint take effect.
  if( m_addPeakDialog )
    closeAddPeakDialog();

  // If there is no usable foreground the dialog puts up a message explaining that, instead of the
  //  peak-editing controls; either way it is a normal dialog that closes through finished().
  m_addPeakDialog = AuxWindow::make<AddNewPeakDialog>( energy, ref_line_hint );
  m_addPeakDialog->finished().connect( this, &InterSpec::closeAddPeakDialog );
  return m_addPeakDialog.get();
}//AddNewPeakDialog *showAddPeakDialog(...)


void InterSpec::closeAddPeakDialog()
{
  if( !m_addPeakDialog )
    return;
  AuxWindow::deleteAuxWindow( m_addPeakDialog.get() );
  assert( !m_addPeakDialog );
}//void closeAddPeakDialog()


void InterSpec::trackToolDialog( Wt::WDialog *dialog )
{
  if( !dialog )
    return;

  // Drop entries whose dialogs have since been destroyed.  Sessions can stay open for weeks, so
  //  without this the list would grow once per dialog ever opened; with it the size stays bounded by
  //  ~64 plus however many dialogs are open at once (compacting leaves only the live ones, so the
  //  next compaction is another ~64 registrations away).  Cheap either way: a dead entry is an
  //  `observing_ptr` that nulled itself when its target was destroyed - it holds no back-reference
  //  and costs nothing but its slot - so this is a plain scan, not a lifetime operation.
  if( m_trackedDialogs.size() >= 64 )
  {
    const auto is_dead = []( const Wt::Core::observing_ptr<Wt::WDialog> &p ) -> bool { return !p; };
    m_trackedDialogs.erase( std::remove_if( begin(m_trackedDialogs), end(m_trackedDialogs), is_dead ),
                            end(m_trackedDialogs) );
  }

  m_trackedDialogs.emplace_back( dialog );
}//void InterSpec::trackToolDialog( Wt::WDialog *dialog )


void InterSpec::showNuclideSearch()
{
  searchOnEnergyFromRightClick();  //which just brings up the tool
}//void showNuclideSearch()


void InterSpec::searchOnEnergyFromRightClick()
{
  if( m_toolsTabs )
  {
    const int prevTab = m_toolsTabs->currentIndex();
    
    assert( m_nuclideSearchContainer );
    m_toolsTabs->setCurrentWidget( m_nuclideSearchContainer );
    
    const int nowTab = m_toolsTabs->currentIndex();
    
    if( prevTab != nowTab )
    {
      if( m_undo && m_undo->canAddUndoRedoNow() )
      {
        auto undo = [this,prevTab](){ m_toolsTabs->setCurrentIndex(prevTab); };
        auto redo = [this](){ m_toolsTabs->setCurrentWidget( m_nuclideSearchContainer ); };
        m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Change to search tab." );
      }//if( m_undo && m_undo->canAddUndoRedoNow() )
    }
  }else
  {
    const bool alreadyShowingWindow = (m_nuclideSearchWindow && m_nuclideSearchWindow->isVisible());
    
    showNuclideSearchWindow();
    
    if( !alreadyShowingWindow && m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){
        if( m_nuclideSearchWindow )
          m_nuclideSearchWindow->hide();
      };
      auto redo = [this](){ showNuclideSearchWindow(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show energy search tool." );
    }
  }//if( m_toolsTabs ) / else
  
  assert( m_nuclideSearch );
  
  vector<IsotopeSearchByEnergy::SearchEnergy *> orig_searchs = m_nuclideSearch->searches();
  for( size_t i = 1; i < orig_searchs.size(); ++i )
    m_nuclideSearch->removeSearchEnergy( orig_searchs[i] );
  
  m_nuclideSearch->setNextSearchEnergy( m_rightClickEnergy ); //Adds its own undo/redo step
}//void searchOnEnergyFromRightClick()


#if( USE_DETECTION_LIMIT_TOOL )
void InterSpec::startSimpleMdaFromRightClick()
{
  string prevState;
  bool wasShowing = false;
  
  if( m_simpleMdaWindow )
  {
    wasShowing = true;
    prevState = m_simpleMdaWindow->tool()->encodeStateToUrl();
  }else
  {
    showSimpleMdaWindow();
  }
  
  assert( m_simpleMdaWindow );
  if( !m_simpleMdaWindow )
    return;
  
  // Check if showing ref photopeak lines for a nuclide
  // Check if near-enough reference photopeak line
  // set nuclide and energy to tool
  if( m_referencePhotopeakLines )
  {
    tuple<const SandiaDecay::Nuclide *, double, float> line
                = PeakSearchGuiUtils::nuclide_reference_line_near( this, m_rightClickEnergy, m_rightClickRefLineHint );
    
    const SandiaDecay::Nuclide *nuc = get<0>(line);
    const double age = get<1>(line);
    const float energy = get<2>(line);
    
    if( energy > 10.0f )
      m_simpleMdaWindow->tool()->setNuclide( nuc, age, energy );
    else
      m_simpleMdaWindow->tool()->setNuclide( nullptr, 0.0, m_rightClickEnergy );
  }else
  {
    m_simpleMdaWindow->tool()->setNuclide( nullptr, 0.0, m_rightClickEnergy );
  }//if( m_referencePhotopeakLines )
  
  
  const string currentState = m_simpleMdaWindow->tool()->encodeStateToUrl();
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this, wasShowing, prevState](){
      if( wasShowing )
      {
        if( prevState.empty() )
          programmaticallyCloseSimpleMda();
        showSimpleMdaWindow();
        if( m_simpleMdaWindow && !prevState.empty() )
          m_simpleMdaWindow->tool()->handleAppUrl( prevState );
      }else
      {
        programmaticallyCloseSimpleMda();
      }
    };//undo
    
    auto redo = [this, currentState](){
      showSimpleMdaWindow();
      assert( m_simpleMdaWindow );
      if( m_simpleMdaWindow )
        m_simpleMdaWindow->tool()->handleAppUrl( currentState );
    };//redo
    
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Simple MDA Tool." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void startSimpleMdaFromRightClick()
#endif //USE_DETECTION_LIMIT_TOOL

SimpleActivityCalcWindow *InterSpec::showSimpleActivityCalcWindow()
{
  if( m_simpleActivityCalcWindow )
    return m_simpleActivityCalcWindow.get();
  
  m_simpleActivityCalcWindow = AuxWindow::make<SimpleActivityCalcWindow>( this );
  m_simpleActivityCalcWindow->finished().connect( this, &InterSpec::handleSimpleActivityCalcWindowClose );
  
  return m_simpleActivityCalcWindow.get();
}//SimpleActivityCalcWindow *showSimpleActivityCalcWindow()

void InterSpec::programmaticallyCloseSimpleActivityCalc()
{
  if( !m_simpleActivityCalcWindow )
    return;
  
  SimpleActivityCalcWindow *dialog = m_simpleActivityCalcWindow.get();
  m_simpleActivityCalcWindow = nullptr;
  AuxWindow::deleteAuxWindow( dialog );
}//void programmaticallyCloseSimpleActivityCalc()

void InterSpec::handleSimpleActivityCalcWindowClose()
{
  // In Wt4, WObject::sender() was removed; use m_simpleActivityCalcWindow directly
  if( !m_simpleActivityCalcWindow )
    return;

  SimpleActivityCalcWindow * const dialog = m_simpleActivityCalcWindow.get();
  m_simpleActivityCalcWindow = nullptr;
  
  shared_ptr<const SimpleActivityCalcState> state = dialog->tool()->currentState();
  
  AuxWindow::deleteAuxWindow( dialog );
  
  if( state && m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this, state](){
      SimpleActivityCalcWindow *tool = showSimpleActivityCalcWindow();
      assert( tool );
      if( tool && tool->tool() )
        tool->tool()->setState( *state );
    };
    auto redo = [this](){ programmaticallyCloseSimpleActivityCalc(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Simple Activity Calc" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void handleSimpleActivityCalcWindowClose()

void InterSpec::startSimpleActivityCalcFromRightClick()
{
  const shared_ptr<const PeakDef> peak = nearestPeak( m_rightClickEnergy );
  
  //If was already showing, the tool itself will take car of undo/redo, otherwise we need to
  const bool wasShowing = !!m_simpleActivityCalcWindow;
  
  if( !m_simpleActivityCalcWindow )
    showSimpleActivityCalcWindow();
  
  assert( m_simpleActivityCalcWindow );
  if( !m_simpleActivityCalcWindow )
    return;
  
  const double energy = peak ? peak->mean() : m_rightClickEnergy;
  m_simpleActivityCalcWindow->tool()->setPeakFromEnergy( energy );
  
  if( m_undo && m_undo->canAddUndoRedoNow() && !wasShowing )
  {
    auto undo = [this](){
      programmaticallyCloseSimpleActivityCalc();
    };//undo
    
    auto redo = [this, energy](){
      showSimpleActivityCalcWindow();
      assert( m_simpleActivityCalcWindow );
      if( m_simpleActivityCalcWindow )
        m_simpleActivityCalcWindow->tool()->setPeakFromEnergy( energy );
    };//redo
    
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Simple Activity Calc Tool." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void startSimpleActivityCalcFromRightClick()


void InterSpec::deleteDecayInfoWindow()
{
  if( m_decayInfoWindow && m_undo && m_undo->canAddUndoRedoNow() )
  {
    const string initial_uri = m_decayInfoWindow->encodeStateToUrl();
    
    auto undo = [this,initial_uri](){
      DecayWindow *dialog = createDecayInfoWindow();
      if( dialog )
        dialog->handleAppUrl( initial_uri );
    };
    auto redo = [this](){ deleteDecayInfoWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close decay tool" );
  }//if( m_decayInfoWindow && m_undo && m_undo->canAddUndoRedoNow() )
  
  
  if( m_decayInfoWindow )
    AuxWindow::deleteAuxWindow( m_decayInfoWindow.get() );
  assert( !m_decayInfoWindow );
}//void deleteDecayInfoWindow()


DecayBatchCalcWindow *InterSpec::createDecayBatchCalcWindow()
{
  string initial_uri;

  if( m_decayBatchCalc )
  {
    initial_uri = m_decayBatchCalc->encodeStateToUrl();
  }else
  {
    m_decayBatchCalc = AuxWindow::make<DecayBatchCalcWindow>( this );
    m_decayBatchCalc->finished().connect( this, [this](){ deleteDecayBatchCalcWindow(); } );

    // Only position/show when newly created; calling this to look the tool back up (e.g. an in-tool
    //  undo/redo restore, which fires many times) must not re-center the already-open window.
    m_decayBatchCalc->show();
    m_decayBatchCalc->resizeToFitOnScreen();
    m_decayBatchCalc->centerWindowHeavyHanded();
  }

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this,initial_uri](){
      if( initial_uri.empty() )
      {
        deleteDecayBatchCalcWindow();
      }else
      {
        DecayBatchCalcWindow *dialog = createDecayBatchCalcWindow();
        if( dialog )
          dialog->handleAppUrl( initial_uri );
      }
    };
    auto redo = [this](){ createDecayBatchCalcWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show batch decay tool" );
  }//if( undo )

  return m_decayBatchCalc.get();
}//DecayBatchCalcWindow *createDecayBatchCalcWindow()


void InterSpec::deleteDecayBatchCalcWindow()
{
  if( m_decayBatchCalc && m_undo && m_undo->canAddUndoRedoNow() )
  {
    const string initial_uri = m_decayBatchCalc->encodeStateToUrl();

    auto undo = [this,initial_uri](){
      DecayBatchCalcWindow *dialog = createDecayBatchCalcWindow();
      if( dialog )
        dialog->handleAppUrl( initial_uri );
    };
    auto redo = [this](){ deleteDecayBatchCalcWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close batch decay tool" );
  }//if( m_decayBatchCalc && m_undo && m_undo->canAddUndoRedoNow() )

  if( m_decayBatchCalc )
    AuxWindow::deleteAuxWindow( m_decayBatchCalc.get() );
  assert( !m_decayBatchCalc );
}//void deleteDecayBatchCalcWindow()


SpecFileSummary *InterSpec::showFileMetaInfoTool( const SpecUtils::SpectrumType type )
{
  if( m_fileMetaInfoWindow )
  {
    m_fileMetaInfoWindow->setSpectrumType( type );
    m_fileMetaInfoWindow->show();
    m_fileMetaInfoWindow->centerWindowHeavyHanded();
    return m_fileMetaInfoWindow.get();
  }//if( m_fileMetaInfoWindow )

  m_fileMetaInfoWindow = AuxWindow::make<SpecFileSummary>( type, this );
  m_fileMetaInfoWindow->finished().connect( this, &InterSpec::closeFileMetaInfoTool );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->closeFileMetaInfoTool();
    };
    auto redo = [type](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->showFileMetaInfoTool( type );
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show File Meta-Info." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )

  return m_fileMetaInfoWindow.get();
}//SpecFileSummary *showFileMetaInfoTool( const SpecUtils::SpectrumType type )


void InterSpec::closeFileMetaInfoTool()
{
  if( !m_fileMetaInfoWindow )
    return;

  // Commit an edit the user may still have had focus in, so it isnt lost.
  m_fileMetaInfoWindow->commitPendingEdits();

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Re-open showing the same measurement; the file is looked up when executed, and if it is no
    //  longer displayed, the sample may not exist, in which case the tool shows its default.
    const SpecUtils::SpectrumType type = m_fileMetaInfoWindow->spectrumType();
    const int sampleNumber = m_fileMetaInfoWindow->sampleNumber();
    const string detName = m_fileMetaInfoWindow->detectorName();
    auto undo = [type, sampleNumber, detName](){
      InterSpec *viewer = InterSpec::instance();
      SpecFileSummary *tool = viewer ? viewer->showFileMetaInfoTool( type ) : nullptr;
      if( tool )
        tool->selectMeasurement( sampleNumber, detName );
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      if( viewer )
        viewer->closeFileMetaInfoTool();
    };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close File Meta-Info." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )

  AuxWindow::deleteAuxWindow( m_fileMetaInfoWindow.get() );
  assert( !m_fileMetaInfoWindow );
}//void closeFileMetaInfoTool()


SpecFileSummary *InterSpec::fileMetaInfoTool()
{
  return m_fileMetaInfoWindow.get();
}//SpecFileSummary *fileMetaInfoTool()


#if( USE_GOOGLE_MAP )
void InterSpec::displayOnlySamplesWithinView( GoogleMap *map,
                                  const SpecUtils::SpectrumType targetSamples,
                                  const SpecUtils::SpectrumType fromSamples )
{
  float uplat, leftlng, lowerlat, rightlng;
  map->getMapExtent( uplat, leftlng, lowerlat, rightlng );
  
  if( lowerlat > uplat )
    std::swap( lowerlat, uplat );
  if( leftlng > rightlng )
    std::swap( leftlng, rightlng );
  
  std::set<int> sample_numbers;
  std::shared_ptr<SpecMeas> meass = measurment( fromSamples );
  
  if( !meass )
  {
    passMessage( "Could not load spectrum", WarningWidget::WarningMsgHigh );
    return;
  }//if( !meass )
  
  for( const int sample : meass->sample_numbers() )
  {
    bool samplewithin = false;
    for( const int detnum : meass->detector_numbers() )
    {
      std::shared_ptr<const SpecUtils::Measurement> m = meass->measurement( sample, detnum );
      if( !!m && m->has_gps_info()
         && m->longitude()>=leftlng && m->longitude()<=rightlng
         && m->latitude()>=lowerlat && m->latitude()<=uplat )
      {
        samplewithin = true;
        break;
      }
    }//for( const int detnum : meass->detector_numbers() )
    
    if( samplewithin )
      sample_numbers.insert( sample );
  }//for( int sample : meass->sample_numbers() )
  
  if( sample_numbers.empty() )
  {
    passMessage( "There were no samples in the visible map area.",
                 WarningWidget::WarningMsgHigh );
    return;
  }//if( sample_numbers.empty() )
  
  
  if( (fromSamples!=targetSamples) || targetSamples!=SpecUtils::SpectrumType::Foreground )
  {
    setSpectrum( meass, sample_numbers, targetSamples, SetSpectrumOptions::CheckToPreservePreviousEnergyCal );
  }else
  {
    changeDisplayedSampleNums( sample_numbers, targetSamples );
  }
}//displayOnlySamplesWithinView(...)


void InterSpec::createMapWindow( SpecUtils::SpectrumType spectrum_type )
{
  std::shared_ptr<const SpecMeas> meas = measurment( spectrum_type );
  
  if( !meas )
    return;
  
  const set<int> &samples = displayedSamples( spectrum_type );
  
  AuxWindow *window = AuxWindow::make( "Map", AuxWindowProperties::EnableResize | AuxWindowProperties::DisableCollapse );
  
  int w = 0.66*renderedWidth();
  int h = 0.8*renderedHeight();
  
  const char *label = 0;
  switch( spectrum_type )
  {
    case SpecUtils::SpectrumType::Foreground:       label = "Foreground";        break;
    case SpecUtils::SpectrumType::SecondForeground: label = "Second Foreground"; break;
    case SpecUtils::SpectrumType::Background:       label = "Background";        break;
  }//switch( spectrum_type )
  
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
  //window->footer()->setStyleClass( "modal-footer" );

  const bool enableLoadingVisible = (meas->sample_numbers().size() > 1);

  GoogleMap *googlemap = new GoogleMap( enableLoadingVisible );
  WGridLayout *layout = window->stretcher();
  googlemap->addMeasurment( meas, label, samples );
  layout->addWidget( std::unique_ptr<WWidget>(googlemap), 0, 0 );
  layout->setContentsMargins( 0, 0, 0, 0 );
  layout->setVerticalSpacing( 0 );
  layout->setHorizontalSpacing( 0 );
  
  //We need to set the footer height explicitly, or else the window->resize()
  //  messes up.
//  window->footer()->resize( WLength::Auto, WLength(50.0) );
  
  if( enableLoadingVisible )
  {
    WPushButton *button = new WPushButton( "Load Visible Points...", window->footer() );
    WPopupMenu *menu = new WPopupMenu();
    // A WPopupMenu is owned by the session domRoot, not `button`, so hand its lifetime to the
    //  (transient) window via addChild() - otherwise it leaks each time the map window is opened.
    window->addChild( menu );
    menu->setAutoHide( true );
    button->setMenu( menu );
    WMenuItem *item = menu->addItem( "As Foreground" );
    item->triggered().connect( this, [this, googlemap, spectrum_type](){ displayOnlySamplesWithinView( googlemap, SpecUtils::SpectrumType::Foreground, spectrum_type ); } );
    item = menu->addItem( "As Background" );
    item->triggered().connect( this, [this, googlemap, spectrum_type](){ displayOnlySamplesWithinView( googlemap, SpecUtils::SpectrumType::Background, spectrum_type ); } );
    item = menu->addItem( "As Secondary" );
    item->triggered().connect( this, [this, googlemap, spectrum_type](){ displayOnlySamplesWithinView( googlemap, SpecUtils::SpectrumType::SecondForeground, spectrum_type ); } );
  }//if( meas->measurements().size() > 10 )
  
  
  WPushButton *closeButton = window->addCloseButtonToFooter();
  closeButton->clicked().connect( window, &AuxWindow::hide );
  
  window->resize( WLength(w), WLength(h) );
  window->show();
  window->centerWindow();
  window->rejectWhenEscapePressed();
  
//  window->resizeToFitOnScreen();
}//void createMapWindow()

#elif( USE_LEAFLET_MAP )

void InterSpec::createMapWindow( const SpecUtils::SpectrumType spectrum_type, const bool noWarning )
{
  // We will display for all sample numbers, but only include the displayed detectors
  
  const shared_ptr<const SpecMeas> meas = measurment( spectrum_type );
  const vector<string> detectors = detectorsToDisplay( spectrum_type );
  
  if( m_leafletWarning )
    programmaticallyCloseLeafletWarning();
  
  if( m_leafletWindow )
    programmaticallyCloseLeafletMap();
  
  auto onMapCreate = [this]( LeafletRadMapWindow *w ){ handleLeafletMapOpen( w ); };
  
  m_leafletWarning = LeafletRadMap::showForMeasurement( meas, {}, detectors, onMapCreate, noWarning );
    
  if( !m_leafletWarning )
    return;
    
  // m_leafletWarning is an observing_ptr, so it auto-nulls when the dialog is destroyed.

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Note: If the user clicks cancel on the warning screen, hitting undo will then be a blank
    //  step, and it wont bring back up the warning dialog.  We could add another callback to
    //  #LeafletRadMap::showForMeasurement, or have the above case be called with just a nullptr,
    //  but this all is adding more complexity than its worth.
    
    auto undo = [this](){ programmaticallyCloseLeafletWarning(); };
    auto redo = [this, spectrum_type, noWarning](){ createMapWindow( spectrum_type, noWarning ); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show map." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void createMapWindow( SpecUtils::SpectrumType spectrum_type )


// handleLeafletWarningWindowClose() removed — m_leafletWarning is an observing_ptr
//  that auto-nulls when the dialog is destroyed.


void InterSpec::handleLeafletMapOpen( LeafletRadMapWindow *window )
{
  if( m_leafletWindow )
  {
    AuxWindow::deleteAuxWindow( m_leafletWindow.get() );
    assert( !m_leafletWindow );
  }
  
  m_leafletWindow = window;
  if( !m_leafletWindow )
    return;
  
  m_leafletWindow->finished().connect( this, &InterSpec::handleLeafletMapClosed );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    using SpecUtils::SpectrumType;
    const shared_ptr<const SpecMeas> meas = m_leafletWindow->map()->measurement();
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    for( auto i : {SpectrumType::Foreground, SpectrumType::Background, SpectrumType::SecondForeground} )
    {
      if( meas == measurment(i) )
      {
        type = i;
        break;
      }
    }
    
    auto undo = [this](){ programmaticallyCloseLeafletMap(); };
    auto redo = [this, type](){ createMapWindow( type, true ); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show map." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void handleLeafletMapOpen()


void InterSpec::programmaticallyCloseLeafletMap()
{
  if( !m_leafletWindow )
    return;
  
  LeafletRadMapWindow *dialog = m_leafletWindow.get();
  m_leafletWindow = nullptr;
  AuxWindow::deleteAuxWindow( dialog );
}//void programmaticallyCloseLeafletMap();


void InterSpec::programmaticallyCloseLeafletWarning()
{
  if( !m_leafletWarning )
    return;
  
  SimpleDialog *dialog = m_leafletWarning.get();
  m_leafletWarning = nullptr;
  dialog->done( DialogCode::Accepted );
}//void programmaticallyCloseLeafletWarning();


void InterSpec::handleLeafletMapClosed()
{
  // In Wt4, WObject::sender() was removed; this handler is only connected to
  //  m_leafletWindow->finished(), so we use m_leafletWindow directly.
  if( m_leafletWindow && m_undo && m_undo->canAddUndoRedoNow() )
  {
    using SpecUtils::SpectrumType;
    const shared_ptr<const SpecMeas> meas = m_leafletWindow->map()->measurement();
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    for( auto i : {SpectrumType::Foreground, SpectrumType::Background, SpectrumType::SecondForeground} )
    {
      if( meas == measurment(i) )
      {
        type = i;
        break;
      }
    }
    
    auto undo = [this,type](){ createMapWindow(type, true); };
    auto redo = [this](){ programmaticallyCloseLeafletMap(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show map." );
  }//if( we want to add undo/redo step )
  
  m_leafletWindow = nullptr;
}//void handleLeafletMapClosed();

#endif //#if( USE_GOOGLE_MAP ) / #elif( USE_LEAFLET_MAP )


#if( USE_SEARCH_MODE_3D_CHART )
void InterSpec::create3DSearchModeChart()
{
  if( !m_dataMeasurement || !m_dataMeasurement->passthrough() )
  {
    passMessage( "The 3D chart is only available for search mode or RPM passthrough data.",
                WarningWidget::WarningMsgInfo );
    return;
  }//if( we dont have the proper data to make a 3D chart )
  
  if( m_3dViewWindow )
    programmaticallyClose3DSearchModeChart();
  
  m_3dViewWindow = AuxWindow::make( WString::tr("window-title-3d"),
                                 (AuxWindowProperties::SetCloseable
                                  | AuxWindowProperties::EnableResize
                                  | AuxWindowProperties::TabletNotFullScreen) );
  //set min size so setResizable call before setResizable so Wt/Resizable.js wont cause the initial
  //  size to be the min-size
  m_3dViewWindow->setMinimumSize( 512, 420 );
  
  m_3dViewWindow->disableCollapse();
  m_3dViewWindow->Wt::WDialog::rejectWhenEscapePressed();
  
  WGridLayout *layout = m_3dViewWindow->stretcher();
  layout->setHorizontalSpacing( 0 );
  layout->setVerticalSpacing( 0 );
  layout->setContentsMargins( 0, 0, 0, 0 );
  SearchMode3DChart *chart = new SearchMode3DChart( this );
  layout->addWidget( std::unique_ptr<WWidget>(chart), 0, 0 );
  
  Wt::WPushButton *closeButton = m_3dViewWindow->addCloseButtonToFooter( WString::tr("Close"));
  closeButton->clicked().connect( m_3dViewWindow.get(), &AuxWindow::hide );
  
  m_3dViewWindow->show();
  m_3dViewWindow->setClosable( true );
  m_3dViewWindow->resizeScaledWindow( 0.7, 0.9 );
  m_3dViewWindow->centerWindow();
  m_3dViewWindow->setResizable( true );
  m_3dViewWindow->finished().connect( this, [this]( ){ handle3DSearchModeChartClose( m_3dViewWindow.get() ); } );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ programmaticallyClose3DSearchModeChart(); };
    auto redo = [this](){ create3DSearchModeChart(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show 3D view" );
  }//
}//void create3DSearchModeChart()


void InterSpec::programmaticallyClose3DSearchModeChart()
{
  if( !m_3dViewWindow )
    return;
  
  AuxWindow *dialog = m_3dViewWindow.get();
  m_3dViewWindow = nullptr;
  AuxWindow::deleteAuxWindow( dialog );
}//void programmaticallyClose3DSearchModeChart()


void InterSpec::handle3DSearchModeChartClose( AuxWindow *window )
{
  assert( window == m_3dViewWindow.get() );
  if( (window == m_3dViewWindow.get()) && window )
  {
    m_3dViewWindow = nullptr;
    AuxWindow::deleteAuxWindow( window );
  }

  assert( !m_3dViewWindow );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ create3DSearchModeChart(); };
    auto redo = [this](){ programmaticallyClose3DSearchModeChart(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close 3D view" );
  }//
}//void handle3DSearchModeChartClose()
#endif


void InterSpec::showRiidResults( const SpecUtils::SpectrumType type )
{
  if( m_riidDisplay )
    programmaticallyCloseRiidResults();
  
  m_riidDisplay = showRiidInstrumentsAna( measurment(type) );
  m_riidDisplay->finished().connect( this, &InterSpec::handleRiidResultsClose );
  
  if( m_riidDisplay && m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ programmaticallyCloseRiidResults(); };
    auto redo = [this,type](){ showRiidResults(type); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show ID Results" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void showRiidResults( const SpecUtils::SpectrumType type )


void InterSpec::handleRiidResultsClose()
{
  // In Wt4, WObject::sender() was removed; use m_riidDisplay directly
  if( !m_riidDisplay )
    return;

  m_riidDisplay = nullptr;
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // We'll just assume results for the foreground was showing, so we dont have to pass this around
    auto undo = [this](){ showRiidResults(SpecUtils::SpectrumType::Foreground); };
    auto redo = [this](){ programmaticallyCloseRiidResults(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close ID Results" );
  }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
}//void handleRiidResultsClose()


void InterSpec::programmaticallyCloseRiidResults()
{
  if( !m_riidDisplay )
    return;
  
  SimpleDialog *dialog = m_riidDisplay.get();
  m_riidDisplay = nullptr;
  dialog->done( DialogCode::Accepted );
}//void programmaticallyCloseRiidResults()


void InterSpec::showMultimedia( const SpecUtils::SpectrumType type )
{
  if( m_multimedia )
    programmaticallyCloseMultimediaWindow();
  
  m_multimedia = displayMultimedia( measurment(type) );
  m_multimedia->finished().connect( this, [this](){ handleMultimediaClose( m_multimedia.get() ); } );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ programmaticallyCloseMultimediaWindow(); };
    auto redo = [this, type](){ showMultimedia(type); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Multimedia" );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void showMultimedia( const SpecUtils::SpectrumType type )


void InterSpec::handleMultimediaClose( SimpleDialog *dialog )
{
  if( dialog != m_multimedia.get() )
  {
    cerr << "InterSpec::handleMultimediaClose: dialog being closed is not m_multimedia; not doing anything" << endl;
    assert( !m_multimedia );
    return;
  }
  
  m_multimedia = nullptr;
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Just assume Foreground so we dont need to copy this info all around
    auto undo = [this](){ showMultimedia(SpecUtils::SpectrumType::Foreground); };
    auto redo = [this](){ programmaticallyCloseMultimediaWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Multimedia" );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
}//void handleMultimediaClose( SimpleDialog *dialog )


void InterSpec::programmaticallyCloseMultimediaWindow()
{
  SimpleDialog *dialog = m_multimedia.get();
  m_multimedia = nullptr; //Set m_multimedia to nullptr so #handleMultimediaClose wont add undo/redo step
  if( dialog )
    dialog->done( Wt::DialogCode::Accepted );
}//void programmaticallyCloseMultimediaWindow()


#if( USE_TERMINAL_WIDGET )
void InterSpec::createTerminalWidget()
{
  if( m_terminal )
    return;
  
  std::unique_ptr<TerminalWidget> terminal = std::make_unique<TerminalWidget>( this );
  m_terminal = terminal.get();
  m_terminal->focusText();

  if( m_toolsTabs )
  {
    WMenuItem *item = m_toolsTabs->addTab( std::move(terminal), WString::tr(TerminalTabTitleKey) );
    item->setCloseable( true );
    m_toolsTabs->setCurrentWidget( m_terminal.get() );
    const int index = m_toolsTabs->currentIndex();
    m_toolsTabs->setTabToolTip( index, WString::tr("app-tab-tt-terminal") );

    // Note that the m_toolsTabs->tabClosed() signal has already been hooked up to call
    //  handleToolTabClosed(), which will delete m_terminal when the user closes the tab.
  }else
  {
    m_terminalWindow = AuxWindow::make( WString::tr(TerminalTabTitleKey),
                                     (AuxWindowProperties::SetCloseable
                                      | AuxWindowProperties::EnableResize
                                      | AuxWindowProperties::TabletNotFullScreen) );

    WPushButton *closeButton = m_terminalWindow->addCloseButtonToFooter();
    closeButton->clicked().connect(m_terminalWindow.get(), &AuxWindow::hide);

    AuxWindow::addHelpInFooter( m_terminalWindow->footer(), "terminal-dialog" );

    m_terminalWindow->rejectWhenEscapePressed();
    m_terminalWindow->finished().connect( this, &InterSpec::handleTerminalWindowClose );

    m_terminalWindow->show();
    if( m_renderedWidth > 100 && m_renderedHeight > 100 && !isPhone() )
    {
      m_terminalWindow->resizeWindow( 0.95*m_renderedWidth, 0.25*m_renderedHeight );
      m_terminalWindow->centerWindow();
    }

    m_terminalWindow->stretcher()->addWidget( std::move(terminal), 0, 0 );
    
    // We shouldnt block undo/redo any time the terminal window is open
    //new UndoRedoManager::BlockGuiUndoRedo( m_terminalWindow ); // BlockGuiUndoRedo is WObject, so this `new` doesnt leak
  }//if( toolTabsVisible() )
  
  m_terminalMenuItem->disable();
}//void createTerminalWidget()


void InterSpec::handleTerminalWindowClose()
{
  if( !m_terminal )
    return;

  m_terminalMenuItem->enable();

  if( m_terminalWindow )
  {
    AuxWindow::deleteAuxWindow( m_terminalWindow.get() );
  }else
  {
    if( m_toolsTabs && m_toolsTabs->indexOf(m_terminal.get()) >= 0 )
    {
      safeRemoveTab( m_toolsTabs, m_terminal.get(), false );
      m_toolsTabs->setCurrentIndex( 2 );
    }
  }

  assert( !m_terminal );
  assert( !m_terminalWindow );
}//void handleTerminalWindowClose()
#endif  //#if( USE_TERMINAL_WIDGET )


#if( USE_REMOTE_RID )
RemoteRid *InterSpec::remoteRid()
{
  return m_remoteRid.get();
}

void InterSpec::createRemoteRidWindow()
{
  if( m_remoteRid )
    return;
  
  m_remoteRidMenuItem->disable();
  
  // In Wt4, WApplication::bind() was removed; lambdas passed directly
  auto closeTool = std::function<void()>{ [this](){ deleteRemoteRidWindow(); } };
  auto openTool = std::function<void()>{ [this](){ createRemoteRidWindow(); } };

  SimpleDialog *warning = RemoteRid::startRemoteRidDialog( this, [this,closeTool,openTool](AuxWindow *window, RemoteRid *rid ){
    assert( (!window) == (!rid) );
    
    // `window` and `rid` will be nullptr if user canceled the operation
    if( !window || !rid )
    {
      m_remoteRidMenuItem->enable();
      assert( !m_remoteRid && !m_remoteRidWindow );
    }else
    {
      m_remoteRid = rid;
      m_remoteRidWindow = window;
      window->finished().connect( this, &InterSpec::deleteRemoteRidWindow );
      
      if( m_undo && m_undo->canAddUndoRedoNow() )
      {
        auto redo = [this](){
          if( m_remoteRid )
            deleteRemoteRidWindow();
          pair<AuxWindow *, RemoteRid *> res = RemoteRid::createDialog( this );
          if( !res.first )
            return;
          m_remoteRid = res.second;
          m_remoteRidWindow = res.first;
          res.first->finished().connect( this, &InterSpec::deleteRemoteRidWindow );
        };
        
        m_undo->addUndoRedoStep( closeTool, redo, "Show remote RID tool" );
      }//if( undo )
    }
  } );
  
  
  m_remoteRidWarning = warning;

  if( warning && m_undo && m_undo->canAddUndoRedoNow() )
  {
    // Undo dismisses the warning the way "Cancel" does.  The warning is looked up through the
    //  member rather than captured: it deletes itself once answered, and a redo shows a new one.
    auto undo = [this](){
      SimpleDialog * const dialog = m_remoteRidWarning.get();
      if( !dialog || dialog->isHidden() )
        return;  //Already answered - if the tool was opened, that has its own undo step

      m_remoteRidMenuItem->enable();
      dialog->reject();
    };
    m_undo->addUndoRedoStep( std::move(undo), openTool, "Show remote RID tool" );
  }//if( undo warning )
}//void createRemoteRidWindow()


void InterSpec::deleteRemoteRidWindow()
{
  if( !m_remoteRid )
    return;
  
  m_remoteRidMenuItem->enable();
  
  AuxWindow::deleteAuxWindow( m_remoteRidWindow.get() );

  assert( !m_remoteRid );
  assert( !m_remoteRidWindow );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){
      if( m_remoteRid )
        deleteRemoteRidWindow();
      pair<AuxWindow *, RemoteRid *> res = RemoteRid::createDialog( this );
      if( !res.first )
        return;
      m_remoteRid = res.second;
      m_remoteRidWindow = res.first;
      res.first->finished().connect( this, &InterSpec::deleteRemoteRidWindow );
    };
    // In Wt4, WApplication::bind() was removed; lambdas passed directly
    auto redo = std::function<void()>{ [this](){ deleteRemoteRidWindow(); } };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close remote RID tool" );
  }
}//void handleRemoteRidClose()

void InterSpec::setAutoRemoteRidResultDialog( SimpleDialog *dialog )
{
  programaticallyCloseAutoRemoteRidResultDialog();
  m_autoRemoteRidResultDialog = dialog;
}//setAutoRemoteRidResultDialog()


void InterSpec::handleAutoRemoteRidResultDialogClose()
{
  m_autoRemoteRidResultDialog = nullptr;
}//handleAutoRemoteRidResultDialogClose()


void InterSpec::programaticallyCloseAutoRemoteRidResultDialog()
{
  SimpleDialog *dialog = m_autoRemoteRidResultDialog.get();
  
  //Set m_multimedia to m_autoRemoteRidResultDialog so #handleAutoRemoteRidResultDialogClose
  //  wont add undo/redo step
  m_autoRemoteRidResultDialog = nullptr;
  if( dialog )
    dialog->done( Wt::DialogCode::Accepted );
}//programaticallyCloseAutoRemoteRidResultDialog()


int InterSpec::newAutoRemoteRidNumber()
{
  m_autoRemoteRidNumber += 1;
  return m_autoRemoteRidNumber;
}//int newAutoRemoteRidNumber()


int InterSpec::lastAutoRemoteRidNumber() const
{
  return m_autoRemoteRidNumber;
}//int lastAutoRemoteRidNumber() const
#endif  //#if( USE_REMOTE_RID )


#if( USE_REL_ACT_TOOL )
RelActAutoGui *InterSpec::relActAutoWindow( const bool createIfNotOpen )
{
  assert( (!m_relActAutoGui) == (!m_relActAutoWindow) );

  if( !createIfNotOpen )
    return m_relActAutoGui.get();

  if( m_relActAutoGui )
    return m_relActAutoGui.get();
  
  const std::pair<RelActAutoGui *,AuxWindow *> widgets = RelActAutoGui::createWindow( this );
  if( !widgets.first || !widgets.second )
    return m_relActAutoGui.get();
  
  m_relActAutoGui = widgets.first;
  m_relActAutoWindow = widgets.second;
  
  m_relActAutoWindow->finished().connect( this, [this](){ handleRelActAutoClose(); } );
  
  // The state saved for the displayed samples, or else the one most recently used for this file.
  loadRelActAutoStateFromForegroundSpecMeas( true );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ handleRelActAutoClose(); };
    auto redo = [this](){ relActAutoWindow(true); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show 'Isotopics from nuclides' tool" );
  }//if( m_undo && !m_undo->canAddUndoRedoNow() )
  
  assert( m_relActAutoMenuItem );
  m_relActAutoMenuItem->disable();

  return m_relActAutoGui.get();
}//RelActAutoGui *relActAutoWindow()


void InterSpec::handleRelActAutoClose()
{
  assert( m_relActAutoMenuItem );
  m_relActAutoMenuItem->enable();

  if( m_relActAutoGui )
    saveRelActAutoStateToForegroundSpecMeas();

  assert( m_relActAutoWindow );
  if( !m_relActAutoWindow )
    return;

  // AuxWindow::emitReject() now defers the finished() emission to the event
  //  loop (see src/AuxWindow.cpp), so by the time we get here the setHidden()
  //  stack frame has already unwound and it is safe to deleteAuxWindow.
  if( m_relActAutoWindow ) AuxWindow::deleteAuxWindow( m_relActAutoWindow.get() );
  assert( !m_relActAutoGui );
  assert( !m_relActAutoWindow );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ relActAutoWindow(true); };
    auto redo = [this](){ handleRelActAutoClose(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close 'Isotopics from nuclides' tool" );
  }//if( m_undo && !m_undo->canAddUndoRedoNow() )
}//void handleRelActAutoClose()


RelActManualGui *InterSpec::createRelActManualWidget()
{
  assert( m_relActManualMenuItem );
  m_relActManualMenuItem->disable();
  
  if( m_relActManualGui )
    return m_relActManualGui.get();

  const int origTab = m_toolsTabs ? m_toolsTabs->currentIndex() : -1;

  std::unique_ptr<RelActManualGui> relActManual = std::make_unique<RelActManualGui>( this );
  m_relActManualGui = relActManual.get();

  if( m_toolsTabs )
  {
    WMenuItem *item = m_toolsTabs->addTab( std::move(relActManual), WString::tr(RelActManualTitleKey) );
    item->setCloseable( true );
    m_toolsTabs->setCurrentWidget( m_relActManualGui.get() );
    const int index = m_toolsTabs->currentIndex();
    m_toolsTabs->setTabToolTip( index, WString::tr("app-tab-tt-rel-eff") );

    // Note that the m_toolsTabs->tabClosed() signal has already been hooked up to call
    //  handleToolTabClosed(), which will delete m_relActManualGui when the user closes the tab.
  }else
  {
    m_relActManualWindow = AuxWindow::make( WString::tr("window-title-peak-rel-eff"),
                                         (AuxWindowProperties::SetCloseable
                                          | AuxWindowProperties::EnableResize
                                          | AuxWindowProperties::TabletNotFullScreen) );

    m_relActManualWindow->rejectWhenEscapePressed();
    m_relActManualWindow->finished().connect( this, &InterSpec::handleRelActManualClose );

    m_relActManualWindow->show();
    if( (m_renderedWidth > 100) && (m_renderedHeight > 100) && !isPhone() )
    {
      m_relActManualWindow->resizeWindow( 0.95*m_renderedWidth, 0.80*m_renderedHeight );
      m_relActManualWindow->centerWindow();
    }

    m_relActManualWindow->stretcher()->addWidget( std::move(relActManual), 0, 0 );
    
    
    WPushButton *closeButton = m_relActManualWindow->addCloseButtonToFooter();
    closeButton->clicked().connect(m_relActManualWindow.get(), &AuxWindow::hide);
  }//if( toolTabsVisible() )
  
  assert( m_relActManualMenuItem );
  m_relActManualMenuItem->disable();
  
  // The state saved for the displayed samples, or else the one most recently used for this file.
  loadRelActManualStateFromForegroundSpecMeas( true );
  
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this, origTab](){
      handleRelActManualClose();

      if( (origTab >= 0) && m_toolsTabs )
        m_toolsTabs->setCurrentIndex( origTab );
    };
    
    auto redo = [this](){ createRelActManualWidget(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show 'Isotopics from peaks' tool" );
  }//if( m_undo && !m_undo->canAddUndoRedoNow() )
  
  return m_relActManualGui.get();
}//RelActManualGui *createRelActManualWidget()


RelActManualGui *InterSpec::relActManualWidget( const bool createIfNotOpen )
{
  if( createIfNotOpen && !m_relActManualGui )
    return createRelActManualWidget();

  return m_relActManualGui.get();
}//RelActManualGui *relActManualWidget( const bool createIfNotOpen )


void InterSpec::handleRelActManualClose()
{
  assert( m_relActManualGui );
  
  if( m_relActManualGui )
    saveRelActManualStateToForegroundSpecMeas();
  
  if( m_relActManualWindow )
  {
    AuxWindow::deleteAuxWindow( m_relActManualWindow.get() );
  }else
  {
    if( m_relActManualGui )
    {
      if( m_toolsTabs && m_toolsTabs->indexOf(m_relActManualGui.get()) >= 0 )
        safeRemoveTab( m_toolsTabs, m_relActManualGui.get(), false ); // deletes it
      else
      {
        assert( m_relActManualGui->parent() );
        m_relActManualGui->removeFromParent(); // unique_ptr goes out of scope and deletes
      }
    }

    if( m_toolsTabs )
      m_toolsTabs->setCurrentIndex( 2 );
  }//if( m_relActManualWindow ) / else

  assert( !m_relActManualGui );
  assert( !m_relActManualWindow );

  assert( m_relActManualMenuItem );
  m_relActManualMenuItem->enable();
}//void InterSpec::handleRelActManualClose()


void InterSpec::saveRelActManualStateToForegroundSpecMeas()
{
  // Only save what the user changed, so other samples keep inheriting the most recently used state.
  if( !m_relActManualGui || !m_dataMeasurement || !m_relActManualGui->stateNeedsSaving() )
    return;
  
  std::unique_ptr<rapidxml::xml_document<char>> doc( new rapidxml::xml_document<char>() );
  
  m_relActManualGui->serialize( doc.get() );
  
  m_dataMeasurement->setToolState( SpecMeas::ToolState::RelActManual,
                                   displayedSamples(SpecUtils::SpectrumType::Foreground), std::move(doc) );
  m_relActManualGui->markStateSaved();
}//void saveRelActManualStateToForegroundSpecMeas()


void InterSpec::saveRelActAutoStateToForegroundSpecMeas()
{
  // Only save what the user changed, so other samples keep inheriting the most recently used state.
  if( !m_relActAutoGui || !m_dataMeasurement || !m_relActAutoGui->stateNeedsSaving() )
    return;

  RelActCalcAuto::RelActAutoGuiState state;

  try
  {
    m_relActAutoGui->serialize( state );
    m_dataMeasurement->setRelActAutoGuiState( displayedSamples(SpecUtils::SpectrumType::Foreground), &state );
    m_relActAutoGui->markStateSaved();
  }catch( std::exception &e )
  {
    passMessage( "Error saving Rel. Act. Auto state: " + string(e.what()), WarningWidget::WarningMsgHigh );
  }
}//void saveRelActAutoStateToForegroundSpecMeas()


bool InterSpec::loadRelActManualStateFromForegroundSpecMeas( const bool use_most_recent )
{
  if( !m_relActManualGui )
    return false;

  bool loaded = false;
  if( m_dataMeasurement )
  {
    const set<int> &samples = displayedSamples( SpecUtils::SpectrumType::Foreground );
    bool is_exact = false;
    const shared_ptr<const rapidxml::xml_document<char>> doc
              = m_dataMeasurement->toolState( SpecMeas::ToolState::RelActManual, samples, &is_exact );

    if( doc && doc->first_node() && (is_exact || use_most_recent) )
    {
      try
      {
        UndoRedoManager::BlockUndoRedoInserts undo_blocker;
        m_relActManualGui->deSerialize( doc->first_node() );
        loaded = true;

        if( is_exact )
          m_dataMeasurement->markToolStateUsed( SpecMeas::ToolState::RelActManual, samples );
      }catch( std::exception &e )
      {
        passMessage( "Error setting &quot;Isotopics from peaks&quot; state to previously used state: "
                     + std::string(e.what()), WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, ("Error deserializing Rel. Act. GUI state: " + string(e.what())).c_str() );
#endif
      }//try / catch
    }//if( we have a state to use )
  }//if( m_dataMeasurement )

  m_relActManualGui->markStateSaved();

  return loaded;
}//bool loadRelActManualStateFromForegroundSpecMeas( const bool use_most_recent )


bool InterSpec::loadRelActAutoStateFromForegroundSpecMeas( const bool use_most_recent )
{
  if( !m_relActAutoGui )
    return false;

  bool loaded = false;
  if( m_dataMeasurement )
  {
    try
    {
      const set<int> &samples = displayedSamples( SpecUtils::SpectrumType::Foreground );
      bool is_exact = false;
      const unique_ptr<RelActCalcAuto::RelActAutoGuiState> state
                                   = m_dataMeasurement->getRelActAutoGuiState( samples, &is_exact );
      if( state && (is_exact || use_most_recent) )
      {
        UndoRedoManager::BlockUndoRedoInserts undo_blocker;
        m_relActAutoGui->deSerialize( *state );
        m_relActAutoGui->showLoadedStateAsCustom();
        loaded = true;

        if( is_exact )
          m_dataMeasurement->markToolStateUsed( SpecMeas::ToolState::RelActAuto, samples );
      }//if( we have a state to use )
    }catch( std::exception &e )
    {
      passMessage( "Error setting &quot;Isotopics from nuclides&quot; state to previously used state: "
                  + std::string(e.what()), WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, ("Error deserializing Rel. Act. GUI state: " + string(e.what())).c_str() );
#endif
    }//try / catch
  }//if( m_dataMeasurement )

  m_relActAutoGui->markStateSaved();

  return loaded;
}//bool loadRelActAutoStateFromForegroundSpecMeas( const bool use_most_recent )

#endif //#if( USE_REL_ACT_TOOL )


#if( USE_TERMINAL_WIDGET || USE_REL_ACT_TOOL || USE_LLM_INTERFACE )
void InterSpec::handleToolTabClosed( const int tabnum )
{
  // The tabClosed() signal is emitted while the widget is still docked, so widget(tabnum) still
  //  returns the widget being closed.  Wt 3.7.1's closeTab() does NOT itself remove or delete the
  //  widget; each per-tool close handler below is responsible for the removeTab()+delete.

  assert( m_toolsTabs );
  if( !m_toolsTabs )
    return;
  
  WWidget *w = m_toolsTabs->widget( tabnum );
  
#if( USE_LLM_INTERFACE )
  if( w == m_llmTool.get() )
  {
    handleLlmToolClose();
    return;
  }
#endif

#if( USE_TERMINAL_WIDGET )
  if( w == m_terminal.get() )
  {
    handleTerminalWindowClose();
    return;
  }
#endif

#if( USE_REL_ACT_TOOL )
  if( w == m_relActManualGui.get() )
  {
    handleRelActManualClose();
    return;
  }
#endif
  
#if( InterSpec_PHONE_ROTATE_FOR_TABS )
  m_currentToolsTab = m_toolsTabs->currentIndex();
#endif
}//void handleToolTabClosed( const int tabnum )
#endif


void InterSpec::addToolsMenu( Wt::WWidget *parent )
{
  
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  
  PopupDivMenu *parentMenu = dynamic_cast<PopupDivMenu *>( parent );
  WContainerWidget *menuDiv = dynamic_cast<WContainerWidget *>( parent );
  if( !parentMenu && !menuDiv )
    throw runtime_error( "InterSpec::addToolsMenu(): parent passed in"
                        " must be a PopupDivMenu  or WContainerWidget" );
  
  PopupDivMenu *popup = NULL;
  
  if( menuDiv )
  {
    WPushButton *button = menuDiv->addNew<WPushButton>( WString::tr("app-menu-tools") );
    button->addStyleClass( "MenuLabel" );
    popup = makeAppLevelMenu( button );
  }else
  {
    popup = parentMenu->addPopupMenuItem( WString::tr("app-menu-tools") );
  }

  m_toolsMenuPopup = popup;
  
  PopupDivMenuItem *item = NULL;

  item = popup->addMenuItem( WString::tr("app-mi-tools-act-fit") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-act-fit") , showToolTips );
  item->triggered().connect( this, [this](){ shieldingSourceFit( true ); } );
 
#if( USE_REL_ACT_TOOL )
  // RelActAuto is phone-capable; the manual Rel. Eff. tool is not yet.
  m_relActAutoMenuItem = popup->addMenuItem( WString::tr("app-mi-tools-iso-by-nuc") );
  HelpSystem::attachToolTipOn( m_relActAutoMenuItem, WString::tr("app-mi-tt-tools-iso-by-nuc") , showToolTips );
  m_relActAutoMenuItem->triggered().connect( this, [this](){ relActAutoWindow( true ); } );

  if( !isPhone() )
  {
    m_relActManualMenuItem = popup->addMenuItem( WString::tr("app-mi-tools-iso-by-peak") );
    HelpSystem::attachToolTipOn( m_relActManualMenuItem, WString::tr("app-mi-tt-tools-iso-by-peak") , showToolTips );
    m_relActManualMenuItem->triggered().connect( this, [this](){ createRelActManualWidget(); } );
  }//if( !isPhone() )
#endif
  
  item = popup->addMenuItem( WString::tr("app-mi-tools-xs-calc") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-xs-calc"), showToolTips );
  item->triggered().connect( this, [this](){ showGammaXsTool(); } );
    
  item = popup->addMenuItem( WString::tr("app-mi-tools-dose-calc") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-dose-calc"), showToolTips );
  item->triggered().connect( this, [this](){ showDoseTool(); } );
  
//  item = popup->addMenuItem( WString::fromUTF8("1/r² Calculator") );  // is superscript 2
#if( USE_OSX_NATIVE_MENU || USING_ELECTRON_NATIVE_MENU )
  item = popup->addMenuItem( WString::fromUTF8("1/r\x0032 Calculator") );  //works on OS X at least.
#else
  item = popup->addMenuItem( WString::tr("app-mi-tools-1r2") );
  item->makeTextXHTML();
#endif
  
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-1r2"), showToolTips );
  
  item->triggered().connect( this, [this](){ createOneOverR2Calculator(); } );

  item = popup->addMenuItem( WString::tr("app-mi-tools-unit") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-unit"), showToolTips );
  item->triggered().connect( this, [this](){ createUnitsConverterTool(); } );
  
  item = popup->addMenuItem( WString::tr("app-mi-tools-flux") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-flux"), showToolTips );
  item->triggered().connect( this, [this](){ createFluxTool(); } );
  
  item = popup->addMenuItem( WString::tr("app-mi-tools-nuc-decay") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-nuc-decay"), showToolTips );
  item->triggered().connect( this, [this](){ createDecayInfoWindow(); } );

#if( USE_DETECTION_LIMIT_TOOL )
  if( !isPhone() )
  {
    // TODO: modify formatting of Detection Confidence tool to work on phones
    item = popup->addMenuItem( WString::tr("app-mi-tools-mda") );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-mda"), showToolTips );
    item->triggered().connect( this, [this](){ showDetectionLimitTool( string() ); } );
  }//if( !isPhone() )
#endif
  
  item = popup->addMenuItem( WString::tr("app-mi-tools-select-drf") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-select-drf"), showToolTips );
  item->triggered().connect( this, [this](){ showDrfSelectWindow(); } );
  
  if( !isPhone() )
  {
    // The create DRF tool wont layout very good on phones - I dont think this is "phone"
    //  work anyway, so we'll just skip it.
    item = popup->addMenuItem( WString::tr("app-mi-tools-make-drf") );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-make-drf"), showToolTips );
    item->triggered().connect( this, [this](){ showMakeDrfWindow(); } );
  }
  
  item = popup->addMenuItem( WString::tr("app-mi-tools-en-sum") );
  HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-en-sum"), showToolTips );
  item->triggered().connect( this, [this](){ showGammaCountDialog(); } );

#if( USE_LLM_INTERFACE )
  // Always offer the LLM Assistant; if it is not yet configured, opening it shows a panel with a
  // button to configure the provider/model (see LlmToolGui).
  m_llmToolMenuItem = popup->addMenuItem( WString::tr(LlmAssistantTabTitleKey) );
  HelpSystem::attachToolTipOn( m_llmToolMenuItem, WString::tr("app-mi-tt-tools-llm"), showToolTips );
  m_llmToolMenuItem->triggered().connect( this, &InterSpec::createLlmTool );
#endif
  
#if( USE_SPECRUM_FILE_QUERY_WIDGET )
  
#if( BUILD_AS_OSX_APP )
  const bool addQueryTool = InterSpecApp::isPrimaryWindowInstance();
#else
  const bool addQueryTool = true;
#endif
  
  if( addQueryTool )
  {
    item = popup->addMenuItem( WString::tr("app-mi-tools-query") );
    HelpSystem::attachToolTipOn( item, WString::tr("app-mi-tt-tools-query"), showToolTips );
    item->triggered().connect( this, &InterSpec::showFileQueryDialog );
  }//if( addQueryTool )
#endif
  
#if( USE_TERMINAL_WIDGET )
  m_terminalMenuItem = popup->addMenuItem( WString::tr("app-mi-tools-math") );
  HelpSystem::attachToolTipOn( m_terminalMenuItem, WString::tr("app-mi-tt-tools-math"), showToolTips );
  m_terminalMenuItem->triggered().connect( this, &InterSpec::createTerminalWidget );
#endif
  
#if( USE_REMOTE_RID )
  m_remoteRidMenuItem = popup->addMenuItem( WString::tr("app-mi-tools-ext-rid") );
  
  WString extRidTT = WString::tr("app-mi-tt-tools-ext-rid");

#if( !ANDROID && !IOS && !BUILD_FOR_WEB_DEPLOYMENT )
  extRidTT.arg( WString::tr("app-mi-tt-tools-ext-rid-exe") );
#else
  extRidTT.arg( "" );
#endif
  
  HelpSystem::attachToolTipOn( m_remoteRidMenuItem, extRidTT, showToolTips );
  m_remoteRidMenuItem->triggered().connect( this, &InterSpec::createRemoteRidWindow );
#endif
}//void InterSpec::addToolsMenu( Wt::WContainerWidget *menuDiv )



GammaXsWindow *InterSpec::showGammaXsTool()
{
  if( !m_gammaXsToolWindow )
  {
    m_gammaXsToolWindow = AuxWindow::make<GammaXsWindow>( this );
    m_gammaXsToolWindow->finished().connect( this, &InterSpec::deleteGammaXsTool );
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){ deleteGammaXsTool(); };
      auto redo = [this](){ showGammaXsTool(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Gamma XS Tool." );
    }//if( m_undo && m_undo->canAddUndoRedoNow() )
  }else
  {
    m_gammaXsToolWindow->show();
    m_gammaXsToolWindow->centerWindowHeavyHanded();
  }
  
  return m_gammaXsToolWindow.get();
}//showGammaXsTool()


void InterSpec::deleteGammaXsTool()
{
  if( m_gammaXsToolWindow )
  {
    GammaXsGui *tool = m_gammaXsToolWindow->xstool();
    
    if( m_undo && tool )
    {
      const string uri_query = tool->encodeStateToUrl();
      
      auto undo = [this,uri_query](){
        try
        {
          GammaXsWindow *xswindow = showGammaXsTool();
          GammaXsGui *tool = xswindow ? xswindow->xstool() : nullptr;
          if( tool )
            tool->handleAppUrl( uri_query );
        }catch( std::exception &e )
        {
          Wt::log("error") << "Error restoring gamma XS tool state: '"
                           << e.what() << "', from URI='" << uri_query << "'";
          passMessage( "Error restoring Gamma XS Tool State", WarningWidget::WarningMsgInfo );
        }//try /catch
      };//undo
      
      auto redo = [this](){ deleteGammaXsTool(); };
      
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close XS Tool" );
    }//if( m_undo && tool )
    
    AuxWindow::deleteAuxWindow( m_gammaXsToolWindow.get() );
  }//if( m_gammaXsToolWindow )

  assert( !m_gammaXsToolWindow );
}//void deleteGammaXsTool()


DoseCalcWindow *InterSpec::showDoseTool()
{
  if( !m_doseCalcWindow )
  {
    m_doseCalcWindow = AuxWindow::make<DoseCalcWindow>( this );
    m_doseCalcWindow->finished().connect( this, &InterSpec::deleteDoseCalcTool );
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this](){ deleteDoseCalcTool(); };
      auto redo = [this](){ showDoseTool(); };
      m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show Dose Tool." );
    }//if( m_undo && m_undo->canAddUndoRedoNow() )
  }else
  {
    m_doseCalcWindow->show();
    m_doseCalcWindow->centerWindowHeavyHanded();
  }
  
  return m_doseCalcWindow.get();
}//DoseCalcWindow *showDoseTool()


void InterSpec::deleteDoseCalcTool()
{
  if( m_doseCalcWindow )
  {
    DoseCalcWidget *tool = m_doseCalcWindow->tool();
    string uri = tool ? tool->encodeStateToUrl( true ) : string();
    auto undo = [this,uri](){
      // TODO: the GUI layout can be a bit messed up when undoing the close - not totally sure why.
      DoseCalcWindow *dosewin = showDoseTool();
      DoseCalcWidget *tool = dosewin ? dosewin->tool() : nullptr;
      if( !tool )
        return;
      try
      {
        const size_t pos = uri.find('?');
        if( pos == string::npos )
          throw runtime_error( "Couldnt find path and query components of uri." );
        string path = uri.substr(0, pos);
        string query = uri.substr( pos + 1 );
        tool->handleAppUrl( path, query );
      }catch( std::exception &e )
      {
        passMessage( "Error re-opening Dose Calc tool: " + string(e.what()),
                    WarningWidget::WarningMsgHigh );
      }
      
    };//undo
    auto redo = [this](){ deleteDoseCalcTool(); };
    
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Dose Tool" );
    
    AuxWindow::deleteAuxWindow( m_doseCalcWindow.get() );
  }
  assert( !m_doseCalcWindow );
}//void deleteDoseCalcTool();


MakeDrfWindow *InterSpec::showMakeDrfWindow()
{
  assert( !m_makeDrfTool );
  if( !m_makeDrfTool )
  {
    // Disable the "Make Detector Response" Tools menu item
    assert( m_toolsMenuPopup );
    for( WMenuItem *item : m_toolsMenuPopup->items() )
    {
      if( item->text().key() == "app-mi-tools-make-drf" )
        item->setDisabled( true );
    }//for( loop over "Tools" menu items )
    
    m_makeDrfTool = AuxWindow::make<MakeDrfWindow>( this );
    m_makeDrfTool->finished().connect( this, [this](){ handleCloseMakeDrfWindow( m_makeDrfTool.get() ); } );
    m_makeDrfTool->addChild( std::make_unique<UndoRedoManager::BlockGuiUndoRedo>() ); // BlockGuiUndoRedo is WObject, so this `new` doesnt leak
  }//if( !m_makeDrfTool )
  
  return m_makeDrfTool.get();
}//void showDrfSelectWindow()


MakeDrfWindow *InterSpec::makeDrfWindow()
{
  return m_makeDrfTool.get();
}


void InterSpec::handleCloseMakeDrfWindow( MakeDrfWindow *window )
{
  assert( window == m_makeDrfTool.get() );
  if( !window || (window != m_makeDrfTool.get()) )
    return;
  
  // Enable the "Make Detector Response" Tools menu item
  assert( m_toolsMenuPopup );
  for( WMenuItem *item : m_toolsMenuPopup->items() )
  {
    if( item->text().key() == "app-mi-tools-make-drf" )
      item->setDisabled( false );
  }//for( loop over "Tools" menu items )
  
  m_makeDrfTool = nullptr;
  AuxWindow::deleteAuxWindow( window );

  // A fit skew dialog fitting across the DRF tool's spectra no longer has anywhere to put its peaks
  if( m_fitSkewParamsWindow && m_fitSkewParamsWindow->tool() && m_fitSkewParamsWindow->tool()->isDrfMode() )
  {
    AuxWindow::deleteAuxWindow( m_fitSkewParamsWindow.get() );
    assert( !m_fitSkewParamsWindow );
  }
}//void handleCloseMakeDrfWindow( MakeDrfWindow *window )


DrfSelectWindow *InterSpec::showDrfSelectWindow()
{
  if( m_drfSelectWindow )
  {
    m_drfSelectWindow->show();
    m_drfSelectWindow->centerWindowHeavyHanded();
    return m_drfSelectWindow.get();
  }

  // The window calls closeDrfSelectWindow() itself when it is closed (see DrfSelectWindow).
  m_drfSelectWindow = AuxWindow::make<DrfSelectWindow>( this );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ closeDrfSelectWindow(); };
    auto redo = [this](){ showDrfSelectWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Show DRF Select Window" );
  }//if( m_undo )

  return m_drfSelectWindow.get();
}//void showDrfSelectWindow()


DrfSelectWindow *InterSpec::drfSelectWindow() const
{
  return m_drfSelectWindow.get();
}//DrfSelectWindow *drfSelectWindow() const


void InterSpec::closeDrfSelectWindow()
{
  if( !m_drfSelectWindow )
    return;  //idempotent - and no undo step for closing nothing

  AuxWindow::deleteAuxWindow( m_drfSelectWindow.get() );
  assert( !m_drfSelectWindow );

  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ showDrfSelectWindow(); };
    auto redo = [this](){ closeDrfSelectWindow(); };
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Close DRF Select Window" );
  }//if( m_undo )
}//void closeDrfSelectWindow()


void InterSpec::showCompactFileManagerWindow()
{
 auto *compact = new CompactFileManager( m_fileManager.get(), this, CompactFileManager::Tabbed );

  m_spectrum->yAxisScaled().connect( compact, [compact]( const double a1, const double a2,
                                               const SpecUtils::SpectrumType a3 ){
    compact->handleSpectrumScale( a1, a2, a3 );
  } );

  AuxWindow *window = AuxWindow::make( WString::tr("window-title-compact-file"),
                                    (AuxWindowProperties::SetCloseable |AuxWindowProperties::TabletNotFullScreen) );
  window->disableCollapse();
  window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );


  WPushButton *closeButton = window->addCloseButtonToFooter();
  closeButton->clicked().connect(window, &AuxWindow::hide);
  
  WGridLayout *layout = window->stretcher();
  layout->addWidget( std::unique_ptr<WWidget>(compact), 0, 0 );

  window->show();
//  window->resizeToFitOnScreen();
  window->centerWindow();
}//void showCompactFileManagerWindow()

void InterSpec::closeNuclideSearchWindow()
{
  if( !m_nuclideSearchWindow )
    return;

  m_nuclideSearch->clearSearchEnergiesOnClient();
  std::unique_ptr<WWidget> nuclide_search_widget
    = m_nuclideSearchWindow->stretcher()->removeWidget( m_nuclideSearch.get() );

  AuxWindow::deleteAuxWindow( m_nuclideSearchWindow.get() );
  assert( !m_nuclideSearchWindow );

  if( m_toolsTabs )
  {
    m_nuclideSearchContainer = new WContainerWidget();
    WGridLayout *isotopeSearchGridLayout = m_nuclideSearchContainer->setLayout( std::make_unique<WGridLayout>() );

    isotopeSearchGridLayout->addWidget( std::move(nuclide_search_widget), 0, 0 );
    isotopeSearchGridLayout->setRowStretch( 0, 1 );
    isotopeSearchGridLayout->setColumnStretch( 0, 1 );

    m_toolsTabs->addTab( std::unique_ptr<WWidget>(m_nuclideSearchContainer), WString::tr(NuclideSearchTabTitleKey), TabLoadPolicy );
    m_currentToolsTab = m_toolsTabs->currentIndex();
  }else
  {
    addChild( std::move(nuclide_search_widget) );
  }
}//void closeNuclideSearchWindow()

void InterSpec::showNuclideSearchWindow()
{
  if( m_nuclideSearchWindow )
  {
    m_nuclideSearchWindow->show();
    m_nuclideSearchWindow->resizeToFitOnScreen();
    m_nuclideSearchWindow->centerWindow();
    m_nuclideSearch->loadSearchEnergiesToClient();
    return;
  }//if( m_nuclideSearchWindow )
  
  std::unique_ptr<WWidget> nuclide_search_widget;
  if( m_toolsTabs && m_nuclideSearchContainer )
  {
    nuclide_search_widget = m_nuclideSearchContainer->layout()->removeWidget( m_nuclideSearch.get() );
    safeRemoveTab( m_toolsTabs, m_nuclideSearchContainer, false ); // deletes m_nuclideSearchContainer
    m_nuclideSearchContainer = nullptr;
  }

  if( !nuclide_search_widget )
    nuclide_search_widget = removeChild( m_nuclideSearch.get() );
  assert( nuclide_search_widget );

  m_nuclideSearchWindow = AuxWindow::make( WString::tr(NuclideSearchTabTitleKey),
                                        (AuxWindowProperties::TabletNotFullScreen
                                         | AuxWindowProperties::EnableResize
                                         | AuxWindowProperties::SetCloseable) );
  m_nuclideSearchWindow->contents()->setOverflow(Wt::Overflow::Hidden);
  m_nuclideSearchWindow->finished().connect( this, [this](){ closeNuclideSearchWindow(); } );
  m_nuclideSearchWindow->rejectWhenEscapePressed();

  //if( isMobile() )
  //{
  //  m_nuclideSearchWindow->contents()->setPadding( 0 );
  //  m_nuclideSearchWindow->contents()->setMargin( 0 );
  //}//if( isPhone() )

  m_nuclideSearchWindow->stretcher()->setContentsMargins( 0, 0, 0, 0 );
  m_nuclideSearchWindow->stretcher()->addWidget( std::move(nuclide_search_widget), 0, 0 );
  m_nuclideSearch->setHidden( false );
  
  //We need to set the footer height explicitly, or else the window->resize()
  //  messes up.
//  m_nuclideSearchWindow->footer()->resize( WLength::Auto, WLength(50.0) );
  
 
  Wt::WPushButton *closeButton = m_nuclideSearchWindow->addCloseButtonToFooter( WString::tr("Close"));
  
  closeButton->clicked().connect( this, [this](){ closeNuclideSearchWindow(); } );
  
  AuxWindow::addHelpInFooter( m_nuclideSearchWindow->footer(), "nuclide-search-dialog" );
  
  m_nuclideSearchWindow->resize( WLength(800,WLength::Unit::Pixel), WLength(510,WLength::Unit::Pixel));
  m_nuclideSearchWindow->resizeToFitOnScreen();
  m_nuclideSearchWindow->centerWindow();
  m_nuclideSearchWindow->show();
  
  m_nuclideSearch->loadSearchEnergiesToClient(); //clear the isotope search on the canvas
  
  if( m_toolsTabs )
    m_currentToolsTab = m_toolsTabs->currentIndex();
}//void showNuclideSearchWindow()


ShieldingSourceDisplay *InterSpec::shieldingSourceFit( const bool create_window )
{
  if( m_shieldingSourceFit )
    return m_shieldingSourceFit.get();

  // If create_window is false and window doesn't exist, return nullptr
  if( !create_window )
    return nullptr;

  assert( !m_shieldingSourceFitWindow );

  assert( m_peakInfoDisplay );
  auto widgets = ShieldingSourceDisplay::createWindow( this );

  m_shieldingSourceFit = widgets.first;
  m_shieldingSourceFitWindow = widgets.second;

  if( m_undo && !m_undo->isInUndoOrRedo() )
  {
    auto undo = [this](){ closeShieldingSourceFit(); };
    auto redo = [this](){ shieldingSourceFit( true ); };
    m_undo->addUndoRedoStep( undo, redo, "Open Activity/Shielding Fit tool" );
  }

  return m_shieldingSourceFit.get();
}//ShieldingSourceDisplay *shieldingSourceFit()


void InterSpec::saveShieldingSourceModelToForegroundSpecMeas()
{
  // Only save what the user changed, so other samples keep inheriting the most recently used model.
  if( !m_shieldingSourceFitWindow || !m_shieldingSourceFit || !m_dataMeasurement
     || !m_shieldingSourceFit->stateNeedsSaving() )
    return;
  
  std::unique_ptr<rapidxml::xml_document<char>> doc( new rapidxml::xml_document<char>() );
  
  m_shieldingSourceFit->serialize( doc.get() );
  
  m_dataMeasurement->setToolState( SpecMeas::ToolState::ShieldingSourceFit,
                                   displayedSamples(SpecUtils::SpectrumType::Foreground), std::move(doc) );
  m_shieldingSourceFit->markStateSaved();
}//void saveShieldingSourceModelToForegroundSpecMeas()


bool InterSpec::loadShieldingSourceModelFromForegroundSpecMeas( const bool use_most_recent )
{
  if( !m_shieldingSourceFit )
    return false;

  // A fit of the previously displayed samples must not land on these ones.
  m_shieldingSourceFit->cancelModelFitWithNoUpdate();

  bool loaded = false;
  if( m_dataMeasurement )
  {
    const set<int> &samples = displayedSamples( SpecUtils::SpectrumType::Foreground );
    bool is_exact = false;
    const shared_ptr<const rapidxml::xml_document<char>> doc
                                  = m_dataMeasurement->shieldingSourceModel( samples, &is_exact );

    if( doc && doc->first_node() && (is_exact || use_most_recent) )
    {
      try
      {
        UndoRedoManager::BlockUndoRedoInserts undo_blocker;
        m_shieldingSourceFit->deSerialize( doc->first_node(),
                                           Wt::WFlags<ShieldingSourceDisplay::DeserializeOptions>{} );
        loaded = true;

        if( is_exact )
          m_dataMeasurement->markToolStateUsed( SpecMeas::ToolState::ShieldingSourceFit, samples );
      }catch( std::exception &e )
      {
        passMessage( "There was an error loading the previous shielding/source model for these samples"
                     " - model state is suspect: " + string(e.what()), WarningWidget::WarningMsgHigh );
#if( PERFORM_DEVELOPER_CHECKS )
        log_developer_error( __func__, ("Error deserializing Shielding/Source model: " + string(e.what())).c_str() );
#endif
      }//try / catch
    }//if( we have a state to use )
  }//if( m_dataMeasurement )

  m_shieldingSourceFit->markStateSaved();

  return loaded;
}//bool loadShieldingSourceModelFromForegroundSpecMeas( const bool use_most_recent )


void InterSpec::syncAllToolStateToForegroundSpecMeas()
{
  syncToolStatesToForegroundSpecMeas();
#if( USE_LLM_INTERFACE )
  syncLlmHistoryToSpecMeas();
#endif
}//void syncAllToolStateToForegroundSpecMeas()


void InterSpec::syncToolStatesToForegroundSpecMeas()
{
  saveShieldingSourceModelToForegroundSpecMeas();
#if( USE_REL_ACT_TOOL )
  saveRelActManualStateToForegroundSpecMeas();
  saveRelActAutoStateToForegroundSpecMeas();
#endif
}//void syncToolStatesToForegroundSpecMeas()


void InterSpec::reloadToolStatesForDisplayedForeground( const bool new_file )
{
  loadShieldingSourceModelFromForegroundSpecMeas( new_file );
#if( USE_REL_ACT_TOOL )
  loadRelActAutoStateFromForegroundSpecMeas( new_file );
  loadRelActManualStateFromForegroundSpecMeas( new_file );
#endif
}//void reloadToolStatesForDisplayedForeground( const bool new_file )



void InterSpec::closeShieldingSourceFit()
{
  if( !m_shieldingSourceFitWindow || !m_shieldingSourceFit )
    return;
  
#if( USE_DB_TO_STORE_SPECTRA )
  m_shieldingSourceFit->saveModelIfAlreadyInDatabase();
#endif
  
  saveShieldingSourceModelToForegroundSpecMeas();
  
  if( m_shieldingSourceFitWindow ) AuxWindow::deleteAuxWindow( m_shieldingSourceFitWindow.get() );
  assert( !m_shieldingSourceFitWindow );
  assert( !m_shieldingSourceFit );
  
  if( m_undo && !m_undo->isInUndoOrRedo() )
  {
    auto undo = [this](){ shieldingSourceFit(); };
    auto redo = [this](){ closeShieldingSourceFit(); };
    m_undo->addUndoRedoStep( undo, redo, "Close Activity/Shielding Fit tool" );
  }
}//void closeShieldingSourceFit()



void InterSpec::showHelpWindow( const std::string &preselect )
{
  // When Help is opened from a (non-modal) window's footer "?", the click that got us here can raise
  //  that window after Help raised itself, leaving Help behind it; so, as SimpleDialog does, raise
  //  Help again on a short delay.
  auto raise_after_click = []( AuxWindow *window ){
    window->doJavaScript( "setTimeout(function(){Wt.WT.AuxWindowBringToFront('" + window->id() + "');},60);" );
  };

  if( m_helpWindow )
  {
    m_helpWindow->show();
    m_helpWindow->centerWindow();
    m_helpWindow->setTopic( preselect );
    raise_after_click( m_helpWindow.get() );
    return;
  }//if( m_helpWindow )
  
  m_helpWindow = AuxWindow::make<HelpSystem::HelpWindow>( preselect );
  m_helpWindow->finished().connect( this, &InterSpec::closeHelpWindow );
  raise_after_click( m_helpWindow.get() );
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [this](){ closeHelpWindow(); };
    auto redo = [this,preselect](){ showHelpWindow(preselect);};
    
    undoRedo->addUndoRedoStep( undo, redo, "Show help window" );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
}//void InterSpec::showHelpWindow( const std::string &preselect )


void InterSpec::closeHelpWindow()
{
  if( !m_helpWindow )
    return;
  
  const string topic = m_helpWindow->currentTopic();
  
  AuxWindow::deleteAuxWindow( m_helpWindow.get() );
  assert( !m_helpWindow );
  
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [this, topic](){ showHelpWindow( topic ); };
    auto redo = [this](){ closeHelpWindow(); };
    
    undoRedo->addUndoRedoStep( undo, redo, "Close help window" );
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
}//void closeHelpWindow()


void InterSpec::showGammaLinesWindow()
{
  if( m_referencePhotopeakLinesWindow )
  {
    m_referencePhotopeakLinesWindow->show();
    return;
  }

  std::string xml_state;

  // Serialize state and destroy old widget before creating new one
  if( m_referencePhotopeakLines )
  {
    const ReferenceLineInfo &lines = m_referencePhotopeakLines->currentlyShowingNuclide();

    if( (lines.m_validity == ReferenceLineInfo::InputValidity::Valid)
        || m_referencePhotopeakLines->persistedNuclides().size() )
    {
      m_referencePhotopeakLines->serialize( xml_state );
    }

    m_referencePhotopeakLines->clearAllLines();

    if( m_toolsTabs && m_toolsTabs->indexOf(m_referencePhotopeakLines.get()) >= 0 )
      safeRemoveTab( m_toolsTabs, m_referencePhotopeakLines.get(), false );
    else
    {
      assert( m_referencePhotopeakLines->parent() );
      m_referencePhotopeakLines->removeFromParent();
    }
    assert( !m_referencePhotopeakLines );
  }//if( m_referencePhotopeakLines )

  m_referencePhotopeakLinesWindow = AuxWindow::make( WString::tr(GammaLinesTabTitleKey),
                                                  (AuxWindowProperties::TabletNotFullScreen
                                                   | AuxWindowProperties::EnableResize
                                                   | AuxWindowProperties::SetCloseable)
                                                  );
  m_referencePhotopeakLinesWindow->contents()->setOverflow(Overflow::Hidden);
  m_referencePhotopeakLinesWindow->rejectWhenEscapePressed();

  std::unique_ptr<ReferencePhotopeakDisplay> refLines
    = std::make_unique<ReferencePhotopeakDisplay>( m_spectrum, this );
  m_referencePhotopeakLines = refLines.get();
  setReferenceLineColors( nullptr );

  m_externalRidResultsRecieved.connect( this, [this]( std::shared_ptr<const ExternalRidResults> v ){
    if( m_referencePhotopeakLines )
      m_referencePhotopeakLines->setExternalRidResults( v );
  } );

  if( xml_state.size() )
    m_referencePhotopeakLines->deSerialize( xml_state );

  Wt::WGridLayout *layout = m_referencePhotopeakLinesWindow->contents()->setLayout( std::make_unique<Wt::WGridLayout>() );
  layout->setContentsMargins(5,5,5,5);
  layout->addWidget( std::move(refLines), 0, 0 );

  Wt::WPushButton *closeButton = m_referencePhotopeakLinesWindow->addCloseButtonToFooter( WString::tr("Close"));
  
  if( isPhone() )
  {
    m_referencePhotopeakLines->displayingNuclide().connect( closeButton, [closeButton](){ closeButton->setText( WString::tr("show-lines") ); } );
    m_referencePhotopeakLines->nuclidesCleared().connect( closeButton, [closeButton](){ closeButton->setText( WString::tr("Close") ); } );
  }
  
  closeButton->clicked().connect( m_referencePhotopeakLinesWindow.get(), &AuxWindow::hide );
  m_referencePhotopeakLinesWindow->finished().connect( this, [this](){ closeGammaLinesWindow(); } );
  
  AuxWindow::addHelpInFooter( m_referencePhotopeakLinesWindow->footer(),
                              "reference-gamma-lines-dialog" );
  
  double w = renderedWidth();
  if( w < 100.0 )
    w = 800.0;
  w = std::min( w, 800.0 );
  
  m_referencePhotopeakLinesWindow->resize( WLength(w,WLength::Unit::Pixel), WLength(310,WLength::Unit::Pixel));
  m_referencePhotopeakLinesWindow->resizeToFitOnScreen();
  m_referencePhotopeakLinesWindow->centerWindow();
  m_referencePhotopeakLinesWindow->show();
  
  if( m_toolsTabs )
    m_currentToolsTab = m_toolsTabs->currentIndex();
}//void showGammaLinesWindow()


void InterSpec::closeGammaLinesWindow()
{
  if( !m_referencePhotopeakLinesWindow )
    return;
  
  //When the "back" button is pressed on mobile phones
  if( isPhone() && m_referencePhotopeakLinesWindow->isHidden() )
    return;
  
  if( isPhone() )
  {
    m_referencePhotopeakLinesWindow->hide();
    return;
  }
  
  string xmlstate;
  if( m_referencePhotopeakLines )
  {
    const ReferenceLineInfo &lines = m_referencePhotopeakLines->currentlyShowingNuclide();
    if( (lines.m_validity == ReferenceLineInfo::InputValidity::Valid)
         || m_referencePhotopeakLines->persistedNuclides().size() )
      m_referencePhotopeakLines->serialize( xmlstate );
    m_referencePhotopeakLines->clearAllLines();

    if( m_toolsTabs && m_toolsTabs->indexOf(m_referencePhotopeakLines.get()) >= 0 )
      safeRemoveTab( m_toolsTabs, m_referencePhotopeakLines.get(), false );
    else
    {
      assert( m_referencePhotopeakLines->parent() );
      m_referencePhotopeakLines->removeFromParent();
    }
    assert( !m_referencePhotopeakLines );
  }//if( m_referencePhotopeakLines )

  if( m_referencePhotopeakLinesWindow ) AuxWindow::deleteAuxWindow( m_referencePhotopeakLinesWindow.get() );
  assert( !m_referencePhotopeakLinesWindow );

  if( m_toolsTabs )
  {
    std::unique_ptr<ReferencePhotopeakDisplay> refLines
      = std::make_unique<ReferencePhotopeakDisplay>( m_spectrum, this );
    m_referencePhotopeakLines = refLines.get();
    setReferenceLineColors( nullptr );

    m_externalRidResultsRecieved.connect( this, [this]( std::shared_ptr<const ExternalRidResults> v ){
      if( m_referencePhotopeakLines )
        m_referencePhotopeakLines->setExternalRidResults( v );
    } );

#if( InterSpec_PHONE_ROTATE_FOR_TABS )
    if( isPhone() && (renderedHeight() > renderedWidth()) )
      m_referencePhotopeakLines->setNarrowPhoneLayout( true );
#endif

    m_toolsTabs->addTab( std::move(refLines), WString::tr(GammaLinesTabTitleKey), TabLoadPolicy );

    if( xmlstate.size() )
      m_referencePhotopeakLines->deSerialize( xmlstate );
  }//if( m_toolsTabs )
  
  if( m_toolsTabs )
    m_currentToolsTab = m_toolsTabs->currentIndex();
}//void closeGammaLinesWindow()


void InterSpec::handleToolTabChanged( int tab )
{
  if( !m_toolsTabs )
    return;

  // In Wt4, Signal::isBlocked()/setBlocked() were removed; use flag to prevent re-entry
  if( m_handlingToolTabChange )
    return;
  
  const int prev_tab = m_currentToolsTab;
  
  auto handle_change = [this]( const int current_tab, const bool focus  ){
    const int refTab = m_toolsTabs->indexOf(m_referencePhotopeakLines.get());
    const int calibtab = m_toolsTabs->indexOf(m_energyCalTool.get());
    const int searchTab = m_toolsTabs->indexOf(m_nuclideSearchContainer);
    
    InterSpecApp *app = dynamic_cast<InterSpecApp *>(wApp);
    
    // We wont set the focus to nuclide source if on mobile, or this is the initial app load.
    //  We only readlly want the focus set if the user clicked the tab, so they can immediately start typing.
    if( m_referencePhotopeakLines && focus && (current_tab == refTab) && app && !app->isMobile() && isRendered() )
      m_referencePhotopeakLines->setFocusToIsotopeEdit();
    
    if( m_nuclideSearch && (m_currentToolsTab==searchTab) )
      m_nuclideSearch->clearSearchEnergiesOnClient();
    
    if( m_nuclideSearch && (current_tab==searchTab) )
      m_nuclideSearch->loadSearchEnergiesToClient();
    
    if( focus && (current_tab == calibtab) )
    {
      const InterSpecApp * const app = dynamic_cast<InterSpecApp *>( wApp );

      if( !m_infoNotificationsMade.count("recal-tab")
         && UserPreferences::preferenceValue<bool>( "ShowTooltips", this )
         && !isMobile()
         //Dont display this message at app startup - its a bit noisy to the user
         && (!app || (abs(std::chrono::steady_clock::now() - app->startTime()) > std::chrono::seconds(5))) )
      {
        m_infoNotificationsMade.insert( "recal-tab" );
        passMessage( WString::tr("info-recal-tab-selected"), WarningWidget::WarningMsgInfo );
      }
    }//if( tab == calibtab )
    
    m_currentToolsTab = current_tab;
  };//handle_change
  
  handle_change( tab, true );
  
  if( !m_undo )
    return;
  
  auto undo = [this, prev_tab, handle_change](){
    if( m_toolsTabs && (prev_tab < m_toolsTabs->count()) )
    {
      //WTabWidget::currentChanged() is emited even when you programmatically change the tab; we
      //  need to block re-entry into handleToolTabChanged via m_handlingToolTabChange flag.
      m_handlingToolTabChange = true;
      m_toolsTabs->setCurrentIndex(prev_tab);
      m_handlingToolTabChange = false;
    }
    handle_change(prev_tab, false);
  };//undo

  auto redo = [this, tab, handle_change](){
    if( m_toolsTabs && (tab < m_toolsTabs->count()) )
    {
      // See note above on blocking re-entry via m_handlingToolTabChange flag
      m_handlingToolTabChange = true;
      m_toolsTabs->setCurrentIndex(tab);
      m_handlingToolTabChange = false;
    }

    handle_change(tab, false);
  };//redo
  
  m_undo->addUndoRedoStep( undo, redo, "Change tool tab." );
}//void InterSpec::handleToolTabChanged( int tabSwitchedTo )


SpecMeasManager *InterSpec::fileManager()
{
  return m_fileManager.get();
}


std::shared_ptr<PeakModel> InterSpec::peakModel()
{
  return m_peakModel;
}


RefLineDynamic *InterSpec::refLineDynamic()
{
  return m_refLineDynamic.get();
}//

Wt::Signal<std::shared_ptr<DetectorPeakResponse> > &InterSpec::detectorChanged()
{
  return m_detectorChanged;
}


Wt::Signal<std::shared_ptr<DetectorPeakResponse> > &InterSpec::detectorModified()
{
  return m_detectorModified;
}


Wt::Signal<> &InterSpec::peakFitDetPrefsChanged()
{
  return m_peakFitDetPrefsChanged;
}


float InterSpec::sample_real_time_increment( const std::shared_ptr<const SpecMeas> &meas,
                                             const int sample,
                                             const std::vector<string> &detector_names )
{
  float realtime = 0.0f;
  
  if( !meas )
    return realtime;
  
  const auto &measurements = meas->sample_measurements( sample );
  
  for( const auto &m : measurements )
  {
    const auto pos = std::find( begin(detector_names), end(detector_names), m->detector_name() );
    if( pos != end(detector_names) )
      realtime = std::max( realtime, m->real_time() );
  }
  
  return realtime;
}//double sample_real_time_increment()


void InterSpec::changeDisplayedSampleNums( const std::set<int> &samples,
                                                const SpecUtils::SpectrumType type )
{
  std::shared_ptr<SpecMeas> meas = measurment( type );
  
  if( !meas )
    return;
  
  std::shared_ptr<const SpecUtils::Measurement> prevhist = displayedHistogram(type);
  
  std::set<int> *sampleset = nullptr;
  
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      sampleset = &m_displayedSamples;
      deletePeakEdit();
      closeFitSkewParamsWindow();
    break;

    case SpecUtils::SpectrumType::SecondForeground:
      sampleset = &m_sectondForgroundSampleNumbers;
    break;
      
    case SpecUtils::SpectrumType::Background:
      sampleset = &m_backgroundSampleNumbers;
    break;
  }//switch( type )
  
  if( (*sampleset) == samples )
    return;
  
  // Save tool states the user changed under the samples they were made for, before those change.
  if( type == SpecUtils::SpectrumType::Foreground )
    syncToolStatesToForegroundSpecMeas();
  
  (*sampleset) = samples;
  
  
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      displayForegroundData( true );
    break;
      
    case SpecUtils::SpectrumType::SecondForeground:
      displaySecondForegroundData();
    break;
      
    case SpecUtils::SpectrumType::Background:
      displayBackgroundData();
    break;
  }//switch( type )
  
  const auto dets = detectorsToDisplay(type);
  m_displayedSpectrumChangedSignal.emit( type, meas, (*sampleset), dets );
  
  // Show in the open analysis tools the states saved for the new samples (or keep what they are
  //  showing, which the new samples then inherit).
  if( type == SpecUtils::SpectrumType::Foreground )
    reloadToolStatesForDisplayedForeground( false );
  
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
    case SpecUtils::SpectrumType::Background:
    {
      const bool is_fore = (type == SpecUtils::SpectrumType::Foreground);
      const shared_ptr<SpecMeas> &meas = is_fore ? m_dataMeasurement : m_backgroundMeasurement;
      shared_ptr<const SpecUtils::Measurement> spectrum = is_fore ? m_spectrum->data() : m_spectrum->background();
      if( meas && spectrum && !meas->automatedSearchPeaks(samples) )
      {
        shared_ptr<const PeakFitDetPrefs> hintFitPrefs = meas->peakFitDetPrefs();
#if( !BUILD_AS_UNIT_TEST_SUITE )
        // We wont search for hint peaks if we are running unit tests - so it wont take forever
        searchForHintPeaks( meas, samples, spectrum, hintFitPrefs );
#endif
      }else if( meas )
      {
        m_hintPeaksSet.emit(type);
      }
      break;
    }//case Foreground or backgrounds
      
    case SpecUtils::SpectrumType::SecondForeground:
      // Right now we will only set hint peaks for foreground and background
      break;
  }//switch( spec_type )
}//void InterSpec::changeDisplayedSampleNums( const std::set<int> &samples )


void InterSpec::timeChartClicked( const int sample_number, Wt::WFlags<Wt::KeyboardModifier> modifiers )
{
  timeChartDragged( sample_number, sample_number, modifiers );
}//void timeChartClicked(...)


void InterSpec::timeChartDragged( const int sample_start_in, const int sample_end_in,
                           Wt::WFlags<Wt::KeyboardModifier> modifiers )
{
  if( !m_dataMeasurement )
    return;
 
  enum class ActionType
  {
    ChangeSamples,
    AddSamples,
    RemoveSamples
  };
  
  ActionType action = ActionType::ChangeSamples;
  if( modifiers.test(KeyboardModifier::Shift) )
    action = ActionType::AddSamples;
  else if( modifiers.test(KeyboardModifier::Control) )
    action = ActionType::RemoveSamples;
  
  SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
  if( modifiers.test(KeyboardModifier::Alt) )
    type = SpecUtils::SpectrumType::Background;
  else if( modifiers.test(KeyboardModifier::Meta) )
    type = SpecUtils::SpectrumType::SecondForeground;
  
  const int sample_start = std::min( sample_start_in, sample_end_in );
  const int sample_end = std::max( sample_start_in, sample_end_in );
  
  const set<int> &all_samples = m_dataMeasurement->sample_numbers();
  const set<int>::const_iterator start_iter = all_samples.find( sample_start );
  set<int>::const_iterator end_iter = all_samples.find( sample_end );
  
  if( start_iter == end(all_samples) || end_iter == end(all_samples) )
  {
    passMessage( "Received invalid sample number from time chart (" + std::to_string(sample_start)
                 + ", " + std::to_string(sample_end) + ") - this shouldn't have happened"
                 " - not changing sample numbers of spectrum",
                 WarningWidget::WarningMsgHigh );
    return;
  }//if( invalid sample numbers )
  
  ++end_iter;
  set<int> interaction_samples;
  for( set<int>::const_iterator iter = start_iter; iter != end_iter; ++iter )
    interaction_samples.insert( *iter );
  
  assert( interaction_samples.size() );
  
  if( measurment(type) != m_dataMeasurement )
  {
    if( action != ActionType::RemoveSamples )
      setSpectrum( m_dataMeasurement, interaction_samples, type, {} );
    return;
  }//if( the action isnt for the foreground )
  
  std::set<int> dispsamples = displayedSamples(type);
  
  switch( action )
  {
    case ActionType::ChangeSamples:
      dispsamples = interaction_samples;
      changeDisplayedSampleNums( dispsamples, type );
      break;
      
    case ActionType::AddSamples:
      dispsamples.insert( begin(interaction_samples), end(interaction_samples) );
      changeDisplayedSampleNums( dispsamples, type );
      break;
      
    case ActionType::RemoveSamples:
      for( const auto sample : interaction_samples )
        dispsamples.erase(sample);
      
      if( !dispsamples.empty() )
      {
        changeDisplayedSampleNums( dispsamples, type );
      }else
      {
        switch( type )
        {
          case SpecUtils::SpectrumType::Foreground:
            // If user erased all the samples - then lets go back to displaying the default samples.
            //  We dont want to clear the foreground file, because then we'll lose the time chart
            //  and the background/secondary spectra too.
            dispsamples = sampleNumbersForTypeFromForegroundFile(type);
            changeDisplayedSampleNums( dispsamples, type );
            break;
            
          case SpecUtils::SpectrumType::Background:
          case SpecUtils::SpectrumType::SecondForeground:
            setSpectrum( nullptr, std::set<int>{}, type, {} );
            break;
        }//switch( type )
      }//if( !dispsamples.empty() ) / else
      
      
      break;
  }//switch( action )
}//void timeChartDragged(...)


void InterSpec::findAndSetExcludedSamples( std::set<int> definetly_keep_samples )
{
  m_excludedSamples.clear();

  if( !m_dataMeasurement || !m_dataMeasurement->passthrough() )
    return;

  const set<int> all_samples = m_dataMeasurement->sample_numbers();

  for( const int sample : all_samples )
  {
    vector< std::shared_ptr<const SpecUtils::Measurement> > measurements = m_dataMeasurement->sample_measurements( sample );

    if( definetly_keep_samples.count(sample) > 0 )
      continue;

    if( measurements.empty() )
    {
      m_excludedSamples.insert( sample );
    }else
    {
      const std::shared_ptr<const SpecUtils::Measurement> meas = measurements.front();
      //XXX - Assuming background and calibration statis is the same for all
      //      detectors
      //const bool back = (meas->source_type() == SpecUtils::SourceType::Background);
      const bool calib = (meas->source_type() == SpecUtils::SourceType::Calibration);

      if( /*back ||*/ calib )
        m_excludedSamples.insert( sample );
    }//if( measurements.empty() ) / else
  }//for( const int sample : all_samples )
}//void InterSpec::findAndSetExcludedSamples()


std::set<int> InterSpec::validForegroundSamples() const
{
  set<int> sample_nums;

  if( !m_dataMeasurement )
    return sample_nums;

  sample_nums = m_dataMeasurement->sample_numbers();
  for( const int s : m_excludedSamples )
    sample_nums.erase( s );
  
  // If we have "derived" and non-derived data, then don't let derived data be a valid foreground.
  const bool hasDerivedData = SpecMeas::contains_derived_sample_data( *m_dataMeasurement );
  const bool hasNonDerivedData = m_dataMeasurement->contains_non_derived_data();
  
  set<int> to_rm;
  for( const int samplenum : sample_nums )
  {
    const auto meass = m_dataMeasurement->sample_measurements(samplenum);
    
    for( const std::shared_ptr<const SpecUtils::Measurement> &m : meass )
    {
      if( hasDerivedData && hasNonDerivedData && SpecMeas::is_derived_sample_data( *m ) )
        to_rm.insert( samplenum );
      
      switch( m->source_type() )
      {
        case SpecUtils::SourceType::IntrinsicActivity:
        case SpecUtils::SourceType::Calibration:
        case SpecUtils::SourceType::Background:
          to_rm.insert( samplenum );
          break;
          
        case SpecUtils::SourceType::Foreground:
        case SpecUtils::SourceType::Unknown:
          break;
      }//switch( m->source_type() )
    }//for( loop over measurements of this sample number )
  }//for( const int s : sample_nums )
  
  for( const int samplenum : to_rm )
    sample_nums.erase( samplenum );

  return sample_nums;
}//std::set<int> validForegroundSamples() const


#if( APPLY_OS_COLOR_THEME_FROM_JS && !BUILD_AS_OSX_APP && !BUILD_AS_ELECTRON_APP )
void InterSpec::initOsColorThemeChangeDetect()
{
  m_osColorThemeChange.reset( new JSignal<std::string>( this, "OsColorThemeChange", false ) );
  m_osColorThemeChange->connect( [this]( const std::string &v ){ osThemeChange( v ); } );
  
  // DetectOsColorThemeJs is also used when the "AutoDarkFromOs" preference is changed.
  LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsDetectOsColorThemeJs);
  LOAD_JAVASCRIPT(wApp, "src/js_inline/InterSpec.js", "InterSpec", wtjsSetupOsColorThemeChangeJs);

  // If Wt got the browsers preferred color scheme at session start, the constructor applies it.
#if( WT_VERSION >= 0x040E0000 )
  if( wApp->environment().preferredColorScheme().empty() )
#endif
    doJavaScript( "Wt.WT.DetectOsColorThemeJs('" + id() + "')" );
  doJavaScript( "Wt.WT.SetupOsColorThemeChangeJs('" + id() + "')" );
}//void initOsColorThemeChangeDetect()
#endif


void InterSpec::determinePeakFitDetPrefs( shared_ptr<SpecMeas> meas,
                                          shared_ptr<SpecMeas> previous )
{
  if( !meas )
    return;

  // 1. SpecMeas already has it (e.g., loaded from N42 file)
  if( meas->peakFitDetPrefs() )
    return;

  // 2. Previous foreground with same instrument (broad match)
  if( previous && previous->peakFitDetPrefs() )
  {
    const bool same_id = (!previous->instrument_id().empty()
                          && (previous->instrument_id() == meas->instrument_id()));
    const bool same_det_type = (previous->detector_type() != SpecUtils::DetectorType::Unknown)
                                && (previous->detector_type() == meas->detector_type());
    const bool same_mfr_model = (!previous->manufacturer().empty()
                                 && (previous->manufacturer() == meas->manufacturer())
                                 && (previous->instrument_model() == meas->instrument_model()));

    if( same_id || same_det_type || same_mfr_model )
    {
      meas->setPeakFitDetPrefs( previous->peakFitDetPrefs() );
      return;
    }
  }//if( previous && previous->peakFitDetPrefs() )

  // 3. DetectorPeakResponse has prefs
  if( meas->detector() && meas->detector()->peakFitDetPrefs() )
  {
    auto prefs = make_shared<PeakFitDetPrefs>( *meas->detector()->peakFitDetPrefs() );
    prefs->m_source = PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse;
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
    meas->setPeakFitDetPrefs( with_legacy_roi_pref( prefs, this ) );
#else
    meas->setPeakFitDetPrefs( prefs );
#endif
    return;
  }

  // 4. Default for SpecUtils::DetectorType + keyword matching, and 6. the application default: both
  //  in `default_peak_fit_prefs`, below (so if step 5 is enabled, split that function around it).

  // 5. From the spectral data: done after the load, not here - the background hint-peak search
  //  (`searchForHintPeaks`) classifies the detector type from the widths of the peaks it fits, and,
  //  for HPGe and CZT with no skew set, detects the peak skew from them (`PeakSkewDetect`); the
  //  result is applied in `setHintPeaks`, with `LoadingSource::FromSpectralData`.  (The peak-fit
  //  entry points, e.g. fit_peak_from_double_click, also classify the detector type synchronously if
  //  it is still Unknown when a peak is fit.)

  // 4. and 6.
#if( ALLOW_USE_LEGACY_ROI_CONTINUUM_RULES )
  meas->setPeakFitDetPrefs( with_legacy_roi_pref( default_peak_fit_prefs( *meas ), this ) );
#else
  meas->setPeakFitDetPrefs( default_peak_fit_prefs( *meas ) );
#endif
}//void determinePeakFitDetPrefs(...)


std::pair<std::shared_ptr<DetectorPeakResponse>,bool>
InterSpec::findDefaultDetectorResponse( const SpecUtils::DetectorType type,
                                        const std::string &serial_number,
                                        const std::string &manufacturer,
                                        const std::string &model,
                                        const bool tryDefaultDrf,
                                        std::shared_ptr<DataBaseUtils::DbSession> sql,
                                        const long long db_user_id,
                                        const std::string &gadras_search_paths )
{
  //First see if the user has opted for a detector for this serial number of
  //  detector model
  shared_ptr<DetectorPeakResponse> det
                 = DrfSelect::getUserPreferredDetector( sql, db_user_id, serial_number, type, model );
  if( det )
    return { det, true };

  if( (type == SpecUtils::DetectorType::Unknown) || !tryDefaultDrf )
    return { nullptr, false };

  try
  {
    det = DrfSelect::initARelEffDetector( type, manufacturer, model );
  }catch( std::exception & )
  {
  }

  if( !det )
  {
    try
    {
      det = DrfSelect::initAGadrasDetector( type, gadras_search_paths );
    }catch( std::exception & )
    {
    }
  }//if( !det )

  return { det, false };
}//findDefaultDetectorResponse(...)


void InterSpec::loadDetectorResponseFunction( std::shared_ptr<SpecMeas> meas,
                                              SpecUtils::DetectorType type,
                                              const std::string serial_number,
                                              const std::string manufacturer,
                                              const std::string model,
                                              const bool tryDefaultDrf,
                                              std::shared_ptr<DataBaseUtils::DbSession> sql,
                                              const long long db_user_id,
                                              const std::string gadras_search_paths,
                                              const WidgetUtils::WidgetHandle &viewerHandle,
                                              const std::string sessionId )
{
  if( !meas )
    return;

  const pair<shared_ptr<DetectorPeakResponse>,bool> found
             = findDefaultDetectorResponse( type, serial_number, manufacturer, model, tryDefaultDrf,
                                            sql, db_user_id, gadras_search_paths );
  const shared_ptr<DetectorPeakResponse> det = found.first;
  const bool usingUserDefaultDet = found.second;
  if( !det )
    return;
  
  WServer::instance()->post( sessionId, [viewerHandle, meas, det, usingUserDefaultDet](){
    //ToDo: could add button to remove association with DRF in database,
    //      similar to the "Start Fresh Session" button.  Skeleton code to do this
    //      can be found by searching for "WarningMsgShowOnBoardRiid"

    InterSpec * const viewer = viewerHandle.resolve_as<InterSpec>();
    if( !viewer )
      return;  //"Clear Session..." (or similar) replaced the InterSpec that asked for this DRF

    if( meas != viewer->m_dataMeasurement )
    {
      cerr << "Foreground changed by the time DRF was loaded." << endl;
      return;
    }

    // A DRF chosen while this one was being looked up (e.g., by the user, or the assistant's
    //  `load_spectrum_file` / `load_detector_efficiency_function` tools) takes precedence.
    if( meas->detector() && meas->detector()->isValid() )
      return;
    
    const bool wasModified = meas->modified();
    const bool wasModifiedSinceDecode = meas->modified_since_decode();
      
    meas->setDetector( det );

    // Update PeakFitDetPrefs from DRF if the user hasnt explicitly set them
    if( update_peak_fit_prefs_for_drf( *meas, det.get(), viewer->m_displayedSamples,
                                       viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground ) ) )
      viewer->m_peakFitDetPrefsChanged.emit();

    if( !wasModified )
      meas->reset_modified();

    if( !wasModifiedSinceDecode )
      meas->reset_modified_since_decode();

    viewer->m_detectorChanged.emit( det );

    const char *msg_key = (usingUserDefaultDet ? "info-user-default-drf" : "info-app-default-drf");
    passMessage( WString::tr(msg_key), WarningWidget::WarningMsgInfo );

    WApplication *app = WApplication::instance();
    if( app )
      app->triggerUpdate();
  } );
  
}//void InterSpec::loadDetectorResponseFunction( WApplication *app )


void InterSpec::doFinishupSetSpectrumWork( std::shared_ptr<SpecMeas> meas,
                                  vector<std::function<void(void)> > workers )
{
  if( !meas || workers.empty() )
    return;

  // The workers do not modify `meas` (changes go through `WServer::post` to the session, which keeps
  //  the modified flags itself - see `loadDetectorResponseFunction`), so the modified flags are not
  //  saved and restored around them: the session thread may legitimately modify `meas` (e.g., the user
  //  adds a peak) while they run - especially while they wait on the database - and restoring the
  //  flags would discard that change, so it would never be auto-saved.
  SpecUtilsAsync::ThreadPool pool;
  for( size_t i = 0; i < workers.size(); ++i )
    pool.post( workers[i] );
  pool.join();
}//void InterSpec::doFinishupSetSpectrumWork( std::function<void(void)> workers )


void InterSpec::setSpectrum( std::shared_ptr<SpecMeas> meas,
                             std::set<int> sample_numbers,
                             const SpecUtils::SpectrumType spec_type,
                             const Wt::WFlags<SetSpectrumOptions> options )
{
  UndoRedoManager::BlockUndoRedoInserts blocker;

  const int spectypeindex = static_cast<int>( spec_type );
  
  vector< std::function<void(void)> > furtherworkers;
  
  const bool wasModified = (meas ? meas->modified() : false);
  const bool wasModifiedSinceDecode = (meas ? meas->modified_since_decode() : false);
  
  if( m_useInfoWindow && meas )
  {
    // If we are loading a state from the "Welcome To InterSpec" screen, we dont want to delete
    //  m_useInfoWindow because we will still use it, so instead we'll try deleting the window on
    //  the next go around of the event loop.
    // In Wt4, WApplication::bind() was removed; lambda passed directly to WServer::post()
    const std::string sessionId = wApp->sessionId();
    const WidgetUtils::WidgetHandle viewer_handle( this );  //"Clear Session..." may delete us before then
    WServer::instance()->post( sessionId, [viewer_handle](){
      InterSpec * const viewer = viewer_handle.resolve_as<InterSpec>();
      if( viewer )
        viewer->deleteWelcomeDialog( false );
      wApp->triggerUpdate();
    } );
  }//if( meas )
  
  std::shared_ptr<SpecMeas> previous = measurment(spec_type);
  const set<int> prevsamples = displayedSamples(spec_type);
  const vector<string> prevdets = detectorsToDisplay(spec_type);
  const bool sameSpecFile = (meas==previous);
  std::shared_ptr<const SpecUtils::Measurement> prev_display = m_spectrum->histUsedForXAxis();
  

  if( (spec_type == SpecUtils::SpectrumType::Foreground) && previous && (previous != meas) )
  {
#if( USE_DB_TO_STORE_SPECTRA && !BUILD_AS_UNIT_TEST_SUITE )
    // Not done for the unit-test suite: this posts the DB save to the session on a 25 ms timer, but
    //  test fixtures destroy the session as soon as the test body returns, so the timer instead
    //  hits the "session dead" fallback (which asserts).
    saveStateAtForegroundChange( true ); //This function will check "AutoSaveSpectraToDb" pref
#endif //#if( USE_DB_TO_STORE_SPECTRA && !BUILD_AS_UNIT_TEST_SUITE )
    
    // Save tool states the user changed to the file (and samples) they were made for.  The
    //  "Isotopics from peaks" tool stays open, and gets the new files state at the end of this function.
    syncToolStatesToForegroundSpecMeas();
    
    // Close Shielding/Source fit Window
    if( m_shieldingSourceFitWindow )
    {
      try{ closeShieldingSourceFit(); }catch(...){ assert( 0 ); }
    }
    
#if( USE_REL_ACT_TOOL )
    if( m_relActAutoGui )
    {
      try{ handleRelActAutoClose(); }catch(...){ assert( 0 ); }
    }
#endif

    if( m_riidDisplay )
      programmaticallyCloseRiidResults();
    
#if( USE_LLM_INTERFACE )
    // Save LLM conversation history to previous SpecMeas before switching foreground
    syncLlmHistoryToSpecMeas();
#endif
  }//if( (spec_type == SpecUtils::SpectrumType::Foreground) && !!previous && (previous != meas) )

#if( USE_LLM_INTERFACE )
  // The same file again (e.g., other samples of it picked in "Spectrum Files"): the conversation is
  //  swapped for the new samples' one at the end of this function, so keep the current one first.
  if( (spec_type == SpecUtils::SpectrumType::Foreground) && meas && (previous == meas) )
    syncLlmHistoryToSpecMeas();
#endif
  
  // The same file again (e.g., other samples of it): save tool states the user changed for the samples
  //  they were made for; the states for the new samples are loaded at the end of this function.
  if( (spec_type == SpecUtils::SpectrumType::Foreground) && meas && (previous == meas) )
    syncToolStatesToForegroundSpecMeas();
  
  if( !!meas && isMobile() && !toolTabsVisible()
      /* && options.test(SetSpectrumOptions::CheckToPreservePreviousEnergyCal) */
      && m_referencePhotopeakLines  && (spec_type == SpecUtils::SpectrumType::Foreground) )
  {
    m_referencePhotopeakLines->clearAllLines();
  }
  
  string msg;
  switch( spec_type )
  {
    case SpecUtils::SpectrumType::Foreground:
      if( !sameSpecFile )
      {
        deletePeakEdit();
        closeFitSkewParamsWindow();
      }

      m_exportSpecFileMenu->setDisabled( !meas );
    break;
    
    case SpecUtils::SpectrumType::SecondForeground:
    case SpecUtils::SpectrumType::Background:
    break;
  }//switch( spec_type )

  if( meas
      /*&& sample_numbers.empty() */
      && !sameSpecFile
      && (spec_type==meas->displayType())
      && meas->displayedSampleNumbers().size() )
  {
    sample_numbers = meas->displayedSampleNumbers();
  }
  
  
  switch( spec_type )
  {
    case SpecUtils::SpectrumType::Foreground:
      m_detectorChangedConnection.disconnect();
      m_detectorModifiedConnection.disconnect();
      m_displayedSpectrumChanged.disconnect();
      
      if( meas )
      {
        //Lets keep using the same detector if we are loading a new spectrum
        //  with the same number of bins, but doesnt have a detector of its own
        const bool sameNBins = ( m_dataMeasurement && meas
               && (m_dataMeasurement->num_gamma_channels()==meas->num_gamma_channels()) );

        std::shared_ptr<DetectorPeakResponse> old_det;
        if( m_dataMeasurement )
          old_det = m_dataMeasurement->detector();

        if( meas && (!meas->detector() || !meas->detector()->isValid() )
            && old_det && old_det->isValid()
            && sameNBins && meas->num_gamma_channels() )
        {
          meas->setDetector( old_det );
        }

        if( meas->detector() != old_det )
        {
          auto drf = meas->detector();
          m_detectorChanged.emit( meas->detector() );
          
          if( drf )
          {
            auto drfcopy = std::make_shared<DetectorPeakResponse>( *drf );
            const long long userId = m_user.id();
            // A database session of the worker's own: Dbo sessions (and their pointers) are not thread safe.
            auto worker_sql = std::make_shared<DataBaseUtils::DbSession>( *m_sql );
            std::function<void(void)> worker = [drfcopy, userId, sql = worker_sql](){
              DrfSelect::updateLastUsedTimeOrAddToDb( drfcopy, userId, sql );
            };
            boost::asio::post( WServer::instance()->ioService(), worker );
          }
        }//if( meas->detector() != old_det )
      
        if( !meas->detector() /* && (detType != SpecUtils::DetectorType::Unknown) */ )
        {
          const bool doLoadDefault = UserPreferences::preferenceValue<bool>( "LoadDefaultDrf", this );
          
          const string &manufacturer = meas->manufacturer();
          const string &model = meas->instrument_model();
          const string &serial_num = meas->instrument_id();
          SpecUtils::DetectorType type = meas->detector_type();
          if( type == SpecUtils::DetectorType::Unknown )
            type = SpecMeas::guessDetectorTypeFromFileName( meas->filename() );
          
          {
            // The worker runs on a thread pool, so resolve everything it needs from this InterSpec
            //  here on the session thread; it must not touch `this`.
            const string sessionId = wApp->sessionId();
            const long long db_user_id = m_user.id();
            const string gadras_paths = DrfSelect::gadrasDrfSearchPaths( this );
            const WidgetUtils::WidgetHandle viewerHandle( this );
            // A database session of the worker's own: Dbo sessions (and their pointers) are not thread safe.
            auto worker_sql = std::make_shared<DataBaseUtils::DbSession>( *m_sql );
            std::function<void()> worker = [meas, type, serial_num, manufacturer, model, doLoadDefault,
                                            sql = worker_sql, db_user_id, gadras_paths, viewerHandle, sessionId](){
              loadDetectorResponseFunction( meas, type, serial_num, manufacturer, model, doLoadDefault,
                                            sql, db_user_id, gadras_paths, viewerHandle, sessionId );
            };
            furtherworkers.push_back( worker );
          }
        }//if( we could try to load a detector type )

        SpecMeas *measPtr = meas.get();
        m_detectorChangedConnection = m_detectorChanged.connect( this, [this, measPtr]( std::shared_ptr<DetectorPeakResponse> drf ){
          measPtr->detectorChangedCallback( drf );

          // A DRF the user picks brings its peak-fit prefs (e.g., a GADRAS detector's peak shape),
          //  unless the user has set the spectrum's prefs themselves.
          const bool is_fg = (measPtr == m_dataMeasurement.get());
          if( update_peak_fit_prefs_for_drf( *measPtr, drf.get(), is_fg ? m_displayedSamples : set<int>{},
                          is_fg ? displayedHistogram( SpecUtils::SpectrumType::Foreground ) : nullptr ) )
            m_peakFitDetPrefsChanged.emit();
        } );
        m_detectorModifiedConnection = m_detectorModified.connect( this, [measPtr]( std::shared_ptr<DetectorPeakResponse> drf ){
          measPtr->detectorChangedCallback( drf );
        } );
        m_displayedSpectrumChanged = m_displayedSpectrumChangedSignal.connect( this, [measPtr]( const SpecUtils::SpectrumType a1,
            std::shared_ptr<SpecMeas> a2, const std::set<int> a3, const std::vector<std::string> a4 ){
          measPtr->displayedSpectrumChangedCallback( a1, a2, a3, a4 );
        } );
      }//if( meas )

      // Determine PeakFitDetPrefs for new foreground
      if( meas )
        determinePeakFitDetPrefs( meas, m_dataMeasurement );

      m_dataMeasurement = meas;

      // Emit after m_dataMeasurement is set, so handlers reading
      //  measurment(Foreground) get the new measurement.
      if( meas )
        m_peakFitDetPrefsChanged.emit();

      findAndSetExcludedSamples( sample_numbers );

      if( !sameSpecFile && m_shieldingSourceFit )
        m_shieldingSourceFit->newForegroundSet();
    break;

    case SpecUtils::SpectrumType::SecondForeground:
      m_secondDataMeasurement = meas;
      m_sectondForgroundSampleNumbers = sample_numbers;
      if( meas && m_sectondForgroundSampleNumbers.empty() )
        m_sectondForgroundSampleNumbers = meas->sample_numbers();
    break;

    case SpecUtils::SpectrumType::Background:
      m_backgroundMeasurement = meas;
      m_backgroundSampleNumbers = sample_numbers;
      if( meas && m_backgroundSampleNumbers.empty() )
        m_backgroundSampleNumbers = meas->sample_numbers();
    break;
  };//switch( spec_type )

  if( msg.size() )
    passMessage( msg, 0 );

  
  //If loading a new foreground that has a different number of channels than
  //  the background/secondary, and differnet number of bins than previous
  //  foreground, get rid of the background/secondary since the user probably
  //  isnt interested in files from a completely different detector anymore.
  if( spec_type == SpecUtils::SpectrumType::Foreground && m_dataMeasurement && !sameSpecFile )
  {
    //Assume we will use all the detectors (just to determine binning)
    const vector<string> &detectors = m_dataMeasurement->detector_names();
    
    size_t num_foreground_channels = 0;
    try
    {
      auto energy_cal = m_dataMeasurement->suggested_sum_energy_calibration( sample_numbers, detectors );
      if( energy_cal )
        num_foreground_channels = energy_cal->num_channels();
    }catch( std::exception & )
    {

    }

    // Compare numbers of channels (`channel_energies()` has one more entry than there are channels)
    const size_t prev_num_channels = prev_display ? prev_display->num_gamma_channels() : size_t(0);

    const bool diff_fore_nchan = (!prev_num_channels || !num_foreground_channels
                                  || (prev_num_channels != num_foreground_channels));

    size_t num_sec_channel = 0, num_back_channel = 0;
    if( m_secondDataMeasurement )
      num_sec_channel = m_secondDataMeasurement->num_gamma_channels();
    if( m_backgroundMeasurement )
      num_back_channel = m_backgroundMeasurement->num_gamma_channels();
    
    if( diff_fore_nchan && num_sec_channel && (num_sec_channel != num_foreground_channels) )
    {
      m_secondDataMeasurement = nullptr;
      m_spectrum->setSecondData( nullptr );
      
      m_displayedSpectrumChangedSignal.emit( SpecUtils::SpectrumType::SecondForeground,
                                             nullptr, {}, {} );
    }//if( num_sec_channel )
    
    if( diff_fore_nchan && num_back_channel && num_foreground_channels && (num_back_channel != num_foreground_channels) )
    {
      m_backgroundMeasurement = nullptr;
      m_spectrum->setBackground( nullptr );
      m_displayedSpectrumChangedSignal.emit( SpecUtils::SpectrumType::Background, nullptr, {}, {} );
    }//if( nSecondBins )
  }//if( spec_type == SpecUtils::SpectrumType::Foreground )
  
  
  
  //Fall throughs intentional
  switch( spec_type )
  {
    case SpecUtils::SpectrumType::Foreground:
      updateGuiForPrimarySpecChange( sample_numbers );
#if( USE_DB_TO_STORE_SPECTRA )
      updateSaveWorkspaceMenu();
#endif
      displayForegroundData( false );
      displayTimeSeriesData();
      
    case SpecUtils::SpectrumType::SecondForeground:
      displaySecondForegroundData();
      
    case SpecUtils::SpectrumType::Background:
      displayBackgroundData();
  };//switch( spec_type )
  
  
  if( !sameSpecFile )
  {
    const bool enableScaler = (m_secondDataMeasurement || m_backgroundMeasurement);
    const int windex_0 = m_spectrum->yAxisScalersIsVisible() ? 0 : 1;
    const int windex_1 = m_spectrum->yAxisScalersIsVisible() ? 1 : 0;
    m_showYAxisScalerItems[windex_0]->hide();
    m_showYAxisScalerItems[windex_1]->show();
  }//if( !sameSpecFile )
  
  //Making fcn call take current data as a argument so that if this way a
  //  recalibration happens (which will change m_spectrum->data()), then the
  //  peak fit routine will get the correct data to use.
  std::function<void(std::shared_ptr<const SpecUtils::Measurement>)> propigate_peaks_fcns;
  
  const bool askToPropigatePeaks
          = UserPreferences::preferenceValue<bool>( "AskPropagatePeaks", this );
  if( askToPropigatePeaks
     && options.test(InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal)
     && !sameSpecFile && meas && m_dataMeasurement && previous && m_spectrum->data()
     && spec_type==SpecUtils::SpectrumType::Foreground
     && previous->instrument_id()==meas->instrument_id()
     && previous->num_gamma_channels()==meas->num_gamma_channels() )
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> prevpeak, currpeaks;
    
    //Call const version of peaks so a new deque wont be created if it doesnt exist.
    prevpeak = std::const_pointer_cast<const SpecMeas>(previous)->peaks(prevsamples);
    currpeaks = std::const_pointer_cast<const SpecMeas>(m_dataMeasurement)->peaks(m_displayedSamples);
    
    if( prevpeak && !prevpeak->empty() && (!currpeaks || currpeaks->empty()) )
    {
      std::vector<PeakDef> input_peaks;
      for( const auto &p : *prevpeak )
      {
        if( p )  //Shouldnt be necassary, but JIC
          input_peaks.push_back( *p );
      }
      
      vector<PeakDef> original_peaks;
      
#if( USE_REL_ACT_TOOL )
      // For some reason loading javascript from inside a
      //  `WServer::instance()->post( sessionid, [=](){...} );`
      //  call doesnt seem to work okay, or at least load the JS before
      //  doing the other JS - so since `PeakSelectorWindow` _may_ make
      //  a RelEffPlot, we'll load the JS here, just to make sure its ready.
      wApp->require( "InterSpec_resources/RelEffPlot.js" );
#endif
      
      const std::string sessionid = wApp->sessionId();
      std::shared_ptr<const PeakFitDetPrefs> propFitPrefs = m_dataMeasurement ? m_dataMeasurement->peakFitDetPrefs() : nullptr;
      if( !propFitPrefs && m_dataMeasurement && m_dataMeasurement->detector() )
        propFitPrefs = m_dataMeasurement->detector()->peakFitDetPrefs();
      propigate_peaks_fcns = [input_peaks, original_peaks, propFitPrefs, sessionid]( std::shared_ptr<const SpecUtils::Measurement> data ){
        PeakSearchGuiUtils::fit_template_peaks( data, input_peaks, original_peaks,
                       PeakSearchGuiUtils::PeakTemplateFitSrc::PreviousSpectrum,
                       propFitPrefs, sessionid );
      };
    }//if( prev spec had peaks and new one doesnt )
  }//if( should propogate peaks )
  

  deleteEnergyCalPreserveWindow();

  if( options.test(SetSpectrumOptions::CheckToPreservePreviousEnergyCal)
      && !sameSpecFile && m_energyCalTool && !!meas && !!m_dataMeasurement
      && UserPreferences::preferenceValue<bool>("AskPreserveEnergyCal", this)
     )
  {
    switch( spec_type )
    {
      case SpecUtils::SpectrumType::Foreground:
        if( EnergyCalPreserveWindow::candidate(meas,previous) )
          m_preserveCalibWindow = AuxWindow::make<EnergyCalPreserveWindow>( meas, spec_type,
                                         previous, spec_type, m_energyCalTool.get() );
      break;
    
      case SpecUtils::SpectrumType::SecondForeground:
      case SpecUtils::SpectrumType::Background:
        if( EnergyCalPreserveWindow::candidate(meas,m_dataMeasurement) )
          m_preserveCalibWindow = AuxWindow::make<EnergyCalPreserveWindow>( meas, spec_type,
                                                m_dataMeasurement, SpecUtils::SpectrumType::Foreground,
                                                m_energyCalTool.get() );
      break;
    };//switch( spec_type )
  
    if( m_preserveCalibWindow )
    {
      if( propigate_peaks_fcns )
      {
        m_preserveCalibWindow->finished().connect( this, [this, propigate_peaks_fcns](){
          deleteEnergyCalPreserveWindow();
          std::shared_ptr<const SpecUtils::Measurement> data = m_spectrum->data();
          boost::asio::post( WServer::instance()->ioService(), std::bind([=](){ propigate_peaks_fcns(data); }) );
        } );
        
        propigate_peaks_fcns = nullptr;
      }else
      {
        m_preserveCalibWindow->finished().connect( this, &InterSpec::deleteEnergyCalPreserveWindow );
      }//if( propigate_peaks_fcns ) / else
      
    }
  }//if( !sameSpecFile && m_energyCalTool && !!meas )
  
  if( propigate_peaks_fcns )
  {
    std::shared_ptr<const SpecUtils::Measurement> data = m_spectrum->data();
    boost::asio::post( WServer::instance()->ioService(), std::bind([=](){ propigate_peaks_fcns(data); }) );
    propigate_peaks_fcns = nullptr;
  }
  
  switch( spec_type )
  {
    case SpecUtils::SpectrumType::Foreground:
      if( !!m_dataMeasurement && ((!m_dataMeasurement)!=(!previous)) )
        doJavaScript( "window._IS.HasForeground=1;" );
      else if( !m_dataMeasurement )
        doJavaScript( "window._IS.HasForeground=0;" );
    break;
    
    case SpecUtils::SpectrumType::SecondForeground: case SpecUtils::SpectrumType::Background:
      if( !!meas && !m_dataMeasurement )
        passMessage( WString::tr("err-no-foreground"), WarningWidget::WarningMsgHigh );
    break;
  }//switch( spec_type )
  
  
  // Update the energy calibration tool, as there is new data.
  //  We emit the sample numbers actually displayed (e.g., all valid foreground samples when the
  //  caller passed an empty set), so listeners dont record or show the empty request.
  const auto shownDets = detectorsToDisplay(spec_type);
  const set<int> shownSamples = displayedSamples(spec_type);
  m_displayedSpectrumChangedSignal.emit( spec_type, meas, shownSamples, shownDets );
  
  if( meas )
  {
    if( !wasModified )
      meas->reset_modified();
    if( !wasModifiedSinceDecode )
      meas->reset_modified_since_decode();
  }//if( meas )
  
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  if( spec_type == SpecUtils::SpectrumType::Foreground )
  {
    const bool hasGps = (meas && meas->has_gps_info());
    if( m_mapMenuItem )
      m_mapMenuItem->setDisabled( !hasGps );
    
    if( hasGps )
    {
      const std::string type = SpecUtils::descriptionText(spec_type);
      
      WString js = WString("{1}"
                 "<div onclick="
                 "\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'showMap-{2}');"
                 "try{this.parentElement.parentElement.remove();}catch(e){}"
                 "return false;\" "
                 "class=\"clearsession\">"
                 "<span class=\"clearsessiontxt\">{3}</span></div>"
                 )
        .arg( WString::tr("info-has-gps-txt") )
        .arg( type )
        .arg( WString::tr("info-has-gps-btn") );
      
      m_warnings->addMessageUnsafe( js, WarningWidget::WarningMsgShowOnBoardRiid, 20000 );
    }//if( hasGps )
  }//if( spec_type == SpecUtils::SpectrumType::Foreground )
#endif //#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  
#if( USE_SEARCH_MODE_3D_CHART )
  const bool isSearchData = (m_dataMeasurement && m_dataMeasurement->passthrough());
  if( m_searchMode3DChart )
    m_searchMode3DChart->setDisabled( !isSearchData );
#endif

  if( m_showRiidResults )
  {
    const bool showRiid = m_dataMeasurement && m_dataMeasurement->detectors_analysis();
    m_showRiidResults->setDisabled( !showRiid );
  }
  
  checkEnableViewImageMenuItem();
  
  //Right now, we will only search for hint peaks for foreground
  switch( spec_type )
  {
    case SpecUtils::SpectrumType::Foreground:
    case SpecUtils::SpectrumType::Background:
    {
      const bool is_fore = (spec_type == SpecUtils::SpectrumType::Foreground);
      const shared_ptr<SpecMeas> &meas = is_fore ? m_dataMeasurement : m_backgroundMeasurement;
      shared_ptr<const SpecUtils::Measurement> spectrum = is_fore ? m_spectrum->data() : m_spectrum->background();
      
      if( meas && !meas->automatedSearchPeaks(sample_numbers) )
      {
        shared_ptr<const PeakFitDetPrefs> hintFitPrefs = meas->peakFitDetPrefs();

        // We wont search for hint peaks if we are running unit tests - so it wont take forever
#if( !BUILD_AS_UNIT_TEST_SUITE )
        searchForHintPeaks( meas, sample_numbers, spectrum, hintFitPrefs );
#endif //#if( !BUILD_AS_UNIT_TEST_SUITE )
      }else if( meas )
      {
        m_hintPeaksSet.emit(spec_type);
      }
      
      break;
    }//case Foreground/Background
      
    case SpecUtils::SpectrumType::SecondForeground:
      break;
  }//switch( spec_type )

  // For a newly-displayed multi-detector foreground, quickly check whether gain-matching the
  //  detectors would improve their consistency, and if so offer it via a toast.
#if( !BUILD_AS_UNIT_TEST_SUITE )
  if( (spec_type == SpecUtils::SpectrumType::Foreground) && m_dataMeasurement
      && (m_dataMeasurement->gamma_detector_names().size() > 1) )
  {
    checkForDetectorGainMatch( m_dataMeasurement, sample_numbers );
  }
#endif //#if( !BUILD_AS_UNIT_TEST_SUITE )


  //Lets see if there are any parse warnings that we should give to the user.
  if( meas && !sameSpecFile && !(options & InterSpec::SetSpectrumOptions::SkipParseWarnings) )
  {
    // Runs on a worker thread; it touches no InterSpec state, and hands the messages back through
    //  WServer::post, which is a no-op if the session has since ended.
    const string sessionId = wApp->sessionId();

    auto checkForWarnings = [sample_numbers,sessionId,meas](){
      set<string> givenwarnings;
      for( const auto &msg : meas->parse_warnings() )
        givenwarnings.insert( msg );
      
      // @TODO Check if sample_numbers could be empty if the user wants all samples displayd
      for( const auto &m : meas->measurements() )
      {
        if( !m || !sample_numbers.count(m->sample_number()) )
          continue;
        
        for( const auto &msg : m->parse_warnings() )
          givenwarnings.insert( msg );
      }//for( const auto &m : meas->measurements() )
      
      if( !givenwarnings.empty() )
      {
        WServer::instance()->post( sessionId, [givenwarnings](){
          for( const auto &msg : givenwarnings )
            passMessage( msg, WarningWidget::WarningMsgMedium );
          wApp->triggerUpdate();
        } );
      }//if( !givenwarnings.empty() )
    };//checkForWarnings lamda
    
    furtherworkers.push_back( checkForWarnings );
  }//if( meas && !sameSpecFile )
  
  // Check if there are RIID analysis results in the file, and if so let the user know.
  if( !sameSpecFile && meas && meas->detectors_analysis()
     && options.test(SetSpectrumOptions::CheckForRiidResults) )
  {
    auto ana = meas->detectors_analysis();
    
    // We'll show the analysis results for the foreground, no matter what if its not-empty (e.g., it
    //  might only have algorithm version information).  But for background and second foreground,
    //  we'll only show if there is an identified nuclide - perhaps we shouldnt ever show for the
    //  background/secondary.
    bool worthShowing = true;
    switch( spec_type )
    {
      case SpecUtils::SpectrumType::Foreground:
        worthShowing = !ana->is_empty();
        break;
        
      case SpecUtils::SpectrumType::SecondForeground:
      case SpecUtils::SpectrumType::Background:
        worthShowing = false;
        for( const auto &r : ana->results_ )
          worthShowing = (worthShowing || !r.nuclide_.empty());
        break;
    }//switch( spec_type )
    
    // Also, only show popup if we are only using this file for this display type.
    //  Note though that if someone loads a file as a background, then changes it to a foreground,
    //  they wont get the RIID notification popup
    const int nusedfor = static_cast<int>( meas == m_dataMeasurement )
                         + static_cast<int>( meas == m_backgroundMeasurement )
                         + static_cast<int>( meas == m_secondDataMeasurement );
    
    // Only show notification when we arent already showing the file
    if( worthShowing && (nusedfor == 1) )
    {
      const std::string type = SpecUtils::descriptionText(spec_type);
      
      WString js = WString(
        "{1}: {2}"
        "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'showRiidAna-{3}');try{this.parentElement.parentElement.remove();}catch(e){} return false;\" class=\"clearsession\">"
          "<span class=\"clearsessiontxt\">{4}</span>"
        "</div>")
      .arg( WString::tr("info-has-rid-txt") )
      .arg( riidAnaSummary(meas) )
      .arg( type )
      .arg( WString::tr("info-has-rid-btn") )
      ;
      
      m_warnings->addMessageUnsafe( js, WarningWidget::WarningMsgShowOnBoardRiid, 20000 );
    }//if( nusedfor == 1 )
  }//if( meas && !sameSpecFile )
  
#if( USE_REMOTE_RID )
  if( meas && !options.test(SetSpectrumOptions::SkipExternalRid) )
  {
    const ExternalRidAuotCallPref pref = RemoteRid::external_rid_call_pref( this );
    
    if( pref != ExternalRidAuotCallPref::DoNotCall )
    {
      // Posted to the session from a worker (below), by which time "Clear Session..." may have
      //  replaced this InterSpec - so name it by widget id rather than capturing `this`.
      const WidgetUtils::WidgetHandle viewerHandle( this );
      auto callExternalRid = [viewerHandle,sameSpecFile](){
        InterSpec * const viewer = viewerHandle.resolve_as<InterSpec>();
        if( !viewer )
          return;

        Wt::WFlags<RemoteRid::AnaFileOptions> flags;

        // When a search or portal file is loaded as foreground we could be a little smarter
        //  in deciding if we should submit the whole file, or just the displayed sample
        if( sameSpecFile )
          flags |= RemoteRid::AnaFileOptions::OnlyDisplayedSearchSamples;

        RemoteRid::startAutomatedOnLoadAnalysis( viewer, flags );
      };//callExternalRid lamda
      
      const string appid = wApp->sessionId();
      
      auto postExternalRid = [appid, callExternalRid](){
        WServer::instance()->post( appid, callExternalRid );
      };
      
      furtherworkers.push_back( postExternalRid );
    }//if( user selected to call either external REST API, or external EXE )
  }//if( meas )
#endif //#if( USE_REMOTE_RID )
  
  if( meas && furtherworkers.size() )
  {
    std::function<void(void)> worker = [meas, furtherworkers](){
      doFinishupSetSpectrumWork( meas, furtherworkers );
    };
    boost::asio::post( WServer::instance()->ioService(), worker );
  }//if( meas && furtherworkers.size() )
  
  if( m_mobileBackButton && m_mobileForwardButton )
  {
    if( !toolTabsVisible() && meas && spec_type==SpecUtils::SpectrumType::Foreground
        && !meas->passthrough() && (meas->sample_numbers().size()>1) )
    {
      m_mobileBackButton->setHidden(false);
      m_mobileForwardButton->setHidden(false);
    }else
    {
      m_mobileBackButton->setHidden(true);
      m_mobileForwardButton->setHidden(true);
    }
  }//if( m_mobileBackButton && m_mobileForwardButton )
  
  
  //Check for warnings from parsing the file, and display to user - not
  //  implemented well yet.
  if( m_dataMeasurement && (spec_type == SpecUtils::SpectrumType::Foreground) )
  {
    shared_ptr<const SpecUtils::EnergyCalibration> energy_cal;
    try
    {
      energy_cal = m_dataMeasurement->suggested_sum_energy_calibration( sample_numbers,
                                                             m_dataMeasurement->detector_names() );
    }catch( std::exception & )
    {
    }
    
    if( !energy_cal )
      passMessage( WString::tr("warn-no-energy-cal"), WarningWidget::WarningMsgMedium );
  }//if( spec_type == SpecUtils::SpectrumType::Foreground && m_dataMeasurement && !sameSpecFile )
  
  
  if( m_dataMeasurement
     && (spec_type == SpecUtils::SpectrumType::Foreground)
     && !sameSpecFile
     && !m_dataMeasurement->multimedia_data().empty() )
  {
    // Close the multimedia dialog if we open a new spectrum file
    if( m_multimedia )
      programmaticallyCloseMultimediaWindow();
    assert( !m_multimedia );
    
#if( USE_REMOTE_RID )
      if( m_autoRemoteRidResultDialog )
        programaticallyCloseAutoRemoteRidResultDialog();
#endif
    
    bool show_notification = false;
    for( const shared_ptr<const SpecUtils::MultimediaData> &mmd : m_dataMeasurement->multimedia_data() )
    {
      if( mmd && (mmd->data_.size() > 25) )
      {
        //const string mime = Wt::Utils::guessImageMimeTypeData( )
        show_notification = true;
      }
    }//for( const shared_ptr<const SpecUtils::MultimediaData> &mmd : m_dataMeasurement->multimedia_data() )
    
    if( show_notification )
    {
      const bool show = UserPreferences::preferenceValue<bool>( "AutoShowSpecMultimedia", this );
      if( show )
      {
        showMultimedia( SpecUtils::SpectrumType::Foreground );
      }else
      {
        const std::string type = SpecUtils::descriptionText(spec_type);
        WString js = WString(
          "{1}: "
          "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'showMultimedia-{2}');try{this.parentElement.parentElement.remove();}catch(e){} return false;\" class=\"clearsession\">"
            "<span class=\"clearsessiontxt\">{3}</span>"
          "</div>")
        .arg( WString::tr("info-has-img-txt") )
        .arg( type )
        .arg( WString::tr("info-has-img-btn") )
        ;
        
        m_warnings->addMessageUnsafe( js, WarningWidget::WarningMsgShowOnBoardRiid, 20000 );
      }
    }//if( show_notification )
  }//if( m_dataMeasurement && (spec_type == SpecUtils::SpectrumType::Foreground) )
  

  //Display a notice to the user about how they can select different portions of
  //  passthrough/search-mode data
  /*
  if( spec_type==SpecUtils::SpectrumType::Foreground && !!m_dataMeasurement
      && m_dataMeasurement->passthrough() )
  {
    const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", this );
  
    if( showToolTips )
    {
      const char *tip = "Clicking and dragging on the time-series (bottom)"
      " chart, will change the time range the energy spectrum"
      " is summed over.  You can also shift-click or"
      " shift-drag to add additional time spans."
      " Shift-clicking or shift dragging entirely within a"
      " currently used (highlighted) time span will remove"
      " that portion of the time span. Holding the 'alt' key"
      " while doing the above will perform the same actions,"
      " but for the background if it is the same spectrum"
      " file as the foreground.";
      passMessage( tip, WarningWidget::WarningMsgInfo );
    }//if( showToolTips )
  }//if( passthrough foreground )
   */
   
  // Show in the open analysis tools the states saved for the new foreground samples.
  if( (spec_type == SpecUtils::SpectrumType::Foreground)
     && (!sameSpecFile || (prevsamples != displayedSamples(spec_type))) )
  {
    reloadToolStatesForDisplayedForeground( !sameSpecFile );
  }
   
#if( USE_LLM_INTERFACE )
  // Load LLM conversation history from the new foreground SpecMeas.
  //  During benchmark SpectrumSequence steps, the conversation must be preserved across
  //  mid-sequence spectrum loads, so we skip the swap.
  if( (spec_type == SpecUtils::SpectrumType::Foreground)
     && meas && m_llmTool && !m_llmTool->shouldPreserveConversation() )
  {
    try
    {
      // For passthrough/search-mode data, use an empty sample set as the history key
      //  so that conversation history persists across time range changes.
      static const std::set<int> s_empty_sample_set;
      const std::set<int> &currentSamples = meas->passthrough()
        ? s_empty_sample_set
        : (sample_numbers.empty() ? displayedSamples( spec_type ) : sample_numbers);

      // Get the LLM history for these sample numbers
      auto nativeHistoryPtr = meas->llmConversationHistory( currentSamples );

      // Set the conversation history in the LLM tool
      m_llmTool->setConversationHistory( nativeHistoryPtr );
    }
    catch( const std::exception& e )
    {
      std::cerr << "Failed to load LLM conversation history from SpecMeas: " << e.what() << std::endl;
    }
  }
#endif
}//void setSpectrum(...)


void InterSpec::finishLoadUserFilesystemOpenedFile(
                                std::shared_ptr<SpecMeas> meas,
                                std::shared_ptr<SpectraFileHeader> header,
                                const SpecUtils::SpectrumType type )
{
  SpectraFileModel *fileModel = m_fileManager->model();
  
  try
  {
    const int row = fileModel->addRow( header );
    m_fileManager->displayFile( row, meas, type, true, true, 
            SpecMeasManager::VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets );
  }catch( std::exception & )
  {
    passMessage( "There was an error loading "
                 + (!!meas ? meas->filename() : string("spectrum file")),
                WarningWidget::WarningMsgHigh );
  }//try / catch
  
}//finishLoadUserFilesystemOpenedFile(...)


void InterSpec::promptUserHowToOpenFile( std::shared_ptr<SpecMeas> meas,
                                             std::shared_ptr<SpectraFileHeader> header )
{
  string filename = header->displayName().toUTF8();
  if( filename.size() > 25 )
  {
    SpecUtils::utf8_limit_str_size( filename, 25 );
    filename += "...";
  }
  
  SimpleDialog *dialog = SimpleDialog::make( WString::fromUTF8(filename), WString::tr("prompt-how-open") );
  WPushButton *button = dialog->addButton( WString::tr("Foreground"), WidgetUtils::ButtonRole::Affirm );
  button->clicked().connect( this, [this, meas, header](){ finishLoadUserFilesystemOpenedFile( meas, header, SpecUtils::SpectrumType::Foreground ); } );
  button->setFocus( true );

  button = dialog->addButton( WString::tr("Background"), WidgetUtils::ButtonRole::Neutral );
  button->clicked().connect( this, [this, meas, header](){ finishLoadUserFilesystemOpenedFile( meas, header, SpecUtils::SpectrumType::Background ); } );

  button = dialog->addButton( WString::tr("Secondary"), WidgetUtils::ButtonRole::Neutral );
  button->clicked().connect( this, [this, meas, header](){ finishLoadUserFilesystemOpenedFile( meas, header, SpecUtils::SpectrumType::SecondForeground ); } );
}//void promptUserHowToOpenFile(...)


void InterSpec::userOpenFile( std::shared_ptr<SpecMeas> meas, std::string displayFileName )
{
  assert( meas );
  if( !meas )
    throw runtime_error( "Invalid spectrum file." );
  
  if( !m_fileManager )  //shouldnt ever happen.
    throw runtime_error( "Internal logic error, no valid m_fileManager" );
   
  auto header = std::make_shared<SpectraFileHeader>( true, this );
  header->setFile( displayFileName, meas );
  
  bool couldBeBackground = true;
  if( !m_dataMeasurement || !meas
     || meas->uuid() == m_dataMeasurement->uuid() )
  {
    couldBeBackground = false;
  }else
  {
    couldBeBackground &= (m_dataMeasurement->instrument_id() == meas->instrument_id());
    couldBeBackground &= (m_dataMeasurement->num_gamma_channels() == meas->num_gamma_channels());
  }//if( !m_dataMeasurement || !meas )
  
  //Should we check if this meas has the same UUID as the second of background?
  
  if( couldBeBackground )
  {
    promptUserHowToOpenFile( meas, header );
    return;
  }else
  {
    cout << "Will load file " << displayFileName << " requested to be loaded at "
    << WDateTime::currentDateTime().toString(DATE_TIME_FORMAT_STR)
    << endl;
    
    SpectraFileModel *fileModel = m_fileManager->model();
    const int row = fileModel->addRow( header );
    m_fileManager->displayFile( row, meas, SpecUtils::SpectrumType::Foreground, true, true,
            SpecMeasManager::VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets );
    return;
  }
}//void InterSpec::userOpenFile( std::shared_ptr<SpecMeas> meas, std::string displayFileName )


bool InterSpec::userOpenFileFromFilesystem( const std::string path, std::string displayFileName  )
{
  try
  {
    if( displayFileName.empty() )
      displayFileName = SpecUtils::filename(path);
    
    assert( m_fileManager );
    if( !m_fileManager )  //shouldnt ever happen.
      throw runtime_error( "Internal logic error, no valid m_fileManager" );
    
    if( !SpecUtils::is_file(path) )
      throw runtime_error( "Could not access file '" + path + "'" );

#if( USE_USER_LIBRARY )
    // A package opened from the OS ("open with", a double-click): offer to install it.  Checked
    //  before trying it as a spectrum, which could read all of a large archive.  Like the other
    //  non-spectrum files below, no spectrum was opened, so e.g. the previous session still loads.
    if( UserLibrary::available() && UserLibraryPackage::looksLikePackage( displayFileName, path ) )
    {
      UserLibraryImportDialog::start( path, displayFileName );
      return false;
    }
#endif
  
    auto meas = make_shared<SpecMeas>();
    const bool success = meas->load_file( path, SpecUtils::ParserType::Auto, displayFileName );
    
    if( !success )
      throw runtime_error( "Failed to decode file" );
    
    userOpenFile( meas, displayFileName );
    return true;
  }catch( std::exception &e )
  {
    cerr << "Caught exception '" << e.what() << "' when trying to load '"
         << path << "'" << endl;

    // Not a spectrum - give the non-spectrum dispatcher a chance to claim it (DRF, CALp, LLM config,
    //  etc.), the same way in-app drag-drop does.  Only show the invalid-file message if nothing does.
    try
    {
      // If a ZIP file has only one file in it, that is opened right away, without asking the user.
      const int prev_num_files = m_fileManager ? m_fileManager->model()->rowCount() : 0;
      if( m_fileManager && SpecMeasManager::isZipFile( path )
         && m_fileManager->handleZippedFile( displayFileName, path, SpecUtils::SpectrumType::Foreground ) )
        return (m_fileManager->model()->rowCount() > prev_num_files);
      
      if( m_fileManager
         && m_fileManager->handleNonSpectrumFile( displayFileName, path, SpecUtils::SpectrumType::Foreground ) )
        return false;
    }catch( std::exception & )
    {
    }

    SpecMeasManager::displayInvalidFileMsg( displayFileName, e.what() );
    return false;
  }//try / catch

  return true;
}//bool userOpenFileFromFilesystem( const std::string filepath )


void InterSpec::handleAppUrl( const std::string &url_encoded_url )
{
  string url = Wt::Utils::urlDecode( url_encoded_url );
    
  // Check if the URL contains "RADDATA://G0/" (dont require start with - incase its a 'emailto:'
  //  URI or something)
  if( SpecUtils::icontains(url, "RADDATA://")
     || SpecUtils::istarts_with(url, "interspec://G0/") )
  {
#if( USE_QR_CODES )
    m_fileManager->handleSpectrumUrl( url_encoded_url );
    return;
#else
    throw runtime_error( "This build of InterSpec does not support spectra encoded in URLs." );
#endif
  }
  
  string host, path, query_str, frag;
  AppUtils::split_uri( url, host, path, query_str, frag );
  
  if( query_str.empty() && !SpecUtils::iequals_ascii(host, "about") )
    throw runtime_error( "No query string found in URI." );
  
  // I dont think we use the fragment component of URLs anywhere, but maybe we accidentally
  //  included a '#' character somewhere when we shouldnt have.
  if( !frag.empty() )
    query_str += "#" + frag;
  
  //cout << "host='" << host << "' and path='" << path << "' and query_str='" << query_str << "'" << endl;
  
  deleteWelcomeDialog( false );
  deleteEnergyCalPreserveWindow();
  deleteLicenseAndDisclaimersWindow();
  
  if( SpecUtils::iequals_ascii(host,"drf") )
  {
    if( !SpecUtils::iequals_ascii(path,"specify") )
      throw runtime_error( "App 'drf' URL with path '" + path + "' not supported." );
    
    DrfSelect::handle_app_url_drf( query_str );
  }else if( SpecUtils::iequals_ascii(host,"decay") )
  {
    DecayWindow *decay = InterSpec::createDecayInfoWindow();
    if( decay )
      decay->handleAppUrl( path, query_str );
  }else if( SpecUtils::iequals_ascii(host,"decaybatch") )
  {
    DecayBatchCalcWindow *batch = createDecayBatchCalcWindow();
    if( batch )
      batch->handleAppUrl( path, query_str );
  }else if( SpecUtils::iequals_ascii(host,"specexport") )
  {
    ExportSpecFileWindow *w = createExportSpectrumFileDialog();
    if( w )
      w->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"dose") )
  {
    DoseCalcWindow *dose = showDoseTool();
    if( dose && dose->tool() )
      dose->tool()->handleAppUrl( path, query_str );
  }else if( SpecUtils::iequals_ascii(host,"flux") )
  {
    FluxToolWindow *flux = createFluxTool();
    if( flux )
      flux->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"specsum") )
  {
    GammaCountDialog *gammasum = showGammaCountDialog();
    if( gammasum )
      gammasum->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"gammaxs") )
  {
    GammaXsWindow *xs = showGammaXsTool();
    if( xs && xs->xstool() )
      xs->xstool()->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"1overr2") )
  {
    OneOverR2Calc *calc = createOneOverR2Calculator();
    if( calc )
      calc->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"unit") )
  {
    UnitsConverterTool *converter = createUnitsConverterTool();
    if( converter )
      converter->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"about") )
  {
    showLicenseAndDisclaimersWindow();
    if( m_licenseWindow )
      m_licenseWindow->handleAppUrlPath( path );
  }else if( SpecUtils::iequals_ascii(host,"welcome") )
  {
    showWelcomeDialog(true);
    if( m_useInfoWindow )
      m_useInfoWindow->handleAppUrl( query_str );
  }else if( SpecUtils::iequals_ascii(host,"simple-activity") )
  {
    const bool was_showing = !!m_simpleActivityCalcWindow;
    if( was_showing )
    {
      m_simpleActivityCalcWindow->tool()->handleAppUrl( query_str );
      m_simpleActivityCalcWindow->tool()->addUndoRedoPoint();
    }else
    {
      auto undo = [this](){ programmaticallyCloseSimpleActivityCalc(); };
      auto redo = [this,query_str](){
        showSimpleActivityCalcWindow();
        if( m_simpleActivityCalcWindow )
          m_simpleActivityCalcWindow->tool()->handleAppUrl( query_str );
      };
      
      redo();
      if( m_undo && m_undo->canAddUndoRedoNow() )
        m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Handle simple-activity url" );
    }//
  }
#if( USE_REMOTE_RID )
  else if( SpecUtils::iequals_ascii(host,"remoterid") )
  {
    RemoteRid::handleAppUrl( query_str );
  }
#endif
#if( USE_DETECTION_LIMIT_TOOL )
  else if( SpecUtils::iequals_ascii(host,"detection-limit") )
  {
    showDetectionLimitTool( query_str );
  }else if( SpecUtils::iequals_ascii(host,"simple-mda") )
  {
    string prev_state;
    if( m_simpleMdaWindow )
      prev_state = m_simpleMdaWindow->tool()->encodeStateToUrl();
    
    auto create_window = [this, url](){
      DetectionLimitSimpleWindow *tool = showSimpleMdaWindow();
      if( tool )
        tool->tool()->handleAppUrl( url );
    };//create_window lambda
    
    if( m_undo && m_undo->canAddUndoRedoNow() )
    {
      auto undo = [this,prev_state](){
        if( !prev_state.empty() )
        {
          DetectionLimitSimpleWindow *tool = showSimpleMdaWindow();
          if( tool )
            tool->tool()->handleAppUrl( prev_state );
        }else 
        {
          programmaticallyCloseSimpleMda();
        }
      };//undo lambda
      
      m_undo->addUndoRedoStep( std::move(undo), create_window, "Show Simple MDA URI" );
    }//if( dialog && m_undo && m_undo->canAddUndoRedoNow() )
    
    create_window();
  }
#endif //USE_DETECTION_LIMIT_TOOL
  else
  {
    throw runtime_error( "App URL with purpose (host-component) '" + host + "' not supported." );
  }
}//void handleAppUrl( std::string url )


SimpleDialog *InterSpec::makeEnterAppUrlWindow()
{
  if( m_enterUri )
    return m_enterUri.get();

  m_enterUri = EnterAppUrlWindow::createEntryWindow( this );
  assert( m_enterUri );
  if( m_enterUri )
    m_enterUri->finished().connect( this, &InterSpec::handleAppUrlClosed );

  return m_enterUri.get();
}//SimpleDialog *makeEnterAppUrlWindow()


void InterSpec::handleAppUrlClosed()
{
  m_enterUri = nullptr;
}//void handleAppUrlClosed()


void InterSpec::useMessageResourceBundle( const std::string &name )
{
  auto app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( app )
    app->useMessageResourceBundle( name );
}


void InterSpec::detectorsToDisplayChanged()
{
  displayBackgroundData();
  displaySecondForegroundData();
  displayForegroundData( true );
  displayTimeSeriesData();

  // \TODO: The foreground may be pass-through, but the user could have just de-selected a detector
  //        so that none of the currently selected sample numbers have gamma/neutron data, and in
  //        this case we should fix things up.  Or it could be the case that the remaining detectors
  //        are not time-series (e.g., only have one or two spectra), so we then no longer would
  //        need/want the time chart (and vice versa when adding a detector).

  // This function is only called when a checkbox in the "Detectors" sub-menu is changed, so for the
  //  moment, we will only emit that things changed for the foreground.  In the future we should get
  //  rid of this sub-menu and handle things correctly.
  const auto type = SpecUtils::SpectrumType::Foreground;
  const auto meas = measurment(type);
  const auto &samples = displayedSamples(type);
  const auto detectors = detectorsToDisplay(type);
  m_displayedSpectrumChangedSignal.emit( type, meas, samples, detectors );
}//void detectorsToDisplayChanged()


void InterSpec::detectorsToDisplayChangedForCb( WCheckBox *callerCb )
{
  // In Wt4, WObject::sender() was removed; caller passes the checkbox that was changed
  detectorsToDisplayChanged();

  if( !m_undo || !callerCb || !m_detectorToShowMenu )
    return;

  int menu_num_changed = -1;
  bool checked = false;
  const vector<WMenuItem *> items = m_detectorToShowMenu->items();

  for( size_t i = 0; i < items.size(); ++i )
  {
    if( items[i]->hasStyleClass("PhoneMenuBack") )
      continue;

    PopupDivMenuItem *item = dynamic_cast<PopupDivMenuItem *>( items[i] );
    WCheckBox *cb = (item ? item->checkBox() : (WCheckBox *)0);

    if( cb && (callerCb == cb) )
    {
      menu_num_changed = static_cast<int>( i );
      checked = cb->isChecked();
      break;
    }
  }//for( size_t i = 0; i < items.size(); ++i )

  if( menu_num_changed >= 0 )
  {
    auto undo_redo = [this,menu_num_changed]( const bool set_checked ){
      const vector<WMenuItem *> items = m_detectorToShowMenu->items();
      if( menu_num_changed >= static_cast<int>(items.size()) )
        return;

      PopupDivMenuItem *item = dynamic_cast<PopupDivMenuItem *>( items[menu_num_changed] );
      assert( item );
      WCheckBox *cb = (item ? item->checkBox() : (WCheckBox *)0);
      assert( cb );
      if( cb )
      {
        cb->setChecked( set_checked );
        syncNativeMenuCheckBox( cb );
        detectorsToDisplayChanged();
      }
    };//auto undo_redo = [...]

    m_undo->addUndoRedoStep( [undo_redo,checked](){ undo_redo( !checked ); },
                             [undo_redo,checked](){ undo_redo( checked ); },
                            "Toggle display detector" );
  }//if( menu_num_changed >= 0 )
}//void detectorsToDisplayChangedForCb()


void InterSpec::updateGuiForPrimarySpecChange( std::set<int> display_sample_nums )
{
  m_displayedSamples = display_sample_nums;

  if( m_detectorToShowMenu )
  {
    // In Wt 4, we cant `delete` menu items directly; use removeItem()
    vector<WMenuItem *> toRemove;
    for( WMenuItem *item : m_detectorToShowMenu->items() )
    {
      if( !item->hasStyleClass("PhoneMenuBack") )
        toRemove.push_back( item );
    }
    for( WMenuItem *item : toRemove )
      m_detectorToShowMenu->removeItem( item );
  }//if( m_detectorToShowMenu )
  
  m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::Foreground );
  m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::Background );
  m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::SecondForeground );
  
  if( m_displayedSamples.empty() )
    m_displayedSamples = validForegroundSamples();

  const vector<int> det_nums = m_dataMeasurement
                               ? m_dataMeasurement->detector_numbers()
                               : vector<int>();
  const vector<string> &det_names = m_dataMeasurement
                                    ? m_dataMeasurement->detector_names()
                                    : vector<string>();
  const vector<string> &neut_det_names = m_dataMeasurement
                                 ? m_dataMeasurement->neutron_detector_names()
                                 : vector<string>();
  
  // Detectors that are sums of other detectors (e.g., RSI "VD3" = VD1 + VD2) aren't displayed by
  //  default, so the data isnt double-counted; the user can still check them in this menu.
  const map<string,string> summed_dets = m_dataMeasurement
                                         ? SpecMeas::summed_detectors( *m_dataMeasurement )
                                         : map<string,string>();

  for( size_t index = 0; index < det_nums.size(); ++index )
  {
    const int detnum = det_nums[index];
    
    string name;
    try
    {
      name = det_names.at(index);
    }catch(...)
    {
      cerr << "InterSpec::updateGuiForPrimarySpecChange(...)\n\tSerious logic error = please fix" << endl;
      continue;
    }

    const auto sum_pos = summed_dets.find( name );
    const bool is_sum = (sum_pos != end(summed_dets));
    
    WString title;
    if( name.size() )
      title = WString::tr("app-mi-det-with-name").arg(detnum)
                .arg( (is_sum && !sum_pos->second.empty()) ? (name + " = " + sum_pos->second) : name );
    else
      title = WString::tr("app-mi-det-no-name").arg(detnum);
    
    vector<string>::const_iterator neut_name_pos;
    neut_name_pos = std::find( neut_det_names.begin(), neut_det_names.end(), name );
    const int isneut = (neut_name_pos != neut_det_names.end());
    //if( isneut )
      //snprintf( title, sizeof(title), "Det. %i (%s)", i, name.c_str() );

    if( m_detectorToShowMenu )
    {
#if( USE_OSX_NATIVE_MENU || USING_ELECTRON_NATIVE_MENU )
      WCheckBox *cb = new WCheckBox( title );
      cb->setChecked( !is_sum );
      PopupDivMenuItem *item = m_detectorToShowMenu->addWidget( cb, false );
#else
      PopupDivMenuItem *item = m_detectorToShowMenu->addMenuItem(title,"",false);
      item->setCheckable( true );
      item->setChecked( !is_sum );
      Wt::WCheckBox *cb = item->checkBox();
      if( !cb )
        throw runtime_error( "Serious error creating checkbox in menu item" );
#endif
      
      if( isneut )
        item->addStyleClass( "NeutDetCbItem" );
      
      // In Wt4, WObject::sender() was removed; capture item index for undo/redo in lambda
      cb->checked().connect( this, [this, cb](){ detectorsToDisplayChangedForCb(cb); } );
      cb->unChecked().connect( this, [this, cb](){ detectorsToDisplayChangedForCb(cb); } );
      
      //item->triggered().connect( boost::bind( &InterSpec::detectorsToDisplayChanged, this, item ) );
      
      if( det_nums.size() == 1 )
        item->disable();
    }//if( m_detectorToShowMenu )
  }//for( gamma detector )
  
  if( m_detectorToShowMenu && m_detectorToShowMenu->parentItem() )
    m_detectorToShowMenu->parentItem()->setDisabled( det_nums.empty() );
}//bool updateGuiForPrimarySpecChange( const std::string &filename )


size_t InterSpec::addHighlightedEnergyRange( const float lowerEnergy,
                                            const float upperEnergy,
                                            const WColor &color )
{
  return m_spectrum->addDecorativeHighlightRegion( lowerEnergy, upperEnergy, color,
                                                  D3SpectrumDisplayDiv::HighlightRegionFill::Full,
                                                  "" );
}//void setHighlightedEnergyRange( double lowerEnergy, double upperEnergy )


bool InterSpec::removeHighlightedEnergyRange( const size_t regionid )
{
  return m_spectrum->removeDecorativeHighlightRegion( regionid );
}//bool removeHighlightedEnergyRange( const size_t regionid );



void InterSpec::setDisplayedEnergyRange( float lowerEnergy, float upperEnergy )
{
  if( upperEnergy < lowerEnergy )
    std::swap( upperEnergy, lowerEnergy );
  
  m_spectrum->setXAxisRange( lowerEnergy, upperEnergy );
}//void setDisplayedEnergyRange()


tuple<double,double,Wt::WString> InterSpec::setYAxisRange( double lower_counts, double upper_counts )
{
  return m_spectrum->setYAxisRange( lower_counts, upper_counts );
}//bool setYAxisRange(...)


bool InterSpec::setLogYAxisMin( const double lower_value )
{
  try
  {
    m_spectrum->setLogYAxisMin( lower_value );
  }catch( std::exception & )
  {
    return false;
  }
  return true;
}//setLogYAxisMin( float lower_value )

       
void InterSpec::displayedSpectrumRange( double &xmin, double &xmax, double &ymin, double &ymax ) const
{
  m_spectrum->visibleRange( xmin, xmax, ymin, ymax );
}

void InterSpec::handleShiftAltDrag( double lowEnergy, double upperEnergy )
{
  string prev_uri;
  if( m_gammaCountDialog )
    prev_uri = m_gammaCountDialog->encodeStateToUrl();
  
  {
    //Keep showing dialog and `setEnergyRange` from adding seperate undo states
    UndoRedoManager::BlockUndoRedoInserts blocker;
    
    GammaCountDialog *dialog = showGammaCountDialog();
    if( dialog )
      dialog->setEnergyRange( lowEnergy, upperEnergy );
  }
   
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [prev_uri,this](){
      if( prev_uri.empty() )
      {
        deleteGammaCountDialog();
      }else
      {
        GammaCountDialog *dialog = showGammaCountDialog();
        if( dialog )
          dialog->handleAppUrl( prev_uri );
      }
    };
    
    auto redo = [this,lowEnergy,upperEnergy](){
      GammaCountDialog *dialog = showGammaCountDialog();
      if( dialog )
        dialog->setEnergyRange( lowEnergy, upperEnergy );
    };
    
    m_undo->addUndoRedoStep( std::move(undo), std::move(redo), "Set energy range to sum." );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )
  
}//void InterSpec::handleShiftAltDrag( double lowEnergy, double upperEnergy )


void InterSpec::handleSpectrumChartXRangeChange( const double xmin, const double xmax,
                                                 const double oldXmin, const double oldXmax,
                                                 const bool user_interaction )
{
  // Add Undo/Redo step here.
  if( !m_undo || !user_interaction
     || ((fabs(xmin - oldXmin) < 0.5) && (fabs(xmax - oldXmax) < 0.5)) )
    return;
  
  auto undo = [oldXmin, oldXmax, this](){ m_spectrum->setXAxisRange( oldXmin, oldXmax ); };
  auto redo = [xmin, xmax, this](){ m_spectrum->setXAxisRange( xmin, xmax ); };
    
  m_undo->addUndoRedoStep( undo, redo, "Spectrum energy range change." );
}//void handleSpectrumChartXRangeChange(...);


void InterSpec::searchForSinglePeak( const double x, const std::string &ref_line_name, Wt::WFlags<Wt::KeyboardModifier> mods )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  if( !m_peakModel )
    throw runtime_error( "InterSpec::searchForSinglePeak(...): "
                        "shoudnt be called if peak model isnt set.");
  
  SpecUtils::SpectrumType spec_type = SpecUtils::SpectrumType::Foreground;
  if( mods.test(KeyboardModifier::Alt) && m_spectrum->background() )
    spec_type = SpecUtils::SpectrumType::Background;
  else if( mods.test(KeyboardModifier::Shift) && m_spectrum->secondData() )
    spec_type = SpecUtils::SpectrumType::SecondForeground;
  //mods.test(KeyboardModifier::Control)
  //mods.test(KeyboardModifier::Meta)
  
  if( !m_dataMeasurement )
    return;
  
  const double xmin = m_spectrum->xAxisMinimum();
  const double xmax = m_spectrum->xAxisMaximum();
  
  const double specWidthPx = m_spectrum->chartWidthInPixels();
  const double pixPerKeV = (xmax > xmin && xmax > 0.0 && specWidthPx > 10.0) ? std::max(0.001,(specWidthPx/(xmax - xmin))): 0.001;
  
  shared_ptr<const DetectorPeakResponse> det = m_dataMeasurement->detector();

  PeakSearchGuiUtils::fit_peak_from_double_click( this, x, pixPerKeV, det, ref_line_name, spec_type );
}//void searchForSinglePeak( const double x )


void InterSpec::automatedPeakSearchStarted()
{
  if( m_peakInfoDisplay )
    m_peakInfoDisplay->enablePeakSearchButton( false );
}//void automatedPeakSearchStarted()


void InterSpec::automatedPeakSearchCompleted()
{
  if( m_peakInfoDisplay )
    m_peakInfoDisplay->enablePeakSearchButton( true );
}//void automatedPeakSearchCompleted()


bool InterSpec::colorPeaksBasedOnReferenceLines() const
{
  return m_colorPeaksBasedOnReferenceLines;
}



void InterSpec::searchForHintPeaks( const std::shared_ptr<SpecMeas> &data,
                                   const std::set<int> &samples,
                                   const std::shared_ptr<const SpecUtils::Measurement> &spectrum_meas,
                                   std::shared_ptr<const PeakFitDetPrefs> fitPrefs )
{
  assert( data );
  if( !data || !spectrum_meas )
    return;

  // Snapshot the existing peaks (on this GUI thread) - used both to seed the search and, in
  //  setHintPeaks(...), to detect peaks the user added while the search was running.
  shared_ptr<const deque<shared_ptr<const PeakDef>>> origPeaks;
  if( data->sampleNumsWithAutomatedSearchPeaks().count(samples) )
    origPeaks = data->peaks(samples);
  if( origPeaks )
    origPeaks = make_shared<const deque<shared_ptr<const PeakDef>>>( *origPeaks );

  // Grab the detector.  If this is the background measurement and it doesnt have a detector, try to
  //  grab it from the foreground.
  shared_ptr<DetectorPeakResponse> drf = data->detector();
  if( !drf && (data != m_dataMeasurement) && (data == m_backgroundMeasurement) && m_dataMeasurement
     && !PeakSearchGuiUtils::is_from_other_detector_kind( this, SpecUtils::SpectrumType::Background ) )
    drf = m_dataMeasurement->detector();

  // If we dont yet have a confident detector-resolution type, let the peaks the search finds refine
  //  the guess (done in setHintPeaks(...), on the GUI thread).
  const bool updateDetTypeGuess = ((data == m_dataMeasurement)
                                    && (samples == m_displayedSamples)
                                    && (!fitPrefs
                                    || (fitPrefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown)));

  // The prefs the peak skew may be detected for: the displayed foreground's, if they leave the skew
  //  to be found, or hold one detected from other samples (then detected again from these).  A
  //  detector type not known yet is classified from the peaks found, so is let through here.
  const shared_ptr<const PeakFitDetPrefs> displayed_prefs = fitPrefs ? fitPrefs : data->peakFitDetPrefs();
  const PeakFitUtils::CoarseResolutionType known_type = displayed_prefs ? displayed_prefs->m_det_type
                                                         : PeakFitUtils::CoarseResolutionType::Unknown;
  shared_ptr<const PeakFitDetPrefs> skew_detect_prefs;
  if( (data == m_dataMeasurement) && (samples == m_displayedSamples) && displayed_prefs
     && auto_detect_peak_skew( this )
     && PeakSkewDetect::is_eligible( displayed_prefs.get(),
                                     (known_type == PeakFitUtils::CoarseResolutionType::Unknown)
                                       ? PeakFitUtils::CoarseResolutionType::High : known_type ) )
  {
    skew_detect_prefs = displayed_prefs;
  }

  // A detection looks at peaks fit without skew; so for a skew detected before, search without it.
  shared_ptr<const PeakFitDetPrefs> search_prefs = fitPrefs;
  if( skew_detect_prefs && PeakSkewDetect::is_redetection( skew_detect_prefs.get() ) )
  {
    const shared_ptr<PeakFitDetPrefs> no_skew = make_shared<PeakFitDetPrefs>( *skew_detect_prefs );
    no_skew->m_peak_skew_type = PeakDef::SkewType::NoSkew;
    for( size_t i = 0; i < 6; ++i )
    {
      no_skew->m_lower_energy_skew[i].reset();
      no_skew->m_upper_energy_skew[i].reset();
    }
    search_prefs = no_skew;
  }//if( a skew detected before is to be detected again )

  // Launch (or coalesce onto) the single shared automated search for these sample numbers.  The
  //  search runs on its own dedicated thread, caches the result, and is honored by the SpecMeas
  //  cancel token, so we never launch a duplicate here.
  const std::shared_future<std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>>> fut
    = PeakSearchGuiUtils::get_or_launch_automated_search_peaks( data, samples, spectrum_meas, drf,
                                                               search_prefs, origPeaks );

  Wt::WServer *server = Wt::WServer::instance();
  if( !server )  //this should always be true
    return;

  // Background peak recovery waits for the detection (see setHintPeaks, which clears this)
  if( skew_detect_prefs )
  {
    m_skewDetectPendingFor = data;
    m_skewDetectPendingSamples = samples;
  }

  const string sessionId = wApp->sessionId();
  const weak_ptr<SpecMeas> weak_spectrum = data;

  // Wait for the search on a DEDICATED thread (not the Wt ioService pool - blocking a pool thread on
  //  .get() for the whole search would risk starving the pool under many concurrent searches), then
  //  deliver the result back to this session's event loop.  server->post is a no-op if the session
  //  has gone away, but "Clear Session..." replaces the InterSpec while keeping the session, so the
  //  viewer is named by widget id rather than captured as `this`.
  // The calibration the search is about to run against; compared in setHintPeaks(...) so a
  //  calibration change made while the search was in flight does not cache peaks at stale energies.
  const std::shared_ptr<const SpecUtils::EnergyCalibration> search_cal
                                                      = spectrum_meas->energy_calibration();

  const WidgetUtils::WidgetHandle viewerHandle( this );

  const shared_ptr<const std::atomic<bool>> cancel_flag = data->peak_search_cancel_flag();

  std::thread( [viewerHandle, fut, sessionId, weak_spectrum, samples, origPeaks, updateDetTypeGuess, search_cal,
                skew_detect_prefs, search_prefs, spectrum_meas, cancel_flag](){
    typedef std::deque<std::shared_ptr<const PeakDef>> PeakDeque;
    const std::shared_ptr<const PeakDeque> found = fut.get();

    // Detect the peak skew from the peaks found, and refit them with it held - here, off the GUI
    //  thread.  It is applied by setHintPeaks(...), if still appropriate.
    shared_ptr<const PeakFitDetPrefs> detected_prefs;
    shared_ptr<const PeakDeque> skewed_peaks;
    if( skew_detect_prefs && found && !found->empty() )
    {
      try
      {
        const vector<shared_ptr<const PeakDef>> peaks( begin(*found), end(*found) );
        PeakFitUtils::CoarseResolutionType det_type = skew_detect_prefs->m_det_type;
        if( det_type == PeakFitUtils::CoarseResolutionType::Unknown )
          det_type = PeakFitUtils::guess_type_from_search_peaks( *found, spectrum_meas );

        // A re-detection that joined a search another caller launched with the skew held cannot
        //  detect from its peaks; the skew is kept, as when nothing is detected.
        const bool found_skewed = std::any_of( begin(peaks), end(peaks), []( const shared_ptr<const PeakDef> &p ){
          return p && (p->skewType() != PeakDef::SkewType::NoSkew);
        } );

        if( found_skewed && PeakSkewDetect::is_redetection( skew_detect_prefs.get() ) )
        {
          detected_prefs = skew_detect_prefs;
          skewed_peaks = found;
        }else if( PeakSkewDetect::is_eligible( skew_detect_prefs.get(), det_type ) )
        {
          const shared_ptr<PeakFitDetPrefs> base_prefs
                    = make_shared<PeakFitDetPrefs>( search_prefs ? *search_prefs : *skew_detect_prefs );
          base_prefs->m_det_type = det_type;
          const PeakSkewDetect::SkewDetectResult result
                = PeakSkewDetect::detect_skew( spectrum_meas, peaks, det_type, base_prefs,
                                               PeakSkewDetect::SkewDetectOptions(), cancel_flag );
#if( PERFORM_DEVELOPER_CHECKS )
          cout << "Peak skew detection: " << result.summary << " (" << result.cpu_seconds << " s CPU)" << endl;
#endif
          // The skew found, else one detected before from other samples, which is kept
          const shared_ptr<const PeakFitDetPrefs> use_prefs
                    = result.prefs ? result.prefs
                                   : (PeakSkewDetect::is_redetection( skew_detect_prefs.get() ) ? skew_detect_prefs : nullptr);
          if( use_prefs && !(cancel_flag && cancel_flag->load()) )
          {
            const vector<shared_ptr<const PeakDef>> refit
                    = PeakSkewDetect::refit_with_skew( spectrum_meas, peaks, *use_prefs, det_type, 0.0, cancel_flag );
            if( !refit.empty() && !(cancel_flag && cancel_flag->load()) )
            {
              detected_prefs = use_prefs;
              skewed_peaks = make_shared<const PeakDeque>( begin(refit), end(refit) );
            }
          }//if( a skew was detected, or is kept )
        }//if( eligible )
      }catch( std::exception &e )
      {
        cerr << "searchForHintPeaks: peak skew detection failed: " << e.what() << endl;
        detected_prefs.reset();
        skewed_peaks.reset();
      }//try / catch
    }//if( the peak skew may be detected )

    Wt::WServer *server = Wt::WServer::instance();
    if( server )
      server->post( sessionId, [viewerHandle, weak_spectrum, samples, origPeaks, found, updateDetTypeGuess,
                                search_cal, detected_prefs, skewed_peaks](){
        InterSpec * const viewer = viewerHandle.resolve_as<InterSpec>();
        if( viewer )
          viewer->setHintPeaks( weak_spectrum, samples, origPeaks, found, updateDetTypeGuess, search_cal,
                                detected_prefs, skewed_peaks );
      } );
  } ).detach();
}//void searchForHintPeaks(...)


void InterSpec::checkForDetectorGainMatch( const std::shared_ptr<SpecMeas> &meas,
                                           const std::set<int> &samples )
{
  // Only analyze each foreground file once, not on every sample/scale change
  if( !meas || (meas == m_lastGainMatchChecked.lock()) )
    return;

  m_lastGainMatchChecked = meas;
  m_gainMatchSuggestion.reset();

  // Build the per-detector summed spectra here on the session thread (this reads the SpecMeas);
  //  the returned spectra are fresh/immutable, so the CPU-heavy analysis can then run on a
  //  worker thread without blocking the UI on load.
  const std::vector<GainMatchCalc::SpectrumInput> inputs
                            = GainMatchCalc::buildDetectorInputs( meas, samples );
  if( inputs.size() < 2 )
    return;

  Wt::WServer * const server = Wt::WServer::instance();
  if( !server || !wApp )
    return;

  const std::string sessionId = wApp->sessionId();
  std::weak_ptr<SpecMeas> weakMeas = meas;
  const std::set<int> samplesCopy = samples;

  boost::asio::post( server->ioService(), [inputs, sessionId, weakMeas, samplesCopy, server](){
    // --- worker thread: the CPU-heavy part (match + resolution peak fit) ---
    const GainMatchCalc::DetectorMatchResult result = GainMatchCalc::matchDetectorInputs( inputs );
    if( !result.beneficial )
      return;

    // --- back on the session thread: store the suggestion and show the toast ---
    server->post( sessionId, [weakMeas, samplesCopy, result](){
      InterSpec * const viewer = InterSpec::instance();
      if( !viewer )
        return;

      const std::shared_ptr<SpecMeas> fg = weakMeas.lock();
      if( !fg || (fg != viewer->measurment(SpecUtils::SpectrumType::Foreground)) )
        return;  // a different foreground was loaded while we were computing

      viewer->showDetectorGainMatchToast( fg, samplesCopy, result );
    } );
  } );
}//void checkForDetectorGainMatch(...)


void InterSpec::showDetectorGainMatchToast( const std::shared_ptr<SpecMeas> &meas,
                                            const std::set<int> &samples,
                                            const GainMatchCalc::DetectorMatchResult &result )
{
  if( !result.beneficial || result.per_detector.empty() )
    return;

  auto suggestion = std::make_shared<GainMatchCalc::DetectorMatchSuggestion>();
  suggestion->file = meas;
  suggestion->type = SpecUtils::SpectrumType::Foreground;
  suggestion->displayed_samples = samples;
  suggestion->max_shift_kev = result.max_shift_kev;
  suggestion->per_detector = result.per_detector;
  m_gainMatchSuggestion = suggestion;

  WarningWidget * const warnings = warningWidget();
  if( !warnings )
    return;

  char shift_buf[32] = { '\0' };
  snprintf( shift_buf, sizeof(shift_buf), "%.1f", result.max_shift_kev );

  const WString msg = WString::tr("ecgm-toast-msg")
                        .arg( static_cast<int>(result.per_detector.size()) )
                        .arg( std::string(shift_buf) );

  Wt::WStringStream js;
  js << msg.toXhtmlUTF8()
     <<
  "<div class=\"GainMatchToastButtons\">"
  "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'gainMatchAccept');"
  "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
  "return false;\">" << WString::tr("ecgm-toast-accept").toXhtmlUTF8() << "</div>"
  "<div onclick=\"Wt.emit( document.querySelector('.specviewer').id,{name:'miscSignal'}, 'gainMatchOpen');"
  "try{this.parentElement.parentElement.parentElement.remove();}catch(e){}"
  "return false;\">" << WString::tr("ecgm-toast-open").toXhtmlUTF8() << "</div>"
  "</div>";

  warnings->addMessageUnsafe( js.str(), WarningWidget::WarningMsgShowOnBoardRiid, 20000 );

  // We are running inside a WServer::post continuation (worker -> session thread), outside the
  //  normal user-event cycle, so push the toast to the client explicitly.
  if( wApp )
    wApp->triggerUpdate();
}//void showDetectorGainMatchToast(...)


void InterSpec::acceptDetectorGainMatchSuggestion()
{
  const std::shared_ptr<const GainMatchCalc::DetectorMatchSuggestion> suggestion = m_gainMatchSuggestion;
  m_gainMatchSuggestion.reset();

  if( !suggestion )
    return;

  const std::shared_ptr<SpecMeas> meas = suggestion->file.lock();
  if( !meas || (meas != m_dataMeasurement) )
  {
    passMessage( WString::tr("ecgm-file-changed"), WarningWidget::WarningMsgMedium );
    return;
  }

  // Apply to every sample of the file, matching the dialogs default "all samples" behavior
  const size_t num = GainMatchCalc::applyDetectorGains( this, suggestion->type, meas,
                                              meas->sample_numbers(), suggestion->per_detector );
  if( num )
    passMessage( WString::tr("ecgm-applied-toast").arg( static_cast<int>(num) ),
                 WarningWidget::WarningMsgInfo );
}//void acceptDetectorGainMatchSuggestion()


void InterSpec::showDetectorGainMatchTool()
{
  m_gainMatchSuggestion.reset();

  EnergyCalTool * const tool = energyCalTool();
  if( tool )
    tool->moreActionBtnClicked( MoreActionsIndex::GainMatch );
}//void showDetectorGainMatchTool()


void InterSpec::setHintPeaks( std::weak_ptr<SpecMeas> weak_spectrum,
                  std::set<int> samplenums,
                  shared_ptr<const deque< std::shared_ptr<const PeakDef>>> existing,
                  shared_ptr<const deque<std::shared_ptr<const PeakDef>>> resultpeaks,
                  const bool potentuallyUpdateDetTypeGuess,
                  shared_ptr<const SpecUtils::EnergyCalibration> searchCal,
                  shared_ptr<const PeakFitDetPrefs> detectedPrefs,
                  shared_ptr<const deque<shared_ptr<const PeakDef>>> skewedPeaks )
{
#if( PERFORM_DEVELOPER_CHECKS )
  if( !wApp )
    log_developer_error( __func__, "setHintPeaks() being called from not within the event loop!" );
#endif

  std::shared_ptr<SpecMeas> spectrum = weak_spectrum.lock();

  // The skew detection for these peaks (if any) is over.
  if( (m_skewDetectPendingFor.lock() == spectrum) && (m_skewDetectPendingSamples == samplenums) )
  {
    m_skewDetectPendingFor.reset();
    m_skewDetectPendingSamples.clear();
  }

  // We run in a WServer::post continuation, outside a user-event cycle, so a prefs change must be
  //  pushed to the client explicitly, or the Peak Fit Opts panel shows it only after the next click.
  bool prefsChanged = false;

  // A skew detected from the spectrum is used if the spectrum is still the displayed foreground, and
  //  its prefs still leave the skew to be found, and the user still wants it (the user or a DRF may
  //  have changed them meanwhile).  No undo step: like the detector-type guess below, it is not a
  //  user action.
  if( spectrum && resultpeaks && detectedPrefs && skewedPeaks
     && (spectrum == m_dataMeasurement) && (m_displayedSamples == samplenums)
     && auto_detect_peak_skew( this ) )
  {
    const shared_ptr<const PeakFitDetPrefs> current = spectrum->peakFitDetPrefs();
    if( PeakSkewDetect::is_eligible( current.get(), detectedPrefs->m_det_type ) )
    {
      // A skew detected before from other samples, and kept, leaves the prefs as they are
      const shared_ptr<PeakFitDetPrefs> merged = PeakSkewDetect::with_detected_skew( current.get(), *detectedPrefs );
      if( !current || (*merged != *current) )
      {
        spectrum->setPeakFitDetPrefs( merged );
        m_peakFitDetPrefsChanged.emit();
        prefsChanged = true;
      }
      resultpeaks = skewedPeaks;
    }
  }//if( a skew was detected )

  // A re-detection searched without the skew the prefs hold; if its result was not applied (other
  //  samples displayed meanwhile, the prefs changed, ...), its no-skew peaks must not stay cached
  //  for prefs that have a skew: the skew-refit peaks are used if the prefs' skew is the one they
  //  were refit with, else the cache entry is cleared, so the next display of these samples searches
  //  (and detects) again.
  if( spectrum && resultpeaks && (resultpeaks != skewedPeaks) )
  {
    const shared_ptr<const PeakFitDetPrefs> current = spectrum->peakFitDetPrefs();
    const bool found_no_skew = std::none_of( begin(*resultpeaks), end(*resultpeaks), []( const shared_ptr<const PeakDef> &p ){
      return p && (p->skewType() != PeakDef::SkewType::NoSkew);
    } );

    if( !resultpeaks->empty() && found_no_skew && PeakSkewDetect::is_redetection( current.get() ) )
    {
      if( skewedPeaks && detectedPrefs
         && (*PeakSkewDetect::with_detected_skew( current.get(), *detectedPrefs ) == *current) )
      {
        resultpeaks = skewedPeaks;
      }else
      {
        spectrum->setAutomatedSearchPeaks( samplenums, nullptr );
        startBackgroundPeakRecoveryIfReady();
        return;
      }
    }//if( no-skew peaks for prefs with a detected skew )
  }//if( the result was not the skew-refit peaks )

  if( !spectrum || !resultpeaks )
  {
    // Null result => the search was canceled or failed; nothing to cache.  Still see if recovery can
    //  run (both spectra may already have peaks from other paths).
    startBackgroundPeakRecoveryIfReady();
    return;
  }//if( !spectrum || !resultpeaks )


  shared_ptr<deque<shared_ptr<const PeakDef>>> newpeaks
    = make_shared<deque<shared_ptr<const PeakDef>>>( resultpeaks->begin(), resultpeaks->end() );

  // If the energy calibration changed while the search was running (e.g. the user applied a gain
  //  match), the found peaks are at channel positions that no longer mean the same energies.
  //  Translate them into the current calibration rather than caching them at stale energies.
  //  Only done when these samples are actually being displayed, since that is the calibration the
  //  peaks will be shown and re-fit against.
  if( searchCal && searchCal->valid() && !newpeaks->empty() )
  {
    shared_ptr<const SpecUtils::Measurement> current_disp;
    for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground,
                                                SpecUtils::SpectrumType::Background,
                                                SpecUtils::SpectrumType::SecondForeground } )
    {
      if( (measurment(type) == spectrum) && (displayedSamples(type) == samplenums) )
      {
        current_disp = displayedHistogram( type );
        break;
      }
    }//for( loop over display slots )

    const shared_ptr<const SpecUtils::EnergyCalibration> current_cal
                            = current_disp ? current_disp->energy_calibration() : nullptr;

    if( current_cal && current_cal->valid() && (current_cal != searchCal)
        && ((*current_cal) != (*searchCal)) )
    {
      try
      {
        const deque<shared_ptr<const PeakDef>> shifted
              = EnergyCal::translatePeaksForCalibrationChange( *newpeaks, searchCal, current_cal );
        *newpeaks = shifted;
      }catch( std::exception &e )
      {
        // Better to drop the stale peaks than to cache them at the wrong energies.
        newpeaks->clear();
        cerr << "setHintPeaks: could not translate search peaks to the current energy"
                " calibration (" << e.what() << ") - discarding them." << endl;
      }//try / catch
    }//if( the calibration changed under us )
  }//if( searchCal && !newpeaks->empty() )

  //See if the user has added any peaks since we did the automated search
  shared_ptr<deque<shared_ptr<const PeakDef>>> current_user_peaks;
  if( spectrum->sampleNumsWithPeaks().count(samplenums) )
    current_user_peaks = spectrum->peaks(samplenums);

  vector<shared_ptr<const PeakDef>> addedpeaks;
  if( current_user_peaks && !existing )
  {
    addedpeaks.insert( end(addedpeaks), begin(*current_user_peaks), end(*current_user_peaks) );
  }else if( current_user_peaks && existing )
  {
    for( const shared_ptr<const PeakDef> &p : *current_user_peaks )
      if( std::find(existing->begin(),existing->end(),p) != existing->end() )
        addedpeaks.push_back( p );
  }

  if( addedpeaks.size() )
  {
    for( shared_ptr<const PeakDef> p : addedpeaks )
    {
      const int pos = add_hint_peak_pos( p, *newpeaks );
      if( pos >= 0 )
        newpeaks->insert( newpeaks->begin() + pos, p );
    }
  }//if( addedpeaks.size() )

  spectrum->setAutomatedSearchPeaks( samplenums, newpeaks );

  if( potentuallyUpdateDetTypeGuess
     && spectrum
     && resultpeaks
     && !resultpeaks->empty()
     && (spectrum == m_dataMeasurement)
     && (m_displayedSamples == samplenums) )
  {
    shared_ptr<const PeakFitDetPrefs> hintFitPrefs = spectrum->peakFitDetPrefs();
    if( !hintFitPrefs || (hintFitPrefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown) )
    {
      // The peaks' detection z needs the data they were fit to; if the calibration changed during the
      //  search, the displayed spectrum is not that, so their own uncertainties are used instead.
      shared_ptr<const SpecUtils::Measurement> search_data = displayedHistogram( SpecUtils::SpectrumType::Foreground );
      if( search_data && searchCal && search_data->energy_calibration()
         && (*search_data->energy_calibration() != *searchCal) )
        search_data = nullptr;
      const PeakFitUtils::CoarseResolutionType peak_fwhm_type
              = PeakFitUtils::guess_type_from_search_peaks( *resultpeaks, search_data );
      if( peak_fwhm_type != PeakFitUtils::CoarseResolutionType::Unknown )
      {
        // Only the detector type is guessed; the rest of the prefs (e.g., a skew the user chose while
        //  the search ran) is kept.
        shared_ptr<PeakFitDetPrefs> prefs = hintFitPrefs ? make_shared<PeakFitDetPrefs>( *hintFitPrefs )
                                                         : make_shared<PeakFitDetPrefs>();
        prefs->m_det_type = peak_fwhm_type;
        // Prefs from a DRF stay marked as such, so a later DRF without prefs still replaces them.
        if( (prefs->m_source != PeakFitDetPrefs::LoadingSource::UserInputInGui)
           && (prefs->m_source != PeakFitDetPrefs::LoadingSource::FromDetectorPeakResponse) )
          prefs->m_source = PeakFitDetPrefs::LoadingSource::FromSpectralData;
        m_dataMeasurement->setPeakFitDetPrefs( prefs );
        m_peakFitDetPrefsChanged.emit();
        prefsChanged = true;

        // TODO: we should launch a re-fit of the hint peak search...
      }
    }//
  }//if( potentuallyUpdateDetTypeGuess )

  if( (spectrum == m_dataMeasurement) && (m_displayedSamples == samplenums) )
    m_hintPeaksSet.emit(SpecUtils::SpectrumType::Foreground);
  else if( (spectrum == m_backgroundMeasurement) && (m_backgroundSampleNumbers == samplenums) )
    m_hintPeaksSet.emit(SpecUtils::SpectrumType::Background);
  else if( (spectrum == m_secondDataMeasurement) && (m_sectondForgroundSampleNumbers == samplenums) )
    m_hintPeaksSet.emit(SpecUtils::SpectrumType::SecondForeground);

  // Now that this spectrum has automated-search peaks, run background-peak recovery if both a
  //  foreground and background are loaded (guarded to run once per pairing).
  startBackgroundPeakRecoveryIfReady();

  if( prefsChanged && wApp )
    wApp->triggerUpdate();
}//void setHintPeaks(...)


void InterSpec::startBackgroundPeakRecoveryIfReady()
{
  const std::shared_ptr<SpecMeas> fg_meas = m_dataMeasurement;
  const std::shared_ptr<SpecMeas> bg_meas = m_backgroundMeasurement;
  if( !fg_meas || !bg_meas || (fg_meas == bg_meas) )
    return;

  const std::shared_ptr<const SpecUtils::Measurement> fg_spectrum
      = displayedHistogram( SpecUtils::SpectrumType::Foreground );
  const std::shared_ptr<const SpecUtils::Measurement> bg_spectrum
      = displayedHistogram( SpecUtils::SpectrumType::Background );
  if( !fg_spectrum || !bg_spectrum )
    return;

  const std::set<int> fg_samples = m_displayedSamples;
  const std::set<int> bg_samples = m_backgroundSampleNumbers;
  if( fg_samples.empty() || bg_samples.empty() )
    return;

  // Only proceed once both foreground and background automated-search peaks are actually cached, so
  //  the worker below only hits the cache for them (no off-GUI-thread SpecMeas::peaks() snapshot -
  //  the captured shared_ptrs keep those caches alive) and we dont kick off extra searches here.
  if( !fg_meas->automatedSearchPeaks(fg_samples) || !bg_meas->automatedSearchPeaks(bg_samples) )
    return;

  // Guard: run recovery at most once per foreground/background pairing.
  if( bg_meas->hasRecoveredBackgroundForForeground(fg_samples, bg_samples) )
    return;

  // The foreground's hint peaks may yet be replaced by those fit with a detected skew; setHintPeaks
  //  calls back here when they arrive.
  if( (m_skewDetectPendingFor.lock() == fg_meas) && (m_skewDetectPendingSamples == fg_samples) )
    return;

  if( !Wt::WServer::instance() )
    return;

  // The foreground prefs are the ones the user configures, and the background is from the same
  //  detector, so they apply to both spectra.
  const std::shared_ptr<const PeakFitDetPrefs> fitPrefs = fg_meas->peakFitDetPrefs();
  const std::string sessionId = wApp->sessionId();

  // Recovery blocks (it fits peaks), so run it on a DEDICATED thread (not the ioService pool); then
  //  refresh consumers of the background peaks (dynamic reference lines, shielding-source fit) on the
  //  session event loop.
  //  The viewer is named by widget id, not captured as `this`: "Clear Session..." can replace it
  //  while the recovery runs.
  const WidgetUtils::WidgetHandle viewerHandle( this );
  std::thread(
    [viewerHandle, fg_meas, fg_samples, fg_spectrum, bg_meas, bg_samples, bg_spectrum, fitPrefs, sessionId]()
  {
    bool changed = false;
    try
    {
      changed = PeakSearchGuiUtils::ensure_background_peaks_recovered(
        fg_meas, fg_samples, fg_spectrum, bg_meas, bg_samples, bg_spectrum, fitPrefs );
    }catch( std::exception &e )  //would end the program, if not caught in this thread
    {
      cerr << "startBackgroundPeakRecoveryIfReady: background peak recovery failed: " << e.what() << endl;
    }

    if( !changed )
      return;

    Wt::WServer *server = Wt::WServer::instance();
    if( server )
      server->post( sessionId, [viewerHandle](){
        InterSpec * const viewer = viewerHandle.resolve_as<InterSpec>();
        if( viewer )
          viewer->m_hintPeaksSet.emit( SpecUtils::SpectrumType::Background );
      } );
  } ).detach();
}//void startBackgroundPeakRecoveryIfReady()


void InterSpec::excludePeaksFromRange( double x0, double x1, const SpecUtils::SpectrumType type )
{
  UndoRedoManager::PeakModelChange peak_undo_creator;
  
  if( !m_peakModel )
    throw runtime_error( "InterSpec::excludePeaksFromRange(...): "
                        "shoudnt be called if peak model isnt set.");
  if( x0 > x1 )
    swap( x0, x1 );
  
  // The foreground's peaks, or the background's or secondary's (the user held B or S)
  const shared_ptr<const deque<shared_ptr<const PeakDef>>> orig_peaks = m_peakModel->peaks( type );
  if( !orig_peaks )
    return;

  vector<PeakDef> all_peaks;
  for( const shared_ptr<const PeakDef> &p : *orig_peaks )
    all_peaks.push_back( *p );
//  vector<PeakDef> peaks_in_range = peaksInRange( x0, x1, 4.0, all_peaks );
  vector<PeakDef> peaks_in_range = peaksTouchingRange( x0, x1, all_peaks );
  
  if( peaks_in_range.empty() )
    return;
  
  const bool forForeground = (type == SpecUtils::SpectrumType::Foreground);
  std::shared_ptr<const SpecUtils::Measurement> data = forForeground ? m_spectrum->data() : displayedHistogram( type );
  if( !data )
    return;
  
  for( const PeakDef &peak : peaks_in_range )
  {
    vector<PeakDef>::iterator iter = std::find( all_peaks.begin(),
                                                all_peaks.end(), peak );
    if( iter != all_peaks.end() )
      all_peaks.erase( iter );
  }//for( peak in range ...)
  
  // The ROIs are changed below, but the original peaks, that undo brings back, still have their continuums
  unique_copy_continuum( peaks_in_range );
  
  // Use the foreground's DRF/prefs, unless the spectrum being erased from is from another kind of detector
  const shared_ptr<const SpecMeas> fgMeas = measurment( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<const SpecMeas> eraseMeas = forForeground ? fgMeas : measurment( type );
  const bool otherKind = PeakSearchGuiUtils::is_from_other_detector_kind( this, type );
  shared_ptr<const PeakFitDetPrefs> erasePrefs;
  if( otherKind )
    erasePrefs = PeakSearchGuiUtils::displayed_peak_fit_prefs( this, type );
  else if( fgMeas )
    erasePrefs = fgMeas->peakFitDetPrefs();

  const bool isHPGe = otherKind ? (PeakFitUtils::effective_det_type( erasePrefs, data, eraseMeas ) == PeakFitUtils::CoarseResolutionType::High)
                                : PeakFitUtils::is_likely_high_res( this );
  
  vector<PeakDef> peaks_to_keep;
  double minEffectedPeak = DBL_MAX, maxEffectedPeak = -DBL_MAX;
  
  for( PeakDef peak : peaks_in_range )
  {
    if( peak.mean()>=x0 && peak.mean()<=x1 )
      continue;
    
    std::shared_ptr<PeakContinuum> continuum = peak.continuum();
    
    double lowx = 0.0, upperx = 0.0;
    findROIEnergyLimits( lowx, upperx, peak, data, isHPGe );
    
    minEffectedPeak = std::min( minEffectedPeak, peak.mean() );
    maxEffectedPeak = std::max( maxEffectedPeak, peak.mean() );

    if( x0>=upperx || x1<=lowx )
    {
      peaks_to_keep.push_back( peak );
      continue;
    }
    
    const bool x0InPeak = ((x0>=lowx) && (x0<=upperx));
    const bool x1InPeak = ((x1>=lowx) && (x1<=upperx));
    
    if( !x0InPeak && !x1InPeak )
    {
      peaks_to_keep.push_back( peak );
      continue;
    }else if( x0InPeak && x1InPeak )
    {
      if( x0>peak.mean() )
        upperx = x0;
      else
        lowx = x1;
    }else if( x0InPeak )
    {
      upperx = x0;
    }else //if( x1InPeak )
    {
      lowx = x1;
    }//if / else

    continuum->setRange( lowx, upperx );
    peak.setAreaFromData( data );  //only for a region peak; the others are fit
    
    peaks_to_keep.push_back( peak );
  }//for( PeakDef peak : peaks_in_range )
  
  
  // Fall back to the DRF/prefs of the spectrum being erased from, if the foreground has none
  std::shared_ptr<const DetectorPeakResponse> detector = (fgMeas && !otherKind) ? fgMeas->detector() : nullptr;
  if( !detector && eraseMeas )
    detector = eraseMeas->detector();
  map<std::shared_ptr<const PeakContinuum>,PeakShrdVec > peaksinroi;
  for( PeakDef peak : peaks_to_keep )
    peaksinroi[peak.continuum()].push_back( std::make_shared<PeakDef>(peak) );
  
  if( !erasePrefs && eraseMeas )
    erasePrefs = eraseMeas->peakFitDetPrefs();
  if( !erasePrefs && detector )
    erasePrefs = detector->peakFitDetPrefs();
  assert( erasePrefs );
  const PeakFitUtils::CoarseResolutionType eraseDetType
    = PeakFitUtils::effective_det_type( erasePrefs, data, eraseMeas );  //classifies if prefs say Unknown

  map<std::shared_ptr<const PeakContinuum>, PeakShrdVec >::const_iterator iter;
  for( iter = peaksinroi.begin(); iter != peaksinroi.end(); ++iter )
  {
    //Instead of doing the fitting here, we could just:
    //m_rightClickEnergy = iter->second[0].mean();
    //refitPeakFromRightClick();
    //This would make things more consistent between right clicking to fit, and
    //  erasing part of the ROI (which is what happened if we are here).

    PeakShrdVec newpeaks = refitPeaksThatShareROI( data, detector, iter->second, eraseDetType, PeakFitLM::PeakFitLMOptions::SmallRefinementOnly );
    if( newpeaks.size() == iter->second.size() )
    {
      for( size_t j = 0; j < newpeaks.size(); ++j )
        all_peaks.push_back( PeakDef(*newpeaks[j]) );
      std::sort( all_peaks.begin(), all_peaks.end(), &PeakDef::lessThanByMean );
    }else
    {
      //if newpeaks.empty(), then the Chi2 of the fit probably did not improve,
      //  so we'll just use the existing peaks.
      //I dont actually know how I feel about this: on one hand I want to
      //  believe in the Chi2, but on the other, we should probably respond to
      //  the user chaning the ROI. refitPeakFromRightClick() will then attempt
      //  a second fitting methos
      if( newpeaks.size() )
        cerr << "Warning: failed to refit peaks for some reason; got "
             << newpeaks.size()  << " with an input of " << iter->second.size()
             << endl;
      for( size_t j = 0; j < iter->second.size(); ++j )
        all_peaks.push_back( PeakDef(*iter->second[j]) );
      
      std::sort( all_peaks.begin(), all_peaks.end(), &PeakDef::lessThanByMean );
      
      /*
      double stat_threshold = 0.5, hypothesis_threshold = 0.5;
      vector<PeakDef> newpeaks;
      newpeaks = fitPeaksInRange( minEffectedPeak,
                                 maxEffectedPeak,
                                 3.0, stat_threshold, hypothesis_threshold,
                                 all_peaks,
                                 m_spectrum->data() );
      if( all_peaks.size() == newpeaks.size() )
        all_peaks = newpeaks;
       */
    }
  }//for( loop over peaksinroi elements )
  
  
  if( forForeground )
  {
    m_peakModel->setPeaks( all_peaks );
  }else
  {
    deque<shared_ptr<const PeakDef>> newpeaks;
    for( const PeakDef &p : all_peaks )
      newpeaks.push_back( make_shared<const PeakDef>( p ) );
    m_peakModel->setPeaks( newpeaks, type );
  }
}//void excludePeaksFromRange(...)


vector<pair<float,int> > InterSpec::passthroughTimeToSampleNumber() const
{
  if( !m_dataMeasurement )
    return {};
  
  const vector<string> disp_dets = detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
  
  /* If we have both "derived" data and non-derived data, we dont want to count the derived data
     spectra as background, because then weird things happen.
   */
  const bool hasDerivedData = SpecMeas::contains_derived_sample_data( *m_dataMeasurement );
  const bool hasNonDerivedData = m_dataMeasurement->contains_non_derived_data();
  
  // We'll first grab foreground, background, and derived samples separately, then combine them
  //  So background samples will be first, and may be compressed, then foreground, then derived.
  double foretime = 0.0, backtime = 0.0, derivedtime = 0.0;
  vector<pair<float,int> > foreground, background, derived_data;
  
  const set<int> all_sample_nums = m_dataMeasurement->sample_numbers();
  for( const int sample_num : all_sample_nums )
  {
    if( m_excludedSamples.count(sample_num) )
      continue;
    
    const float sampletime = sample_real_time_increment( m_dataMeasurement, sample_num, disp_dets );
    if( sampletime <= 0.0f )
      continue;
    
    bool isFore = false, isback = false, isDerived = false;
    const auto meass = m_dataMeasurement->sample_measurements(sample_num);
    
    for( const std::shared_ptr<const SpecUtils::Measurement> &m : meass )
    {
      if( hasDerivedData && hasNonDerivedData && SpecMeas::is_derived_sample_data( *m ) )
      {
        isDerived = true;
        continue;
      }
      
      switch( m->source_type() )
      {
        case SpecUtils::SourceType::IntrinsicActivity:
        case SpecUtils::SourceType::Calibration:
          break;
          
        case SpecUtils::SourceType::Background:
          isback = true;
          break;
          
        case SpecUtils::SourceType::Foreground:
        case SpecUtils::SourceType::Unknown:
          isFore = true;
          break;
      }//switch( m->source_type() )
    }//for( const std::shared_ptr<const SpecUtils::Measurement> &m : meass )
    
    if( isDerived )
    {
      derived_data.push_back( {sampletime, sample_num} );
      derivedtime += sampletime;
    }else if( isFore )
    {
      foreground.push_back( {sampletime, sample_num} );
      foretime += sampletime;
    }else if( isback )
    {
      background.push_back( {sampletime, sample_num} );
      backtime += sampletime;
    }
  }//for( const int sample_num : sample_nums )
  
  
#if( PERFORM_DEVELOPER_CHECKS )
// Note: this check is not always valid.  The code above will put a sample as foreground if
//       and of its measurements are foreground/unknown, but validForegroundSamples() will
//       remove the sample from foreground if any of its measurements are background or cal.
//  const auto prevfore = validForegroundSamples();
//  set<int> newfore;
//  for( auto s : foreground )
//    newfore.insert( s.second );
//  assert( newfore == prevfore );
#endif
  

  double cumulative_time = 0.0;
  vector<pair<float,int> > answer;
  if( background.empty() && foreground.empty() && derived_data.empty() )
    return answer;
  
  answer.reserve( foreground.size() + background.size() + derived_data.size() + 1 );
  
  if( !background.empty() )
  {
    // We want to limit the background samples to take up about 10% of the time chart because we
    //  normally dont care much about the background variation, and a lot of times there can be like
    //  a 5 minute, single spectrum, background, and like 10 seconds foreground, which would make
    //  the foreground not even visible.
    double backscale = 1.0;
    if( !foreground.empty() && (foretime > 0.1) && (backtime > 0.1*foretime) )
      backscale = ( std::ceil(0.1*foretime) ) / backtime;
    
    cumulative_time = -backscale * backtime;
    
    for( const auto &time_sample : background )
    {
      answer.push_back( {static_cast<float>(cumulative_time), time_sample.second} );
      cumulative_time += (backscale * time_sample.first);
    }
  }//if( !background.empty() )
  
  assert( fabs(cumulative_time) < 1.0E-4 );
  
  for( const auto &time_sample : foreground )
  {
    answer.push_back( {static_cast<float>(cumulative_time), time_sample.second} );
    cumulative_time += time_sample.first;
  }
  
  for( const auto &time_sample : derived_data )
  {
    answer.push_back( {cumulative_time, time_sample.second} );
    cumulative_time += time_sample.first;
  }

  // Add in upper edge of last time segment.
  answer.push_back( {cumulative_time, answer.back().second + 1} );
  
  return answer;
}//vector<std::pair<float,int> > passthroughTimeToSampleNumber() const


void InterSpec::displayTimeSeriesData()
{
  if( m_dataMeasurement && m_dataMeasurement->passthrough() )
  {
    if( m_timeSeries->isHidden() )
    {
      m_timeSeries->setHidden( false );
      m_chartResizer->setHidden( m_timeSeries->isHidden() );

      if( m_saveTimeChartPng )
        m_saveTimeChartPng->setHidden( false );
      if( m_saveTimeChartSvg )
        m_saveTimeChartSvg->setHidden( false );
    }//if( m_timeSeries->isHidden() )
    
    const vector<string> det_to_use = detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
    m_timeSeries->setData( m_dataMeasurement, det_to_use );
    
    const set<int> emptyset;
    const set<int> &fore   = m_displayedSamples;
    const set<int> &back   = (m_backgroundMeasurement == m_dataMeasurement)
                                ? m_backgroundSampleNumbers : emptyset;
    const set<int> &second = (m_secondDataMeasurement == m_dataMeasurement)
                                ? m_sectondForgroundSampleNumbers : emptyset;
  
    m_timeSeries->setHighlightedIntervals( fore, SpecUtils::SpectrumType::Foreground );
    m_timeSeries->setHighlightedIntervals( back, SpecUtils::SpectrumType::Background );
    m_timeSeries->setHighlightedIntervals( second, SpecUtils::SpectrumType::SecondForeground );
  }else
  {
    m_timeSeries->setData( nullptr, {} );
    m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::Foreground );
    m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::Background );
    m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::SecondForeground );
    
    if( !m_timeSeries->isHidden() )
    {
      m_timeSeries->setHidden( true );
      m_chartResizer->setHidden( m_timeSeries->isHidden() );

      if( m_saveTimeChartPng )
        m_saveTimeChartPng->setHidden( true );
      if( m_saveTimeChartSvg )
        m_saveTimeChartSvg->setHidden( true );
    }//if( !m_timeSeries->isHidden() )
  }//if( passthrough ) / else
}//void displayTimeSeriesData()


std::set<int> InterSpec::sampleRangeToSet( int start_sample,  int end_sample,
                                std::shared_ptr<const SpecMeas> meas,
                                const std::set<int> &excluded_samples )
{
  std::set<int> display_samples;
  if( meas )
  {
    set<int> sample_numbers = meas->sample_numbers();
    for( int s : excluded_samples )
      sample_numbers.erase( s );

    const int first_sample = (*sample_numbers.begin());
    const int last_sample = (*sample_numbers.rbegin());
  //  const int num_samples = static_cast<int>( meas->sample_numbers().size() );

    if( start_sample < first_sample ) start_sample = first_sample;
    if( end_sample < 0 )              end_sample = last_sample;
    if( end_sample > last_sample )    end_sample = last_sample;

    if( sample_numbers.size() == 1 )
      start_sample = end_sample = first_sample;

    for( int sample : sample_numbers )
      if( sample >= start_sample && sample <= end_sample )
        display_samples.insert( sample );
  }//if( meas )

  return display_samples;
}//sampleRangeToSet



vector<string> InterSpec::detectorsToDisplay( const SpecUtils::SpectrumType type ) const
{
  shared_ptr<const SpecMeas> wanted_meas = measurment(type);
  if( !wanted_meas )
    return vector<string>{};
  
  if( !m_dataMeasurement )
    return wanted_meas->detector_names();
  
  const vector<string> &all_det_names = m_dataMeasurement->detector_names();
  
  if( (type != SpecUtils::SpectrumType::Foreground)
      && (wanted_meas->detector_names() != all_det_names) )
    return wanted_meas->detector_names();
  
  vector<string> detector_names;
  
  if( !m_detectorToShowMenu || all_det_names.empty() )
    return all_det_names;
  
  const vector<WMenuItem *> items = m_detectorToShowMenu->items();
  
  size_t detnum = 0;
  for( size_t i = 0; i < items.size(); ++i )
  {
    if( items[i]->hasStyleClass("PhoneMenuBack") )
      continue;
    
    PopupDivMenuItem *item = dynamic_cast<PopupDivMenuItem *>( items[i] );
    WCheckBox *cb = (item ? item->checkBox() : (WCheckBox *)0);
    
    if( cb && detnum < all_det_names.size() )
    {
      if( cb->isChecked() )
        detector_names.push_back( all_det_names[detnum] );
    }else
    {
      cerr << "XXX - Failed to get checkbox in menu!" << endl;
    }
    ++detnum;
  }// for( size_t i = 0; i < items.size(); ++i )
  
  if( detnum != all_det_names.size() )
    throw runtime_error( "InterSpec::detectorsToDisplay(): serious logic error" );

  return detector_names;
}//std::vector<string> detectorsToDisplay() const


pair<string,vector<string>> InterSpec::spectrumLegendInfo( const SpecUtils::SpectrumType type ) const
{
  pair<string,vector<string>> answer;
  
  const shared_ptr<const SpecMeas> meas = measurment( type );
  const set<int> &samples = displayedSamples( type );
  if( !meas || samples.empty() )
    return answer;
  
  vector<string> dets;
  try
  {
    dets = detectorsToDisplay( type );
  }catch( std::exception &e )
  {
    // Only on an internal inconsistency; a missing label isn't worth failing over
    Wt::log("error") << "InterSpec::spectrumLegendInfo: " << e.what();
    return answer;
  }
  
  answer.first = meas->displayLabel( samples, dets );
  
  // The tooltip: title, file name, sample numbers, and detectors, if they say anything
  vector<string> &lines = answer.second;
  const auto addLine = [&lines]( const char *key, const string &value ){
    lines.push_back( WString::tr( key ).arg( WString::fromUTF8( value ) ).toUTF8() );
  };
  
  const string title = meas->meaningfulTitle( samples, dets );
  if( !title.empty() )
    addLine( "legend-tt-title", title );
  
  const string fname = SpecUtils::filename( meas->filename() );
  if( !fname.empty() )
    addLine( "legend-tt-file", fname );
  
  if( meas->sample_numbers().size() > 1 )
  {
    addLine( "legend-tt-samples", SpecMeas::briefSampleNumbers( samples, 200 ) );
  }//if( more than one sample in the file )
  
  // List the gamma detectors, if only some of them are displayed
  const vector<string> &gamma_dets = meas->gamma_detector_names();
  vector<string> shown_gamma_dets;
  for( const string &name : gamma_dets )
  {
    if( std::find( begin(dets), end(dets), name ) != end(dets) )
      shown_gamma_dets.push_back( name );
  }
  
  if( !shown_gamma_dets.empty() && (shown_gamma_dets.size() < gamma_dets.size()) )
  {
    string detsStr;
    for( const string &name : shown_gamma_dets )
      detsStr += (detsStr.empty() ? "" : ", ") + name;
    addLine( "legend-tt-dets", detsStr );
  }//if( only some gamma detectors are displayed )
  
  return answer;
}//pair<string,vector<string>> spectrumLegendInfo( const SpecUtils::SpectrumType type ) const


void InterSpec::updateLegendInfo( const SpecUtils::SpectrumType type )
{
  const pair<string,vector<string>> info = spectrumLegendInfo( type );
  m_spectrum->setLegendInfo( type, info.first, info.second );
}//void updateLegendInfo( const SpecUtils::SpectrumType type )


void InterSpec::setDetectorsToDisplay( const std::vector<std::string> &detectors )
{
  if( !m_dataMeasurement )
    throw runtime_error( "No foreground is loaded." );

  const vector<string> &all_det_names = m_dataMeasurement->detector_names();
  const vector<string> &gamma_det_names = m_dataMeasurement->gamma_detector_names();

  bool any_gamma = detectors.empty();
  for( const string &name : detectors )
  {
    if( std::find( begin(all_det_names), end(all_det_names), name ) == end(all_det_names) )
      throw runtime_error( "'" + name + "' is not a detector of the foreground." );
    any_gamma = (any_gamma || (std::find( begin(gamma_det_names), end(gamma_det_names), name ) != end(gamma_det_names)));
  }

  if( !any_gamma )
    throw runtime_error( "At least one gamma detector must be displayed." );

  if( !m_detectorToShowMenu )
    throw runtime_error( "Selecting detectors is not available." );

  // The menu has one checkbox per detector, in the order of `detector_names()`; see
  //  `detectorsToDisplay(...)`.
  bool changed = false;
  size_t detnum = 0;
  for( WMenuItem *menu_item : m_detectorToShowMenu->items() )
  {
    if( menu_item->hasStyleClass("PhoneMenuBack") )
      continue;

    PopupDivMenuItem * const item = dynamic_cast<PopupDivMenuItem *>( menu_item );
    WCheckBox * const cb = item ? item->checkBox() : nullptr;
    if( cb && (detnum < all_det_names.size()) )
    {
      const bool want = detectors.empty()
               || (std::find( begin(detectors), end(detectors), all_det_names[detnum] ) != end(detectors));
      if( cb->isChecked() != want )
      {
        cb->setChecked( want );
        syncNativeMenuCheckBox( cb );
        changed = true;
      }
    }//if( cb && (detnum < all_det_names.size()) )
    ++detnum;
  }//for( WMenuItem *menu_item : m_detectorToShowMenu->items() )

  if( detnum != all_det_names.size() )
    throw runtime_error( "InterSpec::setDetectorsToDisplay(): detector menu does not match the foreground." );

  if( changed )
    detectorsToDisplayChanged();
}//void setDetectorsToDisplay( const std::vector<std::string> &detectors )


void InterSpec::refreshDisplayedCharts()
{
  //We want to keep the old display scale factors, but calling displayForegroundData() will
  //  reset them.
  const float backSf = m_spectrum->displayScaleFactor(SpecUtils::SpectrumType::Background);
  const float secondSf = m_spectrum->displayScaleFactor(SpecUtils::SpectrumType::SecondForeground);
  
  if( m_dataMeasurement )
    displayForegroundData( true );
  
  if( m_secondDataMeasurement )
  {
    displaySecondForegroundData();
    m_spectrum->setDisplayScaleFactor( secondSf, SpecUtils::SpectrumType::SecondForeground );
  }//if( m_secondDataMeasurement )
  
  if( m_backgroundMeasurement )
  {
    displayBackgroundData();
    m_spectrum->setDisplayScaleFactor( backSf, SpecUtils::SpectrumType::Background );
  }//if( m_backgroundMeasurement )
  
  // Now check if the currently displayed energy range extend past all the ranges of the data.
  //  If so, dont display past where the data is.
  double min_energy = 99999.9, max_energy = -99999.9;

  auto checkEnergyRange = [&min_energy, &max_energy]( std::shared_ptr<const SpecUtils::Measurement> m ){
    auto cal = m ? m->energy_calibration() : nullptr;
    if( !cal || !cal->valid() )
      return;
    min_energy = std::min( static_cast<double>( cal->lower_energy() ), min_energy );
    max_energy = std::max( static_cast<double>( cal->upper_energy() ), max_energy );
  };
  
  checkEnergyRange( m_spectrum->data() );
  checkEnergyRange( m_spectrum->background() );
  checkEnergyRange( m_spectrum->secondData() );
  
  if( (max_energy > min_energy)
     && !IsInf(min_energy) && !IsInf(max_energy)
     && !IsNan(min_energy) && !IsNan(max_energy) )
  {
    const double curr_min = m_spectrum->xAxisMinimum();
    const double curr_max = m_spectrum->xAxisMaximum();
    
    if( (max_energy < curr_max) || (curr_min < min_energy) )
    {
      min_energy = ((curr_min < min_energy) || (curr_min >= max_energy)) ? min_energy : curr_min;
      max_energy = ((max_energy < curr_max) || (curr_max <= min_energy)) ? max_energy : curr_max;
      
      m_spectrum->setXAxisRange( min_energy, max_energy );
    }//if( either min or max range is outside of the data )
  }//if( possible energy range is valid )
}//void refreshDisplayedCharts()


void InterSpec::handleSpecMeasMetaInfoEdited( const std::shared_ptr<SpecMeas> &meas,
                                              const bool dataDisplayChanged )
{
  if( !meas )
    return;

  const bool isFore = (meas == m_dataMeasurement);
  const bool isBack = (meas == m_backgroundMeasurement);
  const bool isSecond = (meas == m_secondDataMeasurement);

  if( dataDisplayChanged && (isFore || isBack || isSecond) )
  {
    // Re-summing resets the background/secondary display scale factors to the live-time ratio,
    //  which is what we want, since live times may have changed - unless the user had set a
    //  scale factor by hand, which we detect by it differing from the (previous) live-time ratio.
    const shared_ptr<const SpecUtils::Measurement> foreSum = m_spectrum->data();
    const auto userScaleFactor = [this,&foreSum]( const SpecUtils::SpectrumType type, float &sf ) -> bool {
      const bool isBackType = (type == SpecUtils::SpectrumType::Background);
      const shared_ptr<const SpecUtils::Measurement> other = isBackType ? m_spectrum->background()
                                                                        : m_spectrum->secondData();
      if( !other )
        return false;

      const bool validLt = (foreSum && (foreSum->live_time() > 0.0f) && (other->live_time() > 0.0f));
      const float autoSf = validLt ? (foreSum->live_time() / other->live_time()) : 1.0f;
      sf = m_spectrum->displayScaleFactor( type );
      return (fabs(sf - autoSf) > 1.0E-5f * std::max( fabs(sf), fabs(autoSf) ));
    };//userScaleFactor lambda

    float backSf = 1.0f, secondSf = 1.0f;
    const bool keepBackSf = userScaleFactor( SpecUtils::SpectrumType::Background, backSf );
    const bool keepSecondSf = userScaleFactor( SpecUtils::SpectrumType::SecondForeground, secondSf );

    if( isFore )
      displayForegroundData( true );
    if( isSecond )
      displaySecondForegroundData();
    if( isBack )
      displayBackgroundData();

    if( keepSecondSf && m_spectrum->secondData() )
      m_spectrum->setDisplayScaleFactor( secondSf, SpecUtils::SpectrumType::SecondForeground );
    if( keepBackSf && m_spectrum->background() )
      m_spectrum->setDisplayScaleFactor( backSf, SpecUtils::SpectrumType::Background );

    // Let tools showing scaled counts (e.g., Energy Range Sum) know of a changed scale factor
    for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::SecondForeground,
                                                SpecUtils::SpectrumType::Background } )
    {
      const bool isBackType = (type == SpecUtils::SpectrumType::Background);
      if( !(isBackType ? m_spectrum->background() : m_spectrum->secondData()) )
        continue;
      const float oldSf = isBackType ? backSf : secondSf;
      const float newSf = m_spectrum->displayScaleFactor( type );
      if( newSf != oldSf )
        m_spectrumScaleFactorChanged.emit( type, static_cast<double>(newSf) );
    }//for( loop over secondary and background )

    // D3TimeChart::setData(...) only re-sends data when the file changes, so force it.
    if( isFore && m_timeSeries && !m_timeSeries->isHidden() )
      m_timeSeries->scheduleRenderAll();
  }//if( need to re-sum displayed spectra )

  // A title or file name edit changes the legend label (a no-op if nothing changed)
  if( isFore )
    updateLegendInfo( SpecUtils::SpectrumType::Foreground );
  if( isSecond )
    updateLegendInfo( SpecUtils::SpectrumType::SecondForeground );
  if( isBack )
    updateLegendInfo( SpecUtils::SpectrumType::Background );
  
  // Updates the cached file name, times, etc used by the Spectrum Manager and Spectrum Files tab.
  if( m_fileManager && m_fileManager->model() )
    m_fileManager->model()->refreshFileHeader( meas );

#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  if( isFore && m_mapMenuItem )
    m_mapMenuItem->setDisabled( !meas->has_gps_info() );
#endif

  if( m_fileMetaInfoWindow )
    m_fileMetaInfoWindow->handleMetaInfoEdited( meas );
}//void handleSpecMeasMetaInfoEdited(...)


bool InterSpec::applySpecMeasMetaEdit( const std::shared_ptr<SpecMeas> &meas,
                                       std::function<void(SpecMeas &)> redo,
                                       std::function<void(SpecMeas &)> undo,
                                       const bool dataDisplayChanged,
                                       const std::string &description )
{
  if( !meas || !redo || !undo )
    return false;
  
  try
  {
    redo( *meas );
  }catch( std::exception &e )
  {
    passMessage( WString::fromUTF8( e.what() ), WarningWidget::WarningMsgHigh );
    handleSpecMeasMetaInfoEdited( meas, dataDisplayChanged ); //Incase `redo` partially applied
    return false;
  }//try / catch
  
  handleSpecMeasMetaInfoEdited( meas, dataDisplayChanged );
  
  UndoRedoManager *undoManager = undoRedoManager();
  if( !undoManager )
    return true;
  
  // A file not being displayed may be written to disk and released from memory (e.g., when the
  //  Spectrum Manager closes), so the steps find it through its Spectrum Manager entry, re-reading
  //  it if needed; once the file is removed from the Spectrum Manager, the steps are skipped.
  SpectraFileModel * const fileModel = m_fileManager ? m_fileManager->model() : nullptr;
  const weak_ptr<SpectraFileHeader> weakHeader = fileModel ? fileModel->fileHeader( meas ) : nullptr;
  const weak_ptr<SpecMeas> weakMeas = meas;
  
  // The files entry, if it is still in the Spectrum Manager.
  const auto managedHeader = [weakHeader]() -> shared_ptr<SpectraFileHeader> {
    const shared_ptr<SpectraFileHeader> header = weakHeader.lock();
    InterSpec * const viewer = InterSpec::instance();
    SpecMeasManager * const manager = viewer ? viewer->fileManager() : nullptr;
    const bool inManager = (header && manager && manager->model()
                            && manager->model()->index( header ).isValid());
    return inManager ? header : nullptr;
  };//managedHeader lambda
  
  const auto currentFile = [weakMeas, managedHeader]() -> shared_ptr<SpecMeas> {
    shared_ptr<SpecMeas> m = weakMeas.lock();
    if( !m )
    {
      const shared_ptr<SpectraFileHeader> header = managedHeader();
      if( header )
        m = header->parseFile();
    }
    return m;
  };//currentFile lambda
  
  const auto fileAvailable = [weakMeas, managedHeader]() -> bool {
    return !weakMeas.expired() || !!managedHeader();
  };
  
  const auto makeStep = [currentFile, dataDisplayChanged]( std::function<void(SpecMeas &)> setter )
                                                                           -> std::function<void()> {
    return [currentFile, dataDisplayChanged, setter](){
      const shared_ptr<SpecMeas> m = currentFile();
      InterSpec *viewer = InterSpec::instance();
      if( !m || !viewer )
        return;
      
      try
      {
        setter( *m );
      }catch( std::exception &e )
      {
        Wt::log("error") << "Meta-info undo/redo failed: " << e.what();
      }
      
      viewer->handleSpecMeasMetaInfoEdited( m, dataDisplayChanged );
    };
  };//makeStep
  
  undoManager->addUndoRedoStepAfterGuiBlock( makeStep( std::move(undo) ), makeStep( std::move(redo) ),
                                             description, fileAvailable );
  
  return true;
}//bool applySpecMeasMetaEdit(...)


void InterSpec::checkEnableViewImageMenuItem()
{
  if( m_showMultimedia )
  {
    const bool showPics = m_dataMeasurement && (m_dataMeasurement->multimedia_data().size() > 0);
    m_showMultimedia->setDisabled( !showPics );
  }
}//void checkEnableViewImageMenuItem()


std::set<int> InterSpec::sampleNumbersForTypeFromForegroundFile( const SpecUtils::SpectrumType type ) const
{
  set<int> dispsamples;
  if( !m_dataMeasurement )
    return dispsamples;
  
  for( const auto &m : m_dataMeasurement->measurements() )
  {
    switch( m->source_type() )
    {
      case SpecUtils::SourceType::IntrinsicActivity:
      case SpecUtils::SourceType::Calibration:
        if( type == SpecUtils::SpectrumType::SecondForeground )
          dispsamples.insert( m->sample_number() );
        break;
        
      case SpecUtils::SourceType::Background:
        if( type == SpecUtils::SpectrumType::Background )
          dispsamples.insert( m->sample_number() );
        break;
      case SpecUtils::SourceType::Foreground:
      case SpecUtils::SourceType::Unknown:
        if( type == SpecUtils::SpectrumType::Foreground )
          dispsamples.insert( m->sample_number() );
        break;
    }//switch( m->source_type() )
  }//for( loop over all measurements )
  
  return dispsamples;
}//set<int> sampleNumbersForType( SpectrumType )


void InterSpec::displayForegroundData( const bool current_energy_range )
{
  auto &meas = m_dataMeasurement;
  set<int> &sample_nums = m_displayedSamples;
  const vector<string> detectors = detectorsToDisplay( SpecUtils::SpectrumType::Foreground );
  
  if( meas && !detectors.empty() && sample_nums.empty() )
  {
    sample_nums = validForegroundSamples();
    if( !meas->passthrough() && (sample_nums.size() > 1) )
      sample_nums = { *begin(sample_nums) };
  }
  
  if( !meas || detectors.empty() || sample_nums.empty() )
  {
    m_backgroundSubItems[0]->disable();
    m_backgroundSubItems[0]->show();
    m_backgroundSubItems[1]->hide();
    m_hardBackgroundSub->disable();
        
    if( m_spectrum->data() )
    {
      m_spectrum->setData( nullptr, false );
      m_peakModel->setPeakFromSpecMeas( nullptr, sample_nums, SpecUtils::SpectrumType::Foreground );
    }
    
    return;
  }//if( !meas )


  m_peakModel->setPeakFromSpecMeas( meas, sample_nums, SpecUtils::SpectrumType::Foreground );

  const auto energy_cal = meas->suggested_sum_energy_calibration(sample_nums, detectors);
  if( !energy_cal )
  {
    vector<shared_ptr<const SpecUtils::Measurement>> meass;
    bool allNeutron = true, containSpectrum = false;
    for( const auto sample_num : sample_nums )
    {
      for( const auto &m : meas->sample_measurements( sample_num ) )
      {
         if( std::find( begin(detectors), end(detectors), m->detector_name() ) != end(detectors) )
         {
           meass.push_back( m );
           
           const auto cal = m->energy_calibration();
           const bool hasGamma = (m->num_gamma_channels() > 0);
           const bool hasSpectrum = cal && cal->valid() && (cal->num_channels() > 7);
           allNeutron = (allNeutron && !hasGamma);
           containSpectrum = (containSpectrum || hasSpectrum);
         }//if( this Measurement is from a detector we want )
      }//for( loop over Measurements for this sample number )
    }//for( const auto sample_num : sample_nums )
    
    const char *msg = "";
    if( meass.empty() )
    {
      if( detectors.size() == meas->detector_names().size() )
        msg = "err-no-fore-sn";
      else
        msg = "err-no-fore-det-sn";
    }else if( allNeutron )
    {
      msg = "err-no-fore-all-neut";
    }else if( !containSpectrum )
    {
      msg = "err-no-fore-no-spec";
    }else
    {
      msg = (meass.size() > 1) ? "err-no-fore-no-ecal-g1spec" : "err-no-fore-no-ecal-1spec";
    }//if(
    
    passMessage( WString::tr(msg), WarningWidget::WarningMsgHigh );
  }//if( !binning )


  const bool canSub = (m_dataMeasurement && m_backgroundMeasurement);
  const bool isSub = m_spectrum->backgroundSubtract();
  if( m_backgroundSubItems[0]->isEnabled() != canSub )
    m_backgroundSubItems[0]->setDisabled( !canSub );
  if( m_backgroundSubItems[0]->isHidden() != isSub )
  {
    m_backgroundSubItems[0]->setHidden( isSub );
    m_backgroundSubItems[1]->setHidden( !isSub );
  }//if( m_backgroundSubItems[0]->isHidden() != isSub )

  if( m_hardBackgroundSub->isEnabled() != canSub )
    m_hardBackgroundSub->setDisabled( !canSub );
  
  std::shared_ptr<SpecUtils::Measurement> dataH;
  
  if( energy_cal )
    dataH = m_dataMeasurement->sum_measurements( sample_nums, detectors, energy_cal );
  
  if( dataH )
    dataH->set_title( WString::tr("Foreground").toUTF8() );

  updateLegendInfo( SpecUtils::SpectrumType::Foreground );
  m_spectrum->setData( dataH, current_energy_range );
  
  if( !m_timeSeries->isHidden() )
    m_timeSeries->setHighlightedIntervals( sample_nums, SpecUtils::SpectrumType::Foreground );
}//void displayForegroundData()


void InterSpec::displaySecondForegroundData()
{
  const auto &meas = m_secondDataMeasurement;
  std::set<int> &sample_nums = m_sectondForgroundSampleNumbers;
  const auto disp_dets = detectorsToDisplay( SpecUtils::SpectrumType::SecondForeground );
  
  m_peakModel->setPeakFromSpecMeas( meas, sample_nums, SpecUtils::SpectrumType::SecondForeground );
  
  //Note: below will throw exception if 'disp_samples' has any invalid entries
  shared_ptr<const SpecUtils::EnergyCalibration> energy_cal;
  if( meas )
    energy_cal = meas->suggested_sum_energy_calibration( sample_nums, disp_dets );
  
  if( !energy_cal || !m_dataMeasurement )
  {
    //sample_nums.clear();
    if( m_spectrum->secondData() )
      m_spectrum->setSecondData( nullptr );
    
    if( !m_timeSeries->isHidden() )
      m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::SecondForeground );
    
    return;
  }//if( !m_secondDataMeasurement )
  
  if( !meas->num_measurements() )
    throw runtime_error( "Serious logic error in InterSpec::displaySecondForegroundData()" );

  auto histH = meas->sum_measurements( sample_nums, disp_dets, energy_cal );
  if( histH )
    histH->set_title( WString::tr("second-foreground").toUTF8() );
  
  updateLegendInfo( SpecUtils::SpectrumType::SecondForeground );
  m_spectrum->setSecondData( histH );
  
  if( !m_timeSeries->isHidden() )
    m_timeSeries->setHighlightedIntervals( m_sectondForgroundSampleNumbers, SpecUtils::SpectrumType::SecondForeground );
}//void displaySecondForegroundData()


void InterSpec::displayBackgroundData()
{
  const auto &meas = m_backgroundMeasurement;
  set<int> &disp_samples = m_backgroundSampleNumbers;
  
  const vector<string> disp_dets = detectorsToDisplay( SpecUtils::SpectrumType::Background );
  
  m_peakModel->setPeakFromSpecMeas( meas, disp_samples, SpecUtils::SpectrumType::Background );
  
  //Note: below will throw exception if 'disp_samples' has any invalid entries
  shared_ptr<const SpecUtils::EnergyCalibration> energy_cal;
  if( meas )
    energy_cal = meas->suggested_sum_energy_calibration( disp_samples, disp_dets );
  
  if( !energy_cal || !m_dataMeasurement )
  {
    m_backgroundSubItems[0]->disable();
    m_backgroundSubItems[0]->show();
    m_backgroundSubItems[1]->hide();
    m_hardBackgroundSub->disable();
    //disp_samples.clear();
    if( m_spectrum->background() )
      m_spectrum->setBackground( nullptr );
    
    if( !m_timeSeries->isHidden() )
      m_timeSeries->setHighlightedIntervals( {}, SpecUtils::SpectrumType::Background );
    
    return;
  }//if( !energy_cal || !m_dataMeasurement )
  
  auto backgroundH = meas->sum_measurements( disp_samples, disp_dets, energy_cal );
  if( backgroundH )
    backgroundH->set_title( WString::tr("Background").toUTF8() );
  
  updateLegendInfo( SpecUtils::SpectrumType::Background );
  m_spectrum->setBackground( backgroundH );
  
  if( !m_timeSeries->isHidden() )
  {
    const auto background = SpecUtils::SpectrumType::Background;
    if( m_backgroundMeasurement != m_dataMeasurement )
      m_timeSeries->setHighlightedIntervals( {}, background );
    else
      m_timeSeries->setHighlightedIntervals( m_backgroundSampleNumbers, background );
  }//if( !m_timeSeries->isHidden() )
  
  const bool canSub = (m_dataMeasurement && m_backgroundMeasurement);
  const bool isSub = m_spectrum->backgroundSubtract();
  if( m_backgroundSubItems[0]->isEnabled() != canSub )
    m_backgroundSubItems[0]->setDisabled( !canSub );
  if( m_backgroundSubItems[0]->isHidden() != isSub )
  {
    m_backgroundSubItems[0]->setHidden( isSub );
    m_backgroundSubItems[1]->setHidden( !isSub );
  }//if( m_backgroundSubItems[0]->isHidden() != isSub )
  
  if( m_hardBackgroundSub->isEnabled() != canSub )
    m_hardBackgroundSub->setDisabled( !canSub );
}//void displayBackgroundData()




#if( USE_LLM_INTERFACE )
void InterSpec::createLlmTool()
{
  // Note: the tool may be opened even when not configured - LlmToolGui then shows a "not configured"
  // panel with a button to open the provider settings window.

  if( m_llmTool )
    return;
    
  try
  {
    std::unique_ptr<LlmToolGui> llmTool = std::make_unique<LlmToolGui>( this );
    m_llmTool = llmTool.get();

    // On phones, focusing the input would pop the on-screen keyboard up over the window.
    if( !isPhone() )
      m_llmTool->focusInput();

    // Load any existing LLM conversation history from the foreground SpecMeas
    std::shared_ptr<SpecMeas> meas = measurment( SpecUtils::SpectrumType::Foreground );
    if( meas )
    {
      // For passthrough/search-mode data, use an empty sample set as the history key
      static const std::set<int> s_empty_sample_set;
      const std::set<int> &samples = meas->passthrough()
        ? s_empty_sample_set
        : displayedSamples( SpecUtils::SpectrumType::Foreground );
      std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> history
        = meas->llmConversationHistory( samples );
      if( history && !history->empty() )
        m_llmTool->setConversationHistory( history );
    }

    // The tool goes where the user last put it: beside the charts, or else in the tool tabs.
    //  On phones the (portrait-only) tool-tab strip is far too short to start a conversation in,
    //  so the assistant starts as a full-screen window there (the user can dock it after); in
    //  landscape it starts beside the charts, if that is where the user last had it.
    //  With no tool-tab strip to dock into, the tool gets its own window - parking it with
    //  addChild() would give it no DOM element, leaving the tool invisible *and* (since we
    //  disable the menu item below) unreachable.
    bool onSide = false;
    try
    {
      onSide = UserPreferences::preferenceValue<bool>( "LlmAssistantOnSide", this );
    }catch( std::exception & )
    {
      // A default_preferences.xml from before this preference existed; dont lose the tool over it.
    }
    if( onSide && (!isPhone() || !m_toolsTabs) )
      showLlmToolInSidePanel( std::move(llmTool) );
    else if( m_toolsTabs && !isPhone() )
      addLlmToolTab( std::move(llmTool), true );
    else
      showLlmToolInWindow( std::move(llmTool) );

    m_llmToolMenuItem->disable();

    // Pick back up a conversation cut off when the tool, or the session, last closed - on the next
    //  pass of the event loop, so any state being restored (see loadStateFromDb()) is all in place first.
    postToInterSpec( this, []( InterSpec *viewer ){
      if( LlmToolGui * const tool = viewer->currentLlmTool() )
        tool->resumeInterruptedConversation();
    } );
  }catch( const std::exception &e )
  {
    std::cout << "Error creating LLM tool: " << e.what() << std::endl;
    // `llmTool` still owns the widget unless it was handed to a tab, window, or side panel above,
    //  so it is freed when it goes out of scope; the observing_ptr auto-clears with it.
    if( m_llmTool && m_llmTool->parent() )
      detachLlmTool();
  }//try / catch
}//void createLlmTool()

void InterSpec::addLlmToolTab( std::unique_ptr<Wt::WWidget> tool, const bool makeCurrent )
{
  assert( m_toolsTabs && tool && (tool.get() == m_llmTool.get()) );
  if( !m_toolsTabs || !tool )
    return;

  // Phone tabs are icon-only (see setToolTabsVisible())
  const bool phone = isPhone();
  const WString title = phone ? WString() : WString::tr(LlmAssistantTabTitleKey);
  WMenuItem *item = m_toolsTabs->addTab( std::move(tool), title, TabLoadPolicy );
  item->setCloseable( true );
  if( phone )
    item->setIcon( "InterSpec_resources/images/llm_assistant.svg" );

  // Note that the m_toolsTabs->tabClosed() signal has already been hooked up to call
  //  handleToolTabClosed(), which will delete m_llmTool when the user closes the tab.
  m_toolsTabs->setTabToolTip( m_toolsTabs->indexOf( m_llmTool.get() ),
                              WString::tr("app-tab-tt-llm-assistant") );
  if( makeCurrent )
    m_toolsTabs->setCurrentWidget( m_llmTool.get() );

  if( phone )
    m_llmTool->setPhoneWindowHeader( nullptr );
}//void addLlmToolTab( std::unique_ptr<Wt::WWidget> tool, const bool makeCurrent )


void InterSpec::showLlmToolInWindow( std::unique_ptr<Wt::WWidget> tool )
{
  assert( !m_llmToolWindow && tool && (tool.get() == m_llmTool.get()) );
  if( m_llmToolWindow || !tool )
    return;

  m_llmToolWindow = AuxWindow::make( WString::tr(LlmAssistantTabTitleKey),
                                    (AuxWindowProperties::SetCloseable
                                     | AuxWindowProperties::EnableResize
                                     | AuxWindowProperties::TabletNotFullScreen) );
  m_llmToolWindow->addStyleClass( "LlmToolWindow" );

  WPushButton *closeButton = m_llmToolWindow->addCloseButtonToFooter();
  closeButton->clicked().connect( m_llmToolWindow.get(), &AuxWindow::hide );

  // On phones the footer is the windows header bar, which has room on the right for the tools
  //  dock button and conversation menu; and the screen is narrow enough we dont want the default
  //  margins.
  if( isPhone() )
  {
    m_llmTool->setPhoneWindowHeader( m_llmToolWindow->footer() );
    m_llmToolWindow->stretcher()->setContentsMargins( 0, 0, 0, 0 );
  }

  m_llmToolWindow->rejectWhenEscapePressed();
  m_llmToolWindow->finished().connect( this, &InterSpec::handleLlmToolClose );

  m_llmToolWindow->show();
  if( (m_renderedWidth > 100) && (m_renderedHeight > 100) && !isPhone() )
  {
    m_llmToolWindow->resizeWindow( 0.6*m_renderedWidth, 0.8*m_renderedHeight );
    m_llmToolWindow->centerWindow();
  }

  // A widget taken out of the tool-tab strip comes out still hidden by the tabs' internal stack.
  tool->setHidden( false );
  m_llmToolWindow->stretcher()->addWidget( std::move(tool), 0, 0 );
}//void showLlmToolInWindow( std::unique_ptr<Wt::WWidget> tool )


void InterSpec::setLlmToolDocked( const bool docked )
{
  if( !isPhone() )
    return;

  // Docked is the tool tabs in portrait, or the side panel in landscape (see placeLlmTool()); only
  //  the landscape choice is remembered, as portrait always starts full-screen.
  moveLlmTool( docked ? LlmToolPlacement::ToolTab : LlmToolPlacement::Window, !m_toolsTabs );
}//void setLlmToolDocked( const bool docked )


void InterSpec::moveLlmTool( const LlmToolPlacement where, const bool rememberPreference )
{
  // Deferred, as the buttons asking for this live in the window, tab, or panel being swapped out.
  postToInterSpec( this, [where, rememberPreference]( InterSpec *viewer ){
    viewer->placeLlmTool( where, rememberPreference );
  } );
}//void moveLlmTool( const LlmToolPlacement where, const bool rememberPreference )


void InterSpec::requestLlmToolClose()
{
  // Deferred, as the button asking for this is deleted with the tool's container.
  postToInterSpec( this, []( InterSpec *viewer ){ viewer->handleLlmToolClose(); } );
}//void requestLlmToolClose()


void InterSpec::placeLlmTool( const LlmToolPlacement where, const bool rememberPreference )
{
  if( !m_llmTool )
    return;

  // On phones, docked is the tool tabs in portrait, or the side panel in landscape (no tool tabs);
  //  otherwise, with no tool tabs to go into, the tool goes to its own window.
  LlmToolPlacement target = where;
  if( isPhone() && (where != LlmToolPlacement::Window) )
    target = m_toolsTabs ? LlmToolPlacement::ToolTab : LlmToolPlacement::SidePanel;
  else if( (where == LlmToolPlacement::ToolTab) && !m_toolsTabs )
    target = LlmToolPlacement::Window;

  if( rememberPreference )
    UserPreferences::setPreferenceValue( "LlmAssistantOnSide", (target == LlmToolPlacement::SidePanel), this );

  const LlmToolPlacement from = llmToolPlacement();
  if( target == from )
    return;

  // Let the user undo the move; not added while undoing or redoing (which call back into here).
  //  Only placements are captured - the tool is looked up again, as it may have been closed (in
  //  which case there is nothing to do), or re-opened, by then.
  if( m_undo && m_undo->canAddUndoRedoNow() )
  {
    auto undo = [from, rememberPreference](){
      InterSpec * const viewer = InterSpec::instance();
      if( viewer )
        viewer->placeLlmTool( from, rememberPreference );
    };
    auto redo = [target, rememberPreference](){
      InterSpec * const viewer = InterSpec::instance();
      if( viewer )
        viewer->placeLlmTool( target, rememberPreference );
    };
    m_undo->addUndoRedoStep( undo, redo, "Move LLM Assistant" );
  }//if( m_undo && m_undo->canAddUndoRedoNow() )

  // Taking the tool out of the tab strip changes the current tab, which would otherwise insert
  //  a "Change tool tab" undo/redo step.
  UndoRedoManager::BlockUndoRedoInserts undo_blocker;

  std::unique_ptr<WWidget> tool = detachLlmTool();
  assert( tool );
  if( !tool )
    return;

  switch( target )
  {
    case LlmToolPlacement::ToolTab:
      addLlmToolTab( std::move(tool), true );
      break;

    case LlmToolPlacement::SidePanel:
      showLlmToolInSidePanel( std::move(tool) );
      break;

    case LlmToolPlacement::Window:
      showLlmToolInWindow( std::move(tool) );
      break;
  }//switch( target )
}//void placeLlmTool( const LlmToolPlacement where, const bool rememberPreference )


InterSpec::LlmToolPlacement InterSpec::llmToolPlacement() const
{
  if( m_llmSidePanel )
    return LlmToolPlacement::SidePanel;

  if( m_toolsTabs && m_llmTool && (m_toolsTabs->indexOf( m_llmTool.get() ) >= 0) )
    return LlmToolPlacement::ToolTab;

  return LlmToolPlacement::Window;
}//LlmToolPlacement llmToolPlacement() const


std::unique_ptr<Wt::WWidget> InterSpec::detachLlmTool()
{
  if( !m_llmTool )
    return nullptr;

  // Bring the tools phone header controls, or its menu icon in the side panels header, back, before
  //  the window or panel goes.
  if( isPhone() )
    m_llmTool->setPhoneWindowHeader( nullptr );
  m_llmTool->setMenuIconHost( nullptr );

  std::unique_ptr<WWidget> tool;
  if( m_llmSidePanel )
  {
    std::unique_ptr<WWidget> panel = takeLlmSidePanelFromLayout();
    assert( panel && m_llmTool->parent() );
    if( m_llmTool->parent() )
      tool = m_llmTool->removeFromParent();
  }else if( m_llmToolWindow )
  {
    tool = m_llmToolWindow->stretcher()->removeWidget( m_llmTool.get() );
    AuxWindow::deleteAuxWindow( m_llmToolWindow.get() );
    assert( !m_llmToolWindow );
  }else if( m_toolsTabs && (m_toolsTabs->indexOf( m_llmTool.get() ) >= 0) )
  {
    tool = safeRemoveTab( m_toolsTabs, m_llmTool.get(), false );
  }

  assert( tool && (tool.get() == m_llmTool.get()) );
  return tool;
}//std::unique_ptr<Wt::WWidget> detachLlmTool()


void InterSpec::showLlmToolInSidePanel( std::unique_ptr<Wt::WWidget> tool )
{
  assert( !m_llmSidePanel && tool && (tool.get() == m_llmTool.get()) );
  if( m_llmSidePanel || !tool )
    return;

  // On phones the panel is a docked placement, like the tool tab - so the conversation menu is only
  //  shown full-screen, which the panel header's "expand" button goes to.
  if( isPhone() )
    m_llmTool->setPhoneWindowHeader( nullptr );

  std::unique_ptr<LlmSidePanel> panel = std::make_unique<LlmSidePanel>( this, std::move(tool) );
  m_llmSidePanel = panel.get();

  // On desktop, the conversation menu icon goes in the panels header, rather than the input bar.
  if( !isPhone() )
    m_llmTool->setMenuIconHost( panel->menuIconSlot() );

  m_llmSidePanelWidth = llmSidePanelInitialWidth();
  addLlmSidePanelToLayout( std::move(panel) );
}//void showLlmToolInSidePanel( std::unique_ptr<Wt::WWidget> tool )


void InterSpec::addLlmSidePanelToLayout( std::unique_ptr<Wt::WWidget> panel )
{
  assert( m_layout && panel && (panel.get() == m_llmSidePanel.get()) );
  if( !m_layout || !panel )
    return;

  LlmSidePanel * const sidePanel = dynamic_cast<LlmSidePanel *>( panel.get() );
  assert( sidePanel );

  // Column 0 has the menu (if not mobile), the charts, and the tool tabs (if showing); the panel
  //  spans all but the menu, which instead spans both columns.
  const int firstRow = m_menuDiv ? 1 : 0;
  const int numRows = std::max( 1, m_layout->rowCount() - firstRow );

  // Wt's StdGridLayoutImpl2.js (through at least 4.15.0) sizes an item that spans a resizable
  //  row/column boundary 5px too big (it adds 2*RESIZE_HANDLE_MARGIN for each such boundary, but
  //  positions the rows/columns with one), so the menu, which spans the resizable column boundary,
  //  is shrunk by a 5px right margin, and the panel, which spans the charts/tool-tabs splitter, by
  //  a 5px bottom margin.
  if( m_menuDiv )
  {
    m_menuDiv->setMargin( WLength(5, WLength::Unit::Pixel), Wt::Side::Right );
    m_layout->addWidget( m_layout->removeWidget( m_menuDiv ), 0, 0, 1, 2 );
  }

  // As column 1 does not stretch, the panels explicit width is its width; and once the user drags
  //  the splitter, Wt pins the width of the non-stretching column (see finishResize() in Wt's
  //  StdGridLayoutImpl2.js) - so either way, changes in window width go to the charts.
  panel->setWidth( WLength( m_llmSidePanelWidth, WLength::Unit::Pixel ) );

  // When the tool tabs are showing, the charts are pulled up to the menu bar by a negative top
  //  margin (see setToolTabsVisible()), so line the panel up with the charts.
  panel->setMargin( m_charts->margin( Wt::Side::Top ), Wt::Side::Top );
  panel->setMargin( WLength( m_toolsTabs ? 5 : 0, WLength::Unit::Pixel ), Wt::Side::Bottom );

  m_layout->addWidget( std::move(panel), firstRow, 1, numRows, 1 );
  m_layout->setColumnStretch( 0, 1 );
  m_layout->setColumnResizable( 0, true );

  // Dont let the user drag the splitter so far the charts are unusable.
  m_charts->setMinimumSize( WLength(300, WLength::Unit::Pixel), WLength::Auto );

  addStyleClass( "HasLlmSidePanel" );
  updateMobileButtonsForLlmSidePanel( true );
  if( sidePanel )
  {
    sidePanel->updateMoveOutButton();  // where it goes depends on if the tool tabs are showing
    sidePanel->watchSplitter();
  }
}//void addLlmSidePanelToLayout( std::unique_ptr<Wt::WWidget> panel )


std::unique_ptr<Wt::WWidget> InterSpec::takeLlmSidePanelFromLayout()
{
  if( !m_llmSidePanel || !m_layout )
    return nullptr;

  std::unique_ptr<WWidget> panel = m_layout->removeWidget( m_llmSidePanel.get() );
  assert( panel );

  // Put the layout back how it was before the panel (the now-empty column 1 takes no space).
  m_layout->setColumnResizable( 0, false );
  m_layout->setColumnStretch( 0, 0 );
  if( m_menuDiv )
  {
    m_menuDiv->setMargin( WLength(0, WLength::Unit::Pixel), Wt::Side::Right );
    m_layout->addWidget( m_layout->removeWidget( m_menuDiv ), 0, 0 );
  }
  m_charts->setMinimumSize( WLength::Auto, WLength::Auto );
  removeStyleClass( "HasLlmSidePanel" );
  updateMobileButtonsForLlmSidePanel( false );

  return panel;
}//std::unique_ptr<Wt::WWidget> takeLlmSidePanelFromLayout()


int InterSpec::llmSidePanelInitialWidth()
{
  const int pct = std::max( 10, std::min( 90,
                    UserPreferences::preferenceValue<int>( "LlmSidePanelPct", this ) ) );

  // Before the first layout we dont know our width, so use the screen width, and correct things
  //  in layoutSizeChanged().
  m_llmSidePanelWidthGuessed = (m_renderedWidth <= 100);
  const int appWidth = m_llmSidePanelWidthGuessed ? wApp->environment().screenWidth()
                                                  : m_renderedWidth;
  if( appWidth <= 100 )
    return 400;

  // Leave at least 300 px for the charts, but if the app is that narrow, the panel still gets 260.
  const int minWidth = 260, maxWidth = appWidth - 300;
  return std::max( minWidth, std::min( maxWidth, (pct * appWidth) / 100 ) );
}//int llmSidePanelInitialWidth()


void InterSpec::llmSidePanelResized( const int width )
{
  if( !m_llmSidePanel || (width <= 0) || (std::abs( width - m_llmSidePanelWidth ) <= 2) )
    return;

  m_llmSidePanelWidth = width;
  updateMobileButtonsForLlmSidePanel( true );
}//void llmSidePanelResized( const int width )


void InterSpec::llmSidePanelDragged( const int width )
{
  if( !m_llmSidePanel || (width <= 0) || (m_renderedWidth <= 100) )
    return;

  llmSidePanelResized( width );

  const int pct = static_cast<int>( std::round( (100.0 * width) / m_renderedWidth ) );
  if( pct != UserPreferences::preferenceValue<int>( "LlmSidePanelPct", this ) )
    UserPreferences::setPreferenceValue( "LlmSidePanelPct", pct, this );
}//void llmSidePanelDragged( const int width )


void InterSpec::updateMobileButtonsForLlmSidePanel( const bool panelShowing )
{
  // `.MobileNextSample` is fixed to the bottom-right of the window, which would put it over the
  //  side panels input area, so move it left of the panel.  Wt only writes offsets once it knows the
  //  position scheme, and then writes all four, so the CSS position and bottom offset are repeated.
  if( !m_mobileForwardButton )
    return;

  const int right = 5 + (panelShowing ? m_llmSidePanelWidth : 0);
  m_mobileForwardButton->setPositionScheme( Wt::PositionScheme::Fixed );
  m_mobileForwardButton->setOffsets( WLength( 5, WLength::Unit::Pixel ), Wt::Side::Bottom );
  m_mobileForwardButton->setOffsets( WLength( right, WLength::Unit::Pixel ), Wt::Side::Right );
}//void updateMobileButtonsForLlmSidePanel( const bool panelShowing )


LlmToolGui *InterSpec::currentLlmTool()
{
  return m_llmTool.get();
}//LlmToolGui *currentLlmTool();

void InterSpec::openLlmConfigForImport( const std::string &configFilePath )
{
  // Make sure the LLM Assistant tool/tab exists so the user lands in the assistant, and so we have
  //  the save/apply wiring; then open the settings window pre-loaded with the dropped config.
  createLlmTool();  // creates + switches to the tab on first use; a no-op if already created

  if( !m_llmTool )
    return;

  // If the tool already existed, the user may be on a different tab - bring the assistant forward.
  if( m_toolsTabs && (m_toolsTabs->indexOf(m_llmTool.get()) >= 0) )
    m_toolsTabs->setCurrentWidget( m_llmTool.get() );
  else if( m_llmToolWindow )
    m_llmToolWindow->show();

  m_llmTool->openConfigWindowToImport( configFilePath );
}//void openLlmConfigForImport( const std::string &configFilePath )

void InterSpec::syncLlmHistoryToSpecMeas()
{
  if( !m_llmTool )
    return;

  std::shared_ptr<SpecMeas> meas = measurment( SpecUtils::SpectrumType::Foreground );
  if( !meas )
    return;

  try
  {
    std::shared_ptr<std::vector<std::shared_ptr<LlmInteraction>>> history
      = m_llmTool->getConversationHistory();

    // For passthrough/search-mode data, use an empty sample set as the history key
    static const std::set<int> s_empty_sample_set;
    const std::set<int> &samples = meas->passthrough()
      ? s_empty_sample_set
      : displayedSamples( SpecUtils::SpectrumType::Foreground );

    if( history && !history->empty() )
      meas->setLlmConversationHistory( samples, history );
    else
      meas->removeLlmConversationHistory( samples );
  }catch( const std::exception &e )
  {
    std::cerr << "Failed to sync LLM history to SpecMeas: " << e.what() << std::endl;
  }
}//void syncLlmHistoryToSpecMeas()


void InterSpec::handleLlmToolClose()
{
  // The user is closing it, so a conversation it cuts off is not resumed without asking.
  if( m_llmTool )
    m_llmTool->noteClosedByUser();

  closeLlmTool();
}//void handleLlmToolClose()


void InterSpec::closeLlmTool()
{
  if( !m_llmTool )
    return;

  syncLlmHistoryToSpecMeas();

  m_llmToolMenuItem->enable();

  // safeRemoveTab() destroys the widget (it drops the returned unique_ptr) and works around the
  //  Wt4 WMenuItem::removeContents() bug that leaves eager tab content in the internal stack.
  //  Guarded by indexOf() so it stays idempotent with the docking path, which already removed
  //  the tab before calling this.
  if( m_llmToolWindow )
  {
    // The tool lives in the window's stretcher, so tearing the window down destroys it too.
    AuxWindow::deleteAuxWindow( m_llmToolWindow.get() );
  }else if( m_llmSidePanel )
  {
    // The tool lives in the panel, so dropping the panel destroys it too.
    if( isPhone() )
      m_llmTool->setPhoneWindowHeader( nullptr );
    m_llmTool->setMenuIconHost( nullptr );
    takeLlmSidePanelFromLayout();
  }else if( m_toolsTabs && (m_toolsTabs->indexOf(m_llmTool.get()) >= 0) )
  {
    safeRemoveTab( m_toolsTabs, m_llmTool.get(), false );
    m_toolsTabs->setCurrentIndex( 2 );
  }else if( m_llmTool )
  {
    removeChild( m_llmTool.get() );   // parked via addChild (legacy path)
  }

  assert( !m_llmTool );         // observing_ptr auto-clears when the widget is destroyed
  assert( !m_llmToolWindow );
}//void closeLlmTool()
#endif // USE_LLM_INTERFACE

