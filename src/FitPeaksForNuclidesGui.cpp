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

#include <set>
#include <string>
#include <vector>
#include <memory>
#include <atomic>
#include <iostream>

#include <boost/bind.hpp>
#include <boost/function.hpp>

#include <Wt/WMenu.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WGridLayout.h>
#include <Wt/WIOService.h>
#include <Wt/WMenuItem.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WStackedWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/ReactionGamma.h"
#include "InterSpec/AnalystChecks.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/FitPeaksForNuclides.h"
#include "InterSpec/ReferenceLinePredef.h"
#include "InterSpec/RelEffChart.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/RelActTxtResults.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/FitPeaksForNuclidesGui.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/ReferencePhotopeakDisplay.h"

using namespace std;
using namespace Wt;


namespace
{
  // NORM nuclides that count as background when matching a Background-type reference line.
  const std::vector<std::string> &norm_nuclide_symbols()
  {
    static const std::vector<std::string> kSymbols{ "U238", "Ra226", "U235", "Th232", "K40" };
    return kSymbols;
  }

  // Removes the given peaks from the model, tolerating peaks that are no longer present.
  // The fit runs asynchronously, so the user may have edited/deleted peaks between launching the
  // fit and accepting the result; PeakModel::removePeaks throws on the first missing peak, which
  // would both leave the removal half-done and propagate an uncaught exception through the UI.
  void remove_peaks_tolerantly( const std::shared_ptr<PeakModel> &peak_model,
                                const std::vector<std::shared_ptr<const PeakDef>> &peaks )
  {
    if( !peak_model )
      return;

    for( const std::shared_ptr<const PeakDef> &peak : peaks )
    {
      try
      {
        peak_model->removePeak( peak );
      }catch( const std::exception & )
      {
        // Peak no longer in the model (user edited peaks while the fit ran) - skip it.
      }
    }
  }//remove_peaks_tolerantly

  // Applies reference-line colors to peaks in place.
  // Matching priority per peak: direct nuclide / x-ray / reaction, then NuclideMixture component,
  // then Background-source NORM. Color priority: per-component NuclideMixture color, then the
  // ref line's m_input color, then the display's source-color cache, then a generic rotation.
  void apply_reference_line_colors_to_peaks( std::vector<PeakDef> &peaks,
                                             const std::vector<ReferenceLineInfo> &ref_lines,
                                             ReferencePhotopeakDisplay *disp )
  {
    if( !disp )
      return;

    for( PeakDef &peak : peaks )
    {
      std::string src_name;
      if( peak.parentNuclide() )
        src_name = peak.parentNuclide()->symbol;
      else if( peak.xrayElement() )
        src_name = peak.xrayElement()->symbol;
      else if( peak.reaction() )
        src_name = peak.reaction()->name();
      if( src_name.empty() )
        continue;

      for( const ReferenceLineInfo &ref_info : ref_lines )
      {
        bool matches = false;
        Wt::WColor nuc_mix_comp_color;

        if( ref_info.m_nuclide && peak.parentNuclide() == ref_info.m_nuclide )
          matches = true;
        if( !matches && ref_info.m_element && peak.xrayElement() == ref_info.m_element )
          matches = true;
        if( !matches && peak.reaction() && ref_info.m_reactions.count( peak.reaction() ) > 0 )
          matches = true;
        if( !matches
            && peak.parentNuclide()
            && (ref_info.m_source_type == ReferenceLineInfo::SourceType::NuclideMixture)
            && ref_info.m_nuc_mix )
        {
          for( const ReferenceLinePredef::NucMixComp &comp : ref_info.m_nuc_mix->m_components )
          {
            if( comp.m_nuclide == peak.parentNuclide() )
            {
              matches = true;
              nuc_mix_comp_color = comp.m_color;
              break;
            }
          }
        }
        if( !matches
            && (ref_info.m_source_type == ReferenceLineInfo::SourceType::Background)
            && peak.parentNuclide() )
        {
          for( const std::string &sym : norm_nuclide_symbols() )
          {
            if( peak.parentNuclide()->symbol == sym )
            {
              matches = true;
              break;
            }
          }
        }

        if( !matches )
          continue;

        std::string ref_src;
        if( ref_info.m_nuclide )
          ref_src = ref_info.m_nuclide->symbol;
        else if( ref_info.m_element )
          ref_src = ref_info.m_element->symbol;
        else if( !ref_info.m_reactions.empty() )
        {
          const ReactionGamma::Reaction *rctn = *ref_info.m_reactions.begin();
          if( rctn )
            ref_src = rctn->name();
        }
        else if( (ref_info.m_source_type == ReferenceLineInfo::SourceType::Background)
                 && peak.parentNuclide() )
        {
          ref_src = peak.parentNuclide()->symbol;
        }

        Wt::WColor color = nuc_mix_comp_color.isDefault() ? ref_info.m_input.m_color : nuc_mix_comp_color;
        if( color.isDefault() && !ref_src.empty() )
          color = disp->suggestColorForSource( ref_src );
        if( color.isDefault() && !ref_src.empty() )
        {
          color = disp->nextGenericSourceColor();
          if( !color.isDefault() )
            disp->updateColorCacheForSource( ref_src, color );
        }
        if( !color.isDefault() )
          peak.setLineColor( color );

        break;
      }//for( const ReferenceLineInfo &ref_info : ref_lines )
    }//for( PeakDef &peak : peaks )
  }//apply_reference_line_colors_to_peaks
}//anonymous namespace


namespace FitPeaksForNuclidesGui
{

SimpleDialog *showAdvancedDialog()
{
  InterSpec *viewer = InterSpec::instance();
  if( !viewer )
    return nullptr;

  viewer->useMessageResourceBundle( "FitPeaksForNuclidesGui" );

  FitPeaksAdvancedDialog *dlg = SimpleDialog::make<FitPeaksAdvancedDialog>( WString() );
  dlg->rejectWhenEscapePressed();

  return dlg;
}//SimpleDialog *showAdvancedDialog()


FitMethod fit_method_pref( InterSpec *viewer )
{
  const FitMethod method = viewer ? static_cast<FitMethod>( UserPreferences::preferenceValue<int>( "FitSourcesMethod", viewer ) )
                                  : FitMethod::Automatic;
  switch( method )
  {
    case FitMethod::Automatic:
    case FitMethod::WholeNuclide:
    case FitMethod::Standard:
      return method;
  }
  return FitMethod::Automatic;
}//fit_method_pref(...)


bool use_scene_fit( const FitMethod method, const PeakFitUtils::CoarseResolutionType det_type )
{
  if( det_type == PeakFitUtils::CoarseResolutionType::High )
    return false;

  switch( method )
  {
    case FitMethod::WholeNuclide: return true;
    case FitMethod::Standard:     return false;
    case FitMethod::Automatic:    break;
  }
  return FitPeaksForNuclides::PeakFitForNuclideConfig::scene_fit_is_default( det_type );
}//use_scene_fit(...)


void startFitSources( const bool /*from_advanced_dialog*/ )
{
  InterSpec *viewer = InterSpec::instance();
  if( !viewer )
    return;

  ReferencePhotopeakDisplay *ref_disp = viewer->referenceLinesWidget();
  if( !ref_disp )
    return;

  viewer->useMessageResourceBundle( "FitPeaksForNuclidesGui" );

  std::shared_ptr<const SpecUtils::Measurement> foreground
                                 = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !foreground )
  {
    passMessage( WString::tr("fpn-no-data"), WarningWidget::WarningMsgInfo );
    return;
  }
  
  WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> options;

  // Collect sources (nuclide/element/reaction) from currently showing + persisted.
  std::vector<RelActCalcAuto::SrcVariant> sources;
  std::vector<RelActCalcAuto::NucInputInfo> base_nucs;
  sources.reserve( 8 );
  base_nucs.reserve( 8 );

  auto add_src = [&]( const RelActCalcAuto::SrcVariant &src,
                      const std::string &age_str ) {
    sources.push_back( src );

    RelActCalcAuto::NucInputInfo info;
    info.source = src;
    info.fit_age = false;
    info.age = 0.0;

    const SandiaDecay::Nuclide *nuc = RelActCalcAuto::nuclide( src );
    if( nuc )
    {
      // If age_str is blank, FitPeaksForNuclides will use PeakDef::defaultDecayTime().
      // Otherwise parse user value (including "HL").
      if( age_str.empty() )
      {
        info.age = -1.0;
      }else
      {
        try
        {
          info.age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( age_str, nuc->halfLife );
        }catch( std::exception & )
        {
          info.age = -1.0;
        }
      }
    }

    base_nucs.push_back( info );
  };

  auto add_from_info = [&]( const ReferenceLineInfo &info ) {
    if( info.m_validity != ReferenceLineInfo::InputValidity::Valid )
      return;

    switch( info.m_source_type )
    {
      case ReferenceLineInfo::SourceType::Nuclide:
        if( info.m_nuclide )
          add_src( info.m_nuclide, info.m_input.m_age );
        break;

      case ReferenceLineInfo::SourceType::FluorescenceXray:
        if( info.m_element )
          add_src( info.m_element, "" );
        break;

      case ReferenceLineInfo::SourceType::Reaction:
        for( const ReactionGamma::Reaction *rctn : info.m_reactions )
        {
          if( rctn )
            add_src( rctn, "" );
        }
        break;
        
      case ReferenceLineInfo::SourceType::NuclideMixture:
        assert( info.m_nuc_mix );
        if( info.m_nuc_mix )
        {
          for( const ReferenceLinePredef::NucMixComp &comp : info.m_nuc_mix->m_components )
          {
            assert( comp.m_nuclide );
            
            sources.push_back( comp.m_nuclide );
            
            RelActCalcAuto::NucInputInfo input_info;
            input_info.source = comp.m_nuclide;
            input_info.fit_age = false;
            input_info.age = std::max( 0.0, info.m_nuc_mix->m_default_age - comp.m_age_offset );
            
            base_nucs.push_back( input_info );
          }//for( const ReferenceLinePredef::NucMixComp &comp : info.m_nuc_mix->m_components )
        }//if( info.m_nuc_mix )
        break;
        
      case ReferenceLineInfo::SourceType::Background:
        options |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks;
        break;

      default:
        break;
    }//switch( m_source_type )
  };

  const ReferenceLineInfo &current_showing = ref_disp->currentlyShowingNuclide();
  const std::vector<ReferenceLineInfo> &persisted = ref_disp->persistedNuclides();

  add_from_info( current_showing );
  for( const ReferenceLineInfo &info : persisted )
    add_from_info( info );

  if( sources.empty() && !options.test(FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks) )
  {
    assert( 0 );
    passMessage( "Sorry, cant fit for any of the current sources.", WarningWidget::WarningMsgMedium ); //Skip localization since we dont expect to be here
    return;
  }

  std::shared_ptr<SpecMeas> fg_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
  // Resolve an Unknown type here, so the config and the fit's internals both use the classified type.
  const std::shared_ptr<const PeakFitDetPrefs> peak_fit_prefs = PeakFitUtils::prefs_with_effective_det_type(
                                  fg_meas ? fg_meas->peakFitDetPrefs() : nullptr, foreground, fg_meas );
  std::shared_ptr<const DetectorPeakResponse> drf_input = fg_meas ? fg_meas->detector() : nullptr;
  std::shared_ptr<const SpecUtils::Measurement> background
                                 = viewer->displayedHistogram( SpecUtils::SpectrumType::Background );

  const PeakFitUtils::CoarseResolutionType det_type = peak_fit_prefs->m_det_type;
  FitPeaksForNuclides::PeakFitForNuclideConfig config
    = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( det_type );

  // Override skew type from PeakFitDetPrefs
  if( peak_fit_prefs )
    config.skew_type = peak_fit_prefs->m_peak_skew_type;

  const FitMethod fit_method = fit_method_pref( viewer );
  config.use_scene_fit = use_scene_fit( fit_method, det_type );

  // What the result says of the method.  For HPGe only if the user asked for another one: a CZT can be taken for
  //  HPGe when the file does not name its detector.
  const char *method_note = config.use_scene_fit ? "fpn-summary-method-whole-nuclide" : "fpn-summary-method-standard";
  if( det_type == PeakFitUtils::CoarseResolutionType::High )
    method_note = (fit_method == FitMethod::WholeNuclide) ? "fpn-summary-method-hpge" : nullptr;

  // Let user continue using app while fitting.
  wApp->useStyleSheet( "InterSpec_resources/FitPeaksForNuclidesGui.css" );
  SimpleDialog *wait_dlg = SimpleDialog::make( WString::tr("fpn-wait-title"),
                                             WString::tr("fpn-wait-content") );
  wait_dlg->rejectWhenEscapePressed();

  Wt::WText *dev_note = wait_dlg->contents()->addNew<Wt::WText>( WString::tr("fpn-wait-dev-note") );
  dev_note->setInline( false );
  dev_note->addStyleClass( "fpn-wait-dev-note" );

  wait_dlg->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );

  // Disable button to prevent repeats while running.
  ref_disp->setFitSourcesButtonEnabled( false );

  // Captured into only the session-thread completion lambda below; the
  // background worker never references the dialog.
  // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
  //  completion on the worker thread, and copying an observing_ptr there would race the session
  //  thread on Wt::Core::observable's unsynchronized observer list.
  const WidgetUtils::WidgetHandle wait_dlg_obs( wait_dlg );

  // Create copies of measurements on GUI thread for background work.
  std::shared_ptr<SpecUtils::Measurement> fg_copy = std::make_shared<SpecUtils::Measurement>( *foreground );
  std::shared_ptr<SpecUtils::Measurement> bg_copy = background
                                 ? std::make_shared<SpecUtils::Measurement>( *background ) : nullptr;

  std::weak_ptr<const SpecUtils::Measurement> weak_foreground = foreground;

  // Store ReferenceLineInfo objects for later display and color mapping
  std::vector<ReferenceLineInfo> ref_lines_for_display;
  if( current_showing.m_validity == ReferenceLineInfo::InputValidity::Valid )
    ref_lines_for_display.push_back( current_showing );
  for( const ReferenceLineInfo &info : persisted )
  {
    if( info.m_validity == ReferenceLineInfo::InputValidity::Valid )
      ref_lines_for_display.push_back( info );
  }

  std::shared_ptr<FitPeaksForNuclides::PeakFitResult> result = std::make_shared<FitPeaksForNuclides::PeakFitResult>();

  // Stage A — input collection on the session thread.  Deferred via WServer::post
  //  so the "please wait" dialog has a chance to render before we start work.
  Wt::WServer::instance()->post( wApp->sessionId(),
    [viewer, wait_dlg_obs, fg_copy, bg_copy, weak_foreground, ref_lines_for_display,
     base_nucs, drf_input, options, config, method_note, peak_fit_prefs, result]()
  {
    InterSpec *viewer_a = InterSpec::instance();
    if( !wApp || !viewer_a )
    {
      SimpleDialog * const dlg = wait_dlg_obs.resolve_as<SimpleDialog>();
      if( dlg )
        dlg->accept();
      ReferencePhotopeakDisplay *disp = viewer_a ? viewer_a->referenceLinesWidget() : nullptr;
      if( disp )
        disp->setFitSourcesButtonEnabled( true );
      return;
    }

    std::vector<std::shared_ptr<const PeakDef>> auto_search_peaks;
    std::vector<std::shared_ptr<const PeakDef>> user_peaks;
    try
    {
      AnalystChecks::DetectedPeaksOptions peak_opts;
      peak_opts.specType = SpecUtils::SpectrumType::Foreground;
      peak_opts.nonBackgroundPeaksOnly = false;
      const AnalystChecks::DetectedPeakStatus detected = AnalystChecks::detected_peaks( peak_opts, viewer_a );
      auto_search_peaks = detected.peaks;

      // Capture current user peaks (by shared_ptr) for DoNotUseExistingRois / ExistingPeaksAsFreePeak.
      // These are the exact pointers in PeakModel, preserving identity for later removal.
      const std::shared_ptr<PeakModel> pm = viewer_a->peakModel();
      if( pm )
      {
        const std::shared_ptr<const std::deque<PeakModel::PeakShrdPtr>> current_peaks = pm->peaks();
        if( current_peaks )
          user_peaks.assign( current_peaks->begin(), current_peaks->end() );
      }
    }catch( std::exception &e )
    {
      SimpleDialog * const dlg = wait_dlg_obs.resolve_as<SimpleDialog>();
      if( dlg )
        dlg->accept();
      ReferencePhotopeakDisplay *disp = viewer_a->referenceLinesWidget();
      if( disp )
        disp->setFitSourcesButtonEnabled( true );

      SimpleDialog *err = SimpleDialog::make( WString::tr("fpn-error-title"),
                                            WString::tr("fpn-error-content").arg( e.what() ) );
      err->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );
      return;
    }

    // Stages B + C — worker on the IO thread, completion back on the session thread.
    AppUtils::run_on_ioservice(
      // Worker (background): perform peak fit, capture status/error into `*result`.
      [auto_search_peaks, fg_copy, base_nucs, user_peaks, bg_copy, drf_input,
       options, config, peak_fit_prefs, result]()
      {
        result->status = RelActCalcAuto::RelActAutoSolution::Status::Success;
        result->error_message.clear();
        try
        {
          *result = FitPeaksForNuclides::fit_peaks_for_nuclides( auto_search_peaks, fg_copy,
                          base_nucs, user_peaks, bg_copy, drf_input, options, config, peak_fit_prefs );
        }catch( std::exception &e )
        {
          result->status = RelActCalcAuto::RelActAutoSolution::Status::FailedToSetupProblem;
          result->error_message = std::string("Fit failed: ") + e.what();
        }catch( ... )
        {
          result->status = RelActCalcAuto::RelActAutoSolution::Status::FailedToSetupProblem;
          result->error_message = "Fit failed with unknown error";
        }
      },
      // Completion (session thread): dismiss wait dialog, dispatch on result.
      [result, wait_dlg_obs, weak_foreground, ref_lines_for_display, method_note]()
      {
        SimpleDialog * const dlg = wait_dlg_obs.resolve_as<SimpleDialog>();
        if( dlg )
          dlg->accept();

        InterSpec *viewer_c = InterSpec::instance();
        ReferencePhotopeakDisplay *disp = viewer_c ? viewer_c->referenceLinesWidget() : nullptr;
        if( disp )
          disp->setFitSourcesButtonEnabled( true );

        if( !wApp || !viewer_c )
          return;

        // If a new spectrum has been loaded, ignore these results.
        std::shared_ptr<const SpecUtils::Measurement> current_fg = weak_foreground.lock();
        if( !current_fg || viewer_c->displayedHistogram(SpecUtils::SpectrumType::Foreground) != current_fg )
        {
          passMessage( WString::tr("fpn-stale"), WarningWidget::WarningMsgInfo );
          return;
        }

        if( !RelActCalcAuto::RelActAutoSolution::is_usable_status(result->status) )
        {
          SimpleDialog *err = SimpleDialog::make( WString::tr("fpn-error-title"),
                                                WString::tr("fpn-error-content").arg( result->error_message ) );
          err->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );
          return;
        }

        const bool auto_accept = UserPreferences::preferenceValue<bool>( "AutoAcceptFitSourcesPeaks", viewer_c );

        // Show warnings via passMessage if auto-accepting, otherwise will show in dialog
        if( auto_accept )
        {
          for( const std::string &w : result->warnings )
            passMessage( w, WarningWidget::WarningMsgLow );
        }

        if( result->observable_peaks.empty() )
        {
          Wt::WString msg = WString::tr("fpn-no-peaks");
          if( !result->warnings.empty() && !auto_accept )
          {
            for( const std::string &w : result->warnings )
            {
              msg += Wt::WString::fromUTF8( "\n• " );
              msg += Wt::WString::fromUTF8( w );
            }
          }
          SimpleDialog *dlg = SimpleDialog::make( WString::tr("fpn-result-title"), msg );
          dlg->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );
          return;
        }

        if( auto_accept )
        {
          const std::shared_ptr<PeakModel> peak_model = viewer_c->peakModel();
          if( peak_model )
          {
            apply_reference_line_colors_to_peaks( result->observable_peaks, ref_lines_for_display, disp );
            UndoRedoManager::PeakModelChange peak_undo_creator;
            remove_peaks_tolerantly( peak_model, result->original_peaks_to_remove );
            peak_model->addPeaks( result->observable_peaks );
          }
          const WString toast_msg = WString::tr("fpn-auto-accepted")
                                       .arg( WString::tr("fpn-auto-accepted-undo") )
                                       .arg( WString::tr("fpn-auto-accepted-noauto") );
          WarningWidget *ww = viewer_c->warningWidget();
          if( ww )
            ww->addMessageUnsafe( toast_msg, WarningWidget::WarningMsgInfo, 8000 );
          else
            passMessage( toast_msg, WarningWidget::WarningMsgInfo );
          return;
        }

        // Show result dialog with warnings
        SimpleDialog *result_dlg = SimpleDialog::make( WString::tr("fpn-result-title"), "" );
        result_dlg->addStyleClass( "FitSourcesResultDialog" );

        // Phone/narrow-screen styling hooks (mirrors FitPeaksAdvancedDialog): -phone whenever
        // isPhone(), -portrait when the viewport is narrow (renderedWidth < 480).
        const bool res_is_phone = viewer_c->isPhone();
        const bool res_narrow = res_is_phone
            || ( (viewer_c->renderedWidth() > 100) && (viewer_c->renderedWidth() < 480) );
        if( res_is_phone )
          result_dlg->addStyleClass( "FitSourcesResultDialog-phone" );
        if( (viewer_c->renderedWidth() > 100) && (viewer_c->renderedHeight() > 100)
            && (viewer_c->renderedWidth() < 480) )
          result_dlg->addStyleClass( "FitSourcesResultDialog-portrait" );

        Wt::WContainerWidget *contents = result_dlg->contents();
        contents->addStyleClass( "FitSourcesResultContents" );

        // Add summary information about the fit
        const size_t num_peaks = result->observable_peaks.size();
        const size_t num_sources = ref_lines_for_display.size();
        Wt::WString summary = WString::tr("fpn-summary").arg( static_cast<int>(num_peaks) ).arg( static_cast<int>(num_sources) );
        Wt::WText *summary_text = contents->addNew<Wt::WText>( summary );
        summary_text->addStyleClass( "FitSourcesSummary" );
        summary_text->addStyleClass( "SelectableTxt" );
        summary_text->setInline( false );

        if( method_note )
        {
          Wt::WText *method_text = contents->addNew<Wt::WText>( WString::tr( method_note ) );
          method_text->addStyleClass( "FitSourcesSummary FainterTxt" );
          method_text->setInline( false );
        }

        // Size the chart to a comfortable width, then (below) size the dialog to match it so
        // the summary/warnings don't stretch the dialog far wider than the chart.
        int chartw = 420, charth = 260;
        if( viewer_c->renderedWidth() > 100 )
        {
          if( res_narrow )  // phone/narrow: fit the chart to the dialog width (~85vw minus padding)
            chartw = std::max( 150, std::min( 600, ((85*viewer_c->renderedWidth())/100) - 40 ) );
          else              // desktop/tablet: a comfortable width, capped
            chartw = std::max( 300, std::min( 700, ((95*viewer_c->renderedWidth())/100) - 60 ) );
        }
        if( viewer_c->renderedHeight() > 400 )
          charth = std::min( viewer_c->renderedHeight()/3, (4*chartw)/7 );
        charth = std::max( charth, res_narrow ? 150 : 200 );

        // Keep the dialog only about as wide as the (fixed-width) chart, plus the SimpleDialog
        // body's 15px left/right padding, so the chart and dialog widths line up.
        result_dlg->setMaximumSize( Wt::WLength(chartw + 30), Wt::WLength::Auto );

        D3SpectrumDisplayDiv *spectrum = contents->addNew<D3SpectrumDisplayDiv>();
        spectrum->clicked().preventPropagation();
        spectrum->setThumbnailMode();
        spectrum->setMinimumSize( res_narrow ? 150 : 300, res_narrow ? 150 : 200 );
        spectrum->resize( chartw, charth );
        spectrum->setData( current_fg, false );

        // Set reference photopeak lines for the sources that were fit
        for( const ReferenceLineInfo &ref_info : ref_lines_for_display )
        {
          if( ref_info.m_validity == ReferenceLineInfo::InputValidity::Valid )
          {
            spectrum->setReferncePhotoPeakLines( ref_info );
            spectrum->persistCurrentReferncePhotoPeakLines();
          }
        }

        const std::shared_ptr<PeakModel> preview_model = PeakModel::create();
        preview_model->setNoSpecMeasBacking();
        preview_model->setForeground( current_fg );
        spectrum->setPeakModel( preview_model );

        apply_reference_line_colors_to_peaks( result->observable_peaks, ref_lines_for_display, disp );

        // Preview what accepting would produce: current peaks MINUS the ones the result will
        // remove, PLUS the new observable peaks (previously the to-be-removed peaks were left in,
        // so the preview showed old and replacement peaks stacked on top of each other).
        std::vector<PeakDef> preview_peaks;
        const std::shared_ptr<PeakModel> peak_model = viewer_c->peakModel();
        if( peak_model && peak_model->peaks() )
        {
          for( const PeakModel::PeakShrdPtr &p : *peak_model->peaks() )
          {
            if( !p )
              continue;
            const bool will_remove = std::any_of(
              result->original_peaks_to_remove.begin(), result->original_peaks_to_remove.end(),
              [&p]( const std::shared_ptr<const PeakDef> &rm ) -> bool { return rm == p; } );
            if( !will_remove )
              preview_peaks.push_back( *p );
          }
        }
        preview_peaks.insert( preview_peaks.end(),
                              result->observable_peaks.begin(),
                              result->observable_peaks.end() );

        preview_model->addPeaks( preview_peaks );

        // Warnings below the chart, styled to match the advanced dialog's warnings area.
        if( !result->warnings.empty() )
        {
          Wt::WContainerWidget *warnings_div = contents->addNew<Wt::WContainerWidget>();
          warnings_div->addStyleClass( "fpn-warnings fpn-warnings-has-warnings" );
          warnings_div->addStyleClass( "SelectableTxt" );
          for( const std::string &w : result->warnings )
          {
            Wt::WText *wt = warnings_div->addNew<Wt::WText>( Wt::WString::fromUTF8( "• " + w ) );
            wt->setInline( false );
          }
        }

        // Bottom row below chart: auto-accept checkbox on the left, "advanced..." link on the right
        Wt::WContainerWidget *bottom_row = contents->addNew<Wt::WContainerWidget>();
        bottom_row->addStyleClass( "FitSourcesResultBottomRow" );

        const char * const auto_accept_key = viewer_c->isPhone() ? "fpn-auto-accept-phone" : "fpn-auto-accept";
        Wt::WCheckBox *cb = bottom_row->addNew<Wt::WCheckBox>( WString::tr(auto_accept_key) );
        cb->addStyleClass( "CbNoLineBreak" );
        UserPreferences::associateWidget( "AutoAcceptFitSourcesPeaks", cb, viewer_c );

        Wt::WPushButton *adv_btn = bottom_row->addNew<Wt::WPushButton>( WString::tr("fpn-advanced-link") );
        adv_btn->addStyleClass( "LinkBtn FitSourcesAdvancedLink" );
        adv_btn->clicked().connect( std::bind( [result_dlg](){
          result_dlg->reject();
          FitPeaksForNuclidesGui::showAdvancedDialog();
        } ) );

        Wt::WPushButton *accept_btn = result_dlg->addButton( WString::tr("Accept"), WidgetUtils::ButtonRole::Affirm );
        result_dlg->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
        accept_btn->setFocus();

        accept_btn->clicked().connect( accept_btn, [viewer_c, result](){
          if( viewer_c )
          {
            const std::shared_ptr<PeakModel> peak_model = viewer_c->peakModel();
            if( peak_model )
            {
              UndoRedoManager::PeakModelChange peak_undo_creator;
              remove_peaks_tolerantly( peak_model, result->original_peaks_to_remove );
              peak_model->addPeaks( result->observable_peaks );
            }
          }
        } );
        // Cancel button uses SimpleDialog's default close behavior.
      } );
  } );
}//void startFitSources(...)

}//namespace FitPeaksForNuclidesGui


// FitPeaksAdvancedDialog (global class, not in namespace)
FitPeaksAdvancedDialog::FitPeaksAdvancedDialog( const Wt::WString &title )
  : SimpleDialog( title, "" ), m_widget( nullptr ), m_acceptBtn( nullptr )
{
  addStyleClass( "FitPeaksAdvancedDialog" );
  setMaxWidth( WLength(99, WLength::Unit::ViewportWidth) );
  wApp->useStyleSheet( "InterSpec_resources/FitPeaksForNuclidesGui.css" );

  Wt::WGridLayout *layout = contents()->setLayout( std::make_unique<Wt::WGridLayout>() );
  layout->setVerticalSpacing( 0 );
  layout->setHorizontalSpacing( 0 );
  layout->setContentsMargins( 0, 0, 0, 0 );

  {
    auto widgetOwned = std::make_unique<FitPeaksAdvancedWidget>();
    m_widget = widgetOwned.get();
    layout->addWidget( std::move(widgetOwned), 0, 0 );
  }

  addButton( Wt::WString::tr("fpn-cancel"), WidgetUtils::ButtonRole::Dismiss );
  m_acceptBtn = addButton( Wt::WString::tr("fpn-accept"), WidgetUtils::ButtonRole::Affirm );
  m_acceptBtn->setEnabled( m_widget->canAccept() );

  m_acceptBtn->clicked().connect( this, &FitPeaksAdvancedDialog::onAcceptClicked );
  m_widget->resultUpdated().connect( this, &FitPeaksAdvancedDialog::onResultUpdated );

  InterSpec *interspec = InterSpec::instance();
  assert( interspec );
  if( interspec )
  {
    if( interspec->isPhone() )
    {
      addStyleClass( "FitPeaksAdvancedDialog-phone" );
#if ( IOS )
      addStyleClass( "FitPeaksAdvancedDialog-iphone" );
#endif
    }
    const bool portrait = ( ( interspec->renderedWidth() > 100 ) && ( interspec->renderedHeight() > 100 ) &&
                           ( interspec->renderedWidth() < 480 ) );
    if( portrait )
    {
      addStyleClass( "FitPeaksAdvancedDialog-portrait" );
      const double w = 0.95 * interspec->renderedWidth() - 30;
      const double h = 0.95 * interspec->renderedHeight() - 90;
      m_widget->setWidth( w );
      m_widget->setHeight( h );
      m_widget->setMinimumSize( w, h );
      m_widget->setMaximumSize( w, h );
      m_widget->setChartMaxHeight( 0.75 * w );
    }
    else if( ( interspec->renderedWidth() > 100 ) && ( interspec->renderedHeight() > 50 ) )
    {
      const double dialogWidth = std::min( 750.0, 0.95 * interspec->renderedWidth() );
      const double dialogHeight = std::min( 750.0, 0.95 * interspec->renderedHeight() );
      const double w = dialogWidth - 30;
      const double h = dialogHeight - 90;
      m_widget->setWidth( w );
      m_widget->setHeight( h );
      m_widget->setMinimumSize( w, h );
      m_widget->setMaximumSize( w, h );
      m_widget->setChartMaxHeight( 0.75 * w );
    }
    else
    {
      const double w = 750.0 - 30.0;
      const double h = 500.0 - 90.0;
      m_widget->setWidth( w );
      m_widget->setHeight( h );
      m_widget->setMinimumSize( w, h );
      m_widget->setMaximumSize( w, h );
      m_widget->setChartMaxHeight( 0.75 * w );
    }
  }

  rejectWhenEscapePressed();

  m_acceptBtn->setFocus(true);
}

FitPeaksAdvancedDialog::~FitPeaksAdvancedDialog()
{
}

void FitPeaksAdvancedDialog::onAcceptClicked()
{
  if( m_widget )
    m_widget->acceptResult();
  accept();
}

void FitPeaksAdvancedDialog::onResultUpdated()
{
  m_acceptBtn->setEnabled( m_widget ? m_widget->canAccept() : false );
}


// FitPeaksAdvancedWidget
FitPeaksAdvancedWidget::FitPeaksAdvancedWidget()
  : WContainerWidget(),
    m_title( nullptr ),
    m_upper_menu( nullptr ),
    m_chart( nullptr ),
    m_chart_peak_model( nullptr ),
    m_rel_eff_chart( nullptr ),
    m_txt_results( nullptr ),
    m_status( nullptr ),
    m_warnings_div( nullptr ),
    m_options_div( nullptr ),
    m_opt_dont_use_rois( nullptr ),
    m_opt_existing_as_free( nullptr ),
    m_opt_dont_vary_energy_cal( nullptr ),
    m_opt_dont_refine_energy_cal( nullptr ),
    m_opt_fit_bkgnd_peaks( nullptr ),
    m_opt_fit_bkgnd_dont_use( nullptr ),
    m_opt_use_background( nullptr ),
    m_opt_fit_method( nullptr ),
    m_opt_roi_sig_z( nullptr ),
    m_opt_obs_initial_sig( nullptr ),
    m_opt_obs_final_sig( nullptr ),
    m_opt_skew_type( nullptr ),
    m_opt_use_fixed_skew( nullptr ),
    m_opt_fwhm_form( nullptr ),
    m_opt_rel_eff_type( nullptr ),
    m_opt_rel_eff_order( nullptr ),
    m_rel_eff_order_row( nullptr ),
    m_render_flags(),
    m_is_calculating( false ),
    m_calc_number( 0 ),
    m_auto_search_peaks( std::make_shared<std::vector<std::shared_ptr<const PeakDef>>>() )
{
  addStyleClass( "FitPeaksAdvancedWidget" );

  InterSpec *viewer = InterSpec::instance();
  if( !viewer )
    return;

  ReferencePhotopeakDisplay *ref_disp = viewer->referenceLinesWidget();
  if( !ref_disp )
    return;

  std::shared_ptr<const SpecUtils::Measurement> foreground
    = viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !foreground )
    return;

  WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> options;

  // Resolve color for a source from a ReferenceLineInfo: prefer explicit input color,
  // then fall back to the display's suggestion/generic color.
  auto resolve_color = [&]( const std::string &src_name, const Wt::WColor &hint ) -> std::string {
    Wt::WColor color = hint;
    if( color.isDefault() && !src_name.empty() && ref_disp )
      color = ref_disp->suggestColorForSource( src_name );
    if( color.isDefault() && !src_name.empty() && ref_disp )
    {
      color = ref_disp->nextGenericSourceColor();
      if( !color.isDefault() )
        ref_disp->updateColorCacheForSource( src_name, color );
    }
    return color.isDefault() ? std::string{} : color.cssText();
  };

  auto add_src = [&]( const RelActCalcAuto::SrcVariant &src, const std::string &age_str,
                      const std::string &color_css ) {
    m_sources.push_back( src );
    RelActCalcAuto::NucInputInfo info;
    info.source = src;
    info.fit_age = false;
    info.age = 0.0;
    info.peak_color_css = color_css;
    const SandiaDecay::Nuclide *nuc = RelActCalcAuto::nuclide( src );
    if( nuc )
    {
      if( age_str.empty() )
        info.age = -1.0;
      else
      {
        try
        {
          info.age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( age_str, nuc->halfLife );
        }
        catch( std::exception & )
        {
          info.age = -1.0;
        }
      }
    }
    m_base_nucs.push_back( info );
  };

  auto add_from_info = [&]( const ReferenceLineInfo &info ) {
    if( info.m_validity != ReferenceLineInfo::InputValidity::Valid )
      return;
    switch( info.m_source_type )
    {
      case ReferenceLineInfo::SourceType::Nuclide:
        if( info.m_nuclide )
        {
          const std::string src_name = info.m_nuclide->symbol;
          add_src( info.m_nuclide, info.m_input.m_age,
                   resolve_color( src_name, info.m_input.m_color ) );
        }
        break;
      case ReferenceLineInfo::SourceType::FluorescenceXray:
        if( info.m_element )
        {
          const std::string src_name = info.m_element->symbol;
          add_src( info.m_element, "", resolve_color( src_name, info.m_input.m_color ) );
        }
        break;
      case ReferenceLineInfo::SourceType::Reaction:
        for( const ReactionGamma::Reaction *rctn : info.m_reactions )
        {
          if( rctn )
          {
            const std::string src_name = rctn->name();
            add_src( rctn, "", resolve_color( src_name, info.m_input.m_color ) );
          }
        }
        break;
      case ReferenceLineInfo::SourceType::NuclideMixture:
        if( info.m_nuc_mix )
        {
          for( const ReferenceLinePredef::NucMixComp &comp : info.m_nuc_mix->m_components )
          {
            if( comp.m_nuclide )
            {
              const std::string src_name = comp.m_nuclide->symbol;
              const std::string color_css = resolve_color( src_name, comp.m_color );
              m_sources.push_back( comp.m_nuclide );
              RelActCalcAuto::NucInputInfo input_info;
              input_info.source = comp.m_nuclide;
              input_info.fit_age = false;
              input_info.age = std::max( 0.0, info.m_nuc_mix->m_default_age - comp.m_age_offset );
              input_info.peak_color_css = color_css;
              m_base_nucs.push_back( input_info );
            }
          }
        }
        break;
      case ReferenceLineInfo::SourceType::Background:
        options |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks;
        break;
      default:
        break;
    }
  };

  const ReferenceLineInfo &current_showing = ref_disp->currentlyShowingNuclide();
  const std::vector<ReferenceLineInfo> &persisted = ref_disp->persistedNuclides();
  add_from_info( current_showing );
  for( const ReferenceLineInfo &info : persisted )
    add_from_info( info );

  if( m_sources.empty() && !options.test( FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks ) )
    return;

  m_base_options = options;
  {
    std::shared_ptr<SpecMeas> fg_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
    m_peak_fit_prefs = PeakFitUtils::prefs_with_effective_det_type(
                                 fg_meas ? fg_meas->peakFitDetPrefs() : nullptr, foreground, fg_meas );
    m_drf = fg_meas ? fg_meas->detector() : nullptr;
  }

  m_fg_copy = std::make_shared<SpecUtils::Measurement>( *foreground );
  std::shared_ptr<const SpecUtils::Measurement> background
    = viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
  m_bg_copy = background ? std::make_shared<SpecUtils::Measurement>( *background ) : nullptr;

  if( current_showing.m_validity == ReferenceLineInfo::InputValidity::Valid )
    m_ref_lines.push_back( current_showing );
  for( const ReferenceLineInfo &info : persisted )
  {
    if( info.m_validity == ReferenceLineInfo::InputValidity::Valid )
      m_ref_lines.push_back( info );
  }

  const std::shared_ptr<PeakModel> pm = viewer->peakModel();
  if( pm )
  {
    std::shared_ptr<const std::deque<PeakModel::PeakShrdPtr>> current_peaks = pm->peaks();
    if( current_peaks )
      m_user_peaks.assign( current_peaks->begin(), current_peaks->end() );
  }

  m_title = addNew<WText>( WString::fromUTF8( "Fit peaks for: " + sourceListTitle() ) );
  m_title->setInline( false );
  m_title->addStyleClass( "fpn-title" );

  int chartw = 420;
  int charth = 260;
  if( viewer->renderedWidth() > 500 )
    chartw = std::min( ( ( 3 * viewer->renderedWidth() / 4 ) - 50 ), 600 );
  if( viewer->renderedHeight() > 400 )
    charth = std::min( viewer->renderedHeight() / 3, ( 4 * chartw ) / 7 );
  chartw = std::max( chartw, 300 );
  charth = std::max( charth, 200 );

  // Tabbed upper area: Spectrum | Rel. Eff. | Results
  WContainerWidget *upper_div = addNew<WContainerWidget>();
  upper_div->addStyleClass( "fpn-upper-area" );

  // Create the stack unparented so the menu becomes the first flex child of
  // upper_div (left side) and the stack is added second (right side), matching
  // the .fpn-upper-area "menu on left, content stack on right" CSS layout.
  std::unique_ptr<WStackedWidget> upperStackOwned = std::make_unique<WStackedWidget>();
  WStackedWidget *upper_stack = upperStackOwned.get();
  upper_stack->addStyleClass( "UpperStack" );

  m_upper_menu = upper_div->addNew<WMenu>( upper_stack );
  m_upper_menu->addStyleClass( "UpperMenu LightNavMenu" );

  upper_div->addWidget( std::move(upperStackOwned) );

  // Create chart and model
  {
    auto chartOwned = std::make_unique<D3SpectrumDisplayDiv>();
    m_chart = chartOwned.get();
    m_chart->clicked().preventPropagation();
    m_chart->setThumbnailMode();
    // On narrow/portrait screens, let the thumbnail chart shrink below the desktop
    // 300px floor so the flex row (40px tab menu + chart) fits the dialog width
    // instead of overflowing to the right.  Mirrors the dialog's "portrait" predicate.
    const bool narrow = viewer->isPhone()
                        || ( (viewer->renderedWidth() > 100) && (viewer->renderedWidth() < 480) );
    m_chart->setMinimumSize( narrow ? 150 : 300, narrow ? 150 : 200 );
    m_chart->setData( m_fg_copy, false );
    for( const ReferenceLineInfo &ref_info : m_ref_lines )
    {
      m_chart->setReferncePhotoPeakLines( ref_info );
      m_chart->persistCurrentReferncePhotoPeakLines();
    }
    m_chart_peak_model = PeakModel::create();
    m_chart_peak_model->setNoSpecMeasBacking();
    m_chart_peak_model->setForeground( m_fg_copy );
    m_chart->setPeakModel( m_chart_peak_model );

    auto relEffOwned = std::make_unique<RelEffChart>();
    m_rel_eff_chart = relEffOwned.get();

    auto txtResultsOwned = std::make_unique<RelActTxtResults>();
    m_txt_results = txtResultsOwned.get();

    WMenuItem *upper_item = m_upper_menu->addItem( WString::tr("fpn-tab-spectrum"), std::move(chartOwned) );
    upper_item->clicked().connect( this, [this,upper_item](){
      m_upper_menu->select( upper_item );
      upper_item->triggered().emit( upper_item );
    } );

    upper_item = m_upper_menu->addItem( WString::tr("fpn-tab-rel-eff"), std::move(relEffOwned) );
    upper_item->clicked().connect( this, [this,upper_item](){
      m_upper_menu->select( upper_item );
      upper_item->triggered().emit( upper_item );
    } );

    upper_item = m_upper_menu->addItem( WString::tr("fpn-tab-results"), std::move(txtResultsOwned) );
    upper_item->clicked().connect( this, [this,upper_item](){
      m_upper_menu->select( upper_item );
      upper_item->triggered().emit( upper_item );
    } );
  }

  m_upper_menu->select( static_cast<int>(0) );

  m_status = addNew<WText>( WString::tr("fpn-calculating") );
  m_status->addStyleClass( "fpn-status" );
  m_status->addStyleClass( "SelectableTxt" );
  m_status->addStyleClass( "calculating" );

  m_options_div = addNew<WContainerWidget>();
  m_options_div->addStyleClass( "fpn-options" );
  buildOptionsFromConfig();

  m_warnings_div = addNew<WContainerWidget>();
  m_warnings_div->addStyleClass( "fpn-warnings" );
  m_warnings_div->addStyleClass( "SelectableTxt" );
  m_warnings_div->addStyleClass( "fpn-warnings-computing" );

  m_render_flags |= UpdateCalculations;
  scheduleRender();
}

FitPeaksAdvancedWidget::~FitPeaksAdvancedWidget()
{
  if( m_cancel_calc )
    m_cancel_calc->store( true );
}

void FitPeaksAdvancedWidget::setChartMaxHeight( double heightPx )
{
  if( m_chart && heightPx > 0 )
    m_chart->setMaximumSize( WLength::Auto, WLength( heightPx, WLength::Unit::Pixel ) );
}

void FitPeaksAdvancedWidget::acceptResult()
{
  if( !canAccept() || !m_current_result )
    return;
  InterSpec *viewer = InterSpec::instance();
  if( !viewer )
    return;
  ReferencePhotopeakDisplay *disp = viewer->referenceLinesWidget();
  const std::shared_ptr<PeakModel> peak_model = viewer->peakModel();
  if( !peak_model )
    return;
  UndoRedoManager::PeakModelChange peak_undo_creator;
  remove_peaks_tolerantly( peak_model, m_current_result->original_peaks_to_remove );
  std::vector<PeakDef> peaks_to_add = m_current_result->observable_peaks;

  std::vector<ReferenceLineInfo> ref_lines_to_use( m_ref_lines.begin(), m_ref_lines.end() );
  bool has_background_ref = false;
  for( const ReferenceLineInfo &r : m_ref_lines )
  {
    if( r.m_source_type == ReferenceLineInfo::SourceType::Background )
    {
      has_background_ref = true;
      break;
    }
  }
  if( m_base_options.test( FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks )
      && !has_background_ref )
  {
    RefLineInput bg_input;
    bg_input.m_input_txt = "background";
    bg_input.m_age = "";
    bg_input.m_showGammas = true;
    bg_input.m_showXrays = true;
    std::shared_ptr<ReferenceLineInfo> bg_ref = ReferenceLineInfo::generateRefLineInfo( bg_input );
    if( bg_ref && bg_ref->m_validity == ReferenceLineInfo::InputValidity::Valid )
      ref_lines_to_use.push_back( *bg_ref );
  }

  apply_reference_line_colors_to_peaks( peaks_to_add, ref_lines_to_use, disp );
  peak_model->addPeaks( peaks_to_add );
}

bool FitPeaksAdvancedWidget::canAccept() const
{
  return !m_is_calculating && m_current_result
         && RelActCalcAuto::RelActAutoSolution::is_usable_status(m_current_result->status)
         && !m_current_result->observable_peaks.empty();
}

Wt::Signal<> &FitPeaksAdvancedWidget::resultUpdated()
{
  return m_resultUpdated;
}

void FitPeaksAdvancedWidget::render( WFlags<RenderFlag> flags )
{
  if( m_render_flags.test( UpdateCalculations ) )
  {
    startComputation();
  }
  m_render_flags = Wt::WFlags<RenderActions>();
  WContainerWidget::render( flags );
}

void FitPeaksAdvancedWidget::startComputation()
{
  m_status->setText( WString::tr("fpn-calculating") );
  m_status->removeStyleClass( "calculating" );
  m_status->addStyleClass( "calculating" );
  m_warnings_div->removeStyleClass( "fpn-warnings-success" );
  m_warnings_div->removeStyleClass( "fpn-warnings-has-warnings" );
  m_warnings_div->removeStyleClass( "fpn-warnings-error" );
  m_warnings_div->addStyleClass( "fpn-warnings-computing" );
  while( m_warnings_div->count() > 0 )
    m_warnings_div->removeWidget( m_warnings_div->widget( 0 ) );
  if( m_chart_peak_model )
    m_chart_peak_model->removeAllPeaks();
  if( m_rel_eff_chart )
    m_rel_eff_chart->setData( RelEffChart::ReCurveInfo{} );
  if( m_txt_results )
    m_txt_results->setNoResults();

  if( m_cancel_calc )
    m_cancel_calc->store( true );
  m_is_calculating = true;
  m_resultUpdated.emit();
  m_calc_number += 1;
  std::shared_ptr<std::atomic_bool> cancel_calc = std::make_shared<std::atomic_bool>( false );
  m_cancel_calc = cancel_calc;
  const size_t calc_number = m_calc_number;
  const std::string sessionid = wApp->sessionId();

  syncConfigFromOptions();
  WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> options = currentOptions();
  FitPeaksForNuclides::PeakFitForNuclideConfig config = currentConfig();

  // Override norm_css_color from the Background ReferenceLineInfo color, if available.
  for( const ReferenceLineInfo &ref : m_ref_lines )
  {
    if( ref.m_source_type == ReferenceLineInfo::SourceType::Background
        && !ref.m_input.m_color.isDefault() )
    {
      config.norm_css_color = ref.m_input.m_color.cssText();
      break;
    }
  }

  // Peak detection requires InterSpec (GUI thread); run here and capture for worker
  if( m_auto_search_peaks->empty() )
  {
    InterSpec *viewer = InterSpec::instance();
    if( !viewer )
    {
      m_is_calculating = false;
      std::shared_ptr<std::string> err = std::make_shared<std::string>( "InterSpec instance gone" );
      handleCalcError( err, cancel_calc );
      return;
    }
    try
    {
      AnalystChecks::DetectedPeaksOptions peak_opts;
      peak_opts.specType = SpecUtils::SpectrumType::Foreground;
      peak_opts.nonBackgroundPeaksOnly = false;
      AnalystChecks::DetectedPeakStatus detected = AnalystChecks::detected_peaks( peak_opts, viewer );
      m_auto_search_peaks->assign( detected.peaks.begin(), detected.peaks.end() );
    }
    catch( std::exception &e )
    {
      m_is_calculating = false;
      std::shared_ptr<std::string> err = std::make_shared<std::string>( std::string( "Peak detection failed: " ) + e.what() );
      handleCalcError( err, cancel_calc );
      return;
    }
  }

  std::vector<std::shared_ptr<const PeakDef>> peaks_to_use( m_auto_search_peaks->begin(), m_auto_search_peaks->end() );
  std::shared_ptr<FitPeaksForNuclides::PeakFitResult> result = std::make_shared<FitPeaksForNuclides::PeakFitResult>();
  std::shared_ptr<std::string> error_msg = std::make_shared<std::string>();

  // Wt4: the worker (below) runs on a thread-pool thread and the post-backs run on the session
  //  thread; this widget can be destroyed before either runs.  (1) Copy the inputs the worker needs
  //  into locals so it never dereferences `this`; (2) re-resolve the widget via findById() in the
  //  post-backs instead of capturing a raw `this`.  Both avoid use-after-free.
  const std::string thisid = id();
  const auto fg_copy = m_fg_copy;
  const auto base_nucs = m_base_nucs;
  const auto user_peaks = m_user_peaks;
  const auto drf = m_drf;

  auto gui_update = [thisid, result, cancel_calc, calc_number](){
    FitPeaksAdvancedWidget *self = dynamic_cast<FitPeaksAdvancedWidget *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( self )
      self->updateFromResult( result, cancel_calc, calc_number );
  };
  auto gui_error = [thisid, error_msg, cancel_calc](){
    FitPeaksAdvancedWidget *self = dynamic_cast<FitPeaksAdvancedWidget *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
    if( self )
      self->handleCalcError( error_msg, cancel_calc );
  };

  std::shared_ptr<SpecUtils::Measurement> bg_to_use = m_bg_copy;
  if( m_opt_use_background && !m_opt_use_background->isChecked() )
    bg_to_use = nullptr;

  // If "use fixed skew" checkbox is unchecked, clear the fixed values of the skew parameters that are
  //  fit by default - detector characteristics (e.g., GADRAS powers/extents) are kept.
  std::shared_ptr<const PeakFitDetPrefs> fit_prefs_to_use = m_peak_fit_prefs;
  if( m_opt_use_fixed_skew && !m_opt_use_fixed_skew->isChecked() && m_peak_fit_prefs )
  {
    std::shared_ptr<PeakFitDetPrefs> prefs_copy = std::make_shared<PeakFitDetPrefs>( *m_peak_fit_prefs );
    for( size_t i = 0; i < std::size(prefs_copy->m_lower_energy_skew); ++i )
    {
      const PeakDef::CoefficientType ct = PeakDef::CoefficientType( PeakDef::CoefficientType::SkewPar0 + i );
      if( PeakDef::skew_parameter_fit_by_default( prefs_copy->m_peak_skew_type, ct ) )
      {
        prefs_copy->m_lower_energy_skew[i] = std::nullopt;
        prefs_copy->m_upper_energy_skew[i] = std::nullopt;
      }
    }
    fit_prefs_to_use = prefs_copy;
  }

  auto worker = [=](){
    try
    {
      *result = FitPeaksForNuclides::fit_peaks_for_nuclides( peaks_to_use, fg_copy, base_nucs, user_peaks,
                                                            bg_to_use, drf, options, config, fit_prefs_to_use, cancel_calc );
      WServer::instance()->post( sessionid, [=](){
        WApplication *app = WApplication::instance();
        if( app )
        {
          gui_update();
          app->triggerUpdate();
        }
      } );
    }
    catch( std::exception &e )
    {
      *error_msg = std::string( "Fit failed: " ) + e.what();
      WServer::instance()->post( sessionid, [=](){
        WApplication *app = WApplication::instance();
        if( app )
        {
          gui_error();
          app->triggerUpdate();
        }
      } );
    }
    catch( ... )
    {
      *error_msg = "Fit failed with unknown error";
      WServer::instance()->post( sessionid, [=](){
        WApplication *app = WApplication::instance();
        if( app )
        {
          gui_error();
          app->triggerUpdate();
        }
      } );
    }
  };

  boost::asio::post( WServer::instance()->ioService(), worker );
}

void FitPeaksAdvancedWidget::updateFromResult( std::shared_ptr<FitPeaksForNuclides::PeakFitResult> result,
                                               std::shared_ptr<std::atomic_bool> cancel_flag,
                                               size_t calc_number )
{
  if( cancel_flag != m_cancel_calc )
    return;
  if( cancel_flag && cancel_flag->load() )
    return;
  if( calc_number != m_calc_number )
    return;
  m_is_calculating = false;
  m_current_result = result;
  m_status->removeStyleClass( "calculating" );

  if( !RelActCalcAuto::RelActAutoSolution::is_usable_status(result->status) )
  {
    m_status->setText( WString::tr("fpn-error-content").arg( result->error_message ) );
    m_warnings_div->show();
    m_warnings_div->removeStyleClass( "fpn-warnings-computing" );
    m_warnings_div->removeStyleClass( "fpn-warnings-success" );
    m_warnings_div->removeStyleClass( "fpn-warnings-has-warnings" );
    m_warnings_div->addStyleClass( "fpn-warnings-error" );
    while( m_warnings_div->count() > 0 )
      m_warnings_div->removeWidget( m_warnings_div->widget( 0 ) );
    m_warnings_div->addNew<WText>( WString::fromUTF8( result->error_message ) );
    m_rel_eff_chart->setData( RelEffChart::ReCurveInfo{} );
    m_txt_results->setNoResults();
  }
  else
  {
    m_warnings_div->removeStyleClass( "fpn-warnings-computing" );
    m_warnings_div->removeStyleClass( "fpn-warnings-error" );
    const RelActCalcAuto::RelActAutoSolution &sol = result->solution;
    // The scintillator path (JointPeakPlanner) has no RelActAuto solution: no chi2, relative activities or curve
    const bool have_solution = (sol.m_status != RelActCalcAuto::RelActAutoSolution::Status::NotInitiated);
    WString summary;
    if( have_solution )
      summary = WString::tr("fpn-summary-chi2").arg( WString::fromUTF8( std::to_string( sol.m_chi2 ) + " / " + std::to_string( sol.m_dof ) ) );
    if( sol.m_rel_activities.size() > 1 )
    {
      double max_act = 0;
      for( const auto &row : sol.m_rel_activities )
      {
        for( const auto &ra : row )
        {
          if( ra.rel_activity > max_act )
            max_act = ra.rel_activity;
        }
      }
      if( max_act > 0 )
      {
        std::string rel_str;
        for( const auto &row : sol.m_rel_activities )
        {
          for( const auto &ra : row )
          {
            if( !rel_str.empty() )
              rel_str += ", ";
            rel_str += ra.name() + "=" + std::to_string( ra.rel_activity / max_act );
          }
        }
        summary += WString::fromUTF8( " " );
        summary += WString::tr("fpn-summary-rel-activities").arg( WString::fromUTF8( rel_str ) );
      }
    }
    std::set<const PeakContinuum *> continua;
    for( const PeakDef &peak : result->fit_peaks )
      continua.insert( peak.continuum().get() );
    const size_t num_rois = continua.size();
    summary += WString::fromUTF8( " " );
    summary += WString::tr("fpn-summary-rois").arg( static_cast<int>( num_rois ) );
    m_status->setText( summary );
    if( result->warnings.empty() )
    {
      m_warnings_div->addStyleClass( "fpn-warnings-success" );
      while( m_warnings_div->count() > 0 )
        m_warnings_div->removeWidget( m_warnings_div->widget( 0 ) );
      m_warnings_div->addNew<WText>( WString::tr("fpn-computation-successful") );
    }
    else
    {
      m_warnings_div->addStyleClass( "fpn-warnings-has-warnings" );
      while( m_warnings_div->count() > 0 )
        m_warnings_div->removeWidget( m_warnings_div->widget( 0 ) );
      for( const std::string &w : result->warnings )
      {
        WText *wt = m_warnings_div->addNew<WText>( WString::fromUTF8( "• " + w ) );
        wt->setInline( false );
      }
    }

    if( !m_chart_peak_model )
    {
      m_chart_peak_model = PeakModel::create();
      m_chart_peak_model->setNoSpecMeasBacking();
      m_chart_peak_model->setForeground( m_fg_copy );
      m_chart->setPeakModel( m_chart_peak_model );
    }
    // Peak colors are set by RelActCalcAuto via NucInputInfo::peak_color_css, so
    // result->observable_peaks already carry the correct line colors.
    m_chart_peak_model->addPeaks( result->observable_peaks );

    double low_e = 9999999.9, high_e = -9999999.9;
    bool first = true;
    for( const PeakDef &p : result->observable_peaks )
    {
      low_e = (std::min)( low_e, p.lowerX() );
      high_e = (std::max)( high_e, p.upperX() );
    }
    
    if( high_e > low_e )
    {
      const double margin = 0.1 * ( high_e - low_e );
      m_chart->setXAxisRange( low_e - margin, high_e + margin );
    }

    // Update relative efficiency chart
    const double live_time = m_fg_copy ? m_fg_copy->live_time() : 1.0;
    vector<RelEffChart::ReCurveInfo> info_sets;
    for( size_t i = 0; i < sol.m_rel_activities.size(); ++i )
    {
      RelEffChart::ReCurveInfo info;
      info.live_time = live_time;
      //Note: pass _all_ the points; `RelEffChart` uses `RelActAutoSolution::show_obs_eff_point(...)` to decide
      //  which to plot, and lists the rest (with why they were left out) in its omitted-points panel.
      if( i < sol.m_obs_eff_for_each_curve.size() )
        info.obs_eff_data = sol.m_obs_eff_for_each_curve[i];
      info.rel_acts = sol.m_rel_activities[i];
      try
      {
        // Throws for a physical model whose areal densities evaluate < 0.  Leave empty on failure:
        //  RelEffChart serializes an empty equation as JS `null`, so the chart shows the data points
        //  without a fit line instead of letting the exception escape the GUI update.
        info.js_rel_eff_eqn = sol.rel_eff_eqn_js_function( i );
      }catch( const std::exception &e )
      {
        cerr << "FitPeaksForNuclidesGui: failed to build rel-eff equation JS for curve " << i << ": " << e.what() << endl;
      }
      // 20260210: Lets not show uncertainty band right now, the uncertainty calculations arent reliable yet, so the uncert band can be really large, obscuring the information
      //info.js_rel_eff_uncert_eqn = sol.rel_eff_eqn_js_uncert_fcn( i );
      if( i < sol.m_options.rel_eff_curves.size() )
        info.re_curve_name = WString::fromUTF8( sol.m_options.rel_eff_curves[i].name );
      try
      {
        info.re_curve_eqn_txt = "y = " + sol.rel_eff_txt( false, i );
      }catch( std::exception & )
      {
      }
      info_sets.push_back( info );
    }//for( loop over rel eff curves )
    m_rel_eff_chart->setData( info_sets );

    // Update text results
    if( have_solution )
      m_txt_results->updateResults( sol );
    else
      m_txt_results->setNoResults();
  }
  m_resultUpdated.emit();
}

void FitPeaksAdvancedWidget::handleCalcError( std::shared_ptr<std::string> error_msg,
                                               std::shared_ptr<std::atomic_bool> cancel_flag )
{
  if( cancel_flag != m_cancel_calc )
    return;
  m_is_calculating = false;
  m_current_result = nullptr;
  m_status->removeStyleClass( "calculating" );
  m_status->setText( WString::tr("fpn-error-content").arg( WString::fromUTF8( *error_msg ) ) );
  m_warnings_div->removeStyleClass( "fpn-warnings-computing" );
  m_warnings_div->removeStyleClass( "fpn-warnings-success" );
  m_warnings_div->removeStyleClass( "fpn-warnings-has-warnings" );
  m_warnings_div->addStyleClass( "fpn-warnings-error" );
  while( m_warnings_div->count() > 0 )
    m_warnings_div->removeWidget( m_warnings_div->widget( 0 ) );
  m_warnings_div->addNew<WText>( WString::fromUTF8( *error_msg ) );
  m_rel_eff_chart->setData( RelEffChart::ReCurveInfo{} );
  m_txt_results->setNoResults();
  m_resultUpdated.emit();
}

std::string FitPeaksAdvancedWidget::sourceListTitle() const
{
  std::string out;
  for( size_t i = 0; i < m_base_nucs.size(); ++i )
  {
    if( i > 0 )
      out += ", ";
    out += RelActCalcAuto::to_name( m_base_nucs[i].source );
  }
  if( m_base_options.test( FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks ) )
  {
    if( !out.empty() )
      out += ", ";
    out += "background";
  }
  return out.empty() ? "sources" : out;
}

void FitPeaksAdvancedWidget::buildOptionsFromConfig()
{
  InterSpec *viewer = InterSpec::instance();

  const std::shared_ptr<SpecMeas> fg_meas = viewer
    ? viewer->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
  const std::shared_ptr<const PeakFitDetPrefs> prefs = fg_meas ? fg_meas->peakFitDetPrefs() : nullptr;
  // The type the fit will use: the prefs resolved when this widget was made (`m_peak_fit_prefs`).
  const PeakFitUtils::CoarseResolutionType det_type
                               = PeakFitUtils::effective_det_type( m_peak_fit_prefs, m_fg_copy, nullptr );

  FitPeaksForNuclides::PeakFitForNuclideConfig config
    = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( det_type );

  // Initialize skew type from PeakFitDetPrefs
  if( prefs )
    config.skew_type = prefs->m_peak_skew_type;

  const bool show_tool_tips = viewer
    ? UserPreferences::preferenceValue<bool>( "ShowTooltips", viewer )
    : false;


  auto add_checkbox_row = [this, show_tool_tips]( const WString &label, WCheckBox *input,
                                                   const WString &tooltip = WString() ) {
    WContainerWidget *row = m_options_div->addNew<WContainerWidget>();
    row->addStyleClass( "fpn-option-row" );
    WLabel *lbl = row->addNew<WLabel>( label );
    lbl->addStyleClass( "fpn-option-label" );
    lbl->setBuddy( input );
    WContainerWidget *inp_div = row->addNew<WContainerWidget>();
    inp_div->addStyleClass( "fpn-option-input" );
    inp_div->addWidget( std::unique_ptr<WWidget>( input ) );
    if( !tooltip.empty() )
      HelpSystem::attachToolTipOn( {lbl, input}, tooltip, show_tool_tips );
  };

  auto add_form_row = [this, show_tool_tips]( const WString &label, WFormWidget *input,
                                              const WString &tooltip = WString(),
                                              const bool always_show_tooltip = false ) {
    WContainerWidget *row = m_options_div->addNew<WContainerWidget>();
    row->addStyleClass( "fpn-option-row" );
    WLabel *lbl = row->addNew<WLabel>( label );
    lbl->addStyleClass( "fpn-option-label" );
    lbl->setBuddy( input );
    WContainerWidget *inp_div = row->addNew<WContainerWidget>();
    inp_div->addStyleClass( "fpn-option-input" );
    inp_div->addWidget( std::unique_ptr<WWidget>( input ) );
    if( !tooltip.empty() )
      HelpSystem::attachToolTipOn( {lbl, input}, tooltip, show_tool_tips,
                                   always_show_tooltip ? HelpSystem::ToolTipPrefOverride::AlwaysShow
                                                       : HelpSystem::ToolTipPrefOverride::RespectPreference );
  };

  // On phones, use shortened option labels so rows fit the narrow width; the
  // tooltips keep the full explanation.  Falls back to the full label off-phone.
  const bool phone_labels = ( viewer && viewer->isPhone() );
  auto trOpt = [phone_labels]( const char * const full_key, const char * const short_key ) -> WString {
    return WString::tr( phone_labels ? short_key : full_key );
  };

  const bool has_existing_peaks = !m_user_peaks.empty();
  std::set<std::shared_ptr<const PeakContinuum>> distinct_rois;
  for( const std::shared_ptr<const PeakDef> &p : m_user_peaks )
  {
    if( p && p->continuum() )
      distinct_rois.insert( p->continuum() );
  }
  const bool has_existing_rois = !distinct_rois.empty();

  WContainerWidget *checkboxes_container = m_options_div->addNew<WContainerWidget>();
  checkboxes_container->addStyleClass( "fpn-options-checkboxes" );

  if( has_existing_rois )
  {
    m_opt_dont_use_rois = checkboxes_container->addNew<WCheckBox>( WString::tr("fpn-opt-dont-use-existing-rois") );
    m_opt_dont_use_rois->setChecked( false );
    m_opt_dont_use_rois->changed().connect( this, &FitPeaksAdvancedWidget::onDontUseRoisChanged );
    HelpSystem::attachToolTipOn( m_opt_dont_use_rois, WString::tr("fpn-opt-tt-dont-use-existing-rois"), show_tool_tips );
  }

  if( has_existing_peaks )
  {
    m_opt_existing_as_free = checkboxes_container->addNew<WCheckBox>( trOpt("fpn-opt-existing-as-free","fpn-opt-existing-as-free-phone") );
    m_opt_existing_as_free->setChecked( false );
    m_opt_existing_as_free->changed().connect( this, &FitPeaksAdvancedWidget::onExistingAsFreeChanged );
    HelpSystem::attachToolTipOn( m_opt_existing_as_free, WString::tr("fpn-opt-tt-existing-as-free"), show_tool_tips );
  }

  m_opt_dont_vary_energy_cal = checkboxes_container->addNew<WCheckBox>( trOpt("fpn-opt-dont-vary-energy-cal","fpn-opt-dont-vary-energy-cal-phone") );
  m_opt_dont_vary_energy_cal->setChecked( false );
  m_opt_dont_vary_energy_cal->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
  m_opt_dont_vary_energy_cal->changed().connect( this, &FitPeaksAdvancedWidget::onDontVaryEnergyCalChanged );
  HelpSystem::attachToolTipOn( m_opt_dont_vary_energy_cal, WString::tr("fpn-opt-tt-dont-vary-energy-cal"), show_tool_tips );

  m_opt_dont_refine_energy_cal = checkboxes_container->addNew<WCheckBox>( trOpt("fpn-opt-dont-refine-energy-cal","fpn-opt-dont-refine-energy-cal-phone") );
  m_opt_dont_refine_energy_cal->setChecked( false );
  m_opt_dont_refine_energy_cal->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
  HelpSystem::attachToolTipOn( m_opt_dont_refine_energy_cal, WString::tr("fpn-opt-tt-dont-refine-energy-cal"), show_tool_tips );

  onDontVaryEnergyCalChanged();

  m_opt_fit_bkgnd_peaks = checkboxes_container->addNew<WCheckBox>( WString::tr("fpn-opt-fit-bkgnd-peaks") );
  m_opt_fit_bkgnd_peaks->setChecked( m_base_options.test( FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks ) );
  m_opt_fit_bkgnd_peaks->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
  HelpSystem::attachToolTipOn( m_opt_fit_bkgnd_peaks, WString::tr("fpn-opt-tt-fit-bkgnd-peaks"), show_tool_tips );

  // If fitting only background (no other sources), disable this checkbox but keep it checked
  const bool fitting_only_background = m_sources.empty()
                                       && m_base_options.test( FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks );
  if( fitting_only_background )
    m_opt_fit_bkgnd_peaks->setDisabled( true );

  // m_opt_fit_bkgnd_dont_use: not exposed to user for now, may add later

  if( m_bg_copy )
  {
    m_opt_use_background = checkboxes_container->addNew<WCheckBox>( trOpt("fpn-opt-use-background","fpn-opt-use-background-phone") );
    m_opt_use_background->setChecked( true );
    m_opt_use_background->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    HelpSystem::attachToolTipOn( m_opt_use_background, WString::tr("fpn-opt-tt-use-background"), show_tool_tips );

    // Hide "Use Background" checkbox when fitting only background - background is required
    if( fitting_only_background )
      m_opt_use_background->setHidden( true );
  }

  {
    auto roi_sig_z = std::make_unique<NativeFloatSpinBox>();
    m_opt_roi_sig_z = roi_sig_z.get();
    roi_sig_z->setWidth( WLength( 4, WLength::Unit::FontEm ) );
    roi_sig_z->setSpinnerHidden( true );
    roi_sig_z->setValue( static_cast<float>( config.roi_significance_z ) );
    roi_sig_z->setRange( 0.1f, 20.f );
    roi_sig_z->valueChanged().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_form_row( WString::tr("fpn-opt-roi-sig-z"), roi_sig_z.release(), WString::tr("fpn-opt-tt-roi-sig-z") );
  }

  {
    auto obs_init = std::make_unique<NativeFloatSpinBox>();
    m_opt_obs_initial_sig = obs_init.get();
    obs_init->setWidth( WLength( 4, WLength::Unit::FontEm ) );
    obs_init->setSpinnerHidden( true );
    obs_init->setValue( static_cast<float>( config.observable_peak_initial_significance_threshold ) );
    obs_init->setRange( 0.1f, 20.f );
    obs_init->valueChanged().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_form_row( trOpt("fpn-opt-obs-initial-sig","fpn-opt-obs-initial-sig-phone"), obs_init.release(), WString::tr("fpn-opt-tt-obs-initial-sig") );
  }

  {
    auto obs_fin = std::make_unique<NativeFloatSpinBox>();
    m_opt_obs_final_sig = obs_fin.get();
    obs_fin->setWidth( WLength( 4, WLength::Unit::FontEm ) );
    obs_fin->setSpinnerHidden( true );
    obs_fin->setValue( static_cast<float>( config.observable_peak_final_significance_threshold ) );
    obs_fin->setRange( 0.1f, 20.f );
    obs_fin->valueChanged().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_form_row( trOpt("fpn-opt-obs-final-sig","fpn-opt-obs-final-sig-phone"), obs_fin.release(), WString::tr("fpn-opt-tt-obs-final-sig") );
  }

  // A preference, so the quick fit and the LLM tools use it as well.
  {
    using FitPeaksForNuclidesGui::FitMethod;
    const bool high_res = (det_type == PeakFitUtils::CoarseResolutionType::High);
    const WString whole_nuclide = WString::tr("fpn-fit-method-whole-nuclide"), standard = WString::tr("fpn-fit-method-standard");

    auto fit_method = std::make_unique<WComboBox>();
    m_opt_fit_method = fit_method.get();
    m_opt_fit_method->addItem( WString::tr("fpn-fit-method-automatic")   // the items are in the order of `FitMethod`
                .arg( FitPeaksForNuclidesGui::use_scene_fit( FitMethod::Automatic, det_type ) ? whole_nuclide : standard ) );
    m_opt_fit_method->addItem( whole_nuclide );
    m_opt_fit_method->addItem( standard );
    m_opt_fit_method->setCurrentIndex( static_cast<int>( high_res ? FitMethod::Automatic
                                                                  : FitPeaksForNuclidesGui::fit_method_pref( viewer ) ) );
    m_opt_fit_method->setDisabled( high_res );
    m_opt_fit_method->changed().connect( this, [this, viewer](){
      UserPreferences::setPreferenceValue( "FitSourcesMethod", m_opt_fit_method->currentIndex(), viewer );
      scheduleOptionsUpdate();
    } );
    add_form_row( WString::tr("fpn-opt-fit-method"), fit_method.release(),
                  WString::tr( high_res ? "fpn-opt-tt-fit-method-hpge" : "fpn-opt-tt-fit-method" ), high_res );
  }

  {
    auto skew_type = std::make_unique<WComboBox>();
    m_opt_skew_type = skew_type.get();
    for( int i = 0; i < static_cast<int>( PeakDef::SkewType::NumSkewType ); ++i )
    {
      const PeakDef::SkewType s = static_cast<PeakDef::SkewType>( i );
      m_opt_skew_type->addItem( PeakDef::to_label( s ) );
      if( s == config.skew_type )
        m_opt_skew_type->setCurrentIndex( i );
    }
    m_opt_skew_type->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_form_row( WString::tr("fpn-opt-skew-type"), skew_type.release(), WString::tr("fpn-opt-tt-skew-type") );
  }

  // "Use fixed skew from prefs" checkbox - visible only when prefs have fixed values
  {
    auto use_fixed_skew = std::make_unique<WCheckBox>();
    m_opt_use_fixed_skew = use_fixed_skew.get();
    m_opt_use_fixed_skew->setChecked( true );
    m_opt_use_fixed_skew->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_checkbox_row( trOpt("fpn-opt-use-fixed-skew","fpn-opt-use-fixed-skew-phone"), use_fixed_skew.release(),
                     WString::tr("fpn-opt-tt-use-fixed-skew") );
  }
  handlePeakFitDetPrefsChanged();  // Set initial visibility

  if( viewer )
    viewer->peakFitDetPrefsChanged().connect( this, &FitPeaksAdvancedWidget::handlePeakFitDetPrefsChanged );

  {
    auto fwhm_form = std::make_unique<WComboBox>();
    m_opt_fwhm_form = fwhm_form.get();
    for( int i = 0; i <= static_cast<int>( RelActCalcAuto::FwhmForm::NotApplicable ); ++i )
    {
      RelActCalcAuto::FwhmForm f = static_cast<RelActCalcAuto::FwhmForm>( i );
      m_opt_fwhm_form->addItem( RelActCalcAuto::to_str( f ) );
      if( f == config.fwhm_form )
        m_opt_fwhm_form->setCurrentIndex( i );
    }
    m_opt_fwhm_form->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    add_form_row( WString::tr("fpn-opt-fwhm-form"), fwhm_form.release(), WString::tr("fpn-opt-tt-fwhm-form") );
  }

  {
    auto rel_eff_type = std::make_unique<WComboBox>();
    m_opt_rel_eff_type = rel_eff_type.get();
    for( int i = 0; i <= static_cast<int>( RelActCalc::RelEffEqnForm::FramPhysicalModel ); ++i )
    {
      RelActCalc::RelEffEqnForm f = static_cast<RelActCalc::RelEffEqnForm>( i );
      m_opt_rel_eff_type->addItem( RelActCalc::to_str( f ) );
      if( f == config.rel_eff_eqn_type )
        m_opt_rel_eff_type->setCurrentIndex( i );
    }
    m_opt_rel_eff_type->changed().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );
    m_opt_rel_eff_type->changed().connect( this, &FitPeaksAdvancedWidget::onRelEffTypeChanged );

    WContainerWidget *rel_eff_type_row = m_options_div->addNew<WContainerWidget>();
    rel_eff_type_row->addStyleClass( "fpn-option-row" );
    WLabel *rel_eff_type_lbl = rel_eff_type_row->addNew<WLabel>( WString::tr("fpn-opt-rel-eff-eqn-type") );
    rel_eff_type_lbl->addStyleClass( "fpn-option-label" );
    rel_eff_type_lbl->setBuddy( m_opt_rel_eff_type );
    WContainerWidget *rel_eff_type_inp_div = rel_eff_type_row->addNew<WContainerWidget>();
    rel_eff_type_inp_div->addStyleClass( "fpn-option-input" );
    rel_eff_type_inp_div->addWidget( std::move(rel_eff_type) );
    if( !WString::tr("fpn-opt-tt-rel-eff-eqn-type").empty() )
      HelpSystem::attachToolTipOn( {rel_eff_type_lbl, m_opt_rel_eff_type}, WString::tr("fpn-opt-tt-rel-eff-eqn-type"), show_tool_tips );

    // Hide relative efficiency type when fitting only background
    if( fitting_only_background )
      rel_eff_type_row->setHidden( true );
  }

  {
    auto order_spin = std::make_unique<NativeFloatSpinBox>();
    m_opt_rel_eff_order = order_spin.get();
    order_spin->setWidth( WLength( 4, WLength::Unit::FontEm ) );
    order_spin->setSpinnerHidden( true );
    order_spin->setValue( static_cast<float>( config.rel_eff_eqn_order ) );
    order_spin->setSingleStep( 1.f );
    order_spin->setRange( 0.f, 10.f );
    order_spin->setFormatString( "%.0f" );
    order_spin->valueChanged().connect( this, &FitPeaksAdvancedWidget::scheduleOptionsUpdate );

    m_rel_eff_order_row = m_options_div->addNew<WContainerWidget>();
    m_rel_eff_order_row->addStyleClass( "fpn-option-row" );
    WLabel *order_lbl = m_rel_eff_order_row->addNew<WLabel>( WString::tr("fpn-opt-rel-eff-eqn-order") );
    order_lbl->addStyleClass( "fpn-option-label" );
    order_lbl->setBuddy( m_opt_rel_eff_order );
    WContainerWidget *order_inp_div = m_rel_eff_order_row->addNew<WContainerWidget>();
    order_inp_div->addStyleClass( "fpn-option-input" );
    order_inp_div->addWidget( std::move(order_spin) );
    HelpSystem::attachToolTipOn( {order_lbl, m_opt_rel_eff_order}, WString::tr("fpn-opt-tt-rel-eff-eqn-order"), show_tool_tips );
  }

  // Hide relative efficiency order row when fitting only background or when using physical model
  const bool hide_order = fitting_only_background
                          || ( config.rel_eff_eqn_type == RelActCalc::RelEffEqnForm::FramPhysicalModel );
  m_rel_eff_order_row->setHidden( hide_order );
}

void FitPeaksAdvancedWidget::syncConfigFromOptions()
{
}

FitPeaksForNuclides::PeakFitForNuclideConfig FitPeaksAdvancedWidget::currentConfig() const
{
  // The type the fit will use: the prefs resolved when this widget was made (`m_peak_fit_prefs`).
  const PeakFitUtils::CoarseResolutionType det_type
                               = PeakFitUtils::effective_det_type( m_peak_fit_prefs, m_fg_copy, nullptr );
  FitPeaksForNuclides::PeakFitForNuclideConfig config
    = FitPeaksForNuclides::PeakFitForNuclideConfig::default_config( det_type );

  // The fitted-peak (area/uncertainty) thresholds split from these fields follow their control in
  //  proportion to the defaults.
  if( m_opt_roi_sig_z && (config.roi_significance_z > 0.0) )
  {
    const double scale = m_opt_roi_sig_z->value() / config.roi_significance_z;
    config.found_peak_min_z *= scale;
    config.observable_split_min_z *= scale;
    config.roi_significance_z = m_opt_roi_sig_z->value();
  }
  if( m_opt_obs_initial_sig )
    config.observable_peak_initial_significance_threshold = m_opt_obs_initial_sig->value();
  if( m_opt_obs_final_sig && (config.observable_peak_final_significance_threshold > 0.0) )
  {
    const double scale = m_opt_obs_final_sig->value() / config.observable_peak_final_significance_threshold;
    config.observable_refit_min_z *= scale;
    config.observable_peak_final_significance_threshold = m_opt_obs_final_sig->value();
  }
  if( m_opt_skew_type )
    config.skew_type = static_cast<PeakDef::SkewType>( m_opt_skew_type->currentIndex() );
  if( m_opt_fwhm_form )
    config.fwhm_form = static_cast<RelActCalcAuto::FwhmForm>( m_opt_fwhm_form->currentIndex() );
  if( m_opt_rel_eff_type )
    config.rel_eff_eqn_type = static_cast<RelActCalc::RelEffEqnForm>( m_opt_rel_eff_type->currentIndex() );
  if( m_opt_rel_eff_order )
    config.rel_eff_eqn_order = static_cast<size_t>( m_opt_rel_eff_order->value() );
  if( m_opt_fit_method )
    config.use_scene_fit = FitPeaksForNuclidesGui::use_scene_fit(
                static_cast<FitPeaksForNuclidesGui::FitMethod>( m_opt_fit_method->currentIndex() ), det_type );
  return config;
}

Wt::WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> FitPeaksAdvancedWidget::currentOptions() const
{
  WFlags<FitPeaksForNuclides::FitSrcPeaksOptions> opts = m_base_options;
  if( m_opt_dont_use_rois && m_opt_dont_use_rois->isChecked() )
    opts |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotUseExistingRois;
  if( m_opt_existing_as_free && m_opt_existing_as_free->isChecked() )
    opts |= FitPeaksForNuclides::FitSrcPeaksOptions::ExistingPeaksAsFreePeak;
  if( m_opt_dont_vary_energy_cal && m_opt_dont_vary_energy_cal->isChecked() )
    opts |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotVaryEnergyCal;
  if( m_opt_dont_refine_energy_cal && m_opt_dont_refine_energy_cal->isChecked() && !m_opt_dont_refine_energy_cal->isDisabled() )
    opts |= FitPeaksForNuclides::FitSrcPeaksOptions::DoNotRefineEnergyCal;
  if( m_opt_fit_bkgnd_peaks && m_opt_fit_bkgnd_peaks->isChecked() )
    opts |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaks;
  // if( m_opt_fit_bkgnd_dont_use && m_opt_fit_bkgnd_dont_use->isChecked() )
  //   opts |= FitPeaksForNuclides::FitSrcPeaksOptions::FitNormBkgrndPeaksDontUse;
  return opts;
}

void FitPeaksAdvancedWidget::scheduleOptionsUpdate()
{
  m_render_flags |= UpdateCalculations;
  scheduleRender();
}

void FitPeaksAdvancedWidget::onDontUseRoisChanged()
{
  if( m_opt_dont_use_rois && m_opt_dont_use_rois->isChecked() && m_opt_existing_as_free )
    m_opt_existing_as_free->setChecked( false );
  scheduleOptionsUpdate();
}

void FitPeaksAdvancedWidget::onExistingAsFreeChanged()
{
  if( m_opt_existing_as_free && m_opt_existing_as_free->isChecked() && m_opt_dont_use_rois )
    m_opt_dont_use_rois->setChecked( false );
  scheduleOptionsUpdate();
}

void FitPeaksAdvancedWidget::onDontVaryEnergyCalChanged()
{
  if( m_opt_dont_refine_energy_cal )
    m_opt_dont_refine_energy_cal->setDisabled( m_opt_dont_vary_energy_cal && m_opt_dont_vary_energy_cal->isChecked() );
}

void FitPeaksAdvancedWidget::onRelEffTypeChanged()
{
  const bool is_physical = ( m_opt_rel_eff_type && m_opt_rel_eff_type->currentIndex()
                             == static_cast<int>( RelActCalc::RelEffEqnForm::FramPhysicalModel ) );
  if( m_rel_eff_order_row )
    m_rel_eff_order_row->setHidden( is_physical );
}


void FitPeaksAdvancedWidget::handlePeakFitDetPrefsChanged()
{
  if( !m_opt_use_fixed_skew )
    return;

  InterSpec *viewer = InterSpec::instance();
  std::shared_ptr<SpecMeas> meas = viewer
    ? viewer->measurment( SpecUtils::SpectrumType::Foreground ) : nullptr;
  std::shared_ptr<const PeakFitDetPrefs> prefs = meas ? meas->peakFitDetPrefs() : nullptr;

  bool has_fixed = false;
  if( prefs && (prefs->m_peak_skew_type != PeakDef::SkewType::NoSkew)
     && !prefs->m_roi_independent_skew )
  {
    const size_t n = PeakDef::num_skew_parameters( prefs->m_peak_skew_type );
    for( size_t i = 0; i < n; ++i )
    {
      if( prefs->m_lower_energy_skew[i].has_value() )
      {
        has_fixed = true;
        break;
      }
    }
  }//if( prefs with skew and not roi-independent )

  // m_opt_use_fixed_skew is nested inside the row's .fpn-option-input wrapper (added by
  // add_checkbox_row), so its parent is that wrapper; the option row is one level up.  Hide
  // the whole row, otherwise the "Fixed skew" label is left orphaned with no visible input.
  Wt::WWidget *inp = m_opt_use_fixed_skew->parent();
  Wt::WWidget *row = inp ? inp->parent() : nullptr;
  if( row )
    row->setHidden( !has_fixed );
}//void FitPeaksAdvancedWidget::handlePeakFitDetPrefsChanged()
