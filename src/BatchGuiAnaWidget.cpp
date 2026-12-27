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
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <stdexcept>
#include <functional>
#include <cassert>
#include <chrono>

#include <boost/bind.hpp>
#include <boost/function.hpp>

#include <Wt/WText.h>
#include <Wt/WMenu.h>
#include <Wt/Utils.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WServer.h>
#include <Wt/WSpinBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WResource.h>
#include <Wt/WSvgImage.h>
#include <Wt/WIOService.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/Core/observing_ptr.hpp>
#include <Wt/Http/Request.h>
#include <Wt/Http/Response.h>
#include <Wt/WStackedWidget.h>
#include <Wt/WFileDropWidget.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WRegExpValidator.h>

#include <nlohmann/json.hpp>

#include "external_libs/SpecUtils/3rdparty/inja/inja.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/WidgetUtils.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/BatchPeak.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/BatchInfoLog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/BatchActivity.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/BatchGuiAnaWidget.h"
#include "InterSpec/DirectorySelector.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/FileDragUploadResource.h"

#if( USE_REL_ACT_TOOL )
#include "rapidxml/rapidxml.hpp"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/RelActCalcAuto.h"
#include "InterSpec/BatchRelActAuto.h"
#include "InterSpec/RelActAutoReport.h"
#endif
#include "InterSpec/ColorTheme.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/InjaLogDialog.h"
#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/BatchGuiInputFile.h"

#if ( USE_REL_ACT_TOOL )
#include "InterSpec/RelActCalc.h"
#endif

#include "rapidxml/rapidxml.hpp"

using namespace Wt;
using namespace std;

namespace
{
  /** Select `item` when the click landed on the item's `<li>` but outside its `<a>`.
   `WMenu::select()` emits `triggered()`/`itemSelected()` itself when the index changes, and nothing
   when it does not - so no explicit emit here (that would double-fire on an anchor click).
   */
  void right_select_item( WMenu *menu, WMenuItem *item )
  {
    menu->select( item );
  }
  
  // This is a duplicate of `ExportSpecFileTool::maxRecordsInCurrentSaveType(...)`.
  uint16_t max_records_in_save_type( const SpecUtils::SaveSpectrumAsType save_format, std::shared_ptr<const SpecMeas> spec )
  {
    switch( save_format )
    {
        // Spectrum file types that can have many spectra in them
      case SpecUtils::SaveSpectrumAsType::Txt:
      case SpecUtils::SaveSpectrumAsType::Csv:
      case SpecUtils::SaveSpectrumAsType::Pcf:
      case SpecUtils::SaveSpectrumAsType::Asc:
      case SpecUtils::SaveSpectrumAsType::N42_2006:
      case SpecUtils::SaveSpectrumAsType::N42_2012:
      case SpecUtils::SaveSpectrumAsType::ExploraniumGr130v0:
      case SpecUtils::SaveSpectrumAsType::ExploraniumGr135v2:
        return std::numeric_limits<uint16_t>::max();
        
#if( USE_QR_CODES )
        // Spectrum file types that can have two spectra in them (foreground + background)
      case SpecUtils::SaveSpectrumAsType::Uri:
        return (spec && (spec->num_gamma_channels() < 2075)) ? 2 : 1;
#endif
        
#if( SpecUtils_ENABLE_D3_CHART )
      case SpecUtils::SaveSpectrumAsType::HtmlD3:
        return 2;
#endif
        
        // Spectrum file types that can have a single spectra in them
      case SpecUtils::SaveSpectrumAsType::Chn:
      case SpecUtils::SaveSpectrumAsType::SpcBinaryInt:
      case SpecUtils::SaveSpectrumAsType::SpcBinaryFloat:
      case SpecUtils::SaveSpectrumAsType::SpcAscii:
      case SpecUtils::SaveSpectrumAsType::SpeIaea:
      case SpecUtils::SaveSpectrumAsType::Cnf:
      case SpecUtils::SaveSpectrumAsType::Tka:
        return 1;
        
#if( SpecUtils_INJA_TEMPLATES )
      case SpecUtils::SaveSpectrumAsType::Template:
        assert( 0 );
        break;
#endif
        
      case SpecUtils::SaveSpectrumAsType::NumTypes:
        assert( 0 );
        break;
    }//switch( save_format )
    
    assert( 0 );
    
    return 0;
  }//max_records_in_save_type(...)

// BatchReportResource class moved to InjaLogDialog.cpp

  void show_batch_analysis_error( const std::string &error_msg )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr( "bgw-error-analysis-title" ),
                                              WString::tr( "bgw-error-analysis-msg" ).arg( error_msg ) );
    dialog->addStyleClass( "BatchAnalysisErrorDialog" );
    dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
  }


  /** The message, to show as plain text, for a detector or configuration file that can not be used; `path` is where its upload
   was kept, which may be in `error`, but does not mean anything to the user. */
  WString file_not_used_msg( const std::string &display_name, const std::string &path, std::string error )
  {
    SpecUtils::ireplace_all( error, path.c_str(), display_name.c_str() );
    return WString::tr( "bgw-file-not-used" ).arg( WString::fromUTF8( display_name ) ).arg( WString::fromUTF8( error ) );
  }//file_not_used_msg(...)


  /** Tells the user what could not be used of the files they gave; does nothing if there are no messages. */
  void show_file_warnings( const std::vector<WString> &messages )
  {
    if( messages.empty() )
      return;

    SimpleDialog *dialog = SimpleDialog::make( WString::tr( "bgw-warning-title" ) );
    dialog->addStyleClass( "BatchAnalysisWarningDialog" );
    for( const WString &msg : messages )
      dialog->contents()->addNew<WText>( msg, TextFormat::Plain )->setInline( false );
    dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
  }//show_file_warnings(...)

}// namespace



BatchGuiAnaWidget::BatchGuiAnaWidget()
  : Wt::WContainerWidget(),
  m_canDoAnalysis()
{
  addStyleClass( "BatchGuiAnaWidget" );

  WApplication *app = WApplication::instance();
  InterSpec *interspec = InterSpec::instance();

  app->useStyleSheet( "InterSpec_resources/BatchGuiAnaWidget.css" );
  app->require( "InterSpec_resources/BatchGuiWidget.js" ); //Should already be loaded, but JIC
  interspec->useMessageResourceBundle( "BatchGuiAnaWidget" );
}

void BatchGuiAnaWidget::setMultiSampleHandling( const BatchSampleSelect::MultiSampleHandling )
{
  // No-op; analysis types the option applies to override this.
}


void BatchGuiPeakFitWidget::setMultiSampleHandling( const BatchSampleSelect::MultiSampleHandling handling )
{
  if( !m_multi_sample_handling )
    return;

  int index = 0;
  switch( handling )
  {
    case BatchSampleSelect::MultiSampleHandling::Auto:                 index = 0; break;
    case BatchSampleSelect::MultiSampleHandling::EachSampleSeparately: index = 1; break;
    case BatchSampleSelect::MultiSampleHandling::SumAllSamples:        index = 2; break;
  }//switch( handling )

  m_multi_sample_handling->setCurrentIndex( index );
  optionsChanged();
}//void BatchGuiPeakFitWidget::setMultiSampleHandling(...)


Wt::Signal<bool,Wt::WString> &BatchGuiAnaWidget::canDoAnalysisSignal()
{
  return m_canDoAnalysis;
}

const std::vector<std::pair<const char *,double>> BatchGuiPeakFitWidget::sm_mda_confidence_levels{
  { "95%", 0.95 },
  { "99%", 0.99 },
  // Plain percentages rather than a sigma claim: these are the central-normal probabilities for
  //  1-5 sigma, but they are applied as ONE-SIDED confidence levels, so a "1 sigma" label would
  //  describe a bound this is not.  Values unchanged.
  { "68.27%", 0.682689492137086 },
  { "95.45%", 0.954499736103642 },
  { "99.73%", 0.997300203936740 },
  { "99.9937%", 0.999936657516334 },
  { "99.999943%", 0.999999426696856 }
};


BatchGuiPeakFitWidget::BatchGuiPeakFitWidget() : BatchGuiAnaWidget()
{
  addStyleClass( "BatchGuiPeakFitWidget" );

  m_exemplar_input = addNew<GroupBox>( WString::tr( "bgw-exemplar-grp-title" ) );
  m_exemplar_input->addStyleClass( "ExemplarToUseOpt" );
  m_use_current_foreground = m_exemplar_input->addNew<WCheckBox>( WString::tr( "bgw-exemplar-use-current-fore" ) );
  m_use_current_foreground->addStyleClass( "CbNoLineBreak" );
  m_exemplar_file_drop = m_exemplar_input->addNew<WContainerWidget>();
  m_exemplar_file_drop->addStyleClass( "ExemplarFileDrop" );
  const bool have_fore = !!InterSpec::instance()->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  m_use_current_foreground->setChecked( have_fore );
  m_exemplar_file_drop->setHidden( have_fore );
  m_use_current_foreground->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_use_current_foreground->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_exemplar_file_resource = m_exemplar_file_drop->addChild( std::make_unique<FileDragUploadResource>() );
  m_exemplar_file_drop->doJavaScript( "BatchInputDropUploadSetup(" + m_exemplar_file_drop->jsRef() +
                                      ", "
                                      " '" +
                                      m_exemplar_file_resource->url() + "');" );
  doJavaScript( "setupOnDragEnterDom(['" + m_exemplar_file_drop->id() + "']);" );
  m_exemplar_file_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ exemplarUploaded( a, b ); } );


  const bool have_back = !!InterSpec::instance()->displayedHistogram( SpecUtils::SpectrumType::Background );
  m_background_input = addNew<GroupBox>( WString::tr( "bgw-back-grp-title" ) );
  m_background_input->addStyleClass( "ExemplarToUseOpt" );

  m_use_current_background = m_background_input->addNew<WCheckBox>( WString::tr( "bgw-back-use-current" ) );
  m_use_current_background->addStyleClass( "CbNoLineBreak" );
  m_use_current_background->setChecked( have_back );
  m_use_current_background->setHidden( !have_back );
  m_use_current_background->checked().connect( this, &BatchGuiPeakFitWidget::useCurrentBackgroundChanged );
  m_use_current_background->unChecked().connect( this, &BatchGuiPeakFitWidget::useCurrentBackgroundChanged );

  m_no_background = m_background_input->addNew<WCheckBox>( WString::tr( "bgw-back-none" ) );
  m_no_background->addStyleClass( "CbNoLineBreak" );
  m_no_background->setChecked( !have_back );
  m_no_background->checked().connect( this, &BatchGuiPeakFitWidget::useNoBackgroundChanged );
  m_no_background->unChecked().connect( this, &BatchGuiPeakFitWidget::useNoBackgroundChanged );

  m_background_file_drop = m_background_input->addNew<WContainerWidget>();
  m_background_file_drop->addStyleClass( "ExemplarFileDrop" );
  m_background_file_drop->setHidden( true );

  m_background_file_resource = m_background_file_drop->addChild( std::make_unique<FileDragUploadResource>() );
  m_background_file_drop->doJavaScript( "BatchInputDropUploadSetup(" + m_background_file_drop->jsRef() +
                                        ", "
                                        " '" +
                                        m_background_file_resource->url() + "');" );
  doJavaScript( "setupOnDragEnterDom(['" + m_background_file_drop->id() + "']);" );
  m_background_file_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ backgroundUploaded( a, b ); } );


  m_peak_options_container = addNew<Wt::WContainerWidget>();
  m_peak_options_container->addStyleClass( "PeakFitOptionsContainer" );


  WContainerWidget *boolOptions = m_peak_options_container->addNew<Wt::WContainerWidget>();
  boolOptions->addStyleClass( "PeakFitBoolOptionsContainer" );

  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", InterSpec::instance() );

  // Create checkbox options
  m_fit_all_peaks = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-fit-all-peaks" ) );
  m_fit_all_peaks->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_fit_all_peaks, WString::tr( "bgw-fit-all-peaks-tt" ), showToolTips );

  m_refit_energy_cal = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-refit-energy-cal" ) );
  m_refit_energy_cal->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_refit_energy_cal, WString::tr( "bgw-refit-energy-cal-tt" ), showToolTips );

  m_use_exemplar_energy_cal = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-use-exemplar-energy-cal" ) );
  m_use_exemplar_energy_cal->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn(
    m_use_exemplar_energy_cal, WString::tr( "bgw-use-exemplar-energy-cal-tt" ), showToolTips );

  m_write_n42_with_results = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-write-n42-with-results" ) );
  m_write_n42_with_results->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_write_n42_with_results, WString::tr( "bgw-write-n42-with-results-tt" ), showToolTips );
  m_write_n42_with_results->setChecked( true );

  m_show_nonfit_peaks = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-show-nonfit-peaks" ) );
  m_show_nonfit_peaks->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_show_nonfit_peaks, WString::tr( "bgw-show-nonfit-peaks-tt" ), showToolTips );

  m_overwrite_output_files = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-overwrite-output-files" ) );
  m_overwrite_output_files->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_overwrite_output_files, WString::tr( "bgw-overwrite-output-files-tt" ), showToolTips );

  m_create_json_output = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-create-json-output" ) );
  m_create_json_output->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_create_json_output, WString::tr( "bgw-create-json-output-tt" ), showToolTips );

  m_concatenate_to_n42 = boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-concatenate-to-n42" ) );
  m_concatenate_to_n42->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_concatenate_to_n42, WString::tr( "bgw-concatenate-to-n42-tt" ), showToolTips );

  m_use_existing_background_peaks =
    boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-use-existing-background-peaks" ) );
  m_use_existing_background_peaks->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn(
    m_use_existing_background_peaks, WString::tr( "bgw-use-existing-background-peaks-tt" ), showToolTips );

  m_use_exemplar_energy_cal_for_background =
    boolOptions->addNew<Wt::WCheckBox>( WString::tr( "bgw-use-exemplar-energy-cal-for-background" ) );
  m_use_exemplar_energy_cal_for_background->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_use_exemplar_energy_cal_for_background,
                               WString::tr( "bgw-use-exemplar-energy-cal-for-background-tt" ),
                               showToolTips );

  // Create threshold options with labels
  WContainerWidget *float_options = m_peak_options_container->addNew<Wt::WContainerWidget>();
  float_options->addStyleClass( "PeakFitFloatOptionsContainer" );

  m_peak_stat_threshold_container = float_options->addNew<Wt::WContainerWidget>();
  m_peak_stat_threshold_container->addStyleClass( "ThresholdOptionContainer" );

  m_peak_stat_threshold_label =
    m_peak_stat_threshold_container->addNew<Wt::WLabel>( WString::tr( "bgw-peak-stat-threshold-label" ) );
  m_peak_stat_threshold_label->setWordWrap( false );
  m_peak_stat_threshold = m_peak_stat_threshold_container->addNew<NativeFloatSpinBox>();
  m_peak_stat_threshold_label->setBuddy( m_peak_stat_threshold );
  m_peak_stat_threshold->setValue( 2.0f );// Default value from command line
  m_peak_stat_threshold->setRange( 0.0f, 10.0f );
  m_peak_stat_threshold->setSpinnerHidden( true );
  m_peak_stat_threshold->setWidth( 40 );
  HelpSystem::attachToolTipOn( m_peak_stat_threshold, WString::tr( "bgw-peak-stat-threshold-tt" ), showToolTips );

  m_peak_hypothesis_threshold_container = float_options->addNew<Wt::WContainerWidget>();
  m_peak_hypothesis_threshold_container->addStyleClass( "ThresholdOptionContainer" );

  m_peak_hypothesis_threshold_label =
    m_peak_hypothesis_threshold_container->addNew<Wt::WLabel>( WString::tr( "bgw-peak-hypothesis-threshold-label" ) );
  m_peak_hypothesis_threshold_label->setWordWrap( false );
  m_peak_hypothesis_threshold = m_peak_hypothesis_threshold_container->addNew<NativeFloatSpinBox>();
  m_peak_hypothesis_threshold_label->setBuddy( m_peak_hypothesis_threshold );
  m_peak_hypothesis_threshold->setValue( 1.0f );// Default value from command line
  m_peak_hypothesis_threshold->setRange( 0.0f, 10.0f );
  m_peak_hypothesis_threshold->setSpinnerHidden( true );
  m_peak_hypothesis_threshold->setWidth( 40 );
  HelpSystem::attachToolTipOn(
    m_peak_hypothesis_threshold, WString::tr( "bgw-peak-hypothesis-threshold-tt" ), showToolTips );

  m_multi_sample_container = float_options->addNew<Wt::WContainerWidget>();
  m_multi_sample_container->addStyleClass( "ThresholdOptionContainer" );

  m_multi_sample_label = m_multi_sample_container->addNew<Wt::WLabel>( WString::tr( "bgw-multi-sample-label" ) );
  m_multi_sample_label->setWordWrap( false );
  m_multi_sample_handling = m_multi_sample_container->addNew<Wt::WComboBox>();
  m_multi_sample_label->setBuddy( m_multi_sample_handling );
  m_multi_sample_handling->addItem( WString::tr( "bgw-multi-sample-auto" ) );
  m_multi_sample_handling->addItem( WString::tr( "bgw-multi-sample-each" ) );
  m_multi_sample_handling->addItem( WString::tr( "bgw-multi-sample-sum" ) );
  m_multi_sample_handling->setCurrentIndex( 0 );
  m_multi_sample_handling->activated().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  HelpSystem::attachToolTipOn( m_multi_sample_handling, WString::tr( "bgw-multi-sample-tt" ), showToolTips );

  // Detection limit ("MDA") options, for the exemplar peaks that couldnt be fit.
  m_mda_options_container = float_options->addNew<Wt::WContainerWidget>();
  m_mda_options_container->addStyleClass( "MdaOptionsContainer" );

  m_mda_method_container = m_mda_options_container->addNew<Wt::WContainerWidget>();
  m_mda_method_container->addStyleClass( "ThresholdOptionContainer" );
  m_mda_method_label = m_mda_method_container->addNew<Wt::WLabel>( WString::tr( "bgw-mda-method-label" ) );
  m_mda_method_label->setWordWrap( false );
  m_mda_method = m_mda_method_container->addNew<Wt::WComboBox>();
  m_mda_method_label->setBuddy( m_mda_method );
  m_mda_method->addItem( WString::tr( "bgw-mda-method-none" ) );
  m_mda_method->addItem( WString::tr( "bgw-mda-method-currie" ) );
  m_mda_method->addItem( WString::tr( "bgw-mda-method-currie-decon" ) );
  m_mda_method->setCurrentIndex( 1 );  // Default to Currie, same as command line
  m_mda_method->activated().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  HelpSystem::attachToolTipOn( m_mda_method, WString::tr( "bgw-mda-method-tt" ), showToolTips );

  m_mda_confidence_level_container = m_mda_options_container->addNew<Wt::WContainerWidget>();
  m_mda_confidence_level_container->addStyleClass( "ThresholdOptionContainer" );
  m_mda_confidence_level_label = m_mda_confidence_level_container->addNew<Wt::WLabel>( WString::tr( "bgw-mda-cl-label" ) );
  m_mda_confidence_level_label->setWordWrap( false );
  m_mda_confidence_level = m_mda_confidence_level_container->addNew<Wt::WComboBox>();
  m_mda_confidence_level_label->setBuddy( m_mda_confidence_level );
  for( int i = 0; i < static_cast<int>(sm_mda_confidence_levels.size()); ++i )
    m_mda_confidence_level->addItem( WString::fromUTF8( sm_mda_confidence_levels[i].first ) );
  m_mda_confidence_level->setCurrentIndex( 0 );  // Default to 95%, same as command line
  m_mda_confidence_level->activated().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  HelpSystem::attachToolTipOn( m_mda_confidence_level, WString::tr( "bgw-mda-cl-tt" ), showToolTips );

  m_mda_side_channels_container = m_mda_options_container->addNew<Wt::WContainerWidget>();
  m_mda_side_channels_container->addStyleClass( "ThresholdOptionContainer" );
  m_mda_side_channels_label = m_mda_side_channels_container->addNew<Wt::WLabel>( WString::tr( "bgw-mda-side-channels-label" ) );
  m_mda_side_channels_label->setWordWrap( false );
  m_mda_side_channels = m_mda_side_channels_container->addNew<Wt::WSpinBox>();
  m_mda_side_channels_label->setBuddy( m_mda_side_channels );
  m_mda_side_channels->setRange( 1, 64 );
  m_mda_side_channels->setValue( 4 );  // Default value from command line
  m_mda_side_channels->setWidth( 45 );
  m_mda_side_channels->changed().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  HelpSystem::attachToolTipOn( m_mda_side_channels, WString::tr( "bgw-mda-side-channels-tt" ), showToolTips );

#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
  m_mda_roi_num_fwhm_container = m_mda_options_container->addNew<Wt::WContainerWidget>();
  m_mda_roi_num_fwhm_container->addStyleClass( "ThresholdOptionContainer" );
  m_mda_roi_num_fwhm_label = m_mda_roi_num_fwhm_container->addNew<Wt::WLabel>( WString::tr( "bgw-mda-roi-num-fwhm-label" ) );
  m_mda_roi_num_fwhm_label->setWordWrap( false );
  m_mda_roi_num_fwhm = m_mda_roi_num_fwhm_container->addNew<NativeFloatSpinBox>();
  m_mda_roi_num_fwhm_label->setBuddy( m_mda_roi_num_fwhm );
  m_mda_roi_num_fwhm->setValue( 2.5f );  // Default value from command line
  m_mda_roi_num_fwhm->setRange( 0.5f, 10.0f );
  m_mda_roi_num_fwhm->setSpinnerHidden( true );
  m_mda_roi_num_fwhm->setWidth( 40 );
  m_mda_roi_num_fwhm->valueChanged().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  HelpSystem::attachToolTipOn( m_mda_roi_num_fwhm, WString::tr( "bgw-mda-roi-num-fwhm-tt" ), showToolTips );
#endif //ALLOW_SPECIFY_MDA_ROI_WIDTH


  m_reports_container = addNew<GroupBox>( WString::tr( "bgw-reports-grp-title" ) );
  m_reports_container->addStyleClass( "ReportsContainer" );
  m_html_report = m_reports_container->addNew<Wt::WCheckBox>( WString::tr( "bgw-reports-write-html" ) );
  m_html_report->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_html_report, WString::tr( "bgw-reports-write-html-tooltip" ), showToolTips );
  m_html_report->setChecked( true );

  m_create_csv_output = m_reports_container->addNew<Wt::WCheckBox>( WString::tr( "bgw-create-csv-output" ) );
  m_create_csv_output->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn( m_create_csv_output, WString::tr( "bgw-create-csv-output-tt" ), showToolTips );
  m_create_csv_output->setChecked( true );// Default to true as per command line


  Wt::WContainerWidget *custom_rpt_per_file_opts = m_reports_container->addNew<Wt::WContainerWidget>();
  custom_rpt_per_file_opts->addStyleClass( "CustomReportOptions" );
  m_per_file_custom_report =
    custom_rpt_per_file_opts->addNew<Wt::WCheckBox>( WString::tr( "bgw-reports-write-custom-per-file" ) );
  m_per_file_custom_report->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn(
    m_per_file_custom_report, WString::tr( "bgw-reports-write-custom-per-file-tooltip" ), showToolTips );
  m_per_file_custom_report->setChecked( false );
  m_per_file_custom_report->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_per_file_custom_report->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_per_file_custom_report_container = custom_rpt_per_file_opts->addNew<Wt::WContainerWidget>();
  m_per_file_custom_report_container->addStyleClass( "CustomReportUploader EmptyReportUpload" );

  m_per_file_custom_report_resource = m_per_file_custom_report_container->addChild( std::make_unique<FileDragUploadResource>() );
  m_per_file_custom_report_container->doJavaScript( "BatchInputDropUploadSetup(" +
                                                    m_per_file_custom_report_container->jsRef() +
                                                    ", "
                                                    " '" +
                                                    m_per_file_custom_report_resource->url() + "');" );

  m_per_file_custom_report_container->doJavaScript( "setupOnDragEnterDom(['" +
                                                    m_per_file_custom_report_container->id() + "']);" );
  m_per_file_custom_report_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ perFileCustomReportUploaded( a, b ); } );
  m_per_file_custom_report_container->hide();

  m_per_file_saved_templates = custom_rpt_per_file_opts->addNew<Wt::WComboBox>();
  m_per_file_saved_templates->addStyleClass( "SavedReportTemplates" );
  m_per_file_saved_templates->activated().connect( this, [this]( int ){ addSavedTemplate( false ); } );
  m_per_file_saved_templates->hide();

  // Group summary custom report elements together
  Wt::WContainerWidget *custom_rpt_summary_opts = m_reports_container->addNew<Wt::WContainerWidget>();
  custom_rpt_summary_opts->addStyleClass( "CustomReportOptions" );

  m_summary_custom_report =
    custom_rpt_summary_opts->addNew<Wt::WCheckBox>( WString::tr( "bgw-reports-write-custom-summary" ) );
  m_summary_custom_report->addStyleClass( "CbNoLineBreak" );
  HelpSystem::attachToolTipOn(
    m_summary_custom_report, WString::tr( "bgw-reports-write-custom-summary-tooltip" ), showToolTips );
  m_summary_custom_report->setChecked( false );
  m_summary_custom_report->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_summary_custom_report->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_summary_custom_report_container = custom_rpt_summary_opts->addNew<Wt::WContainerWidget>();
  m_summary_custom_report_container->addStyleClass( "CustomReportUploader EmptyReportUpload" );

  m_summary_custom_report_resource = m_summary_custom_report_container->addChild( std::make_unique<FileDragUploadResource>() );
  m_summary_custom_report_container->doJavaScript( "BatchInputDropUploadSetup(" +
                                                   m_summary_custom_report_container->jsRef() +
                                                   ", "
                                                   " '" +
                                                   m_summary_custom_report_resource->url() + "');" );

  m_summary_custom_report_container->doJavaScript( "setupOnDragEnterDom(['" + m_summary_custom_report_container->id() +
                                                   "']);" );
  m_summary_custom_report_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ summaryCustomReportUploaded( a, b ); } );
  m_summary_custom_report_container->hide();

  m_summary_saved_templates = custom_rpt_summary_opts->addNew<Wt::WComboBox>();
  m_summary_saved_templates->addStyleClass( "SavedReportTemplates" );
  m_summary_saved_templates->activated().connect( this, [this]( int ){ addSavedTemplate( true ); } );
  m_summary_saved_templates->hide();

  refreshSavedTemplates();
  InterSpec * const viewer = InterSpec::instance();
  if( viewer )
    viewer->userLibraryChanged().connect( this, &BatchGuiPeakFitWidget::refreshSavedTemplates );

  // Connect signals to update analysis capability
  m_fit_all_peaks->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_fit_all_peaks->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_refit_energy_cal->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_refit_energy_cal->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_use_exemplar_energy_cal->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_use_exemplar_energy_cal->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_write_n42_with_results->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_write_n42_with_results->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_show_nonfit_peaks->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_show_nonfit_peaks->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_overwrite_output_files->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_overwrite_output_files->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_create_csv_output->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_create_csv_output->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_create_json_output->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_create_json_output->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_use_existing_background_peaks->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_use_existing_background_peaks->unChecked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_use_exemplar_energy_cal_for_background->checked().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_use_exemplar_energy_cal_for_background->changed().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_peak_stat_threshold->valueChanged().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_peak_stat_threshold->valueChanged().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  m_peak_hypothesis_threshold->valueChanged().connect( this, &BatchGuiPeakFitWidget::optionsChanged );
  m_peak_hypothesis_threshold->valueChanged().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  optionsChanged();
}// BatchGuiPeakFitWidget constructor

BatchGuiPeakFitWidget::~BatchGuiPeakFitWidget()
{
  wApp->doJavaScript( "removeOnDragEnterDom(['" + m_background_file_drop->id() + "']);" );
  wApp->doJavaScript( "removeOnDragEnterDom(['" + m_exemplar_file_drop->id() + "']);" );
  wApp->doJavaScript( "removeOnDragEnterDom(['" + m_per_file_custom_report_container->id() + "']);" );
  wApp->doJavaScript( "removeOnDragEnterDom(['" + m_summary_custom_report_container->id() + "']);" );
}

void BatchGuiPeakFitWidget::handleFileUpload( WContainerWidget *dropArea, FileDragUploadResource *resource )
{
  dropArea->clear();

  const vector<tuple<string, string, bool>> spooled = resource->takeSpooledFiles();
  if( spooled.empty() )
    return;

  const tuple<string, string, bool> first_file = spooled.front();

  const string &display_name = std::get<0>( first_file );
  const string &path_to_file = std::get<1>( first_file );
  const bool should_delete = std::get<2>( first_file );
  const BatchGuiInputSpectrumFile::ShowPreviewOption show_preview = BatchGuiInputSpectrumFile::ShowPreviewOption::Show;

  BatchGuiInputSpectrumFile *input =
    dropArea->addNew<BatchGuiInputSpectrumFile>( display_name, path_to_file, should_delete, show_preview );
  dropArea->removeStyleClass( "EmptyExemplarUpload" );
  input->remove_self_request().connect(
    [this]( BatchGuiInputSpectrumFile *inp ){ handle_remove_exemplar_upload( inp ); } );

  input->preview_created_signal().connect( this, &BatchGuiPeakFitWidget::optionsChanged );

  // Cleanup all uploads we wont use - dont expect this to actually happen
  for( size_t i = 1; i < spooled.size(); ++i )
  {
    if( get<2>( spooled[i] ) )
    {
      const bool success = SpecUtils::remove_file( std::get<1>( spooled[i] ) );
      if( !success )
        cerr << "exemplarUploaded: Warning, could not delete file '" << std::get<1>( spooled[i] ) << "'" << endl;
    }
  }

  optionsChanged();
}// void exemplarUploaded( std::string, std::string )

void BatchGuiPeakFitWidget::exemplarUploaded( const std::string &, const std::string & )
{
  handleFileUpload( m_exemplar_file_drop, m_exemplar_file_resource );
}

void BatchGuiPeakFitWidget::backgroundUploaded( const std::string &, const std::string & )
{
  handleFileUpload( m_background_file_drop, m_background_file_resource );
}

void BatchGuiPeakFitWidget::perFileCustomReportUploaded( const std::string &, const std::string & )
{
  const vector<tuple<string, string, bool>> spooled = m_per_file_custom_report_resource->takeSpooledFiles();

  for( const auto &file : spooled )
  {
    const string &display_name = std::get<0>( file );
    const string &path_to_file = std::get<1>( file );
    const bool should_delete = std::get<2>( file );

    BatchGuiInputFile *input =
      m_per_file_custom_report_container->addNew<BatchGuiInputFile>( display_name, path_to_file, should_delete );
    input->remove_self_request().connect(
      [this]( BatchGuiInputFile *inp ){ handle_remove_per_file_custom_report_upload( inp ); } );
  }// for( const auto &file : spooled )

  optionsChanged();
}// void perFileCustomReportUploaded( const std::string &, const std::string & )

void BatchGuiPeakFitWidget::summaryCustomReportUploaded( const std::string &, const std::string & )
{
  const vector<tuple<string, string, bool>> spooled = m_summary_custom_report_resource->takeSpooledFiles();

  for( const auto &file : spooled )
  {
    const string &display_name = std::get<0>( file );
    const string &path_to_file = std::get<1>( file );
    const bool should_delete = std::get<2>( file );

    BatchGuiInputFile *input =
      m_summary_custom_report_container->addNew<BatchGuiInputFile>( display_name, path_to_file, should_delete );
    input->remove_self_request().connect(
      [this]( BatchGuiInputFile *inp ){ handle_remove_summary_custom_report_upload( inp ); } );
  }// for( const auto &file : spooled )

  optionsChanged();
}// void summaryCustomReportUploaded( const std::string &, const std::string & )

void BatchGuiPeakFitWidget::setReportTemplateTypes( const std::string &perFileType, const std::string &summaryType )
{
  m_per_file_template_type = perFileType;
  m_summary_template_type = summaryType;
  refreshSavedTemplates();
}//setReportTemplateTypes(...)


void BatchGuiPeakFitWidget::refreshSavedTemplates()
{
  const pair<WComboBox *,vector<string> *> menus[] = {
    { m_per_file_saved_templates, &m_per_file_saved_paths },
    { m_summary_saved_templates, &m_summary_saved_paths }
  };
  const string types[] = { m_per_file_template_type, m_summary_template_type };

  for( size_t i = 0; i < 2; ++i )
  {
    WComboBox * const menu = menus[i].first;
    vector<string> &paths = *menus[i].second;
    if( !menu )
      continue;

    menu->clear();
    paths.clear();
    menu->addItem( WString::tr( "bgw-saved-template-choose" ) );
    paths.push_back( "" );

    // The user's own templates, then those from installed packages (labelled with the package).
    for( const UserLibrary::Item &item : UserLibrary::items( types[i] ) )
    {
      if( item.source.kind == UserLibrary::SourceKind::BuiltIn )
        continue;
      const WString name = WString::fromUTF8( SpecUtils::filename( item.found.path ) );
      menu->addItem( (item.source.kind == UserLibrary::SourceKind::Package)
                     ? WString::tr( "bgw-saved-template-package" ).arg( name ).arg( WString::fromUTF8( item.source.label ) )
                     : name );
      paths.push_back( item.found.path );
    }//for( loop over saved templates )
    menu->setCurrentIndex( 0 );
  }//for( per-file, then summary )

  // Not optionsChanged(): this runs from derived constructors, before their widgets exist.
  if( m_per_file_saved_templates && m_per_file_custom_report )
    m_per_file_saved_templates->setHidden( !m_per_file_custom_report->isChecked() || (m_per_file_saved_paths.size() <= 1) );
  if( m_summary_saved_templates && m_summary_custom_report )
    m_summary_saved_templates->setHidden( !m_summary_custom_report->isChecked() || (m_summary_saved_paths.size() <= 1) );
}//refreshSavedTemplates()


void BatchGuiPeakFitWidget::addSavedTemplate( const bool summary )
{
  WComboBox * const menu = summary ? m_summary_saved_templates : m_per_file_saved_templates;
  const vector<string> &paths = summary ? m_summary_saved_paths : m_per_file_saved_paths;
  WContainerWidget * const container = summary ? m_summary_custom_report_container : m_per_file_custom_report_container;
  if( !menu || !container )
    return;

  const int index = menu->currentIndex();
  menu->setCurrentIndex( 0 );
  if( (index <= 0) || (index >= static_cast<int>( paths.size() )) )
    return;

  // Already added?
  for( WWidget *child : container->children() )
  {
    const BatchGuiInputFile * const input = dynamic_cast<const BatchGuiInputFile *>( child );
    if( input && (input->path_to_file() == paths[index]) )
      return;
  }

  // The saved file itself is used (and never deleted afterwards, unlike an upload's temporary copy).
  BatchGuiInputFile *input = container->addNew<BatchGuiInputFile>( SpecUtils::filename( paths[index] ), paths[index], false );
  if( summary )
    input->remove_self_request().connect( [this]( BatchGuiInputFile *inp ){ handle_remove_summary_custom_report_upload( inp ); } );
  else
    input->remove_self_request().connect( [this]( BatchGuiInputFile *inp ){ handle_remove_per_file_custom_report_upload( inp ); } );

  optionsChanged();
}//addSavedTemplate(...)


void BatchGuiPeakFitWidget::handle_remove_per_file_custom_report_upload( BatchGuiInputFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  optionsChanged();
}

void BatchGuiPeakFitWidget::handle_remove_summary_custom_report_upload( BatchGuiInputFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  optionsChanged();
}

void BatchGuiPeakFitWidget::handle_remove_exemplar_upload( BatchGuiInputSpectrumFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  optionsChanged();
}

void BatchGuiPeakFitWidget::useCurrentBackgroundChanged()
{
  if( m_use_current_background->isChecked() )
    m_no_background->setChecked( false );

  optionsChanged();
}// void useCurrentBackgroundChanged()

void BatchGuiPeakFitWidget::useNoBackgroundChanged()
{
  if( m_no_background->isChecked() )
    m_use_current_background->setChecked( false );

  optionsChanged();
}// void useNoBackgroundChanged()

void BatchGuiPeakFitWidget::optionsChanged()
{
  const bool fit_all_peaks = m_fit_all_peaks->isChecked();
  m_refit_energy_cal->setHidden( fit_all_peaks );
  m_exemplar_input->setHidden( fit_all_peaks && !m_use_exemplar_energy_cal->isChecked() );
  // m_use_exemplar_energy_cal->setHidden( fit_all_peaks );
  m_show_nonfit_peaks->setHidden( fit_all_peaks );
  m_use_existing_background_peaks->setHidden( fit_all_peaks );
  m_use_exemplar_energy_cal_for_background->setHidden( fit_all_peaks );
  m_peak_stat_threshold_container->setHidden( fit_all_peaks );// Fit thresholds not currently implemented when fitting all peaks
  m_peak_hypothesis_threshold_container->setHidden( fit_all_peaks );// Fit thresholds not currently implemented when fitting all peaks

  // There are no exemplar peaks to miss when fitting for all peaks, so no limits to compute
  m_mda_options_container->setHidden( fit_all_peaks );
  const bool no_mda = (m_mda_method->currentIndex() == 0);
  m_mda_confidence_level_container->setHidden( no_mda );
  m_mda_side_channels_container->setHidden( no_mda );
#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
  m_mda_roi_num_fwhm_container->setHidden( no_mda );
#endif

  const bool use_current_fore = m_use_current_foreground->isChecked();
  m_exemplar_file_drop->setHidden( use_current_fore );
  if( !use_current_fore )
  {
    if( !m_exemplar_file_drop->isVisible() )
      m_exemplar_file_drop->show();

    const bool has_drop_class = m_exemplar_file_drop->hasStyleClass( "EmptyExemplarUpload" );
    const size_t num_kids = m_exemplar_file_drop->children().size();
    if( ( num_kids > 0 ) && has_drop_class )
      m_exemplar_file_drop->removeStyleClass( "EmptyExemplarUpload" );
    else if( ( num_kids == 0 ) && !has_drop_class )
      m_exemplar_file_drop->addStyleClass( "EmptyExemplarUpload" );
  } else
  {
    if( m_exemplar_file_drop->isVisible() )
      m_exemplar_file_drop->hide();
  }// if( !use_current_fore ) / else


  const bool have_back = !!InterSpec::instance()->displayedHistogram( SpecUtils::SpectrumType::Background );

  const bool use_current_back = m_use_current_background->isChecked();
  const bool use_no_back = m_no_background->isChecked();
  assert( !use_current_back || ( use_current_back != use_no_back ) );// shouldnt both be checked at the same time
  auto hide_back_filedrop = [this]()
  {
    const size_t num_kids = m_background_file_drop->children().size();
    if( num_kids )
      m_background_file_drop->clear();
    if( !m_background_file_drop->isHidden() )
      m_background_file_drop->hide();
    const bool has_drop_class = m_background_file_drop->hasStyleClass( "EmptyExemplarUpload" );
    if( !has_drop_class )
      m_background_file_drop->addStyleClass( "EmptyExemplarUpload" );
  };

  m_use_exemplar_energy_cal_for_background->setHidden( use_no_back || fit_all_peaks );

  if( use_no_back )
  {
    assert( !use_current_back );
    if( use_current_back )
      m_use_current_background->setChecked( false );

    hide_back_filedrop();
  } else if( use_current_back )
  {
    assert( !use_no_back );
    hide_back_filedrop();
  } else
  {
    const size_t num_kids = m_background_file_drop->children().size();
    const bool has_drop_class = m_background_file_drop->hasStyleClass( "EmptyExemplarUpload" );

    if( m_background_file_drop->isHidden() )
      m_background_file_drop->show();
    if( num_kids && has_drop_class )
      m_background_file_drop->removeStyleClass( "EmptyExemplarUpload" );
    if( !num_kids && !has_drop_class )
      m_background_file_drop->addStyleClass( "EmptyExemplarUpload" );
  }


  m_per_file_custom_report_container->setHidden( !m_per_file_custom_report->isChecked() );
  m_summary_custom_report_container->setHidden( !m_summary_custom_report->isChecked() );

  if( m_per_file_saved_templates )
    m_per_file_saved_templates->setHidden( !m_per_file_custom_report->isChecked() || (m_per_file_saved_paths.size() <= 1) );
  if( m_summary_saved_templates )
    m_summary_saved_templates->setHidden( !m_summary_custom_report->isChecked() || (m_summary_saved_paths.size() <= 1) );

  const bool have_per_file_custom_report = !m_per_file_custom_report_container->children().empty();
  const bool per_file_has_empty_class = m_per_file_custom_report_container->hasStyleClass( "EmptyReportUpload" );
  if( have_per_file_custom_report && per_file_has_empty_class )
    m_per_file_custom_report_container->removeStyleClass( "EmptyReportUpload" );
  if( !have_per_file_custom_report && !per_file_has_empty_class )
    m_per_file_custom_report_container->addStyleClass( "EmptyReportUpload" );

  const bool have_summary_custom_report = !m_summary_custom_report_container->children().empty();
  const bool summary_has_empty_class = m_summary_custom_report_container->hasStyleClass( "EmptyReportUpload" );
  if( have_summary_custom_report && summary_has_empty_class )
    m_summary_custom_report_container->removeStyleClass( "EmptyReportUpload" );
  if( !have_summary_custom_report && !summary_has_empty_class )
    m_summary_custom_report_container->addStyleClass( "EmptyReportUpload" );

  // Emit signal to parent that analysis capability may have changed
  const pair<bool,WString> ana_stat = canDoAnalysis();
  m_canDoAnalysis.emit( ana_stat.first, ana_stat.second );
}// void optionsChanged()

tuple<shared_ptr<SpecMeas>, string, set<int>> BatchGuiPeakFitWidget::get_exemplar() const
{
  string filename;
  set<int> samples;
  shared_ptr<SpecMeas> meas;

  if( m_use_current_foreground->isChecked() )
  {
    InterSpec *interspec = InterSpec::instance();

    // We dont need to save the tool states to the SpecMeas here, but we will anyway, just to be safe if anything
    //  changes in the future
    interspec->saveShieldingSourceModelToForegroundSpecMeas();
#if ( USE_REL_ACT_TOOL )
    interspec->saveRelActManualStateToForegroundSpecMeas();
    interspec->saveRelActAutoStateToForegroundSpecMeas();
#endif

    std::shared_ptr<const SpecMeas> foreground = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    samples = interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );

    if( foreground )
    {
      filename = foreground->filename();

      shared_ptr<SpecMeas> spec_copy = make_shared<SpecMeas>();
      spec_copy->uniqueCopyContents( *foreground );

      meas = spec_copy;
    }// if( foreground )
  } else
  {
    for( Wt::WWidget *child : m_exemplar_file_drop->children() )
    {
      BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
      assert( input_file );
      if( !input_file )
        continue;

      meas = input_file->spec_meas();
      filename = input_file->path_to_file();
      if( meas )
      {
        shared_ptr<SpecMeas> spec_copy = make_shared<SpecMeas>();
        spec_copy->uniqueCopyContents( *meas );
        meas = spec_copy;

        //Find the sample with peaks.
        const set<set<int>> samples_with_peaks = meas->sampleNumsWithPeaks();
        if( samples_with_peaks.empty() )
        {
          // No peaks
        }else if( samples_with_peaks.size() == 1 )
        {
          samples = *begin(samples_with_peaks);
        }else
        {
          // Find the foreground with peaks
          for( const set<int> &peak_samples : samples_with_peaks )
          {
            bool is_back = false, is_fore = false;
            for( const int sample : peak_samples )
            {
              vector<shared_ptr<const SpecUtils::Measurement>> meass = meas->sample_measurements(sample);
              for( const shared_ptr<const SpecUtils::Measurement> &m : meass )
              {
                switch( m->source_type() )
                {
                  case SpecUtils::SourceType::IntrinsicActivity:
                  case SpecUtils::SourceType::Calibration:
                    break;

                  case SpecUtils::SourceType::Background:
                    is_back = true;
                    break;

                  case SpecUtils::SourceType::Foreground:
                  case SpecUtils::SourceType::Unknown:
                    is_fore = true;
                    break;
                }//switch( m->source_type() )
              }//for( const shared_ptr<const Measurement> &m : meass )

              if( is_fore && !is_back )
              {
                samples = peak_samples;
                break;
              }
            }//for( const int sample : samples )
          }//for( const set<int> &samples : samples_with_peaks )
        }//for( const set<int> &peak_samples : samples_with_peaks )

        if( samples.empty() )
        {
          //It is ambigous.
          // TODO: Put more effort into trying to divine what set of sample numbers is intended to be the foreground.
          //  Right now we'll just leave `samples` empty, and the user will get an error message that there are now peaks in exemplar...
        }
      }//if( meas )

      if( meas )
        break;
    }//for( Wt::WWidget *child : m_exemplar_file_drop->children() )
  }// if( m_use_current_foreground->isChecked() ) / else


  return { meas, filename, samples };
}// tuple<shared_ptr<const SpecMeas>,string,set<int>> get_exemplar() const

tuple<shared_ptr<const SpecMeas>, string, set<int>> BatchGuiPeakFitWidget::get_background() const
{
  string filename;
  set<int> samples;
  shared_ptr<const SpecMeas> meas;

  if( m_no_background->isChecked() )
  {
    // Nothing to do here
  } else if( m_use_current_background->isChecked() )
  {
    InterSpec *interspec = InterSpec::instance();
    meas = interspec->measurment( SpecUtils::SpectrumType::Background );
    samples = interspec->displayedSamples( SpecUtils::SpectrumType::Background );
    if( meas )
      filename = meas->filename();
  } else
  {
    for( Wt::WWidget *child : m_background_file_drop->children() )
    {
      BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
      assert( input_file );
      if( !input_file )
        continue;

      meas = input_file->spec_meas();
      filename = input_file->path_to_file();
      break;
    }
  }// if( m_use_current_foreground->isChecked() ) / else


  return { meas, filename, samples };
}// tuple<shared_ptr<const SpecMeas>,string,set<int>> get_background() const

BatchPeak::BatchPeakFitOptions BatchGuiPeakFitWidget::getPeakFitOptions() const
{
  BatchPeak::BatchPeakFitOptions answer;

  answer.to_stdout = false;
  answer.fit_all_peaks = m_fit_all_peaks->isChecked();
  if( answer.fit_all_peaks )
  {
    answer.refit_energy_cal = false;
    answer.show_nonfit_peaks = false;
    // No exemplar peaks to miss, so there are no detection limits to compute
    answer.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;
  } else
  {
    answer.refit_energy_cal = m_refit_energy_cal->isChecked();
    answer.show_nonfit_peaks = m_show_nonfit_peaks->isChecked();
    answer.peak_stat_threshold = m_peak_stat_threshold->value();
    answer.peak_hypothesis_threshold = m_peak_hypothesis_threshold->value();

    switch( m_mda_method->currentIndex() )
    {
      case 0:  answer.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::None;           break;
      case 2:  answer.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::CurrieAndDecon; break;
      default: answer.not_fit_peak_mda = BatchPeak::NotFitPeakMdaMethod::Currie;         break;
    }//switch( m_mda_method->currentIndex() )

    const int cl_index = m_mda_confidence_level->currentIndex();
    if( (cl_index >= 0) && (cl_index < static_cast<int>(sm_mda_confidence_levels.size())) )
      answer.mda_confidence_level = sm_mda_confidence_levels[cl_index].second;

    // Wt 3.7.1's WSpinBox does not clamp typed-in text to setRange(), and a negative value would
    //  wrap around when cast to size_t, so clamp here.
    const int side_channels = std::max( 1, std::min( 64, m_mda_side_channels->value() ) );
    answer.mda_num_side_channels = static_cast<size_t>( side_channels );
#if( ALLOW_SPECIFY_MDA_ROI_WIDTH )
    answer.mda_roi_num_fwhm = m_mda_roi_num_fwhm->value();
#endif
  }

  tuple<shared_ptr<const SpecMeas>, string, set<int>> exemplar_info = get_exemplar();

  if( get<0>( exemplar_info ) )
    answer.use_exemplar_energy_cal = m_use_exemplar_energy_cal->isChecked();

  answer.write_n42_with_results = m_write_n42_with_results->isChecked();
  answer.overwrite_output_files = m_overwrite_output_files->isChecked();
  answer.create_csv_output = m_create_csv_output->isChecked();
  answer.create_json_output = m_create_json_output->isChecked();
  answer.concatenate_to_n42 = m_concatenate_to_n42->isChecked();

  switch( m_multi_sample_handling ? m_multi_sample_handling->currentIndex() : 0 )
  {
    case 1:
      answer.multi_sample_handling = BatchSampleSelect::MultiSampleHandling::EachSampleSeparately;
      break;
    case 2:
      answer.multi_sample_handling = BatchSampleSelect::MultiSampleHandling::SumAllSamples;
      break;
    default:
      answer.multi_sample_handling = BatchSampleSelect::MultiSampleHandling::Auto;
      break;
  }//switch( m_multi_sample_handling->currentIndex() )

  if( m_no_background->isChecked() )
  {
    answer.use_existing_background_peaks = false;
    answer.use_exemplar_energy_cal_for_background = false;
  } else
  {
    const tuple<shared_ptr<const SpecMeas>, string, set<int>> background_info = get_background();
    const shared_ptr<const SpecMeas> &background_spec = get<0>( background_info );
    if( background_spec )
    {
      shared_ptr<SpecMeas> spec_copy = make_shared<SpecMeas>();
      spec_copy->uniqueCopyContents( *background_spec );
      answer.cached_background_subtract_spec = spec_copy;
    }

    answer.background_subtract_file = get<1>( background_info );
    answer.background_subtract_samples = get<2>( background_info );
    answer.use_existing_background_peaks = m_use_existing_background_peaks->isChecked();
    // (the option is not shown when fitting all peaks, and there may not be an exemplar then)
    answer.use_exemplar_energy_cal_for_background = (!answer.fit_all_peaks && m_use_exemplar_energy_cal_for_background->isChecked());
  }

  answer.create_csv_output = m_create_csv_output->isChecked();
  answer.create_json_output = m_create_json_output->isChecked();


  if( m_html_report->isChecked() )
  {
    answer.report_templates.push_back( "html" );
    answer.summary_report_templates.push_back( "html" );
  }

  if( m_create_csv_output->isChecked() )
  {
    // answer.report_templates.push_back( "csv" );
    answer.summary_report_templates.push_back( "csv" );
  }

  if( m_per_file_custom_report->isChecked() )
  {
    for( Wt::WWidget *child : m_per_file_custom_report_container->children() )
    {
      BatchGuiInputFile *input_file = dynamic_cast<BatchGuiInputFile *>( child );
      assert( input_file );
      if( !input_file )
        continue;

      string tmplt_name = input_file->path_to_file();
      if( !input_file->display_name().empty()
         && (SpecUtils::filename(input_file->display_name()) != SpecUtils::filename(input_file->path_to_file())) )
      {
        tmplt_name += BatchPeak::BatchPeakFitOptions::sm_report_display_name_marker;
        tmplt_name += SpecUtils::filename(input_file->display_name());
      }

      answer.report_templates.push_back( tmplt_name );
    }
  }

  if( m_summary_custom_report->isChecked() )
  {
    for( Wt::WWidget *child : m_summary_custom_report_container->children() )
    {
      BatchGuiInputFile *input_file = dynamic_cast<BatchGuiInputFile *>( child );
      assert( input_file );
      if( !input_file )
        continue;


      string tmplt_name = input_file->path_to_file();
      if( !input_file->display_name().empty()
         && (SpecUtils::filename(input_file->display_name()) != SpecUtils::filename(input_file->path_to_file())) )
      {
        tmplt_name += BatchPeak::BatchPeakFitOptions::sm_report_display_name_marker;
        tmplt_name += SpecUtils::filename(input_file->display_name());
      }

      answer.summary_report_templates.push_back( tmplt_name );
    }
  }// if( m_summary_custom_report->isChecked() )

  // answer.template_include_dir = ...; //std::string - if we allow setting this, then the custom report templates
  // cant be used. answer.output_dir = ...; //std::string

  return answer;
}// BatchPeak::BatchPeakFitOptions getOptions() const

void BatchGuiPeakFitWidget::performAnalysis(
  const vector<tuple<string, string, std::shared_ptr<const SpecMeas>>> &input_files,
  const string &output_dir )
{
  BatchPeak::BatchPeakFitOptions options = getPeakFitOptions();
  options.output_dir = output_dir;

  const tuple<shared_ptr<const SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
  const shared_ptr<const SpecMeas> &exemplar =
    get<0>( exemplar_info );// exemplar is nullptr if a peaks CSV file is used.
  const string &exemplar_filename = get<1>( exemplar_info );
  const set<int> &exemplar_samples = get<2>( exemplar_info );

  const tuple<shared_ptr<const SpecMeas>, string, set<int>> background_info = get_background();

  vector<string> file_names;
  vector<shared_ptr<SpecMeas>> spec_files;
  for( size_t i = 0; i < input_files.size(); ++i )
  {
    const string &display_name = get<0>( input_files[i] );
    const string &path_to_file = get<1>( input_files[i] );
    const shared_ptr<const SpecMeas> &spec_meas = get<2>( input_files[i] );
    assert( spec_meas );
    if( !spec_meas )
      continue;

    file_names.push_back( spec_meas->filename() );

    shared_ptr<SpecMeas> spec_copy =
      make_shared<SpecMeas>();// we need it non-const (and we dont want to mess with in-memory files, so we get
                              // consistent resutls with multiple calls)
    spec_copy->uniqueCopyContents( *spec_meas );
    spec_files.push_back( spec_copy );
  }// for( size_t i = 0; i < input_files.size(); ++i )

  auto error_msg = make_shared<string>();
  // Resolve now, on the session thread: the worker below runs without a `WApplication`, where
  //  `WString::tr(...)` cannot resolve and would yield the literal "??key??".
  const string unknown_error_msg = WString::tr( "bgw-unknown-analysis-error" ).toUTF8();
  auto results = make_shared<BatchPeak::BatchPeakFitSummary>();

  SimpleDialog *waiting_dialog =
    SimpleDialog::make( WString::tr( "bgw-performing-work-title" ), WString::tr( "bgw-performing-work-msg" ) );
  waiting_dialog->addButton( WString::tr( "Close" ), WidgetUtils::ButtonRole::Dismiss );
  // Captured into only the completion lambda; the worker never references it.
  // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
  //  completion on the worker thread, and copying an observing_ptr there would race the session
  //  thread on Wt::Core::observable's unsynchronized observer list.
  const WidgetUtils::WidgetHandle waiting_dialog_obs( waiting_dialog );

  AppUtils::run_on_ioservice(
    [exemplar_filename, exemplar, exemplar_samples, file_names, spec_files, options, results, error_msg]()
    {
      try
      {
        BatchPeak::fit_peaks_in_files( exemplar_filename, exemplar, exemplar_samples,
                                       file_names, spec_files, options, results.get() );
      }catch( std::exception &e )
      {
        *error_msg = e.what();
      }
    },
    [results, error_msg, options, waiting_dialog_obs]()
    {
      SimpleDialog * const wait_dlg = waiting_dialog_obs.resolve_as<SimpleDialog>();
      if( wait_dlg )
        wait_dlg->done( Wt::DialogCode::Accepted );

      if( !error_msg->empty() )
      {
        show_batch_analysis_error( *error_msg );
        return;
      }

      nlohmann::json summary_json = nlohmann::json::parse( results->summary_json );

      vector<tuple<WString, string, InjaLogDialog::LogType, function<string(inja::Environment&, const nlohmann::json&)>>> templates;
      templates.push_back( make_tuple(
        Wt::WString( "Analysis Report" ), //wont be shown, as we'll hide th tool-bar
        "_peak_fit_summary.html",
        InjaLogDialog::LogType::Html,
        [options]( inja::Environment &env, const nlohmann::json &data ) -> string {
          return BatchInfoLog::render_template( "html", env, BatchInfoLog::TemplateRenderType::PeakFitSummary, options, data );
        }
      ) );

      InjaLogDialog *dialog = SimpleDialog::make<InjaLogDialog>( WString::tr( "bgw-analysis-summary-title" ), summary_json, templates );
      dialog->setToolbarVisible( false );
      dialog->show();

      if( !results->warnings.empty() )
      {
        SimpleDialog *warnings_dialog = SimpleDialog::make( WString::tr( "bgw-warning-title" ) );
        warnings_dialog->addStyleClass( "BatchAnalysisWarningDialog" );

        InterSpec *interspec = InterSpec::instance();
        const int app_width = interspec->renderedWidth();
        const double warn_width = std::min( 450, (app_width > 100) ? app_width : 450 );
        warnings_dialog->setMinimumSize( WLength(warn_width,WLength::Unit::Pixel), WLength::Auto );

        WContainerWidget *contents = warnings_dialog->contents();
        contents->setList( true, false );
        set<string> seen_warnings;

        for( const string &warn_msg : results->warnings )
        {
          if( seen_warnings.count(warn_msg) )
            continue;
          seen_warnings.insert( warn_msg );

          WContainerWidget *item = contents->addNew<WContainerWidget>();
          item->addNew<WText>( warn_msg );
        }

        warnings_dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
      }
    } );
}// performAnalysis(...)

std::pair<bool,Wt::WString> BatchGuiPeakFitWidget::canDoAnalysis() const
{
  if( !m_fit_all_peaks->isVisible() || !m_fit_all_peaks->isChecked() )
  {
    const tuple<shared_ptr<SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
    const shared_ptr<SpecMeas> &exemplar = get<0>( exemplar_info );
    if( exemplar )
    {
      const set<int> &exemplar_samples = get<2>( exemplar_info );
      std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = exemplar->peaks( exemplar_samples );
      if( !peaks || peaks->empty() )
        return {false, Wt::WString::tr("bgw-no-ana-peak-fit-no-peaks") };
    } else
    {
      // Might be a peaks CSV file
      bool has_peaks_csv = false;
      for( Wt::WWidget *child : m_exemplar_file_drop->children() )
      {
        BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
        assert( input_file );
        if( input_file && input_file->is_peaks_csv() )
        {
          has_peaks_csv = true;
          break;
        }
      }//for( Wt::WWidget *child : m_exemplar_file_drop->children() )

      if( !has_peaks_csv )
        return {false, Wt::WString::tr("bgw-no-ana-peak-fit-need-peaks") };
    }// if( exemplar ) / else
  }// if( !m_fit_all_peaks->isVisible() || !m_fit_all_peaks->isChecked() )

  bool back_status_okay = m_no_background->isChecked();
  if( !back_status_okay && m_use_current_background->isChecked() )
  {
    back_status_okay = !!( InterSpec::instance()->displayedHistogram( SpecUtils::SpectrumType::Background ) );
  }

  if( !back_status_okay && !m_use_current_background->isChecked() && !m_no_background->isChecked() )
  {
    for( Wt::WWidget *child : m_background_file_drop->children() )
    {
      BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
      back_status_okay = ( input_file && input_file->spec_meas() );
      if( back_status_okay )
        break;
    }
  }

  if( !back_status_okay )
    return {false, Wt::WString::tr("bgw-no-ana-peak-fit-bad-background") };

  return {true, WString()};
}//std::pair<bool,Wt::WString> BatchGuiPeakFitWidget::canDoAnalysis() const

BatchGuiActShieldAnaWidget::BatchGuiActShieldAnaWidget()
: BatchGuiPeakFitWidget(),
  m_act_shield_container( nullptr ),
  m_use_bq( nullptr ),
  m_hard_background_sub( nullptr ),
  m_detector_input( nullptr ),
  m_use_detector_override( nullptr ),
  m_detector_file_drop( nullptr ),
  m_detector_file_resource( nullptr ),
  m_uploaded_detector( nullptr ),
  m_override_distance( nullptr ),
  m_distance_input_container( nullptr ),
  m_distance_label( nullptr ),
  m_distance_edit( nullptr ),
  m_csv_report( nullptr )
{
  addStyleClass( "BatchGuiActShieldAnaWidget" );
  setReportTemplateTypes( "act_shield_template", "act_shield_summary_template" );

  m_fit_all_peaks->setChecked( false );
  m_fit_all_peaks->hide();

  {
    auto actShieldCont = std::make_unique<Wt::WContainerWidget>();
    actShieldCont->addStyleClass( "ActShieldOptionsContainer" );
    const int back_area_index = indexOf( m_background_input );
    m_act_shield_container = actShieldCont.get();
    insertWidget( back_area_index + 1, std::move(actShieldCont) );
  }


  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", InterSpec::instance() );
  {
    auto csvReport = std::make_unique<Wt::WCheckBox>( WString::tr( "bgw-reports-write-csv" ) );
    csvReport->addStyleClass( "CbNoLineBreak" );
    HelpSystem::attachToolTipOn( csvReport.get(), WString::tr( "bgw-reports-write-csv-tooltip" ), showToolTips );
    m_csv_report = m_reports_container->insertWidget( 2, std::move(csvReport) );
  }

  {
    auto useBqCb = std::make_unique<WCheckBox>( WString::tr( "bgw-use-bq" ) );
    useBqCb->addStyleClass( "CbNoLineBreak" );
    m_use_bq = m_peak_options_container->insertWidget( 0, std::move(useBqCb) );
  }
  const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", InterSpec::instance() );
  m_use_bq->setChecked( useBq );
  m_use_bq->checked().connect( this, &BatchGuiActShieldAnaWidget::useBqChanged );
  m_use_bq->unChecked().connect( this, &BatchGuiActShieldAnaWidget::useBqChanged );


  m_hard_background_sub = m_background_input->addNew<WCheckBox>( WString::tr( "bgw-hard-background-sub" ) );
  m_hard_background_sub->addStyleClass( "CbNoLineBreak" );
  m_hard_background_sub->setChecked( false );
  m_hard_background_sub->checked().connect( this, &BatchGuiActShieldAnaWidget::useHardBackgroundSubChanged );
  m_hard_background_sub->unChecked().connect( this, &BatchGuiActShieldAnaWidget::useHardBackgroundSubChanged );

  m_detector_input = m_act_shield_container->addNew<GroupBox>( WString::tr( "bgw-detector-input-label" ) );
  m_detector_input->addStyleClass( "DetectorInputContainer" );

  m_use_detector_override = m_detector_input->addNew<WCheckBox>( WString::tr( "bgw-use-detector-override" ) );
  m_use_detector_override->addStyleClass( "CbNoLineBreak" );
  m_use_detector_override->setChecked( false );
  m_use_detector_override->checked().connect( this, &BatchGuiActShieldAnaWidget::useDetectorOverrideChanged );
  m_use_detector_override->unChecked().connect( this, &BatchGuiActShieldAnaWidget::useDetectorOverrideChanged );

  m_detector_file_drop = m_detector_input->addNew<WContainerWidget>();
  m_detector_file_drop->addStyleClass( "DetectorFileDrop EmptyDetectorUpload" );
  m_detector_file_drop->setHidden( true );

  m_detector_file_resource = m_detector_file_drop->addChild( std::make_unique<FileDragUploadResource>() );
  m_detector_file_drop->doJavaScript( "BatchInputDropUploadSetup(" + m_detector_file_drop->jsRef() +
                                      ", "
                                      " '" +
                                      m_detector_file_resource->url() + "');" );
  doJavaScript( "setupOnDragEnterDom(['" + m_detector_file_drop->id() + "']);" );
  m_detector_file_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ detectorUploaded( a, b ); } );

  // Distance override
  m_override_distance = m_act_shield_container->addNew<WCheckBox>( WString::tr( "bgw-override-distance" ) );
  m_override_distance->addStyleClass( "CbNoLineBreak" );
  m_override_distance->setChecked( false );
  m_override_distance->checked().connect( this, &BatchGuiActShieldAnaWidget::overrideDistanceChanged );
  m_override_distance->unChecked().connect( this, &BatchGuiActShieldAnaWidget::overrideDistanceChanged );

  m_distance_input_container = m_act_shield_container->addNew<Wt::WContainerWidget>();
  m_distance_input_container->addStyleClass( "DistanceInputContainer" );
  m_distance_input_container->setHidden( true );

  m_distance_label = m_distance_input_container->addNew<Wt::WLabel>( WString::tr( "bgw-distance-label" ) );
  m_distance_label->setWordWrap( false );
  m_distance_edit = m_distance_input_container->addNew<Wt::WLineEdit>();
  m_distance_label->setBuddy( m_distance_edit );
  m_distance_edit->setWidth( 100 );

  m_distance_edit->setValidator( std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex ) );
  WidgetUtils::acceptThousandsCommas( m_distance_edit );
  m_distance_edit->changed().connect( this, &BatchGuiActShieldAnaWidget::distanceValueChanged );
  m_distance_edit->enterPressed().connect( this, &BatchGuiActShieldAnaWidget::distanceValueChanged );

  optionsChanged();
}// BatchGuiActShieldAnaWidget()

BatchActivity::BatchActivityFitOptions BatchGuiActShieldAnaWidget::getActivityFitOptions() const
{
  BatchActivity::BatchActivityFitOptions options;

  BatchPeak::BatchPeakFitOptions &peak_options = static_cast<BatchPeak::BatchPeakFitOptions &>( options );
  peak_options = getPeakFitOptions();

  options.use_bq = m_use_bq->isChecked();
  options.hard_background_sub = ( m_hard_background_sub->isVisible() && m_hard_background_sub->isChecked() );

  const shared_ptr<const DetectorPeakResponse> det = detector();
  if( m_use_detector_override->isChecked() && m_uploaded_detector )
    options.drf_override = m_uploaded_detector;

  if( ( !det || !det->isFixedGeometry() ) &&
      ( !m_override_distance->isHidden() && m_override_distance->isChecked() && !m_distance_edit->text().empty() ) )
  {
    try
    {
      std::string distance_str = m_distance_edit->text().toUTF8();

      const double distance = PhysicalUnits::stringToDistance( distance_str );
      if( distance < 0.0 )
        throw runtime_error( "Distance must be positive" );

      options.distance_override = distance;
    } catch( std::exception & )
    {
      assert( 0 );
    }// try / catch to get the distance
  }// if( !m_override_distance->isHidden() && m_override_distance->isChecked() && !m_distance_edit->text().empty() )

  return options;
}// getActivityFitOptions()

void BatchGuiActShieldAnaWidget::performAnalysis(
  const vector<tuple<string, string, std::shared_ptr<const SpecMeas>>> &input_files,
  const string &output_dir )
{
  BatchActivity::BatchActivityFitOptions options = getActivityFitOptions();
  options.output_dir = output_dir;

  const tuple<shared_ptr<SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
  const shared_ptr<SpecMeas> &exemplar = get<0>( exemplar_info );
  const string &exemplar_filename = get<1>( exemplar_info );
  const set<int> &exemplar_samples = get<2>( exemplar_info );

  if( !exemplar )
  {
    SimpleDialog *dialog =
      SimpleDialog::make( WString::tr( "bgw-error-analysis-title" ), WString::tr( "bgw-no-exemplar-msg" ) );
    dialog->addStyleClass( "BatchAnalysisErrorDialog" );
    dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
    return;
  }

  vector<string> file_names;
  vector<shared_ptr<SpecMeas>> input_files_meas;
  for( size_t i = 0; i < input_files.size(); ++i )
  {
    const string &display_name = get<0>( input_files[i] );
    const string &path_to_file = get<1>( input_files[i] );
    const shared_ptr<const SpecMeas> &spec_meas = get<2>( input_files[i] );
    assert( spec_meas );
    if( !spec_meas )
      continue;

    shared_ptr<SpecMeas> meas_copy = make_shared<SpecMeas>();
    meas_copy->uniqueCopyContents( *spec_meas );
    meas_copy->set_filename( display_name );

    file_names.push_back( display_name );
    input_files_meas.push_back( meas_copy );
  }// for( size_t i = 0; i < input_files.size(); ++i )

  shared_ptr<BatchActivity::BatchActivityFitSummary> summary_results =
    make_shared<BatchActivity::BatchActivityFitSummary>();

  auto error_msg = make_shared<string>();
  // Resolve now, on the session thread: the worker below runs without a `WApplication`, where
  //  `WString::tr(...)` cannot resolve and would yield the literal "??key??".
  const string unknown_error_msg = WString::tr( "bgw-unknown-analysis-error" ).toUTF8();

  SimpleDialog *waiting_dialog =
    SimpleDialog::make( WString::tr( "bgw-performing-work-title" ), WString::tr( "bgw-performing-work-msg" ) );
  waiting_dialog->addButton( WString::tr( "Close" ), WidgetUtils::ButtonRole::Dismiss );
  // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
  //  completion on the worker thread, and copying an observing_ptr there would race the session
  //  thread on Wt::Core::observable's unsynchronized observer list.
  const WidgetUtils::WidgetHandle waiting_dialog_obs( waiting_dialog );

  AppUtils::run_on_ioservice(
    [exemplar_filename, exemplar, exemplar_samples, file_names, input_files_meas, options,
     summary_results, error_msg]()
    {
      try
      {
        BatchActivity::fit_activities_in_files( exemplar_filename, exemplar, exemplar_samples,
                                                file_names, input_files_meas, options,
                                                summary_results.get() );
      }catch( std::exception &e )
      {
        *error_msg = e.what();
      }
    },
    [summary_results, error_msg, options, waiting_dialog_obs]()
    {
      SimpleDialog * const wait_dlg = waiting_dialog_obs.resolve_as<SimpleDialog>();
      if( wait_dlg )
        wait_dlg->done( Wt::DialogCode::Accepted );

      if( !error_msg->empty() )
      {
        show_batch_analysis_error( *error_msg );
        return;
      }

      nlohmann::json summary_json = nlohmann::json::parse( summary_results->summary_json );

      vector<tuple<WString, string, InjaLogDialog::LogType, function<string(inja::Environment&, const nlohmann::json&)>>> templates;
      templates.push_back( make_tuple(
        Wt::WString( "Analysis Report" ),
        "_act_shield_summary.html",
        InjaLogDialog::LogType::Html,
        [options]( inja::Environment &env, const nlohmann::json &data ) -> string {
          return BatchInfoLog::render_template( "html", env, BatchInfoLog::TemplateRenderType::ActShieldSummary, options, data );
        }
      ) );

      InjaLogDialog *dialog = SimpleDialog::make<InjaLogDialog>( WString::tr( "bgw-analysis-summary-title" ), summary_json, templates );
      dialog->setToolbarVisible( false );
      dialog->show();

      if( !summary_results->warnings.empty() )
      {
        SimpleDialog *warnings_dialog = SimpleDialog::make( WString::tr( "bgw-warning-title" ) );
        warnings_dialog->addStyleClass( "BatchAnalysisWarningDialog" );

        WContainerWidget *contents = warnings_dialog->contents();
        contents->setList( true, false );
        for( const string &warn_msg : summary_results->warnings )
        {
          WContainerWidget *item = contents->addNew<WContainerWidget>();
          item->addNew<WText>( warn_msg );
        }

        warnings_dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
      }
    } );
}// performAnalysis(...)

pair<bool,Wt::WString> BatchGuiActShieldAnaWidget::canDoAnalysis() const
{
  const pair<bool,Wt::WString> peak_fit_status = BatchGuiPeakFitWidget::canDoAnalysis();
  if( !peak_fit_status.first )
    return peak_fit_status;

  const shared_ptr<const DetectorPeakResponse> det = detector();
  if( !det )
    return {false, WString::tr("bgw-no-ana-act-shield-no-drf")};

  // `BatchGuiPeakFitWidget::canDoAnalysis()` should have already checked for the exemplar,
  //   and that it has peaks, but peaks analysis will allow the exemplar to be a peaks CSV file.
  const tuple<shared_ptr<SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
  const shared_ptr<SpecMeas> &exemplar = get<0>( exemplar_info );
  if( !exemplar )
    return {false, WString::tr("bgw-no-ana-act-shield-no-exemplar")};

  const set<int> &exemplar_samples = get<2>( exemplar_info );
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = exemplar->peaks( exemplar_samples );
  if( !peaks || peaks->empty() )
    return {false, WString::tr("bgw-no-ana-act-shield-no-peaks-in-exemplar")};

  const shared_ptr<const rapidxml::xml_document<char>> shielding_source_model
                                                      = exemplar->shieldingSourceModel( exemplar_samples );
  if( !shielding_source_model )
    return {false, WString::tr("bgw-no-ana-act-shield-no-act-fit-model")};

  if( !m_no_background->isChecked() )
  {
    const tuple<shared_ptr<const SpecMeas>, string, set<int>> background_info = get_background();
    const shared_ptr<const SpecMeas> &background = get<0>( background_info );
    if( !background )
      return {false, WString::tr("bgw-no-ana-act-shield-invalid-background")};
  }// if( !m_no_background->isChecked() )

  return {true, WString()};
}//pair<bool,Wt::WString> BatchGuiActShieldAnaWidget::canDoAnalysis() const

void BatchGuiActShieldAnaWidget::optionsChanged()
{
  BatchGuiPeakFitWidget::optionsChanged();

  // Figure out what detector response function we are using, and if a fixed
  //  geometery, hide the distance input.
  const shared_ptr<const DetectorPeakResponse> det = detector();
  if( det && det->isFixedGeometry() )
  {
    m_distance_input_container->setHidden( true );
    m_override_distance->setHidden( true );
  }

  m_hard_background_sub->setHidden( m_no_background->isChecked() );
}// optionsChanged()

void BatchGuiActShieldAnaWidget::useBqChanged()
{
  optionsChanged();
}

void BatchGuiActShieldAnaWidget::useHardBackgroundSubChanged()
{
  optionsChanged();
}

void BatchGuiActShieldAnaWidget::useDetectorOverrideChanged()
{
  const bool use_detector_override = m_use_detector_override->isChecked();
  m_detector_file_drop->setHidden( !use_detector_override );

  if( use_detector_override )
  {
    const bool has_drop_class = m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" );
    const size_t num_kids = m_detector_file_drop->children().size();
    if( ( num_kids > 0 ) && has_drop_class )
      m_detector_file_drop->removeStyleClass( "EmptyDetectorUpload" );
    else if( ( num_kids == 0 ) && !has_drop_class )
      m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  } else
  {
    // Clear any uploaded files when disabled
    const size_t num_kids = m_detector_file_drop->children().size();
    if( num_kids )
      m_detector_file_drop->clear();
    m_uploaded_detector.reset();
    const bool has_drop_class = m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" );
    if( !has_drop_class )
      m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  }

  optionsChanged();
}

std::shared_ptr<const DetectorPeakResponse> BatchGuiActShieldAnaWidget::detector() const
{
  if( m_use_detector_override->isChecked() && m_uploaded_detector )
    return m_uploaded_detector;

  if( m_use_current_foreground->isChecked() )
  {
    InterSpec *interspec = InterSpec::instance();
    assert( interspec );
    if( !interspec )
      return nullptr;

    const shared_ptr<SpecMeas> spec_meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    if( !spec_meas )
      return nullptr;

    return spec_meas->detector();
  }// if( m_use_current_foreground->isChecked() )

  // Try to find a detector in the exemplar file
  for( Wt::WWidget *child : m_exemplar_file_drop->children() )
  {
    BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
    const shared_ptr<SpecMeas> spec_meas = input_file ? input_file->spec_meas() : nullptr;
    if( spec_meas )
      return spec_meas->detector();
  }

  return nullptr;
}// detector()

void BatchGuiActShieldAnaWidget::detectorUploaded( const std::string &, const std::string & )
{
  const vector<tuple<string, string, bool>> spooled = m_detector_file_resource->takeSpooledFiles();
  if( spooled.empty() )
    return;

  // Clear any existing detector files
  m_detector_file_drop->clear();
  m_uploaded_detector = nullptr;
  vector<WString> warnings;

  for( const auto &file : spooled )
  {
    const string &display_name = std::get<0>( file );
    const string &path_to_file = std::get<1>( file );
    const bool should_delete = std::get<2>( file );

    try
    {
      // Try to load the detector response function
      vector<string> notes;
      m_uploaded_detector = BatchActivity::init_drf_from_name( path_to_file, "", &notes );

      if( m_uploaded_detector )
      {
        for( const string &note : notes )
          warnings.push_back( WString::tr( "bgw-file-partly-used" ).arg( WString::fromUTF8( display_name ) )
                                                                   .arg( WString::fromUTF8( note ) ) );

        BatchGuiInputFile *input =
          m_detector_file_drop->addNew<BatchGuiInputFile>( display_name, path_to_file, should_delete );
        input->remove_self_request().connect(
          [this]( BatchGuiInputFile *inp ){ handle_remove_detector_upload( inp ); } );

        break;// Only use the first valid DRF file
      } else
      {
        // Clean up file if it couldn't be loaded as a DRF
        if( should_delete )
          SpecUtils::remove_file( path_to_file );
      }
    } catch( std::exception &e )
    {
      warnings.push_back( file_not_used_msg( display_name, path_to_file, e.what() ) );

      // Clean up file if it couldn't be loaded as a DRF
      if( should_delete )
        SpecUtils::remove_file( path_to_file );
    }
  }// for( const auto &file : spooled )

  // Clean up any remaining files we didn't use
  for( size_t i = 1; i < spooled.size(); ++i )
  {
    if( get<2>( spooled[i] ) )
    {
      const bool success = SpecUtils::remove_file( std::get<1>( spooled[i] ) );
      if( !success )
        cerr << "detectorUploaded: Warning, could not delete file '" << std::get<1>( spooled[i] ) << "'" << endl;
    }
  }

  const bool has_drop_class = m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" );
  const size_t num_kids = m_detector_file_drop->children().size();
  if( ( num_kids == 0 ) && !has_drop_class )
    m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  else if( ( num_kids > 0 ) && has_drop_class )
    m_detector_file_drop->removeStyleClass( "EmptyDetectorUpload" );

  show_file_warnings( warnings );
  optionsChanged();
}

void BatchGuiActShieldAnaWidget::handle_remove_detector_upload( BatchGuiInputFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  m_uploaded_detector.reset();

  const bool has_drop_class = m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" );
  if( !has_drop_class )
    m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );

  optionsChanged();
}

void BatchGuiActShieldAnaWidget::overrideDistanceChanged()
{
  m_distance_input_container->setHidden( m_override_distance->isHidden() || !m_override_distance->isChecked() );
  optionsChanged();
}

void BatchGuiActShieldAnaWidget::distanceValueChanged()
{
  string distance_str = m_distance_edit->text().toUTF8();

  // If no units specified, default to cm
  if( distance_str.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )
  {
    try
    {
      PhysicalUnits::stringToDistance( distance_str + " cm" );
      distance_str += " cm";
      m_distance_edit->setText( WString::fromUTF8( distance_str ) );
    } catch( const std::exception &e )
    {}
  }// if( distance_str.find_first_not_of( " \t0123456789.eE+-\n" ) == string::npos )

  try
  {
    const double distance = PhysicalUnits::stringToDistance( distance_str );
    if( distance < 0.0 )
      m_distance_edit->setText( "" );
  } catch( std::exception & )
  {
    m_distance_edit->setText( "" );
  }

  optionsChanged();
}// distanceValueChanged()

BatchGuiActShieldAnaWidget::~BatchGuiActShieldAnaWidget()
{
  wApp->doJavaScript( "removeOnDragEnterDom(['" + m_detector_file_drop->id() + "']);" );
}


#if( USE_REL_ACT_TOOL )

namespace
{
  // Try to parse a file as a stand-alone DetectorPeakResponse XML file.
  // Returns nullptr if the file is not a `<DetectorPeakResponse>` XML.
  shared_ptr<DetectorPeakResponse> try_parse_drf_xml_file( const std::string &path )
  {
    if( !SpecUtils::is_file(path) )
      return nullptr;
    try
    {
      vector<char> data;
      SpecUtils::load_file_data( path.c_str(), data );
      if( data.empty() )
        return nullptr;
      rapidxml::xml_document<char> doc;
      doc.parse<rapidxml::parse_trim_whitespace>( &data[0] );
      const rapidxml::xml_node<char> *root = doc.first_node( "DetectorPeakResponse" );
      if( !root )
        return nullptr;
      auto drf = make_shared<DetectorPeakResponse>();
      drf->fromXml( root );
      return drf;
    }catch( std::exception & )
    {
      return nullptr;
    }
  }
}//namespace


BatchGuiIsotopicsByNuclidesWidget::BatchGuiIsotopicsByNuclidesWidget()
: BatchGuiPeakFitWidget()
{
  addStyleClass( "BatchGuiIsotopicsByNuclidesWidget" );
  setReportTemplateTypes( "isotopics_template", "isotopics_summary_template" );

  // Make clear these options are for the "Isotopics by nuclides" tool, and not "Isotopics by peaks".
  //  The base-class ctor has already added its widgets to `this`, so insert at the front.
  auto titleOwned = std::make_unique<WText>( WString::tr( "bgw-iso-by-nucs-title" ) );
  WText *title = titleOwned.get();
  title->setInline( false );
  title->addStyleClass( "IsotopicsOptsTitle" );
  insertWidget( 0, std::move(titleOwned) );

  // Hide peak-fit-only controls that don't apply to RelActCalcAuto.
  m_fit_all_peaks->setChecked( false );
  m_fit_all_peaks->hide();
  m_refit_energy_cal->setChecked( false );
  m_refit_energy_cal->hide();
  m_use_exemplar_energy_cal->setChecked( false );
  m_use_exemplar_energy_cal->hide();
  m_use_exemplar_energy_cal_for_background->setChecked( false );
  m_use_exemplar_energy_cal_for_background->hide();
  m_show_nonfit_peaks->setChecked( false );
  m_show_nonfit_peaks->hide();
  m_mda_method->setCurrentIndex( 0 );
  m_mda_options_container->hide();
  m_create_csv_output->setChecked( false );
  m_create_csv_output->hide();
  m_concatenate_to_n42->setChecked( false );
  m_concatenate_to_n42->hide();
  m_use_existing_background_peaks->setChecked( false );
  m_use_existing_background_peaks->hide();
  if( m_peak_stat_threshold_container )
    m_peak_stat_threshold_container->hide();
  if( m_peak_hypothesis_threshold_container )
    m_peak_hypothesis_threshold_container->hide();

  {
    auto isoCont = std::make_unique<Wt::WContainerWidget>();
    isoCont->addStyleClass( "IsotopicsOptionsContainer" );
    const int back_area_index = indexOf( m_background_input );
    m_iso_container = isoCont.get();
    insertWidget( back_area_index + 1, std::move(isoCont) );
  }

  // Detector (DRF) override
  m_detector_input = m_iso_container->addNew<GroupBox>( WString::tr( "bgw-detector-input-label" ) );
  m_detector_input->addStyleClass( "DetectorInputContainer" );

  m_use_detector_override = m_detector_input->addNew<WCheckBox>( WString::tr( "bgw-use-detector-override" ) );
  m_use_detector_override->addStyleClass( "CbNoLineBreak" );
  m_use_detector_override->setChecked( false );
  m_use_detector_override->checked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::useDetectorOverrideChanged );
  m_use_detector_override->unChecked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::useDetectorOverrideChanged );

  m_detector_file_drop = m_detector_input->addNew<WContainerWidget>();
  m_detector_file_drop->addStyleClass( "DetectorFileDrop EmptyDetectorUpload" );
  m_detector_file_drop->setHidden( true );

  m_detector_file_resource = m_detector_file_drop->addChild( std::make_unique<FileDragUploadResource>() );
  m_detector_file_drop->doJavaScript( "BatchInputDropUploadSetup(" + m_detector_file_drop->jsRef()
                                       + ", '" + m_detector_file_resource->url() + "');" );
  doJavaScript( "setupOnDragEnterDom(['" + m_detector_file_drop->id() + "']);" );
  m_detector_file_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ detectorUploaded( a, b ); } );

  // Rel-eff config XML override
  m_rel_eff_config_input = m_iso_container->addNew<GroupBox>( WString::tr( "bgw-rel-eff-config-label" ) );
  m_rel_eff_config_input->addStyleClass( "RelEffConfigInputContainer" );

  m_use_rel_eff_config_override = m_rel_eff_config_input->addNew<WCheckBox>(
      WString::tr( "bgw-use-rel-eff-config-override" ) );
  m_use_rel_eff_config_override->addStyleClass( "CbNoLineBreak" );
  m_use_rel_eff_config_override->setChecked( false );
  m_use_rel_eff_config_override->checked().connect( this,
      &BatchGuiIsotopicsByNuclidesWidget::useRelEffConfigOverrideChanged );
  m_use_rel_eff_config_override->unChecked().connect( this,
      &BatchGuiIsotopicsByNuclidesWidget::useRelEffConfigOverrideChanged );

  m_rel_eff_config_file_drop = m_rel_eff_config_input->addNew<WContainerWidget>();
  m_rel_eff_config_file_drop->addStyleClass( "DetectorFileDrop EmptyDetectorUpload" );
  m_rel_eff_config_file_drop->setHidden( true );

  m_rel_eff_config_file_resource = m_rel_eff_config_file_drop->addChild(
      std::make_unique<FileDragUploadResource>() );
  m_rel_eff_config_file_drop->doJavaScript( "BatchInputDropUploadSetup("
      + m_rel_eff_config_file_drop->jsRef() + ", '"
      + m_rel_eff_config_file_resource->url() + "');" );
  doJavaScript( "setupOnDragEnterDom(['" + m_rel_eff_config_file_drop->id() + "']);" );
  m_rel_eff_config_file_resource->fileDrop().connect(
    [this]( const std::string &a, const std::string &b ){ relEffConfigUploaded( a, b ); } );

  // Scalar override comboboxes (each gated by a checkbox)
  WContainerWidget *energy_cal_row = m_iso_container->addNew<WContainerWidget>();
  energy_cal_row->addStyleClass( "OverrideRow" );
  m_override_energy_cal_type = energy_cal_row->addNew<WCheckBox>(
      WString::tr( "bgw-iso-override-energy-cal" ) );
  m_override_energy_cal_type->addStyleClass( "CbNoLineBreak" );
  m_energy_cal_type_combo = energy_cal_row->addNew<WComboBox>();
  m_energy_cal_type_combo->addItem( "NoFit" );
  m_energy_cal_type_combo->addItem( "LinearFit" );
  m_energy_cal_type_combo->addItem( "NonLinearFit" );
  m_energy_cal_type_combo->setHidden( true );
  m_override_energy_cal_type->checked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );
  m_override_energy_cal_type->unChecked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );

  WContainerWidget *fwhm_row = m_iso_container->addNew<WContainerWidget>();
  fwhm_row->addStyleClass( "OverrideRow" );
  m_override_fwhm_form = fwhm_row->addNew<WCheckBox>( WString::tr( "bgw-iso-override-fwhm-form" ) );
  m_override_fwhm_form->addStyleClass( "CbNoLineBreak" );
  m_fwhm_form_combo = fwhm_row->addNew<WComboBox>();
  for( int i = 0; i <= static_cast<int>(RelActCalcAuto::FwhmForm::NotApplicable); ++i )
    m_fwhm_form_combo->addItem( RelActCalcAuto::to_str( static_cast<RelActCalcAuto::FwhmForm>(i) ) );
  m_fwhm_form_combo->setHidden( true );
  m_override_fwhm_form->checked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );
  m_override_fwhm_form->unChecked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );

  WContainerWidget *skew_row = m_iso_container->addNew<WContainerWidget>();
  skew_row->addStyleClass( "OverrideRow" );
  m_override_skew_type = skew_row->addNew<WCheckBox>( WString::tr( "bgw-iso-override-skew-type" ) );
  m_override_skew_type->addStyleClass( "CbNoLineBreak" );
  m_skew_type_combo = skew_row->addNew<WComboBox>();
  for( int i = 0; i < static_cast<int>(PeakDef::SkewType::NumSkewType); ++i )
    m_skew_type_combo->addItem( PeakDef::to_string( static_cast<PeakDef::SkewType>(i) ) );
  m_skew_type_combo->setHidden( true );
  m_override_skew_type->checked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );
  m_override_skew_type->unChecked().connect( this, &BatchGuiIsotopicsByNuclidesWidget::optionsChanged );

  optionsChanged();
}//BatchGuiIsotopicsByNuclidesWidget()


BatchGuiIsotopicsByNuclidesWidget::~BatchGuiIsotopicsByNuclidesWidget()
{
  if( m_detector_file_drop )
    wApp->doJavaScript( "removeOnDragEnterDom(['" + m_detector_file_drop->id() + "']);" );
  if( m_rel_eff_config_file_drop )
    wApp->doJavaScript( "removeOnDragEnterDom(['" + m_rel_eff_config_file_drop->id() + "']);" );
}


std::shared_ptr<const DetectorPeakResponse> BatchGuiIsotopicsByNuclidesWidget::detector() const
{
  if( m_use_detector_override->isChecked() && m_uploaded_detector )
    return m_uploaded_detector;

  if( m_use_current_foreground->isChecked() )
  {
    InterSpec *interspec = InterSpec::instance();
    if( !interspec )
      return nullptr;
    const shared_ptr<SpecMeas> spec_meas = interspec->measurment( SpecUtils::SpectrumType::Foreground );
    if( spec_meas )
      return spec_meas->detector();
  }

  for( Wt::WWidget *child : m_exemplar_file_drop->children() )
  {
    BatchGuiInputSpectrumFile *input_file = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
    const shared_ptr<SpecMeas> spec_meas = input_file ? input_file->spec_meas() : nullptr;
    if( spec_meas )
      return spec_meas->detector();
  }

  return nullptr;
}


void BatchGuiIsotopicsByNuclidesWidget::useDetectorOverrideChanged()
{
  m_detector_file_drop->setHidden( !m_use_detector_override->isChecked() );
  if( !m_use_detector_override->isChecked() )
  {
    m_detector_file_drop->clear();
    m_uploaded_detector.reset();
    if( !m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
      m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  }
  optionsChanged();
}


void BatchGuiIsotopicsByNuclidesWidget::useRelEffConfigOverrideChanged()
{
  m_rel_eff_config_file_drop->setHidden( !m_use_rel_eff_config_override->isChecked() );
  if( !m_use_rel_eff_config_override->isChecked() )
  {
    m_rel_eff_config_file_drop->clear();
    m_uploaded_rel_eff_config.reset();
    if( !m_rel_eff_config_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
      m_rel_eff_config_file_drop->addStyleClass( "EmptyDetectorUpload" );
  }
  optionsChanged();
}


void BatchGuiIsotopicsByNuclidesWidget::detectorUploaded( const std::string &, const std::string & )
{
  const vector<tuple<string, string, bool>> spooled = m_detector_file_resource->takeSpooledFiles();
  if( spooled.empty() )
    return;

  m_detector_file_drop->clear();
  m_uploaded_detector.reset();
  vector<WString> warnings;

  for( const auto &file : spooled )
  {
    const string &display_name = std::get<0>( file );
    const string &path_to_file = std::get<1>( file );
    const bool should_delete = std::get<2>( file );

    string error;
    vector<string> notes;
    shared_ptr<DetectorPeakResponse> drf;
    try
    {
      drf = BatchActivity::init_drf_from_name( path_to_file, "", &notes );
    }catch( std::exception &e )
    {
      // Fall through to DRF-XML parser below.
      error = e.what();
    }
    if( !drf )
      drf = try_parse_drf_xml_file( path_to_file );

    if( !drf )
      warnings.push_back( file_not_used_msg( display_name, path_to_file, error ) );

    if( drf )
    {
      for( const string &note : notes )
        warnings.push_back( WString::tr( "bgw-file-partly-used" ).arg( WString::fromUTF8( display_name ) )
                                                                 .arg( WString::fromUTF8( note ) ) );

      m_uploaded_detector = drf;
      BatchGuiInputFile *input
          = m_detector_file_drop->addNew<BatchGuiInputFile>( display_name, path_to_file, should_delete );
      input->remove_self_request().connect(
          [this]( BatchGuiInputFile *inp ){ handle_remove_detector_upload( inp ); } );
      break;
    }else if( should_delete )
    {
      SpecUtils::remove_file( path_to_file );
    }
  }

  // Clean up any leftover spooled files we didn't use
  for( size_t i = 1; i < spooled.size(); ++i )
  {
    if( get<2>( spooled[i] ) )
      SpecUtils::remove_file( std::get<1>( spooled[i] ) );
  }

  const bool empty = m_detector_file_drop->children().empty();
  if( empty && !m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  else if( !empty && m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_detector_file_drop->removeStyleClass( "EmptyDetectorUpload" );

  show_file_warnings( warnings );
  optionsChanged();
}


void BatchGuiIsotopicsByNuclidesWidget::relEffConfigUploaded( const std::string &, const std::string & )
{
  const vector<tuple<string, string, bool>> spooled = m_rel_eff_config_file_resource->takeSpooledFiles();
  if( spooled.empty() )
    return;

  m_rel_eff_config_file_drop->clear();
  m_uploaded_rel_eff_config.reset();
  vector<WString> warnings;

  for( const auto &file : spooled )
  {
    const string &display_name = std::get<0>( file );
    const string &path_to_file = std::get<1>( file );
    const bool should_delete = std::get<2>( file );

    shared_ptr<RelActCalcAuto::RelActAutoGuiState> state;
    try
    {
      state = BatchRelActAuto::load_state_from_xml_file( path_to_file );
    }catch( std::exception &e )
    {
      // Will fall through and clean up below.
      warnings.push_back( file_not_used_msg( display_name, path_to_file, e.what() ) );
    }

    if( state )
    {
      m_uploaded_rel_eff_config = state;
      BatchGuiInputFile *input
          = m_rel_eff_config_file_drop->addNew<BatchGuiInputFile>( display_name, path_to_file, should_delete );
      input->remove_self_request().connect(
          [this]( BatchGuiInputFile *inp ){ handle_remove_rel_eff_config_upload( inp ); } );
      break;
    }else if( should_delete )
    {
      SpecUtils::remove_file( path_to_file );
    }
  }

  for( size_t i = 1; i < spooled.size(); ++i )
  {
    if( get<2>( spooled[i] ) )
      SpecUtils::remove_file( std::get<1>( spooled[i] ) );
  }

  const bool empty = m_rel_eff_config_file_drop->children().empty();
  if( empty && !m_rel_eff_config_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_rel_eff_config_file_drop->addStyleClass( "EmptyDetectorUpload" );
  else if( !empty && m_rel_eff_config_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_rel_eff_config_file_drop->removeStyleClass( "EmptyDetectorUpload" );

  show_file_warnings( warnings );
  optionsChanged();
}


void BatchGuiIsotopicsByNuclidesWidget::handle_remove_detector_upload( BatchGuiInputFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  m_uploaded_detector.reset();
  if( !m_detector_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_detector_file_drop->addStyleClass( "EmptyDetectorUpload" );
  optionsChanged();
}


void BatchGuiIsotopicsByNuclidesWidget::handle_remove_rel_eff_config_upload( BatchGuiInputFile *input )
{
  if( input && input->parent() )
    input->parent()->removeWidget( input );
  m_uploaded_rel_eff_config.reset();
  if( !m_rel_eff_config_file_drop->hasStyleClass( "EmptyDetectorUpload" ) )
    m_rel_eff_config_file_drop->addStyleClass( "EmptyDetectorUpload" );
  optionsChanged();
}


BatchRelActAuto::Options BatchGuiIsotopicsByNuclidesWidget::getIsotopicsOptions() const
{
  BatchRelActAuto::Options options;

  // Output bookkeeping (cribbed from BatchPeakFitOptions equivalents)
  options.overwrite_output_files = m_overwrite_output_files->isChecked();
  options.write_n42_with_results = m_write_n42_with_results->isChecked();
  options.create_json_output = m_create_json_output->isChecked();

  // The multi-record combo is inherited from BatchGuiPeakFitWidget, and is shown on this pane, so
  //  it has to be carried over into our own options struct.
  options.multi_sample_handling = getPeakFitOptions().multi_sample_handling;

  // Reports - default to "html" per-file + "html" summary; users with custom
  // template uploaders override by checking those checkboxes.
  if( m_html_report->isChecked() )
  {
    options.report_templates.push_back( "html" );
    options.summary_report_templates.push_back( "html" );
  }

  if( m_per_file_custom_report && m_per_file_custom_report->isChecked() )
  {
    for( Wt::WWidget *child : m_per_file_custom_report_container->children() )
    {
      BatchGuiInputFile *f = dynamic_cast<BatchGuiInputFile *>( child );
      if( f )
        options.report_templates.push_back( f->path_to_file() );
    }
  }
  if( m_summary_custom_report && m_summary_custom_report->isChecked() )
  {
    for( Wt::WWidget *child : m_summary_custom_report_container->children() )
    {
      BatchGuiInputFile *f = dynamic_cast<BatchGuiInputFile *>( child );
      if( f )
        options.summary_report_templates.push_back( f->path_to_file() );
    }
  }

  // Background plumbing
  if( m_no_background->isChecked() )
  {
    options.background_subtract = false;
  }else
  {
    const tuple<shared_ptr<const SpecMeas>, string, set<int>> bg = get_background();
    const shared_ptr<const SpecMeas> &bg_meas = std::get<0>( bg );
    if( bg_meas )
    {
      // A copy, as the user can change the file displayed during the analysis
      const shared_ptr<SpecMeas> bg_copy = make_shared<SpecMeas>();
      bg_copy->uniqueCopyContents( *bg_meas );
      
      options.background_subtract_file = std::get<1>( bg );
      options.background_subtract_samples = std::get<2>( bg );
      options.cached_background_subtract_spec = bg_copy;
      options.background_subtract = true;
    }
    // else: leave both unset → defer to exemplar/state
  }

  // Overrides
  if( m_use_detector_override->isChecked() && m_uploaded_detector )
    options.drf_override = m_uploaded_detector;
  if( m_use_rel_eff_config_override->isChecked() && m_uploaded_rel_eff_config )
    options.state_override = m_uploaded_rel_eff_config;

  if( m_override_energy_cal_type->isChecked() )
    options.energy_cal_type = static_cast<RelActCalcAuto::EnergyCalFitType>(
        m_energy_cal_type_combo->currentIndex() );
  if( m_override_fwhm_form->isChecked() )
    options.fwhm_form = static_cast<RelActCalcAuto::FwhmForm>( m_fwhm_form_combo->currentIndex() );
  if( m_override_skew_type->isChecked() )
    options.skew_type = static_cast<PeakDef::SkewType>( m_skew_type_combo->currentIndex() );

  return options;
}


std::pair<bool,Wt::WString> BatchGuiIsotopicsByNuclidesWidget::canDoAnalysis() const
{
  // We deliberately don't call `BatchGuiPeakFitWidget::canDoAnalysis()`: it
  // requires the exemplar to carry peaks, which RelActCalcAuto exemplars don't
  // — they carry a stored `<RelActCalcAuto>` state instead.

  // Either an exemplar with a stored state OR an uploaded rel-eff config XML.
  //  `get_exemplar()` deep-copies the foreground `SpecMeas` (and re-serializes the tool states into
  //  it), and we are called on every `optionsChanged()`, so resolve the state exactly once.
  const bool have_state_override = (m_use_rel_eff_config_override->isChecked()
                                    && m_uploaded_rel_eff_config);
  shared_ptr<RelActCalcAuto::RelActAutoGuiState> resolved_state;
  if( have_state_override )
  {
    resolved_state = m_uploaded_rel_eff_config;
  }else
  {
    const tuple<shared_ptr<SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
    const shared_ptr<SpecMeas> &exemplar = std::get<0>( exemplar_info );
    if( !exemplar )
      return { false, WString::tr("bgw-no-ana-iso-no-state-or-exemplar") };

    unique_ptr<RelActCalcAuto::RelActAutoGuiState> state
                                    = exemplar->getRelActAutoGuiState( std::get<2>( exemplar_info ) );
    if( !state )
      return { false, WString::tr("bgw-no-ana-iso-no-state-in-exemplar") };

    resolved_state.reset( state.release() );
  }//if( have_state_override ) / else

  // Having a state isnt enough - it must actually define a problem.  Just opening the "Isotopics
  //  by nuclides" tool (without configuring it) stores a state with no nuclides and no energy
  //  ranges, and that would otherwise sail through to a doomed batch analysis.
  assert( resolved_state );
  const string why_state_unusable = resolved_state->options.why_not_usable();
  if( !why_state_unusable.empty() )
    return { false, WString::tr("bgw-no-ana-iso-state-not-configured").arg( why_state_unusable ) };

  // Background: must have a usable choice (no-background, current background,
  // or an uploaded background file).  Mirrors the relevant slice of
  // `BatchGuiPeakFitWidget::canDoAnalysis()`.
  bool back_okay = m_no_background->isChecked();
  if( !back_okay && m_use_current_background->isChecked() )
    back_okay = !!( InterSpec::instance()->displayedHistogram( SpecUtils::SpectrumType::Background ) );
  if( !back_okay && !m_use_current_background->isChecked() && !m_no_background->isChecked() )
  {
    for( Wt::WWidget *child : m_background_file_drop->children() )
    {
      BatchGuiInputSpectrumFile *f = dynamic_cast<BatchGuiInputSpectrumFile *>( child );
      if( f && f->spec_meas() )
      {
        back_okay = true;
        break;
      }
    }
  }
  if( !back_okay )
    return { false, WString::tr("bgw-no-ana-peak-fit-bad-background") };

  // A DRF-seeded FWHM method requires a DRF.
  const RelActCalcAuto::FwhmEstimationMethod fwhm_m = resolved_state->options.fwhm_estimation_method;
  const bool needs_drf = ( ( fwhm_m == RelActCalcAuto::FwhmEstimationMethod::FixedToDetectorEfficiency )
                           || ( fwhm_m == RelActCalcAuto::FwhmEstimationMethod::StartingFromDetectorEfficiency ) );

  if( needs_drf && !detector() )
    return { false, WString::tr("bgw-no-ana-iso-need-drf") };

  return { true, WString() };
}


void BatchGuiIsotopicsByNuclidesWidget::optionsChanged()
{
  BatchGuiPeakFitWidget::optionsChanged();

  // The parent's optionsChanged() re-shows several peak-fit-only controls
  // every time it runs (m_show_nonfit_peaks, m_use_existing_background_peaks,
  // m_use_exemplar_energy_cal_for_background, m_peak_*_threshold_container,
  // m_refit_energy_cal).  We hide them in the constructor, but have to hide
  // them here too so they stay hidden across user interactions.
  m_refit_energy_cal->hide();
  m_use_exemplar_energy_cal->hide();
  m_use_exemplar_energy_cal_for_background->hide();
  m_show_nonfit_peaks->hide();
  m_create_csv_output->hide();
  m_concatenate_to_n42->hide();
  m_use_existing_background_peaks->hide();
  if( m_mda_options_container )
    m_mda_options_container->hide();
  if( m_peak_stat_threshold_container )
    m_peak_stat_threshold_container->hide();
  if( m_peak_hypothesis_threshold_container )
    m_peak_hypothesis_threshold_container->hide();

  if( m_energy_cal_type_combo )
    m_energy_cal_type_combo->setHidden( !m_override_energy_cal_type->isChecked() );
  if( m_fwhm_form_combo )
    m_fwhm_form_combo->setHidden( !m_override_fwhm_form->isChecked() );
  if( m_skew_type_combo )
    m_skew_type_combo->setHidden( !m_override_skew_type->isChecked() );
}


void BatchGuiIsotopicsByNuclidesWidget::performAnalysis(
    const vector<tuple<string, string, std::shared_ptr<const SpecMeas>>> &input_files,
    const string &output_dir )
{
  BatchRelActAuto::Options options = getIsotopicsOptions();
  options.output_dir = output_dir;

  const tuple<shared_ptr<SpecMeas>, string, set<int>> exemplar_info = get_exemplar();
  const shared_ptr<SpecMeas> &exemplar = std::get<0>( exemplar_info );
  const string &exemplar_filename = std::get<1>( exemplar_info );
  const set<int> &exemplar_samples = std::get<2>( exemplar_info );

  // Either the exemplar must exist or a state-override must be supplied.
  if( !exemplar && !options.state_override )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("bgw-error-analysis-title"),
                                                WString::tr("bgw-no-exemplar-msg") );
    dialog->addStyleClass( "BatchAnalysisErrorDialog" );
    dialog->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );
    return;
  }

  vector<string> file_names;
  vector<shared_ptr<SpecMeas>> input_files_meas;
  for( size_t i = 0; i < input_files.size(); ++i )
  {
    const string &display_name = std::get<0>( input_files[i] );
    const shared_ptr<const SpecMeas> &spec_meas = std::get<2>( input_files[i] );
    if( !spec_meas )
      continue;
    shared_ptr<SpecMeas> meas_copy = make_shared<SpecMeas>();
    meas_copy->uniqueCopyContents( *spec_meas );
    meas_copy->set_filename( display_name );
    file_names.push_back( display_name );
    input_files_meas.push_back( meas_copy );
  }

  shared_ptr<BatchRelActAuto::Summary> summary_results = make_shared<BatchRelActAuto::Summary>();

  auto error_msg = make_shared<string>();
  // Resolve now, on the session thread: the worker below runs without a `WApplication`, where
  //  `WString::tr(...)` cannot resolve and would yield the literal "??key??".
  const string unknown_error_msg = WString::tr( "bgw-unknown-analysis-error" ).toUTF8();

  SimpleDialog *waiting_dialog = SimpleDialog::make( WString::tr("bgw-performing-work-title"),
                                                      WString::tr("bgw-performing-work-msg") );
  waiting_dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
  //  completion on the worker thread, and copying an observing_ptr there would race the session
  //  thread on Wt::Core::observable's unsynchronized observer list.
  const WidgetUtils::WidgetHandle waiting_dialog_obs( waiting_dialog );

  AppUtils::run_on_ioservice(
    [exemplar_filename, exemplar, exemplar_samples, file_names, input_files_meas,
     options, summary_results, error_msg]()
    {
      try
      {
        BatchRelActAuto::run_in_files( exemplar_filename, exemplar, exemplar_samples,
                                       file_names, input_files_meas, options,
                                       summary_results.get() );
      }catch( std::exception &e )
      {
        *error_msg = e.what();
      }
    },
    [summary_results, error_msg, waiting_dialog_obs]()
    {
      SimpleDialog * const wait_dlg = waiting_dialog_obs.resolve_as<SimpleDialog>();
      if( wait_dlg )
        wait_dlg->done( Wt::DialogCode::Accepted );

      if( !error_msg->empty() )
      {
        show_batch_analysis_error( *error_msg );
        return;
      }

      // Render against the full multi-file summary (handles N>=1 files via the
      // bundled `html-summary` template that walks `data["Files"]`).
      nlohmann::json render_payload = nlohmann::json::parse( summary_results->summary_json );

      // The InjaLogDialog passes us its own `inja::Environment` (built with
      // `BatchInfoLog::get_default_inja_env`, which doesn't know about
      // `default-rel-act-auto-html-multi-file-summary`), so we ignore that and
      // build our own RelActAuto-aware env inside the lambda.
      vector<tuple<WString, string, InjaLogDialog::LogType,
                   function<string(inja::Environment&, const nlohmann::json&)>>> templates;
      templates.push_back( make_tuple(
        WString( "Isotopics Report" ),
        "_iso_summary.html",
        InjaLogDialog::LogType::Html,
        []( inja::Environment &/*ignored*/, const nlohmann::json &data ) -> string {
          inja::Environment my_env = RelActAutoReport::get_default_inja_env( "" );
          return RelActAutoReport::render_template( my_env, data, "html-summary", "" );
        }
      ) );

      InjaLogDialog *dialog = SimpleDialog::make<InjaLogDialog>( WString::tr("bgw-analysis-summary-title"),
                                                                  render_payload, templates );
      dialog->setToolbarVisible( false );
      dialog->show();

      if( !summary_results->warnings.empty() )
      {
        SimpleDialog *warnings_dialog = SimpleDialog::make( WString::tr("bgw-warning-title") );
        warnings_dialog->addStyleClass( "BatchAnalysisWarningDialog" );
        WContainerWidget *contents = warnings_dialog->contents();
        contents->setList( true, false );
        for( const string &warn_msg : summary_results->warnings )
        {
          WContainerWidget *item = contents->addNew<WContainerWidget>();
          item->addNew<WText>( warn_msg );
        }
        warnings_dialog->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );
      }
    } );
}//performAnalysis(...)

#endif // USE_REL_ACT_TOOL


FileConvertOpts::FileConvertOpts()
 : BatchGuiAnaWidget(),
  m_format_menu( nullptr ),
  m_overwrite_output( nullptr ),
  m_sum_for_single_output_types( nullptr ),
  m_sum_all_to_single( nullptr ),
  m_concatenate_all_to_single( nullptr )
{
  addStyleClass( "FileConvertOpts" );

  WContainerWidget *menuHolder = addNew<WContainerWidget>();
  menuHolder->addStyleClass( "SideMenuHolder" );

  m_format_menu = menuHolder->addNew<WMenu>();
  m_format_menu->itemSelected().connect( this, &FileConvertOpts::handleFormatChange );
  m_format_menu->addStyleClass( "SideMenu VerticalNavMenu LightNavMenu FileConvertFormatMenu" );

  const bool isMobile = false;

  Wt::WMessageResourceBundle descrip_bundle;
  if( !isMobile )
  {
    const string docroot = wApp->docRoot();
    const string bundle_file = SpecUtils::append_path(docroot, "InterSpec_resources/app_text/spectrum_file_format_descriptions" );
    descrip_bundle.use(bundle_file,true);
  }//if( !isMobile )


  auto addFormatItem = [this, &descrip_bundle, isMobile]( const char *label, SpecUtils::SaveSpectrumAsType type ){
    WMenuItem *item = m_format_menu->addItem( label );
    item->clicked().connect( this, [this, item](){ right_select_item( m_format_menu, item ); } );
    item->setData( reinterpret_cast<void *>(type) );

    if( !isMobile )
    {
      // Note: with Wt 4, `resolveKey(...)` takes the locale, and returns the result
      const Wt::LocalizedString resolved = descrip_bundle.resolveKey( Wt::WLocale::currentLocale(), label );
      if( resolved.success )
      {
        string description = resolved.value;
        SpecUtils::trim( description );

        description = Wt::Utils::htmlEncode( description, Wt::Utils::HtmlEncodingFlag::EncodeNewLines );

        WImage *img = item->addNew<WImage>();
        img->setImageLink(Wt::WLink("InterSpec_resources/images/help_minimal.svg") );
        img->setStyleClass("Wt-icon");
        img->decorationStyle().setCursor( Wt::Cursor::WhatsThis );
        img->setFloatSide( Wt::Side::Right );

        HelpSystem::attachToolTipOn( img, description, true,
                                    HelpSystem::ToolTipPrefOverride::AlwaysShow );
      }//if( we have the description of the file )
    }//if( !isMobile )
  };//addFormatItem lambda
  
  
  addFormatItem( "N42-2012", SpecUtils::SaveSpectrumAsType::N42_2012 );
  addFormatItem( "N42-2006", SpecUtils::SaveSpectrumAsType::N42_2006 );
  addFormatItem( "CHN", SpecUtils::SaveSpectrumAsType::Chn );
  addFormatItem( "IAEA SPE", SpecUtils::SaveSpectrumAsType::SpeIaea );
  addFormatItem( "CSV", SpecUtils::SaveSpectrumAsType::Csv );
  addFormatItem( "TXT", SpecUtils::SaveSpectrumAsType::Txt );
  addFormatItem( "PCF", SpecUtils::SaveSpectrumAsType::Pcf );
  addFormatItem( "ASC", SpecUtils::SaveSpectrumAsType::Asc );
  addFormatItem( "CNF", SpecUtils::SaveSpectrumAsType::Cnf );
  addFormatItem( "SPC (int)", SpecUtils::SaveSpectrumAsType::SpcBinaryInt );
  addFormatItem( "SPC (float)", SpecUtils::SaveSpectrumAsType::SpcBinaryFloat );
  addFormatItem( "SPC (ascii)", SpecUtils::SaveSpectrumAsType::SpcAscii );
  addFormatItem( "TKA", SpecUtils::SaveSpectrumAsType::Tka );
  addFormatItem( "GR-130", SpecUtils::SaveSpectrumAsType::ExploraniumGr130v0 );
  addFormatItem( "GR-135", SpecUtils::SaveSpectrumAsType::ExploraniumGr135v2 );
#if( SpecUtils_ENABLE_D3_CHART )
  addFormatItem( "HTML", SpecUtils::SaveSpectrumAsType::HtmlD3 );
#endif
#if( USE_QR_CODES )
  addFormatItem( "URI", SpecUtils::SaveSpectrumAsType::Uri );
#endif
  
  WContainerWidget *opts = addNew<WContainerWidget>();
  opts->addStyleClass( "FileConvertOptsOptions" );

  WText *txt = opts->addNew<WText>( WString::tr("bgw-info-will-convert-file-type") );
  txt->setInline( false );
  txt->addStyleClass( "FileConvertOptsTitle" );


  m_overwrite_output = opts->addNew<WCheckBox>( WString::tr("bgw-overwrite-output-cb") );
  m_overwrite_output->addStyleClass( "CbNoLineBreak" );
  m_overwrite_output->checked().connect( this, &FileConvertOpts::optionsChanged );

  m_sum_for_single_output_types = opts->addNew<WCheckBox>( WString::tr("bgw-sum-multirecord-to-single") );
  m_sum_for_single_output_types->addStyleClass( "CbNoLineBreak" );
  m_sum_for_single_output_types->hide();
  m_sum_for_single_output_types->checked().connect( this, &FileConvertOpts::optionsChanged );

  m_sum_all_to_single = opts->addNew<WCheckBox>( WString::tr("bgw-sum-all-to-single") );
  m_sum_all_to_single->addStyleClass( "CbNoLineBreak" );
  m_sum_all_to_single->checked().connect( this, &FileConvertOpts::handleSumAllChanged );
  m_sum_all_to_single->unChecked().connect( this, &FileConvertOpts::handleSumAllChanged );

  m_concatenate_all_to_single = opts->addNew<WCheckBox>( WString::tr("bgw-concatenate-all-to-single") );
  m_concatenate_all_to_single->addStyleClass( "CbNoLineBreak" );
  m_concatenate_all_to_single->hide();
  m_concatenate_all_to_single->checked().connect( this, &FileConvertOpts::handleConcatenateAllChanged );
  m_concatenate_all_to_single->unChecked().connect( this, &FileConvertOpts::handleConcatenateAllChanged );

  WText *spacer = opts->addNew<WText>( "&nbsp;" );
  spacer->addStyleClass( "FileOptSpacer" );

  m_format_menu->select( 0 );
  handleFormatChange();
}//


FileConvertOpts::~FileConvertOpts()
{
  
}

void FileConvertOpts::handleFormatChange()
{
  const SpecUtils::SaveSpectrumAsType save_type = currentSaveType();
  const uint16_t max_records = max_records_in_save_type( save_type, nullptr );
  const bool is_multi_record = (max_records > 3);
  const bool sum_all = (m_sum_all_to_single && m_sum_all_to_single->isChecked());
  const bool concat_all = (m_concatenate_all_to_single && m_concatenate_all_to_single->isChecked());

  // Per-file multi-record sum: hide for multi-record formats, or when either "all files" option is active
  if( m_sum_for_single_output_types )
    m_sum_for_single_output_types->setHidden( is_multi_record || sum_all || concat_all );

  // Concatenate option only makes sense for multi-record output formats
  if( m_concatenate_all_to_single )
  {
    m_concatenate_all_to_single->setHidden( !is_multi_record );
    if( !is_multi_record && m_concatenate_all_to_single->isChecked() )
      m_concatenate_all_to_single->setChecked( false );
  }

  optionsChanged();
}//void FileConvertOpts::handleFormatChange()


void FileConvertOpts::handleSumAllChanged()
{
  if( m_sum_all_to_single->isChecked() && m_concatenate_all_to_single )
    m_concatenate_all_to_single->setChecked( false );

  handleFormatChange();
}//void FileConvertOpts::handleSumAllChanged()


void FileConvertOpts::handleConcatenateAllChanged()
{
  if( m_concatenate_all_to_single->isChecked() && m_sum_all_to_single )
    m_sum_all_to_single->setChecked( false );

  handleFormatChange();
}//void FileConvertOpts::handleConcatenateAllChanged()


SpecUtils::SaveSpectrumAsType FileConvertOpts::currentSaveType() const
{
  const WMenuItem * const currentFormatItem = m_format_menu->currentItem();
  assert( currentFormatItem );
  
  if( currentFormatItem )
  {
    const uint64_t data = reinterpret_cast<uint64_t>( currentFormatItem->data() );
    assert( data < static_cast<int>(SpecUtils::SaveSpectrumAsType::NumTypes) );
    return SpecUtils::SaveSpectrumAsType( data );
  }//if( currentFormatItem )
  
  return SpecUtils::SaveSpectrumAsType::N42_2012;
}//SpecUtils::SaveSpectrumAsType currentSaveType() const;


void FileConvertOpts::performAnalysis( const vector<tuple<string, string, shared_ptr<const SpecMeas>>> &input_files,
                               const string &output_dir )
{
  vector<string> warnings;

  const SpecUtils::SaveSpectrumAsType save_type = currentSaveType();
  const bool overwrite = m_overwrite_output->isChecked();
  const bool sum_multi = m_sum_for_single_output_types->isChecked();
  const bool sum_all = m_sum_all_to_single->isChecked();
  const bool concat_all = m_concatenate_all_to_single->isChecked();
  const string output_ext = SpecUtils::suggestedNameEnding( save_type );

  if( sum_all )
  {
    // Sum all input files into a single spectrum, then write one output file.
    try
    {
      shared_ptr<SpecUtils::Measurement> running_sum;

      for( size_t i = 0; i < input_files.size(); ++i )
      {
        const shared_ptr<const SpecMeas> &spec = get<2>( input_files[i] );
        if( !spec )
          continue;

        // Sum all measurements within this file into one spectrum
        const set<int> &samples = spec->sample_numbers();
        const vector<string> &dets = spec->detector_names();
        shared_ptr<SpecUtils::Measurement> file_sum =
          spec->sum_measurements( samples, dets, shared_ptr<const SpecUtils::EnergyCalibration>{} );
        if( !file_sum )
          continue;

        if( !running_sum )
        {
          running_sum = file_sum;
        }else
        {
          // Combine running sum with this files sum using a temporary SpecMeas,
          //  so sum_measurements handles any energy calibration differences.
          SpecUtils::SpecFile temp;
          shared_ptr<SpecUtils::Measurement> m1 = make_shared<SpecUtils::Measurement>( *running_sum );
          m1->set_sample_number( 1 );
          shared_ptr<SpecUtils::Measurement> m2 = make_shared<SpecUtils::Measurement>( *file_sum );
          m2->set_sample_number( 2 );
          temp.add_measurement( m1, false );
          temp.add_measurement( m2, false );
          temp.cleanup_after_load();

          const set<int> all_samples = temp.sample_numbers();
          const vector<string> all_dets = temp.detector_names();
          running_sum =
            temp.sum_measurements( all_samples, all_dets, shared_ptr<const SpecUtils::EnergyCalibration>{} );
        }
      }//for( size_t i = 0; i < input_files.size(); ++i )

      if( running_sum )
      {
        SpecUtils::SpecFile summed;
        running_sum->set_sample_number( 1 );
        summed.add_measurement( running_sum, true );

        const string outputname = SpecUtils::append_path( output_dir, "summed." + output_ext );

        if( SpecUtils::is_file( outputname ) && !overwrite )
        {
          warnings.push_back( "Not overwriting existing '" + outputname + "'" );
        }else
        {
          if( SpecUtils::is_file( outputname ) && !SpecUtils::remove_file( outputname ) )
            warnings.push_back( "Failed to delete existing file '" + outputname + "'" );
          else
            summed.write_to_file( outputname, save_type );
        }
      }else
      {
        warnings.push_back( "No valid spectra found to sum." );
      }
    }catch( std::exception &e )
    {
      warnings.push_back( "Error summing files: " + string( e.what() ) );
    }
  }else if( concat_all )
  {
    // Concatenate all input files into a single output file, preserving individual records.
    try
    {
      SpecMeas concatenated;
      int current_sample = 0;

      for( size_t i = 0; i < input_files.size(); ++i )
      {
        const string &display_name = get<0>( input_files[i] );
        const shared_ptr<const SpecMeas> &spec = get<2>( input_files[i] );
        if( !spec )
          continue;

        const string source_filename = SpecUtils::filename( display_name );

        for( const shared_ptr<const SpecUtils::Measurement> &m : spec->measurements() )
        {
          shared_ptr<SpecUtils::Measurement> new_meas = make_shared<SpecUtils::Measurement>( *m );
          current_sample += 1;
          new_meas->set_sample_number( current_sample );

          const string orig_title = new_meas->title();
          if( orig_title.empty() )
            new_meas->set_title( source_filename );
          else
            new_meas->set_title( source_filename + " - " + orig_title );

          concatenated.add_measurement( new_meas, false );
        }//for( each measurement in file )
      }//for( size_t i = 0; i < input_files.size(); ++i )

      concatenated.cleanup_after_load( SpecUtils::SpecFile::ReorderSamplesByTime );

      const string outputname = SpecUtils::append_path( output_dir, "concatenated." + output_ext );

      if( SpecUtils::is_file( outputname ) && !overwrite )
      {
        warnings.push_back( "Not overwriting existing '" + outputname + "'" );
      }else
      {
        if( SpecUtils::is_file( outputname ) && !SpecUtils::remove_file( outputname ) )
          warnings.push_back( "Failed to delete existing file '" + outputname + "'" );
        else
          concatenated.write_to_file( outputname, save_type );
      }
    }catch( std::exception &e )
    {
      warnings.push_back( "Error concatenating files: " + string( e.what() ) );
    }
  }else
  {
    // Per-file conversion (existing behavior)
    for( size_t index = 0; index < input_files.size(); ++index )
    {
      const string &display_name = get<0>( input_files[index] );
      const string &path_to_file = get<1>( input_files[index] );
      const shared_ptr<const SpecMeas> &spec_meas = get<2>( input_files[index] );
      assert( spec_meas );
      if( !spec_meas )
        continue;

      try
      {
        const uint16_t max_records = max_records_in_save_type( save_type, spec_meas );

        const string orig_leaf_name = SpecUtils::filename( display_name );
        const string orig_ext = SpecUtils::file_extension( orig_leaf_name );
        const string leaf_name = ((orig_ext.size() > 0) && (orig_ext.size() <= 4) && (orig_ext.size() < orig_leaf_name.size()))
          ? orig_leaf_name.substr( 0, orig_leaf_name.size() - orig_ext.size() )
          : orig_leaf_name;
        const string base_filename = SpecUtils::append_path( output_dir, leaf_name );

        const size_t num_records = spec_meas->num_measurements();
        if( num_records > max_records )
        {
          if( sum_multi )
          {
            const string outputname = base_filename + "." + output_ext;
            spec_meas->write_to_file( outputname, save_type );
          }else
          {
            vector<shared_ptr<const SpecUtils::Measurement>> meass = spec_meas->measurements();
            for( size_t record_num = 0; record_num < meass.size(); ++record_num )
            {
              const shared_ptr<const SpecUtils::Measurement> &m = meass[record_num];

              const string outputname = base_filename + "_" + std::to_string( record_num ) + "." + output_ext;
              const bool is_file = SpecUtils::is_file( outputname );

              if( SpecUtils::is_file( outputname ) && !overwrite )
              {
                warnings.push_back( "Not overwriting existing '" + outputname + "'" );
              }else
              {
                if( is_file && !SpecUtils::remove_file( outputname ) )
                  warnings.push_back( "Failed to delete existing file '" + outputname + "'" );

                spec_meas->write_to_file( outputname, {m->sample_number()}, {m->detector_name()}, save_type );
              }
            }//for( size_t record_num = 0; record_num < meass.size(); ++record_num )
          }//if( sum_multi ) / else
        }else
        {
          const string outputname = base_filename + "." + output_ext;
          const bool is_file = SpecUtils::is_file( outputname );

          if( SpecUtils::is_file( outputname ) && !overwrite )
          {
            warnings.push_back( "Not overwriting existing '" + outputname + "'" );
          }else
          {
            if( is_file && !SpecUtils::remove_file( outputname ) )
              warnings.push_back( "Failed to delete existing file '" + outputname + "'" );

            spec_meas->write_to_file( outputname, save_type );
          }
        }//if( num_records > max_records ) / else

      }catch( std::exception &e )
      {
        warnings.push_back( "Unexpected error writing file '" + display_name + "': " + string( e.what() ) );
      }
    }//for( size_t index = 0; index < input_files.size(); ++index )
  }//if( sum_all ) / else if( concat_all ) / else


  SimpleDialog *dialog = SimpleDialog::make( WString::tr( "bgw-analysis-summary-title" ) );
  dialog->addStyleClass( "BatchAnalysisResultDialog" );

  if( warnings.empty() )
  {
    dialog->contents()->addNew<WText>( "File conversion complete." );
  }else
  {
    dialog->addStyleClass( "BatchAnalysisWarningDialog" );

    WContainerWidget *contents = dialog->contents();
    contents->setList( true, false );
    for( const string &warn_msg : warnings )
    {
      WContainerWidget *item = contents->addNew<WContainerWidget>();
      item->addNew<WText>( warn_msg );
    }
  }//if( warnings.empty() ) / else

  dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
}//void FileConvertOpts::performAnalysis(...)

  
pair<bool,Wt::WString> FileConvertOpts::canDoAnalysis() const
{
  return {true, ""};
}//pair<bool,Wt::WString> FileConvertOpts::canDoAnalysis() const


void FileConvertOpts::optionsChanged()
{
  const pair<bool,WString> ana_stat = canDoAnalysis();

  m_canDoAnalysis.emit( ana_stat.first, ana_stat.second );
}//void optionsChanged()
