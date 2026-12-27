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

#include <sstream>
#include <string>
#include <vector>

#include <boost/regex.hpp>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WSlider.h>
#include <Wt/WLineEdit.h>
#include <Wt/WComboBox.h>
#include <Wt/WTableCell.h>
#include <Wt/WMenuItem.h>
#include <Wt/WTabWidget.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WInPlaceEdit.h>
#include <Wt/WTableColumn.h>
#include <Wt/WStringStream.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WDoubleValidator.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WCssDecorationStyle.h>

#if( !USE_GOOGLE_MAP && !USE_LEAFLET_MAP )
#include <Wt/WAnchor.h>
#endif
                                   
// Disable streamsize <=> size_t warnings in boost
#pragma warning(disable:4244)

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/BatchSampleSelect.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/RefSpectraWidget.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/CompactFileManager.h"
#if( !ANDROID && !IOS )
#include "InterSpec/FileDragUploadResource.h"
#endif

using namespace Wt;
using namespace std;

#if( USE_BATCH_GUI_TOOLS )
namespace
{
  /** Whether the "batch tool" link should be offered for `meas`.

   The link is for files that hold several separate foreground measurements - i.e., where the user
   likely wants each measurement analyzed as if it were its own file.  Passthrough/search-mode
   files are excluded; their records are time-slices of one measurement, not separate items.
   */
  bool should_show_batch_tool_link( const shared_ptr<const SpecMeas> &meas )
  {
    // Cheap rejections first; this runs on every sample-number change.
    if( !meas || meas->passthrough() || (meas->sample_numbers().size() < 3) )
      return false;

    BatchSampleSelect::Options opts;
    opts.allow_lone_background_fallback = false;
    opts.mix_unknown_with_foreground = true;

    return (BatchSampleSelect::candidate_foreground_samples( *meas, opts ).size() >= 3);
  }//bool should_show_batch_tool_link( const shared_ptr<const SpecMeas> & )
}//namespace
#endif //USE_BATCH_GUI_TOOLS


CompactFileManager::CompactFileManager( SpecMeasManager *fileManager,
                                        InterSpec *hostViewer,
                                        CompactFileManager::DisplayMode mode )
  : WContainerWidget(),
    m_spectrumLineLegend{ nullptr },
    m_selects{ nullptr },
    m_displayedPreTexts{ nullptr },
    m_displayedPostTexts{ nullptr },
    m_sampleDivs{ nullptr },
    m_displaySampleNumEdits{ nullptr },
    m_nextSampleNumButtons{ nullptr },
    m_prevSampleNumButtons{ nullptr },
    m_scaleValueRow{ nullptr },
    m_scaleValueTxt{ nullptr },
    m_rescaleByLiveTime{ nullptr },
    m_clearFileSelection{ nullptr },
    m_previousSampleTxt{ WString() },
    m_titleRows{ nullptr },
    m_titleEdits{ nullptr },
    m_summaryTables{ nullptr },
    m_showRidIdResult{ nullptr },
    m_showImage{ nullptr },
    m_moreInfoBtn{ nullptr },
    m_swapBackgroundWithForegroundBtn{ nullptr },
    m_swapSecondaryWithForegroundBtn{ nullptr },
    m_files( fileManager->model() ),
    m_interspec( hostViewer ),
    m_fullFileManager( fileManager ),
    m_displayMode( mode )
{
  wApp->useStyleSheet( "InterSpec_resources/CompactFileManager.css" );
  
  addStyleClass( "CompactFileManager" );

  auto app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  app->useMessageResourceBundle( "CompactFileManager" );
      
#if (USE_DB_TO_STORE_SPECTRA)
  std::shared_ptr<DataBaseUtils::DbSession> sql = hostViewer->sql();
#endif
  
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", hostViewer );
  
  WTabWidget *tabWidget = nullptr;
  WGridLayout *tabbedLayout = nullptr;
  switch( m_displayMode )
  {
    case LeftToRight:
      // We will use CSS Grid layout to position the Foreground/Background/Secondary portions
      addStyleClass( "LeftToRight" );
    break;
      
    case Tabbed:
    {
      // We will use a tabbed widget to hold Foreground/Background/Secondary separately
      tabbedLayout = setLayout( std::make_unique<WGridLayout>() );
      addStyleClass( "Tabbed" );
      tabWidget = tabbedLayout->addWidget( std::make_unique<WTabWidget>(), 0, 0 );
      tabbedLayout->setContentsMargins( 0, 0, 0, 0 );
      tabbedLayout->setRowStretch( 0, 1 );
    }
    break;
  }//switch( m_displayMode )
  
  const char *val_regex = "(\\-?\\d+\\s*((\\-|to|through)\\s*\\d+)?,*\\s*)+";
  auto validatorOwner = std::make_shared<WRegExpValidator>( val_regex );
  WRegExpValidator *validator = validatorOwner.get();
  validator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  
  for( int j = 0; j < 3; ++j )
  {
    WContainerWidget *wrapper = nullptr;

    switch( m_displayMode )
    {
      case LeftToRight:
        wrapper = addNew<WContainerWidget>();
        break;

      case Tabbed:
      {
        const char *tablabel = 0;
        switch( j )
        {
          case 0: tablabel = "Foreground"; break;
          case 1: tablabel = "Background"; break;
          case 2: tablabel = "Secondary";  break;
        }//switch( i )

        WMenuItem *tabItem = tabWidget->addTab( std::make_unique<WContainerWidget>(), WString::tr(tablabel), Wt::ContentLoading::Eager );
        wrapper = dynamic_cast<WContainerWidget *>( tabItem->contents() );
        break;
      }//case Tabbed:
    }//switch( m_displayMode )

    wrapper->addStyleClass( "DispType" );
    
    SpecUtils::SpectrumType type;
    WLabel *label = NULL;
    const char *style = "";
    const char *txtKey = "";
    
    switch( j )
    {
      case 0:
        type = SpecUtils::SpectrumType::Foreground;
        txtKey = "foreground-label";
        style = "Foreground";
      break;
      
      case 1:
        type = SpecUtils::SpectrumType::Background;
        style = "Background";
        txtKey = "background-label";
      break;
      
      case 2:
        type = SpecUtils::SpectrumType::SecondForeground;
        style = "Secondary";
        txtKey = "secondary-label";
      break;
    }//switch( i )
    
    wrapper->addStyleClass( style );
    
    // Create new row (we are in a flex layout), and put label to left, and SVG all the way to the right
    WContainerWidget *titleRow = wrapper->addNew<WContainerWidget>();
    titleRow->addStyleClass( "TitleRow" );

    label = titleRow->addNew<WLabel>( WString::tr(txtKey) );

    const string svg_style = "CompactFMSpecLine" + string(style);
    const string svg_content =
    string(R"(<svg width="12" height="12" xmlns="http://www.w3.org/2000/svg">
      <rect width="16" height="16" class="CompactFMLegBackground" />
      <line x1="2" y1="8" x2="14" y2="8" class="CompactFMLegLine )" + svg_style + R"(" />
    </svg>)");


    const int typeindex = static_cast<int>(type);

    m_spectrumLineLegend[typeindex] = titleRow->addNew<WText>( svg_content, TextFormat::XHTML );
    m_spectrumLineLegend[typeindex]->addStyleClass( "SpecLeg" );
    m_spectrumLineLegend[typeindex]->hide();

    WContainerWidget *comboRow = wrapper->addNew<WContainerWidget>();
    comboRow->addStyleClass( "SpecFileSelectRow" );
    m_selects[typeindex] = comboRow->addNew<WComboBox>();
    m_selects[typeindex]->setInline( false );
    m_selects[typeindex]->addStyleClass( "SpecFileSelect" );
    m_selects[typeindex]->setNoSelectionEnabled( true );
    m_selects[typeindex]->setCurrentIndex( -1 );
    m_selects[typeindex]->activated().connect( this, [this, type]( int row ){ handleFileChangeRequest( row, type ); } );
    m_clearFileSelection[typeindex] = comboRow->addNew<WPushButton>();
    m_clearFileSelection[typeindex]->addStyleClass( "closeicon-wtdefault" );
    m_clearFileSelection[typeindex]->setHiddenKeepsGeometry( true );
    m_clearFileSelection[typeindex]->hide();
    HelpSystem::attachToolTipOn( m_clearFileSelection[typeindex], WString::tr("cfm-tt-clear-spectrum"), showToolTips );
    m_clearFileSelection[typeindex]->clicked().connect( this, [this, type](){ handleClearFileSelection( type ); } );

    m_sampleDivs[typeindex] = wrapper->addNew<WContainerWidget>();
    m_sampleDivs[typeindex]->setStyleClass( "SampleSelectRow" );

    m_prevSampleNumButtons[typeindex] = m_sampleDivs[typeindex]->addNew<WContainerWidget>();
    m_prevSampleNumButtons[typeindex]->setStyleClass( "PrevSampleNum" );

    m_prevSampleNumButtons[typeindex]->clicked().connect(
                 [this, type](){ handleUserIncrementSampleNum( type, false ); } );

    m_displayedPreTexts[typeindex] = m_sampleDivs[typeindex]->addNew<WText>();
    WLineEdit *edit = m_sampleDivs[typeindex]->addNew<WLineEdit>();
    edit->addStyleClass( "SampleNumInput" );
    edit->setValidator( validatorOwner );
    edit->setAutoComplete( false );
#if( BUILD_AS_OSX_APP || IOS )
    edit->setAttributeValue( "autocorrect", "off" );
    edit->setAttributeValue( "spellcheck", "off" );
#endif
    edit->setTextSize( 6 );

    HelpSystem::attachToolTipOn( edit, WString::tr("cfm-tt-sample-num"), showToolTips );

    m_displaySampleNumEdits[typeindex] = edit;


    m_displayedPostTexts[typeindex] = m_sampleDivs[typeindex]->addNew<WText>();
    m_nextSampleNumButtons[typeindex] = m_sampleDivs[typeindex]->addNew<WContainerWidget>();
    m_nextSampleNumButtons[typeindex]->addStyleClass( "NextNextSample" );


    m_nextSampleNumButtons[typeindex]->clicked().connect(
                 [this, type](){ handleUserIncrementSampleNum( type, true ); } );

    m_displaySampleNumEdits[typeindex]->enterPressed().connect(
                 [this, type](){ handleUserChangeSampleNum( type ); } );

    m_displaySampleNumEdits[typeindex]->blurred().connect(
                 [this, type](){ handleSampleNumEditBlur( type ); } );

    //m_sampleDivs[typeindex]->setHiddenKeepsGeometry( true );


    // The title (shown as plain text); click it to edit - Enter or leaving the field saves, Esc cancels.
    m_titleRows[typeindex] = wrapper->addNew<WContainerWidget>();
    m_titleRows[typeindex]->addStyleClass( "SpecTitle" );
    WText *titleLabel = m_titleRows[typeindex]->addNew<WText>( WString::tr("cfm-title-label") );
    titleLabel->addStyleClass( "SpecTitleLabel" );
    // Note: the default WInPlaceEdit constructor leaves its "is empty" state uninitialized.
    m_titleEdits[typeindex] = m_titleRows[typeindex]->addNew<WInPlaceEdit>( WString() );
    m_titleEdits[typeindex]->addStyleClass( "SpecTitleEdit" );
    m_titleEdits[typeindex]->setButtonsEnabled( false );
    m_titleEdits[typeindex]->setPlaceholderText( WString::tr("cfm-title-placeholder") );
    m_titleEdits[typeindex]->textWidget()->addStyleClass( "SpecTitleTxt" );
    m_titleEdits[typeindex]->textWidget()->decorationStyle().setCursor( Cursor::IBeam );
    m_titleEdits[typeindex]->lineEdit()->addStyleClass( "SpecTitleInput" );
    m_titleEdits[typeindex]->valueChanged().connect( this, [this, type]( const WString &title ){
      handleTitleEdited( type, title );
    } );
    m_titleRows[typeindex]->hide();

    // Add in a empty div that flex-stretches to force the table down
    WContainerWidget *stretcher = wrapper->addNew<WContainerWidget>();
    stretcher->addStyleClass( "StretcherRow" );

    m_summaryTables[typeindex] = wrapper->addNew<WTable>();
    m_summaryTables[typeindex]->addStyleClass( "SummaryTable" );
    m_summaryTables[typeindex]->hide();

    stretcher = wrapper->addNew<WContainerWidget>();
    stretcher->addStyleClass( "StretcherRow" );

    WContainerWidget *bottomrow = wrapper->addNew<WContainerWidget>();
    bottomrow->addStyleClass( "BottomRow" );
    
    m_scaleValueRow[typeindex] = bottomrow->addNew<WContainerWidget>();
    m_scaleValueRow[typeindex]->addStyleClass( "ScaleFactorRow" );

    if( type == SpecUtils::SpectrumType::Foreground )
    {
      m_scaleValueTxt[typeindex] = nullptr;
      m_rescaleByLiveTime[typeindex] = nullptr;
    }else
    {
      WLabel *label = m_scaleValueRow[typeindex]->addNew<WLabel>( WString::tr("cfm-scale-factor-label") );
      m_scaleValueTxt[typeindex] = m_scaleValueRow[typeindex]->addNew<NativeFloatSpinBox>();
      label->setBuddy( m_scaleValueTxt[typeindex] );
      //m_scaleValueTxt[typeindex]->setSingleStep(0.1);
      m_scaleValueTxt[typeindex]->setSpinnerHidden( true );
      m_scaleValueTxt[typeindex]->setRange( 0.0, 1000000.0 );
      m_scaleValueTxt[typeindex]->addStyleClass( "SpecNormTxt" );
      m_scaleValueTxt[typeindex]->setFormatString( "%.4G" );
      m_scaleValueTxt[typeindex]->valueChanged().connect( this, [this, type](){ handleUserEnterdScaleFactor( type ); } );
      m_scaleValueTxt[typeindex]->mouseWheel().connect( this, [this, type]( WMouseEvent e ){ handleUserEnterdScaleFactorWheel( type, e ); } );

      HelpSystem::attachToolTipOn( m_scaleValueTxt[typeindex], WString::tr("cfm-tt-scale-factor"), showToolTips );


      m_rescaleByLiveTime[typeindex] = m_scaleValueRow[typeindex]->addNew<WPushButton>( WString::tr("cfm-norm-btn") );
      m_rescaleByLiveTime[typeindex]->hide();
      m_rescaleByLiveTime[typeindex]->clicked().connect( this, [this, type](){ handleRenormalizeByLIveTime( type ); } );
      m_scaleValueTxt[typeindex]->disable();
    }//if( type == SpecUtils::SpectrumType::Foreground ) / else

    WContainerWidget *btndiv = bottomrow->addNew<WContainerWidget>();
    btndiv->addStyleClass( "InfoBtns" );

    m_showRidIdResult[typeindex] = btndiv->addNew<WPushButton>( WString::tr("cfm-show-rid-result-btn") );
    m_showRidIdResult[typeindex]->addStyleClass( "LinkBtn MoreInfoBtn" );
    m_showRidIdResult[typeindex]->clicked().connect( this, [this, type](){ m_interspec->showRiidResults( type ); } );
    //HelpSystem::attachToolTipOn( m_showRidIdResult[typeindex], WString::tr("app-mi-tt-view-rid"), showToolTips );
    m_showRidIdResult[typeindex]->hide();

    m_showImage[typeindex] = btndiv->addNew<WPushButton>( WString::tr("cfm-show-image-btn") );
    m_showImage[typeindex]->addStyleClass( "LinkBtn MoreInfoBtn" );
    m_showImage[typeindex]->clicked().connect( this, [this, type](){ m_interspec->showMultimedia( type ); } );
    //HelpSystem::attachToolTipOn( m_showImage[typeindex], WString::tr("app-mi-tt-view-img"), showToolTips );
    m_showImage[typeindex]->hide();

#if( USE_BATCH_GUI_TOOLS )
    m_batchToolBtn[typeindex] = btndiv->addNew<WPushButton>( WString::tr("cfm-batch-tool-btn") );
    m_batchToolBtn[typeindex]->addStyleClass( "LinkBtn MoreInfoBtn" );
    m_batchToolBtn[typeindex]->clicked().connect( this, [this,type](){ handleShowBatchTool( type ); } );
    HelpSystem::attachToolTipOn( m_batchToolBtn[typeindex], WString::tr("cfm-tt-batch-tool-btn"), showToolTips );
    m_batchToolBtn[typeindex]->hide();
    m_batchToolBtnMemo[typeindex] = BatchToolBtnMemo{};
#endif

    m_moreInfoBtn[typeindex] = btndiv->addNew<WPushButton>( WString::tr("cfm-more-info-btn") );
    m_moreInfoBtn[typeindex]->addStyleClass( "LinkBtn MoreInfoBtn" );
    m_moreInfoBtn[typeindex]->clicked().connect( this, [this, type](){ m_interspec->showFileMetaInfoTool( type ); } );
    m_moreInfoBtn[typeindex]->hide();

    //Lets add in a few more customizations based on the display type
    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:
      {
        WContainerWidget *outerContainer = (m_displayMode == LeftToRight) ? this : wrapper;
        WContainerWidget *foregroundBtns = outerContainer->addNew<WContainerWidget>();
        foregroundBtns->addStyleClass( "CompactManagerButtons" );

        //Foreground, add in Manager and Library buttons for quick access
        WContainerWidget *helpBtn = foregroundBtns->addNew<WContainerWidget>();
        helpBtn->addStyleClass( "Wt-icon ContentHelpBtn" );
        helpBtn->clicked().connect( this, [](){ HelpSystem::createHelpWindow( "compact-file-manager" ); } );

        WPushButton *fileManagerBtn = foregroundBtns->addNew<WPushButton>( WString::tr("app-mi-file-manager") );
        fileManagerBtn->clicked().connect( m_interspec->fileManager(), &SpecMeasManager::startSpectrumManager );
        fileManagerBtn->addStyleClass( "LinkBtn" );
#if( USE_DB_TO_STORE_SPECTRA )
        WPushButton *prevSpectraBtn = foregroundBtns->addNew<WPushButton>( WString::tr("app-mi-file-prev") );
        prevSpectraBtn->clicked().connect( m_interspec->fileManager(), &SpecMeasManager::browsePrevSpectraAndStatesDb );
        prevSpectraBtn->addStyleClass( "LinkBtn" );
#endif
        break;
      }//case SpecUtils::SpectrumType::Foreground:

      case SpecUtils::SpectrumType::SecondForeground:
      {
        WContainerWidget *outerContainer = (m_displayMode == LeftToRight) ? this : wrapper;
        WContainerWidget *secondaryBtns = outerContainer->addNew<WContainerWidget>();
        secondaryBtns->addStyleClass( "SecondForegroundBtns" );

        m_swapSecondaryWithForegroundBtn = secondaryBtns->addNew<WPushButton>( WString::tr("cfm-swap-secondary-with-foreground-btn") );
        HelpSystem::attachToolTipOn( m_swapSecondaryWithForegroundBtn, WString::tr("cfm-tt-swap-secondary-with-foreground-btn"), showToolTips );
        m_swapSecondaryWithForegroundBtn->clicked().connect( this, [this](){ handleSwapWithForeground( SpecUtils::SpectrumType::SecondForeground ); } );
        m_swapSecondaryWithForegroundBtn->addStyleClass( "LinkBtn" );
        m_swapSecondaryWithForegroundBtn->hide();

        WContainerWidget *stretcher = secondaryBtns->addNew<WContainerWidget>();
        stretcher->addStyleClass( "StretcherRow" );

        WPushButton *refSpectraBtn = secondaryBtns->addNew<WPushButton>( WString::tr("cfm-ref-spectra-btn") );
        refSpectraBtn->clicked().connect( this, &CompactFileManager::handleCreateReferenceSpectrumDialog );

        refSpectraBtn->addStyleClass( "LinkBtn" );

        break;
      }//case SpecUtils::SpectrumType::SecondForeground:

      case SpecUtils::SpectrumType::Background:
      {
        WContainerWidget *outerContainer = (m_displayMode == LeftToRight) ? this : wrapper;
        WContainerWidget *backgroundBtns = outerContainer->addNew<WContainerWidget>();
        backgroundBtns->addStyleClass( "BackgroundBtns" );

        m_swapBackgroundWithForegroundBtn = backgroundBtns->addNew<WPushButton>( WString::tr("cfm-swap-back-with-foreground-btn") );
        HelpSystem::attachToolTipOn( m_swapBackgroundWithForegroundBtn, WString::tr("cfm-tt-swap-back-with-foreground-btn"), showToolTips );
        m_swapBackgroundWithForegroundBtn->clicked().connect( this, [this](){ handleSwapWithForeground( SpecUtils::SpectrumType::Background ); } );
        m_swapBackgroundWithForegroundBtn->addStyleClass( "LinkBtn" );
        m_swapBackgroundWithForegroundBtn->hide();
        break;
      }
    }//switch( type )
  }//for( int j = 0; j < 3; ++j )


  // Then actually pull in the available files. If there are none, say so.
  refreshContents();

  // Lastly, hook up the update handler so it'll keep it posted.
  m_files->rowsInserted().connect( this, &CompactFileManager::refreshContents );
  m_files->rowsRemoved().connect( this, &CompactFileManager::refreshContents );
  // Sorting in the "Spectrum Manager" re-orders rows (only emits layoutChanged); our combo-box
  //  entries must follow, since their indexes are used as model rows.
  m_files->layoutChanged().connect( this, &CompactFileManager::refreshContents );
  hostViewer->displayedSpectrumChanged().connect( this,
                          [this]( SpecUtils::SpectrumType t, std::shared_ptr<SpecMeas> m,
                                  std::set<int> s, std::vector<std::string> d ){
                            handleDisplayChange( t, m, s, d );
                          } );
}//CompactFileManager constructor


CompactFileManager::~CompactFileManager()
{
  // no-op
}

void CompactFileManager::handleFileChangeRequest( int row, SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>( type );
  if( row < 0 || row >= m_files->rowCount() )
  {
    m_displayedPreTexts[typeindex]->setText( "" );
    m_displayedPostTexts[typeindex]->setText( "" );
    m_displaySampleNumEdits[typeindex]->setText( "" );
    std::shared_ptr<SpecMeas> blankptr;
    m_fullFileManager->displayFile( -1, blankptr, type, false, true, SpecMeasManager::VariantChecksToDo::None );
    
    m_titleEdits[typeindex]->setText( WString() );
    m_titleRows[typeindex]->hide();
    
    m_summaryTables[typeindex]->clear();
    m_summaryTables[typeindex]->hide();
    m_spectrumLineLegend[typeindex]->hide();
    m_showRidIdResult[typeindex]->hide();
    m_showImage[typeindex]->hide();
#if( USE_BATCH_GUI_TOOLS )
    m_batchToolBtn[typeindex]->hide();
    m_batchToolBtnMemo[typeindex] = BatchToolBtnMemo{};
#endif
    m_moreInfoBtn[typeindex]->hide();
    m_clearFileSelection[typeindex]->hide();

    if( type == SpecUtils::SpectrumType::Background )
      m_swapBackgroundWithForegroundBtn->hide();
    else if( type == SpecUtils::SpectrumType::SecondForeground )
      m_swapSecondaryWithForegroundBtn->hide();
    
    return;
  }//if( we should unload current file )

  try
  {
    std::shared_ptr<const SpectraFileHeader> header = m_files->fileHeader(row);
    std::shared_ptr<SpecMeas> meas = header->parseFile();

    m_fullFileManager->displayFile( row, meas, type, false, true, SpecMeasManager::VariantChecksToDo::None );
  }catch( std::exception &e )
  {
    cerr << "CompactFileManager::handleFileChangeRequest: " << e.what() << endl;
    passMessage( WString::tr("cfm-err-loading-file").arg( Wt::Utils::htmlEncode( std::string(e.what()) ) ),
                 WarningWidget::WarningMsgHigh );
  }//try / catch

  // If loading failed, or didnt change the spectrum, the combo-box would be left showing the
  //  users selection, so we'll always re-sync to what is actually displayed.
  handleDisplayChange( type, m_interspec->measurment(type), m_interspec->displayedSamples(type),
                       m_interspec->detectorsToDisplay(type) );
}//void handleFileChangeRequest( SpecUtils::SpectrumType type );

/**
 Refactored static method so can be called outside of CompactFileManager
 
 cfm - optional, if provided, will call handleDisplayChange.  Set to NULL normally if called statically.  Otherwise, CompactFileManager calls will provide it.
 */
void CompactFileManager::changeToSampleNum( int sampleNum,
                                            SpecUtils::SpectrumType type,
                                            InterSpec *viewer,
                                            CompactFileManager* cfm )
{
  std::shared_ptr<SpecMeas> meas = viewer->measurment( type );

  if( meas )
  {
    const set<int> total_sample_nums = meas->sample_numbers();
    if( total_sample_nums.find(sampleNum) == total_sample_nums.end() )
    {
      if( cfm )
      {
        const auto dets = viewer->detectorsToDisplay(type);
        const auto &samples = viewer->displayedSamples(type);
        cfm->handleDisplayChange( type, meas, samples, dets );
      }
      
      passMessage( WString::tr("cfm-err-invalid-sample-num"), WarningWidget::WarningMsgHigh );
      return;
    }//if( total_sample_nums.find(sampleNum) == total_sample_nums.end() )

    
    set<int> sampleNumToLoad;
    sampleNumToLoad.insert( sampleNum );
    viewer->changeDisplayedSampleNums( sampleNumToLoad, type );
//    m_interspec->setSpectrum( meas, sampleNumToLoad, type, false );
  }else
  {
    passMessage( WString::tr("cfm-err-no-meas"), WarningWidget::WarningMsgHigh );
  }//if( meas ) / else
}//void changeToSampleNum(...)


void CompactFileManager::changeToSampleRange( int first, int last,
                                              SpecUtils::SpectrumType type )
{
  std::shared_ptr<SpecMeas> meas = m_interspec->measurment( type );

  if( meas )
  {
    const set<int> total_sample_nums = meas->sample_numbers();
    const set<int>::const_iterator firstPos = total_sample_nums.find(first);
    set<int>::const_iterator lastPos = total_sample_nums.find(last);

    if( firstPos == total_sample_nums.end()
        || lastPos == total_sample_nums.end() )
    {
      const auto dets = m_interspec->detectorsToDisplay(type);
      const auto &samples = m_interspec->displayedSamples(type);
      
      handleDisplayChange( type, meas, samples, dets );
      passMessage( WString::tr("cfm-err-missing-sample-num"), WarningWidget::WarningMsgHigh );
      return;
    }//if( total_sample_nums.find(sampleNum) == total_sample_nums.end() )

    set<int> sampleNumToLoad;
    if( lastPos != total_sample_nums.end() )
      ++lastPos;
    sampleNumToLoad.insert( firstPos, lastPos );
    m_interspec->changeDisplayedSampleNums( sampleNumToLoad, type );
//    m_interspec->setSpectrum( meas, sampleNumToLoad, type, false );
  }else
  {
    passMessage( WString::tr("cfm-err-no-meas"), WarningWidget::WarningMsgHigh );
  }//if( meas ) / else
}//void changeToSampleRange(...)


void CompactFileManager::handleSampleNumEditBlur( SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>( type );
  if( m_previousSampleTxt[typeindex] == m_displaySampleNumEdits[typeindex]->text() )
    return;

  handleUserChangeSampleNum( type );
}//void handleSampleNumEditBlur( SpecUtils::SpectrumType spectrum_type )


void CompactFileManager::handleSpectrumScale( const double scale,
                                             const double /*prev_scale*/,
                                             SpecUtils::SpectrumType type )
{
  // This function is called when the user slides the slider on the spectrum, through the
  //  D3SpectrumDisplayDiv::yAxisScaled() signal.
  
  const int typeindex = static_cast<int>( type );
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
      cerr << "CompactFileManager::handleSpectrumScale: cannot handle scaling of foreground - ignoring" << endl;
      return;
      
    case SpecUtils::SpectrumType::Background:
    case SpecUtils::SpectrumType::SecondForeground:
      m_interspec->setDisplayScaleFactor( scale, type, false );
      updateDisplayedScaleFactorNumbers( scale, type );
      if( m_rescaleByLiveTime[typeindex] )
        m_rescaleByLiveTime[typeindex]->show();
      break;
  }//switch( type )
}//void handleSpectrumScale( const double scale, SpecUtils::SpectrumType spectrum_type );


void CompactFileManager::handleUserChangeSampleNum( SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>( type );
  const WString text = m_displaySampleNumEdits[typeindex]->text();

  string fulltxt = text.toUTF8();

  //Lets replace numbers seperated by spaces, to be seperated by commas.
  //  We cant do a simple replace of spaces to commas, and using a regex would
  //  require using a lookahead or behind, and I dont think boost supports that
  //  always.  Note that below while loop is a little ineficient, but whatever
  boost::smatch mtch;
  boost::regex expr( ".*(\\d\\s+\\d).*" );
  while( boost::regex_match( fulltxt, mtch, expr ) )
    fulltxt[mtch[1].first - fulltxt.begin() + 1] = ',';
  
//Using a sregex_token_iterator doesnt work for single digit numbers, ex
//  '1 2 3 45 983 193'  will go to '1,2 3,45,983,193'
//  boost::regex expr( "\\d\\s+\\d" );
//  for( boost::sregex_token_iterator iter(fulltxt.begin(),fulltxt.end(),expr,0);
//      iter != boost::sregex_token_iterator(); ++iter )
//    fulltxt[iter->first - fulltxt.begin()+1] = ',';
  
  vector<string> sampleranges;
  SpecUtils::split( sampleranges, fulltxt, "," );

  std::shared_ptr<SpecMeas> meas = m_interspec->measurment( type );

  if( !meas )
  {
    passMessage( WString::tr("cfm-err-no-meas"), WarningWidget::WarningMsgHigh );
    m_displaySampleNumEdits[typeindex]->setText( "" );
    return;
  }//if( !meas )

  const set<int> samples = meas->sample_numbers();
  set<int> sampleNumToLoad;

  try
  {
    for( string textStr : sampleranges )
    {
      SpecUtils::trim( textStr );
      if( textStr.empty() )
        continue;

      boost::smatch matches;
      boost::regex range_expression( "(\\-?\\d+)\\s*(\\-|to|through)\\s*(\\-?\\d+)",
                                     boost::regex::perl|boost::regex::icase );
      if( boost::regex_match( textStr, matches, range_expression ) )
      {
        string firstStr = string( matches[1].first, matches[1].second );
        string lastStr = string( matches[3].first, matches[3].second );

        int first = std::stoi( firstStr );
        int last = std::stoi( lastStr );
        if( last < first )
          std::swap( last, first );

        const set<int>::const_iterator firstPos = samples.find(first);
        set<int>::const_iterator lastPos = samples.find(last);

        if( firstPos==samples.end() || lastPos==samples.end() )
        {
          WString msg = WString::tr("cfm-err-sample-num-doesnt-exist");
          msg.arg( (firstPos == samples.end()) ? firstStr : lastStr );
          passMessage( msg, WarningWidget::WarningMsgHigh );
          
          const auto dets = m_interspec->detectorsToDisplay(type);
          const set<int> &samples = m_interspec->displayedSamples(type);
          handleDisplayChange( type, meas, samples, dets );
          return;
        }//if( samples.find(sampleNum) == samples.end() )

        if( lastPos != samples.end() )
          ++lastPos;
        sampleNumToLoad.insert( firstPos, lastPos );
      }else
      {
        const bool isNumber = boost::regex_match( textStr, boost::regex("\\-?\\d+") );
        const int sample = isNumber ? std::stoi( textStr ) : 0;
        
        if( !isNumber || !samples.count(sample) )
        {
          WString msg = isNumber ? WString::tr("cfm-err-sample-num-doesnt-exist").arg( sample )
                                 : WString::tr("cfm-err-sample-num-txt").arg( textStr );
          passMessage( msg, WarningWidget::WarningMsgHigh );
          
          const auto dets = m_interspec->detectorsToDisplay(type);
          const set<int> &samples = m_interspec->displayedSamples(type);
          handleDisplayChange( type, meas, samples, dets );
          return;
        }//if( !samples.count(sample) )
          
//        changeToSampleNum( sample, type );
        sampleNumToLoad.insert( sample );
      }//if( is sample range ) / else
    }//for( string textStr : sampleranges )

//    m_interspec->setSpectrum( meas, sampleNumToLoad, type, false );
    m_interspec->changeDisplayedSampleNums( sampleNumToLoad, type );
    updateDisplayedScaleFactorNumbers( m_interspec->displayScaleFactor(type), type );
  }catch( exception &e )
  { 
    cerr << "CompactFileManager::handleUserChangeSampleNum( SpecUtils::SpectrumType type )" << "\n\t" << e.what() << endl;
    passMessage( WString::tr("cfm-err-general-1"), WarningWidget::WarningMsgHigh );

    if( meas )
    {
      const auto dets = m_interspec->detectorsToDisplay(type);
      const auto &samples = m_interspec->displayedSamples(type);
      
      handleDisplayChange( type, meas, samples, dets );
    }
//    m_displaySampleNumEdits[type]->setText( "" );
  }//  try / catch
}//void handleUserChangeSampleNum(...)

/**
 Backward compatibility for previous CompactFileManager calls to call the refactored method
 */
void CompactFileManager::handleUserIncrementSampleNum( SpecUtils::SpectrumType type,
                                                      bool increment )
{
    handleUserIncrementSampleNum( type, increment, m_interspec, this );
}

/**
 Refactored code so can be called statically from outside of CompactFileManager
 */
void CompactFileManager::handleUserIncrementSampleNum( SpecUtils::SpectrumType type,
                                                       bool increment, InterSpec *hostViewer,
                                                       CompactFileManager *cfm )
{
  try
  {
    std::shared_ptr<SpecMeas> meas = hostViewer->measurment( type );

    if( !meas )
      throw std::runtime_error( "Unable to get measurement" );

    const set<int> total_sample_nums = meas->sample_numbers();
    const set<int> &currentSamples = hostViewer->displayedSamples( type );
    int currentSample = -1;

    if( currentSamples.empty() && total_sample_nums.size() )
      currentSample = *(total_sample_nums.begin());
    else if( currentSamples.size() > 1 )
      currentSample = *(currentSamples.rbegin());
    else if( currentSamples.size() )
      currentSample = *(currentSamples.begin());

    if( total_sample_nums.size() == 1 && currentSamples.size() )
      return;

    set<int>::iterator pos = total_sample_nums.find( currentSample );
    if( pos == total_sample_nums.end() )
      throw std::runtime_error( "Unable to find current index" );

    if( increment )
    {
      ++pos;
    }else
    {
      if( pos == total_sample_nums.begin() )
        pos = total_sample_nums.end();
      --pos;
    }//if( increment ) / else

    if( pos == total_sample_nums.end() )
      pos = total_sample_nums.begin();

    changeToSampleNum( *pos, type , hostViewer, cfm);
  }catch( std::runtime_error e )
  {
    cerr << "CompactFileManager::handleUserIncrementSampleNum(...): caught "
         << e.what() << endl;
    passMessage( WString::tr("cfm-err-advancing"), WarningWidget::WarningMsgHigh );
  }catch(...)
  {
    passMessage( WString::tr("cfm-err-advancing"), WarningWidget::WarningMsgHigh );
  }//try / catch
}//void handleUserWantsNextSampleNum( SpecUtils::SpectrumType spectrum_type )


void CompactFileManager::updateTitle( const SpecUtils::SpectrumType type,
                                      const std::shared_ptr<const SpecMeas> &meas, const int sample )
{
  const int typeindex = static_cast<int>( type );
  
  string title;
  if( meas )
  {
    for( const shared_ptr<const SpecUtils::Measurement> &m : meas->sample_measurements( sample ) )
    {
      if( m && !m->title().empty() )
      {
        title = m->title();
        break;
      }
    }//for( loop over the samples records )
  }//if( meas )
  
  const WString wtitle = WString::fromUTF8( title );
  if( m_titleEdits[typeindex]->text() != wtitle )
    m_titleEdits[typeindex]->setText( wtitle );
  
  m_titleRows[typeindex]->toggleStyleClass( "EmptyTitle", title.empty() );
  m_titleRows[typeindex]->setToolTip( (title.size() > 70) ? wtitle : WString() );
  m_titleRows[typeindex]->show();
}//void updateTitle(...)


void CompactFileManager::handleTitleEdited( const SpecUtils::SpectrumType type, const Wt::WString &title )
{
  const shared_ptr<SpecMeas> meas = m_interspec->measurment( type );
  const set<int> &samples = m_interspec->displayedSamples( type );
  if( !meas || (samples.size() != 1) )
    return;
  
  const int sample = *begin(samples);
  
  // On success, the displays (including this title) are refreshed via the file model; otherwise
  //  (e.g., only whitespace was added) show what the file actually has.
  if( !m_fullFileManager->setSampleTitle( meas, sample, title.toUTF8() ) )
    updateTitle( type, meas, sample );
}//void handleTitleEdited(...)


void CompactFileManager::handleDisplayChange( SpecUtils::SpectrumType spectrum_type,
                                  const std::shared_ptr<SpecMeas> meas,
                                  const set<int> &sample_numbers,
                                  const std::vector<std::string> &detectors )
{
  const int typeindex = static_cast<int>( spectrum_type );

  if( typeindex < 0 || typeindex >= 3 )
    throw runtime_error( "CompactFileManager::handleDisplayChange() - totally unexpected error" );

  // Defense-in-depth tripwire: with the `this,`-receiver fix on the displayedSpectrumChanged
  // connection in the constructor, this guard should never fire under supported flows. Kept
  // to catch regressions if a future signal connection is added without a WObject receiver
  // (which is what produced this crash before the fix at the constructor).
  if( !m_titleRows[typeindex]
     || !m_titleEdits[typeindex]
     || !m_summaryTables[typeindex]
     || !m_sampleDivs[typeindex]
     || !m_selects[typeindex]
     || !m_displayedPreTexts[typeindex]
     || !m_displayedPostTexts[typeindex]
     || !m_displaySampleNumEdits[typeindex]
     || !m_spectrumLineLegend[typeindex]
     || !m_showRidIdResult[typeindex]
     || !m_showImage[typeindex]
     || !m_moreInfoBtn[typeindex]
     || !m_clearFileSelection[typeindex]
     || !m_nextSampleNumButtons[typeindex]
     || !m_prevSampleNumButtons[typeindex] )
  {
    std::cerr << "CompactFileManager::handleDisplayChange: stale/missing widget pointer for"
              << " typeindex=" << typeindex << "; skipping UI update to avoid SIGSEGV." << std::endl;
    return;
  }

  m_titleRows[typeindex]->hide();
  m_summaryTables[typeindex]->hide();
  
  const bool hideSamples = (!meas || (meas->sample_numbers().size() <= 1));
  m_sampleDivs[typeindex]->setHidden( hideSamples );
  
  WComboBox *select = m_selects[typeindex];
  if( !meas )
  {
    select->setCurrentIndex( select->count()-1 );
    m_previousSampleTxt[typeindex] = "";
    m_displayedPreTexts[typeindex]->setText( "" );
    m_displayedPostTexts[typeindex]->setText( "" );
    m_displaySampleNumEdits[typeindex]->setText( "" );
    updateDisplayedScaleFactorNumbers( 1.0, spectrum_type );
    if( m_scaleValueRow[typeindex] )
      m_scaleValueRow[typeindex]->hide();
    if( m_scaleValueTxt[typeindex] )
      m_scaleValueTxt[typeindex]->disable();
    if( m_rescaleByLiveTime[typeindex] )
      m_rescaleByLiveTime[typeindex]->hide();
    m_spectrumLineLegend[typeindex]->hide();
    m_showRidIdResult[typeindex]->hide();
    m_showImage[typeindex]->hide();
#if( USE_BATCH_GUI_TOOLS )
    m_batchToolBtn[typeindex]->hide();
    m_batchToolBtnMemo[typeindex] = BatchToolBtnMemo{};
#endif
    m_moreInfoBtn[typeindex]->hide();
    m_clearFileSelection[typeindex]->hide();
    
    if( spectrum_type == SpecUtils::SpectrumType::Background )
      m_swapBackgroundWithForegroundBtn->hide();
    else if( spectrum_type == SpecUtils::SpectrumType::SecondForeground )
      m_swapSecondaryWithForegroundBtn->hide();

    return;
  }//if( !meas )

  m_spectrumLineLegend[typeindex]->show();
  
  const bool showRiid = !!meas->detectors_analysis();
  m_showRidIdResult[typeindex]->setHidden( !showRiid );
  
  const bool showPics = (meas->multimedia_data().size() > 0);
  m_showImage[typeindex]->setHidden( !showPics );
  
#if( USE_BATCH_GUI_TOOLS )
  // Recompute only when the displayed file, or its number of records, has changed
  BatchToolBtnMemo &memo = m_batchToolBtnMemo[typeindex];
  if( (memo.meas.lock() != meas) || (memo.num_samples != meas->sample_numbers().size()) )
  {
    memo.meas = meas;
    memo.num_samples = meas->sample_numbers().size();
    memo.show = should_show_batch_tool_link( meas );
  }
  m_batchToolBtn[typeindex]->setHidden( !memo.show );
#endif

  m_moreInfoBtn[typeindex]->show();
  
  if( m_scaleValueRow[typeindex] )
    m_scaleValueRow[typeindex]->show();
  
  if( m_scaleValueTxt[typeindex] )
    m_scaleValueTxt[typeindex]->enable();
  
  if( m_rescaleByLiveTime[typeindex] )
    m_rescaleByLiveTime[typeindex]->hide();

  m_clearFileSelection[typeindex]->show();

  if( spectrum_type == SpecUtils::SpectrumType::Background )
    m_swapBackgroundWithForegroundBtn->show();
  else if( spectrum_type == SpecUtils::SpectrumType::SecondForeground )
    m_swapSecondaryWithForegroundBtn->show();

  // SpecMeasManager keeps every displayed file in the model, so the index should always be valid;
  //  if it isnt (e.g., transiently while a state is being loaded) we'll still update everything
  //  else, so nothing is left showing info from a previous file.
  const WModelIndex index = m_files->index( meas );
  select->setCurrentIndex( index.isValid() ? index.row() : (select->count() - 1) );

  const set<int> &total_sample_nums = meas->sample_numbers();

  if( sample_numbers.size() == 0 || total_sample_nums.size() == 0 )
  {
    m_displayedPostTexts[typeindex]->setText( "" );
    m_displaySampleNumEdits[typeindex]->setText( "" );
  }else if( sample_numbers.size() == 1 )
  {
    const int lastNumber = *(total_sample_nums.rbegin());
    const int displayedNumber = *(sample_numbers.begin());

    m_displayedPostTexts[typeindex]->show();
    m_displaySampleNumEdits[typeindex]->show();
    
    const bool hideArrows = (total_sample_nums.size() < 2);
    m_nextSampleNumButtons[typeindex]->setHidden( hideArrows );
    m_prevSampleNumButtons[typeindex]->setHidden( hideArrows );
    
    
    WStringStream postMsg, editVal;
    postMsg << "/" << lastNumber; //(int)total_sample_nums.size();
    m_displayedPostTexts[typeindex]->setText( postMsg.str() );
    editVal << displayedNumber;
    m_displaySampleNumEdits[typeindex]->setText( editVal.str() );
    
    updateTitle( spectrum_type, meas, displayedNumber );
  }else if( total_sample_nums.size() == sample_numbers.size() )
  {
    char buffer[64];
    const int totalNumber = *(total_sample_nums.rbegin());
    const int lastNumber = *(sample_numbers.rbegin());
    const int firstNumber = *(sample_numbers.begin());
    snprintf( buffer, sizeof(buffer), "/%i", totalNumber + ((firstNumber == 0) ? 1 : 0) );  
    m_displayedPostTexts[typeindex]->setText( buffer );
    if( lastNumber == firstNumber )
      snprintf( buffer, sizeof(buffer), "%i", lastNumber );
    else if( sample_numbers.size() == 2 )
      snprintf( buffer, sizeof(buffer), "%i,%i", firstNumber, lastNumber );
    else
      snprintf( buffer, sizeof(buffer), "%i-%i", firstNumber, lastNumber );
    m_displaySampleNumEdits[typeindex]->setText( buffer );
    m_nextSampleNumButtons[typeindex]->hide();
    m_prevSampleNumButtons[typeindex]->hide();
  }else
  {
    const int lastNumber = *(total_sample_nums.rbegin());
      
    WStringStream postMsg;
    postMsg << "/" << lastNumber;
    m_displayedPostTexts[typeindex]->setText( postMsg.str() );
   
    const string displaySequence = SpecUtils::sequencesToBriefString( sample_numbers );
    const bool added = (displaySequence.find(',') != string::npos);
    m_displaySampleNumEdits[typeindex]->setText( displaySequence );
    
    m_nextSampleNumButtons[typeindex]->setHidden( !added );
    m_prevSampleNumButtons[typeindex]->setHidden( !added );
  }//else if( meas->passthrough() ){...}
  
  m_previousSampleTxt[typeindex] = m_displaySampleNumEdits[typeindex]->text();
  
  const double livetimeSF = m_interspec->displayScaleFactor(spectrum_type);
  
  updateDisplayedScaleFactorNumbers( livetimeSF, spectrum_type );
  
  if( spectrum_type == SpecUtils::SpectrumType::Foreground )
  {
    if( !!m_interspec->measurment(SpecUtils::SpectrumType::Background) )
      updateDisplayedScaleFactorNumbers( m_interspec->displayScaleFactor(SpecUtils::SpectrumType::Background), SpecUtils::SpectrumType::Background );
    if( !!m_interspec->measurment(SpecUtils::SpectrumType::SecondForeground) )
      updateDisplayedScaleFactorNumbers( m_interspec->displayScaleFactor(SpecUtils::SpectrumType::SecondForeground), SpecUtils::SpectrumType::SecondForeground );
  }//if( spectrum_type == SpecUtils::SpectrumType::Foreground )
  
  updateSummaryTable( spectrum_type, meas, sample_numbers, detectors );
}//void handleDisplayChange(...)


void CompactFileManager::updateSummaryTable( SpecUtils::SpectrumType type,
                          const std::shared_ptr<SpecMeas> meas,
                          const std::set<int> &sample_numbers,
                          const std::vector<std::string> &detectors )
{
  const int typeindex = static_cast<int>(type);
  assert( (typeindex == 0) || (typeindex == 1) || (typeindex == 2) );
  if( (typeindex < 0) || (typeindex > 2) )
    return; //wont ever happen
  
  WTable * const table = m_summaryTables[typeindex];
  
  table->clear();
  
  const shared_ptr<const SpecUtils::Measurement> hist = m_interspec->displayedHistogram(type);
  
  if( !hist )
  {
    table->hide();
    return;
  }
  
  table->show();
  
  char buffer[128] = { '\0' };
  const WString second_label = WString::tr("units-label-seconds-short");
  const WString live_time_label = WString::tr("Live Time");
  const WString real_time_label = WString::tr("Real Time");
  
  const double real_time = hist->real_time();
  const double live_time = hist->live_time();
  
  int table_pos = 0;
  const int num_info_col = 3;
  
  WTableCell *cell = table->elementAt( table_pos / num_info_col, 2*(table_pos % num_info_col) );
  cell->addNew<WText>( live_time_label );
  cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
  const string live_time_str = PhysicalUnits::printToBestTimeUnits(live_time, 4);
  WText *valTxt = cell->addNew<WText>( live_time_str );

  // Set tool-tip to be in number of seconds, jic its useful
  snprintf( buffer, sizeof(buffer), "%.3f", live_time );
  valTxt->setToolTip( WString("{1}: {2} {3}").arg(live_time_str).arg(buffer).arg(second_label) );

  table_pos += 1;
  cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
  cell->addNew<WText>( real_time_label );
  cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
  const string real_time_str = PhysicalUnits::printToBestTimeUnits(real_time, 4);
  valTxt = cell->addNew<WText>( real_time_str );

  // Set tool-tip to be in number of seconds, jic its useful
  snprintf( buffer, sizeof(buffer), "%.3f", real_time );
  valTxt->setToolTip( WString("{1}: {2} {3}").arg(real_time_str).arg(buffer).arg(second_label) );

  table_pos += 1;
  const double dead_time = 100*(real_time - live_time) / real_time;
  snprintf( buffer, sizeof(buffer), "%.2f%%", dead_time );
  cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
  cell->addNew<WText>( WString::tr("d3sdd-deadTime") );
  cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
  cell->addNew<WText>( buffer );

  const double gamma_cps = hist->gamma_count_sum() / hist->live_time();
  if( !IsInf(gamma_cps) && !IsNan(gamma_cps) && (gamma_cps > 0) )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-gamma-cps") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    cell->addNew<WText>( SpecUtils::printCompact(gamma_cps, 5) );
  }//if( print gamma CPS )

  if( hist->contained_neutron() )
  {
    const double num_neut = hist->neutron_counts_sum();
    const float neut_live_time = hist->neutron_live_time();

    if( neut_live_time != hist->real_time() )
    {
      table_pos += 1;
      cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
      cell->addNew<WText>( WString::tr("cfm-neut-live-time") );
      cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
      cell->addNew<WText>( PhysicalUnits::printToBestTimeUnits(hist->neutron_live_time(), 3) );
    }

    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-neut-counts") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    cell->addNew<WText>( SpecUtils::printCompact(num_neut, 5) );

    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-neut-cps") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    cell->addNew<WText>( SpecUtils::printCompact(num_neut/neut_live_time, 5) );
  }//if( hist->contained_neutron() )


  if( !SpecUtils::is_special(hist->start_time()) )
  {
    string vax_time = SpecUtils::to_vax_string(hist->start_time());
    string datestr, timestr;
    const auto split_pos = vax_time.find( " " );
    if( split_pos != string::npos )
    {
      datestr = vax_time.substr(0, split_pos);
      timestr = vax_time.substr(split_pos + 1);
    }

    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-date") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    cell->addNew<WText>( datestr );

    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-start-time") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    cell->addNew<WText>( timestr );
  }//if( valid start time )


  if( hist->has_gps_info() )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-gps") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );

    snprintf( buffer, sizeof(buffer), "%.4f,%.4f", hist->latitude(), hist->longitude() );
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
    snprintf( buffer, sizeof(buffer), "%.4f,%.4f", hist->latitude(), hist->longitude() );
    WPushButton *gps = cell->addNew<WPushButton>( buffer );
    gps->addStyleClass( "LinkBtn GpsBtn" );
    gps->clicked().connect( this, [this, type](){ m_interspec->createMapWindow( type, false ); } );

    snprintf( buffer, sizeof(buffer), "%.6f,%.6f - click to show a map", hist->latitude(), hist->longitude() );
    gps->setToolTip( buffer );
#else
    // Make a link to google maps
    WString coordText = WString::fromUTF8(buffer);
    snprintf( buffer, sizeof(buffer), "https://maps.google.com/?q=%.7f,%.7f", hist->latitude(), hist->longitude() );
    WLink mapLinkTarget( WLink::Type::Url, buffer );
    mapLinkTarget.setTarget( Wt::LinkTarget::NewWindow );
    WAnchor *mapLink = cell->addNew<WAnchor>( mapLinkTarget, coordText );
    mapLink->setToolTip( "Will open a web browser window showing this location." );
#endif
  }//if( hist->has_gps_info() )

  if( meas && !meas->manufacturer().empty() )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-manufacturer") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    WText *txt = cell->addNew<WText>( meas->manufacturer() );
    if( meas->manufacturer().size() > 10 )
      txt->setToolTip( meas->manufacturer() );
  }

  if( meas && !meas->instrument_model().empty() )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-model") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    WText *txt = cell->addNew<WText>( meas->instrument_model() );

    if( meas->instrument_model().size() > 10 )
      txt->setToolTip( meas->instrument_model() );
  }else if( meas && (meas->detector_type() != SpecUtils::DetectorType::Unknown) )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    cell->addNew<WText>( WString::tr("cfm-model") );
    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    const string &dt = SpecUtils::detectorTypeToString( meas->detector_type() );
    WText *txt = cell->addNew<WText>( dt );
    if( dt.size() > 10 )
      txt->setToolTip( dt );
  }

  // 5 rows is really too much, so we'll skip source type if this will be the case
  if( (((table_pos + 1) / num_info_col) < 4)
     && (sample_numbers.size() == 1)
     && (hist->source_type() != SpecUtils::SourceType::Unknown) )
  {
    table_pos += 1;
    cell = table->elementAt(table_pos / num_info_col, 2*(table_pos % num_info_col) );
    WLabel *label = cell->addNew<WLabel>( WString::tr("cfm-meas-type") );


    WString spec_type;
    switch( hist->source_type() )
    {
      case SpecUtils::SourceType::IntrinsicActivity:
        spec_type = WString::tr("intrinsic-activity");
        break;
      case SpecUtils::SourceType::Calibration:
        spec_type = WString::tr("Calibration");
        break;
      case SpecUtils::SourceType::Background:
        spec_type = WString::tr("Background");
        break;
      case SpecUtils::SourceType::Foreground:
        spec_type = WString::tr("Foreground");
        break;
      case SpecUtils::SourceType::Unknown:
        spec_type = WString::tr("Unknown");
        break;
    }//switch( hist->source_type() )

    cell = table->elementAt(table_pos / num_info_col, 1 + 2*(table_pos % num_info_col) );
    WText *val = cell->addNew<WText>( spec_type );

    label->setToolTip( WString::tr("cfm-tt-meas-type") );
    val->setToolTip( WString::tr("cfm-tt-meas-type") );
    //const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", hostViewer );
    //HelpSystem::attachToolTipOn( {label, val}, WString::tr("cfm-tt-meas-type"),
    //                            showToolTips );
  }//if( a single sample, and spectrum type is marked )
  
}//void updateSummaryTable(...)


void CompactFileManager::refreshContents()
{
  // Clear out the combo boxes
  for( int i = 0; i < 3; ++i )
    m_selects[i]->clear();

  if( m_files->rowCount() < 1 )
  {
    for( int i = 0; i < 3; ++i )
      m_selects[i]->addItem( WString::tr("cfm-no-spectra") );
  }else
  {
    for( int i = 0; i < m_files->rowCount(); ++i )
    {
      WString name = m_files->fileHeader( i )->displayName();
      const WDateTime &time = m_files->fileHeader(i)->spectrumTime();
      if( time.isValid() ) //Not all files have a measurement time
        name += " (" + time.toString("MMM d, yyyy") + ")";
      for( int i = 0; i < 3; ++i )
        m_selects[i]->addItem( name );
    }//for( loop over available files )

    m_selects[static_cast<int>(SpecUtils::SpectrumType::Foreground)]->addItem( WString::tr("cfm-no-fore") );
    m_selects[static_cast<int>(SpecUtils::SpectrumType::Background)]->addItem( WString::tr("cfm-no-back") );
    m_selects[static_cast<int>(SpecUtils::SpectrumType::SecondForeground)]->addItem( WString::tr("cfm-no-second") );
  }//if( m_files->rowCount() < 1 ) / else
  
  // Lastly, select the proper file, and update the rest of the display to match. If there is no
  //  active file in that category, the default "No _______" option is selected.
  for( int i = 0; i < 3; ++i )
  {
    const SpecUtils::SpectrumType type = SpecUtils::SpectrumType(i);
    std::shared_ptr<SpecMeas> meas = m_interspec->measurment( type );
    const auto &samples = m_interspec->displayedSamples(type);
    const auto detectors = m_interspec->detectorsToDisplay(type);
    handleDisplayChange( type, meas, samples, detectors );
  }//for( int i = 0; i < 3; ++i )
}//void refreshContents()


void CompactFileManager::updateDisplayedScaleFactorNumbers( const double sf,
                                               const SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>(type);
  
  if( !m_scaleValueTxt[typeindex] )
    return;
  
  m_scaleValueTxt[typeindex]->setValue( static_cast<float>(sf) );
}//void updateDisplayedScaleFactorNumbers(...)


//void CompactFileManager::handleSliderChanged( const int slidervalue,
//                                              const SpecUtils::SpectrumType type )
//{
//  bool update = true;
//  const double multiple = (slidervalue-50.0) / 50.0;
//  
//  const double oldsf = m_interspec->displayScaleFactor(type);
//  
//  double sf = oldsf + (0.25 * multiple * oldsf);
//  
//  if( !m_interspec->measurment(type) )
//  {
//    sf = 1.0;
//    update = false;
//  }
//
//  updateDisplayedScaleFactorNumbers( sf, type );
//  
//  if( update )
//    m_interspec->setDisplayScaleFactor( sf, type, false );
//}//void handleSliderChanged(...);


void CompactFileManager::handleUserEnterdScaleFactor( const SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>(type);
  
  if( !m_scaleValueTxt[typeindex] )
    return;
  
  float sf;
  bool update = true;
  
  const string val = m_scaleValueTxt[typeindex]->text().toUTF8();
  
  if( val.empty() )
  {
    // Empty field: go back to live-time normalization (same as handleRenormalizeByLIveTime)
    const float lt = m_interspec->liveTime(type);
    const float datalt = m_interspec->liveTime(SpecUtils::SpectrumType::Foreground);
    sf = (((lt > 0.0f) && (datalt > 0.0f)) ? (datalt/lt) : 1.0f);
  }else if( !(stringstream(val) >> sf) || IsNan(sf) || IsInf(sf) )
  {
    update = false;
    sf = m_interspec->displayScaleFactor(type);
  }//
  
  updateDisplayedScaleFactorNumbers( sf, type );
  
  
  if( update )
  {
    if( m_rescaleByLiveTime[typeindex] )
      m_rescaleByLiveTime[typeindex]->show();
    
    m_interspec->setDisplayScaleFactor( sf, type, true );
  }//if( update )
}//void handleUserEnterdScaleFactor( const SpecUtils::SpectrumType type )



void CompactFileManager::handleUserEnterdScaleFactorWheel( const SpecUtils::SpectrumType type,  WMouseEvent e )
{
  int i = e.wheelDelta();
  const int typeindex = static_cast<int>(type);
  
  const float oldValue = m_scaleValueTxt[typeindex]->value();
  m_scaleValueTxt[typeindex]->setValue( oldValue + 0.05*oldValue*i);
  handleUserEnterdScaleFactor(type);
}//void handleUserEnterdScaleFactor( const SpecUtils::SpectrumType type )


void CompactFileManager::handleRenormalizeByLIveTime( const SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>(type);
  
  const float lt = m_interspec->liveTime(type);
  const float datalt = m_interspec->liveTime(SpecUtils::SpectrumType::Foreground);
  const double sf = ((lt>0.0f && datalt>0.0f) ? (datalt/lt) : 1.0f);
  updateDisplayedScaleFactorNumbers( sf, type );
  if( m_rescaleByLiveTime[typeindex] )
    m_rescaleByLiveTime[typeindex]->hide();
  m_interspec->setDisplayScaleFactor( sf, type, true );
}//void handleRenormalizeByLIveTime( const SpecUtils::SpectrumType type )


void CompactFileManager::handleSwapWithForeground( const SpecUtils::SpectrumType type )
{
  assert( type == SpecUtils::SpectrumType::Background || type == SpecUtils::SpectrumType::SecondForeground );
  if( type == SpecUtils::SpectrumType::Foreground )
    return;
  
  const shared_ptr<SpecMeas> meas = m_interspec->measurment(type);
  const set<int> samples = m_interspec->displayedSamples(type);
  const vector<string> detectors = m_interspec->detectorsToDisplay(type);

  // When we set the foreground, the background or secondary may get cleared, so we'll re-set that.
  const SpecUtils::SpectrumType other_type = (type == SpecUtils::SpectrumType::Background) 
                                               ? SpecUtils::SpectrumType::SecondForeground 
                                               : SpecUtils::SpectrumType::Background;
  const shared_ptr<SpecMeas> other_meas = m_interspec->measurment(other_type);
  const set<int> other_samples = m_interspec->displayedSamples(other_type);
  const vector<string> other_detectors = m_interspec->detectorsToDisplay(other_type);
  
  const shared_ptr<SpecMeas> foreground_meas = m_interspec->measurment(SpecUtils::SpectrumType::Foreground);
  const set<int> foreground_samples = m_interspec->displayedSamples(SpecUtils::SpectrumType::Foreground);
  const vector<string> foreground_detectors = m_interspec->detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
  
  const Wt::WModelIndex index = m_files->index(meas);
  const Wt::WModelIndex foreground_index = m_files->index(foreground_meas);

  if( !index.isValid() || !foreground_index.isValid() )
    return;

  Wt::WFlags<InterSpec::SetSpectrumOptions> options;
  options |= InterSpec::SetSpectrumOptions::SkipParseWarnings;
#if( USE_REMOTE_RID )
  options |= InterSpec::SetSpectrumOptions::SkipExternalRid;
#endif

  m_interspec->setSpectrum( meas, samples, SpecUtils::SpectrumType::Foreground, options );
  m_interspec->setSpectrum( foreground_meas, foreground_samples, type, options );
  if( other_meas )
    m_interspec->setSpectrum( other_meas, other_samples, other_type, options );

  //m_fullFileManager->displayFile( index.row(), meas, SpecUtils::SpectrumType::Foreground, false, false, SpecMeasManager::VariantChecksToDo::None );
  //m_fullFileManager->displayFile( foreground_index.row(), foreground_meas, type, false, false, SpecMeasManager::VariantChecksToDo::None );
}//void handleSwapWithForeground( const SpecUtils::SpectrumType type )


#if( USE_BATCH_GUI_TOOLS )
void CompactFileManager::handleShowBatchTool( const SpecUtils::SpectrumType type )
{
  const shared_ptr<SpecMeas> meas = m_interspec->measurment( type );
  if( meas && m_fullFileManager )
    m_fullFileManager->showBatchDialogForFile( meas );
}//void CompactFileManager::handleShowBatchTool( const SpecUtils::SpectrumType type )
#endif //USE_BATCH_GUI_TOOLS


void CompactFileManager::handleClearFileSelection( const SpecUtils::SpectrumType type )
{
  const int typeindex = static_cast<int>(type);
  m_selects[typeindex]->setCurrentIndex( -1 );

  handleFileChangeRequest( -1, type );
}//void handleClearFileSelection( const SpecUtils::SpectrumType type )


void CompactFileManager::handleCreateReferenceSpectrumDialog()
{
  InterSpec *interspec = InterSpec::instance();
  assert( interspec );
  if( !interspec )
    return;
  
  const shared_ptr<const SpecUtils::Measurement> fore
                 = interspec->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  
  const SpecUtils::SpectrumType type = fore ? SpecUtils::SpectrumType::SecondForeground
                                            : SpecUtils::SpectrumType::Foreground;
  
  RefSpectraDialog::createDialog( RefSpectraInitialBehaviour::LastUserSelectedSpectra, type );
}//void handleCreateReferenceSpectrumDialog()
