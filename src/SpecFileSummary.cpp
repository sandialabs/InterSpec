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
#include <vector>
#include <iterator>
#include <stdexcept>

#include <boost/algorithm/string.hpp>

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WLogger.h>
#include <Wt/WLineEdit.h>
#include <Wt/WTemplate.h>
#include <Wt/WTextArea.h>
#include <Wt/WComboBox.h>
#include <Wt/WPushButton.h>
#include <Wt/WRadioButton.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WApplication.h>
#include <Wt/WIntValidator.h>
#include <Wt/WContainerWidget.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/SpecFileSummary.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/ShowRiidInstrumentsAna.h"

#if( USE_LEAFLET_MAP )
#include "InterSpec/LeafletRadMap.h"
#endif

using namespace std;
using namespace Wt;

namespace
{
  typedef SpecFileSummary::Field Field;

  size_t index( const Field f )
  {
    return static_cast<size_t>( f );
  }

  /** The label message-key for each field. */
  const char *labelKey( const Field f )
  {
    switch( f )
    {
      case Field::FileName:        return "sfs-file-name-label";
      case Field::Uuid:            return "sfs-uuid-label";
      case Field::InstrumentType:  return "sfs-instrument-type-label";
      case Field::Manufacturer:    return "sfs-manufacturer-label";
      case Field::InstrumentModel: return "sfs-model-label";
      case Field::InstrumentId:    return "sfs-instrument-id-label";
      case Field::Inspection:      return "sfs-inspection-label";
      case Field::LaneNumber:      return "sfs-lane-label";
      case Field::Location:        return "sfs-location-label";
      case Field::DetectorType:    return "sfs-det-type-label";
      case Field::NumSamples:      return "sfs-num-samples-label";
      case Field::NumDetectors:    return "sfs-num-detectors-label";
      case Field::MemorySize:      return "sfs-memory-size-label";
      case Field::StartTime:       return "sfs-date-time-label";
      case Field::SourceType:      return "sfs-source-type-label";
      case Field::LiveTime:        return "sfs-live-time-label";
      case Field::RealTime:        return "sfs-real-time-label";
      case Field::Title:           return "sfs-description-label";
      case Field::Latitude:        return "sfs-latitude-label";
      case Field::Longitude:       return "sfs-longitude-label";
      case Field::PositionTime:    return "sfs-position-time-label";
      case Field::DeadTime:        return "sfs-dead-time-label";
      case Field::NumChannels:     return "sfs-number-channels-label";
      case Field::EnergyRange:     return "sfs-energy-range-label";
      case Field::GammaSum:        return "sfs-sum-gammas-label";
      case Field::GammaCps:        return "sfs-gamma-cps-label";
      case Field::NeutronSum:      return "sfs-sum-neutrons-label";
      case Field::NeutronCps:      return "sfs-neutrons-cps-label";
      case Field::NumFields:       break;
    }//switch( f )

    assert( 0 );
    return "";
  }//labelKey(...)


  /** The field label, without its trailing colon - for undo/redo descriptions. */
  WString fieldName( const Field f )
  {
    string label = WString::tr( labelKey(f) ).toUTF8();
    SpecUtils::trim( label );
    if( !label.empty() && (label.back() == ':') )
      label.pop_back();
    return WString::fromUTF8( label );
  }//fieldName(...)


  /** Parses a latitude or longitude, either decimal ("35.1234") or degrees-minutes-seconds with
   a N/S/E/W designator ("35 7' 24.24\" N", or "35-07-24.24 N").  Returns -999.9 on failure, also if
   the designator is not one of a latitude, or longitude.
   */
  double coordVal( const Wt::WString &instr, const bool isLatitude )
  {
#ifndef WT_NO_STD_WSTRING
    std::wstring input = instr.value();
#else
    std::string input = instr.toUTF8();
#endif

    double answer = -999.9f;

    // The "S" of "35.5degS" is South, but the "s" of "degs" and "degrees" is a plural; "DEGS" could be either
    boost::algorithm::replace_all(input, L"egS", L"eg S");
    boost::algorithm::replace_all(input, L"eeS", L"ee S");
    const bool maybe_south = boost::algorithm::contains(input, L"DEGS");

    boost::algorithm::to_lower( input );
    boost::algorithm::replace_all(input, L"\x00B0", L" ");
    boost::algorithm::replace_all(input, L"'", L" ");
    boost::algorithm::replace_all(input, L"\"", L" ");
    boost::algorithm::replace_all(input, L"\t", L" ");
    boost::algorithm::replace_all(input, L"degrees", L" ");  //plurals first, as an "s" that is left would be South
    boost::algorithm::replace_all(input, L"degree", L" ");
    boost::algorithm::replace_all(input, L"degs.", L" ");
    boost::algorithm::replace_all(input, L"degs", L" ");
    boost::algorithm::replace_all(input, L"deg.", L" ");
    boost::algorithm::replace_all(input, L"deg", L" ");

    double sign = 1.0f;
    bool has_direction = false;

    //Go through and look for n s e w to determine sign
#ifndef WT_NO_STD_WSTRING
    const wchar_t *dirs[] = { L"n", L"s", L"e", L"w" };
#else
    const char *dirs[] = { "n", "s", "e", "w" };
#endif

    for( size_t i = 0; i < 4; ++i )
    {
      size_t pos = input.find_first_of( dirs[i] );
      if( pos != wstring::npos )
      {
        if( isLatitude != (i < 2) )
          return answer;

        input.erase( pos, 1 );
        sign = std::pow( -1.0, double(i) );
        has_direction = true;
        break;
      }
    }//for( size_t i = 0; i < 4; ++i )

    if( maybe_south && !has_direction )
      return answer;

    //At this point, we should have nothing besides digits, spaces, decimals, and signs
    for( size_t i = 0; i < input.size(); ++i )
      if( (input[i] < '0' || input[i] > '9') && input[i]!=' ' && input[i]!= '.' && input[i]!= '-' )
        return answer;

    boost::algorithm::trim( input );

    // "-106.62 W" would be a double negative, that is, East, which is not likely what was meant
    if( (sign < 0.0) && !input.empty() && (input[0] == '-') )
      return answer;

    // A dash after a number separates the degrees, minutes, and seconds, e.g., "35-07-24"
    for( size_t i = 1; i < input.size(); ++i )
    {
      if( (input[i] == '-') && (input[i-1] != ' ') && (input[i-1] != '-') )
        input[i] = ' ';
    }

    vector<std::wstring> fields;
    boost::algorithm::split( fields, input, boost::is_any_of( L" " ),
                            boost::token_compress_on );

    const size_t nfields = fields.size();

    // Throws unless the whole field is a number
    const auto to_number = []( const std::wstring &field ) -> double {
      size_t nchars = 0;
      const double value = std::stod( field, &nchars );
      if( nchars != field.size() )
        throw runtime_error( "Not a number" );
      return value;
    };

    if( nfields == 1 )
    {
      try
      {
        return sign * to_number( fields[0] );
      }catch(...){}
    }//if( nfields == 1 )


    if( nfields==3 )
    {
      try
      {
        const double deg = to_number( fields[0] );
        const double min = to_number( fields[1] );
        const double sec = to_number( fields[2] );
        if( (min < 0.0) || (sec < 0.0) )
          throw runtime_error( "Negative minutes or seconds" );
        // A negative degree value (e.g., "-35 7 24") applies to the whole value
        answer = std::fabs(deg) + (min/60.0) + (sec/3600.0);
        return (std::signbit(deg) ? -sign : sign) * answer;
      }catch(...){}
    }//if( nfields==3 )

    //If were here, weve failed
    return answer;
  }//double coordVal( const Wt::WString &instr, const bool isLatitude )


  /** Formats seconds with up to millisecond precision, without trailing zeros, e.g. "3604.43 s". */
  string formatSeconds( const float secs )
  {
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.3f", secs );
    string answer = buffer;
    if( answer.find('.') != string::npos )
    {
      while( !answer.empty() && (answer.back() == '0') )
        answer.pop_back();
      if( !answer.empty() && (answer.back() == '.') )
        answer.pop_back();
    }
    return answer + " s";
  }//formatSeconds(...)


  string formatCounts( const double counts )
  {
    char buffer[64] = { '\0' };
    if( fabs(counts - std::round(counts)) < 1.0E-6*std::max(1.0, fabs(counts)) )
      snprintf( buffer, sizeof(buffer), "%.0f", counts );
    else
      snprintf( buffer, sizeof(buffer), "%.2f", counts );
    return buffer;
  }//formatCounts(...)


  string formatTime( const SpecUtils::time_point_t &t )
  {
    if( SpecUtils::is_special(t) )
      return "";
    return SpecUtils::to_extended_iso_string( t );
  }//formatTime(...)


  string formatCoordinate( const double val )
  {
    if( IsNan(val) || (fabs(val) > 999.0) )
      return "";
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.6f", val );
    return buffer;
  }//formatCoordinate(...)


  /** Parses a date/time string; an empty string is a valid "not set" time.  Throws on error. */
  SpecUtils::time_point_t parseTime( string text )
  {
    SpecUtils::trim( text );
    if( text.empty() )
      return SpecUtils::time_point_t{};

    const SpecUtils::time_point_t answer = AppUtils::time_from_user_text( text );
    if( SpecUtils::is_special(answer) )
      throw runtime_error( WString::tr("sfs-err-time-format").arg(text).toUTF8() );
    return answer;
  }//parseTime(...)


  /** Parses a duration, like "300", "300 s", or "5 min", returning seconds.  Throws on error. */
  float parseDuration( string text )
  {
    SpecUtils::trim( text );
    double secs = -1.0;
    try
    {
      // A plain number is seconds; otherwise interpret units, e.g., "5 min"
      const string number = PhysicalUnitsLocalized::removeTypedThousandsCommas( text );
      size_t nchars = 0;
      try
      {
        secs = std::stod( number, &nchars );
      }catch( std::exception & )
      {
        nchars = 0;
      }

      if( number.empty() || (nchars != number.size()) )
        secs = PhysicalUnitsLocalized::stringToTimeDuration( text ) / PhysicalUnits::second;
    }catch( std::exception & )
    {
      secs = -1.0;
    }

    if( IsNan(secs) || IsInf(secs) || (secs < 0.0) )
      throw runtime_error( WString::tr("sfs-err-duration").arg(text).toUTF8() );

    return static_cast<float>( secs );
  }//parseDuration(...)


  /** The text a single-line input shows for a value: browsers strip line breaks from `<input>`
   values, so we replace them with spaces, and compare user input against this (not the raw value),
   so a field the user didnt touch never looks edited.
   */
  string singleLineText( string value )
  {
    SpecUtils::ireplace_all( value, "\r\n", " " );
    SpecUtils::ireplace_all( value, "\r", " " );
    SpecUtils::ireplace_all( value, "\n", " " );
    return value;
  }//singleLineText(...)


  /** Remarks as a text-area gives them back (line breaks as "\n"), without blank remarks - used for
   both the file values and the user-entered values, so untouched remarks compare equal.
   */
  vector<string> normalizeRemarks( const vector<string> &remarks )
  {
    vector<string> answer;
    for( string remark : remarks )
    {
      SpecUtils::ireplace_all( remark, "\r\n", "\n" );
      SpecUtils::ireplace_all( remark, "\r", "\n" );
      string trimmed = remark;
      SpecUtils::trim( trimmed );
      if( !trimmed.empty() )
        answer.push_back( remark );
    }
    return answer;
  }//normalizeRemarks(...)


  /** Javascript that sizes a remark text-area to fit its text. */
  const char * const sm_autoSizeTextAreaJs
    = "function(t){ if(!t || !t.style) return; t.style.height='auto';"
      " t.style.height=(t.scrollHeight + t.offsetHeight - t.clientHeight) + 'px'; }";


  /** Raises `window` after a short delay.  The preview window is opened (or updated) by a click in
   the (non-modal) tool, and the tools own raise, from that click, lands after the preview raised
   itself - leaving the preview behind the tool (see also InterSpec::showHelpWindow).
   */
  void raiseAfterClick( AuxWindow *window )
  {
    window->doJavaScript( "setTimeout(function(){Wt.WT.AuxWindowBringToFront('" + window->id() + "');},60);" );
  }


  /** The window with the larger chart of a measurements spectrum.

   Exposes the escape key being pressed with focus inside this window, so that escape closes only it;
   AuxWindow::rejectWhenEscapePressed() would also close it on escape pressed anywhere else (i.e.,
   with nothing focused), which SpecFileSummary::handleEscapePressed() takes care of instead.
   */
  class FmiPreviewWindow : public AuxWindow
  {
  public:
    FmiPreviewWindow( const WString &title )
      : AuxWindow( title, (AuxWindowProperties::EnableResize
                           | AuxWindowProperties::SetCloseable
                           | AuxWindowProperties::DisableCollapse) )
    {
    }

    Wt::EventSignal<> *escapePressedWithin()
    {
      WTemplate *impl = dynamic_cast<WTemplate *>( implementation() );
      return impl ? &(impl->escapePressed()) : nullptr;
    }
  };//class FmiPreviewWindow
}//namespace


SpecFileSummary::SpecFileSummary( const SpecUtils::SpectrumType type, InterSpec *viewer )
  : AuxWindow( WString::tr("window-title-file-meta-info"),
               (AuxWindowProperties::TabletNotFullScreen
                | AuxWindowProperties::SetCloseable
                | AuxWindowProperties::DisableCollapse
                | AuxWindowProperties::EnableResize) ),
    m_viewer( viewer ),
    m_type( type ),
    m_sampleNumber( -1 ),
    m_detName(),
    m_shownFile(),
    m_editing( false ),
    m_root( nullptr ),
    m_typeGroup(),
    m_editSwitch( nullptr ),
    m_noSpectrumTxt( nullptr ),
    m_cards( nullptr ),
    m_fields(),
    m_shownText(),
    m_sampleNav( nullptr ),
    m_prevSampleBtn( nullptr ),
    m_sampleEdit( nullptr ),
    m_sampleValidator( nullptr ),
    m_sampleOfTxt( nullptr ),
    m_nextSampleBtn( nullptr ),
    m_detectorHolder( nullptr ),
    m_detectorCombo( nullptr ),
    m_displayedTxt( nullptr ),
    m_preview( nullptr ),
    m_previewMsg( nullptr ),
    m_previewWindow( nullptr ),
    m_previewWindowChart( nullptr ),
    m_previewMeas(),
    m_remarkLists{ nullptr, nullptr },
    m_shownRemarks(),
    m_shownWarnings(),
    m_remarksShown{ false, false },
    m_imagesBtn( nullptr ),
#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
    m_mapBtn( nullptr ),
#endif
    m_ridCard( nullptr ),
    m_ridDisplay( nullptr )
{
  assert( m_viewer );
  if( !m_viewer )
    m_viewer = InterSpec::instance();
  if( !m_viewer )
    throw runtime_error( "SpecFileSummary: invalid InterSpec" );

  m_fields.fill( nullptr );

  wApp->useStyleSheet( "InterSpec_resources/SpecFileSummary.css" );
  m_viewer->useMessageResourceBundle( "SpecFileSummary" );

  addStyleClass( "FileMetaInfoWindow" );
  contents()->addStyleClass( "FileMetaInfoContents" );
  contents()->setOverflow( Overflow::Auto, Orientation::Vertical );

  m_root = contents()->addNew<WContainerWidget>();
  m_root->addStyleClass( "FileMetaInfo" );

  // Top bar: which spectrum, and the edit switch
  WContainerWidget *topBar = m_root->addNew<WContainerWidget>();
  topBar->addStyleClass( "FmiTopBar" );

  WContainerWidget *typeSel = topBar->addNew<WContainerWidget>();
  typeSel->addStyleClass( "FmiTypeSel" );
  m_typeGroup = std::make_shared<WButtonGroup>();
  const pair<SpecUtils::SpectrumType,const char *> types[] = {
    { SpecUtils::SpectrumType::Foreground, "Foreground" },
    { SpecUtils::SpectrumType::SecondForeground, "Secondary" },
    { SpecUtils::SpectrumType::Background, "Background" }
  };
  for( const auto &t : types )
  {
    WRadioButton *btn = typeSel->addNew<WRadioButton>( WString::tr(t.second) );
    btn->addStyleClass( "CbNoLineBreak" );
    m_typeGroup->addButton( btn, static_cast<int>(t.first) );
  }
  m_typeGroup->setCheckedButton( m_typeGroup->button( static_cast<int>(m_type) ) );
  m_typeGroup->checkedChanged().connect( this, &SpecFileSummary::handleSpectrumTypeRadio );

  m_editSwitch = topBar->addNew<SwitchCheckbox>( WString::tr("sfs-edit") );
  m_editSwitch->addStyleClass( "FmiEditSwitch" );
  m_editSwitch->setToolTip( WString::tr("sfs-tt-edit") );
  m_editSwitch->checked().connect( this, [this](){ handleEditToggled( true ); } );
  m_editSwitch->unChecked().connect( this, [this](){ handleEditToggled( false ); } );

  m_noSpectrumTxt = m_root->addNew<WText>( WString::tr("sfs-no-spectrum") );
  m_noSpectrumTxt->addStyleClass( "FmiNoSpectrum" );
  m_noSpectrumTxt->setInline( false );
  m_noSpectrumTxt->hide();

  m_cards = m_root->addNew<WContainerWidget>();
  m_cards->addStyleClass( "FmiCards" );

  const auto makeCard = [this]( const char *cardClass, const WString &title ) -> WContainerWidget * {
    WContainerWidget *card = m_cards->addNew<WContainerWidget>();
    card->addStyleClass( "FmiCard" );
    card->addStyleClass( cardClass );
    WContainerWidget *header = card->addNew<WContainerWidget>();
    header->addStyleClass( "FmiCardHeader" );
    WText *titleTxt = header->addNew<WText>( title );
    titleTxt->addStyleClass( "FmiCardTitle" );
    return card;
  };//makeCard

  const auto makeFieldGrid = []( WContainerWidget *card ) -> WContainerWidget * {
    WContainerWidget *grid = card->addNew<WContainerWidget>();
    grid->addStyleClass( "FmiFieldGrid" );
    return grid;
  };

  // A label and a fixed-size input; every value is shown in an input (read-only where not
  //  editable), so values never change the layout, and toggling editing doesnt either.
  const auto addField = [this]( WContainerWidget *grid, const Field f, const bool wide ) -> WFormWidget * {
    WContainerWidget *cell = grid->addNew<WContainerWidget>();
    cell->addStyleClass( "FmiField" );
    if( wide )
      cell->addStyleClass( "FmiWide" );

    WLabel *label = cell->addNew<WLabel>( WString::tr( labelKey(f) ) );

    WFormWidget *input = nullptr;
    if( f == Field::SourceType )
    {
      WComboBox *combo = cell->addNew<WComboBox>();
      combo->addItem( WString::tr("intrinsic-activity") );
      combo->addItem( WString::tr("Calibration") );
      combo->addItem( WString::tr("Background") );
      combo->addItem( WString::tr("Foreground") );
      combo->addItem( WString::tr("Unknown") );
      assert( combo->count() == (static_cast<int>(SpecUtils::SourceType::Unknown) + 1) );
      combo->setDisabled( true );
      combo->activated().connect( this, [this](){ commitField( Field::SourceType ); } );
      input = combo;
    }else
    {
      WLineEdit *edit = cell->addNew<WLineEdit>();
      edit->setAutoComplete( false );
      edit->setAttributeValue( "spellcheck", "false" );
      edit->setAttributeValue( "autocorrect", "off" );
      edit->setAttributeValue( "autocapitalize", "off" );
      edit->setReadOnly( true );
      if( isEditable(f) )
      {
        edit->changed().connect( this, [this,f](){ commitField( f ); } );
        edit->enterPressed().connect( this, [this,f](){ commitField( f ); } );
      }else
      {
        edit->addStyleClass( "FmiComputed" );
        edit->setTabIndex( -1 );
      }
      input = edit;
    }//if( f == Field::SourceType ) / else

    label->setBuddy( input );
    m_fields[index(f)] = input;
    return input;
  };//addField

  // Remarks (and parse warnings) list, with a header holding the "add" button.
  const auto makeRemarks = [this]( WContainerWidget *card, const bool fileLevel ) -> WContainerWidget * {
    WContainerWidget *section = card->addNew<WContainerWidget>();
    section->addStyleClass( "FmiRemarks" );
    WContainerWidget *header = section->addNew<WContainerWidget>();
    header->addStyleClass( "FmiRemarksHeader" );
    WText *label = header->addNew<WText>( WString::tr("sfs-remarks-label") );
    label->addStyleClass( "FmiRemarksLabel" );
    WPushButton *addBtn = header->addNew<WPushButton>();
    addBtn->setStyleClass( "FmiAddBtn Wt-icon" );
    addBtn->setToolTip( WString::tr("sfs-tt-add-remark") );
    addBtn->clicked().connect( this, [this,fileLevel](){ addRemarkRow( fileLevel ); } );

    WContainerWidget *list = section->addNew<WContainerWidget>();
    list->addStyleClass( "FmiList" );
    return list;
  };//makeRemarks

  // The file-level card
  WContainerWidget *fileCard = makeCard( "FmiFileCard", WString::tr("sfs-file-info-title") );
  {
    WContainerWidget *header = dynamic_cast<WContainerWidget *>( fileCard->widget(0) );
    assert( header );
    m_imagesBtn = header->addNew<WPushButton>( WString::tr("sfs-show-pics-btn") );
    m_imagesBtn->addStyleClass( "FmiHeaderBtn" );
    m_imagesBtn->clicked().connect( this, &SpecFileSummary::showMultimedia );
  }

  WContainerWidget *fileGrid = makeFieldGrid( fileCard );
  addField( fileGrid, Field::FileName, true );
  addField( fileGrid, Field::Uuid, true );
  for( const Field f : { Field::InstrumentType, Field::Manufacturer, Field::InstrumentModel,
                         Field::InstrumentId, Field::Inspection, Field::LaneNumber, Field::Location,
                         Field::DetectorType, Field::NumSamples, Field::NumDetectors,
                         Field::MemorySize } )
  {
    addField( fileGrid, f, false );
  }

  m_remarkLists[0] = makeRemarks( fileCard, true );


  // The measurement-level card
  WContainerWidget *measCard = makeCard( "FmiMeasCard", WString::tr("sfs-measurement-info-label") );

  WContainerWidget *navRow = measCard->addNew<WContainerWidget>();
  navRow->addStyleClass( "FmiNavRow" );

  m_sampleNav = navRow->addNew<WContainerWidget>();
  m_sampleNav->addStyleClass( "FmiSampleNav" );
  WLabel *sampleLabel = m_sampleNav->addNew<WLabel>( WString::tr("sfs-sample-number-label") );
  m_prevSampleBtn = m_sampleNav->addNew<WPushButton>();
  m_prevSampleBtn->setStyleClass( "FmiNavBtn FmiPrevBtn" );
  m_prevSampleBtn->setToolTip( WString::tr("sfs-tt-prev-sample") );
  m_prevSampleBtn->clicked().connect( this, [this](){ handleSampleStep( -1 ); } );
  m_sampleEdit = m_sampleNav->addNew<WLineEdit>();
  m_sampleEdit->addStyleClass( "FmiSampleEdit numberValidator" ); //"numberValidator" used to detect mobile keyboard
  m_sampleEdit->setAutoComplete( false );
  m_sampleEdit->setAttributeValue( "spellcheck", "false" );
  m_sampleEdit->setAttributeValue( "autocorrect", "off" );
  sampleLabel->setBuddy( m_sampleEdit );
  auto validator = std::make_shared<WIntValidator>();
  m_sampleValidator = validator.get();
  m_sampleEdit->setValidator( validator );
  m_sampleEdit->enterPressed().connect( this, &SpecFileSummary::handleSampleNumberEntered );
  m_sampleEdit->changed().connect( this, &SpecFileSummary::handleSampleNumberEntered );
  m_nextSampleBtn = m_sampleNav->addNew<WPushButton>();
  m_nextSampleBtn->setStyleClass( "FmiNavBtn FmiNextBtn" );
  m_nextSampleBtn->setToolTip( WString::tr("sfs-tt-next-sample") );
  m_nextSampleBtn->clicked().connect( this, [this](){ handleSampleStep( 1 ); } );
  m_sampleOfTxt = m_sampleNav->addNew<WText>();
  m_sampleOfTxt->addStyleClass( "FmiSampleOf" );

  m_detectorHolder = navRow->addNew<WContainerWidget>();
  m_detectorHolder->addStyleClass( "FmiDetSel" );
  WLabel *detLabel = m_detectorHolder->addNew<WLabel>( WString::tr("sfs-detector-name-label") );
  m_detectorCombo = m_detectorHolder->addNew<WComboBox>();
  detLabel->setBuddy( m_detectorCombo );
  m_detectorCombo->activated().connect( this, &SpecFileSummary::handleDetectorSelected );

  {
    WContainerWidget *header = dynamic_cast<WContainerWidget *>( measCard->widget(0) );
    assert( header );
    m_displayedTxt = header->addNew<WText>();
    m_displayedTxt->addStyleClass( "FmiDisplayedBadge" );
  }

  // The times and channel info stacked to the left of the (half-width) spectrum preview; when the
  //  card is too narrow for both, the preview goes below them.
  WContainerWidget *previewRow = measCard->addNew<WContainerWidget>();
  previewRow->addStyleClass( "FmiPreviewRow" );
  WContainerWidget *stackGrid = previewRow->addNew<WContainerWidget>();
  stackGrid->addStyleClass( "FmiFieldGrid FmiFieldStack" );
  for( const Field f : { Field::LiveTime, Field::RealTime, Field::DeadTime, Field::NumChannels,
                         Field::EnergyRange, Field::SourceType } )
  {
    addField( stackGrid, f, false );
  }

  WContainerWidget *previewBox = previewRow->addNew<WContainerWidget>();
  previewBox->addStyleClass( "FmiPreview" );
  m_preview = previewBox->addNew<D3SpectrumDisplayDiv>();
  m_preview->addStyleClass( "FmiPreviewChart" );
  m_preview->clicked().preventPropagation();
  m_preview->setThumbnailMode();
  m_preview->resize( WLength(100.0, WLength::Unit::Percentage), WLength(100.0, WLength::Unit::Percentage) );
  m_previewMsg = previewBox->addNew<WText>();
  m_previewMsg->addStyleClass( "FmiPreviewMsg" );
  m_previewMsg->setInline( false );
  // An overlay takes clicks (and keeps mouse-wheel/drag from interacting with the thumbnail chart)
  WContainerWidget *previewOverlay = previewBox->addNew<WContainerWidget>();
  previewOverlay->addStyleClass( "FmiPreviewOverlay" );
  previewOverlay->setToolTip( WString::tr("sfs-tt-preview") );
  previewOverlay->clicked().connect( this, &SpecFileSummary::showPreviewWindow );

  WContainerWidget *measGrid = makeFieldGrid( measCard );
  // Date/times (ISO format, often with milliseconds) get a whole row, so they are not truncated
  addField( measGrid, Field::StartTime, true );
  addField( measGrid, Field::Title, true );
  for( const Field f : { Field::GammaSum, Field::GammaCps, Field::NeutronSum, Field::NeutronCps,
                         Field::Latitude, Field::Longitude } )
  {
    addField( measGrid, f, false );
  }
  addField( measGrid, Field::PositionTime, true );

#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  {
    WContainerWidget *cell = measGrid->addNew<WContainerWidget>();
    cell->addStyleClass( "FmiField FmiBtnField" );
    m_mapBtn = cell->addNew<WPushButton>( WString::tr("sfs-show-map-btn") );
    m_mapBtn->clicked().connect( this, &SpecFileSummary::showMap );
  }
#endif

  m_remarkLists[1] = makeRemarks( measCard, false );


  // RIID results card; only shown when the file has them
  m_ridCard = makeCard( "FmiRidCard", WString::tr("sfs-rid-title") );
  m_ridDisplay = m_ridCard->addNew<AnaResultDisplay>();


  m_viewer->displayedSpectrumChanged().connect( this,
                [this]( SpecUtils::SpectrumType t, std::shared_ptr<SpecMeas>, std::set<int>,
                        std::vector<std::string> ){
                  handleDisplayedSpectrumChanged( t );
                } );

  // Values too long for their box are shown truncated with an ellipsis; give them a tool-tip with
  //  the full value (only when truncated, so short values dont get a redundant tool-tip).
  m_root->mouseWentOver().connect( "function(s,e){"
    " var t = e ? e.target : null;"
    " if( !t || (t.tagName !== 'INPUT') || !t.closest || !t.closest('.FmiField') ) return;"
    " if( t.scrollWidth > (t.clientWidth + 1) ) t.title = t.value; else t.removeAttribute('title');"
  " }" );

  AuxWindow::addHelpInFooter( footer(), "file-meta-info-dialog" );
  WPushButton *closeButton = addCloseButtonToFooter();
  closeButton->clicked().connect( this, &AuxWindow::hide );

  // We dont use rejectWhenEscapePressed(), as escape should first close the larger preview chart.
  //  Like WDialog does, we listen for escape pressed with nothing focused (global), or with focus
  //  inside this window (the global signal ignores events that bubble up from focused elements).
  wApp->globalEscapePressed().connect( this, &SpecFileSummary::handleEscapePressed );
  WTemplate *impl = dynamic_cast<WTemplate *>( implementation() );
  assert( impl );
  if( impl )
    impl->escapePressed().connect( this, &SpecFileSummary::handleEscapePressed );

  selectDisplayedMeasurement();
  refreshDisplay( true, true );
  handleEditToggled( false );

  show();

  if( !m_isPhone )
  {
    const int appWidth = m_viewer->renderedWidth();
    const int appHeight = m_viewer->renderedHeight();
    const int width = (appWidth > 100) ? std::min( 1150, static_cast<int>(0.9*appWidth) ) : 1000;
    const int height = (appHeight > 100) ? static_cast<int>(0.85*appHeight) : 720;
    setMinimumSize( std::min(width, 360), std::min(height, 300) );
    resize( WLength(width, WLength::Unit::Pixel), WLength(height, WLength::Unit::Pixel) );
    resizeToFitOnScreen();
    centerWindowHeavyHanded();
  }//if( !m_isPhone )
}//SpecFileSummary constructor


SpecFileSummary::~SpecFileSummary()
{
  if( m_previewWindow )
    AuxWindow::deleteAuxWindow( m_previewWindow.get() );
}//~SpecFileSummary()


bool SpecFileSummary::isEditable( const Field f )
{
  switch( f )
  {
    case Field::FileName:        case Field::Uuid:         case Field::InstrumentType:
    case Field::Manufacturer:    case Field::InstrumentModel: case Field::InstrumentId:
    case Field::Inspection:      case Field::LaneNumber:   case Field::Location:
    case Field::StartTime:       case Field::SourceType:   case Field::LiveTime:
    case Field::RealTime:        case Field::Title:        case Field::Latitude:
    case Field::Longitude:       case Field::PositionTime:
      return true;

    case Field::DetectorType:    case Field::NumSamples:   case Field::NumDetectors:
    case Field::MemorySize:      case Field::DeadTime:     case Field::NumChannels:
    case Field::EnergyRange:     case Field::GammaSum:     case Field::GammaCps:
    case Field::NeutronSum:      case Field::NeutronCps:   case Field::NumFields:
      return false;
  }//switch( f )

  return false;
}//isEditable(...)


bool SpecFileSummary::isMeasurementField( const Field f )
{
  return (static_cast<int>(f) >= static_cast<int>(Field::StartTime));
}


bool SpecFileSummary::affectsDisplayedData( const Field f )
{
  switch( f )
  {
    case Field::StartTime:
    case Field::SourceType:
    case Field::LiveTime:
    case Field::RealTime:
      return true;
    default:
      break;
  }//switch( f )

  return false;
}//affectsDisplayedData(...)


std::shared_ptr<SpecMeas> SpecFileSummary::currentFile()
{
  return m_viewer ? m_viewer->measurment( m_type ) : nullptr;
}


std::shared_ptr<const SpecUtils::Measurement> SpecFileSummary::currentMeasurement()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  return meas ? meas->measurement( m_sampleNumber, m_detName ) : nullptr;
}//currentMeasurement()


std::string SpecFileSummary::modelText( const Field f )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas )
    return "";

  char buffer[128] = { '\0' };

  if( !isMeasurementField(f) )
  {
    switch( f )
    {
      case Field::FileName:        return meas->filename();
      case Field::Uuid:            return meas->uuid();
      case Field::InstrumentType:  return meas->instrument_type();
      case Field::Manufacturer:    return meas->manufacturer();
      case Field::InstrumentModel: return meas->instrument_model();
      case Field::InstrumentId:    return meas->instrument_id();
      case Field::Inspection:      return meas->inspection();
      case Field::LaneNumber:
        return (meas->lane_number() < 0) ? string() : std::to_string( meas->lane_number() );
      case Field::Location:        return meas->measurement_location_name();
      case Field::DetectorType:    return SpecUtils::detectorTypeToString( meas->detector_type() );
      case Field::NumSamples:      return std::to_string( meas->sample_numbers().size() );
      case Field::NumDetectors:    return std::to_string( meas->detector_names().size() );
      case Field::MemorySize:
      {
        double memsize = static_cast<double>( meas->memmorysize() );
        const char *memunit = "b";
        if( memsize > 1024*1024 )
        {
          memunit = "Mb";
          memsize /= (1024.0*1024.0);
        }else if( memsize > 1024 )
        {
          memunit = "kb";
          memsize /= 1024.0;
        }
        snprintf( buffer, sizeof(buffer), "%.1f %s", memsize, memunit );
        return buffer;
      }//case Field::MemorySize:

      default:
        assert( 0 );
        break;
    }//switch( f )

    return "";
  }//if( !isMeasurementField(f) )


  const shared_ptr<const SpecUtils::Measurement> m = currentMeasurement();
  if( !m )
    return "";

  const float liveTime = m->live_time();
  const float realTime = m->real_time();
  const size_t nchannel = m->num_gamma_channels();

  switch( f )
  {
    case Field::StartTime:    return formatTime( m->start_time() );
    case Field::SourceType:   return std::to_string( static_cast<int>(m->source_type()) );
    case Field::LiveTime:     return formatSeconds( liveTime );
    case Field::RealTime:     return formatSeconds( realTime );
    case Field::Title:        return m->title();
    case Field::Latitude:     return formatCoordinate( m->latitude() );
    case Field::Longitude:    return formatCoordinate( m->longitude() );
    case Field::PositionTime: return m->has_gps_info() ? formatTime( m->position_time() ) : string();

    case Field::DeadTime:
      if( (realTime <= 0.0f) || (liveTime < 0.0f) || (liveTime > realTime) )
        return "";
      snprintf( buffer, sizeof(buffer), "%.2f %%", 100.0*(realTime - liveTime)/realTime );
      return buffer;

    case Field::NumChannels:
      return std::to_string( nchannel );

    case Field::EnergyRange:
    {
      const float min_energy = m->gamma_energy_min();
      const float max_energy = m->gamma_energy_max();
      if( (nchannel < 2) || (min_energy == max_energy) )
        return "";
      snprintf( buffer, sizeof(buffer), "%.1f - %.1f keV", min_energy, max_energy );
      return buffer;
    }//case Field::EnergyRange:

    case Field::GammaSum:
      return nchannel ? formatCounts( m->gamma_count_sum() ) : string();

    case Field::GammaCps:
      if( !nchannel || (liveTime <= 0.0f) )
        return "";
      snprintf( buffer, sizeof(buffer), "%.3f", m->gamma_count_sum() / liveTime );
      return buffer;

    case Field::NeutronSum:
      if( !m->contained_neutron() )
        return WString::tr("sfs-na").toUTF8();
      return formatCounts( m->neutron_counts_sum() );

    case Field::NeutronCps:
    {
      if( !m->contained_neutron() )
        return WString::tr("sfs-na").toUTF8();
      const float neutLiveTime = m->neutron_live_time();
      if( neutLiveTime <= 0.0f )
        return "";
      snprintf( buffer, sizeof(buffer), "%.3f", m->neutron_counts_sum() / neutLiveTime );
      return buffer;
    }//case Field::NeutronCps:

    default:
      assert( 0 );
      break;
  }//switch( f )

  return "";
}//modelText(...)


void SpecFileSummary::showModelValue( const Field f, const bool force )
{
  const size_t i = index( f );
  WFormWidget *input = m_fields[i];
  if( !input )
    return;

  const string value = modelText( f );
  if( !force && (value == m_shownText[i]) )
    return;

  m_shownText[i] = value;

  if( f == Field::SourceType )
  {
    WComboBox *combo = dynamic_cast<WComboBox *>( input );
    assert( combo );
    int idx = -1;
    try{ idx = value.empty() ? -1 : std::stoi( value ); }catch( std::exception & ){ idx = -1; }
    if( combo )
      combo->setCurrentIndex( idx );
  }else
  {
    WLineEdit *edit = dynamic_cast<WLineEdit *>( input );
    assert( edit );
    if( edit )
      edit->setText( WString::fromUTF8( singleLineText( value ) ) );
  }//if( f == Field::SourceType ) / else
}//showModelValue(...)


void SpecFileSummary::refreshDisplay( const bool fileChanged, const bool measChanged )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  m_shownFile = meas;

  for( const auto &t : { SpecUtils::SpectrumType::Foreground, SpecUtils::SpectrumType::SecondForeground,
                         SpecUtils::SpectrumType::Background } )
  {
    WRadioButton *btn = m_typeGroup->button( static_cast<int>(t) );
    if( btn )
      btn->setEnabled( (t == m_type) || !!m_viewer->measurment(t) );
  }

  m_noSpectrumTxt->setHidden( !!meas );
  m_cards->setHidden( !meas );
  m_editSwitch->setDisabled( !meas );

  for( size_t i = 0; i < m_fields.size(); ++i )
  {
    const Field f = static_cast<Field>( i );
    showModelValue( f, isMeasurementField(f) ? measChanged : fileChanged );
  }

  m_imagesBtn->setDisabled( !meas || meas->multimedia_data().empty() );

#if( USE_GOOGLE_MAP || USE_LEAFLET_MAP )
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  m_mapBtn->setDisabled( !rec || !rec->has_gps_info() );
#endif

  const bool hasRid = (meas && meas->detectors_analysis());
  m_ridCard->setHidden( !hasRid );
  if( fileChanged )
    m_ridDisplay->updateDisplay( hasRid ? meas : nullptr );

  updateNavigation();
  updatePreview( !fileChanged && !measChanged );
  updateRemarkLists( fileChanged, measChanged );
}//void refreshDisplay(...)


void SpecFileSummary::updateNavigation()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const set<int> samples = meas ? meas->sample_numbers() : set<int>{};
  const vector<string> detectors = meas ? meas->detector_names() : vector<string>{};

  // Whether to show these only changes when the file does - so isnt a layout jitter
  m_sampleNav->setHidden( samples.size() < 2 );
  m_detectorHolder->setHidden( detectors.size() < 2 );

  if( samples.size() >= 2 )
  {
    const auto pos = samples.find( m_sampleNumber );
    const size_t sampleIndex = (pos == end(samples)) ? 0 : std::distance( begin(samples), pos );
    const int nsamples = static_cast<int>( samples.size() );

    // When sample numbers are simply 1 through N, "of N" is enough; otherwise also give position,
    //  reserving the width of the widest position, so the detector selection never shifts.
    const bool simpleNumbering = ((*begin(samples) == 1) && (*samples.rbegin() == nsamples));
    if( simpleNumbering )
    {
      m_sampleOfTxt->setText( WString::tr("sfs-of-n").arg( nsamples ) );
      m_sampleOfTxt->setMinimumSize( WLength::Auto, WLength::Auto );
    }else
    {
      const WString widest = WString::tr("sfs-i-of-n").arg( nsamples ).arg( nsamples );
      const double widthEm = 0.6 * widest.toUTF8().size(); //digits are tabular-nums, ~0.55em
      m_sampleOfTxt->setText( WString::tr("sfs-i-of-n").arg( static_cast<int>(sampleIndex + 1) ).arg( nsamples ) );
      m_sampleOfTxt->setMinimumSize( WLength(widthEm, WLength::Unit::FontEm), WLength::Auto );
    }

    m_sampleEdit->setText( std::to_string( m_sampleNumber ) );
    m_sampleValidator->setRange( *begin(samples), *samples.rbegin() );
    m_prevSampleBtn->setDisabled( sampleIndex == 0 );
    m_nextSampleBtn->setDisabled( (sampleIndex + 1) >= samples.size() );
  }//if( samples.size() >= 2 )

  if( detectors.size() >= 2 )
  {
    bool sameItems = (m_detectorCombo->count() == static_cast<int>(detectors.size()));
    for( size_t i = 0; sameItems && (i < detectors.size()); ++i )
      sameItems = (m_detectorCombo->itemText( static_cast<int>(i) ).toUTF8() == detectors[i]);

    if( !sameItems )
    {
      m_detectorCombo->clear();
      for( const string &name : detectors )
        m_detectorCombo->addItem( WString::fromUTF8( name ) );
    }

    const auto pos = std::find( begin(detectors), end(detectors), m_detName );
    m_detectorCombo->setCurrentIndex( (pos == end(detectors)) ? -1
                                      : static_cast<int>( std::distance( begin(detectors), pos ) ) );
  }//if( detectors.size() >= 2 )

  // Show if this sample/detector contributes to the displayed spectrum (only when there is a choice),
  //  and if so, if it is the whole displayed spectrum, or one of several measurements summed for it -
  //  in which case an edit here only changes part of what is displayed.
  const bool multiple = ((samples.size() > 1) || (detectors.size() > 1));
  m_displayedTxt->setHidden( !multiple );
  if( multiple )
  {
    const set<int> &dispSamples = m_viewer->displayedSamples( m_type );
    const vector<string> dispDets = m_viewer->detectorsToDisplay( m_type );
    const bool isDisplayed = dispSamples.count( m_sampleNumber )
                     && (std::find( begin(dispDets), end(dispDets), m_detName ) != end(dispDets));

    // The number of displayed detectors with gamma data in this sample (neutron-only records
    //  dont contribute to the displayed spectrum)
    int numDets = 0;
    for( const string &det : dispDets )
    {
      const shared_ptr<const SpecUtils::Measurement> m = meas ? meas->measurement( m_sampleNumber, det ) : nullptr;
      numDets += (m && (m->num_gamma_channels() > 1)) ? 1 : 0;
    }
    const int numSamples = static_cast<int>( dispSamples.size() );

    WString txt, tooltip;
    if( !isDisplayed )
    {
      txt = WString::tr( "sfs-not-displayed" );
      tooltip = WString::tr( "sfs-tt-not-displayed" );
    }else if( numSamples > 1 )
    {
      txt = WString::tr( "sfs-displayed-of-samples" ).arg( numSamples );
      tooltip = WString::tr( "sfs-tt-displayed-of-samples" ).arg( numSamples ).arg( std::max(numDets, 1) );
    }else if( numDets > 1 )
    {
      txt = WString::tr( "sfs-displayed-of-dets" ).arg( numDets );
      tooltip = WString::tr( "sfs-tt-displayed-of-dets" ).arg( numDets );
    }else
    {
      txt = WString::tr( "sfs-displayed" );
      tooltip = WString::tr( "sfs-tt-displayed" );
    }

    const bool isPart = (isDisplayed && ((numSamples > 1) || (numDets > 1)));
    m_displayedTxt->setText( txt );
    m_displayedTxt->setToolTip( tooltip );
    m_displayedTxt->toggleStyleClass( "FmiIsDisplayed", isDisplayed && !isPart );
    m_displayedTxt->toggleStyleClass( "FmiIsPartDisplayed", isPart );
  }//if( multiple )
}//void updateNavigation()


void SpecFileSummary::updatePreview( const bool dataEdited )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  const shared_ptr<const SpecUtils::EnergyCalibration> cal = rec ? rec->energy_calibration() : nullptr;
  const bool hasSpectrum = (rec && (rec->num_gamma_channels() > 1) && cal && cal->valid());

  WString msg;
  if( meas && !rec )
    msg = WString::tr("sfs-no-record");
  else if( meas && !hasSpectrum )
    msg = WString::tr("sfs-no-gamma");

  m_previewMsg->setText( msg );
  m_previewMsg->setHidden( msg.empty() );

  // We keep the chart in place (just hide it with CSS), so its size never changes
  const shared_ptr<const SpecUtils::Measurement> chartMeas = hasSpectrum ? rec : nullptr;
  const shared_ptr<const SpecUtils::Measurement> prevMeas = m_previewMeas.lock();
  const bool changed = (chartMeas != prevMeas);
  m_preview->parent()->toggleStyleClass( "FmiNoPreview", !hasSpectrum );

  if( changed )
  {
    m_previewMeas = chartMeas;
    m_preview->setData( chartMeas, false );
  }

  if( m_previewWindow && m_previewWindowChart && (changed || dataEdited) )
  {
    if( !chartMeas )
    {
      AuxWindow::deleteAuxWindow( m_previewWindow.get() );
    }else
    {
      const WString title = m_detName.empty()
                    ? WString::tr("sfs-preview-title").arg( m_sampleNumber )
                    : WString::tr("sfs-preview-title-det").arg( m_sampleNumber ).arg( WString::fromUTF8(m_detName) );
      m_previewWindow->setWindowTitle( title );
      m_previewWindowChart->setData( chartMeas, !changed );
      // Stepping through measurements (clicking in this tool) brought this tool to the front - keep
      //  the preview, which the user explicitly opened, visible.
      if( changed )
        raiseAfterClick( m_previewWindow.get() );

      const shared_ptr<PeakModel> pmodel = PeakModel::create();
      pmodel->setNoSpecMeasBacking();
      pmodel->setForeground( chartMeas );
      m_previewWindowChart->setPeakModel( pmodel );
    }//if( !chartMeas ) / else
  }//if( larger preview window is showing )
}//void updatePreview( const bool dataEdited )


Wt::WTextArea *SpecFileSummary::makeRemarkRow( Wt::WContainerWidget *list, const int insertIndex,
                                               const bool fileLevel, const std::string &text,
                                               const size_t remarkIndex )
{
  std::unique_ptr<WContainerWidget> rowOwner = std::make_unique<WContainerWidget>();
  WContainerWidget *row = rowOwner.get();
  row->addStyleClass( "FmiRemarkRow" );

  WTextArea *area = row->addNew<WTextArea>( WString::fromUTF8( text ) );
  area->addStyleClass( "FmiRemarkTxt" );
  area->setRows( 1 );
  area->setReadOnly( !m_editing );
  area->setAttributeValue( "spellcheck", "false" );
  area->changed().connect( this, [this,fileLevel](){ commitRemarks( fileLevel ); } );
  // Grow to fit the text as the user types
  area->keyWentUp().connect( string("function(s,e){ (") + sm_autoSizeTextAreaJs + ")(s); }" );

  WPushButton *delBtn = row->addNew<WPushButton>();
  delBtn->setStyleClass( "FmiDelBtn Wt-icon" );
  delBtn->setToolTip( WString::tr("sfs-tt-del-remark") );
  delBtn->clicked().connect( this, [this,fileLevel,remarkIndex](){ removeRemark( fileLevel, remarkIndex ); } );

  if( (insertIndex >= 0) && (insertIndex <= list->count()) )
    list->insertWidget( insertIndex, std::move(rowOwner) );
  else
    list->addWidget( std::move(rowOwner) );

  return area;
}//makeRemarkRow(...)


void SpecFileSummary::updateRemarkLists( const bool fileChanged, const bool measChanged )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();

  for( size_t level = 0; level < 2; ++level )
  {
    const bool fileLevel = (level == 0);
    WContainerWidget *list = m_remarkLists[level];

    vector<string> remarks, warnings;
    if( fileLevel && meas )
    {
      remarks = meas->remarks();
      warnings = meas->parse_warnings();
    }else if( !fileLevel && rec )
    {
      remarks = rec->remarks();
      warnings = rec->parse_warnings();
    }

    const bool force = fileLevel ? fileChanged : measChanged;
    if( !force && m_remarksShown[level]
       && (remarks == m_shownRemarks[level])
       && (warnings == m_shownWarnings[level]) )
    {
      continue;
    }

    m_remarksShown[level] = true;
    m_shownRemarks[level] = remarks;
    m_shownWarnings[level] = warnings;

    // We are often called from a rows own signal (a remarks `changed()`, or its delete buttons
    //  `clicked()`), so the old rows must outlive the current emit: detach now, destroy later.
    for( WWidget *child : list->children() )
      WidgetUtils::removeWidgetLater( list, child );

    for( size_t i = 0; i < remarks.size(); ++i )
      makeRemarkRow( list, -1, fileLevel, remarks[i], i );

    for( const string &warning : warnings )
    {
      WText *txt = list->addNew<WText>( WString::fromUTF8( warning ), TextFormat::Plain );
      txt->addStyleClass( "FmiWarning" );
      txt->setInline( false );
      txt->setToolTip( WString::tr("sfs-tt-parse-warning") );
    }

    if( remarks.empty() && warnings.empty() )
    {
      WText *none = list->addNew<WText>( WString::tr("sfs-no-remarks") );
      none->addStyleClass( "FmiListEmpty" );
      none->setInline( false );
    }

    // Size the text areas to their contents, once they are rendered
    list->doJavaScript( "setTimeout( function(){ var l = " + list->jsRef() + "; if(!l) return;"
                        " l.querySelectorAll('textarea').forEach( " + string(sm_autoSizeTextAreaJs) + " ); }, 0 );" );
  }//for( loop over file and measurement level )
}//void updateRemarkLists(...)


void SpecFileSummary::addRemarkRow( const bool fileLevel )
{
  const size_t level = fileLevel ? 0 : 1;
  if( !m_editing || (fileLevel ? !currentFile() : !currentMeasurement()) )
    return;

  WContainerWidget *list = m_remarkLists[level];

  // Insert the new row after the existing remarks (before the parse warnings), and drop any
  //  "No remarks" text
  int insertIndex = 0;
  for( WWidget *child : list->children() )
  {
    if( child->hasStyleClass( "FmiListEmpty" ) )
    {
      list->removeWidget( child );
      break;
    }
  }

  for( WWidget *child : list->children() )
  {
    if( !child->hasStyleClass( "FmiRemarkRow" ) )
      break;
    ++insertIndex;
  }

  // The new row isnt committed (and its delete button would refer to a remark that doesnt yet
  //  exist), until the user enters text; an empty row is dropped on the next update.
  const size_t remarkIndex = m_shownRemarks[level].size();
  WTextArea *area = makeRemarkRow( list, insertIndex, fileLevel, "", remarkIndex );
  area->setFocus( true );
}//void addRemarkRow( const bool fileLevel )


void SpecFileSummary::commitRemarks( const bool fileLevel )
{
  if( !m_editing )
    return;

  const size_t level = fileLevel ? 0 : 1;
  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  if( !meas || (!fileLevel && !rec) )
    return;

  vector<string> enteredRemarks;
  for( WWidget *child : m_remarkLists[level]->children() )
  {
    WContainerWidget *row = dynamic_cast<WContainerWidget *>( child );
    if( !row || !row->hasStyleClass( "FmiRemarkRow" ) || !row->count() )
      continue;

    const WTextArea *area = dynamic_cast<const WTextArea *>( row->widget(0) );
    if( area )
      enteredRemarks.push_back( area->text().toUTF8() );
  }//for( loop over rows )

  const vector<string> newRemarks = normalizeRemarks( enteredRemarks );
  const vector<string> oldRemarks = fileLevel ? meas->remarks() : rec->remarks();
  if( newRemarks == normalizeRemarks( oldRemarks ) )
    return;

  applyEdit( !fileLevel, false, WString::tr("sfs-remarks"),
    [oldRemarks]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
      if( r )
        m.set_remarks( oldRemarks, r );
      else
        m.set_remarks( oldRemarks );
    },
    [newRemarks]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
      if( r )
        m.set_remarks( newRemarks, r );
      else
        m.set_remarks( newRemarks );
    } );
}//void commitRemarks( const bool fileLevel )


void SpecFileSummary::removeRemark( const bool fileLevel, const size_t remarkIndex )
{
  if( !m_editing )
    return;

  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  if( !meas || (!fileLevel && !rec) )
    return;

  const vector<string> oldRemarks = fileLevel ? meas->remarks() : rec->remarks();
  if( remarkIndex >= oldRemarks.size() )
  {
    // The row for a not-yet-committed remark; just get rid of it.
    updateRemarkLists( fileLevel, !fileLevel );
    return;
  }

  vector<string> newRemarks = oldRemarks;
  newRemarks.erase( begin(newRemarks) + remarkIndex );

  applyEdit( !fileLevel, false, WString::tr("sfs-remarks"),
    [oldRemarks]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
      if( r )
        m.set_remarks( oldRemarks, r );
      else
        m.set_remarks( oldRemarks );
    },
    [newRemarks]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
      if( r )
        m.set_remarks( newRemarks, r );
      else
        m.set_remarks( newRemarks );
    } );
}//void removeRemark(...)


void SpecFileSummary::commitField( const Field f )
{
  const size_t i = index( f );
  WFormWidget *input = m_fields[i];
  if( !m_editing || !input || !isEditable(f) )
    return;

  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  if( !meas || (isMeasurementField(f) && !rec) )
  {
    showModelValue( f, true );
    return;
  }

  string text;
  if( f == Field::SourceType )
  {
    const WComboBox *combo = dynamic_cast<const WComboBox *>( input );
    assert( combo );
    text = std::to_string( combo ? combo->currentIndex() : -1 );
  }else
  {
    const WLineEdit *edit = dynamic_cast<const WLineEdit *>( input );
    assert( edit );
    text = edit ? edit->text().toUTF8() : string();
  }

  // If the user hasnt changed the text, we wont touch the file (just tabbing through fields, or
  //  re-hitting enter, shouldnt mark the file as modified).
  if( text == singleLineText( m_shownText[i] ) )
    return;

  const WString what = fieldName( f );

  try
  {
    switch( f )
    {
      case Field::FileName:
      {
        const string oldValue = meas->filename(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_filename( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_filename( newValue ); } );
        return;
      }//case Field::FileName:

      case Field::Uuid:
      {
        const string oldValue = meas->uuid(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_uuid( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_uuid( newValue ); } );
        return;
      }//case Field::Uuid:

      case Field::InstrumentType:
      {
        const string oldValue = meas->instrument_type(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_type( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_type( newValue ); } );
        return;
      }//case Field::InstrumentType:

      case Field::Manufacturer:
      {
        const string oldValue = meas->manufacturer(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_manufacturer( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_manufacturer( newValue ); } );
        return;
      }//case Field::Manufacturer:

      case Field::InstrumentModel:
      {
        const string oldValue = meas->instrument_model(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_model( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_model( newValue ); } );
        return;
      }//case Field::InstrumentModel:

      case Field::InstrumentId:
      {
        const string oldValue = meas->instrument_id(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_id( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_instrument_id( newValue ); } );
        return;
      }//case Field::InstrumentId:

      case Field::Inspection:
      {
        const string oldValue = meas->inspection(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_inspection( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_inspection( newValue ); } );
        return;
      }//case Field::Inspection:

      case Field::Location:
      {
        const string oldValue = meas->measurement_location_name(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_measurement_location_name( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_measurement_location_name( newValue ); } );
        return;
      }//case Field::Location:

      case Field::LaneNumber:
      {
        string trimmed = text;
        SpecUtils::trim( trimmed );
        int newValue = -1;
        if( !trimmed.empty() )
        {
          size_t nchars = 0;
          try
          {
            newValue = std::stoi( trimmed, &nchars );
          }catch( std::exception & )
          {
            nchars = 0;
          }

          if( (nchars != trimmed.size()) || (newValue < 0) )
            throw runtime_error( WString::tr("sfs-err-lane").arg(trimmed).toUTF8() );
        }//if( !trimmed.empty() )

        const int oldValue = meas->lane_number();
        if( (oldValue == newValue) || ((oldValue < 0) && (newValue < 0)) )
          break;

        applyEdit( false, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_lane_number( oldValue ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> & ){ m.set_lane_number( newValue ); } );
        return;
      }//case Field::LaneNumber:

      case Field::StartTime:
      {
        const SpecUtils::time_point_t newValue = parseTime( text );
        const SpecUtils::time_point_t oldValue = rec->start_time();
        if( newValue == oldValue )
          break;

        applyEdit( true, true, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_start_time( oldValue, r ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_start_time( newValue, r ); } );
        return;
      }//case Field::StartTime:

      case Field::SourceType:
      {
        const int idx = std::stoi( text );
        const SpecUtils::SourceType newValue = ((idx >= 0) && (idx <= static_cast<int>(SpecUtils::SourceType::Unknown)))
                                                ? static_cast<SpecUtils::SourceType>( idx )
                                                : SpecUtils::SourceType::Unknown;
        const SpecUtils::SourceType oldValue = rec->source_type();
        if( newValue == oldValue )
          break;

        applyEdit( true, true, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_source_type( oldValue, r ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_source_type( newValue, r ); } );
        return;
      }//case Field::SourceType:

      case Field::LiveTime:
      case Field::RealTime:
      {
        const bool isLive = (f == Field::LiveTime);
        const float newValue = parseDuration( text );
        const float oldValue = isLive ? rec->live_time() : rec->real_time();
        if( fabs(newValue - oldValue) <= 1.0E-6f*std::max(fabs(newValue), fabs(oldValue)) )
          break;

        const auto setTime = [isLive]( const float value ) -> MetaSetter {
          return [isLive,value]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
            if( isLive )
              m.set_live_time( value, r );
            else
              m.set_real_time( value, r );
          };
        };

        applyEdit( true, true, what, setTime( oldValue ), setTime( newValue ) );
        return;
      }//case Field::LiveTime: case Field::RealTime:

      case Field::Title:
      {
        const string oldValue = rec->title(), newValue = text;
        if( oldValue == newValue )
          break;
        applyEdit( true, false, what,
          [oldValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_title( oldValue, r ); },
          [newValue]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){ m.set_title( newValue, r ); } );
        return;
      }//case Field::Title:

      case Field::Latitude:
      case Field::Longitude:
      case Field::PositionTime:
      {
        // We change one value at a time, taking the other two from the file.
        const double oldLat = rec->latitude(), oldLon = rec->longitude();
        const SpecUtils::time_point_t oldTime = rec->position_time();
        double newLat = oldLat, newLon = oldLon;
        SpecUtils::time_point_t newTime = oldTime;

        string trimmed = text;
        SpecUtils::trim( trimmed );

        if( f == Field::PositionTime )
        {
          newTime = parseTime( trimmed );
        }else
        {
          const bool isLat = (f == Field::Latitude);
          double value = -999.9;
          if( !trimmed.empty() )
          {
            value = coordVal( WString::fromUTF8(trimmed), isLat );
            if( IsNan(value) || (fabs(value) > (isLat ? 90.0 : 180.0)) )
              throw runtime_error( WString::tr("sfs-err-lat-lon").toUTF8() );
          }
          (isLat ? newLat : newLon) = value;
        }//if( f == Field::PositionTime ) / else

        if( (newLat == oldLat) && (newLon == oldLon) && (newTime == oldTime) )
          break;

        // SpecUtils only keeps a position time along with a valid latitude or longitude
        if( (f == Field::PositionTime) && !SpecUtils::is_special( newTime )
            && !SpecUtils::valid_latitude( newLat ) && !SpecUtils::valid_longitude( newLon ) )
          throw runtime_error( WString::tr("sfs-err-pos-time-no-gps").toUTF8() );

        applyEdit( true, false, what,
          [oldLat,oldLon,oldTime]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
            m.set_position( oldLon, oldLat, oldTime, r );
          },
          [newLat,newLon,newTime]( SpecMeas &m, const shared_ptr<const SpecUtils::Measurement> &r ){
            m.set_position( newLon, newLat, newTime, r );
          } );
        return;
      }//case Field::Latitude/Longitude/PositionTime

      default:
        assert( 0 );
        break;
    }//switch( f )
  }catch( std::exception &e )
  {
    passMessage( WString::fromUTF8( e.what() ), WarningWidget::WarningMsgHigh );
  }//try / catch

  // Value was unchanged, or invalid - show what the file actually has.
  showModelValue( f, true );
}//void commitField( const Field f )


void SpecFileSummary::applyEdit( const bool measurementLevel, const bool affectsData,
                                 const Wt::WString &what, MetaSetter undo, MetaSetter redo )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = measurementLevel ? currentMeasurement() : nullptr;
  if( !meas || (measurementLevel && !rec) )
    return;

  // The record is looked up by sample number and detector name (not pointer) when undo/redo executes.
  const int sampleNumber = m_sampleNumber;
  const string detName = m_detName;
  const auto forRecord = [sampleNumber, detName, measurementLevel]( MetaSetter setter )
                                                              -> std::function<void(SpecMeas &)> {
    return [sampleNumber, detName, measurementLevel, setter]( SpecMeas &m ){
      shared_ptr<const SpecUtils::Measurement> r;
      if( measurementLevel )
      {
        r = m.measurement( sampleNumber, detName );
        if( !r )
          return;
      }
      setter( m, r );
    };
  };//forRecord

  const string description = WString::tr("sfs-undo-edit").arg( what ).toUTF8();
  if( !m_viewer->applySpecMeasMetaEdit( meas, forRecord( std::move(redo) ), forRecord( std::move(undo) ),
                                        affectsData, description ) )
    refreshDisplay( false, true );
}//void applyEdit(...)


void SpecFileSummary::handleMetaInfoEdited( const std::shared_ptr<SpecMeas> &meas )
{
  if( !meas || (meas != currentFile()) )
    return;

  refreshDisplay( false, false );
}//void handleMetaInfoEdited(...)


void SpecFileSummary::commitPendingEdits()
{
  if( !m_editing || !currentFile() )
    return;

  for( size_t i = 0; i < m_fields.size(); ++i )
  {
    const Field f = static_cast<Field>( i );
    const WLineEdit *edit = dynamic_cast<const WLineEdit *>( m_fields[i] );
    if( edit && isEditable(f) && (edit->text().toUTF8() != singleLineText( m_shownText[i] )) )
      commitField( f );
  }//for( loop over fields )

  commitRemarks( true );
  commitRemarks( false );
}//void commitPendingEdits()


void SpecFileSummary::handleEditToggled( const bool editing )
{
  m_editing = editing;
  m_root->toggleStyleClass( "FmiEditing", editing );

  if( m_editSwitch->isChecked() != editing )
    m_editSwitch->setChecked( editing );

  for( size_t i = 0; i < m_fields.size(); ++i )
  {
    const Field f = static_cast<Field>( i );
    if( !isEditable(f) || !m_fields[i] )
      continue;

    if( f == Field::SourceType )
      m_fields[i]->setDisabled( !editing );
    else
      m_fields[i]->setReadOnly( !editing );
  }//for( loop over fields )

  // Placeholder text only in edit mode, so empty fields are blank when just viewing
  WLineEdit *lat = dynamic_cast<WLineEdit *>( m_fields[index(Field::Latitude)] );
  WLineEdit *lon = dynamic_cast<WLineEdit *>( m_fields[index(Field::Longitude)] );
  if( lat )
    lat->setPlaceholderText( editing ? WString::tr("sfs-latitude-empty-text") : WString() );
  if( lon )
    lon->setPlaceholderText( editing ? WString::tr("sfs-longitude-empty-text") : WString() );

  for( WContainerWidget *list : m_remarkLists )
  {
    for( WWidget *child : list->children() )
    {
      WContainerWidget *row = dynamic_cast<WContainerWidget *>( child );
      WTextArea *area = (row && row->count()) ? dynamic_cast<WTextArea *>( row->widget(0) ) : nullptr;
      if( area )
        area->setReadOnly( !editing );
    }//for( loop over rows )
  }//for( loop over remark lists )
}//void handleEditToggled( const bool editing )


void SpecFileSummary::setSpectrumType( const SpecUtils::SpectrumType type )
{
  if( type != m_type )
  {
    m_type = type;
    WRadioButton *btn = m_typeGroup->button( static_cast<int>(type) );
    if( btn && (m_typeGroup->checkedButton() != btn) )
      m_typeGroup->setCheckedButton( btn );
  }else if( m_shownFile.lock() == currentFile() )
  {
    return;
  }

  // Editing is opt-in per file, so a different file doesnt get edited by accident
  if( m_editing && (currentFile() != m_shownFile.lock()) )
    handleEditToggled( false );

  selectDisplayedMeasurement();
  refreshDisplay( true, true );
}//void setSpectrumType( const SpecUtils::SpectrumType type )


void SpecFileSummary::handleSpectrumTypeRadio()
{
  const int id = m_typeGroup->checkedId();
  if( id < 0 )
    return;

  setSpectrumType( static_cast<SpecUtils::SpectrumType>( id ) );
}//void handleSpectrumTypeRadio()


void SpecFileSummary::handleDisplayedSpectrumChanged( const SpecUtils::SpectrumType type )
{
  if( type != m_type )
  {
    // Just update which spectrum types are available
    WRadioButton *btn = m_typeGroup->button( static_cast<int>(type) );
    if( btn )
      btn->setEnabled( !!m_viewer->measurment(type) );
    return;
  }//if( type != m_type )

  const shared_ptr<SpecMeas> meas = currentFile();
  const bool newFile = (meas != m_shownFile.lock());

  // Editing is opt-in per file, so a different file doesnt get edited by accident
  if( newFile && m_editing )
    handleEditToggled( false );

  selectDisplayedMeasurement();
  refreshDisplay( newFile, true );
}//void handleDisplayedSpectrumChanged(...)


void SpecFileSummary::selectDisplayedMeasurement()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas )
  {
    m_sampleNumber = -1;
    m_detName.clear();
    return;
  }

  const set<int> &samples = meas->sample_numbers();
  const set<int> &displayed = m_viewer->displayedSamples( m_type );
  if( !displayed.empty() && samples.count( *begin(displayed) ) )
    m_sampleNumber = *begin( displayed );
  else
    m_sampleNumber = samples.empty() ? -1 : *begin( samples );

  const vector<string> dispDets = m_viewer->detectorsToDisplay( m_type );
  const vector<string> &dets = meas->detector_names();
  if( !dispDets.empty() )
    m_detName = dispDets.front();
  else
    m_detName = dets.empty() ? string() : dets.front();

  ensureDetectorHasMeasurement();
}//void selectDisplayedMeasurement()


void SpecFileSummary::ensureDetectorHasMeasurement()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas || meas->measurement( m_sampleNumber, m_detName ) )
    return;

  for( const string &det : m_viewer->detectorsToDisplay( m_type ) )
  {
    if( meas->measurement( m_sampleNumber, det ) )
    {
      m_detName = det;
      return;
    }
  }//for( loop over displayed detectors )

  for( const string &det : meas->detector_names() )
  {
    if( meas->measurement( m_sampleNumber, det ) )
    {
      m_detName = det;
      return;
    }
  }//for( loop over all detectors )
}//void ensureDetectorHasMeasurement()


void SpecFileSummary::handleSampleStep( const int direction )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas )
    return;

  const set<int> &samples = meas->sample_numbers();
  auto pos = samples.find( m_sampleNumber );
  if( pos == end(samples) )
  {
    pos = begin( samples );
  }else if( (direction > 0) && (std::next(pos) != end(samples)) )
  {
    ++pos;
  }else if( (direction < 0) && (pos != begin(samples)) )
  {
    --pos;
  }else
  {
    return;
  }

  if( pos == end(samples) )
    return;

  m_sampleNumber = *pos;
  ensureDetectorHasMeasurement();
  refreshDisplay( false, true );
}//void handleSampleStep( const int direction )


void SpecFileSummary::handleSampleNumberEntered()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas )
    return;

  int sample = m_sampleNumber;
  try
  {
    string txt = m_sampleEdit->text().toUTF8();
    SpecUtils::trim( txt );
    sample = std::stoi( txt );
  }catch( std::exception & )
  {
    sample = m_sampleNumber;
  }

  if( (sample == m_sampleNumber) || !meas->sample_numbers().count( sample ) )
  {
    // Invalid (or same) sample number - put back the current one
    m_sampleEdit->setText( std::to_string( m_sampleNumber ) );
    return;
  }

  m_sampleNumber = sample;
  ensureDetectorHasMeasurement();
  refreshDisplay( false, true );
}//void handleSampleNumberEntered()


void SpecFileSummary::handleDetectorSelected()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const int idx = m_detectorCombo->currentIndex();
  if( !meas || (idx < 0) || (idx >= static_cast<int>(meas->detector_names().size())) )
    return;

  m_detName = meas->detector_names()[idx];
  refreshDisplay( false, true );
}//void handleDetectorSelected()


void SpecFileSummary::showPreviewWindow()
{
  const shared_ptr<const SpecUtils::Measurement> rec = m_previewMeas.lock();
  if( !rec )
    return;

  if( m_previewWindow )
  {
    raiseAfterClick( m_previewWindow.get() );
    return;
  }

  const WString title = m_detName.empty()
                  ? WString::tr("sfs-preview-title").arg( m_sampleNumber )
                  : WString::tr("sfs-preview-title-det").arg( m_sampleNumber ).arg( WString::fromUTF8(m_detName) );

  // Escape closes (only) this window: when pressed with focus within it, via escapePressedWithin(),
  //  or otherwise via our handleEscapePressed().  Hiding emits `finished()` (on the next event loop,
  //  so the window isnt deleted during its own signal), which calls closePreviewWindow().
  FmiPreviewWindow *window = AuxWindow::make<FmiPreviewWindow>( title );
  m_previewWindow = window;
  Wt::EventSignal<> *escapeSignal = window->escapePressedWithin();
  assert( escapeSignal );
  if( escapeSignal )
    escapeSignal->connect( window, &AuxWindow::hide );
  window->addStyleClass( "FmiPreviewWindow" );
  // The close button, or "X" in the title bar, hide the window, which emits `finished()`
  window->finished().connect( this, &SpecFileSummary::closePreviewWindow );
  WPushButton *closeBtn = window->addCloseButtonToFooter();
  closeBtn->clicked().connect( window, &AuxWindow::hide );

  WContainerWidget *body = window->contents();
  body->setOverflow( Overflow::Hidden );

  D3SpectrumDisplayDiv *chart = body->addNew<D3SpectrumDisplayDiv>();
  m_previewWindowChart = chart;
  chart->setCompactAxis( true );
  chart->disableLegend();
  chart->resize( WLength(100.0, WLength::Unit::Percentage), WLength(100.0, WLength::Unit::Percentage) );
  bool logY = true;
  try
  {
    logY = UserPreferences::preferenceValue<bool>( "LogY", m_viewer );
  }catch( std::exception & )
  {
  }
  chart->setYAxisLog( logY );
  chart->setData( rec, false );

  // The chart wants a peak model (e.g., for dragging to create a ROI); give it an empty one not
  //  backed by the SpecMeas, so nothing done in this preview touches the users peaks.
  const shared_ptr<PeakModel> pmodel = PeakModel::create();
  pmodel->setNoSpecMeasBacking();
  pmodel->setForeground( rec );
  chart->setPeakModel( pmodel );

  window->show();
  if( !window->isPhone() )
  {
    const int appWidth = m_viewer->renderedWidth();
    const int appHeight = m_viewer->renderedHeight();
    const int width = (appWidth > 100) ? static_cast<int>( 0.75*appWidth ) : 800;
    const int height = (appHeight > 100) ? static_cast<int>( 0.5*appHeight ) : 450;
    window->resizeWindow( width, height );
    window->resizeToFitOnScreen();
    window->centerWindowHeavyHanded();
  }//if( !window->isPhone() )

  raiseAfterClick( window );

  // Undo closes the preview; the undo/redo functions look this tool up when executed.
  UndoRedoManager *undoManager = m_viewer->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecFileSummary *tool = viewer ? viewer->fileMetaInfoTool() : nullptr;
      if( tool )
        tool->closePreviewWindow();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecFileSummary *tool = viewer ? viewer->fileMetaInfoTool() : nullptr;
      if( tool )
        tool->showPreviewWindow();
    };
    undoManager->addUndoRedoStep( std::move(undo), std::move(redo), "Show spectrum preview." );
  }//if( undoManager && undoManager->canAddUndoRedoNow() )
}//void showPreviewWindow()


void SpecFileSummary::closePreviewWindow()
{
  if( !m_previewWindow )
    return;

  UndoRedoManager *undoManager = m_viewer->undoRedoManager();
  if( undoManager && undoManager->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecFileSummary *tool = viewer ? viewer->fileMetaInfoTool() : nullptr;
      if( tool )
        tool->showPreviewWindow();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecFileSummary *tool = viewer ? viewer->fileMetaInfoTool() : nullptr;
      if( tool )
        tool->closePreviewWindow();
    };
    undoManager->addUndoRedoStep( std::move(undo), std::move(redo), "Close spectrum preview." );
  }//if( undoManager && undoManager->canAddUndoRedoNow() )

  AuxWindow::deleteAuxWindow( m_previewWindow.get() );
  assert( !m_previewWindow );
}//void closePreviewWindow()


void SpecFileSummary::handleEscapePressed()
{
  if( m_previewWindow )
    closePreviewWindow();
  else
    hide();
}//void handleEscapePressed()


SpecUtils::SpectrumType SpecFileSummary::spectrumType() const
{
  return m_type;
}


int SpecFileSummary::sampleNumber() const
{
  return m_sampleNumber;
}


const std::string &SpecFileSummary::detectorName() const
{
  return m_detName;
}


void SpecFileSummary::selectMeasurement( const int sampleNumber, const std::string &detName )
{
  const shared_ptr<SpecMeas> meas = currentFile();
  if( !meas || !meas->sample_numbers().count( sampleNumber ) )
    return;

  if( (sampleNumber == m_sampleNumber) && (detName == m_detName) )
    return;

  m_sampleNumber = sampleNumber;
  m_detName = detName;
  ensureDetectorHasMeasurement();
  refreshDisplay( false, true );
}//void selectMeasurement(...)


void SpecFileSummary::showMap()
{
  const shared_ptr<SpecMeas> meas = currentFile();
  const shared_ptr<const SpecUtils::Measurement> rec = currentMeasurement();
  if( !meas || !rec || !rec->has_gps_info() )
    return;

#if( USE_LEAFLET_MAP )
  LeafletRadMap::showForMeasurement( meas, { m_sampleNumber }, { m_detName } );
#elif( USE_GOOGLE_MAP )
  m_viewer->createMapWindow( m_type, false );
#endif
}//void showMap()


void SpecFileSummary::showMultimedia()
{
  m_viewer->showMultimedia( m_type );
}//void showMultimedia()
