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

#include <map>
#include <set>
#include <array>
#include <deque>
#include <vector>
#include <string>
#include <memory>
#include <sstream>
#include <fstream>
#include <numeric>
#include <limits>
#include <iostream>
#include <algorithm>
#include <stdio.h>
#include <stdlib.h>

// Block out some warnings occurring in boost files.
#pragma warning(disable:4244) // warning C4244: 'initializing' : conversion from 'std::streamoff' to 'size_t', possible loss of data
#pragma warning(disable:4308) // warning C4308: negative integral constant converted to unsigned type
#pragma warning(disable:4355) // warning C4308: negative integral constant converted to unsigned type

#include <Wt/WAny.h>
#include <boost/range.hpp>
#include <boost/scope_exit.hpp>
#include <boost/system/error_code.hpp>
#include <boost/asio/deadline_timer.hpp>

#include <Wt/WLink.h>
#include <Wt/WText.h>
#include <Wt/Utils.h>
#include <Wt/WImage.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WAnchor.h>
#include <Wt/WString.h>
#include <Wt/WServer.h>
#include <Wt/WBorder.h>
#include <Wt/WServer.h>
#include <Wt/WTextArea.h>
#include <Wt/WIconPair.h>
#include <Wt/WTabWidget.h>
#include <Wt/WTableCell.h>
#include <Wt/WIOService.h>
#include <Wt/Chart/WAxis.h>

#include <Wt/WResource.h>
#include <Wt/WDateTime.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WBoxLayout.h>

#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WGridLayout.h>
#include <Wt/WModelIndex.h>
#include <Wt/WFileUpload.h>
#include <Wt/WButtonGroup.h>
#include <Wt/WRadioButton.h>
#include <Wt/WEnvironment.h>
#include <Wt/WApplication.h>
#include <Wt/WProgressBar.h>
#include <Wt/WStandardItem.h>
#include <Wt/WSelectionBox.h>
#include <Wt/Http/Response.h>
#include <Wt/WItemDelegate.h>
#include <Wt/WBorderLayout.h>
#include <Wt/Dbo/QueryModel.h>
#include <Wt/WMemoryResource.h>
#include <Wt/WStringListModel.h>
#include <Wt/WContainerWidget.h>
#if( HAS_WTDBOMYSQL )
#include <Wt/Dbo/backend/MySQL.h>
#endif
#include <Wt/WStandardItemModel.h>
#include <Wt/WAbstractItemModel.h>
#include <Wt/WCssDecorationStyle.h>
#include <Wt/Dbo/backend/Sqlite3.h>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/ParseUtils.h"
#if( USE_QR_CODES )
#include "SpecUtils/UriSpectrum.h"
#endif


#include "InterSpec/WidgetUtils.h"
#include "InterSpec/MakeDrf.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/PopupDiv.h"
#include "InterSpec/EnergyCal.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/DrfImport.h"
#include "InterSpec/UserLibrary.h"
#include "InterSpec/UserLibraryPackage.h"
#include "InterSpec/UserLibraryImportDialog.h"
#include "InterSpec/DrfImportWidget.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/ZipArchive.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/DecayBatchCalc.h"
#include "InterSpec/EnergyCalTool.h"
#include "InterSpec/MakeDrfSrcDef.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/ExportSpecFile.h"
#include "InterSpec/SessionTimer.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/ColorThemeWindow.h"
#include "InterSpec/EnergyCalUndoRedo.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/LocalTimeDelegate.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/RowStretchTreeView.h"
#include "InterSpec/FileDragUploadResource.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/ShieldingSourceDisplay.h"
#include "InterSpec/DecayBatchCalcWidget.h"

#if( USE_DB_TO_STORE_SPECTRA )
#include "InterSpec/DbFileBrowser.h"
#endif

#if( USE_REL_ACT_TOOL )
#include "InterSpec/RelActAutoGui.h"
#endif

#if( USE_LLM_INTERFACE )
#include "InterSpec/LlmConfig.h"
#include "InterSpec/LlmToolGui.h"
#endif

#if( USE_QR_CODES )
#include "rapidxml/rapidxml_print.hpp"

#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/QrCode.h"
#include "InterSpec/QRSpectrum.h"
#endif

#if( USE_BATCH_GUI_TOOLS )
#include "InterSpec/BatchGuiWidget.h"
#endif

using namespace Wt;
using namespace std;


const int ForeBtnInd = 0;//static_cast<int>(SpecUtils::SpectrumType::Foreground);
const int BackBtnInd = 1;//static_cast<int>(SpecUtils::SpectrumType::Background);
const int SecondBtnInd = 2;//static_cast<int>(SpecUtils::SpectrumType::SecondForeground);

/*
int buttonIndex( const SpecUtils::SpectrumType type )
{
  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground: return 0;
    case SpecUtils::SpectrumType::Background: return 1;
    case SpecUtils::SpectrumType::SecondForeground: return 2;
  }
  return -1;
}//buttonIndex
*/

using SpecUtils::SpectrumType;
using SpecUtils::SaveSpectrumAsType;
int toint( const SpectrumType type ){ return static_cast<int>(type); }
int toint( const SaveSpectrumAsType type ){ return static_cast<int>(type); }
SpectrumType typeFromInt( int id ){ return SpectrumType(id); }


namespace
{
  /** Item delegate whose line-edit editor also saves when it loses focus (the stock one only saves on
   Enter), so a name typed into the Spectrum Manager table isnt silently dropped.
   */
  class SaveOnBlurItemDelegate : public WItemDelegate
  {
  protected:
    virtual std::unique_ptr<WWidget> createEditor( const WModelIndex &index,
                                                  WFlags<ViewItemRenderFlag> flags ) const override
    {
      std::unique_ptr<WWidget> editor = WItemDelegate::createEditor( index, flags );
      
      WContainerWidget * const container = dynamic_cast<WContainerWidget *>( editor.get() );
      WLineEdit * const edit = (container && container->count())
                                 ? dynamic_cast<WLineEdit *>( container->widget(0) ) : nullptr;
      assert( edit );
      if( edit )
      {
        WWidget * const editorPtr = editor.get();
        edit->blurred().connect( this, [this, editorPtr](){ closeEditor().emit( editorPtr, true ); } );

        // Select the existing text, so typing replaces it (e.g., a generated "Combination-..." name).
        edit->focussed().connect( "function(o,e){ o.select(); }" );
      }
      
      return editor;
    }//createEditor(...)
  };//class SaveOnBlurItemDelegate
  
  
  /** Opens the file for reading.  On Windows, the path of a file opened from disk is UTF-8, but Wt names
   the temporary file of an upload using the system code page.
   */
  ifstream open_to_read( const std::string &path )
  {
#ifdef _WIN32
    ifstream strm( SpecUtils::convert_from_utf8_to_utf16(path).c_str(), ios::in | ios::binary );
    if( strm.is_open() )
      return strm;
#endif
    return ifstream( path.c_str(), ios::in | ios::binary );
  }//open_to_read(...)
  
  
  /** Text as a single-line input gives it back (browsers drop line breaks from `<input>` values),
   without leading/trailing whitespace; comparing names/titles this way keeps opening and leaving an
   editor, without changing anything, from editing the file.
   */
  std::string as_edited_text( std::string text )
  {
    text.erase( std::remove_if( begin(text), end(text), []( const char c ){ return (c == '\r') || (c == '\n'); } ),
                end(text) );
    SpecUtils::trim( text );
    return text;
  }//as_edited_text(...)
  
  
  /** Largest file recognized as Batch Decay input when dropped on the app.  Every input becomes a row
   of widgets, so this bounds the work; it is ~10x the largest real file seen (1400 rows, 110 kB).
   */
  const size_t sm_max_batch_decay_file_size = 1024 * 1024;


  struct ZipSecurityLimits
  {
    ZipArchive::ExtractionLimits member;
    size_t aggregate;
  };

  ZipSecurityLimits zip_security_limits()
  {
#if( defined(MAX_SPECTRUM_MEMMORY_SIZE_MB) && (MAX_SPECTRUM_MEMMORY_SIZE_MB > 0) )
    const size_t member_limit = size_t(MAX_SPECTRUM_MEMMORY_SIZE_MB) * 1024u * 1024u;
#else
    const size_t member_limit = 256u * 1024u * 1024u;
#endif
    const size_t aggregate_limit = (member_limit > (std::numeric_limits<size_t>::max() / 2u))
                                   ? std::numeric_limits<size_t>::max()
                                   : (2u * member_limit);

    // The size limits are what bound extraction.  Spectra with few counts can compress hundreds of times, so only
    //  refuse a ratio deflate can not reach (i.e., a forged header).
    const size_t max_deflate_ratio = 1032u;
    return { {member_limit, max_deflate_ratio}, aggregate_limit };
  }


  /** Reads the text of the next calibration of a CALp file, through its "#END" line; files for multiple detectors have one
   calibration after the other.

   @param cal_text [out] The lines of the calibration.
   @param det_name [out] The name of the detector the calibration is for; empty if the file doesnt give it.
   @param num_energies [out] How many exact channel energies the calibration says it has; zero if it doesnt use them.
   @returns false if there are no more calibrations; blank lines, comments, and notes may come between, or after, them.
   */
  bool next_CALp_calibration( std::istream &input, std::string &cal_text, std::string &det_name, size_t &num_energies )
  {
    // The labels, that are followed by a number, that SpecUtils::energy_cal_from_CALp_file(...) knows about.
    const char * const labels[] = { "Offset", "Gain", "2nd Order", "3rd Order", "4th Order", "5th Order", "FRF ",
                                    "Deviation Pairs", "Exact Energies" };
    cal_text.clear();
    det_name.clear();
    num_energies = 0;

    string line;
    bool has_label = false;
    while( SpecUtils::safe_get_line( input, line, 2*1024 ) )
    {
      SpecUtils::trim( line );
      const size_t colon_pos = line.find( ':' );
      const string value = (colon_pos == string::npos) ? string() : line.substr( colon_pos + 1 );
      const bool is_label = std::any_of( std::begin(labels), std::end(labels), [&line]( const char * const label ){
        return SpecUtils::starts_with( line, label );
      } );

      // A labeled number starts a calibration too, so one with a mistyped first line isnt skipped.
      float number = 0.0f;
      const bool has_number = (is_label && SpecUtils::parse_float( value.c_str(), value.size(), number ));
      if( cal_text.empty() && !has_number && !SpecUtils::icontains( line, "CALp File" ) )
        continue;

      cal_text += line + "\n";
      has_label |= is_label;

      if( SpecUtils::istarts_with( line, "#END" ) )
        return true;

      int count = 0;
      if( SpecUtils::starts_with( line, "Detector Name" ) && (colon_pos != string::npos) )
        det_name = SpecUtils::trim_copy( value );
      else if( SpecUtils::starts_with( line, "Exact Energies" )
              && SpecUtils::parse_int( value.c_str(), value.size(), count ) && (count > 0) )
        num_energies += static_cast<size_t>( count );
    }//while( more lines )

    // Without any of the labels, it was only a note that mentions a CALp file.
    return has_label;
  }//next_CALp_calibration(...)

#if( USE_DB_TO_STORE_SPECTRA )
  class PreviousDbEntry : public WContainerWidget
  {
    //a class to display, and then select a previous database entry.  This class
    //  gets displayed in a AuxWindow when the user uploads a spectrum they
    //  have previously used and modified.  This class represents the
    //  previous session with the spectrum
  public:
    PreviousDbEntry( AuxWindow *dialog, WContainerWidget* container, SpecUtils::SpectrumType type,
                     SpectraFileModel *model, SpecMeasManager *manager,
                     Dbo::ptr<UserFileInDb> dbentry,
                     std::shared_ptr<SpectraFileHeader> header )
    : WContainerWidget(), m_dialog( dialog ), m_type( type ),
      m_model( model ), m_manager( manager ), m_dbentry( dbentry ),
      m_header( header )
    {
      addStyleClass( "PreviousDbEntry" );
      string msg = "Uploaded: "
                + dbentry->uploadTime.toString( DATE_TIME_FORMAT_STR ).toUTF8();
      if( dbentry->userHasModified )
        msg += ", was modified";
      WText *txt = addNew<WText>( msg );
      txt->addStyleClass( "PreviousDbEntryTxt" );
      WPushButton *button = addNew<WPushButton>( "Resume From" );
      button->addStyleClass( "PreviousDbEntryButton" );
      button->clicked().connect( this, &PreviousDbEntry::dorevert );
      button->setFocus();
    }//PreviousDbEntry(...)
    
    void dorevert()
    {
      //dorevert() is only called from within the application loop
      
      if( !m_dbentry || !m_header || !m_model || !wApp )
        throw runtime_error( "PreviousDbEntry: invalid input or no wApp" );
      
      if( m_dbentry->userHasModified )
      {
        m_header->setNotACandiateForSavingToDb();
        Wt::WModelIndex index = m_model->index( m_header );
        m_model->removeRows( index.row(), 1 );
        
        std::shared_ptr< SpectraFileHeader > header;
        std::shared_ptr< SpecMeas >  measurement;
        
        //go through and make sure file isnt already open
        for( int row = 0; row < m_model->rowCount(); ++row )
        {
          std::shared_ptr<SpectraFileHeader> header
                                                  = m_model->fileHeader( row );
          Wt::Dbo::ptr<UserFileInDb> entry = header->dbEntry();
          if( entry && entry.id() == m_dbentry.id() )
          {
            measurement = header->parseFile();
            m_manager->displayFile( row, measurement, m_type, false, false, SpecMeasManager::VariantChecksToDo::None );
            m_dialog->hide();
            
            return;
          }//if( entry.id() == m_dbentry.id() )
        }//for( int row = 0; row < m_model->rowCount(); ++row )
        
        try
        {
          const int modelRow = m_manager->setDbEntry( m_dbentry, header,
                                                     measurement, true );
          m_manager->displayFile( modelRow, measurement, m_type, false, false, SpecMeasManager::VariantChecksToDo::None );
          m_dialog->hide();
        }catch( exception &e )
        {
          cerr << "\n\nPreviousDbEntry::dorevert()\n\tCaught: " << e.what() << "\n\n";
          passMessage( "Error displaying previous measurment, things may not"
                      " be as expected", WarningWidget::WarningMsgHigh );
        }//try / catch
      }else
      {
        m_header->setDbEntry( m_dbentry );
      }//if( m_dbentry->userHasModified )
      
      //      if( m_dialog )
      //        delete m_dialog;
    }//void dorevert()
    
    ~PreviousDbEntry() noexcept(true)
    {
      try
      {
        m_dbentry.reset();
      }catch(...)
      {
        cerr << "PreviousDbEntry destructo caught exception doing m_dbentry.reset()" << endl;
      }
      
      try
      {
        m_header.reset();
      }catch(...)
      {
        cerr << "PreviousDbEntry destructo caught exception doing m_header.reset()" << endl;
      }
      
    }//~PreviousDbEntry()
    
    AuxWindow *m_dialog;
    SpecUtils::SpectrumType m_type;
    SpectraFileModel *m_model;
    SpecMeasManager *m_manager;
    Dbo::ptr<UserFileInDb> m_dbentry;
    std::shared_ptr<SpectraFileHeader> m_header;
  };//class PreviousDbEntry


  /** Posts saving the file to the database to the session. */
  void post_save_to_database( const std::shared_ptr<SpecMeas> &meas,
                              const std::shared_ptr<SpectraFileHeader> &header,
                              const std::chrono::milliseconds delay = std::chrono::milliseconds(0),
                              const std::function<void()> &fallback = std::function<void()>() )
  {
    // What the function captures is let go of by another thread, without the session's lock.  This is not safe for the header,
    //  as it has pointers into the database, but is wanted for `meas`: if it is the last reference, the file gets written to
    //  a temporary file, which the session should not have to wait for.
    const auto header_holder = std::make_shared<std::shared_ptr<SpectraFileHeader>>( header );
    WServer::instance()->schedule( delay, wApp->sessionId(), [meas, header_holder](){
      const std::shared_ptr<SpectraFileHeader> session_header = std::move( *header_holder );
      SpectraFileHeader::saveToDatabaseWorker( meas, session_header );
    }, fallback );
  }//void post_save_to_database(...)
  
  
  void setHeadersDbEntry( std::shared_ptr<SpectraFileHeader> header, Wt::Dbo::ptr<UserFileInDb> entry )
  {
    header->setDbEntry( entry );
    wApp->triggerUpdate();
  }
#endif // USE_DB_TO_STORE_SPECTRA

  class FileUploadDialog : public AuxWindow
  {
    friend class AuxWindow;
    //Class used to upload spectrum files.  Specialization of AuxWindow
    //  needed to manage InterSpec::displayedSpectrumChanged() connection.
    
    Wt::Signals::connection m_specChangedConection;
    WFileUpload *m_fileUpload;
    SpecMeasManager *m_manager;
    SpecUtils::SpectrumType m_type;

  protected:
    // Constructor is protected; use AuxWindow::make<FileUploadDialog>() to create.
    FileUploadDialog( InterSpec *viewer,
                      SpecMeasManager *manager )
    : AuxWindow( "", (AuxWindowProperties::IsModal
                      | AuxWindowProperties::PhoneNotFullScreen
                      | AuxWindowProperties::DisableCollapse
                      | AuxWindowProperties::SetCloseable) ),
      m_fileUpload( 0 ),
      m_manager( manager ),
      m_type( SpectrumType::Foreground )
    {
      // Loading the internationalization text not needed as SpecMeasManager is always created
      //viewer->useMessageResourceBundle( "SpecMeasManager" );
      
      setWindowTitle( WString::tr("fud-dialog-title") );
      
      const bool noForeground = !viewer->measurment( SpectrumType::Foreground );
      
      WString instructions;
      if( !viewer->isPhone() )
      {
        if( noForeground )
        {
          instructions = WString::tr("fud-open-foreground-only-msg")
                                    .arg( WString::tr(viewer->isMobile() ? "Tap" : "Click") );
        }else
        {
          instructions = WString::tr("fud-open-any-type-msg")
                                    .arg( WString::tr(viewer->isMobile() ? "tap" : "click") );
        }//if( noForeground )
      }//if( !viewer->isPhone() )
      
      auto layout = stretcher();
      WText *txt = nullptr;
      
      if( !instructions.empty() )
      {
        txt = layout->addWidget( std::make_unique<WText>( instructions ), layout->rowCount(), 0 );
      }

      if( !noForeground )
      {
        GroupBox *buttons = layout->addWidget( std::make_unique<GroupBox>( WString::tr("fud-btn-grp-title") ), layout->rowCount(), 0 );

        auto group = std::make_shared<WButtonGroup>();

        WRadioButton *foreground = buttons->addNew<WRadioButton>( WString::tr("Foreground") );
        foreground->setInline( false );
        foreground->setChecked( true );
        group->addButton( foreground, toint(SpectrumType::Foreground) );

        WRadioButton *background = buttons->addNew<WRadioButton>( WString::tr("Background") );
        background->setInline( false );
        group->addButton( background, toint(SpectrumType::Background) );

        WRadioButton *secondary = buttons->addNew<WRadioButton>( WString::tr("Secondary") );
        secondary->setInline( false );
        group->addButton( secondary, toint(SpectrumType::SecondForeground) );
        
        group->checkedChanged().connect( this, [this,group](){
          m_type = typeFromInt( group->checkedId() );
        } );
      }//if( !noForeground )

    
      {
        auto uploadOwned = std::make_unique<WFileUpload>();
        m_fileUpload = uploadOwned.get();
#if( BUILD_FOR_WEB_DEPLOYMENT )
        m_fileUpload->setProgressBar( std::make_unique<WProgressBar>() );
#endif
        layout->addWidget( std::move(uploadOwned), layout->rowCount(), 0, Wt::AlignmentFlag::Middle | Wt::AlignmentFlag::Center );
      }
      layout->setRowStretch( layout->rowCount()-1, 1 );

      WString msg = "";
      if( !viewer->isMobile() )
      {
        msg = WString::tr("fud-drg-n-drop-msg");
      }else
      {
        msg = WString::tr("fud-drg-n-drop-msg-mbl");
        msg = "<span style=\"font-size: 10px;\">"
                "You can also open spectrum files from email or file apps."
              "</span>";
      }

      {
        WText *friendlyMsg = layout->addWidget( std::make_unique<WText>( msg ), layout->rowCount(), 0, Wt::AlignmentFlag::Middle | Wt::AlignmentFlag::Bottom );
        friendlyMsg->setStyleClass( "startQuickUploadMsg" );
      }

      WPushButton *cancel = footer()->addNew<WPushButton>( WString::tr("Cancel") );
      WidgetUtils::applyButtonRole( cancel, WidgetUtils::ButtonRole::Dismiss );
      
      cancel->clicked().connect( this, &FileUploadDialog::userCanceled );
      m_fileUpload->changed().connect( m_fileUpload, &Wt::WFileUpload::upload );
      m_fileUpload->uploaded().connect( this, &FileUploadDialog::finishUpload );
      m_fileUpload->fileTooLarge().connect( this, [this]( const ::int64_t size_tried ){ toLarge( size_tried ); } );
      // Close this dialog if the displayed spectrum changes while it is open.  Route through
      //  hide(), not emitReject(): see the note in EnergyCalPreserveWindow - emitReject() suppresses
      //  its deferred finished() emit unless the dialog is already hidden, so calling it from a
      //  signal that does not hide the dialog silently does nothing.  hide() also defers the
      //  finished()->userCanceled()->deleteAuxWindow() teardown out of the
      //  displayedSpectrumChanged emission we are inside.
      m_specChangedConection = viewer->displayedSpectrumChanged().connect( this, &AuxWindow::hide );
      
      finished().connect( this, &FileUploadDialog::userCanceled );
      
      rejectWhenEscapePressed();
      
      show();
      
      if( m_isPhone )
      {
        resizeScaledWindow( 1.0, 1.0 );
        repositionWindow( 0, 0 );
      }else
      {
        // If we dont explicitly set width, the dialog will creepy in width.
        const int vw = viewer->renderedWidth();
        const double w = (vw < 100) ? 375.0 : (((vw > 100) && (vw < 400)) ? (vw - 10.0) : 400.0);
        
        setWidth( WLength(w, WLength::Unit::Pixel) );
        resizeToFitOnScreen();
        centerWindow();
      }
    }//FileUploadDialog constructor

  public:
    void toLarge( const ::int64_t size_tried )
    {
      m_manager->fileTooLarge( size_tried );
      
      if( m_specChangedConection.isConnected() )
        m_specChangedConection.disconnect();
      AuxWindow::deleteAuxWindow( this );
    }
    
    void userCanceled()
    {
      if( m_specChangedConection.isConnected() )
        m_specChangedConection.disconnect();
      
      AuxWindow::deleteAuxWindow( this );
    }
    
    void finishUpload()
    {
      if( m_specChangedConection.isConnected() )
        m_specChangedConection.disconnect();
      
      m_manager->finishQuickUpload( m_fileUpload, m_type );
      AuxWindow::deleteAuxWindow( this );
    }
    
    virtual ~FileUploadDialog()
    {
      if( m_specChangedConection.isConnected() )
        m_specChangedConection.disconnect();
    }//~FileUploadDialog()
    
  };//class FileUploadDialog

#if( USE_QR_CODES )
void displayQrDialog( const vector<QRSpectrum::QrCodeEncodedSpec> urls, const size_t index,
                     const SpecUtils::SpectrumType type )
{
  WString seqnum;
  if( urls.size() <= 1 )
    seqnum = WString::tr("smm-qr-sequence-single");
  else
    seqnum = WString::tr("smm-qr-sequence-multi")
              .arg( static_cast<int>(index + 1) )
              .arg( static_cast<int>(urls.size()) );
  
  WString title;
  if( urls.size() > 1 )
    title = WString::tr("smm-qr-title").arg( seqnum );
  
  WString desc = WString::tr("smm-qr-desc")
                  .arg(seqnum)
                  .arg( WString::tr(SpecUtils::descriptionText(type)) );
  
  SimpleDialog *dialog = QrCode::displayTxtAsQrCode( urls[index].m_url, title, desc );
  
  if( (index + 1) < urls.size() )
  {
    WPushButton *btn = dialog->addButton( WString::tr("smm-next-qr"), WidgetUtils::ButtonRole::Neutral );
    btn->clicked().connect( btn, [=](){
      displayQrDialog( urls, index + 1, type );
    } );
  }//if( (index + 1) < urls.size() )
}//void displayQr( vector<QRSpectrum::QrCodeEncodedSpec> urls )

/** This dialog box gets shown when a multi-part QR code is received, but not all parts.
 Once all parts are handed to this dialog, it will load the spectrum, and close.
 
 TODO:
 - When part-1 of a spectrum is received, we could display some of the information/spectrum
 */
class MultiUrlSpectrumDialog : public SimpleDialog
{
  friend class SimpleDialog;
  SpecMeasManager *m_manager;
  InterSpec *m_interspec;
  vector<SpecUtils::EncodedSpectraInfo> m_urls;

protected:
  // Constructor is protected; use SimpleDialog::make<MultiUrlSpectrumDialog>() to create.
  MultiUrlSpectrumDialog( SpecMeasManager *manager, InterSpec *viewer )
  : SimpleDialog( WString::tr("musd-dialog-title"), "&nbsp;" ),
    m_manager( manager ),
    m_interspec( viewer )
  {
    assert( manager );
    assert( viewer );

#if( IOS || ANDROID )
    WPushButton *btn = addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
#else
    addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
#endif
    
    finished().connect( m_manager, &SpecMeasManager::multiSpectrumDialogDone );
    
#if( IOS || ANDROID )
    btn->clicked().connect( this, &MultiUrlSpectrumDialog::removePrevUrlsFile );
    
    try
    {
      rapidxml::file<char> input_file( prevUrlFile().c_str() ); //Will throw if doesnt exist
      
      rapidxml::xml_document<char> doc;
      doc.parse<rapidxml::parse_default>( input_file.data() );
      
      vector<string> prev_urls;
      XML_FOREACH_CHILD( url_node, &doc, "Url" )
      {
        prev_urls.push_back( SpecUtils::xml_value_str(url_node) );
      }
      
      // Previous versions left the file behind after having received, and opened, the whole spectrum.
      if( !prev_urls.empty()
         && (prev_urls.size() >= SpecUtils::get_spectrum_url_info(prev_urls.front()).m_number_urls) )
        throw runtime_error( "Spectrum was already opened" );
      
      for( const string &url : prev_urls )
        addUrl( url );
    }catch( std::exception & )
    {
      removePrevUrlsFile();
    }//try / catch get previous results
#endif //#if( IOS || ANDROID )
  }//MultiUrlSpectrumDialog

public:

#if( IOS || ANDROID )
  static std::string prevUrlFile()
  {
    const string datadir = InterSpec::writableDataDirectory();
    return SpecUtils::append_path(datadir, "prev_spec_uri.xml");
  }
  
  void updatePrevUrlsFile()
  {
    removePrevUrlsFile();
    
    if( m_urls.empty() )
      return;
    
    try
    {
      rapidxml::xml_document<char> doc;
      
      for( const SpecUtils::EncodedSpectraInfo &url : m_urls )
      {
        const char *value = doc.allocate_string( url.m_orig_url.c_str(), url.m_orig_url.size() + 1 );
        rapidxml::xml_node<> *node = doc.allocate_node( rapidxml::node_element, "Url", value );
        doc.append_node( node );
      }//for( const QRSpectrum::EncodedSpectraInfo &url : m_urls )
      
      ofstream prev_url_file( prevUrlFile().c_str(), ios::out | ios::binary );
      if( !prev_url_file.is_open() )
        throw runtime_error( "Unable to open file for output ('" + prevUrlFile() + "')" );
      
      rapidxml::print( std::ostream_iterator<char>(prev_url_file), doc, 0 );
    }catch( std::exception &e )
    {
      cerr << "Error writing prev_spec_uri.xml: " << e.what() << endl;
    }//try / catch
  }//void updatePrevUrlsFile()
  
  
  void removePrevUrlsFile()
  {
    try
    {
      const string datafile = prevUrlFile();
      
      if( SpecUtils::is_file(datafile) )
        SpecUtils::remove_file( datafile );
    }catch( std::exception & )
    {
    }
  }//void removePrevUrlsFile()
#endif //#if( IOS || ANDROID )
  
  void addUrl( const string &url_unencoded_url )
  {
    using SpecUtils::EncodedSpectraInfo;
    
    try
    {
      const EncodedSpectraInfo info = SpecUtils::get_spectrum_url_info( url_unencoded_url );
      assert( info.m_number_urls > 1 );
      
      
      // Check if incoming CRC-16 matches previous (i.e., is same spectrum)
      if( !m_urls.empty() && (info.m_crc != m_urls[0].m_crc) )
      {
        passMessage( WString::tr("musd-err-diff-spec"), WarningWidget::WarningMsgMedium );
        m_urls.clear();
      }
      
      // Check to see if we have already received this URL
      for( const SpecUtils::EncodedSpectraInfo &i : m_urls )
      {
        if( i.m_url_num == info.m_url_num )
        {
          passMessage( WString::tr("musd-err-duplicate-url"), WarningWidget::WarningMsgMedium );
          return;
        }
      }//for( const QRSpectrum::EncodedSpectraInfo &i : m_urls )
      
      m_urls.push_back( info );
      
      std::sort( begin(m_urls), end(m_urls),
          []( const EncodedSpectraInfo &lhs, const EncodedSpectraInfo &rhs ) -> bool {
        return lhs.m_url_num < rhs.m_url_num;
      } );
      
      if( m_urls.size() == info.m_number_urls )
      {
        vector<string> urls;
        for( const auto &i : m_urls )
          urls.push_back( i.m_orig_url );
        
        vector<SpecUtils::UrlSpectrum> specs = SpecUtils::decode_spectrum_urls( urls );
        assert( specs.size() == 1 );
        
        
        auto specmeas = make_shared<SpecMeas>();
        {
          shared_ptr<SpecUtils::SpecFile> specfile = SpecUtils::to_spec_file( specs );
          // Copy only the SpecFile base subobject; SpecMeas-specific state is left at defaults.
          static_cast<SpecUtils::SpecFile &>( *specmeas ) = *specfile;
        }
        
        m_manager->multiSpectrumDialogDone();
        
        string display_name = WString::tr("musd-from-qr-file-name").toUTF8();
        if( specs.size() && (specs[0].m_title.size() > 2) )
          display_name = specs[0].m_title;
        
#if( IOS || ANDROID )
        removePrevUrlsFile();
#endif
        
        m_interspec->userOpenFile( specmeas, display_name );
        accept();
        return;
      }//if( m_urls.size() == info.m_number_urls )
      
      
      // TODO: we could show a partial spectrum, or some of its information here.
      //if( m_urls[0].m_spectrum_number == 0 )
      //  vector<UrlSpectrum> spec = spectrum_decode_first_url( m_urls[0].m_data );
      //std::shared_ptr<SpecUtils::SpecFile> to_spec_file( const std::vector<UrlSpectrum> &meas );
      
      string urls_list;
      for( size_t i = 0; i < m_urls.size(); ++i )
      {
        if( i && (i+1)== m_urls.size() )
          urls_list += " and ";
        else if( i )
          urls_list += ", ";
        urls_list += std::to_string( 1 + m_urls[i].m_url_num );
      }
      
      WString msg = WString::tr("musd-received-urls-list")
                      .arg(urls_list)
                      .arg( static_cast<int>(info.m_number_urls) );
      assert( m_msgContents );
      m_msgContents->setText( msg );
      
#if( IOS || ANDROID )
      updatePrevUrlsFile();
#endif
    }catch( std::exception &e )
    {
      assert( m_title );
      assert( m_msgContents );
      m_msgContents->setText( WString::tr("musd-err-decoding-url").arg(e.what()) );
      
#if( IOS || ANDROID )
      removePrevUrlsFile();
#endif
    }
  }//void addUrl( const string &url )
};//MultiUrlSpectrumDialog
#endif //USE_QR_CODES
  

/** Searches the image if an `<img />` element for a QR code.

 @param sender_id The string ID of the element that should be used to emit the found/not-found signal
 @param img The JS ref to the <img /> element holding the image to process
 @param numTimesMoreCall For some reason, a search for the QR code can randomly fail for one call, and then succeed the next with nothing changing; I dont know why, and it makes me uneasy.  But to work around this, this function will recursively call itself this many times.

 Emits the 'QrDecodedFromImg' signal when found/not-found.
 */
WT_DECLARE_WT_MEMBER
(SearchForQrUsingCanvas, Wt::JavaScriptFunction, "SearchForQrUsingCanvas",
 async function( sender_id, img, numTimesMoreCall )
{
  try
  {
    const originalCanvas = document.createElement('canvas');
    originalCanvas.width = Math.max(img.width, img.naturalWidth ? img.naturalWidth : 0);
    originalCanvas.height = Math.max(img.height, img.naturalHeight ? img.naturalHeight : 0);
    const originalCtx = originalCanvas.getContext('2d');
    originalCtx.drawImage(img, 0, 0);
    
    
    // Function to resize the canvas contents - if each QR code element is too large, the
    //  zxing heuristics may not work out.
    function resizeCanvas(scaleFactor) {
      const resizedCanvas = document.createElement('canvas');
      const resizedCtx = resizedCanvas.getContext('2d');
      resizedCanvas.width = originalCanvas.width * scaleFactor;
      resizedCanvas.height = originalCanvas.height * scaleFactor;
      resizedCtx.drawImage(originalCanvas, 0, 0, originalCanvas.width, originalCanvas.height, 0, 0, resizedCanvas.width, resizedCanvas.height);
      return resizedCanvas;
    };//function resizeCanvas
    
    // Function to adjust image properties
    //  wcjohns knowns nothing about image transformations - this function was thanks to a LLM - seems to work, kinda
    function adjustImage(canvas, options) {
      const ctx = canvas.getContext('2d');
      const imageData = ctx.getImageData(0, 0, canvas.width, canvas.height);
      const data = imageData.data; // Pixel data (RGBA)
      
      const {
        exposure = 1.0,       // Exposure multiplier (default: 1.0)
        contrast = 1.0,       // Contrast multiplier (default: 1.0)
        saturation = 1.0,     // Saturation multiplier (default: 1.0)
        highlights = 0.0,     // Highlights adjustment (default: 0.0)
        shadows = 0.0         // Shadows adjustment (default: 0.0)
      } = options;
      
      for (let i = 0; i < data.length; i += 4) {
        let r = data[i], g = data[i + 1], b = data[i + 2];
        
        // Adjust exposure
        r *= exposure;
        g *= exposure;
        b *= exposure;
        
        // Adjust contrast
        r = ((r - 128) * contrast) + 128;
        g = ((g - 128) * contrast) + 128;
        b = ((b - 128) * contrast) + 128;
        
        // Adjust highlights and shadows
        r += highlights - shadows;
        g += highlights - shadows;
        b += highlights - shadows;
        
        // Adjust saturation
        const avg = (r + g + b) / 3; // Calculate average intensity
        r += (r - avg) * saturation;
        g += (g - avg) * saturation;
        b += (b - avg) * saturation;
        
        // Clamp values to [0, 255]
        data[i] = Math.min(255, Math.max(0, r));
        data[i + 1] = Math.min(255, Math.max(0, g));
        data[i + 2] = Math.min(255, Math.max(0, b));
      }
      
      // Put the adjusted image data back onto the canvas
      ctx.putImageData(imageData, 0, 0);

      return canvas;
    };//function adjustImage(...)
    
    
    // We will make a number of transforms to try an look for the QR code in.
    //  These have NOT been carefully chosen - will need adjusting as we run into pictures that dont work
    let canvas_transforms_to_try = [
      function(){return resizeCanvas(0.75);},
      function(){return resizeCanvas(0.5);},
      function(){return resizeCanvas(0.25);},
      function(){return resizeCanvas(0.15);},
      function(){ //increase contrast
        let c = resizeCanvas(1.0);
        adjustImage(c, {
          exposure: 1.0,    // exposure - leave nominal
          contrast: 1.5,    // Increase contrast
          saturation: 1.0,  // leave saturation
          highlights: 0,    // Brighten highlights - adds to pixel values (e.g. 0,255)
          shadows: 0        // Darken shadows - subtracts to pixel values (e.g. 0,255)
        });
        return c;
      },
      function(){ return adjustImage( resizeCanvas(0.5), { contrast: 1.5 });  }, //cut size in half and increase contrast
      function(){ return adjustImage( resizeCanvas(1.0), { contrast: 1.5 });  }, //Leaves size alone, but increases contrast
      function(){ return adjustImage( resizeCanvas(1.0), { highlights: 20 }); },
      function(){ return adjustImage( resizeCanvas(1.0), { exposure: 1.2 });  },
      function(){ return adjustImage( resizeCanvas(1.0), { exposure: 0.8 });  },
      function(){ return adjustImage( resizeCanvas(1.0), { shadows: 20 });    }
    ];//let canvas_transforms_to_try = [...]
  
    let error_status = null;
    const zxing = await ZXing();
    
    async function LookForQrCode( blobData ){
      const arrBuf = await blobData.arrayBuffer();
      const u8Buffer = new Uint8Array( arrBuf );
      
      let zxingBuffer = zxing._malloc(u8Buffer.length);
      zxing.HEAPU8.set(u8Buffer, zxingBuffer);
      
      const results = zxing.readBarcodesFromImage(zxingBuffer, u8Buffer.length, true, "QRCode", 0xff);
      zxing._free(zxingBuffer);

      console.log( "results:", results );

      const firstRes = (results.size() > 0) ? results.get(0) : null;
      
      if( (results.size() === 0)
         || (firstRes && firstRes.error && (firstRes.error.length !== 0) && (!firstRes.text || firstRes.text.length)) )
      {
        if( firstRes && firstRes.error && (firstRes.error.length !== 0) )
        {
          console.log( "QR-code reading error:", firstRes.error );
          if( !error_status )
            error_status = { status: -1, msg: "" + firstRes.error };
        }else
        {
          // No QR-code found
          console.log( "No QR-code found." );
          if( !error_status )
            error_status = { status: 0, msg: "" };
        }
      }else
      {
        console.log( "Successfully got QR-code results." );
        let uri = "";
        for( let i = 0; i < results.size(); i += 1)
        {
          const { format, text, bytes, error } = results.get(i);
          uri += (uri.length ? "\n" : "") + btoa(text);
          //console.log( "text: ", text, "\nerror:", error );
        }
        
        Wt.emit( sender_id, 'QrDecodedFromImg', results.size(), uri );
        return;
      }//if( error ) / else
      
      
      if( canvas_transforms_to_try.length > 0 )
      {
        const xform = canvas_transforms_to_try.shift();
        const new_canvas = xform();
        new_canvas.toBlob( LookForQrCode, 'image/png' );
        return;
      }

      if( numTimesMoreCall && (numTimesMoreCall > 0) )
      {
        setTimeout( function(){ Wt.WT.SearchForQrUsingCanvas( sender_id, img, numTimesMoreCall-1 ); }, 1 );
      }else
      {
        Wt.emit( sender_id, 'QrDecodedFromImg', error_status ? error_status.status : 0, error_status ? error_status.msg : "" );
      }
    };//function LookForQrCode
    
    
    // Convert the image to PNG format
    originalCanvas.toBlob( LookForQrCode, 'image/png' );
  }catch( err )
  {
    console.log( "qr decode error (1): ", err );
    Wt.emit( sender_id, 'QrDecodedFromImg', -999, "There was an error when calling decoding routine." );
  }
}
);
  
  
class UploadedImgDisplay : public WContainerWidget
{
protected:
  InterSpec *m_viewer;
  std::string m_display_name;
  std::string m_mimetype;
  
  SpecUtils::SpectrumType m_upload_type;
  
  /** I like the QR -code auto search running automatically when a image is detected, but
   I'm not quite yet confident enough in the implementation to have things just run.
   
   After some more use/testing (including on the different platforms), we'll maybe always auto search.
   */
  bool m_autoQrCodeSearch;
  
  WImage *m_image;
  WMemoryResource *m_resource;
  
  /** Will be nullptr. if `m_autoQrCodeSearch == true` */
  WPushButton *m_checkForQrCodeBtn;
  
  /** Will be nullptr. if `m_autoQrCodeSearch == false` */
  WText *m_qrCodeStatusTxt;
  
  JSignal<int,std::string> m_qrDecodeSignal;
#if( USE_LLM_INTERFACE )
  JSignal<std::string, std::string, int, int> m_resizedImageForLlmSignal;
#endif
  std::function<void()> m_close_parent_dialog;
  
  /** Cleanup functions for sub-dialogs (e.g., QR-scan result dialogs) spawned by this
    widget, run from the destructor.  Each lambda must capture a
    `Wt::Core::observing_ptr<SimpleDialog>` (not a raw pointer) so it safely no-ops if
    the user already dismissed that sub-dialog — `SimpleDialog` self-destructs on
    `finished()`, so by the time this widget dies, those dialogs may already be gone.
    (Pre-Wt4 this was achieved via `wApp->bind( boost::bind(...) )`, which Wt4 removed.)
   */
  vector<std::function<void()>> m_cleanups;
  
  void close_parent_dialog()
  {
    m_close_parent_dialog();
  }
  
  void apply_uris( const vector<string> &uris )
  {
    assert( !uris.empty() );
    if( uris.empty() )
      return;
    
#if( USE_QR_CODES )
    // For spectrum files, we could just call `m_viewer->handleAppUrl( uri );`, but then we
    //  cant preserve if the user dropped it in as a foreground, background, or secondary,
    //  and also I'm not sure how multi-qr-code URIs would work out, so we'll decode and
    //  load spectrum file URIs totally here.
    bool is_spec_uris = true;
    for( const string &uri : uris )
    {
      is_spec_uris &= (SpecUtils::istarts_with(uri, "RADDATA://")
                      || SpecUtils::istarts_with(uri, "interspec://G0/"));
    }
    
    if( is_spec_uris )
    {
      try
      {
        bool decoded = false;
        SpecUtils::EncodedSpectraInfo info;
        
        // The URIs may be percent encoded - we'll try up to 3 levels of decoding them
        //  (probably not the case for QR-codes that they would ever be encoded more than
        //  once, but JIC)
        vector<string> unencoded_uris = uris;
        for( size_t i = 0; !decoded && (i < 3); ++i )
        {
          try
          {
            info = SpecUtils::get_spectrum_url_info( unencoded_uris.front() );
            decoded = true;
          }catch( std::exception & )
          {
            // Assume all URIs are percent encoded the same number of times
            for( string &uri : unencoded_uris )
              uri = SpecUtils::url_decode( uri );
          }//
        }//for( try to decode URL as spectrum )
        
        if( decoded )
        {
          shared_ptr<SpecMeas> specmeas;
          
          vector<SpecUtils::UrlSpectrum> spectra;
          if( info.m_number_urls == 1 )
          {
            spectra = SpecUtils::spectrum_decode_first_url( unencoded_uris.front() );
          }else if( (info.m_number_urls > 1) && (info.m_number_urls == unencoded_uris.size()) )
          {
            spectra = SpecUtils::decode_spectrum_urls( unencoded_uris );
          }//if( one URL ) / else
          
          if( spectra.empty() )
            throw runtime_error( "No gamma measurements in URL/QR code" );
          
          shared_ptr<SpecUtils::SpecFile> specfile = SpecUtils::to_spec_file( spectra );
          assert( specfile && specfile->num_measurements() );
          
          if( !specfile || (specfile->num_measurements() < 1) || (specfile->num_gamma_channels() < 7) )
            throw runtime_error( "No gamma measurements in URL/QR code" );
          
          string display_name = m_display_name.empty() ? WString::tr("uid-qr-code-pic").toUTF8() : m_display_name;
          
          specmeas = make_shared<SpecMeas>();
          reinterpret_cast<SpecUtils::SpecFile &>( *specmeas ) = *specfile;
          specmeas->set_filename( display_name );
          
          if( specmeas && (specmeas->num_measurements() >= 1) )
          {
            SpecMeasManager *fileManager = m_viewer->fileManager();
            SpectraFileModel *fileModel = fileManager->model();
            
            auto header = make_shared<SpectraFileHeader>( true, m_viewer );
            header->setFile( display_name, specmeas );
            fileManager->addToTempSpectrumInfoCache( specmeas );
            const int row = fileModel->addRow( header );
            fileManager->displayFile( row, specmeas, m_upload_type, true, true, SpecMeasManager::VariantChecksToDo::None );
            
            m_close_parent_dialog();
            return;
          }//if( specmeas && (specmeas->num_measurements() >= 1) )
        }//if( decoded )
      }catch( std::exception &e )
      {
        cerr << "Failed to decode spectrum URI from image - will let handleAppUrl() deal with things: " << e.what() << endl;
      }
    }//if( a spectrum URI )
#endif //USE_QR_CODES
    
    // If we are here - its not valid spectrum file URIs, so we'll just handle them as if the OS
    //  had past them off to the app.
    for( const string uri : uris )
      m_viewer->handleAppUrl( uri );
    
    m_close_parent_dialog();
  }//void apply_uris( const vector<string> &uris )
  
  
  void qr_check_result( const int num_qr, const string b64_value )
  {
    vector<string> initial_uris;
    if( num_qr > 1 )
    {
      SpecUtils::split( initial_uris, b64_value, "\n\r" );
    }else
    {
      initial_uris.push_back( b64_value );
    }
    
    if( (num_qr <= 0) || initial_uris.empty() || (initial_uris.size() > 14) )
    {
      WString title, content;
      
      if( (num_qr == 0) && b64_value.empty() )
      {
        if( m_autoQrCodeSearch && m_qrCodeStatusTxt )
        {
          m_qrCodeStatusTxt->setText( WString::tr("uid-no-qr-found") );
          return;
        }
        
        title = WString::tr("uid-no-qr-found-title");
        content = WString::tr("uid-no-qr-content");
      }else
      {
        title = WString::tr("uid-err-qr-search-title");
        content = WString::tr("uid-err-qr-search-content");
        content.arg( num_qr );
        
        if( b64_value.size() < 128 )
          content.arg( Wt::Utils::htmlEncode(b64_value) );
        else
          content.arg( Wt::Utils::htmlEncode(b64_value.substr(0,125) + "...") );
        
        if( m_autoQrCodeSearch && m_qrCodeStatusTxt )
        {
          m_qrCodeStatusTxt->setText( WString("{1} &#9432;").arg(title) );
          passMessage( WString::tr("<div>{1}</div>{2}").arg(title).arg(content), WarningWidget::WarningMsgHigh );
          return;
        }
      }//if( (num_qr == 0) && b64_value.empty() )
      
      SimpleDialog *dialog = SimpleDialog::make( title, content );
      dialog->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );

      // If we delete this UploadedImgDisplay, then dont leave QR-code dialogs dangling.
      // observing_ptr auto-nulls if the user already dismissed `dialog`.
      Wt::Core::observing_ptr<SimpleDialog> dlg_obs( dialog );
      m_cleanups.push_back( [dlg_obs](){
        if( dlg_obs )
          dlg_obs->done( Wt::DialogCode::Accepted );
      } );

      return;
    }//if( num_qr <= 0 )
    

    vector<string> cleaned_up_uris;
    for( string &uri : initial_uris )
    {
      uri = Wt::Utils::base64Decode(uri);
      
      size_t uri_pos = SpecUtils::ifind_substr_ascii( uri, "interspec://" );
      if( uri_pos == string::npos )
        uri_pos = SpecUtils::ifind_substr_ascii( uri, "raddata://" );
      
      //TODO: maybe also accept text with a "G0/xxx/" or "G0/xxxx/" anywhere (where 'x' is a hex digit).
      
      if( uri_pos == 0 )
        cleaned_up_uris.push_back( uri );
      else if( uri_pos != string::npos )
        cleaned_up_uris.push_back( uri.substr(uri_pos) );
    }//for( string &val : initial_uris )
    
    
    if( (cleaned_up_uris.size() != initial_uris.size()) || cleaned_up_uris.empty() )
    {
      // Right now we'll be conservative, and if any QR code had a invalid URI, we wont
      //  use any of them
      WString content;
      
      if( initial_uris.size() > 1 )
      {
        const size_t num_invalid = initial_uris.size() -  cleaned_up_uris.size();
        content = WString::tr("uid-some-invalid-qrs").arg( static_cast<int>(num_invalid) );
      }else
      {
        content = WString::tr("uid-qr-didnt-have-uri");
      }
 
      if( m_autoQrCodeSearch && m_qrCodeStatusTxt )
      {
        m_qrCodeStatusTxt->setText( WString::tr("uid-invalid-qr") );
        return;
      }
      
      SimpleDialog *dialog = SimpleDialog::make( WString::tr("uid-invalid-uri"), content );
      dialog->addButton( WString::tr("Okay"), WidgetUtils::ButtonRole::Affirm );

      // If we delete this UploadedImgDisplay, then dont leave QR-code dialogs dangling.
      // observing_ptr auto-nulls if the user already dismissed `dialog`.
      Wt::Core::observing_ptr<SimpleDialog> dlg_obs( dialog );
      m_cleanups.push_back( [dlg_obs](){
        if( dlg_obs )
          dlg_obs->done( Wt::DialogCode::Accepted );
      } );

      return;
    }//if( cleaned_up_uris.size() != initial_uris.size() )
    
    WString title, content;
    if( cleaned_up_uris.size() > 1 )
    {
      title = WString::tr("uid-multi-qr-found-title").arg( static_cast<int>(cleaned_up_uris.size()) );
      content = WString::tr("uid-multi-qr-found-content");
      
      if( m_autoQrCodeSearch && m_qrCodeStatusTxt )
        m_qrCodeStatusTxt->setText(  WString::tr("uid-multi-qr-status").arg( static_cast<int>(cleaned_up_uris.size()) )  );
    }else if( cleaned_up_uris.size() > 0 )
    {
      title = WString::tr("uid-qr-found-title");
      
      assert( !cleaned_up_uris.empty() );
      string short_uri = cleaned_up_uris.front();
      SpecUtils::utf8_limit_str_size(short_uri, 32);
      
      content = WString::tr("uid-qr-found-content").arg( short_uri );
      
      if( m_autoQrCodeSearch && m_qrCodeStatusTxt )
        m_qrCodeStatusTxt->setText( WString::tr("uid-found-qr") );
    }//if( cleaned_up_uris.size() > 1 )
    
    SimpleDialog *dialog = SimpleDialog::make( title, content );
    WPushButton *btn = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
    btn->clicked().connect( this, [this, cleaned_up_uris](){ apply_uris( cleaned_up_uris ); } );
    btn->clicked().connect( this, &UploadedImgDisplay::close_parent_dialog );
    
    btn = dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );

    // If we delete this UploadedImgDisplay, then dont leave QR-code dialogs dangling.
    // observing_ptr auto-nulls if the user already dismissed `dialog`.
    Wt::Core::observing_ptr<SimpleDialog> dlg_obs( dialog );
    m_cleanups.push_back( [dlg_obs](){
      if( dlg_obs )
        dlg_obs->done( Wt::DialogCode::Accepted );
    } );
  }//void qr_check_result( const int num_qr, const string b64_value )
  
  
  void check_for_qr_from_canvas()
  {
    LOAD_JAVASCRIPT(wApp, "SpecMeasManager.cpp", "SpecMeasManager", wtjsSearchForQrUsingCanvas);
    wApp->require( "InterSpec_resources/assets/js/zxing-cpp-wasm/zxing_reader.js", "zxing_reader.js" );

    this->doJavaScript( "Wt.WT.SearchForQrUsingCanvas('" + this->id() + "'," + m_image->jsRef() + ", 5);" );
  }//void check_for_qr_from_canvas()


#if( USE_LLM_INTERFACE )
  void sendToLlm()
  {
    if( !m_image || !m_resource )
      return;

    // JavaScript: draw image to canvas at reduced size (max 2048px), export as base64
    const string js =
      "(function(){"
      "  var img = " + m_image->jsRef() + ";"
      "  if(!img) return;"
      "  var canvas = document.createElement('canvas');"
      "  var maxSize = 2048;"
      "  var w = img.naturalWidth, h = img.naturalHeight;"
      "  if(w > maxSize || h > maxSize){"
      "    var scale = maxSize / Math.max(w, h);"
      "    w = Math.round(w * scale);"
      "    h = Math.round(h * scale);"
      "  }"
      "  canvas.width = w;"
      "  canvas.height = h;"
      "  var ctx = canvas.getContext('2d');"
      "  ctx.drawImage(img, 0, 0, w, h);"
      "  var mime = '" + m_mimetype + "';"
      "  var outMime = (mime === 'image/png') ? 'image/png' : 'image/jpeg';"
      "  var quality = (outMime === 'image/jpeg') ? 0.85 : undefined;"
      "  var dataUrl = canvas.toDataURL(outMime, quality);"
      "  var base64 = dataUrl.split(',')[1];"
      "  " + m_resizedImageForLlmSignal.createCall( {"base64", "outMime", "w", "h"} ) + ";"
      "})();";

    doJavaScript( js );
  }//void sendToLlm()


  void handleResizedImageForLlm( const string &base64, const string &mime,
                                  int w, int h )
  {
    LlmToolGui *llmTool = m_viewer->currentLlmTool();
    if( llmTool )
    {
      llmTool->stageImage( base64, mime, m_display_name, w, h );
      m_close_parent_dialog();
    }
  }//void handleResizedImageForLlm(...)
#endif
  
  
  void embed_in_n42()
  {
    if( !m_resource )
      return;
    
    const vector<unsigned char> data = m_resource->data();
    if( data.empty() )
    {
      passMessage( WString::tr("uid-err-getting-data"), WarningWidget::WarningMsgHigh );
      return;
    }
          
    shared_ptr<SpecMeas> meas = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
    if( !meas )
    {
      passMessage( WString::tr("uid-err-no-foreground-embedd"), WarningWidget::WarningMsgHigh );
      return;
    }
          
    SpecUtils::MultimediaData multi;
    multi.remark_ = "Image file embedded using InterSpec.";
    multi.descriptions_= "filename: " + m_display_name;
          
    string data_str;
    data_str.resize( data.size() );
    memcpy( &(data_str[0]), data.data(), data.size() );
    const string base_64_encoded = Wt::Utils::base64Encode( data_str );
    multi.data_.resize( base_64_encoded.size() );
    memcpy( multi.data_.data(), base_64_encoded.data(), base_64_encoded.size() );
    multi.data_encoding_ = SpecUtils::MultimediaData::EncodingType::BinaryBase64;
    multi.capture_start_time_ = SpecUtils::time_point_t{};
    multi.file_uri_ = m_display_name;
    multi.mime_type_ = m_mimetype;
          
    meas->add_multimedia_data( multi );
    m_viewer->checkEnableViewImageMenuItem();
    
    passMessage( WString::tr("uid-image-embed-conf"), WarningWidget::WarningMsgInfo );
    
    m_close_parent_dialog();  //Wt then also hides the dialog cover, or moves it to below another open dialog
  }//void embed_in_n42()
  
public:
  
  UploadedImgDisplay( InterSpec *interspec,
                     const std::string &display_name, 
                     const char *mimetype,
                     const size_t filesize,
                     std::ifstream &infile,
                     SimpleDialog *dialog,
                     SpecUtils::SpectrumType type )
    : WContainerWidget(),
  m_viewer( interspec ),
  m_display_name( display_name ),
  m_mimetype( mimetype ),
  m_upload_type( type ),
  m_autoQrCodeSearch( true ),
  m_image( nullptr ),
  m_resource( nullptr ),
  m_checkForQrCodeBtn( nullptr ),
  m_qrCodeStatusTxt( nullptr ),
  m_qrDecodeSignal( this, "QrDecodedFromImg", false)
#if( USE_LLM_INTERFACE )
  , m_resizedImageForLlmSignal( this, "ResizedImageForLlm", false )
#endif
  {
    // Capture the parent dialog by observing_ptr.  In normal operation the parent
    // outlives this child widget (children destruct first), but using observing_ptr
    // keeps the capture safe if that invariant is ever broken.
    Wt::Core::observing_ptr<SimpleDialog> parent_obs( dialog );
    m_close_parent_dialog = [parent_obs](){
      if( parent_obs )
        parent_obs->done( Wt::DialogCode::Accepted );
    };

    // Incase we find a QR code in the image, lets avoid `dialog` being called to front of view
    //  multiple times, which can cause some jank since there will be a dialog asking if the
    //  user wants to use the URL in the QR code.  Even with this call, the dialog will be brought
    //  forward a single time
    dialog->doNotUseMultpleBringstoFront();

    WText *t = addNew<WText>( WString::tr("uid-image-not-spectrum") );
    t->addStyleClass( "NonSpecOtherFile" );

    const size_t max_disp_size = 16*1024*1024;

    if( filesize > max_disp_size )
    {
      WText *errort = addNew<WText>( WString::tr("uid-err-to-large") );
      errort->addStyleClass( "NonSpecError" );
      return;
    }//if( filesize > max_disp_size )

    vector<uint8_t> totaldata( filesize );
    const bool success = infile.read( (char *)&(totaldata[0]), filesize ).good();

    if( !success )
    {
      WText *errort = addNew<WText>( WString::tr("uid-err-reading-upload") );
      errort->addStyleClass( "NonSpecError" );
      return;
    }//if( !success )

    auto resourceOwned = std::make_unique<WMemoryResource>( mimetype );
    m_resource = resourceOwned.get();
    m_resource->setData( totaldata );
    addChild( std::move(resourceOwned) );

    auto imageOwned = std::make_unique<WImage>();
    m_image = imageOwned.get();
    m_image->setImageLink( WLink(m_resource->url()) );
    m_image->addStyleClass( "NonSpecImgFile" );
    addWidget( std::move(imageOwned) );

    // Wt centers the dialog at first render, when the image hasn't loaded yet and
    // the dialog is still title-height only.  Once the image arrives the dialog
    // grows downward from that origin, ending up well below center.  Re-trigger
    // centerDialog on the parent SimpleDialog once the <img> reports it has loaded.
    m_image->imageLoaded().connect( "function(){"
      "const dlg = document.getElementById('" + dialog->id() + "');"
      "if(dlg && dlg.wtObj && dlg.wtObj.centerDialog) dlg.wtObj.centerDialog();"
    "}" );

    WContainerWidget *btn_div = addNew<WContainerWidget>();
    btn_div->addStyleClass( "ImgFileBtnBar" );

    if( m_autoQrCodeSearch )
    {
      m_qrCodeStatusTxt = btn_div->addNew<WText>();
      HelpSystem::attachToolTipOn( m_qrCodeStatusTxt, WString::tr("uid-tt-auto-qr"),
                                  true );
    }else
    {
      m_checkForQrCodeBtn = btn_div->addNew<WPushButton>( WString::tr("uid-check-for-qr-btn") );
      m_checkForQrCodeBtn->setStyleClass( "LinkBtn NonSpecQrCodeBtn" );
    }//if( m_autoQrCodeSearch ) / else
    
    
    m_qrDecodeSignal.connect( this, [this]( int num_qr, std::string b64_value ){ qr_check_result( num_qr, b64_value ); } );
    
    // We will draw the image to a canvas, and use that
    if( m_autoQrCodeSearch )
    {
      LOAD_JAVASCRIPT(wApp, "SpecMeasManager.cpp", "SpecMeasManager", wtjsSearchForQrUsingCanvas);
      wApp->require( "InterSpec_resources/assets/js/zxing-cpp-wasm/zxing_reader.js", "zxing_reader.js" );
        
      assert( m_qrCodeStatusTxt );
      m_qrCodeStatusTxt->setText( WString::tr("uid-looking-for-qr") );
        
      // If `imageLoaded()` is never called, it means the image couldnt be displayed, for example
      //  if image file is invalid, or a HEIC on Windows.
      m_image->imageLoaded().connect( "function(){ Wt.WT.SearchForQrUsingCanvas('" + this->id() + "'," + m_image->jsRef() + ", 5); }" );
      m_image->imageLoaded().connect( this, [this](){ m_qrCodeStatusTxt->setText( WString("Looking for QR-codes.") ); } );
    }else
    {
      m_checkForQrCodeBtn->clicked().connect( this, &UploadedImgDisplay::check_for_qr_from_canvas );
      m_checkForQrCodeBtn->disable();
      m_image->imageLoaded().connect( m_checkForQrCodeBtn, &WPushButton::enable );
    }
    
        
    if( m_viewer->measurment( SpecUtils::SpectrumType::Foreground ) )
    {
      WPushButton *embedbtn = btn_div->addNew<WPushButton>( WString::tr("uid-embed-image-btn") );
      embedbtn->setStyleClass( "LinkBtn NonSpecEmbedBtn" );
      embedbtn->clicked().connect( this, &UploadedImgDisplay::embed_in_n42 );
    }//if( m_viewer->measurment( SpecUtils::SpectrumType::Foreground ) )

#if( USE_LLM_INTERFACE )
    {
      LlmToolGui *llmTool = m_viewer->currentLlmTool();
      if( llmTool && llmTool->canAcceptImages() )
      {
        m_resizedImageForLlmSignal.connect( this, [this]( std::string b64, std::string mime,
                                                          int w, int h ){
          handleResizedImageForLlm( std::move(b64), std::move(mime), w, h );
        } );

        WPushButton *sendToLlmBtn = btn_div->addNew<WPushButton>( WString::tr("uid-send-to-llm-btn") );
        sendToLlmBtn->setStyleClass( "LinkBtn NonSpecSendToLlmBtn" );
        sendToLlmBtn->clicked().connect( this, &UploadedImgDisplay::sendToLlm );
      }
    }
#endif
  }//UploadedImgDisplay constructor
  
  
  virtual ~UploadedImgDisplay()
  {
    for( const auto &fcn : m_cleanups )
      fcn();
  }//~UploadedImgDisplay()
  
};//UploadedImgDisplay
  
}//namespace



/* Import Spectrum Files dialog, used to upload foreground, background, 2nd foreground */

class UploadBrowser : public AuxWindow
{
  friend class AuxWindow;

protected:
  // Constructor is protected; use AuxWindow::make<UploadBrowser>() to create.
  UploadBrowser( SpecMeasManager *manager )
  : AuxWindow( "Import Spectrum Files",
               (AuxWindowProperties::IsModal
                | AuxWindowProperties::DisableCollapse
                | AuxWindowProperties::EnableResize) ),
  m_manager( manager )
  {
    auto layoutOwned = std::make_unique<Wt::WGridLayout>();
    WGridLayout *layout = layoutOwned.get();
    contents()->setLayout( std::move(layoutOwned) );

    auto uploadText = std::make_unique<WLabel>( WString::tr("foreground-label") );
    auto fileUploadOwned = std::make_unique<WFileUpload>();
    WFileUpload *m_fileUpload = fileUploadOwned.get();
    m_fileUpload->changed().connect( m_fileUpload, &Wt::WFileUpload::upload );
    m_fileUpload->uploaded().connect( this, [this, m_fileUpload](){ m_manager->finishQuickUpload( m_fileUpload, SpectrumType::Foreground ); } );
    m_fileUpload->fileTooLarge().connect( this, []( const ::int64_t size_tried ){ SpecMeasManager::fileTooLarge( size_tried ); } );

    auto uploadText2 = std::make_unique<WLabel>( WString::tr("background-label") );
    auto fileUpload2Owned = std::make_unique<WFileUpload>();
    WFileUpload *m_fileUpload2 = fileUpload2Owned.get();
    m_fileUpload2->changed().connect( m_fileUpload2, &Wt::WFileUpload::upload );
    m_fileUpload2->uploaded().connect( this, [this, m_fileUpload2](){ m_manager->finishQuickUpload( m_fileUpload2, SpectrumType::Background ); } );
    m_fileUpload2->fileTooLarge().connect( this, []( const ::int64_t size_tried ){ SpecMeasManager::fileTooLarge( size_tried ); } );

    auto uploadText3 = std::make_unique<WLabel>( WString::tr("secondary-label") );
    auto fileUpload3Owned = std::make_unique<WFileUpload>();
    WFileUpload *m_fileUpload3 = fileUpload3Owned.get();
    m_fileUpload3->changed().connect( m_fileUpload3, &Wt::WFileUpload::upload );
    m_fileUpload3->uploaded().connect( this, [this, m_fileUpload3](){ m_manager->finishQuickUpload( m_fileUpload3, SpectrumType::SecondForeground ); } );
    m_fileUpload3->fileTooLarge().connect( this, []( const ::int64_t size_tried ){ SpecMeasManager::fileTooLarge( size_tried ); } );

    layout->addWidget( std::move(uploadText), 0, 0 );
    layout->addWidget( std::move(fileUploadOwned), 0, 1 );
    layout->addWidget( std::move(uploadText2), 1, 0 );
    layout->addWidget( std::move(fileUpload2Owned), 1, 1 );
    layout->addWidget( std::move(uploadText3), 2, 0 );
    layout->addWidget( std::move(fileUpload3Owned), 2, 1 );
    layout->addWidget( std::make_unique<WText>(""), 3, 0 );
    
    
    WPushButton *cancel = addCloseButtonToFooter();
    cancel->clicked().connect( this, [this](){ hide(); } );

    layout->setRowStretch( 3, 1 );

    rejectWhenEscapePressed();
    finished().connect( this, [this](){ AuxWindow::deleteAuxWindow( this ); } );
    
    
    rejectWhenEscapePressed();

    centerWindow();
    show();
  }//UploadBrowser

public:
  virtual ~UploadBrowser()
  {
  }
  
protected:
  SpecMeasManager  *m_manager;
};//class UploadBrowser


SpecMeasManager::SpecMeasManager( InterSpec *viewer )
  : WObject(),
    m_spectrumManagerWindow( nullptr ),
    m_treeView( nullptr ),
    m_parkedTreeView( nullptr ),
    m_fileModel( nullptr ),
    m_fileUpload( NULL ),
    m_viewer( viewer ),
    m_setButton ( NULL),
    m_setAsForeground ( NULL),
    m_setAsBackground ( NULL),
    m_setAsSecForeground ( NULL),
    m_combineToNewFileButton ( NULL),
    m_subsetOfMeasToNewFileButton( nullptr ),
    m_sumSpectraButton( nullptr ),
    m_saveButton ( NULL),
    m_deleteButton ( NULL),
    m_removeForeButton ( NULL),
    m_removeBackButton ( NULL),
    m_removeFore2Button ( NULL),
    m_foregroundDragNDrop( std::make_unique<FileDragUploadResource>() ),
    m_secondForegroundDragNDrop( std::make_unique<FileDragUploadResource>() ),
    m_backgroundDragNDrop( std::make_unique<FileDragUploadResource>() ),
#if( USE_BATCH_GUI_TOOLS )
    m_batchDragNDrop( nullptr ),
#endif
    m_multiUrlSpectrumDialog( nullptr ),
    m_destructMutex( new std::mutex() ),
    m_destructed( new bool(false) ),
    m_previousStatesDialog( nullptr ),
    m_processingUploadDialog( nullptr ),
    m_nonSpecFileDialog( nullptr ),
#if( USE_BATCH_GUI_TOOLS )
    m_batchDialog( nullptr ),
#endif
    m_processingUploadTimer{}
{
  std::unique_ptr<UndoRedoManager::BlockUndoRedoInserts> undo_blocker;
  if( viewer && viewer->undoRedoManager() )
    undo_blocker.reset( new UndoRedoManager::BlockUndoRedoInserts() );
  
  wApp->useStyleSheet( "InterSpec_resources/SpecMeasManager.css" );
  if( viewer )
    viewer->useMessageResourceBundle( "SpecMeasManager" );
  
  // The table is owned by `m_parkedTreeView` while the Spectrum Manager window isnt showing
  std::unique_ptr<RowStretchTreeView> treeView = std::make_unique<RowStretchTreeView>();
  m_treeView = treeView.get();
  m_parkedTreeView = std::move( treeView );
  m_fileModel = std::make_shared<SpectraFileModel>();
  m_treeView->setModel( m_fileModel );
  m_treeView->selectionChanged().connect( this, [this](){ selectionChanged(); } );
  
  // File names and titles can be edited in the table; see `SpectraFileModel::isEditable(...)`.
  //  Not `EditOption::SaveWhenClosed`, which would make Escape save instead of cancel; the delegate
  //  saves when the editor loses focus, and `deleteSpectrumManager()` saves any open editor.
  m_treeView->setEditTriggers( EditTrigger::DoubleClicked );
  m_treeView->setEditOptions( EditOption::SingleEditor );
  // One delegate per column, as the view connects to each delegates `closeEditor()` per column set.
  m_treeView->setItemDelegateForColumn( SpectraFileModel::kDisplayName, make_shared<SaveOnBlurItemDelegate>() );
  m_treeView->setItemDelegateForColumn( SpectraFileModel::kTitle, make_shared<SaveOnBlurItemDelegate>() );

  // TODO: (20241028) it doesn't appear necessary to show and then delete the spectrum manager window - but leaving until after v1.0.13 release
  startSpectrumManager(); //initializes
  deleteSpectrumManager(); //deletes instance
    
  m_sql = viewer->sql();

  // Every displayed spectrum file should be in m_fileModel; this catches any code path that
  //  displays a SpecMeas without adding it (or after removing it).
  viewer->displayedSpectrumChanged().connect( this, [this]( SpecUtils::SpectrumType,
                    std::shared_ptr<SpecMeas> meas, std::set<int>, std::vector<std::string> ){
    ensureInFileModel( meas );
  } );

  // The files are taken from the resources, so they get deleted once opened, instead of when the session ends.
  m_foregroundDragNDrop->fileDrop().connect( this, [this]( const std::string &name, const std::string &spoolName ){
    handleFileDrop( name, spoolName, SpectrumType::Foreground, m_foregroundDragNDrop->takeSpooledFile( spoolName ) );
  } );
  m_secondForegroundDragNDrop->fileDrop().connect( this, [this]( const std::string &name, const std::string &spoolName ){
    handleFileDrop( name, spoolName, SpectrumType::SecondForeground, m_secondForegroundDragNDrop->takeSpooledFile( spoolName ) );
  } );
  m_backgroundDragNDrop->fileDrop().connect( this, [this]( const std::string &name, const std::string &spoolName ){
    handleFileDrop( name, spoolName, SpectrumType::Background, m_backgroundDragNDrop->takeSpooledFile( spoolName ) );
  } );

  m_foregroundDragNDrop->dataReceived().connect( this, [this]( uint64_t num_bytes_recieved, uint64_t num_bytes_total ){
    handleDataRecievedStatus( num_bytes_recieved, num_bytes_total, SpectrumType::Foreground );
  } );

  m_secondForegroundDragNDrop->dataReceived().connect( this, [this]( uint64_t num_bytes_recieved, uint64_t num_bytes_total ){
    handleDataRecievedStatus( num_bytes_recieved, num_bytes_total, SpectrumType::SecondForeground );
  } );

  m_backgroundDragNDrop->dataReceived().connect( this, [this]( uint64_t num_bytes_recieved, uint64_t num_bytes_total ){
    handleDataRecievedStatus( num_bytes_recieved, num_bytes_total, SpectrumType::Background );
  } );

#if( USE_BATCH_GUI_TOOLS )
  m_batchDragNDrop = std::make_unique<FileDragUploadResource>();
  m_batchDragNDrop->fileDrop().connect( this, &SpecMeasManager::showBatchDialog );
#endif

  m_drfDragNDrop = std::make_unique<FileDragUploadResource>();
  m_drfDragNDrop->fileDrop().connect( this, [this]( const std::string &name, const std::string &spoolName ){
    handleDrfFileDrop( name, spoolName, m_drfDragNDrop->takeSpooledFile( spoolName ) );
  } );
}// SpecMeasManager

//Moved what use to be SpecMeasManager, out to a startSpectrumManager() to correct modal issues
void SpecMeasManager::startSpectrumManager()
{
  const bool showToolTips = UserPreferences::preferenceValue<bool>( "ShowTooltips", m_viewer );

  if( m_spectrumManagerWindow )
  {
    m_spectrumManagerWindow->show();
    m_spectrumManagerWindow->centerWindow();
    m_spectrumManagerWindow->resizeToFitOnScreen();
    
    return;
  }//if( m_spectrumManagerWindow )
  
    m_spectrumManagerWindow = AuxWindow::make( WString::tr("smm-window-title"),
                    (AuxWindowProperties::IsModal
                     | AuxWindowProperties::TabletNotFullScreen
                     | AuxWindowProperties::DisableCollapse
                     | AuxWindowProperties::SetCloseable
                     ) );
    m_spectrumManagerWindow->addStyleClass( "SpecMeasManager" );
    
    WContainerWidget *title = m_spectrumManagerWindow->titleBar();
    title->addStyleClass( "SpectraFileManagerHeader" );
    
    m_spectrumManagerWindow->finished().connect( this, [this](){ displayIsBeingHidden(); } );
    // collapsed().connect( this, [this](){ displayIsBeingHidden(); } );
    m_spectrumManagerWindow->expanded().connect( this, [this](){ displayIsBeingShown(); } );
    
    auto uploadDivOwned = std::make_unique<WContainerWidget>();
    WContainerWidget *uploadDiv = uploadDivOwned.get();
    uploadDiv->setStyleClass( "uploadDiv" );

    uploadDiv->addNew<WText>( WString::tr("smm-load-spec-from") );

    Wt::WPushButton* uploadButton = uploadDiv->addNew<Wt::WPushButton>( WString::tr("app-mi-file-open") );
    uploadButton->clicked().connect(  this, &SpecMeasManager::uploadSpectrum );
    HelpSystem::attachToolTipOn(uploadButton, WString::tr("smm-tt-upload-file"),
                                showToolTips );
    uploadButton->setIcon( "InterSpec_resources/images/file_search.png" );
    uploadButton->setMargin(10, Wt::Side::Left);

#if( USE_DB_TO_STORE_SPECTRA )
    Wt::WPushButton* importButton = uploadDiv->addNew<Wt::WPushButton>( WString::tr("app-mi-file-prev") );
    importButton->clicked().connect( this, [this](){ browsePrevSpectraAndStatesDb(); } );
    HelpSystem::attachToolTipOn(importButton, WString::tr("app-mi-tt-file-prev"),
                                showToolTips );
    importButton->setIcon( "InterSpec_resources/images/db_small_white.png" );
    importButton->setMargin(2, Wt::Side::Left);

#endif
    
    // Lets the user choose which table columns are shown; saved as the "SpecMgrColumns" preference.
    WPushButton *columnsBtn = uploadDiv->addNew<WPushButton>();
    columnsBtn->setStyleClass( "SpecMgrColumnsBtn" );
    HelpSystem::attachToolTipOn( columnsBtn, WString::tr("smm-tt-columns-menu"), showToolTips );
    {
      // A plain WPopupMenu, like "Display as", so it stays a compact dropdown on phones too.
      //  The items are not checkable ones - Wt toggles those twice when their checkbox is clicked
      //  (once for the checkbox, once for the click reaching the item) - instead each click toggles
      //  the column, and the "ColShown" style class draws a check mark.
      auto columnsMenuOwned = std::make_unique<WPopupMenu>();
      columnsMenuOwned->setHideOnSelect( false );
      columnsMenuOwned->addStyleClass( "SpecMgrColumnsMenu" );
      const vector<bool> shown = shownColumns();
      for( int col = SpectraFileModel::kDisplayName + 1; col < SpectraFileModel::NumDisplayFields; ++col )
      {
        WMenuItem *item = columnsMenuOwned->addItem( Wt::asString( m_fileModel->headerData( col ) ) );
        item->toggleStyleClass( "ColShown", shown[col] );
        item->triggered().connect( this, [this, col, item](){
          setColumnShown( col, !shownColumns()[col] );
          item->toggleStyleClass( "ColShown", shownColumns()[col] );
        } );
      }
      columnsBtn->setMenu( std::move(columnsMenuOwned) );
    }

    Wt::WContainerWidget *treeDiv   = createTreeViewDiv();
    Wt::WContainerWidget *buttonBar = createButtonBar();

    WContainerWidget *content = m_spectrumManagerWindow->contents();

    WGridLayout *layout = m_spectrumManagerWindow->stretcher();
    layout->addWidget( std::move(uploadDivOwned), 0, 0 );
    layout->addWidget( std::unique_ptr<WWidget>(treeDiv), 1, 0 );
    layout->addWidget( std::unique_ptr<WWidget>(buttonBar), 2, 0 );
    layout->setRowStretch( 1, 10 );

    layout->setVerticalSpacing( 0 );
    layout->setHorizontalSpacing( 0 );
    layout->setContentsMargins( 5, 5, 5, 5 );

    if( auto *parentWidget = dynamic_cast<WWebWidget *>(content) )
      parentWidget->setHiddenKeepsGeometry(true);
    
    content->setOverflow(Overflow::Visible,Orientation::Vertical); //necessary for menu to not be covered by footer
    //content->setStyleClass("filemanageroverflow");
    
    
    WPushButton *cancel = m_spectrumManagerWindow->addCloseButtonToFooter();
    cancel->clicked().connect( m_spectrumManagerWindow.get(), &AuxWindow::hide );
    
    
    // Make it so it can't be totally deformed
    //  setMinimumSize( 500, 400 );
    m_spectrumManagerWindow->finished().connect( this, [this](){ deleteSpectrumManager(); } );
    m_spectrumManagerWindow->rejectWhenEscapePressed();
    m_spectrumManagerWindow->resizeWindow( 800, 550 );
    m_spectrumManagerWindow->centerWindow();
    
    selectionChanged();
  
  if( m_viewer && m_viewer->undoRedoManager() && m_viewer->undoRedoManager()->canAddUndoRedoNow() )
    m_spectrumManagerWindow->addChild( std::make_unique<UndoRedoManager::BlockGuiUndoRedo>() ); // BlockGuiUndoRedo is WObject, so this `new` doesnt leak
  
  UndoRedoManager *undoRedo = m_viewer->undoRedoManager();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecMeasManager *manager = viewer->fileManager();
      if( manager )
        manager->deleteSpectrumManager();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecMeasManager *manager = viewer->fileManager();
      if( manager )
        manager->startSpectrumManager();
    };
    
    undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Open Spectrum Manager.");
  }//if( undo )
} //startSpectrumManager()


SpecMeasManager::~SpecMeasManager()
{
  std::lock_guard<std::mutex> lock( *m_destructMutex );
  
  (*m_destructed) = true;

  if( m_nonSpecFileDialog )
    closeNonSpecFileDialog();

#if( USE_DB_TO_STORE_SPECTRA )
  // The window refers back to this manager.
  closePrevSpectraAndStatesDb();
#endif

  // The session is ending, so there is no need for the headers to write the files they track to
  //  temporary files when the SpecMeas objects are destructed (e.g., when `m_tempSpectrumInfoCache`
  //  is destructed below) - the headers would just delete the files right after.
  for( int row = 0; m_fileModel && (row < m_fileModel->rowCount()); ++row )
  {
    const shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( row );
    if( header )
      header->dontSaveWhenDeleted();
  }//for( loop over files )

  // These WResources are solely owned by this manager (no widget parent); the unique_ptr members free
  //  them (and any temp files they hold) when the manager is destroyed.
} // SpecMeasManager::~SpecMeasManager()


FileDragUploadResource *SpecMeasManager::dragNDrop( SpecUtils::SpectrumType type )
{
  switch( type )
  {
    case SpectrumType::Foreground:
      return m_foregroundDragNDrop.get();
    case SpectrumType::SecondForeground:
      return m_secondForegroundDragNDrop.get();
    case SpectrumType::Background:
      return m_backgroundDragNDrop.get();
  }//switch( type )

  throw std::runtime_error( "Serious problem in SpecMeasManager::dragNDrop(..)" );
  return NULL;
}//FileDragUploadResource *dragNDrop( SpecUtils::SpectrumType type )

FileDragUploadResource *SpecMeasManager::foregroundDragNDrop()
{
  return m_foregroundDragNDrop.get();
}

FileDragUploadResource *SpecMeasManager::secondForegroundDragNDrop()
{
  return m_secondForegroundDragNDrop.get();
}

FileDragUploadResource *SpecMeasManager::backgroundDragNDrop()
{
  return m_backgroundDragNDrop.get();
}

#if( USE_BATCH_GUI_TOOLS )
FileDragUploadResource *SpecMeasManager::batchDragNDrop()
{
  return m_batchDragNDrop.get();
}
#endif


FileDragUploadResource *SpecMeasManager::drfDragNDrop()
{
  return m_drfDragNDrop.get();
}


void SpecMeasManager::extractAndOpenFromZip( const std::string &spoolName,
                                             WButtonGroup *group,
                                             WTreeView *table,
                                             AuxWindow *window,
                                             WModelIndex index )
{
  try
  {
    //const string fileInZip = selection->valueText().toUTF8();
    if( !index.isValid() )
    {
      WModelIndexSet selected = table->selectedIndexes();
      if( selected.size() )
        index = *selected.begin();
    }
    
    if( !index.isValid() )
      throw runtime_error( "No file selected" );
    
    const SpecUtils::SpectrumType type = SpecUtils::SpectrumType( group->checkedId() );
    
    // The user may have double-clicked the size column
    const string fileInZip = Wt::asString( index.model()->index(index.row(), 0).data() ).toUTF8();
    
    const string tmppath = SpecUtils::temp_dir();
    string tmpfile = SpecUtils::temp_file_name( "", tmppath );
    BOOST_SCOPE_EXIT(&tmpfile)
    {
      if( !tmpfile.empty() )
        SpecUtils::remove_file( tmpfile );
    } BOOST_SCOPE_EXIT_END
    
    ifstream zipfilestrm = open_to_read( spoolName );
    
    ZipArchive::FilenameToZipHeaderMap headers
                                    = ZipArchive::open_zip_file( zipfilestrm );
    
    if( !headers.count(fileInZip) )
      throw runtime_error( "Couldnt find file in zip" );

    {
#ifdef _WIN32
      const std::wstring wtmpfile = SpecUtils::convert_from_utf8_to_utf16(tmpfile);
      ofstream tmpfilestrm( wtmpfile.c_str(), ios::out | ios::binary );
#else
      ofstream tmpfilestrm( tmpfile.c_str(), ios::out | ios::binary );
#endif
      const ZipSecurityLimits limits = zip_security_limits();
      ZipArchive::read_file_from_zip( zipfilestrm, headers[fileInZip], tmpfilestrm, limits.member );
    }
    
    handleFileDropWorker( fileInZip, tmpfile, type, wApp );

  }catch( std::exception & )
  {
    passMessage( WString::tr("smm-err-zip"), 2 );
  }//try / catch
  
  if( window ) AuxWindow::deleteAuxWindow( window );
}//SpecMeasManager::extractAndOpenFromZip(...)


bool SpecMeasManager::isZipFile( const std::string &path )
{
  ifstream test = open_to_read( path );
  return (test.get()==0x50 && test.get()==0x4B && test.get()==0x03 && test.get()==0x04);
}//bool isZipFile( const std::string &path )


bool SpecMeasManager::handleZippedFile( const std::string &name,
                                        const std::string &spoolName,
                                        const SpecUtils::SpectrumType spectrum_type,
                                        std::shared_ptr<const SpooledFile> file )
{
  try
  {
    WApplication *app = WApplication::instance();
    
    if( !app )
      app = dynamic_cast<WApplication *>( m_viewer->parent() );
    
    assert(app);

    WApplication::UpdateLock lock(app);

    if (!lock)
    {
      cerr << "SpecMeasManager::handleZippedFile: failed to get app lock." << endl;
      return false;
    }

    // Make sure we have the CSS we need
    app->useStyleSheet("InterSpec_resources/SpecMeasManager.css");


    ifstream zipfilestrm = open_to_read( spoolName );
    
    ZipArchive::FilenameToZipHeaderMap headers = ZipArchive::open_zip_file( zipfilestrm );
    const ZipSecurityLimits limits = zip_security_limits();
    try
    {
      ZipArchive::validate_archive_for_extraction( headers, limits.member, limits.aggregate );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("smm-err-zip-limits").arg( e.what() )
                     .arg( static_cast<int>(limits.member.max_uncompressed_bytes / (1024*1024)) )
                     .arg( static_cast<int>(limits.aggregate / (1024*1024)) ), WarningWidget::WarningMsgHigh );
      return true;
    }
    
    
    vector<string> filenames;
    vector<uint32_t> uncompresssize;
    for( const ZipArchive::FilenameToZipHeaderMap::value_type &t : headers )
    {
      // Folders cant be opened, and "__MACOSX/", and files with the names below, only have information macOS or Windows
      //  keeps about the other files.
      const string leaf_name = t.first.substr( t.first.find_last_of( "/\\" ) + 1 );
      if( t.first.empty() || t.second->is_directory()
         || SpecUtils::iends_with( t.first, ".zip" ) || SpecUtils::starts_with( t.first, "__MACOSX/" )
         || (leaf_name == ".DS_Store") || SpecUtils::starts_with( leaf_name, "._" )
         || SpecUtils::iequals_ascii( leaf_name, "Thumbs.db" ) || SpecUtils::iequals_ascii( leaf_name, "desktop.ini" ) )
        continue;
      filenames.push_back( t.first );
      uncompresssize.push_back( t.second->uncompressed_size );
    }
    
    const bool validtype = ((spectrum_type==SpectrumType::Foreground)
                             || (spectrum_type==SpectrumType::SecondForeground)
                             || (spectrum_type==SpectrumType::Background));

    WString txt = WString::tr( name.size() ? "smm-zip-sel-file" : "smm-zip-sel-file-no-name")
                  .arg( name )
                  .arg( (m_viewer->isPhone() ? "" : "<br />") );
    auto tOwned = std::make_unique<WText>( txt );
    WText *t = tOwned.get();
    //WSelectionBox *selection = new WSelectionBox();

    auto tableOwned = std::make_unique<RowStretchTreeView>();
    RowStretchTreeView *table = tableOwned.get();
    table->setRootIsDecorated( false );
    table->setAlternatingRowColors( true );
    table->setSelectionMode( Wt::SelectionMode::Single );
    table->addStyleClass( "FilesInZipTable" );
    auto modelShared = std::make_shared<WStandardItemModel>();
    WStandardItemModel *model = modelShared.get();
    table->setModel( modelShared );
    model->insertColumns( 0, 2 );
    model->setHeaderData( 0, Wt::Orientation::Horizontal, WString::tr("smm-zip-filename-hdr"), Wt::ItemDataRole::Display );
    model->setHeaderData( 1, Wt::Orientation::Horizontal, WString::tr("smm-zip-kilobyte-hdr"), Wt::ItemDataRole::Display );
    auto delegateShared = std::make_shared<WItemDelegate>();
    delegateShared->setTextFormat( "%.1f" );
    table->setItemDelegateForColumn( 1, delegateShared );


    auto typecbOwned = std::make_unique<WContainerWidget>();
    WContainerWidget *typecb = typecbOwned.get();
    auto cblayoutOwned = std::make_unique<WGridLayout>();
    WGridLayout *cblayout = cblayoutOwned.get();
    cblayout->setContentsMargins( 2, 0, 0, 0 );
    cblayout->setVerticalSpacing( 0 );
    cblayout->setHorizontalSpacing( 0 );
    typecb->setLayout( std::move(cblayoutOwned) );
    auto group = std::make_shared<WButtonGroup>();
    auto btn0 = std::make_unique<Wt::WRadioButton>( WString::tr("Foreground") );
    Wt::WRadioButton *button = btn0.get();
    group->addButton(button, toint(SpectrumType::Foreground) );
    cblayout->addWidget( std::move(btn0), 0, 0, Wt::AlignmentFlag::Center );
    auto btn1 = std::make_unique<WRadioButton>( WString::tr("Background") );
    button = btn1.get();
    group->addButton(button, toint(SpectrumType::Background) );
    cblayout->addWidget( std::move(btn1), 0, 1, Wt::AlignmentFlag::Center );
    auto btn2 = std::make_unique<Wt::WRadioButton>( WString::tr("Secondary") );
    button = btn2.get();
    group->addButton(button, toint(SpectrumType::SecondForeground) );
    cblayout->addWidget( std::move(btn2), 0, 2, Wt::AlignmentFlag::Center );
    
    if( validtype )
    {
      group->setCheckedButton( group->button(toint(spectrum_type)) );
      typecb->hide();
    }else if( !m_viewer->displayedHistogram(SpectrumType::Foreground) )
    {
      group->setCheckedButton( group->button(toint(SpectrumType::Foreground)) );
      typecb->hide();
    }else
    {
      group->setCheckedButton( group->button(toint(SpectrumType::Foreground)) );
    }
    
    AuxWindow *window = AuxWindow::make( WString::tr("smm-zip-window-title"),
                  (AuxWindowProperties::IsModal
                   | AuxWindowProperties::TabletNotFullScreen
                   | AuxWindowProperties::EnableResize) );
    window->stretcher()->addWidget( std::move(tOwned), 0, 0 );
    //window->stretcher()->addWidget( selection, 1, 0 );
    window->stretcher()->addWidget( std::move(tableOwned), 1, 0 );
    window->stretcher()->addWidget( std::move(typecbOwned), 2, 0 );
    window->stretcher()->setRowStretch( 1, 1 );
    window->stretcher()->setContentsMargins( 9, 9, 9, 2 );
    
    size_t maxnumchars = 0;
    for( size_t i = 0; i < filenames.size(); ++i )
    {
      const string &n = filenames[i];
      maxnumchars = std::max( maxnumchars, n.size() );
      
      //selection->addItem( n );
      
      {
        auto item = std::make_unique<WStandardItem>();
        item->setText( n );
        model->setItem( static_cast<int>(i), 0, std::move(item) );
      }
      {
        auto item = std::make_unique<WStandardItem>();
        const double sizekb = uncompresssize[i]/1024.0;
        item->setData( sizekb, Wt::ItemDataRole::Display );
        model->setItem( static_cast<int>(i), 1, std::move(item) );
      }
    }//for( size_t i = 0; i < filenames.size(); ++i )
    
    //if( selection->count() == 0 )
    if( model->rowCount() == 0 )
    {
      if( window ) AuxWindow::deleteAuxWindow( window );
      return false;
    //}if( selection->count() == 1 )
    }else if( model->rowCount() == 1 && validtype )
    {
      extractAndOpenFromZip( spoolName, group.get(), table, window, model->index(0,0) );
      return (uncompresssize[0] > 0);

/*
      //const string fileInZip = selection->itemText(0).toUTF8();
      const string fileInZip = filenames[0]; //Wt::asString(model->data(0, 0)).toUTF8();
      const string tmppath = SpecUtils::temp_dir();
      string tmpfile = SpecUtils::temp_file_name( fileInZip, tmppath );
      
      ofstream tmpfilestrm( tmpfile.c_str(), ios::out | ios::binary );
      size_t nbytes = 0;
      
      try
      {
        nbytes = ZipArchive::read_file_from_zip( zipfilestrm,
                                        headers.begin()->second, tmpfilestrm );
        handleFileDropWorker( fileInZip, tmpfile.string<string>(), type, Wt::WApplication::instance() );
      }catch( std::exception & )
      {
      }
      
      SpecUtils::remove_file( tmpfile.string<string>() );
      
      if( window ) AuxWindow::deleteAuxWindow( window );

      return (nbytes > 0);
*/
    }
    
    //Fix the width of column 1, so it is independant of window width
    table->Wt::WTreeView::setColumnWidth( 1, WLength(5,WLength::Unit::FontEm) );
    
    //Set column 0 to have a stretchy width so it will expand to full width.
    table->setColumnWidth( 0, 150 /*WLength(maxnumchars,WLength::Unit::FontEx)*/ );
    
    if( !m_viewer->isPhone() )
    {
      //If were not on a phone, lets roughly pre-calculate the window size, so
      //  we can size the window so it will center properly when displayed.
      //  This sizing code has not been tested well at all.
      window->setMaximumSize( m_viewer->renderedWidth(), m_viewer->renderedHeight() - 20 );
      
      //Give the window a concrete width/height so window will center properly.
      const int sh = m_viewer->renderedHeight();
      const int sw = m_viewer->renderedWidth();
      const int nrows = model->rowCount();
      const double tableheight = 10 + nrows*table->rowHeight().toPixels()
                                  + table->headerHeight().toPixels();
      const double height = min( tableheight + 180.0, sh-20.0);
      window->setHeight( height );
      
      const double txtw = 7.9*maxnumchars;
      if( (txtw+60) < 0.85*sw )
        window->setWidth( max(txtw,min(300.0,0.95*(sw-60))) + 60.0 );
      else
        window->setWidth( 0.85*sw );
    }//if( !m_viewer->isPhone() )
    
    window->rejectWhenEscapePressed();
    Wt::WPushButton *closeButton = window->addCloseButtonToFooter( WString::tr("Cancel"));
    closeButton->clicked().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );
    window->finished().connect( window, [window](){ AuxWindow::deleteAuxWindow( window ); } );

    WPushButton *openButton = window->footer()->addNew<WPushButton>( WString::tr("smm-zip-display-btn") );
    WidgetUtils::applyButtonRole( openButton, WidgetUtils::ButtonRole::Affirm );
    openButton->disable();
    //selection->activated().connect( openButton, &WPushButton::enable );
    table->clicked().connect( openButton, &WPushButton::enable );
    // `file` is captured so the ZIP file is there until the window, and with it these connections, are deleted.
    table->doubleClicked().connect( this, [this, spoolName, file, group, table, window]( const WModelIndex &index ){
      extractAndOpenFromZip( spoolName, group.get(), table, window, index );
    } );

    //openButton->clicked().connect( this, [this, spoolName, group, table, window](){ extractAndOpenFromZip( spoolName, type, selection, window ); } );
    openButton->clicked().connect( this, [this, spoolName, file, group, table, window](){ extractAndOpenFromZip( spoolName, group.get(), table, window, WModelIndex() ); } );
    
    window->centerWindow();
    window->disableCollapse();
    window->show();
    
    if( app )
      app->triggerUpdate();
  }catch( std::exception & )
  {
    return false;
  }
  
  return true;
}//void handleZippedFile(...)



template<size_t N, size_t M>
bool check_magic_number( const uint8_t (&magic_num)[N], const uint8_t (&data)[M] )
{
  return (0 == memcmp( magic_num, data, (N < M ? N : M)));
}


SpecMeasManager::NonSpecFileClassification
SpecMeasManager::classifyNonSpecFileHeader( const uint8_t *header,
                                            const size_t headerLen,
                                            const size_t fileSize ) const
{
  NonSpecFileClassification result;

  // --- Case-insensitive search of `term` in the header buffer. ---
  auto header_contains = [header, headerLen]( const std::string &term ) -> bool {
    const char * const char_start = (const char *)header;
    const char * const char_end = char_start + headerLen;
    const auto pos = std::search( char_start, char_end, begin(term), end(term),
                                 [](unsigned char a, unsigned char b) -> bool {
      return (std::tolower(a) == std::tolower(b));
    } );
    return (pos != char_end);
  };

  // --- Case-sensitive search; returns byte offset or -1. ---
  auto position_in_header = [header, headerLen]( const std::string &term ) -> int {
    const char * const char_start = (const char *)header;
    const char * const char_end = char_start + headerLen;
    const auto pos = std::search( char_start, char_end, begin(term), end(term),
                                 [](unsigned char a, unsigned char b) -> bool {
      return (a == b);
    } );
    if( pos == char_end )
      return -1;
    return static_cast<int>( pos - char_start );
  };

  // --- Both `term1` and `term2` appear on the same comma/tab-delimited line. ---
  auto header_line_has_both = [header, headerLen]( const std::string &term1,
                                                   const std::string &term2 ) -> bool {
    const char *buf = (const char *)header;
    size_t buf_len = strnlen( buf, headerLen );

    // Skip past UTF-8 BOM if present
    if( (buf_len >= 3)
       && (static_cast<uint8_t>(buf[0]) == 0xEF)
       && (static_cast<uint8_t>(buf[1]) == 0xBB)
       && (static_cast<uint8_t>(buf[2]) == 0xBF) )
    {
      buf += 3;
      buf_len -= 3;
    }

    const string header_str( buf, buf_len );

    vector<string> lines;
    SpecUtils::split( lines, header_str, "\r\n" );

    for( const string &line : lines )
    {
      vector<string> fields;
      SpecUtils::split( fields, line, ",\t" );
      if( fields.size() < 2 )
        continue;

      bool has_term1 = false, has_term2 = false;
      for( const string &field : fields )
      {
        const string f = SpecUtils::to_lower_ascii_copy( field );
        if( SpecUtils::istarts_with( f, term1.c_str() ) )
          has_term1 = true;
        if( SpecUtils::istarts_with( f, term2.c_str() ) )
          has_term2 = true;
      }

      if( has_term1 && has_term2 )
        return true;
    }
    return false;
  };

  // Matches `magic` against the start of the header (case sensitive).
  auto starts_with_bytes = [header, headerLen]( const uint8_t *magic, size_t magic_len ) -> bool {
    return (headerLen >= magic_len) && (0 == memcmp(header, magic, magic_len));
  };

  // Whether the first element of an XML file starts with `tag`; a byte-order mark, the XML declaration, and comments may
  //  come before it.
  auto first_element_is = [header, headerLen]( const std::string &tag ) -> bool {
    const string text( (const char *)header, headerLen );
    size_t pos = SpecUtils::starts_with( text, "\xEF\xBB\xBF" ) ? 3 : 0;
    while( (pos = text.find_first_not_of( " \t\r\n", pos )) != string::npos )
    {
      const bool is_comment = (text.compare( pos, 4, "<!--" ) == 0);
      if( !is_comment && (text.compare( pos, 2, "<?" ) != 0) )
        return (text.compare( pos, tag.size(), tag ) == 0);

      const string end_str = is_comment ? "-->" : "?>";
      pos = text.find( end_str, pos );
      if( pos == string::npos )
        return false;
      pos += end_str.size();
    }
    return false;
  };

  // --- ICD2 check: an XML file containing N42-derivative-of-ICD2 markers. ---
  //  Treated as unambiguous: ICD2 files contain '<' early on and would otherwise be
  //  misclassified as a DRF/ShieldingSource XML.  Return immediately with one candidate.
  if( std::find( header, header + headerLen, uint8_t(60) /* '<' */ ) != (header + headerLen) )
  {
    string datastr( (const char *)header, headerLen );
    if( SpecUtils::icontains( datastr, "n42ns:" )
       || SpecUtils::icontains( datastr, "AnalysisResults" )
       || SpecUtils::icontains( datastr, "AlarmInformation" )
       || SpecUtils::icontains( datastr, "DNDOARSchema" )
       || SpecUtils::icontains( datastr, "DNDOEWSchema" ) )
    {
      result.candidates.push_back( NonSpecFileKind::Icd2 );
      return result;
    }
  }

  // --- Magic-number checks for compressed/archive/image/document formats. ---
  const uint8_t zip_mn[]    = { 0x50, 0x4B, 0x03, 0x04 };
  const uint8_t rar4_mn[]   = { 0x52, 0x61, 0x72, 0x21, 0x1A, 0x07, 0x00 };
  const uint8_t rar5_mn[]   = { 0x52, 0x61, 0x72, 0x21, 0x1A, 0x07, 0x01, 0x00 };
  const uint8_t tar_mn[]    = { 0x75, 0x73, 0x74, 0x61, 0x72 };  // "ustar", at offset 257
  const uint8_t zip7_mn[]   = { 0x37, 0x7A, 0xBC, 0xAF, 0x27, 0x1C };
  const uint8_t gz_mn[]     = { 0x1F, 0x8B };

  const uint8_t gifold_mn[] = { 0x47, 0x49, 0x46, 0x38, 0x37, 0x61 };
  const uint8_t gifnew_mn[] = { 0x47, 0x49, 0x46, 0x38, 0x39, 0x61 };
  const uint8_t tiffle_mn[] = { 0x49, 0x49, 0x2A, 0x00 };
  const uint8_t tiffbe_mn[] = { 0x4D, 0x4D, 0x00, 0x2A };
  const uint8_t jpeg1_mn[]  = { 0xFF, 0xD8, 0xFF, 0xDB };
  const uint8_t jpeg2_mn[]  = { 0xFF, 0xD8, 0xFF, 0xE0 };
  const uint8_t jpeg3_mn[]  = { 0x49, 0x46, 0x00, 0x01 };
  const uint8_t jpeg4_mn[]  = { 0xFF, 0xD8, 0xFF, 0xE1 };
  const uint8_t jpeg5_mn[]  = { 0x69, 0x66, 0x00, 0x00 };
  const uint8_t png_mn[]    = { 0x89, 0x50, 0x4E, 0x47, 0x0D, 0x0A, 0x1A, 0x0A };
  const uint8_t bmp_mn[]    = { 0x42, 0x4D };
  // HEIC pictures have "ftypheic" at offset 4
  const uint8_t heic_mn[]   = { 0x66, 0x74, 0x79, 0x70, 0x68, 0x65, 0x69, 0x63 };

  const uint8_t pdf_mn[]    = { 0x25, 0x50, 0x44, 0x46 };
  const uint8_t ps_mn[]     = { 0x25, 0x21, 0x50, 0x53 };

  // Binary magic-number matches are unambiguous: return immediately with a single candidate.
  if( starts_with_bytes( zip_mn, sizeof(zip_mn) ) )
  {
    result.candidates.push_back( NonSpecFileKind::ArchiveZip );
    return result;
  }

  const bool is_tar = (headerLen >= 257 + sizeof(tar_mn))
                       && (0 == memcmp( tar_mn, header + 257, sizeof(tar_mn) ));

  if( starts_with_bytes( rar4_mn, sizeof(rar4_mn) )
     || starts_with_bytes( rar5_mn, sizeof(rar5_mn) )
     || is_tar
     || starts_with_bytes( zip7_mn, sizeof(zip7_mn) )
     || starts_with_bytes( gz_mn,   sizeof(gz_mn) ) )
  {
    result.candidates.push_back( NonSpecFileKind::ArchiveOther );
    return result;
  }

  if( starts_with_bytes( pdf_mn, sizeof(pdf_mn) )
     || starts_with_bytes( ps_mn, sizeof(ps_mn) )
     || starts_with_bytes( tiffle_mn, sizeof(tiffle_mn) )
     || starts_with_bytes( tiffbe_mn, sizeof(tiffbe_mn) ) )
  {
    result.candidates.push_back( NonSpecFileKind::Document );
    return result;
  }

  const bool isgif = (starts_with_bytes( gifold_mn, sizeof(gifold_mn) )
                      || starts_with_bytes( gifnew_mn, sizeof(gifnew_mn) ));
  const bool isjpg = (starts_with_bytes( jpeg1_mn, sizeof(jpeg1_mn) )
                      || starts_with_bytes( jpeg2_mn, sizeof(jpeg2_mn) )
                      || starts_with_bytes( jpeg3_mn, sizeof(jpeg3_mn) )
                      || starts_with_bytes( jpeg4_mn, sizeof(jpeg4_mn) )
                      || starts_with_bytes( jpeg5_mn, sizeof(jpeg5_mn) ));
  const bool ispng = starts_with_bytes( png_mn, sizeof(png_mn) );
  const bool isbmp = starts_with_bytes( bmp_mn, sizeof(bmp_mn) );
  const bool issvg = header_contains( "<svg" );
  const bool isheic = (headerLen >= 4 + sizeof(heic_mn))
                       && (0 == memcmp( heic_mn, header + 4, sizeof(heic_mn) ));

  if( isgif || isjpg || ispng || isbmp || issvg || isheic )
  {
    result.candidates.push_back( NonSpecFileKind::Image );
    if( isgif )       result.imageMimeType = "image/gif";
    else if( isjpg )  result.imageMimeType = "image/jpeg";
    else if( ispng )  result.imageMimeType = "image/png";
    else if( isbmp )  result.imageMimeType = "image/bmp";
    else if( issvg )  result.imageMimeType = "image/svg+xml";
    else if( isheic ) result.imageMimeType = "image/heic";
    return result;
  }

  // Below: content-pattern matches (XML markers / CSV column patterns / heuristic text
  // checks).  Each match is appended to `candidates` in priority order; the dispatcher
  // will try them in turn, advancing on parse-failure (handler returning `false`).

  // --- Peak CSV (InterSpec/PeakEasy or GADRAS). State-gate (currdata) is checked by caller. ---
  if( header_contains("Energy(keV)")
     && header_contains("Rate(cps)")
     && header_contains("FWHM(keV)")
     && header_contains("Centroid") )
  {
    result.candidates.push_back( NonSpecFileKind::PeakCsvGadras );
  }
  if( header_contains("Centroid")
     && header_contains("Net_Area")
     && header_contains("FWHM") )
  {
    result.candidates.push_back( NonSpecFileKind::PeakCsvInterSpec );
  }

  // --- Standalone PeakFitDetPrefs XML ---
  if( first_element_is( "<PeakFitDetPrefs" ) && (fileSize < 10*1024) )
    result.candidates.push_back( NonSpecFileKind::PeakFitDetPrefsXml );

  // --- Single DRF: InterSpec rel-eff CSV or <DetectorPeakResponse> XML ---
  if( header_contains( "# Detector Response Function" ) )
    result.candidates.push_back( NonSpecFileKind::DrfRelEffCsv );

  if( first_element_is( "<DetectorPeakResponse" ) )
    result.candidates.push_back( NonSpecFileKind::DrfXml );

  // --- Multi-DRF / GammaQuant DRF CSV ---
  if( header_contains( "Relative Eff" ) )
    result.candidates.push_back( NonSpecFileKind::DrfMultipleCsv );

  if( header_contains( "Detector ID" ) )
    result.candidates.push_back( NonSpecFileKind::DrfGammaQuantCsv );

  // --- CALp file. State-gate (currdata) is checked by caller. ---
  if( header_contains( "CALp File" ) )
    result.candidates.push_back( NonSpecFileKind::CalpFile );

#if( USE_LLM_INTERFACE )
  // --- `llm_config.xml` for the LLM assistant ---
  if( header_contains( "<LlmConfig" ) )
    result.candidates.push_back( NonSpecFileKind::LlmConfigXml );
#endif

  // --- Color theme JSON from the "Color Themes" window.  ColorTheme::toJson writes keys in sorted
  //  order, so "JsonVersion" leads the file, and nothing else we read uses that key. ---
  {
    size_t pos = 0;
    while( (pos < headerLen) && std::isspace( header[pos] ) )
      ++pos;
    if( (pos < headerLen) && (header[pos] == '{') && (position_in_header( "\"JsonVersion\"" ) >= 0) )
      result.candidates.push_back( NonSpecFileKind::ColorThemeJson );
  }

  

#if( USE_REL_ACT_TOOL )
  // --- Isotopics-by-nuclide RelActCalcAuto XML.  State-gate (currdata) checked by caller. ---
  if( header_contains( "<RelActCalcAuto " ) )
    result.candidates.push_back( NonSpecFileKind::RelActAutoXml );
#endif

  // --- A DRF file with options: ISOCS .ecc, ANGLE, efficiency CSV, GADRAS Detector.dat, .par grid
  //  or its DETECTOR.txt.  (Complete DRFs - XML, rel-eff CSVs - are matched above.) ---
  {
    const vector<DrfImport::FileKind> drf_kinds = DrfImport::candidateKinds( header, headerLen, fileSize );
    for( const DrfImport::FileKind kind : drf_kinds )
    {
      if( !DrfImport::isCompleteDrfKind( kind ) )
      {
        result.candidates.push_back( NonSpecFileKind::DrfImportFile );
        break;
      }
    }
  }

  // --- Shielding/Source fit XML ---
  if( header_contains("<ShieldingSourceFit") && header_contains("<Geometry")
     && (fileSize > 128) && (fileSize < 1024*1024) )
  {
    result.candidates.push_back( NonSpecFileKind::ShieldingSourceXml );
  }

  // --- Source.lib (last-ditch heuristic; state-gate on MakeDRF window is in caller). ---
  {
    const string datastr( (const char *)header, headerLen );
    stringstream strm( datastr );
    if( SrcLibLineInfo::is_candidate_src_lib( strm ) )
      result.candidates.push_back( NonSpecFileKind::SourceLib );
  }

  // --- Batch Decay nuclide/activity list.  Last, as the loosest pattern - a lone "Cs137, 1 uCi" line
  //  qualifies - but every complete line of the header must parse, and the handler then requires the
  //  same of the whole file.
  if( (fileSize <= sm_max_batch_decay_file_size)
     && DecayBatchCalc::is_candidate_file( string( (const char *)header, headerLen ),
                                           (headerLen >= fileSize) ) )
  {
    result.candidates.push_back( NonSpecFileKind::BatchDecayCsv );
  }

  return result;
}


bool SpecMeasManager::handleNonSpectrumFile( const std::string &displayName,
                                             const std::string &fileLocation,
                                             SpecUtils::SpectrumType type )
{
#ifdef _WIN32
  const std::wstring wpathstr = SpecUtils::convert_from_utf8_to_utf16(fileLocation);
  std::ifstream infile( wpathstr.c_str(), ios::in | ios::binary );
#else
  std::ifstream infile( fileLocation.c_str(), ios::in | ios::binary );
#endif

  if( !infile )
    return false;

  infile.seekg( 0, ios::end );
  const size_t filesize = infile.tellg();
  infile.seekg( 0 );

  if( filesize == 0 )
  {
    passMessage( WString::tr("smm-empty-file"), 2 );
    return true;
  }

  uint8_t header[1024] = { 0x0 };
  const size_t headerLen = std::min( sizeof(header), filesize );

  if( !infile.read( (char *)header, headerLen ) )
  {
    passMessage( WString::tr("smm-failed-reading-nonspec-file"), 2 );
    return true;
  }
  infile.seekg( 0 );

  NonSpecFileClassification cls = classifyNonSpecFileHeader( header, headerLen, filesize );

  // A DETECTOR.txt can start with more comment lines than the header holds
  if( cls.candidates.empty()
     && DetEffG2kPar::startsWithDetectorTxtComment( string( (const char *)header, headerLen ) ) )
  {
    try
    {
      if( DetEffG2kPar::isCandidateDetectorTxt( *DrfImport::readFile( fileLocation ) ) )
        cls.candidates.push_back( NonSpecFileKind::DrfImportFile );
    }catch( std::exception & )
    {
      // Too large to be one
    }
  }//if( a file not recognized starts with a comment )

  const shared_ptr<const SpecUtils::Measurement> currdata
                = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );

  // Dispatch loop: classifier produced an ordered list of candidate kinds.  Each iteration
  // tries one candidate; if its handler returns `false` (parse failed or state gate not met),
  // we reset the stream and try the next.  This preserves the pre-refactor fall-through
  // behavior — most real files match only one kind, but ambiguous content-pattern matches
  // (e.g., file that looks like both an XML DRF and an XML PeakFitDetPrefs) cleanly cascade.
  string drf_error;
  const char *no_foreground_msg = nullptr;
  for( const NonSpecFileKind kind : cls.candidates )
  {
    // Reset stream before each attempt.  Handlers leave it in arbitrary state.
    infile.clear();
    infile.seekg( 0 );

    bool handled = false;
    string error;  //only for files that look like a detector efficiency
    switch( kind )
    {
      case NonSpecFileKind::Icd2:
        showNonSpecInfoDialog( WString::tr("smm-icd2"), displayName, filesize, infile, type );
        handled = true;
        break;

      case NonSpecFileKind::ArchiveZip:
        showNonSpecInfoDialog( WString::tr("smm-invalid-zip"), displayName, filesize, infile, type );
        handled = true;
        break;

      case NonSpecFileKind::ArchiveOther:
        showNonSpecInfoDialog( WString::tr("smm-unsupported-archive"), displayName, filesize, infile, type );
        handled = true;
        break;

      case NonSpecFileKind::Document:
        showNonSpecInfoDialog( WString::tr("smm-unsupported-document"), displayName, filesize, infile, type );
        handled = true;
        break;

      case NonSpecFileKind::Image:
        showImageDialog( displayName, cls.imageMimeType, filesize, infile, type );
        handled = true;
        break;

      case NonSpecFileKind::PeakCsvInterSpec:
      case NonSpecFileKind::PeakCsvGadras:
        if( currdata )
          handled = tryFitPeaksFromCsv( kind, infile, displayName, filesize, type );
        else
          no_foreground_msg = "smm-peak-csv-no-fore";
        break;

      case NonSpecFileKind::PeakFitDetPrefsXml:
        handled = tryLoadPeakFitDetPrefsXml( infile );
        break;

      case NonSpecFileKind::DrfRelEffCsv:
      case NonSpecFileKind::DrfXml:
        handled = tryLoadSingleDrf( kind, fileLocation, infile, error );
        break;

      case NonSpecFileKind::DrfMultipleCsv:
        handled = handleMultipleDrfCsv( infile, displayName, fileLocation, error );
        break;

      case NonSpecFileKind::DrfGammaQuantCsv:
        handled = handleGammaQuantDrfCsv( infile, displayName, fileLocation, error );
        break;

      case NonSpecFileKind::CalpFile:
        if( currdata )
        {
          handled = runWithNonSpecDialog( displayName, filesize, infile, type, /*undoRedo=*/false,
            [this, &infile]( SimpleDialog *d ){ return handleCALpFile( infile, d, false ); } );
        }else
        {
          no_foreground_msg = "smm-CALp-no-fore";
        }
        break;

#if( USE_REL_ACT_TOOL )
      case NonSpecFileKind::RelActAutoXml:
        if( currdata )
        {
          handled = runWithNonSpecDialog( displayName, filesize, infile, type, /*undoRedo=*/false,
            [this, &infile]( SimpleDialog *d ){ return handleRelActAutoXmlFile( infile, d ); } );
        }else
        {
          no_foreground_msg = "smm-rel-act-no-fore";
        }
        break;
#else
      case NonSpecFileKind::RelActAutoXml:
        break;  // Classifier never produces this kind when USE_REL_ACT_TOOL is off.
#endif

      case NonSpecFileKind::DrfImportFile:
      {
        shared_ptr<const string> data;
        try
        {
          data = DrfImport::readFile( fileLocation );
        }catch( std::exception & )
        {
          break;
        }

        handled = openDrfImportDialog( displayName, data, infile, type, error );
        break;
      }//case NonSpecFileKind::DrfImportFile:

      case NonSpecFileKind::ShieldingSourceXml:
        handled = runWithNonSpecDialog( displayName, filesize, infile, type, /*undoRedo=*/true,
          [this, &infile]( SimpleDialog *d ){ return handleShieldingSourceFile( infile, d ); } );
        break;

      case NonSpecFileKind::SourceLib:
        if( m_viewer->makeDrfWindow() )
        {
          handled = runWithNonSpecDialog( displayName, filesize, infile, type, /*undoRedo=*/false,
            [this, &infile]( SimpleDialog *d ){ return handleSourceLibFile( infile, d ); } );
        }
        break;

      case NonSpecFileKind::BatchDecayCsv:
        handled = tryOpenBatchDecayCsv( infile, filesize );
        break;

      case NonSpecFileKind::ColorThemeJson:
        handled = tryImportColorThemeJson( infile, filesize );
        break;

#if( USE_LLM_INTERFACE )
      case NonSpecFileKind::LlmConfigXml:
        // Open the provider settings window pre-loaded with this config (the user installs it by
        //  accepting), instead of the generic non-spectrum message dialog.  Validate it parses
        //  first, so a malformed file gets a real error rather than an empty settings window.
        try
        {
          LlmConfig::loadApiAndMcpConfigs( fileLocation );
          m_viewer->openLlmConfigForImport( fileLocation );
        }catch( std::exception &e )
        {
          SimpleDialog *errdialog = SimpleDialog::make<SimpleDialog>(
                                              WString::tr("smm-llm-config-invalid-title") );
          errdialog->contents()->addNew<WText>( WString::tr("smm-llm-config-invalid-msg")
                                                  .arg( Wt::Utils::htmlEncode( string(e.what()) ) ) );
          errdialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
        }//try / catch
        handled = true;
        break;
#endif //USE_LLM_INTERFACE

      case NonSpecFileKind::Empty:
      case NonSpecFileKind::ReadFailed:
      case NonSpecFileKind::Unknown:
        // Classifier never appends these to `candidates`.
        break;
    }//switch( kind )

    if( handled )
      return true;

    if( drf_error.empty() )
      drf_error = error;
  }//for( each candidate )

  // Nothing could use the file, but it may only be because there is no foreground.
  if( no_foreground_msg )
  {
    showNonSpecInfoDialog( WString::tr(no_foreground_msg), displayName, filesize, infile, type );
    return true;
  }

  // Nothing could use the file, but if it looks like a detector efficiency, we can say what is wrong with it.
  if( !drf_error.empty() )
  {
    displayInvalidFileMsg( displayName, drf_error, true );
    return true;
  }

  // Hand-written files can be short (e.g., "Cs137, 1 uCi"), but if it doesnt look like anything we know, there is likely
  //  nothing of use in it.
  if( (filesize <= 128) && cls.candidates.empty() )
  {
    passMessage( WString::tr("smm-empty-file"), 2 );
    return true;
  }

  return false;
}//bool handleNonSpectrumFile(...)



void SpecMeasManager::closeNonSpecFileDialog()
{
  if( !m_nonSpecFileDialog )
    return;

  const string dialog_id = m_nonSpecFileDialog->id();
  // The dialog-hide JS is queued for the next client response.  Wt's own
  // teardown of the dialog (triggered by `accept()` below) may also run `Wt.remove(<id>)`
  // in the same response — and may emit it *before* this snippet — so guard the
  // getElementById result against null.
  // The dialog cover is left to Wt: `accept()` hides it, or moves it to below the dialog that is now the
  // top one.  Wt doesnt know if we hide it here, so for a dialog opened in this same response the cover
  // would stay hidden, and the dialogs below that one would look usable, while Wt ignores their clicks.
  wApp->doJavaScript( "{var d=document.getElementById('" + dialog_id + "'); if(d) d.style.display='none';}" );

  // `accept()` synchronously fires `finished()`, whose handlers will (a) null out
  // `m_nonSpecFileDialog` (the lambda registered when the dialog was created) and
  // (b) schedule `SimpleDialog::deleteSelf` via WServer::post.  No explicit
  // `= nullptr;` is needed here — the observing_ptr auto-clears.
  m_nonSpecFileDialog->accept();
}//void closeNonSpecFileDialog()


void SpecMeasManager::registerNonSpecDialogUndoRedo( SimpleDialog *dialog,
                                                     const std::string &displayName,
                                                     const size_t fileSize,
                                                     std::ifstream &infile,
                                                     const SpecUtils::SpectrumType type )
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo )
    return;

  auto closeDialog = [](){
    InterSpec *interspec = InterSpec::instance();
    SpecMeasManager *manager = interspec ? interspec->fileManager() : nullptr;
    assert( manager );
    if( manager )
      manager->closeNonSpecFileDialog();
  };

  std::function<void()> reOpenDialog;

  // If input size isnt too horrible large, we'll save it in memory and create a redo point
  if( fileSize <= 10*1024*1024 )
  {
    infile.clear();
    infile.seekg(0, std::ios::beg);

    auto file_data = make_shared<vector<uint8_t>>( fileSize, '\0' );
    infile.read( (char *)(&((*file_data)[0])), static_cast<streamsize>(fileSize) );
    infile.clear();
    infile.seekg(0, std::ios::beg);

    // If file is more than 64 kb (arbitrarily chosen), we will only keep the data in memory for
    //  ~5 minutes.  The timer lives as long as `reOpenDialog` does, so ends with the session, at the latest.
    shared_ptr<SessionTimer> clear_timer;
    if( fileSize > 64*1024 )
    {
      clear_timer = make_shared<SessionTimer>( [file_data](){ vector<uint8_t>().swap( *file_data ); } );
      clear_timer->setSingleShot( true );
      clear_timer->setInterval( std::chrono::minutes(5) );
      clear_timer->start();
    }

    const std::string dispname = displayName;

    reOpenDialog = [file_data, clear_timer, dispname, type](){
      if( clear_timer && !clear_timer->isActive() )
      {
        cout << "Was NOT able to get `file_data` - must have been cleared in memory" << endl;
        return;
      }

      InterSpec *interspec = InterSpec::instance();
      SpecMeasManager *manager = interspec ? interspec->fileManager() : nullptr;
      assert( interspec && manager );
      if( !manager )
        return;

      const string tmpdir = SpecUtils::temp_dir();
      const string tmpname = SpecUtils::temp_file_name( "non_spec_file", tmpdir );

      bool wrote_tmp_file = false;

      {
#ifdef _WIN32
        const std::wstring wtmpfile = SpecUtils::convert_from_utf8_to_utf16(tmpname);
        ofstream outfilestrm( wtmpfile.c_str(), ios::out | ios::binary );
#else
        ofstream outfilestrm( tmpname.c_str(), ios::out | ios::binary );
#endif
        wrote_tmp_file = (outfilestrm
                            && outfilestrm.write( (char *)file_data->data(), file_data->size()) );
      }

      if( wrote_tmp_file )
      {
        try
        {
          manager->handleNonSpectrumFile( dispname, tmpname, type );
        }catch( std::exception &e )
        {
          cerr << "Unexpected exception from `handleNonSpectrumFile(...)`" << endl;
        }

        SpecUtils::remove_file( tmpname );
      }else
      {
        cerr << "Failed to write '" << dispname << "' to temporary file." << endl;
      }
    };//reOpenDialog
  }//if( fileSize <= 10 MB )

  if( undoRedo->canAddUndoRedoNow() )
    undoRedo->addUndoRedoStep( closeDialog, reOpenDialog, "Open non-spectrum file dialog." );

  // Find close/cancel button to register the inverse step when the user actively closes.
  vector<WWidget *> btns;
  if( dialog->footer() )
    btns = dialog->footer()->children();
  for( WWidget *w : btns )
  {
    WPushButton *btn = dynamic_cast<WPushButton *>( w );
    if( !btn || ((btn->text().key() != "Close") && (btn->text().key() != "Cancel")) )
    {
      // TODO: We could add this undo/redo step for all buttons, so in the case the
      //       user accepted the DRF, or peaks to fit, or whatever, that action should already
      //       be hooked up to undo/redo, but right now if we hooked it up, they would have to
      //       do undo again...  maybe when we aggregate multiple undo/redo steps into a single
      //       one every WApplication event loop, then we can enable this.
      continue;
    }

    btn->clicked().connect( btn, [=](){
      // The `undo` call wont do anything, since it is currently bound to a now deleted dialog,
      //  but leaving in in case we upgrade things a bit in the future to have the dialog tracked
      //  by SpecMeasManager.
      undoRedo->addUndoRedoStep( reOpenDialog, closeDialog, "Close non-spectrum file dialog." );
    } );
  }//for( WWidget *w : btns )
}//registerNonSpecDialogUndoRedo


SimpleDialog *SpecMeasManager::createBareNonSpecDialog()
{
  if( m_nonSpecFileDialog )
    closeNonSpecFileDialog();

  SimpleDialog *dialog = SimpleDialog::make();
  m_nonSpecFileDialog = dialog;

  m_nonSpecFileDialog->finished().connect( dialog, [dialog]( Wt::DialogCode ){
    InterSpec *interspec = InterSpec::instance();
    SpecMeasManager *manager = interspec ? interspec->fileManager() : nullptr;
    if( manager && manager->m_nonSpecFileDialog.get() == dialog )
      manager->m_nonSpecFileDialog = nullptr;
  } );

  return dialog;
}//createBareNonSpecDialog()


SimpleDialog *SpecMeasManager::showNonSpecInfoDialog( const Wt::WString &bodyText,
                                                      const std::string &displayName,
                                                      const size_t fileSize,
                                                      std::ifstream &infile,
                                                      const SpecUtils::SpectrumType type )
{
  SimpleDialog *dialog = createBareNonSpecDialog();

  dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );

  WContainerWidget *contents = dialog->contents();
  contents->addStyleClass( "NonSpecDialogBody" );

  WText *title = contents->addNew<WText>( WString::tr("smm-not-spec-file") );
  title->addStyleClass( "title" );

  WText *body = contents->addNew<WText>( bodyText );
  body->addStyleClass( "NonSpecOtherFile" );

  registerNonSpecDialogUndoRedo( dialog, displayName, fileSize, infile, type );

  return dialog;
}//showNonSpecInfoDialog(...)


SimpleDialog *SpecMeasManager::showImageDialog( const std::string &displayName,
                                                const char *mimeType,
                                                const size_t fileSize,
                                                std::ifstream &infile,
                                                const SpecUtils::SpectrumType type )
{
  SimpleDialog *dialog = createBareNonSpecDialog();

  dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );

  WContainerWidget *contents = dialog->contents();
  contents->addStyleClass( "NonSpecDialogBody" );

  WText *title = contents->addNew<WText>( WString::tr("smm-image-file") );
  title->addStyleClass( "title" );

  contents->addNew<UploadedImgDisplay>( m_viewer, displayName, mimeType, fileSize, infile, dialog, type );

  registerNonSpecDialogUndoRedo( dialog, displayName, fileSize, infile, type );

  return dialog;
}//showImageDialog(...)


bool SpecMeasManager::runWithNonSpecDialog( const std::string &displayName,
                                            const size_t fileSize,
                                            std::ifstream &infile,
                                            const SpecUtils::SpectrumType type,
                                            const bool registerUndoRedoOnSuccess,
                                            std::function<bool(SimpleDialog *)> body )
{
  SimpleDialog *dialog = createBareNonSpecDialog();

  const bool accepted = body( dialog );

  if( !accepted )
  {
    closeNonSpecFileDialog();
    return false;
  }

  if( registerUndoRedoOnSuccess )
    registerNonSpecDialogUndoRedo( dialog, displayName, fileSize, infile, type );

  return true;
}//runWithNonSpecDialog(...)


bool SpecMeasManager::tryFitPeaksFromCsv( const NonSpecFileKind kind,
                                          std::ifstream &infile,
                                          const std::string &displayName,
                                          const size_t fileSize,
                                          const SpecUtils::SpectrumType type )
{
  const shared_ptr<const SpecUtils::Measurement> currdata
                      = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  assert( currdata );  // caller gates on foreground presence
  if( !currdata )
    return false;

  try
  {
    const std::string sessionid = wApp->sessionId();
    const vector<PeakDef> orig_peaks = m_viewer->peakModel()->peakVec();

    // Capture destruction sentinels by value: the io_service tasks below run later,
    // after this function returns and UpdateLock is released.  If the user clears the
    // session in the meantime, `this` (SpecMeasManager) is dangling.  The sentinels
    // survive (they're shared_ptr's) and gate the work.  `fit_template_peaks` and
    // `prepare_and_add_gadras_peaks` resolve the live `InterSpec *` inside their own
    // `WServer::post(sessionid, ...)` callbacks rather than carrying a pointer across
    // threads, so no `m_viewer` capture is needed here.
    std::shared_ptr<std::mutex> destruct_mutex = m_destructMutex;
    std::shared_ptr<bool> destructed = m_destructed;

    if( kind == NonSpecFileKind::PeakCsvInterSpec )
    {
      const vector<PeakDef> candidate_peaks
                              = PeakModel::csv_to_candidate_fit_peaks( currdata, infile );

      // For peaks from a InterSpec/PeakEasy CSV file, we re-fit the peaks, as in practice
      //  they might not be from this exact spectrum file.
      const shared_ptr<SpecMeas> fgMeas = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
      shared_ptr<const PeakFitDetPrefs> csvFitPrefs = fgMeas ? fgMeas->peakFitDetPrefs() : nullptr;
      if( !csvFitPrefs && fgMeas && fgMeas->detector() )
        csvFitPrefs = fgMeas->detector()->peakFitDetPrefs();
      boost::asio::post( Wt::WServer::instance()->ioService(),
        [currdata, candidate_peaks, orig_peaks, csvFitPrefs, sessionid,
         destruct_mutex, destructed]()
      {
        {// Not kept locked during the fit, as the session waits for this mutex to open a file, or be cleared
          std::lock_guard<std::mutex> guard( *destruct_mutex );
          if( *destructed )
            return;
        }
        PeakSearchGuiUtils::fit_template_peaks( currdata, candidate_peaks,
                                               orig_peaks, PeakSearchGuiUtils::PeakTemplateFitSrc::CsvFile, csvFitPrefs, sessionid );
      } );
    }
    else
    {
      assert( kind == NonSpecFileKind::PeakCsvGadras );

      const vector<PeakDef> candidate_peaks = PeakModel::gadras_peak_csv_to_peaks( currdata, infile );

      const shared_ptr<SpecMeas> gadrasFgMeas = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
      shared_ptr<const PeakFitDetPrefs> gadrasFitPrefs = gadrasFgMeas ? gadrasFgMeas->peakFitDetPrefs() : nullptr;
      const shared_ptr<const DetectorPeakResponse> gadrasDrf = gadrasFgMeas ? gadrasFgMeas->detector() : nullptr;
      if( !gadrasFitPrefs && gadrasDrf )
        gadrasFitPrefs = gadrasDrf->peakFitDetPrefs();
      boost::asio::post( Wt::WServer::instance()->ioService(),
        [currdata, candidate_peaks, orig_peaks, gadrasFitPrefs, gadrasDrf, sessionid,
         destruct_mutex, destructed]()
      {
        {// Not kept locked during the fit, as the session waits for this mutex to open a file, or be cleared
          std::lock_guard<std::mutex> guard( *destruct_mutex );
          if( *destructed )
            return;
        }
        PeakSearchGuiUtils::prepare_and_add_gadras_peaks( currdata, candidate_peaks,
                                               orig_peaks, gadrasFitPrefs, gadrasDrf, sessionid );
      } );
    }

    return true;
  }
  catch( std::exception &e )
  {
    // Parse failure — show a dialog with the standard "Not a spectrum file" title plus the
    // error text styled in red, and register the undo/redo step so the user can redo to
    // re-see the error.
    SimpleDialog *dialog = createBareNonSpecDialog();
    dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );

    WContainerWidget *contents = dialog->contents();
    contents->addStyleClass( "NonSpecDialogBody" );

    WText *title = contents->addNew<WText>( WString::tr("smm-not-spec-file") );
    title->addStyleClass( "title" );

    WText *errort = contents->addNew<WText>( WString::tr("smm-invalid-peak-csv") );
    errort->addStyleClass( "NonSpecError" );

    WText *detail = contents->addNew<WText>( string(e.what()) );
    detail->addStyleClass( "ErrorTxt" );

    registerNonSpecDialogUndoRedo( dialog, displayName, fileSize, infile, type );

    return true;
  }
}//tryFitPeaksFromCsv(...)


bool SpecMeasManager::tryLoadPeakFitDetPrefsXml( std::ifstream &infile )
{
  try
  {
    rapidxml::file<char> input_file( infile );
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_default>( input_file.data() );

    const rapidxml::xml_node<char> *node = doc.first_node( "PeakFitDetPrefs" );
    if( !node )
      throw runtime_error( "No PeakFitDetPrefs node" );

    shared_ptr<PeakFitDetPrefs> prefs = make_shared<PeakFitDetPrefs>();
    prefs->fromXml( node );
    prefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;

    const shared_ptr<SpecMeas> foreground = m_viewer
        ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
        : nullptr;

    if( !foreground )
    {
      passMessage( WString::tr( "smm-no-foreground-for-prefs" ), 2 );
    }
    else
    {
      foreground->setPeakFitDetPrefs( prefs );
      m_viewer->peakFitDetPrefsChanged().emit();
      passMessage( WString::tr( "smm-loaded-peak-fit-prefs" ), 0 );
    }

    return true;
  }
  catch( std::exception & )
  {
    infile.clear();
    infile.seekg( 0 );
    return false;
  }
}//tryLoadPeakFitDetPrefsXml(...)


bool SpecMeasManager::tryLoadSingleDrf( const NonSpecFileKind kind,
                                        const std::string &fileLocation,
                                        std::ifstream &infile,
                                        std::string &error_msg )
{
  vector<string> notes;
  shared_ptr<DetectorPeakResponse> det;

  if( kind == NonSpecFileKind::DrfRelEffCsv )
  {
    det = DrfSelect::parseInterSpecRelEffCsvFile( fileLocation, &notes );
    if( !det && !notes.empty() )
      error_msg = notes.back();
  }
  else
  {
    assert( kind == NonSpecFileKind::DrfXml );

    // Re-read fileSize from the stream; the classifier checked the marker offset only.
    infile.clear();
    infile.seekg( 0, ios::end );
    const size_t filesize = static_cast<size_t>( infile.tellg() );
    infile.clear();
    infile.seekg( 0 );

    try
    {
      // The classifier already saw "<DetectorPeakResponse" is the first element of the file, so the
      //  only question is whether it is sane to read whole: a Monte-Carlo characterized detector
      //  carries ~100 KB of response tables, so the cap has to be well above that.
      if( filesize > 16*1024*1024 )
        throw runtime_error( "To large to be a DRF XML file" );

      rapidxml::file<char> input_file( infile );

      rapidxml::xml_document<char> doc;
      doc.parse<rapidxml::parse_default>( input_file.data() );
      const rapidxml::xml_node<char> *node = doc.first_node( "DetectorPeakResponse" );
      if( !node )
        throw runtime_error( "No DetectorPeakResponse node" );

      det = make_shared<DetectorPeakResponse>();
      det->fromXml( node );
    }
    catch( std::exception &e )
    {
      det.reset();
      error_msg = e.what();
      log("info") << "Failed to parse perspective XML DRF file as DRF: " << e.what();
    }
  }

  if( det && !det->isValid() )
    error_msg = "It does not define a valid detector.";

  if( !det || !det->isValid() )
    return false;

  // TODO: generate a eff plot, and basic info, and display; probably by refactoring DrfSelect::updateChart()
  // TODO: Ask user if they want to use DRF; if so save to `InterSpec::writableDataDirectory() + "UploadedDrfs"`
  // TODO: handle GADRAS style Efficiency.csv files
  // TODO: allow users to rename the DRF.

  string notesHtml;
  for( const string &s : notes )
    notesHtml += "<div class=\"WarnTxt\"><b>Warning</b>: " + Wt::Utils::htmlEncode(s) + "</div>";

  const string name = Wt::Utils::htmlEncode( det->name() );
  DrfSelect::createChooseDrfDialog( {det}, WString::tr("smm-file-is-drf").arg(name), notesHtml );

  return true;
}//tryLoadSingleDrf(...)


bool SpecMeasManager::tryOpenBatchDecayCsv( std::ifstream &infile, const size_t fileSize )
{
  if( (fileSize == 0) || (fileSize > sm_max_batch_decay_file_size) )
    return false;

  string contents( fileSize, '\0' );
  if( !infile.read( &(contents[0]), static_cast<std::streamsize>(fileSize) ) )
    return false;

  // The classifier only saw the start of the file; all of it has to parse.
  if( !DecayBatchCalc::is_candidate_file( contents, true ) )
    return false;

  DecayBatchCalcWindow * const window = m_viewer->createDecayBatchCalcWindow();
  if( !window )
    return false;

  try
  {
    window->loadCsvContents( contents );
  }catch( std::exception &e )
  {
    // Not expected, since `contents` just parsed - but nothing may throw out of the drop handler.
    assert( 0 );
    passMessage( WString::fromUTF8( e.what() ), WarningWidget::WarningMsgHigh );
  }

  return true;
}//tryOpenBatchDecayCsv(...)


bool SpecMeasManager::tryImportColorThemeJson( std::ifstream &infile, const size_t fileSize )
{
  // Same limit as the "Color Themes" window's upload button
  if( (fileSize == 0) || (fileSize > 64*1024) )
    return false;

  string contents( fileSize, '\0' );
  if( !infile.read( &(contents[0]), static_cast<std::streamsize>(fileSize) ) )
    return false;

  const shared_ptr<ColorTheme> theme = make_shared<ColorTheme>();
  try
  {
    ColorTheme::fromJson( contents, *theme );
  }catch( std::exception & )
  {
    return false; // Not a valid theme; let the next candidate, or the "not a spectrum" message, have it
  }

  ColorThemeWindow * const window = m_viewer->showColorThemeWindow();
  if( !window )
    return false;

  window->confirmThemeImport( theme );

  return true;
}//tryImportColorThemeJson(...)


bool SpecMeasManager::handleMultipleDrfCsv( std::istream &input,
                                           const std::string &displayName,
                                           const std::string &fileLocation,
                                           std::string &error_msg )
{
  vector<string> credits, warnings;
  vector<shared_ptr<DetectorPeakResponse>> drfs;
  
  DetectorPeakResponse::parseMultipleRelEffDrfCsv( input, credits, drfs, &warnings );
  
  if( drfs.empty() )
  {
    if( !warnings.empty() )
      error_msg = warnings.front();
    return false;
  }
  
  vector<char> fileContents;
#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER )
  try
  {
    // We need to copy file contents into memory, because the file may disappear.
    SpecUtils::load_file_data( fileLocation.c_str(), fileContents );
  }catch( std::exception &e )
  {
    fileContents.clear();
    cerr << "handleMultipleDrfCsv: Failed to read spool file '" << fileLocation << "'" << endl;
  }
#endif
  
  std::function<void()> saveDrfFile;
#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER )
  saveDrfFile = [displayName,fileContents](){
    if( fileContents.empty() )
      return;
    
    try
    {
      std::string datadir = InterSpec::writableDataDirectory();
      if( datadir.empty() )
        throw runtime_error( "Writable data directory not set." );
      
      datadir = SpecUtils::append_path( datadir, "drfs" );
      
      if( SpecUtils::create_directory(datadir) == 0 ) //-1 means already existed, 1 means created
        throw runtime_error( "Could not create 'drfs' directory in app data directory." );
      
      //displayName
      string filename = SpecUtils::filename( displayName );
      const string orig_extension = SpecUtils::file_extension( filename );
      assert( orig_extension.size() <= filename.size() );
      
      if( orig_extension.size() )
        filename = filename.substr( 0, filename.size() - orig_extension.size() );
      
      auto now = chrono::time_point_cast<chrono::microseconds>( chrono::system_clock::now() );
      now += wApp->environment().timeZoneOffset();
      
      string timestr = SpecUtils::to_vax_string(now); //"2014-Sep-19 14:12:01.62"
      const string::size_type pos = timestr.find( ' ' );
      //std::string timestr = SpecUtils::to_extended_iso_string( now ); //"2014-04-14T14:12:01.621543"
      //string::size_type pos = timestr.find( 'T' );
      if( pos != string::npos )
        timestr = timestr.substr(0,pos);
      SpecUtils::ireplace_all( timestr, "-", "_" );
      
      filename += "_" + timestr + orig_extension;
      const string outputname = SpecUtils::append_path( datadir, filename );
      
      
#ifdef _WIN32
      const std::wstring wtmpfile = SpecUtils::convert_from_utf8_to_utf16(outputname);
      ofstream outfilestrm( wtmpfile.c_str(), ios::out | ios::binary );
#else
      ofstream outfilestrm( outputname.c_str(), ios::out | ios::binary );
#endif
      
      if( !outfilestrm )
        throw runtime_error( "Unable to open file '" + outputname + "'" );
      
      if( !outfilestrm.write( &(fileContents[0]), fileContents.size() ) )
      {
        outfilestrm.close();
        SpecUtils::remove_file(outputname);
        
        throw runtime_error( "Failed writing '" + outputname + "'" );
      }//
      
      outfilestrm.close();
      UserLibrary::recordLooseImport( outputname, SpecUtils::filename( displayName ) );

      passMessage( WString::tr("smm-saved-drf-conf").arg(filename), WarningWidget::WarningMsgInfo );
    }catch( std::exception &e )
    {
      cerr << "handleMultipleDrfCsv: error saving multiple DRF file: " << e.what() << endl;
      passMessage( WString::tr("smm-err-saving-drf"), WarningWidget::WarningMsgHigh );
    }//try / catch to save file
  };//saveDrfFile
#endif
  
  WString dialogmsg = WString::tr( (drfs.size()==1) ? "smm-file-is-drf" : "smm-file-is-multi-drf");

  string creditsHtml;
  if( credits.size() )
  {
    for( const string &s : credits )
      creditsHtml += "<div>" + Wt::Utils::htmlEncode(s) + "</div>";
  }//if( credits.size() )

  for( const string &s : warnings )
    creditsHtml += "<div class=\"WarnTxt\"><b>Warning</b>: " + Wt::Utils::htmlEncode(s) + "</div>";
  
  DrfSelect::createChooseDrfDialog( drfs, dialogmsg, creditsHtml, saveDrfFile );
  
  return true;
}//bool handleMultipleDrfCsv( std::istream &input, SimpleDialog *dialog )


bool SpecMeasManager::handleGammaQuantDrfCsv( std::istream &input,
                           const std::string &displayName,
                           const std::string &fileLocation,
                           std::string &error_msg )
{
  vector<string> credits, warnings;
  vector<shared_ptr<DetectorPeakResponse>> drfs;
  
  try
  {
    DetectorPeakResponse::parseGammaQuantRelEffDrfCsv( input, drfs, credits, warnings );
  }catch( std::invalid_argument & )
  {
    return false; // Not a GammaQuant file
  }catch( std::exception &e )
  {
    error_msg = e.what();
    return false;
  }
  
  if( drfs.empty() )
    return false;
  
  // Print out as URL - for version of InterSpec pre 20241010
  //cout << "\n\n\n";
  //for( const auto &drf : drfs )
  //  cout << drf->name() << "    UrlEncoded  " << drf->toAppUrl() << endl;
  //cout << "-------- done ---------" << endl;
  
  
  std::function<void()> saveDrfFile;
  WString dialogmsg = WString::tr( (drfs.size()==1) ? "smm-file-is-drf" : "smm-file-is-multi-drf");

  string creditsHtml;
  if( credits.size() )
  {
    for( const string &s : credits )
    {
      if( !s.empty() )
        creditsHtml += "<div>" + Wt::Utils::htmlEncode(s) + "</div>";
    }
  }//if( credits.size() )
  
  if( !warnings.empty() )
  {
    if( !creditsHtml.empty() )
      creditsHtml += "<br />";
    for( const string &s : warnings )
    {
      if( !s.empty() )
        creditsHtml += "<div class=\"WarnTxt\"><b>Warning</b>: " + Wt::Utils::htmlEncode(s) + "</div>";
    }
  }//if( !warnings.empty() )
  
  DrfSelect::createChooseDrfDialog( drfs, dialogmsg, creditsHtml, saveDrfFile );
  
  return true;
}//handleGammaQuantDrfCsv(...)


bool SpecMeasManager::handleCALpFile( std::istream &infile, SimpleDialog *dialog, bool autoApply )
{
  // Replace whatever the dialog currently holds with our standard CALp frame:
  // an empty WGridLayout under a "Not a spectrum file" title, plus a Close button.
  // The clear() calls are no-ops when called from `runWithNonSpecDialog` (which passes a
  // bare dialog) but are essential when called from EnergyCalTool's CALp-upload dialog
  // (which arrives pre-populated with "Select a CALp file" / a file upload).
  WGridLayout *stretcher = nullptr;
  WPushButton *closeButton = nullptr;
  auto build_dialog_frame = [&](){
    dialog->contents()->clear();
    dialog->footer()->clear();

    closeButton = dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
    auto stretcherOwned = std::make_unique<WGridLayout>();
    stretcher = stretcherOwned.get();

    // If we set the contents margins to 0, then scroll-bars may appear.
    //  However doing just the below looks okay, and the scroll bars dont seem to appear
    stretcher->setContentsMargins( 9, 2, 9, 2 );
    dialog->contents()->setOverflow( Overflow::Hidden, Wt::Orientation::Horizontal );

    dialog->contents()->setLayout( std::move(stretcherOwned) );
    WText *titleText = stretcher->addWidget( std::make_unique<WText>( WString::tr("smm-not-spec-file") ), 0, 0 );
    titleText->addStyleClass( "title" );
  };//build_dialog_frame lambda

  // Helper: add a centered WText row to the stretcher.
  auto add_centered_text = [&]( const WString &msg ){
    WText *t = stretcher->addWidget( std::make_unique<WText>( msg ), stretcher->rowCount(), 0,
                                      Wt::AlignmentFlag::Center | Wt::AlignmentFlag::Middle );
    t->setTextAlignment( Wt::AlignmentFlag::Center );
    return t;
  };


  const shared_ptr<const SpecUtils::Measurement> currdata
                = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Foreground );
  if( !currdata )
  {
    build_dialog_frame();
    add_centered_text( WString::tr("smm-CALp-no-fore") );
    return true;
  }

  const shared_ptr<SpecMeas> foreground = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  const set<int> &fore_samples = m_viewer->displayedSamples( SpecUtils::SpectrumType::Foreground );
  const vector<string> fore_dets = m_viewer->detectorsToDisplay( SpecUtils::SpectrumType::Foreground );

  if( !foreground )
    return false;

  bool any_new_cal_is_poly_ish = false;
  const size_t num_display_channel = currdata->num_gamma_channels();
  map<string,shared_ptr<const SpecUtils::EnergyCalibration>> det_to_cal;

  // Detectors may have a different number of channels than the displayed data.  Returns zero if the foreground doesnt have
  //  the detector.
  auto num_det_channels = [&]( const string &det_name ) -> size_t {
    for( const set<int> * const samples : { &fore_samples, &foreground->sample_numbers() } )
    {
      for( const int sample_num : *samples )
      {
        const shared_ptr<const SpecUtils::Measurement> m = foreground->measurement( sample_num, det_name );
        if( m && (m->num_gamma_channels() > 3) )
          return m->num_gamma_channels();
      }
    }
    return 0;
  };//num_det_channels lambda

  int cal_num = 0;
  bool have_cal = false;
  WString cal_error, unused_cal_error;
  string cal_text, name;
  size_t num_energies = 0;
  while( cal_error.empty() && next_CALp_calibration( infile, cal_text, name, num_energies ) )
  {
    ++cal_num;
    const size_t num_det_channel = name.empty() ? num_display_channel : num_det_channels( name );
    const size_t num_channel = num_det_channel ? num_det_channel : num_display_channel;

    try
    {
      string parsed_name;
      stringstream cal_strm( cal_text );
      const shared_ptr<const SpecUtils::EnergyCalibration> cal
                                     = SpecUtils::energy_cal_from_CALp_file( cal_strm, num_channel, parsed_name );
      if( !cal || !cal->valid() )
        throw runtime_error( "Invalid energy calibration" );

      // If there are more exact energies than needed (the upper energy of the last channel is optional), only the first ones
      //  got used, but they are for data with a different number of channels.
      if( num_energies > (num_channel + 1) )
        throw runtime_error( WString::tr( name.empty() ? "ect-CALp-num-channel-mismatch" : "ect-CALp-nchannel-mismatch-det" )
                               .arg( static_cast<int>(num_energies) )
                               .arg( static_cast<int>(num_channel) )
                               .arg( name ).toUTF8() );

      det_to_cal[name] = cal;
      have_cal = true;
    }catch( std::exception &e )
    {
      const WString msg = WString::tr("smm-CALp-invalid-cal").arg( cal_num )
                            .arg( Wt::Utils::htmlEncode( string(e.what()) ) );

      // A detector the foreground doesnt have doesnt need its calibration, but keep track that the file isnt for only the
      //  other detectors.
      if( num_det_channel )
      {
        cal_error = msg;
      }else
      {
        unused_cal_error = msg;
        det_to_cal[name] = nullptr;
      }
    }//try / catch
  }//while( there are more calibrations in the file )

  // If there is a problem with any of the calibrations, dont use the others, as when there is only one, it gets applied to
  //  all of the detectors.
  if( !have_cal || !cal_error.empty() )
  {
    // Let the user know it was a CALp file, but we couldn't use it.
    build_dialog_frame();
    add_centered_text( WString::tr("smm-CALp-invalid") );
    if( !cal_error.empty() || !unused_cal_error.empty() )
      add_centered_text( cal_error.empty() ? unused_cal_error : cal_error );
    dialog->contents()->setOverflow( Overflow::Visible,
                                     Wt::Orientation::Horizontal | Wt::Orientation::Vertical );
    return true;
  }


  // Decide which checkboxes (if any) we will need to present.  When `autoApply` is true and
  // no checkboxes are needed, we can short-circuit and apply the calibration without ever
  // building the dialog UI.
  const shared_ptr<SpecMeas> back = m_viewer->measurment( SpecUtils::SpectrumType::Background );
  const shared_ptr<SpecMeas> second = m_viewer->measurment( SpecUtils::SpectrumType::SecondForeground );

  const bool needDisplaySamplesOnlyCb = (fore_samples.size() != foreground->sample_numbers().size());
  const bool needApplyForegroundCb = ((back && (back != foreground)) || (second && (second != foreground)));
  const bool needApplyBackgroundCb = (back && (back != foreground));
  const bool needApplySecondaryCb = (second && (second != foreground) && (second != back));
  const bool anyCheckboxes = (needDisplaySamplesOnlyCb || needApplyForegroundCb
                              || needApplyBackgroundCb || needApplySecondaryCb);


  // applyCalibration: applied either auto (no UI) or via the "Yes" button.  `cbs` carries the
  // four optional checkbox pointers; when null, the corresponding spectrum gets the calibration
  // unconditionally (foreground) or not at all (background/secondary).
  struct ApplyCbs
  {
    WCheckBox *displaySamplesOnly = nullptr;
    WCheckBox *foreground = nullptr;
    WCheckBox *background = nullptr;
    WCheckBox *secondary = nullptr;
  };

  auto applyCalibration = [det_to_cal]( const ApplyCbs &cbs ){
    InterSpec *interspec = InterSpec::instance();
    if( !interspec )
      return;

    int napplied = 0;

    try
    {
      const bool all_detectors = true; // TODO: give user option whether to apply to all detectors or not
      const bool all_samples = (!cbs.displaySamplesOnly || !cbs.displaySamplesOnly->isChecked());

      EnergyCalTool *caltool = interspec->energyCalTool();
      assert( caltool );
      if( !caltool )
        throw runtime_error( "Invalid EnergyCalTool" );

      // Make applying to the foreground/background/secondary a single undo/redo step
      EnergyCalImp::EnergyCalUndoRedoSentry undo_sentry;

      if( !cbs.foreground || cbs.foreground->isChecked() )
      {
        caltool->applyCALpEnergyCal( det_to_cal, SpecUtils::SpectrumType::Foreground, all_detectors, all_samples );
        napplied += 1;
      }

      if( cbs.background && cbs.background->isChecked() )
      {
        caltool->applyCALpEnergyCal( det_to_cal, SpecUtils::SpectrumType::Background, all_detectors, all_samples );
        napplied += 1;
      }

      if( cbs.secondary && cbs.secondary->isChecked() )
      {
        caltool->applyCALpEnergyCal( det_to_cal, SpecUtils::SpectrumType::SecondForeground, all_detectors, all_samples );
        napplied += 1;
      }
    }
    catch( std::exception &e )
    {
      const char *key = (napplied == 1) ? "smm-CALp-err-applying-single" : "smm-CALp-err-applying-mult";
      passMessage( WString::tr(key).arg( e.what() ), WarningWidget::WarningMsgHigh );
    }
  };//applyCalibration lambda


  if( autoApply && !anyCheckboxes )
  {
    applyCalibration( ApplyCbs{} );
    dialog->done( Wt::DialogCode::Accepted );
    return true;
  }


  // Build the description that goes between the title and the checkboxes.
  set<shared_ptr<const SpecUtils::EnergyCalibration>> fore_energy_cals;
  set<string> fore_gamma_dets;

  for( const string &det_name : fore_dets )
  {
    for( const int sample : fore_samples )
    {
      const shared_ptr<const SpecUtils::Measurement> m = foreground->measurement( sample, det_name );
      if( m && (m->num_gamma_channels() > 3) )
      {
        fore_gamma_dets.insert( m->detector_name() );
        fore_energy_cals.insert( m->energy_calibration() );
      }
    }
  }

  bool have_cal_for_all_dets = true;
  for( const string &det_name : fore_gamma_dets )
  {
    if( !det_to_cal.count( det_name ) )
      have_cal_for_all_dets = false;
  }

  // If we only have one calibration for our current data, or only one named detector, lets not
  //  care about matching names up exactly.
  if( (det_to_cal.size() == 1) && ((fore_energy_cals.size() == 1) || (fore_dets.size() == 1)) )
    have_cal_for_all_dets = true;

  WString msg = WString::tr( "smm-CALp-contains-energy-cal" );

  if( (det_to_cal.size() == 1) && det_to_cal.begin()->second )
  {
    const shared_ptr<const SpecUtils::EnergyCalibration> cal = det_to_cal.begin()->second;
    assert( cal );
    const SpecUtils::EnergyCalType type = cal->type();

    switch( type )
    {
      case SpecUtils::EnergyCalType::Polynomial:
      case SpecUtils::EnergyCalType::UnspecifiedUsingDefaultPolynomial:
      case SpecUtils::EnergyCalType::FullRangeFraction:
      {
        any_new_cal_is_poly_ish = true;

        msg += "<p>";
        msg += (type == SpecUtils::EnergyCalType::FullRangeFraction) ? "FullRangeFrac:" : "Polynomial:";

        for( size_t i = 0; i < cal->coefficients().size() && i < 4; ++i )
          msg += (i ? ", " : " ") + SpecUtils::printCompact( cal->coefficients()[i], 4 );
        if( cal->coefficients().size() > 4 )
          msg += ", ...";

        if( cal->deviation_pairs().size() )
          msg += "<br />Plus " + std::to_string( cal->deviation_pairs().size() ) + " deviation pairs";

        msg += "</p>";
        break;
      }

      case SpecUtils::EnergyCalType::LowerChannelEdge:
        msg += "<p>Lower channel energies.</p>";
        break;

      case SpecUtils::EnergyCalType::InvalidEquationType:
        break;
    }
  }
  else
  {
    msg += WString::tr( "smm-CALp-multi-dets" ).arg( static_cast<int>(det_to_cal.size()) );

    for( const auto &name_cal : det_to_cal )
    {
      any_new_cal_is_poly_ish |= (name_cal.second
                                  && name_cal.second->valid()
                                  && (name_cal.second->type() != SpecUtils::EnergyCalType::LowerChannelEdge));
    }
  }

  if( !have_cal_for_all_dets )
    msg += WString::tr( (det_to_cal.size() == 1) ? "smm-warn-single-for-multi" : "smm-warn-multi-for-single" );


  // Build the UI.
  build_dialog_frame();
  add_centered_text( msg );

  ApplyCbs cbs;

  auto add_checkbox = [&]( const char *labelKey, bool initChecked ) -> WCheckBox * {
    WCheckBox *cb = stretcher->addWidget( std::make_unique<WCheckBox>( WString::tr(labelKey) ),
                                           stretcher->rowCount(), 0, Wt::AlignmentFlag::Left );
    cb->addStyleClass( "CbNoLineBreak" );
    cb->setChecked( initChecked );
    return cb;
  };

  if( needDisplaySamplesOnlyCb )
    cbs.displaySamplesOnly = add_checkbox( "smm-CALp-cb-disp-samples-only", false );
  if( needApplyForegroundCb )
    cbs.foreground = add_checkbox( "smm-CALp-cb-apply-to-fore", true );
  if( needApplyBackgroundCb )
    cbs.background = add_checkbox( "smm-CALp-cb-apply-to-back", true );
  if( needApplySecondaryCb )
    cbs.secondary = add_checkbox( "smm-CALp-cb-apply-to-second", true );

  add_centered_text( WString::tr("smm-CALp-like-to-use") );

  // Sometimes detectors that provide lower channel energy calibration wont have a consistent
  // binning structure, but the uploaded CALp may be assuming that, so we'll give a warning here.
  if( currdata->energy_calibration()
     && (currdata->energy_calibration()->type() == SpecUtils::EnergyCalType::LowerChannelEdge)
     && any_new_cal_is_poly_ish )
  {
    add_centered_text( WString::tr("smm-CALp-prev-is-channel-lower-energy") );
  }

  dialog->contents()->addStyleClass( "CALp" );
  // TODO: ask if they want to update deviation pairs - maybe?

  dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss ); //no further action necessary if user clicks no; dialog will close
  closeButton->setText( WString::tr("Yes") );
  closeButton->clicked().connect( this, [applyCalibration, cbs](){ applyCalibration( cbs ); } );

  return true;
}//bool handleCALpFile(...)


#if( USE_REL_ACT_TOOL )
bool SpecMeasManager::handleRelActAutoXmlFile( std::istream &input, SimpleDialog *dialog )
{
  // blah blah blah add undo/redo support
  WString error_msg;
  vector<char> data; // Defined here, since `rapidxml::parse_error` points into it
  try
  {
    input.seekg(0, ios::end);
    const size_t filesize = input.tellg();
    input.seekg(0);
    
    if( filesize > 10*1024*1024 )
      throw runtime_error( "Input file larger than expected." );
    
    data.resize( filesize + 1, 0x0 );
    
    if( !input.read( &(data[0]), filesize ) )
      throw runtime_error( "Failed to read file data." );
      
    rapidxml::xml_document<char> doc;
    doc.parse<rapidxml::parse_trim_whitespace>( &(data[0]) );
    
    
    RelActAutoGui *tool = m_viewer->relActAutoWindow( true );
    if( !tool )
      throw runtime_error( "Could not create <em>Isotopics by nuclides</em> tool." );
    
    tool->setGuiStateFromXml( &doc, "Load 'Isotopics by nuclides' config file." );
    
    dialog->done( Wt::DialogCode::Accepted );
    return true;
  }catch( rapidxml::parse_error &e )
  {
    string location;
    const char * const position = e.where<char>();
    if( position && *position )
    {
      location = string( position, strnlen( position, 80 ) );
      SpecUtils::utf8_limit_str_size( location, 79 );  // the cut may be within a character
      location = "<br />&nbsp;&nbsp;At: " + Wt::Utils::htmlEncode( location );
    }//if( position )
    
    error_msg = WString::tr("smm-err-load-xml-iso-by-nuc").arg( Wt::Utils::htmlEncode( string(e.what()) ) ).arg( location );
  }catch( std::exception &e )
  {
    error_msg = WString::tr("smm-err-load-iso-by-nuc").arg( e.what() ).toUTF8();
  }//try / cat to read the XML


  // Dialog arrives empty from the dispatcher (runWithNonSpecDialog).
  WPushButton *closeButton = dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  auto stretcherOwned2 = std::make_unique<WGridLayout>();
  WGridLayout *stretcher = stretcherOwned2.get();

  // If we set the contents margins to 0, then scroll-bars may appear.
  //  However doing just the below looks okay, and the scroll bars dont seem to appear
  stretcher->setContentsMargins( 9, 2, 9, 2 );
  //dialog->contents()->setOverflow( Overflow::Hidden );

  dialog->contents()->setLayout( std::move(stretcherOwned2) );
  auto titleOwned2 = std::make_unique<WText>( WString::tr("smm-err-iso-by-nuc-window-title") );
  titleOwned2->addStyleClass( "title" );
  stretcher->addWidget( std::move(titleOwned2), 0, 0 );

  auto contentOwned = std::make_unique<WText>( error_msg );
  contentOwned->addStyleClass( "content" );
  stretcher->addWidget( std::move(contentOwned), 1, 0 );
  
  return true;
}//bool handleRelActAutoXmlFile( std::istream &input, SimpleDialog *dialog );
#endif


bool SpecMeasManager::openDrfImportDialog( const std::string &displayName,
                                           std::shared_ptr<const std::string> data,
                                           std::ifstream &infile,
                                           const SpecUtils::SpectrumType type,
                                           std::string &error_msg )
{
  // Parsed before the dialog is made, as making it closes any other one.
  shared_ptr<const DrfImport::ParsedFile> parsed;
  try
  {
    parsed = DrfImport::parseFile( SpecUtils::filename( displayName ), data, false );
  }catch( std::exception &e )
  {
    error_msg = e.what();
    return false;
  }

  // `infile` is only read for the undo/redo step, which re-opens the dialog from these bytes.
  return runWithNonSpecDialog( displayName, parsed->data->size(), infile, type, /*undoRedo=*/true,
    [this, parsed]( SimpleDialog *d ){
      m_drfImportWidget = DrfImportWidget::setupDropDialog( d, parsed );
      return !!m_drfImportWidget;
    } );
}//bool openDrfImportDialog(...)


void SpecMeasManager::handleDrfFileDrop( const std::string &displayName, const std::string &spoolName,
                                         std::shared_ptr<const SpooledFile> file )
{
  shared_ptr<const DrfImport::ParsedFile> parsed;
  try
  {
    parsed = DrfImport::parseFile( SpecUtils::filename( displayName ),
                                   DrfImport::readFile( spoolName ), false );
  }catch( std::exception & )
  {
    // The file names looked like a detector definition, but this is not one; open it as if
    //  dropped normally (it may still be a spectrum file).
    handleFileDrop( displayName, spoolName, SpecUtils::SpectrumType::Foreground, file );
    return;
  }

  // The second file of a dropped pair joins the first in its dialog.
  if( m_drfImportWidget )
  {
    m_drfImportWidget->addFile( parsed );
  }else
  {
#ifdef _WIN32
    const std::wstring wspool = SpecUtils::convert_from_utf8_to_utf16( spoolName );
    std::ifstream infile( wspool.c_str(), ios::in | ios::binary );
#else
    std::ifstream infile( spoolName.c_str(), ios::in | ios::binary );
#endif

    runWithNonSpecDialog( displayName, parsed->data->size(), infile,
                          SpecUtils::SpectrumType::Foreground, /*undoRedo=*/true,
      [this, parsed]( SimpleDialog *d ){
        m_drfImportWidget = DrfImportWidget::setupDropDialog( d, parsed );
        return !!m_drfImportWidget;
      } );
  }//if( m_drfImportWidget ) / else
}//void handleDrfFileDrop(...)


bool SpecMeasManager::handleShieldingSourceFile( std::istream &input, SimpleDialog *dialog )
{
  const size_t start_pos = input.tellg();
  
  try
  {
    //get the filesize
    input.seekg(0, ios::end);
    const size_t end_pos = input.tellg();
    input.seekg(start_pos);
    const size_t file_size = end_pos - start_pos;
    if( (file_size < 128) || (file_size > 1024*1024) )
      throw runtime_error( "invalid size" );
    
    // We need to keep data around as long as the xml_document
    auto data = make_shared<vector<char>>( file_size + 1 );
    
    if( !input.read( (char *)(&((*data)[0])), file_size ) )
      throw runtime_error( "failed to read file" );
    
    (*data)[file_size] = '\0';
    
    auto xml_doc = make_shared<rapidxml::xml_document<char>>();
    const int flags = rapidxml::parse_normalize_whitespace | rapidxml::parse_trim_whitespace;
    xml_doc->parse<flags>( &((*data)[0]) );
    
  
    ShieldingSourceDisplay::ShieldingSourceDisplayState test_state;
    test_state.deSerialize( xml_doc->first_node() );
    
    assert( dialog );
    // Dialog arrives empty from the dispatcher (runWithNonSpecDialog).

    WText *title = dialog->contents()->addNew<WText>( WString::tr("smm-act-shield-xml") );
    title->addStyleClass( "title" );
    title->setInline( false );

    WText *content = dialog->contents()->addNew<WText>( WString::tr("smm-act-shield-use") );
    content->addStyleClass( "content" );
    content->setInline( false );

    dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
    WPushButton *btn = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
    btn->clicked().connect( this, [this,data,test_state](){
      InterSpec *viewer = InterSpec::instance();
      if( !viewer || !data )
        return;

      try
      {
        ShieldingSourceDisplay *display = viewer->shieldingSourceFit();
        if( display )
        {
#if( USE_DB_TO_STORE_SPECTRA )
          // This is another setup, so saving it, or closing the tool, must not change the database entry of the previous one
          display->setModelInDb( {} );
#endif
          display->deSerialize( test_state, ShieldingSourceDisplay::DeserializeOptions::UpdatePeaksUseForFittingFromState );
        }//if( display )
      }catch( std::exception &e )
      {
        passMessage( WString::tr("smm-err-act-shield").arg(e.what()), WarningWidget::WarningMsgHigh );
      }
    } );
  }catch( std::exception &e )
  {
    input.seekg( start_pos );
    return false;
  }//try / catch
  
  return true;
}//bool handleShieldingSourceFile( std::istream &input, SimpleDialog *dialog );


bool SpecMeasManager::handleSourceLibFile( std::istream &input, SimpleDialog *dialog )
{
  MakeDrfWindow *tool = m_viewer->makeDrfWindow();
  if( !tool )
    return false;
    
  const size_t start_pos = input.tellg();
  
  try
  {
    const vector<SrcLibLineInfo> srcs = SrcLibLineInfo::sources_in_lib( input );
    
    if( srcs.empty() )
      throw runtime_error( "No sources in file." );
    
    vector<shared_ptr<const SrcLibLineInfo>> src_ptrs;
    for( const SrcLibLineInfo &info : srcs )
      src_ptrs.push_back( make_shared<SrcLibLineInfo>(info) );
    
    assert( dialog );
    // Dialog arrives empty from the dispatcher (runWithNonSpecDialog).

    WText *title = dialog->contents()->addNew<WText>( WString::tr("smm-source-lib-title") );
    title->addStyleClass( "title" );
    title->setInline( false );

    WText *content = dialog->contents()->addNew<WText>( WString::tr("smm-source-source-use") );
    content->addStyleClass( "content" );
    content->setInline( false );

    auto setter = [src_ptrs]( const bool autopopulate ){
      InterSpec *viewer = InterSpec::instance();
      MakeDrfWindow *tool = viewer ? viewer->makeDrfWindow() : nullptr;
      assert( tool );
      if( tool )
        tool->tool()->useSourceLibrary( src_ptrs, autopopulate );
    };
    
    WPushButton *btn = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
    btn->clicked().connect( this, [setter](){ setter(true); } );

    btn = dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Neutral );
    btn->clicked().connect( this, [setter](){ setter(false); } );
    
    dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  }catch( std::exception &e )
  {
    input.seekg( start_pos );
    return false;
  }//try caltch
  
  return true;
}//bool handleSourceLibFile( std::istream &input, SimpleDialog *dialog )


void SpecMeasManager::handleCancelPreviousStatesDialog( AuxWindow *dialog )
{
  assert( dialog == m_previousStatesDialog.get() );
  if( !dialog )
    return;

  if( dialog != m_previousStatesDialog.get() )
  {
    cerr << "SpecMeasManager::handleCancelPreviousStatesDialog: dialog passed in isnt as expected"
    << " - not doing anything." << endl;
    return;
  }
  
  m_previousStatesDialog = nullptr;
  AuxWindow::deleteAuxWindow( dialog );
}//void handleCancelPreviousStatesDialog( AuxWindow *dialog )


void SpecMeasManager::handleClosePreviousStatesDialogAfterSelect( AuxWindow *dialog )
{
  handleCancelPreviousStatesDialog( dialog );
}//void handleClosePreviousStatesDialogAfterSelect( AuxWindow *dialog )


void SpecMeasManager::checkCloseUploadDialog( SimpleDialog *dialog, WApplication *app )
{
  WApplication::UpdateLock lock( app );
  assert( lock );
  if( !lock )
    return;
  
  if( dialog != m_processingUploadDialog.get() )
    return;
  
  if( m_processingUploadTimer )
  {
    boost::system::error_code ec;
    m_processingUploadTimer->cancel( ec );
    if( ec )
      cerr << "SpecMeasManager::checkCloseUploadDialog(): error cancelling timer: " << ec.message() << endl;
    m_processingUploadTimer.reset();
  }//if( m_processingUploadTimer )
  
  if( m_processingUploadDialog )
  {
    m_processingUploadDialog->done(DialogCode::Accepted);
    m_processingUploadDialog = nullptr;
  }//if( m_processingUploadDialog )
  
  passMessage( WString::tr("smm-upload-timeout"), WarningWidget::WarningMsgHigh ) ;
}//void checkCloseUploadDialog( SimpleDialog *dialog )


void SpecMeasManager::handleDataRecievedStatus( uint64_t num_bytes_recieved, uint64_t num_bytes_total,
                                               SpecUtils::SpectrumType type )
{
  if( num_bytes_total < sm_minNumBytesShowUploadProgressDialog )
    return;
  
  //cout << "SpecMeasManager::handleDataRecievedStatus: " << num_bytes_recieved << " of " << num_bytes_total << " total." << endl;
  
  auto app = WApplication::instance();
  assert( app );
  if( !app )
    return;
  
  WApplication::UpdateLock lock( app );
  assert( lock );
  if( !lock )
    return;
  
  auto make_timer = [this,app]( SimpleDialog *dialog ){
    Wt::WServer *server = Wt::WServer::instance();
    if( !server )
      return;

    if( m_processingUploadTimer )
    {
      boost::system::error_code ec;
      m_processingUploadTimer->cancel( ec );
      if( ec )
        cerr << "SpecMeasManager::handleDataRecievedStatus(): error cancelling timer: " << ec.message() << endl;
      m_processingUploadTimer.reset();
    }//if( m_processingUploadTimer )

    const std::string sessionId = app->sessionId();
    m_processingUploadTimer = make_unique<boost::asio::deadline_timer>( server->ioService() );
    m_processingUploadTimer->expires_from_now( boost::posix_time::seconds(120) );
    // Capture an observing_ptr so the deferred timer callback safely no-ops if the
    //  dialog was destroyed before the timer fires.
    // Only the widget id crosses the thread boundary: WServer::post() copy-constructs the
    //  completion on the worker thread, and copying an observing_ptr there would race the session
    //  thread on Wt::Core::observable's unsynchronized observer list.
    const WidgetUtils::WidgetHandle dialog_obs( dialog );
    m_processingUploadTimer->async_wait( [this, dialog_obs, sessionId, server, mutex = m_destructMutex,
                                          destructed = m_destructed]( const boost::system::error_code &ec ){
      if( !ec )
        server->post( sessionId, [this, dialog_obs, mutex, destructed](){
          {// This runs in the session, so `this` cant be destructed after this check
            std::lock_guard<std::mutex> lock( *mutex );
            if( *destructed )
              return;
          }
          checkCloseUploadDialog( dialog_obs.resolve_as<SimpleDialog>(), wApp );
        } );
    } );
  };//make_timer lamda
  
  
  if( m_processingUploadDialog )
  {
    assert( m_processingUploadTimer );
    
    // TODO: could occasionally (every few seconds) update dialog text with current status
    
    make_timer( m_processingUploadDialog.get() );
    return;
  }//if( m_processingUploadDialog )
  
  assert( !m_processingUploadTimer );
  
#if( BUILD_AS_LOCAL_SERVER || BUILD_FOR_WEB_DEPLOYMENT )
  const WString title = WString::tr("smm-finishing-upload");
#else
  const WString title = WString::tr("smm-finishing-copying");
#endif
  
  WString msg = WString::tr("smm-finish-up-txt");
  {//begin codeblock to add file size to string
    char filesize_str[64] = { '\0' };
    if( num_bytes_total < 1024*1024 )
      snprintf( filesize_str, sizeof(filesize_str), "%.1f kb", num_bytes_total/1024.0 );
    else
      snprintf( filesize_str, sizeof(filesize_str), "%.1f Mb", num_bytes_total/(1024.0*1024.0) );
    
    msg.arg( filesize_str );
    
    switch( type )
    {
      case SpecUtils::SpectrumType::Foreground:
        msg.arg( WString::tr("foreground") );
        break;
      case SpecUtils::SpectrumType::SecondForeground:
        msg.arg( WString::tr("secondary") );
        break;
      case SpecUtils::SpectrumType::Background:
        msg.arg( WString::tr("background") );
        break;
    }//switch( type )
  }//end codeblock to add file size to string
   
  m_processingUploadDialog = SimpleDialog::make( title, msg );
  
  make_timer( m_processingUploadDialog.get() );
  
  app->triggerUpdate();
}//void handleDataRecievedStatus(...)


void SpecMeasManager::handleFileDropWorker( const std::string &name,
                     const std::string &spoolName,
                     SpecUtils::SpectrumType type,
                     Wt::WApplication *app,
                     std::shared_ptr<const SpooledFile> file )
{
  // The caller owns any "please wait" UI and dismisses it; this worker does not.
  if( !app )
    app = Wt::WApplication::instance();
  WApplication::UpdateLock lock( app );

  if( app && !lock )
  {
    cerr << "\n\nFailed to get WApplication::UpdateLock in "
            "SpecMeasManager::handleFileDropWorker(...) - this really shouldnt happen.\n" << endl;
    return;
  }//if( !lock )

  assert( WApplication::instance() );

  // Flush UI updates on return.
  BOOST_SCOPE_EXIT(void){
    Wt::WApplication *a = Wt::WApplication::instance();
    if( a )
      a->triggerUpdate();
  } BOOST_SCOPE_EXIT_END
  
 
#if( USE_USER_LIBRARY )
  // A user library package (by extension, or a .zip with a package manifest at its root) - checked
  //  before the spectrum-zip handling below.
  if( UserLibrary::available() && UserLibraryPackage::looksLikePackage( name, spoolName ) )
  {
    UserLibraryImportDialog::start( spoolName, name );
    return;
  }
#endif

  if( (name.length() > 4)
     && (SpecUtils::iequals_ascii( name.substr(name.length()-4), ".zip")
         || SpecUtils::iequals_ascii( name.substr(name.length()-4), ".tfa"))
     && handleZippedFile( name, spoolName, type, file ) )
  {
    return;
  }
  
  
  try
  {
    std::shared_ptr<SpecMeas> measurement;
    std::shared_ptr<SpectraFileHeader> header;
    
    const int modelRow = setFile( name, spoolName, header, measurement );

    displayFile( modelRow, measurement, type, true, true, 
              SpecMeasManager::VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets );
    
    //It is the responsibility of the caller to clean up the file.
  }catch( exception &e )
  {
    if( !handleNonSpectrumFile( name, spoolName, type ) )
    {
      displayInvalidFileMsg( name, e.what() );
    }
  }
  
}//handleFileDropWorker(...)


void SpecMeasManager::handleFileDrop( const std::string &name,
                                             const std::string &spoolName,
                                             SpecUtils::SpectrumType type,
                                             std::shared_ptr<const SpooledFile> file )
{
  if( m_processingUploadTimer )
  {
    boost::system::error_code ec;
    m_processingUploadTimer->cancel( ec );
    if( ec )
      cerr << "SpecMeasManager::handleFileDrop(): error cancelling timer: " << ec.message() << endl;
    m_processingUploadTimer.reset();
  }//if( m_processingUploadTimer )
  
  if( m_processingUploadDialog )
  {
    m_processingUploadDialog->done(DialogCode::Accepted);
    m_processingUploadDialog = nullptr;
  }//if( m_processingUploadDialog )
  
  if( m_previousStatesDialog )
    handleCancelPreviousStatesDialog( m_previousStatesDialog.get() );
  
  // If file is small, and not csv/txt (these are really slow to parse), dont display the parsing
  //  message.
  if( (SpecUtils::file_size(spoolName) < 512*1024)
     && !SpecUtils::iends_with(name, ".csv") && !SpecUtils::iends_with(name, ".txt") )
  {
    handleFileDropWorker( name, spoolName, type, wApp, file );
    return;
  }

  // Its a larger file - display a message letting the user know its being parsed.
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("smm-window-title-parsing"),
                                 WString::tr("smm-window-msg-parsing") );

  wApp->triggerUpdate();

  // `this` and the dialog may be gone by the time this runs ("Clear Session..."), and the session may have ended.
  //
  // A delayed schedule() rather than post(), so the dialog gets sent to the browser before the parsing starts, and
  //  because the parsing would hold up everything posted to other sessions (Wt runs posts one after the other).
  const WidgetUtils::WidgetHandle dialog_handle( dialog );
  WServer::instance()->schedule( std::chrono::milliseconds(50), wApp->sessionId(),
    [this, name, spoolName, file, type, dialog_handle, mutex = m_destructMutex, destructed = m_destructed](){
      {// This runs in the session, so `this` cant be destructed after this check
        std::lock_guard<std::mutex> lock( *mutex );
        if( *destructed )
          return;
      }

      // The browser only gets to know this, together with the result, once we are done
      SimpleDialog * const dlg = dialog_handle.resolve_as<SimpleDialog>();
      if( dlg )
        dlg->accept();

      handleFileDropWorker( name, spoolName, type, wApp, file );
    } );
}//handleFileDrop(...)


#if( USE_BATCH_GUI_TOOLS )
void SpecMeasManager::showBatchDialog()
{
  if( m_batchDialog )
    return;

  m_batchDialog = BatchGuiDialog::createDialog( m_batchDragNDrop.get(), false );
  m_batchDialog->finished().connect( this, &SpecMeasManager::handleBatchDialogFinished );
  wApp->triggerUpdate();
}//void showBatchDialog()


void SpecMeasManager::showBatchDialogForFile( std::shared_ptr<SpecMeas> meas )
{
  if( !m_batchDialog )
  {
    m_batchDialog = BatchGuiDialog::createDialog( m_batchDragNDrop.get(), true );
    m_batchDialog->finished().connect( this, &SpecMeasManager::handleBatchDialogFinished );

    // The link that gets us here is only offered for files with several foreground records, which
    //  is exactly the case the default handling refuses to analyze - so start out set to analyze
    //  each record.
    m_batchDialog->widget()->setMultiSampleHandling(
                              BatchSampleSelect::MultiSampleHandling::EachSampleSeparately );
  }else
  {
    m_batchDialog->show();
  }

  if( meas )
  {
    // Prefer the name shown everywhere else in the app for this file
    std::string display_name = meas->filename();
    const Wt::WModelIndex index = m_fileModel ? m_fileModel->index( meas ) : Wt::WModelIndex();
    if( index.isValid() )
    {
      const std::shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( index.row() );
      if( header && !header->displayName().empty() )
        display_name = header->displayName().toUTF8();
    }//if( index.isValid() )

    m_batchDialog->widget()->addInMemoryFiles( { std::make_tuple( display_name, std::string(), meas ) } );
  }//if( meas )

  wApp->triggerUpdate();
}//void showBatchDialogForFile( std::shared_ptr<SpecMeas> meas )

void SpecMeasManager::handleBatchDialogFinished()
{
  m_batchDialog = nullptr;
}//void handleBatchDialogFinished()


bool SpecMeasManager::isBatchDialogShown() const
{
  return (m_batchDialog != nullptr);
}//bool isBatchDialogShown() const
#endif

#if( USE_QR_CODES )
void SpecMeasManager::handleSpectrumUrl( const std::string &url )
{
  try
  {
    if( m_previousStatesDialog )
      handleCancelPreviousStatesDialog( m_previousStatesDialog.get() );
    
    //Removes everything leading up to "RADDATA://G0/"
    const auto start_at_uri = []( const string &text ) -> string {
      const size_t uri_pos = SpecUtils::ifind_substr_ascii( text, "RADDATA://" );
      return (uri_pos == string::npos) ? text : text.substr( uri_pos );
    };
    
    string unencoded = start_at_uri( Wt::Utils::urlDecode( url ) );
    SpecUtils::EncodedSpectraInfo info;
    
    try
    {
      info = SpecUtils::get_spectrum_url_info( unencoded );
    }catch( std::exception &e )
    {
      // We'll try one extra URL decode, and then the text as it is: the text of "lossy" QR codes isnt
      //  percent-encoded, so decoding alters its data, if that has a '+', or a '%' followed by two hex digits.
      const string as_is = start_at_uri( url );
      
      // When iOS or macOS make a link of such text, they encode its spaces, and each '%' that isnt followed by
      //  two hex digits, but leave the rest (e.g., '+' and "%DE") alone; so last we'll undo just those two.
      //  (this fails for the about 1 in 50 spectra whose data happens to have a "%20" or "%25" itself)
      string from_link;
      for( size_t i = 0; i < as_is.size(); ++i )
      {
        const bool is_space = (as_is.compare( i, 3, "%20" ) == 0);
        const bool is_percent = (as_is.compare( i, 3, "%25" ) == 0);
        from_link += is_space ? ' ' : as_is[i];
        if( is_space || is_percent )
          i += 2;
      }//for( loop over characters of as_is )
      
      bool decoded = false;
      for( const string &other : { SpecUtils::url_decode( unencoded ), as_is, from_link } )
      {
        try
        {
          info = SpecUtils::get_spectrum_url_info( other );
          unencoded = other;
          decoded = true;
          break;
        }catch( std::exception & )
        {
        }
      }//for( loop over other possible decodings )
      
      if( !decoded )
        throw runtime_error( e.what() );  // No go - give up
    }//try / catch, SpecUtils::get_spectrum_url_info
    
    
    if( info.m_number_urls == 1 )
    {
      if( m_multiUrlSpectrumDialog )
      {
        m_multiUrlSpectrumDialog->accept();
        multiSpectrumDialogDone();
      }
      
      vector<SpecUtils::UrlSpectrum> spectra = SpecUtils::spectrum_decode_first_url( unencoded );
      if( spectra.empty() )
        throw runtime_error( WString::tr("smm-qr-no-meas").toUTF8() );
      
      shared_ptr<SpecUtils::SpecFile> specfile = SpecUtils::to_spec_file( spectra );
      assert( specfile && specfile->num_measurements() );
      
      if( !specfile || (specfile->num_measurements() < 1) || (specfile->num_gamma_channels() < 7) )
        throw runtime_error( WString::tr("smm-qr-no-gamma").toUTF8() );
      
      string display_name = spectra[0].m_title;
      if( display_name.size() < 3 )
        display_name = WString::tr("smm-qr-name-placeholder").toUTF8();

      auto specmeas = make_shared<SpecMeas>();
      reinterpret_cast<SpecUtils::SpecFile &>( *specmeas ) = *specfile;
      
      m_viewer->userOpenFile( specmeas, display_name );
    }else
    {
      auto dialog = dynamic_cast<MultiUrlSpectrumDialog *>( m_multiUrlSpectrumDialog.get() );
      if( !dialog )
        m_multiUrlSpectrumDialog = dialog = SimpleDialog::make<MultiUrlSpectrumDialog>( this, m_viewer );
      dialog->addUrl( unencoded );
    }
  }catch( std::exception &e )
  {
    auto dialog = SimpleDialog::make( WString::tr("Error"), 
                                   WString::tr("smm-qr-err-decode").arg(e.what()) );
    dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  }//try /catch
}//void handleSpectrumUrl( const std::string &url );


void SpecMeasManager::displaySpectrumQrCode( const SpecUtils::SpectrumType type )
{
  const shared_ptr<SpecMeas> meas = m_viewer->measurment( type );
  if( !meas )
  {
    WString msg = WString::tr("smm-no-file-disp")
                    .arg( WString::tr(SpecUtils::descriptionText(type)) );
    passMessage( msg, WarningWidget::WarningMsgHigh ) ;
    return;
  }//if( !spec )
  
  shared_ptr<const SpecUtils::Measurement> spec;
  const set<int> &sample_nums = m_viewer->displayedSamples(type);
  const vector<string> detectors = m_viewer->detectorsToDisplay(type);
  
  // We `m_viewer->displayedHistogram( type )` may have some modifications we'll avoid if we can
  if( (sample_nums.size() == 1) && (detectors.size() == 1 ) )
    spec = meas->measurement( *begin(sample_nums), detectors.front() );
  
  if( !spec )
  {
    try
    {
      spec = meas->sum_measurements( sample_nums, detectors, nullptr );
    }catch( std::exception &e )
    {
      cerr << "SpecMeasManager::displaySpectrumQrCode: failed to sum measurements: "
           << e.what() << endl;
    }
  }//if( !spec )
  
  
  if( !spec )
    spec = m_viewer->displayedHistogram( type );
  
  if( !spec || (spec->num_gamma_channels() < 1) )
  {
    WString msg = WString::tr("smm-no-spec-disp")
                    .arg( WString::tr(SpecUtils::descriptionText(type)) );
    passMessage( msg, WarningWidget::WarningMsgHigh ) ;
    return;
  }//if( !spec )
  
  try
  {
    string model;
    if( meas->detector_type() != SpecUtils::DetectorType::Unknown )
      model = detectorTypeToString( meas->detector_type() );
    if( model.empty() )
      model = meas->instrument_model();
  
    vector<SpecUtils::UrlSpectrum> urlspec = SpecUtils::to_url_spectra( {spec}, model );
    
    const uint8_t encode_options = 0;
    vector<QRSpectrum::QrCodeEncodedSpec> urls;
    QRSpectrum::QrErrorCorrection ecc = QRSpectrum::QrErrorCorrection::High;
    
    // We'll try to only use a single QR-code, but also use highest error-correction we can.
    //  I'm sure this trade-off can be better handled in some way.
    if( spec->num_gamma_channels() < 5000 )
    {
      try
      {
        urls = QRSpectrum::qr_code_encode_spectra( urlspec, ecc, encode_options );
      }catch( std::exception & )
      {
      }//try / catch
    }//if( spec->num_gamma_channels() < 5000 )
    
    if( urls.empty() || (urls.size() > 1) )
    {
      try
      {
        ecc = QRSpectrum::QrErrorCorrection::Medium;
        urls = QRSpectrum::qr_code_encode_spectra( urlspec, ecc, encode_options );
      }catch( std::exception & )
      {
      }//try / catch
    }//if( urls.empty() )
    
    if( urls.empty() || (urls.size() > 1) )
    {
      try
      {
        ecc = QRSpectrum::QrErrorCorrection::Low;
        urls = QRSpectrum::qr_code_encode_spectra( urlspec, ecc, encode_options );
      }catch( std::exception & )
      {
      }//try / catch
    }//if( urls.empty() )
    
    if( urls.empty() )
    {
      auto dialog = SimpleDialog::make( WString::tr("Error"), WString::tr("smm-qr-couldnt-encode") );
      dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
      return;
    }//if( urls.empty() )
    
    displayQrDialog( urls, 0, type );
  }catch( std::exception &e )
  {
    auto dialog = SimpleDialog::make( WString::tr("Error"),
                                   WString::tr("smm-qr-encode-fail").arg(e.what()) );
    dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  }//try catch
}//void displaySpectrumQrCode( const SpecUtils::SpectrumType type )


void SpecMeasManager::multiSpectrumDialogDone()
{
  m_multiUrlSpectrumDialog = nullptr;
}//void SpecMeasManager::multiSpectrumDialogDone()
#endif


void SpecMeasManager::displayInvalidFileMsg( std::string filename, std::string errormsg, const bool looks_like_drf )
{
  //make sure we dont display the whole path
  string lastpart = SpecUtils::filename(filename);
  if( lastpart.empty() )
    lastpart = filename;
  if( lastpart.size() > 16 )
    lastpart = lastpart.substr(0,9) + "...";
  
  if( errormsg.empty() )
    errormsg = "Unspecified";
  
  lastpart = Wt::Utils::htmlEncode(lastpart);
  errormsg = Wt::Utils::htmlEncode(errormsg);
  
  WString msg = WString::tr( looks_like_drf ? "smm-err-parse-drf" : "smm-err-parse-spec" ).arg(lastpart).arg(errormsg);
  
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("smm-err-parse-spec-title"), msg );
  dialog->addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
  wApp->triggerUpdate();
}//void displayInvalidFileMsg(...)


std::map<std::shared_ptr<SpectraFileHeader>,std::set<int>>
                    SpecMeasManager::samplesForIndexes( const WModelIndexSet &indexes ) const
{
  // A file row means all of its records, unless some of its record rows are also in `indexes`,
  //  so we'll collect file rows separately, and only use them after we know about records rows.
  set<shared_ptr<SpectraFileHeader>> whole_files;
  map<shared_ptr<SpectraFileHeader>,set<int>> answer;

  for( const WModelIndex &index : indexes )
  {
    switch( m_fileModel->level( index ) )
    {
      case SpectraFileModel::FileHeaderLevel:
      {
        const shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( index.row() );
        if( header )
          whole_files.insert( header );
        break;
      }//case SpectraFileModel::FileHeaderLevel:

      case SpectraFileModel::SampleLevel:
      {
        const shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( index.parent().row() );
        const int row = index.row();
        if( header && (row >= 0) && (row < static_cast<int>(header->m_samples.size())) )
          answer[header].insert( header->m_samples[row].sample_number );
        break;
      }//case SpectraFileModel::SampleLevel:

      case SpectraFileModel::InvalidLevel:
        break;
    }//switch( m_fileModel->level( index ) )
  }//for( const WModelIndex &index : indexes )

  for( const shared_ptr<SpectraFileHeader> &header : whole_files )
  {
    if( answer.count( header ) )
      continue; // Some of the files records were specifically selected; only use those

    set<int> &samples = answer[header];
    for( const SpectraHeader &spectra : header->m_samples )
      samples.insert( spectra.sample_number );
  }//for( const shared_ptr<SpectraFileHeader> &header : whole_files )

  return answer;
}//samplesForIndexes(...)


std::set<int> SpecMeasManager::selectedSampleNumbers() const
{
  if( !m_treeView )
    return std::set<int>{};

  const map<shared_ptr<SpectraFileHeader>,set<int>> files
                                          = samplesForIndexes( m_treeView->selectedIndexes() );

  return (files.size() == 1) ? files.begin()->second : std::set<int>{};
} // std::set<int> SpecMeasManager::selectedSampleNumbers()


vector<std::shared_ptr<SpectraFileHeader> > SpecMeasManager::getSelectedFiles() const
{
  vector<std::shared_ptr<SpectraFileHeader> > ret;
  if( !m_treeView )
    return ret;

  const WModelIndexSet selected = m_treeView->selectedIndexes();
  for( const WModelIndex &index : selected )
  {
    if( m_fileModel->level( index ) != SpectraFileModel::FileHeaderLevel )
      continue;

    const shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( index.row() );
    if( header && (std::find( begin(ret), end(ret), header ) == end(ret)) )
      ret.push_back( header );
  }//for( loop over selected )

  return ret;
}//std::vector<std::shared_ptr<SpectraFileHeader>> getSelectedFiles() const


std::shared_ptr<SpectraFileHeader> SpecMeasManager::selectedFile() const
{
  if( !m_treeView )
    return nullptr;

  const map<shared_ptr<SpectraFileHeader>,set<int>> files
                                          = samplesForIndexes( m_treeView->selectedIndexes() );

  return (files.size() == 1) ? files.begin()->first : nullptr;
}//shared_ptr<SpectraFileHeader> SpecMeasManager::selectedFile() const


void SpecMeasManager::unDisplay( SpecUtils::SpectrumType type )
{
  m_viewer->setSpectrum( nullptr, {}, type );
  selectionChanged(); // update buttons
} // void SpecMeasManager::unDisplay( SpecUtils::SpectrumType type );


// The std::shared_ptr<SpecMeas> dummy_ptr keeps the SpecUtils::SpecFile
// object in memory when SpectraFileHeader isnt caching the spectrum, so
// its weak_ptr<> can be used in the call to header->parseFile();
void SpecMeasManager::loadSelected( const SpecUtils::SpectrumType type,
                                    std::shared_ptr<SpecMeas> dummy_ptr,
                                    const bool doPreviousEnergyRangeCheck )
{
  dummy_ptr = dummy_ptr; //keep compiler from complaining or optimizing dummy_ptr away
  loadSelected( type, doPreviousEnergyRangeCheck );
} // void SpecMeasManager::loadSelected(...)


void SpecMeasManager::loadSelected( const SpecUtils::SpectrumType type,
                                    const bool doPreviousEnergyRangeCheck )
{
  const map<shared_ptr<SpectraFileHeader>,set<int>> files
                         = samplesForIndexes( m_treeView ? m_treeView->selectedIndexes() : WModelIndexSet() );
  const std::shared_ptr<SpectraFileHeader> header = (files.size() == 1) ? files.begin()->first : nullptr;
  const std::shared_ptr<SpecMeas> meas = header ? header->parseFile() : nullptr;
  const set<int> displaySampleNums = header ? files.begin()->second : set<int>{};

  // Dont un-load the current spectrum if the selection isnt a single file (the buttons that call
  //  this function should be disabled in this case anyway); use `unDisplay(...)` to un-load.
  if( !meas || displaySampleNums.empty() )
  {
    passMessage( WString::tr("smm-select-single-file"), WarningWidget::WarningMsgHigh );
    return;
  }

  WFlags<InterSpec::SetSpectrumOptions> options;
  if( doPreviousEnergyRangeCheck )
  {
    options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
    options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
  }
  
  m_viewer->setSpectrum( meas, displaySampleNums, type, options );

  addToTempSpectrumInfoCache( meas );

  selectionChanged(); // update buttons
} // void SpecMeasManager::loadSelected(...)


void SpecMeasManager::startQuickUpload()
{
  auto window = AuxWindow::make<FileUploadDialog>( m_viewer, this );
  UndoRedoManager *undoRedo = m_viewer->undoRedoManager();

  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    // Capture via observing_ptr so undo is a no-op if the dialog was already closed.
    // We wont use a redo step, because this would be a bit weird to redo.
    Wt::Core::observing_ptr<FileUploadDialog> obsWin = window;
    undoRedo->addUndoRedoStep( [obsWin](){
      if( obsWin )
        obsWin->hide();
    }, nullptr, "Show file upload dialog" );
  }
}//void startQuickUpload( SpecUtils::SpectrumType type )


void SpecMeasManager::finishQuickUpload( Wt::WFileUpload *upload,
                                         const SpecUtils::SpectrumType type )
{
  if( m_previousStatesDialog )
    handleCancelPreviousStatesDialog( m_previousStatesDialog.get() );
  
  const string spool_path = AppUtils::utf8_spool_path( upload->spoolFileName() );
  const string display_name = upload->clientFileName().toUTF8();
  
  // Take the file from `upload`, as it may be deleted before the user has chosen what to open from a ZIP file.
  upload->stealSpooledFile();
  const shared_ptr<const SpooledFile> file = make_shared<const SpooledFile>( spool_path );
  
  if( m_treeView )
    m_treeView->setSelectedIndexes( WModelIndexSet() );
  
  handleFileDropWorker( display_name, spool_path, type, wApp, file );
}//void finishQuickUpload(...)


void SpecMeasManager::selectEnergyBinning( const string binning,
                                  std::shared_ptr<SpectraFileHeader> header,
                                  std::shared_ptr<SpecMeas> meas,
                                  const SpecUtils::SpectrumType type,
                                  const bool checkIfPreviouslyOpened,
                                  const bool doPreviousEnergyRangeCheck )
{
  WModelIndex index = m_fileModel->index( header );
  
  if( !index.isValid() )
  {
    passMessage( "Aborting loading of file after selecting energy binning - "
                "the file is no longer available in memory. please report "
                "this bug to interspec@sandia.gov", WarningWidget::WarningMsgHigh );
    return;
  }//if( !index.isValid() )
  
  
  if( binning != "Keep All" )
  {
    try
    {
      meas->keep_energy_cal_variants( {binning} );
    }catch( std::exception &e )
    {
      // not expected
      passMessage( "There was an error separating energy cal type; loading all (error: "
                   + std::string(e.what()) + ")", WarningWidget::WarningMsgHigh )
    }
    
    // Trigger a refresh of row info and selected rows in File Manager
    m_fileModel->removeRows( index.row(), 1 );
    header->setMeasurmentInfo( meas );
    m_fileModel->addRow( header );
    index = m_fileModel->index( header );
  }//if( binning != "Keep All" ) / else
  
  displayFile( index.row(), meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck,
              SpecMeasManager::VariantChecksToDo::MultiVirtualDets );
}//SpecMeasManager::selectEnergyBinning(...)


void SpecMeasManager::selectDerivedDataChoice( const SpecMeasManager::DerivedDataToKeep tokeep,
                             std::shared_ptr<SpectraFileHeader> header,
                             std::shared_ptr<SpecMeas> meas,
                             const SpecUtils::SpectrumType type,
                             const bool checkIfPreviouslyOpened,
                             const bool doPreviousEnergyRangeCheck )
{
  WModelIndex index = m_fileModel->index( header );
  
  if( !index.isValid() )
  {
    passMessage( "Aborting loading of file after selecting derived data type to keep - "
                "the file is no longer available in memory. please report "
                "this bug to interspec@sandia.gov", WarningWidget::WarningMsgHigh );
    return;
  }//if( !index.isValid() )
  
  VariantChecksToDo furtherChecks = VariantChecksToDo::None;
  switch( tokeep )
  {
    case DerivedDataToKeep::All:
      furtherChecks = VariantChecksToDo::MultiEnergyCalsAndMultiVirtualDets;
      break;
      
    case DerivedDataToKeep::RawOnly:
      furtherChecks = VariantChecksToDo::MultiEnergyCalsAndMultiVirtualDets;
      break;
      
    case DerivedDataToKeep::DerivedOnly:
      furtherChecks = VariantChecksToDo::None;
      break;
  }//switch( tokeep )
  
  
  switch( tokeep )
  {
    case DerivedDataToKeep::All:
      break;
      
    case DerivedDataToKeep::RawOnly:
    case DerivedDataToKeep::DerivedOnly:
    {
      const auto keeptype = (tokeep==DerivedDataToKeep::DerivedOnly)
                            ? SpecUtils::SpecFile::DerivedVariantToKeep::Derived
                            : SpecUtils::SpecFile::DerivedVariantToKeep::NonDerived;
      
      meas->keep_derived_data_variant( keeptype );
      
      if( (meas->detector_type() == SpecUtils::DetectorType::VerifinderNaI)
         || (meas->detector_type() == SpecUtils::DetectorType::VerifinderLaBr)
         || SpecUtils::icontains(meas->manufacturer(), "Symetrica") )
      {
        // Remove the calibration and stabilization measurements; user probably doesnt want these.
        vector<shared_ptr<const SpecUtils::Measurement>> meas_to_remove;
        const vector<shared_ptr<const SpecUtils::Measurement>> orig_meas = meas->measurements();
        for( const shared_ptr<const SpecUtils::Measurement> &m : orig_meas )
        {
          if( SpecUtils::icontains( m->title(), "StabMeas" ) 
             || SpecUtils::icontains( m->title(), "Gamma Cal" )
             || SpecUtils::icontains( m->title(), "CalMeasurement" ) )
          {
            meas_to_remove.push_back( m );
          }
        }//for( loop over remaining measurements )
        
        if( !meas_to_remove.empty() )
        {
          meas->set_uuid( "" );
          meas->remove_measurements( meas_to_remove );
        }
        
        // Also, a lot of times there are multiple energy calibrations, like "ECalVirtual3keV"
        //  and/or something like "ECalGamma-SG_xxxxx-xxxxx", so we'll have detectors named
        //  "DetectorInfoGamma", "DetectorInfoGamma_intercal_ECalVirtual3keV", etc.
        //  So lets also rename these detectors.
        const set<string> energy_cal_variants = meas->energy_cal_variants();
        if( !energy_cal_variants.empty() )
        {
          meas->set_uuid( "" );
          meas->keep_energy_cal_variants( energy_cal_variants );
        }
      }//if( a Symetrica detector )
      
      // Trigger a refresh of row info and selected rows in File Manager
      m_fileModel->removeRows( index.row(), 1 );
      header->setMeasurmentInfo( meas );
      m_fileModel->addRow( header );
      index = m_fileModel->index( header );
      break;
    }//case RawOnly or DerivedOnly
  }//switch( tokeep )
  
  
  displayFile( index.row(), meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck,
              furtherChecks );
}//void selectDerivedDataChoice(...)



void SpecMeasManager::selectVirtualDetectorChoice( const std::set<std::string> to_hide,
                         const bool remove_data,
                         std::shared_ptr<SpectraFileHeader> header,
                         std::shared_ptr<SpecMeas> meas,
                         const SpecUtils::SpectrumType type,
                         const bool checkIfPreviouslyOpened,
                         const bool doPreviousEnergyRangeCheck )
{
  WModelIndex index = m_fileModel->index( header );
  
  if( !index.isValid() || !meas )
  {
    passMessage( "Aborting loading of file after selecting virtual detector type to keep - "
                "the file is no longer available in memory. please report "
                "this bug to interspec@sandia.gov", WarningWidget::WarningMsgHigh );
    return;
  }//if( !index.isValid() )
  
  // We either remove the unwanted detectors data, or for the foreground we can keep all the data,
  //  and just not display the unwanted detectors, so the user can change their mind with the
  //  "View" -> "Detectors" menu (only the foreground has its own choice of detectors).
  const bool display_choice_only = (!remove_data && (type == SpecUtils::SpectrumType::Foreground));
  
  if( !to_hide.empty() && !display_choice_only )
  {
    meas->remove_detectors_data( to_hide );
    
    // Trigger a refresh of row info and selected rows in File Manager
    m_fileModel->removeRows( index.row(), 1 );
    header->setMeasurmentInfo( meas );
    m_fileModel->addRow( header );
    index = m_fileModel->index( header );
  }//if( !to_hide.empty() && !display_choice_only )
  
  const VariantChecksToDo furtherChecks = VariantChecksToDo::None;
  
  displayFile( index.row(), meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck,
              furtherChecks );
  
  // Note: we set the displayed detectors even if `to_hide` is empty, since detectors that are sums
  //  of others arent displayed by default (see InterSpec::updateGuiForPrimarySpecChange).
  if( display_choice_only && (m_viewer->measurment(type) == meas) )
  {
    vector<string> to_display;
    for( const string &name : meas->detector_names() )
    {
      if( !to_hide.count(name) )
        to_display.push_back( name );
    }
    
    try
    {
      m_viewer->setDetectorsToDisplay( to_display );
    }catch( std::exception &e )
    {
      cerr << "SpecMeasManager::selectVirtualDetectorChoice: failed to set detectors to display: "
           << e.what() << endl;
    }
  }//if( set which detectors to display )
}//void selectVirtualDetectorChoice(...)


bool SpecMeasManager::checkForAndPromptUserForDisplayOptions( std::shared_ptr<SpectraFileHeader> header,
                                            std::shared_ptr<SpecMeas> meas,
                                            const SpecUtils::SpectrumType type,
                                            const bool checkIfPreviouslyOpened,
                                            const bool doPreviousEnergyRangeCheck,
                                            VariantChecksToDo viewingChecks )
{
  if( !header || !meas )
    throw runtime_error( "SpecMeasManager::checkForAndPromptUserForDisplayOptions(): Invalid input" );
  
  if( viewingChecks == VariantChecksToDo::None )
    return false;
  
  // We will first deal with "Derived Data" being present, then "Multiple Energy Calibrations",
  //  and then finally "Multiple Virtual Detectors"
  
  
  bool derivedData = false, energyCal = false;
  if( viewingChecks == VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets )
    derivedData = (SpecMeas::contains_derived_sample_data( *meas ) && meas->contains_non_derived_data());
  
  set<string> cals;
  
  if( !derivedData )
  {
    cals = meas->energy_cal_variants();
    energyCal = (cals.size() > 1);
  }
  
  if( (!derivedData && !energyCal && (viewingChecks == VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets))
     || (!energyCal && (viewingChecks == VariantChecksToDo::MultiEnergyCalsAndMultiVirtualDets))
     || (viewingChecks == VariantChecksToDo::MultiVirtualDets) )
  {
    const vector<string> &gamma_dets = meas->gamma_detector_names();
    
    // Detectors that SpecUtils found to be sums of other detectors (e.g., RSI "VD3" = VD1 + VD2)
    const map<string,string> summed_dets = SpecMeas::summed_detectors( *meas );
    
    vector<string> virtual_detectors;
    for( const string &name : gamma_dets )
    {
      if( SpecUtils::istarts_with( name, "VD" ) )
        virtual_detectors.push_back( name );
    }
    
    if( !summed_dets.empty() || (virtual_detectors.size() > 1) )
    {
      SimpleDialog *dialog = nullptr;
      
      // Adds a button that uses all detectors, except `to_hide`
      auto add_button = [this, &dialog, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](
                            string btn_txt, const set<string> &to_hide, const bool remove_data,
                            size_t max_txt_size, const WidgetUtils::ButtonRole role ){
        if( btn_txt.size() > max_txt_size )
        {
          SpecUtils::utf8_limit_str_size( btn_txt, max_txt_size - 1 );
          btn_txt += "...";
        }
        btn_txt = Wt::Utils::htmlEncode( btn_txt );
          
        WPushButton *button = dialog->addButton( btn_txt, role );
        button->clicked().connect( this, [this, to_hide, remove_data, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
          selectVirtualDetectorChoice( to_hide, remove_data, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
        } );
      };//add_button
      
      const WidgetUtils::ButtonRole neutral = WidgetUtils::ButtonRole::Neutral;
      
      if( !summed_dets.empty() )
      {
        // Some detectors are sums of others, so using all of them would double-count; we'll offer
        //  the individual detectors (the default), the sums (in place of their parts), or
        //  everything.  We only display the choice (keeping all data), so the user can change it in
        //  the "View" -> "Detectors" menu, which also defaults to not displaying the sums.
        map<string,set<string>> sum_parts;
        for( const pair<const string,string> &det_parts : summed_dets )
        {
          vector<string> parts;
          SpecUtils::split( parts, det_parts.second, "+" );
          for( string &part : parts )
            SpecUtils::trim( part );
          sum_parts[det_parts.first].insert( begin(parts), end(parts) );
        }//for( loop over summed detectors )
        
        // For "Sums" we hide the parts of the sums, as well as sums that are part of a larger sum
        //  (e.g., VD1 = VD3 + VD4, when there is also VD0 = VD2 + VD3 + VD4).
        set<string> sums, sum_choice_hide;
        for( const pair<const string,set<string>> &sum_and_parts : sum_parts )
        {
          sums.insert( sum_and_parts.first );
          sum_choice_hide.insert( begin(sum_and_parts.second), end(sum_and_parts.second) );
          
          for( const pair<const string,set<string>> &other : sum_parts )
          {
            if( (other.first != sum_and_parts.first)
               && (other.second.size() > sum_and_parts.second.size())
               && std::includes( begin(other.second), end(other.second),
                                 begin(sum_and_parts.second), end(sum_and_parts.second) ) )
            {
              sum_choice_hide.insert( sum_and_parts.first );
            }
          }//for( loop over other sums )
        }//for( loop over sums )
        
        string sums_txt;
        size_t nlisted = 0;
        for( const pair<const string,string> &det_parts : summed_dets )
        {
          if( ++nlisted > 5 )
          {
            sums_txt += "<div>...</div>";
            break;
          }
          sums_txt += "<div style=\"margin-left: 15px;\">" + Wt::Utils::htmlEncode( det_parts.first ) + " = "
                      + Wt::Utils::htmlEncode( det_parts.second.empty() ? string("?") : det_parts.second ) + "</div>";
        }//for( loop over summed detectors )
        
        dialog = SimpleDialog::make( WString::tr("smm-det-sums-title"),
                                     WString::tr("smm-det-sums-msg").arg( sums_txt ) );
        
        add_button( WString::tr("smm-det-sums-individual-btn").toUTF8(), sums, false, 32, WidgetUtils::ButtonRole::Affirm );
        add_button( WString::tr("smm-det-sums-sums-btn").toUTF8(), sum_choice_hide, false, 32, neutral );
        add_button( WString::tr("smm-vd-all-btn").toUTF8(), set<string>{}, false, 32, neutral );
        
        return true;
      }//if( !summed_dets.empty() )
      
      WString msgtxt = WString::tr("smm-vd-load-msg");
      if( virtual_detectors.size() > 5 )
        msgtxt.arg( WString::tr("smm-vd-gt-5dets").arg( static_cast<int>(virtual_detectors.size()) ) );
      else
        msgtxt.arg( "" );
      
      dialog = SimpleDialog::make( WString::tr("smm-vd-load-title"), msgtxt );
      
      // Returns the virtual detectors not in `tokeep`
      const auto vds_except = [&virtual_detectors]( const set<string> &tokeep ) -> set<string> {
        set<string> to_hide;
        for( const string &name : virtual_detectors )
        {
          if( !tokeep.count(name) )
            to_hide.insert( name );
        }
        return to_hide;
      };//vds_except
      
      add_button( WString::tr("smm-vd-all-btn").toUTF8(), set<string>{}, true, 6, neutral );
      
      for( size_t i = 0; (i < 5) && (i < virtual_detectors.size()); ++i )
      {
        add_button( virtual_detectors[i], vds_except({virtual_detectors[i]}), true, 6, neutral );
      }//for( size_t i = 0; (i < 5) && (i < virtual_detectors.size()); ++i )
      
      // If three detectors, let them choose any 1, any 2, or all
      if( virtual_detectors.size() == 3 )
      {
        string btn_txt = virtual_detectors[0] + "+" + virtual_detectors[1];
        add_button( btn_txt, vds_except({virtual_detectors[0], virtual_detectors[1]}), true, 9, neutral );
        
        btn_txt = virtual_detectors[1] + "+" + virtual_detectors[2];
        add_button( btn_txt, vds_except({virtual_detectors[1], virtual_detectors[2]}), true, 9, neutral );
      }//if( virtual_detectors.size() <= 3 )
      
      return true;
    }//if( !summed_dets.empty() || (virtual_detectors.size() > 1) )
  }//if( viewingChecks == VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets )
  
  
  if( !derivedData && !energyCal )
    return false;

  
  if( derivedData )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr("smm-derived-window-title"),
                                            WString::tr("smm-derived-window-txt") );
    WPushButton *button = dialog->addButton( WString::tr("smm-derived-all"), WidgetUtils::ButtonRole::Affirm );
    
    button->clicked().connect( this, [this, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
      selectDerivedDataChoice( DerivedDataToKeep::All, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
    } );

    button = dialog->addButton( WString::tr("smm-derived-raw"), WidgetUtils::ButtonRole::Neutral );
    button->clicked().connect( this, [this, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
      selectDerivedDataChoice( DerivedDataToKeep::RawOnly, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
    } );

    button = dialog->addButton( WString::tr("smm-derived-derived"), WidgetUtils::ButtonRole::Neutral );
    button->clicked().connect( this, [this, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
      selectDerivedDataChoice( DerivedDataToKeep::DerivedOnly, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
    } );
    
    return true;
  }//if( derivedData )

  // Everything past here is for selecting energy binning - lets check to make sure we are supposed
  //  to check for this
  if( viewingChecks == VariantChecksToDo::MultiVirtualDets )
  {
    return false;
  }
  
  const char *title_key = "smm-multiple-binnings-window-title";
  const char *msgtxt_key = "smm-multiple-binnings-window-txt";
  
  if( cals.size() > 3 )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr(title_key) );
    
    int ncolwide = (derivedData ? 3 : static_cast<int>(cals.size() + 1));
    if( ncolwide > 4 )
      ncolwide = 4;
  
    WTable *table = dialog->contents()->addNew<WTable>();

    WTableCell *cell = table->elementAt( 0, 0 );
    cell->addNew<WText>( WString::tr(msgtxt_key), TextFormat::XHTML );
    cell->setColumnSpan( ncolwide );

    cell = table->elementAt( 1, 0 );
    WPushButton *button = cell->addNew<WPushButton>( WString::tr("smm-multiple-binnings-keep-all-btn") );
    button->setWidth( WLength(95.0,WLength::Unit::Percentage) );
  
    button->clicked().connect( dialog, [dialog](){ dialog->reject(); } );
    button->clicked().connect( this, [this, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
      selectEnergyBinning( string("Keep All"), header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
    } );

    int calnum = 1;
    for( set<string>::const_iterator iter = cals.begin(); iter != cals.end(); ++iter, ++calnum )
    {
      const int row = 1 + (calnum / ncolwide);
      const int col = (calnum % ncolwide);

      //Make sure the calbration ID isnt too long
      string label = *iter;
      SpecUtils::utf8_limit_str_size( label, 15 );

      cell = table->elementAt( row, col );
      button = cell->addNew<WPushButton>( label );
      button->setWidth( WLength(95.0,WLength::Unit::Percentage) );

      button->clicked().connect( dialog, [dialog](){ dialog->reject(); } );
      //Note, using *iter instead of label below.
      const string cal_name = *iter;
      button->clicked().connect( this, [this, cal_name, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
        selectEnergyBinning( cal_name, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
      } );
    }//for( loop over calibrations )
  }else  //if( cals.size() > 3 )
  {
    SimpleDialog *dialog = SimpleDialog::make( WString::tr(title_key) );

    WText *msg = dialog->contents()->addNew<WText>( WString::tr(msgtxt_key), TextFormat::XHTML );
    msg->addStyleClass( "content" );

    WPushButton *button = dialog->addButton( WString::tr("smm-multiple-binnings-keep-all-btn"), WidgetUtils::ButtonRole::Affirm );
    button->clicked().connect( this, [this, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
      selectEnergyBinning( string("Keep All"), header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
    } );

    for( set<string>::const_iterator iter = cals.begin(); iter != cals.end(); ++iter )
    {
      //Make sure the calbration ID isnt too long
      string label = *iter;
      SpecUtils::utf8_limit_str_size( label, 15 );

      button = dialog->addButton( label, WidgetUtils::ButtonRole::Neutral );
      const string cal_name = *iter;
      button->clicked().connect( this, [this, cal_name, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck](){
        selectEnergyBinning( cal_name, header, meas, type, checkIfPreviouslyOpened, doPreviousEnergyRangeCheck );
      } );
    }//for( loop over calibrations )
  }// if( cals.size() > 3 ) / else
  
  
  return true;
}//checkForAndPromptUserForDisplayOptions(...)



void SpecMeasManager::displayFile( int row,
                                   std::shared_ptr<SpecMeas> measement_ptr,
                                   const SpecUtils::SpectrumType type,
                                   bool checkIfPreviouslyOpened,
                                   const bool doPreviousEnergyRangeCheck,
                                   const SpecMeasManager::VariantChecksToDo viewingChecks )
{
  std::shared_ptr<SpecMeas> old_meas = m_viewer->measurment( type );
  std::shared_ptr<SpecMeas> old_back;
  std::shared_ptr<const SpecUtils::Measurement> old_back_spec;
  if( type == SpecUtils::SpectrumType::Foreground )
  {
    old_back = m_viewer->measurment( SpecUtils::SpectrumType::Background );
    old_back_spec = m_viewer->displayedHistogram( SpecUtils::SpectrumType::Background );
  }
  
#if( USE_DB_TO_STORE_SPECTRA )
  const bool storeInDb
      = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", m_viewer );
#endif
  
  
  if( row < 0 && !measement_ptr )
  {
    WFlags<InterSpec::SetSpectrumOptions> options;
    options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
    options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
    
    m_viewer->setSpectrum( measement_ptr, std::set<int>(), type, options );

    if( old_meas.use_count() == 1 )
      serializeToTempFile( old_meas );
    
    return;
  }//if( we specifically wanted to unload the file )

  std::shared_ptr<SpectraFileHeader> header;
  header = m_fileModel->fileHeader( row );

  if( !header || (header->measurementIfInMemory() != measement_ptr) )
  {
    const char *msg = "SpecMeasManager::displayFile(...): you must "
                      "pass in the SpectraFileModel row corresponding to the "
                      "MeasurmentInfo object you pass in";
    cerr << msg << endl;
    throw std::runtime_error( msg );
  }//if( test_meas_ptr != measement_ptr )

  WModelIndex index = m_fileModel->index( row, 0, WModelIndex() );
  
  // Set to None if we switch to a copy of the file that is already open, since that copy has
  //  already been through these checks (and its variants are what the user chose to keep).
  VariantChecksToDo checksToDo = viewingChecks;
  
  if( checkIfPreviouslyOpened && wApp )
  {
    // The entry may have to be read again from the database, e.g., after the file could not be stored
    const auto stored_unmodified = [this]( const Dbo::ptr<UserFileInDb> &entry ) -> bool {
      try
      {
        DataBaseUtils::DbTransaction transaction( *m_sql );
        const bool modified = entry->userHasModified;
        transaction.commit();
        return !modified;
      }catch( std::exception &e )
      {
        cerr << "SpecMeasManager::displayFile: failed to read database entry: " << e.what() << endl;
      }
      return false;
    };//stored_unmodified lambda
    
    //Lets check to see if the user has loaded this same spectrum in this same
    //  session, but hasnt made any changes - if so we'll switch to this
    //  SpectraFileHeader, and essentially delete the passed in
    //  measement_ptr, since if checkIfPreviouslyOpened is true, then its
    //  the case the file was just loaded, and hasnt been used previously.
    for( int testrow = 0; testrow < m_fileModel->rowCount(); ++testrow )
    {
      std::shared_ptr<SpectraFileHeader> oldheader
                                          = m_fileModel->fileHeader( testrow );
      if( oldheader && (oldheader != header)
          && !header->m_uuid.empty()
          && (oldheader->m_uuid == header->m_uuid)
          && oldheader->m_fileDbEntry
          && stored_unmodified( oldheader->m_fileDbEntry ) )
      {
        // If the old copy cant be read back (e.g., from its temporary file), we'll just use the
        //  just-opened copy.
        std::shared_ptr<SpecMeas> oldmeas;
        try
        {
          oldmeas = oldheader->parseFile();
        }catch( std::exception &e )
        {
          cerr << "SpecMeasManager::displayFile: failed to read previously opened copy: "
               << e.what() << endl;
        }
        
        if( !oldmeas )
          continue;
        
        cerr << "We found a copy of this file in memmorry that hasnt been "
             << "modified, switching to that" << endl;
        // The just-opened copy hasnt been displayed, so we can just drop it, and from here on
        //  use the old header, and its SpecMeas, for everything (including any background
        //  loaded from the file below), so that whatever we display is in the model.
        removeFromSpectrumInfoCache( measement_ptr, false );
        m_fileModel->removeRows( row, 1 );
        header = oldheader;
        measement_ptr = oldmeas;
        index = m_fileModel->index( header );
        row = index.row();
        checkIfPreviouslyOpened = false;
        checksToDo = VariantChecksToDo::None;
        break;
      }
    }//for( int row = 0; row < m_model->rowCount(); ++row )
  }//if( header && checkIfPreviouslyOpened )
  
  
  if( checksToDo != VariantChecksToDo::None )
  {
    if( checkForAndPromptUserForDisplayOptions( header, measement_ptr,
                                type, checkIfPreviouslyOpened,
                                doPreviousEnergyRangeCheck, checksToDo ) )
    {
      return;
    }
  }//if( checkIfAppropriateForViewing )
  
  
  WModelIndexSet selected;
  selected.insert( index );
  const int nrow = m_fileModel->rowCount( index );
  for( int i = 0; i < nrow; ++i )
    selected.insert( index.child(i,0) );

  const size_t ncandiadate_samples = selected.size();

  //`background_sample_numbers` will only get filled if the a foreground or second-foreground
  // is desired.  Same with `back_start_time` - it is only used to check if this new background
  //  is closer to the foreground measurement start time, than `old_back`.
  std::set<int> background_sample_numbers;
  SpecUtils::time_point_t back_start_time{}, foreground_start_time{};

  // Number back/fore/instrinsic only filled out if not passthrough/search
  int numbackground = 0, numForeground = 0, numIntrinsic = 0;
  
  WarningWidget::WarningMsgLevel warningmsgLevel = WarningWidget::WarningMsgInfo;
  stringstream warningmsg;

  switch( type )
  {
    case SpecUtils::SpectrumType::Foreground:
    case SpecUtils::SpectrumType::SecondForeground:
    {
      const int nsamples = header->numSamples();
      const bool passthrough = header->passthrough();
      if( !passthrough && (nsamples > 1) )
      {
        int childrow = -1, backrow = -1, intrinsicrow = -1;
        for( size_t i = 0; i < header->m_samples.size(); ++i )
        {
          const SpectraHeader &spechead = header->m_samples[i];
          switch( spechead.spectra_type )
          {
            case SpecUtils::SourceType::IntrinsicActivity:
              //lets try to not show intrinsic activity by default
              ++numIntrinsic;
              intrinsicrow = static_cast<int>( i );
            break;
              
            case SpecUtils::SourceType::Foreground:
            {
              // Show the first foreground sample (in preference to an earlier Unknown one)
              if( !numForeground )
              {
                childrow = static_cast<int>( i );
                const vector<shared_ptr<const SpecUtils::Measurement>> fores
                                      = measement_ptr->sample_measurements(spechead.sample_number);
                assert( !fores.empty() );
                for( const shared_ptr<const SpecUtils::Measurement> &f : fores )
                  foreground_start_time = std::max( foreground_start_time, f->start_time() );
              }//if( first foreground sample )

              ++numForeground;
              break;
            }//case SpecUtils::SourceType::Foreground:

            case SpecUtils::SourceType::Background:
            {
              // We keep looping, so `numbackground` counts all background samples - one is only
              //  loaded along with the foreground if it is unambiguous.
              ++numbackground;
              backrow = static_cast<int>( i );

              if( old_back )
              {
                back_start_time = SpecUtils::time_point_t{};

                const vector<shared_ptr<const SpecUtils::Measurement>> backs
                                      = measement_ptr->sample_measurements(spechead.sample_number);
                assert( !backs.empty() );
                for( const shared_ptr<const SpecUtils::Measurement> &b : backs )
                  back_start_time = std::max( back_start_time, b->start_time() );
              }//if( numForeground )

              break;
            }//case SpecUtils::SourceType::Background:
            
            case SpecUtils::SourceType::Calibration:
              //do nothing
            break;
            
            case SpecUtils::SourceType::Unknown:
              if( childrow < 0 )
                childrow = static_cast<int>( i );
            break;
          }//switch( header->m_samples[i].spectra_type )
        }//for( size_t i = 0; i < header->m_samples.size(); ++i )
        
        if( (!numIntrinsic && !numForeground && !numbackground) || (childrow < 0) )
          childrow = 0;
        
        if( numIntrinsic )
        {
          warningmsg << WString::tr("smm-warn-has-intrinsic").toUTF8();
        }else
        {
          warningmsg << WString::tr("smm-warn-upload-mult-spec").arg(nsamples).toUTF8();
          
          if( numForeground )
            warningmsg << WString::tr("smm-warn-upload-mult-showing-fore").toUTF8();
          else if( childrow == 0 )
            warningmsg << WString::tr("smm-warn-upload-mult-showing-first").toUTF8();
          else
            warningmsg << WString::tr("smm-warn-upload-mult-showing-other")
                            .arg(header->m_samples[childrow].sample_number)
                            .toUTF8();
          
          if( m_viewer->toolTabsVisible() )
            warningmsg << WString::tr("smm-warn-upload-use-spec-manager").toUTF8();
          else
            warningmsg << WString::tr("smm-warn-upload-use-file-manager").toUTF8();
        }//if( decide how to customize the info message ) / else

        assert( (numbackground != 1) || ((childrow >= 0) && (childrow < static_cast<int>(header->m_samples.size()))) );
        
        //If we have an unambiguous background, and arent currently displaying a background
        //  from this detector, or the new background is closer to foreground measurement in time,
        //  lets load the unambiguous background.
        //The reason we dont want to be too aggressive about loading the included background is
        //  that a number of detector models will include a background spectrum from the detectors
        //  dedicated background acquisition (e.g., when detector was turned on, or a few days or
        //  weeks ago...), but these may not be as relevant to the measured foreground (usually
        //  people take a "foreground" measurement of the background, and just manually label this
        //  second file as a background measurement for the analyst to use).
        if( (type == SpecUtils::SpectrumType::Foreground)
           && (numbackground == 1)
           && (childrow != backrow)
           && (childrow >= 0) && (childrow < static_cast<int>(header->m_samples.size()))
           && (backrow >= 0) && (backrow < static_cast<int>(header->m_samples.size())) //These two conditions should always be true if first condition is true
           && (old_meas != measement_ptr) //I dont think this is actually a necessary check
           && ( !old_back
               || !old_back_spec
               || !measement_ptr
               || (measement_ptr->num_gamma_channels() != old_back->num_gamma_channels())
               || (measement_ptr->instrument_id() != old_back->instrument_id())
               || (SpecUtils::is_special(old_back_spec->start_time()) && !SpecUtils::is_special(back_start_time))
               || (!SpecUtils::is_special(back_start_time)
                   && !SpecUtils::is_special(foreground_start_time)
                   && (std::abs( (back_start_time - foreground_start_time).count() )
                       <= std::abs( (old_back_spec->start_time() - foreground_start_time).count() ) ) )
               )
           )
        {
          background_sample_numbers.insert( header->m_samples[backrow].sample_number );
        }
        
        selected.clear();
        selected.insert( index.child(childrow,0) );
      } // if( !passthrough && (nsamples > 1) )

      if( passthrough )
      {
        const bool hasDerived = measement_ptr ? SpecMeas::contains_derived_sample_data( *measement_ptr ) : false;
        const bool hasNonDerived = measement_ptr ? measement_ptr->contains_non_derived_data() : true;
        
        int nspectra_header = static_cast<int>( header->m_samples.size() );

        // A temporary check...
        if( nspectra_header != nsamples )
          cerr << "SpecMeasManager::finishQuickUpload..): nspectra_header != nsamples ("
               << nspectra_header << " != " << nsamples << ")" << endl;
        nspectra_header = min( nspectra_header, nsamples );


        int ncalibration = 0;

        // Remove background and calibration
        for( int sample = 0; sample < nspectra_header; ++sample )
        {
          const SpectraHeader &spectra = header->m_samples[sample];
          const bool back = (spectra.spectra_type == SpecUtils::SourceType::Background);
          const bool calib = (spectra.spectra_type == SpecUtils::SourceType::Calibration);
          const bool unWantedDerived = (hasDerived && hasNonDerived && spectra.is_derived_data);

          ncalibration += calib;

          if( back && (type != SpecUtils::SpectrumType::SecondForeground) && !unWantedDerived )
            background_sample_numbers.insert( spectra.sample_number );

          if( back || calib || unWantedDerived )
            selected.erase( index.child(sample,0) );
        }//for( int sample = 0; sample < nsamples; ++sample )

        if( ncalibration > 0 )
        {
          selected.erase( index );

          warningmsgLevel = max( WarningWidget::WarningMsgInfo, warningmsgLevel );
          warningmsg << WString::tr("smm-multi-cal-present")
            .arg( ncalibration )
            .arg( WString::tr( (ncalibration == 1) ? "smm-multi-cal-it" : "smm-multi-cal-they" ) )
            .toUTF8();
        } // if( ncalibration > 0 )
      }// if( passthrough )

      break;
    } // case SpecUtils::SpectrumType::Foreground: case SpecUtils::SpectrumType::SecondForeground:

    case SpecUtils::SpectrumType::Background:
    {
      const int nspectra_header = static_cast<int>( header->m_samples.size() );

      if( nspectra_header > 1 )
      {
        // If the file being loaded as the background is a *different* file from the
        //  currently displayed foreground, prefer this file's Foreground record.  A common
        //  workflow is to take a representative background as a foreground-style measurement
        //  in its own file - in that file the tagged "Background" record is often an
        //  irrelevant factory/internal background while the "Foreground" record is the
        //  measurement the user actually wants treated as background.  If the file being
        //  loaded is the same file as the current foreground, keep the original behavior
        //  of preferring the file's Background record.
        const std::shared_ptr<SpecMeas> fore_meas
                            = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
        const bool different_file = ( !fore_meas || (fore_meas != measement_ptr) );

        int foreRow = -1, backRow = -1, unknownRow = -1;
        for( int sample = 0; sample < nspectra_header; ++sample )
        {
          const SpectraHeader &spectra = header->m_samples[sample];
          switch( spectra.spectra_type )
          {
            case SpecUtils::SourceType::Foreground:
              if( foreRow < 0 )
                foreRow = sample;
              break;

            case SpecUtils::SourceType::Background:
              if( backRow < 0 )
                backRow = sample;
              break;

            case SpecUtils::SourceType::Unknown:
              if( unknownRow < 0 )
                unknownRow = sample;
              break;

            case SpecUtils::SourceType::IntrinsicActivity:
            case SpecUtils::SourceType::Calibration:
              // never auto-pick these for the background slot
              break;
          }//switch( spectra.spectra_type )
        }//for( int sample = 0; sample < nspectra_header; ++sample )

        // Pick the record:
        //  Same file as foreground (unchanged):  Background -> (fallback to first sample)
        //  Different file (new):                 Foreground -> Unknown -> Background
        //                                        -> (fallback to first sample)
        int chosenRow = -1;
        const char *warning_key = nullptr;

        if( different_file )
        {
          if( foreRow >= 0 )
          {
            chosenRow = foreRow;
            warning_key = "smm-multi-spectra-using-fore-as-back";
          }else if( unknownRow >= 0 )
          {
            chosenRow = unknownRow;
            warning_key = "smm-multi-spectra-using-first";
          }else if( backRow >= 0 )
          {
            chosenRow = backRow;
            warning_key = "smm-multi-spectra-using-back";
          }
        }else if( backRow >= 0 )
        {
          chosenRow = backRow;
          warning_key = "smm-multi-spectra-using-back";
        }//if( different_file ) / else

        if( chosenRow >= 0 )
        {
          warningmsgLevel = max( WarningWidget::WarningMsgLow, warningmsgLevel );
          WString msg = WString::tr( warning_key );
          if( strcmp( warning_key, "smm-multi-spectra-using-first" ) == 0 )
            msg.arg( nspectra_header );
          warningmsg << msg.toUTF8();
          selected.clear();
          selected.insert( index.child(chosenRow,0) );
        }else
        {
          warningmsgLevel = max( WarningWidget::WarningMsgHigh, warningmsgLevel );
          warningmsg << WString::tr("smm-multi-spectra-using-first").arg(nspectra_header).toUTF8();
          selected.clear();
          selected.insert( index.child(0,0) );
        }//if( chosenRow >= 0 ) / else
      } // if( nspectra_header > 1 )
      break;
    } // case SpecUtils::SpectrumType::Background:
  } // switch( type )

  //Check if we removed any check or background samples, if so do not include
  //  the file "index" in the selected samples
  if( ncandiadate_samples != selected.size() )
    selected.erase( index );
  
  if( measement_ptr
     && (type == SpecUtils::SpectrumType::Foreground
         || type ==SpecUtils::SpectrumType::SecondForeground)
     && selected.empty() )
  {
    // I think this can happen if its passthrough/search data that are all marked background
    //  We'll just find the first spectrum.
    const int nspectra_header = static_cast<int>( header->m_samples.size() );
    for( int sample = 0; selected.empty() && (sample < nspectra_header); ++sample )
    {
      const SpectraHeader &spectra = header->m_samples[sample];
      
      //Note: we actually are just taking the first sample with non-zero gamma counts, which may
      //      not be a spectrum.  WE could improve this...
      if( spectra.gamma_counts_ > FLT_EPSILON )
        selected.insert( index.child(sample,0) );
    }//for( loop over to find a spectrum, any spectrum )
    
    background_sample_numbers.clear();
  }//if( selected.empty() )
  
  // Show what we're loading as selected in the Spectrum Manager (only for the user; nothing below
  //  depends on the tables selection).
  if( m_treeView )
    m_treeView->setSelectedIndexes( selected );

  if( warningmsg.str().size() )
    passMessage( warningmsg.str(), warningmsgLevel );
  
  const set<int> sample_numbers = samplesForIndexes( selected )[header];
  
  WFlags<InterSpec::SetSpectrumOptions> options;
  if( doPreviousEnergyRangeCheck )
  {
    options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
    options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
  }
  
  m_viewer->setSpectrum( measement_ptr, sample_numbers, type, options );
  addToTempSpectrumInfoCache( measement_ptr );
  selectionChanged(); // update buttons

//if 'old_meas' is the last reference to the SpecMeas object, lets go ahead
//  and try to save it to disk for later access
//    typedef std::deque< std::shared_ptr<const SpecMeas> > queue_type;
//    const queue_type::iterator pos = std::find( m_tempSpectrumInfoCache.begin(),
//                                               m_tempSpectrumInfoCache.end(),
//                                               old_meas );
//    if( pos == m_tempSpectrumInfoCache.end() )
//      serializeToTempFile( old_meas );
  
  if( old_meas.use_count() == 1 )
    serializeToTempFile( old_meas );

//#if( USE_DB_TO_STORE_SPECTRA )
//  if( storeInDb )
//    saveToDatabase( old_meas );
//#endif

  if( background_sample_numbers.size() )
  {
    WFlags<InterSpec::SetSpectrumOptions> options;
    if( doPreviousEnergyRangeCheck )
    {
      options |= InterSpec::SetSpectrumOptions::CheckToPreservePreviousEnergyCal;
      options |= InterSpec::SetSpectrumOptions::CheckForRiidResults;
      options |= InterSpec::SetSpectrumOptions::SkipParseWarnings;
#if( USE_REMOTE_RID )
      options |= InterSpec::SetSpectrumOptions::SkipExternalRid;
#endif
    }
    
    m_viewer->setSpectrum( measement_ptr, background_sample_numbers,
                           SpecUtils::SpectrumType::Background, options );
    if( old_back && (old_meas != measement_ptr) )
    {
      passMessage( WString::tr("smm-changed-background"), WarningWidget::WarningMsgInfo );
    }
  }else if( old_back && numbackground && (old_meas != measement_ptr) )
  {
    passMessage( WString::tr("smm-didnt-changed-background"), WarningWidget::WarningMsgInfo );
  }//if( backgroundIndexs.size() ) / else-if
  
#if( USE_DB_TO_STORE_SPECTRA )
  WApplication *app = wApp;
  if( checkIfPreviouslyOpened && !!header && app )
  {
    // Capture the destruction sentinels by value, so they can be checked after `this` is gone.
    const std::string sessionId = app->sessionId();
    AppUtils::post_to_session( sessionId, [this, sessionId, header, type,
                                           mutex = m_destructMutex, destructed = m_destructed](){
      {// This runs in the session, so `this` cant be destructed after this check
        std::lock_guard<std::mutex> lock( *mutex );
        if( *destructed )
          return;
      }
      this->checkIfPreviouslyOpened( sessionId, header, type, mutex, destructed );
    } );
  }//if( checkIfPreviouslyOpened )
#endif //#if( USE_DB_TO_STORE_SPECTRA )
}//void displayFile(...)


void SpecMeasManager::setDisplayedToSelected()
{
  throw runtime_error( "void SpecMeasManager::setDisplayedToSelected() Not implemented" );
}//void SpecMeasManager::setDisplayedToSelected()



void SpecMeasManager::removeFile( const std::shared_ptr<SpectraFileHeader> &header,
                                  const bool undisplay )
{
  const WModelIndex index = m_fileModel->index( header );
  if( !index.isValid() )
    return;

#if( USE_DB_TO_STORE_SPECTRA )
  // If the file is part of a saved state, "Store"-ing that state now drops it.
  m_viewer->stateFileRemoved( header );
#endif

  const std::shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
  if( meas )
  {
    if( undisplay )
    {
      for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground,
                                                  SpecUtils::SpectrumType::Background,
                                                  SpecUtils::SpectrumType::SecondForeground } )
      {
        if( meas == m_viewer->measurment(type) )
          unDisplay( type );
      }
    }//if( undisplay )

    removeFromSpectrumInfoCache( meas, false );
  }//if( meas )

  // So the SpecMeas wont be written to a temporary file, if/when it is destructed
  header->dontSaveWhenDeleted();

  // Undisplaying above may have changed things, so we'll get the row again
  const WModelIndex current_index = m_fileModel->index( header );
  if( current_index.isValid() )
    m_fileModel->removeRows( current_index.row(), 1 );
}//void removeFile(...)


void SpecMeasManager::displayInPlaceOf( const std::shared_ptr<SpecMeas> &replaced,
                                        const std::shared_ptr<SpecMeas> &replacement )
{
  if( !replaced || !replacement || (replaced == replacement) )
    return;

  WFlags<InterSpec::SetSpectrumOptions> options;
  options |= InterSpec::SetSpectrumOptions::SkipParseWarnings;
#if( USE_REMOTE_RID )
  options |= InterSpec::SetSpectrumOptions::SkipExternalRid;
#endif

  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Foreground,
                                              SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    if( m_viewer->measurment(type) != replaced )
      continue;

    set<int> samples = m_viewer->displayedSamples( type );
    const set<int> &available = replacement->sample_numbers();
    const bool haveAllSamples = std::all_of( begin(samples), end(samples),
                                    [&available]( const int sample ){ return (available.count( sample ) > 0); } );
    if( !haveAllSamples )
      samples.clear();

    m_viewer->setSpectrum( replacement, samples, type, options );
  }//for( loop over spectrum types )
}//void displayInPlaceOf(...)


void SpecMeasManager::removeSpecMeas( std::shared_ptr<const SpecMeas> meas, const bool undisplay )
{
  if( !meas )
    return;

  const WModelIndex index = m_fileModel->index( meas );
  if( index.isValid() )
    removeFile( m_fileModel->fileHeader( index.row() ), undisplay );
}//void removeSpecMeas( std::shared_ptr<const SpecMeas> meas )


#if( USE_DB_TO_STORE_SPECTRA )
// Used to unassign and unload spectrums just deleted from the Spectrum Manager
void SpecMeasManager::removeSpecMeas(Dbo::ptr<UserFileInDb> remove )
{
  // Collect the matching files first, since removing them changes the rows
  vector<shared_ptr<SpectraFileHeader>> to_remove;
  for( int row = 0; row < m_fileModel->rowCount(); ++row )
  {
    const shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( row );
    if( header && (header->dbEntry() == remove) )
      to_remove.push_back( header );
  }//for( int row = 0 row < m_fileModel->rowCount(); ++row )
  
  for( const shared_ptr<SpectraFileHeader> &header : to_remove )
    removeFile( header, true );
} // void SpecMeasManager::removeSpecMeas( Dbo::ptr<UserFileInDb> remove )
#endif //#if( USE_DB_TO_STORE_SPECTRA )


void SpecMeasManager::removeSelected()
{
  // Only files whose file-row is selected are removed (the "Unload" button is only shown then)
  const vector<shared_ptr<SpectraFileHeader>> selectedHeaders = getSelectedFiles();
  if( selectedHeaders.empty() )
    return;

  if( m_treeView )
    m_treeView->setSelectedIndexes( WModelIndexSet() );

  for( const shared_ptr<SpectraFileHeader> &header : selectedHeaders )
    removeFile( header, true );

  selectionChanged(); // update buttons
} // void SpecMeasManager::removeSelected()


void SpecMeasManager::removeAllFiles()
{
  for( int row = 0; row < m_fileModel->rowCount(); ++row )
  {
    std::shared_ptr<SpectraFileHeader>  h = m_fileModel->fileHeader( row );
    std::shared_ptr<SpecMeas> meas = h->measurementIfInMemory();
    removeFromSpectrumInfoCache( meas, false );
  }//for( int row = 0 row < m_fileModel->rowCount(); ++row )
  
  m_fileModel->removeRows( 0, m_fileModel->rowCount() );
}//void removeAllFiles()


std::shared_ptr<SpecMeas> SpecMeasManager::selectedToSpecMeas() const
{
  const WModelIndexSet selected = m_treeView ? m_treeView->selectedIndexes() : WModelIndexSet();

  if( selected.empty() )
    throw runtime_error( "No files or samples are selected" );

  // First we will go through and figure out which sample numbers we want from each selected file.
  //
  // Note that currently the Spectrum Manager only shows records at the "sample" level, and
  //  not the {sample,detector} level.
  map<std::shared_ptr<const SpecMeas>,set<int>> files_involved;
  for( const pair<const shared_ptr<SpectraFileHeader>,set<int>> &header_samples : samplesForIndexes( selected ) )
  {
    const shared_ptr<SpectraFileHeader> &header = header_samples.first;
    const set<int> &samples = header_samples.second;
    
    const shared_ptr<const SpecMeas> file = header->parseFile();
    if( !file )
    {
#if( PERFORM_DEVELOPER_CHECKS )
      const string msg = "Failed to parse file '" + header->displayName().toUTF8() + "'";
      log_developer_error( __func__, msg.c_str() );
#endif
      continue;
    }//if( !file )
    
    if( !samples.empty() )
      files_involved[file] = samples;
  }//for( loop over selected files )
  
  if( files_involved.empty() )
    throw runtime_error( "[logic error] Unable to determine contents to use." );
  
  // Make sure changes in the open analysis tools are in the foreground file, so they come along.
  if( m_viewer )
    m_viewer->syncToolStatesToForegroundSpecMeas();
  
  const string current_time = WDateTime::currentDateTime().toString("yyyyMMdd hh:mm:ss").toUTF8();
  
  // Check if we want samples from a single spectrum file, and if so, we'll clone that SpecMeas
  //  object, and just removed any un-wanted samples.  This helps to preserve all the detector
  //  information and stuff.
  if( files_involved.size() == 1 )
  {
    const shared_ptr<const SpecMeas> &parent_file = files_involved.begin()->first;
    const set<int> &samples_to_use = files_involved.begin()->second;
    assert( parent_file );
    
    shared_ptr<SpecMeas> newspec = make_shared<SpecMeas>();
    newspec->uniqueCopyContents( *parent_file );
    newspec->set_uuid( "" );
    // Note: `uniqueCopyContents` does not copy the database state connection, so the copy wont
    //  refer to the parent files states in the database.
    
    if( samples_to_use == parent_file->sample_numbers() )
      return newspec;
    
    vector<shared_ptr<const SpecUtils::Measurement>> meas_to_remove;
    for( const shared_ptr<const SpecUtils::Measurement> m : newspec->measurements() )
    {
      if( m && (samples_to_use.count( m->sample_number() ) == 0) )
        meas_to_remove.push_back( m );
    }
    
    for( const auto m : meas_to_remove )
      newspec->remove_measurement( m, false );
     
    unsigned int cleanup_flags = SpecUtils::SpecFile::CleanupAfterLoadFlags::StandardCleanup
                          | SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples;
    newspec->cleanup_after_load( cleanup_flags );
    
    if( !parent_file->filename().empty() )
      newspec->set_filename( "Subset " + current_time + " " + parent_file->filename() );
    
    // Removes peaks, tool states, etc. for sample numbers that werent all kept.
    newspec->cleanup_orphaned_info();
    newspec->displayedSpectrumChangedCallback( SpecUtils::SpectrumType::Foreground, newspec, {}, {} );
    
    return newspec;
  }//if( files_involved.size() == 1 )
  
  
  // If we are here, we are combining multiple file.
  //  We could probably to a little better preserving the detection system level "meta-info", but
  //  for the moment it isnt clear what the best thing to do is, in general.
  //  Peaks and tool states for sample numbers whose records are all kept, are preserved.
  shared_ptr<SpecMeas> newspec = make_shared<SpecMeas>();
  
  
  // We'll create a map from newly created Measurements, to newly created peaks for them; we will
  //  then set the peaks to the SpecMeas object after cleanup (because sample numbers may change
  //  after cleanup, and its sample numbers who peaks belong to)
  map<set<shared_ptr<SpecUtils::Measurement>>,
      shared_ptr<deque<shared_ptr<const PeakDef>>> > peaks_to_keep;
  
  // Similarly for tool states, most recently used first, for each tool.
  typedef pair<set<shared_ptr<SpecUtils::Measurement>>,SampleKeyedToolStates::DocPtr> MeasToToolState;
  const size_t num_tool_types = static_cast<size_t>( SpecMeas::ToolState::NumToolStates );
  array<vector<MeasToToolState>,num_tool_types> tool_states_to_keep;

  // For each tool: how many files have states, and the most recently used state of a file if it
  //  wasnt for samples that are all kept - samples without a state of their own inherit it.
  array<size_t,num_tool_types> num_files_with_states{};
  array<SampleKeyedToolStates::DocPtr,num_tool_types> inherited_state{};
  
  // We'll try to preserve some of the file-level meta information, if it makes sense.
  //  Although using set<string> like below will re-order things, which maybe isnt what we want.
  //  Note: meas->detectors_analysis() is currently not being saved.
  set<int> lane_numbers;
  set<SpecUtils::DetectorType> det_types;
  set<string> locations, inst_types, manufacturers, inst_models, inst_ids, remarks, warnings, insps;
  for( const auto specmeas_samples : files_involved )
  {
    const shared_ptr<const SpecMeas> &meas = specmeas_samples.first;
    const set<int> &samples = specmeas_samples.second;
  
    assert( meas );
    
    det_types.insert( meas->detector_type() );
    locations.insert( meas->measurement_location_name() );
    inst_types.insert( meas->instrument_type() );
    manufacturers.insert( meas->manufacturer() );
    inst_models.insert( meas->instrument_model() );
    inst_ids.insert( meas->instrument_id() );
    insps.insert( meas->inspection() );
    lane_numbers.insert( meas->lane_number() );
    
    const vector<string> &meas_remarks = meas->remarks();
    remarks.insert( begin(meas_remarks), end(meas_remarks) );
    
    const vector<string> &meas_warning = meas->parse_warnings();
    warnings.insert( begin(meas_warning), end(meas_warning) );
    
    
    map< shared_ptr<const SpecUtils::Measurement>, shared_ptr<SpecUtils::Measurement> > old_to_new_meas;
    for( const int sample : samples )
    {
      for( const string &det_name : meas->detector_names() )
      {
        const shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sample, det_name );
        
        if( m )
        {
          auto new_meas = make_shared<SpecUtils::Measurement>( *m );
          old_to_new_meas[m] = new_meas;
          newspec->add_measurement( new_meas,  false );
        }
      }//for( const string &det_name : meas->detector_names() )
    }//for( const int sample : samples )
    
    
    // The new Measurements for the given sample numbers of `meas`, or empty if not all of them were kept.
    const auto new_meas_for_samples = [&meas, &old_to_new_meas]( const set<int> &orig_samples )
                                                  -> set<shared_ptr<SpecUtils::Measurement>> {
      set<shared_ptr<SpecUtils::Measurement>> new_meas_set;
      for( const int sample : orig_samples )
      {
        for( const auto m : meas->sample_measurements(sample) )
        {
          const auto pos = old_to_new_meas.find( m );
          if( pos == end(old_to_new_meas) )
            return {};
          new_meas_set.insert( pos->second );
        }//for( const auto m : meas->sample_measurements(sample) )
      }//for( const int sample : orig_samples )
      return new_meas_set;
    };//new_meas_for_samples lambda
    
    // Tool states saved for sample numbers that are all kept.
    for( size_t type = 0; type < tool_states_to_keep.size(); ++type )
    {
      const vector<SampleKeyedToolStates::Entry> entries
                       = meas->toolStates( static_cast<SpecMeas::ToolState>(type) ).entries();
      for( size_t i = 0; i < entries.size(); ++i )
      {
        const SampleKeyedToolStates::Entry &entry = entries[i];
        const set<shared_ptr<SpecUtils::Measurement>> new_meas_set = new_meas_for_samples( entry.samples );
        const bool keep = (!entry.samples.empty() && !new_meas_set.empty());
        if( keep )
          tool_states_to_keep[type].emplace_back( new_meas_set, entry.doc );
        else if( i == 0 )
          inherited_state[type] = entry.doc;
      }//for( size_t i = 0; i < entries.size(); ++i )
      
      if( !entries.empty() )
        num_files_with_states[type] += 1;
    }//for( loop over tool types )
    
    for( const set<int> &peakssamples : meas->sampleNumsWithPeaks() )
    {
      shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = meas->peaks(peakssamples);
      if( !peaks || peaks->empty() )
        continue;
      
      const set<shared_ptr<SpecUtils::Measurement>> new_meas_set = new_meas_for_samples( peakssamples );
      if( new_meas_set.empty() )
        continue;
      
      
      // We will create completely new instances of all the old peaks
      auto new_peaks = make_shared< deque<shared_ptr<const PeakDef>> >();
      
      // However, PeakDef has a design flaw that shared continuums arent necessarily constant, and
      //  multiple peaks may share a continuum; so we also have to take a little care to clone those
      //  and keep the shared relationship (maybe this has been worked around in some/most places,
      //  but we'll play it safe and so a deep clone here)
      map<shared_ptr<const PeakContinuum>,std::shared_ptr<PeakContinuum>> old_cont_map;
      
      for( shared_ptr<const PeakDef> peak : *peaks )
      {
        assert( peak );
        if( !peak )
          continue;
        
        auto p = make_shared<PeakDef>(*peak);
        shared_ptr<const PeakContinuum> old_cont = peak->continuum();
        if( old_cont_map.count(old_cont) )
        {
          p->setContinuum( old_cont_map[old_cont] );
        }else
        {
          p->makeUniqueNewContinuum();
          old_cont_map[old_cont] = p->continuum();
        }
        
        new_peaks->push_back( p );
      }//for( shared_ptr<const PeakDef> peak : *peaks )
      
      peaks_to_keep[new_meas_set] = new_peaks;
    }//for( const set<int> &peakssamples : meas->sampleNumsWithPeaks() )
  }//for( const auto specmeas_samples : files_involved )
  
  
  if( det_types.size() == 1 )
    newspec->set_detector_type( *begin(det_types) );
  
  if( lane_numbers.size() == 1 )
    newspec->set_lane_number( *begin(lane_numbers) );
  
  newspec->set_remarks( vector<string>( begin(remarks), end(remarks) ) );
  
  newspec->set_parse_warnings( vector<string>( begin(warnings), end(warnings) ) );
  
  const auto strings_to_csv = []( const set<string> &input ) -> string {
    string answer;
    for( const string &val : input )
    {
      if( !val.empty() )
        answer += (answer.empty() ? "" : ", ") + val;
    }
    return answer;
  };//strings_to_csv

  newspec->set_uuid( "" );
  newspec->set_measurement_location_name( strings_to_csv(locations) );
  newspec->set_instrument_id( strings_to_csv(inst_ids) );
  newspec->set_instrument_model( strings_to_csv(inst_models) );
  newspec->set_manufacturer( strings_to_csv(manufacturers) );
  newspec->set_instrument_type( strings_to_csv(inst_types) );
  newspec->set_inspection( strings_to_csv(insps) );
  
  newspec->set_filename( "Combination-" + current_time );
  
  newspec->cleanup_after_load();
  
  for( auto meas_to_peaks : peaks_to_keep )
  {
    const set<shared_ptr<SpecUtils::Measurement>> &meass = meas_to_peaks.first;
    const shared_ptr<deque<shared_ptr<const PeakDef>>> peaks = meas_to_peaks.second;
    
    assert( !meass.empty() );
    assert( peaks && !peaks->empty() );
    if( meass.empty() || !peaks || peaks->empty() ) // Shouldnt ever evaluate to tru, but Jic
    {
#if( PERFORM_DEVELOPER_CHECKS )
      log_developer_error( __func__, "Got an empty set of peaks for new measuremnt..." );
#endif
      continue;
    }
    
    set<int> sample_nums;
    for( auto m : meass )
    {
      assert( m );
      if( m )
        sample_nums.insert( m->sample_number() );
    }
    
    assert( !sample_nums.empty() );
    if( sample_nums.size() )
      newspec->setPeaks( *peaks, sample_nums );
  }//for( auto meas_to_peaks : peaks_to_keep )
  
  // Set the tool states least-recently used first, so the most recently used ends up first.
  for( size_t type = 0; type < tool_states_to_keep.size(); ++type )
  {
    SampleKeyedToolStates states;
    const vector<MeasToToolState> &to_keep = tool_states_to_keep[type];
    for( auto iter = to_keep.rbegin(); iter != to_keep.rend(); ++iter )
    {
      set<int> sample_nums;
      for( const shared_ptr<SpecUtils::Measurement> &m : iter->first )
        sample_nums.insert( m->sample_number() );
      states.set( sample_nums, iter->second );
    }//for( loop over states to keep )
    
    // If only one of the files had states, its samples without a state of their own still inherit
    //  its most recently used state.  (With several files, there is no "most recently used".)
    if( (num_files_with_states[type] == 1) && inherited_state[type] )
      states.set( set<int>{}, inherited_state[type] );
    
    if( !states.empty() )
      newspec->setToolStates( static_cast<SpecMeas::ToolState>(type), states );
  }//for( loop over tool types )
  
  return newspec;
}//std::shared_ptr<SpecMeas> SpecMeasManager::selectedToSpecMeas()


void SpecMeasManager::newFileFromSelection()
{
  try
  {
    shared_ptr<SpecMeas> spec = selectedToSpecMeas();
    shared_ptr<SpectraFileHeader> header = addFile( spec->filename(), spec );
    
    WModelIndex index = m_fileModel->index( header );
    if( index.isValid() )
    {
      WModelIndexSet selected;
      selected.insert( index );
      m_treeView->setSelectedIndexes( selected );
      selectionChanged();
      
      m_treeView->scrollTo( index, Wt::ScrollHint::EnsureVisible );
      
      // So the user can replace the generated name right away.
      m_treeView->edit( index );
    }// if( index.isValid() )
  }catch( std::exception &e )
  {
    passMessage( WString::tr("smm-failed-combine").arg( Wt::Utils::htmlEncode( std::string(e.what()) ) ),
                 WarningWidget::WarningMsgHigh );
    
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, WString::tr("smm-failed-combine").arg(e.what()).toUTF8().c_str() );
#endif
  }
}//void SpecMeasManager::newFileFromSelection()


void SpecMeasManager::sumSelectedSpectra()
{
  try
  {
    const shared_ptr<SpecMeas> selection = selectedToSpecMeas();
    assert( selection );
      
    const shared_ptr<SpecUtils::Measurement> spec
          = selection->sum_measurements( selection->sample_numbers(), selection->detector_names(), nullptr );
    if( !spec )
      throw runtime_error( WString::tr("smm-nothing-to-sum").toUTF8() );
    spec->set_sample_number( 1 );
    
    // The selections peaks, displayed samples, analysis tool states, etc., are keyed to the original
    //  sample numbers, so only those for exactly the summed samples apply to the sum.
    const shared_ptr<SpecMeas> meas = make_shared<SpecMeas>();
    meas->uniqueCopyContents( *selection );
    meas->rekeySampleKeyedInfoForSum( selection->sample_numbers(), spec->sample_number() );
    meas->remove_measurements( meas->measurements() );
    meas->add_measurement( spec, true );
    meas->cleanup_orphaned_info();
    meas->set_uuid( "" );
    meas->set_filename( "summed" );
    
    shared_ptr<SpectraFileHeader> header = addFile( meas->filename(), meas );
    
    WModelIndex index = m_fileModel->index( header );
    if( index.isValid() )
    {
      WModelIndexSet selected;
      selected.insert( index );
      m_treeView->setSelectedIndexes( selected );
      selectionChanged();
      
      m_treeView->scrollTo( index, Wt::ScrollHint::EnsureVisible );
      
      // So the user can replace the generated name right away.
      m_treeView->edit( index );
    }// if( index.isValid() )
  }catch( std::exception &e )
  {
    WString msg = WString::tr("smm-failed-sum").arg( Wt::Utils::htmlEncode( std::string(e.what()) ) );
    passMessage( msg, WarningWidget::WarningMsgHigh );
    
#if( PERFORM_DEVELOPER_CHECKS )
    log_developer_error( __func__, msg.toUTF8().c_str() );
#endif
  }//try / catch
}//void SpecMeasManager::sumSelectedSpectra()



std::vector<bool> SpecMeasManager::shownColumns() const
{
  try
  {
    return SpectraFileModel::visibleColumnsFromString(
                            UserPreferences::preferenceValue<std::string>( "SpecMgrColumns", m_viewer ) );
  }catch( std::exception &e )
  {
    Wt::log("error") << "Failed to get SpecMgrColumns preference: " << e.what();
  }
  
  return vector<bool>( SpectraFileModel::NumDisplayFields, true );
}//std::vector<bool> shownColumns() const


void SpecMeasManager::setColumnShown( const int column, const bool shown )
{
  if( (column <= SpectraFileModel::kDisplayName) || (column >= SpectraFileModel::NumDisplayFields) )
    return;
  
  vector<bool> columns = shownColumns();
  columns[column] = shown;
  
  try
  {
    UserPreferences::setPreferenceValue( "SpecMgrColumns",
                                         SpectraFileModel::visibleColumnsToString( columns ), m_viewer );
  }catch( std::exception &e )
  {
    Wt::log("error") << "Failed to set SpecMgrColumns preference: " << e.what();
  }
  
  updateColumnLayout();
}//void setColumnShown( const int column, const bool shown )


void SpecMeasManager::updateColumnLayout()
{
  if( !m_treeView )
    return;
  
  const vector<bool> shown = shownColumns();
  
  for( int col = 0; col < SpectraFileModel::NumDisplayFields; ++col )
  {
    double width = 14.0; // In units of FontEx
    switch( SpectraFileModel::DisplayFields(col) )
    {
      case SpectraFileModel::kDisplayName:     width = 17.0; break;
      case SpectraFileModel::kTitle:           width = 20.0; break;
      case SpectraFileModel::kNumMeasurements: width = 10.0; break;
      case SpectraFileModel::kLiveTime:        width = 14.0; break;
      case SpectraFileModel::kRealTime:        width = 14.0; break;
      case SpectraFileModel::kGammaCounts:     width = 15.0; break;
      case SpectraFileModel::kGammaCps:        width = 13.0; break;
      case SpectraFileModel::kNeutronCounts:   width = 15.0; break;
      case SpectraFileModel::kNeutronCps:      width = 13.0; break;
      case SpectraFileModel::kSpectrumTime:    width = 18.0; break;
      case SpectraFileModel::kNumDetectors:    width = 10.0; break;
      case SpectraFileModel::kSourceType:      width = 14.0; break;
      case SpectraFileModel::kNumChannels:     width = 11.0; break;
      case SpectraFileModel::kInstrument:      width = 18.0; break;
      case SpectraFileModel::kSerialNumber:    width = 14.0; break;
      case SpectraFileModel::kLocationName:    width = 16.0; break;
      case SpectraFileModel::kRiidResult:      width = 16.0; break;
      case SpectraFileModel::kUploadTime:      width = 16.0; break;
      case SpectraFileModel::NumDisplayFields: break;
    }//switch( col )
    
    m_treeView->setColumnHidden( col, !shown[col] );
    
    // Set the width after hiding: `WTreeView::setColumnHidden(...)` sets Wt's 150px default for
    //  a column it doesnt have a width for, which `RowStretchTreeView` would take as its share.
    m_treeView->setColumnWidth( col, WLength( width, WLength::Unit::FontEx ) );
  }//for( loop over columns )
  
  m_treeView->refreshColWidthLayout();
}//void updateColumnLayout()


bool SpecMeasManager::setFileName( const std::shared_ptr<SpecMeas> &meas, const std::string &name )
{
  if( !meas )
    return false;
  
  const string newName = as_edited_text( name );
  const string oldName = meas->filename();
  if( newName.empty() || (newName == as_edited_text( oldName )) )
    return false;
  
  return m_viewer->applySpecMeasMetaEdit( meas,
                                          [newName]( SpecMeas &m ){ m.set_filename( newName ); },
                                          [oldName]( SpecMeas &m ){ m.set_filename( oldName ); },
                                          false, WString::tr("smm-undo-rename-file").toUTF8() );
}//bool setFileName(...)


bool SpecMeasManager::setSampleTitle( const std::shared_ptr<SpecMeas> &meas, const int sample,
                                      const std::string &title )
{
  if( !meas )
    return false;
  
  const string newTitle = as_edited_text( title );
  
  // Records are looked up by detector name when undo/redo executes, so we dont hold onto them.
  string shownTitle; //The first non-empty title, which is what the displays show, and editors start with
  vector<pair<string,string>> oldTitles; //{detector name, title}
  for( const shared_ptr<const SpecUtils::Measurement> &m : meas->sample_measurements( sample ) )
  {
    oldTitles.emplace_back( m->detector_name(), m->title() );
    if( shownTitle.empty() )
      shownTitle = m->title();
  }
  
  // An unchanged title leaves the records alone, even if their titles differ from each other.
  if( oldTitles.empty() || (newTitle == as_edited_text( shownTitle )) )
    return false;
  
  const auto setTitles = [sample, newTitle]( SpecMeas &m ){
    for( const shared_ptr<const SpecUtils::Measurement> &r : m.sample_measurements( sample ) )
      m.set_title( newTitle, r );
  };
  
  const auto restoreTitles = [sample, oldTitles]( SpecMeas &m ){
    for( const pair<string,string> &det_title : oldTitles )
    {
      const shared_ptr<const SpecUtils::Measurement> r = m.measurement( sample, det_title.first );
      if( r )
        m.set_title( det_title.second, r );
    }
  };
  
  return m_viewer->applySpecMeasMetaEdit( meas, setTitles, restoreTitles, false,
                                          WString::tr("smm-undo-set-title").toUTF8() );
}//bool setSampleTitle(...)


void SpecMeasManager::selectionChanged()
{
  if (!m_spectrumManagerWindow || m_spectrumManagerWindow->isHidden())
      return;
    
  const WModelIndexSet selected = m_treeView->selectedIndexes();
  WModelIndexSet toSelect = selected;
  WModelIndexSet selectedFiles;
  
  if( selected.empty() )
  {
    m_saveButton->hide();
    m_combineToNewFileButton->hide();
    m_subsetOfMeasToNewFileButton->hide();
    m_sumSpectraButton->hide();
    m_deleteButton->hide();
    m_setButton->hide();
  }else
  {
    set<shared_ptr<const SpectraFileHeader>> files;
    bool fullFileSelected = false;
    for( const WModelIndex &index : selected )
    {
      std::shared_ptr<const SpectraFileHeader> header;
      
      const SpectraFileModel::Level indexLevel = m_fileModel->level(index);
      
      switch( indexLevel )
      {
        case SpectraFileModel::FileHeaderLevel:
        {
          fullFileSelected = true;
          selectedFiles.insert( index );
          header = m_fileModel->fileHeader( index.row() );

          // Add children as selected, but only if no children are already specifically selected.
          // If user has selected specific children (e.g., sample 0 but not sample 1), respect that.
          //
          // However, if the file is collapsed, children won't be in `selected` even if they
          // were programmatically added before - so we should add all children in that case.
          const int nrow = m_fileModel->rowCount( index );

          const WModelIndex indexCol0 = (index.column() == 0)
                                        ? index
                                        : m_fileModel->index( index.row(), 0 );
          const bool fileIsExpanded = m_treeView->isExpanded( indexCol0 );

          bool anyChildAlreadySelected = false;
          if( fileIsExpanded )
          {
            // Only check for specifically selected children if file is expanded
            // (collapsed children won't appear in selectedIndexes())
            for( int i = 0; !anyChildAlreadySelected && (i < nrow); ++i )
            {
              if( selected.count( index.child(i,0) ) )
                anyChildAlreadySelected = true;
            }
          }

          if( !anyChildAlreadySelected )
          {
            // No children were specifically selected (or file is collapsed) - select all children
            for( int i = 0; i < nrow; ++i )
              toSelect.insert( index.child(i,0) );
          }
          // If some children were already selected (and visible), don't add the others
          break;
        } // case SpectraFileModel::FileHeaderLevel:
          
        case SpectraFileModel::SampleLevel:
          header = m_fileModel->fileHeader( index.parent().row() );
          break;
          
        case SpectraFileModel::InvalidLevel:
          break;
      } // switch( level( index ) )
      
      if( header )
        files.insert( header );
    }// for( const WModelIndex &index : selected )
    
    
    if( files.size() > 1 )
    {
      m_combineToNewFileButton->show();
      m_subsetOfMeasToNewFileButton->hide();
      m_sumSpectraButton->show();
      m_setButton->hide();
      m_setAsForeground->disable();
      m_setAsBackground->disable();
      m_setAsSecForeground->disable();
    }else
    {
      m_setAsForeground->enable();
      
      if( m_viewer->measurment(SpecUtils::SpectrumType::Foreground) )
      {
        m_setAsBackground->enable();
        m_setAsSecForeground->enable();
      }else
      {
        m_setAsBackground->disable();
        m_setAsSecForeground->disable();
      }//if( primary spectrums loaded ) / else
      
      m_combineToNewFileButton->hide();
      m_subsetOfMeasToNewFileButton->setHidden( fullFileSelected );
      m_sumSpectraButton->show();
      m_setButton->show();
    }// if( multiple files are selected ) / else
    
    if( (selectedFiles.size()==1) && (files.size()==1) )
    {
      m_saveButton->show();
    }else
    {
      const bool enableSave = (files.size()==1);
      m_saveButton->setHidden( !enableSave );
    } // if( selectedFiles.size() == 1 )
    
    // "Unload" removes whole files, so is only offered when a file row is selected
    m_deleteButton->setHidden( selectedFiles.empty() );
    
    if( selected.size() != toSelect.size() )
      m_treeView->setSelectedIndexes( toSelect );
  }//if( selected.empty() ) / else
  
  // Disable/hide everything and just show what's needed.
  m_removeForeButton->hide();
  m_removeBackButton->hide();
  m_removeFore2Button->hide();
  
  if( m_viewer->measurment(SpecUtils::SpectrumType::Foreground) )
    m_removeForeButton->show();

  if( m_viewer->measurment(SpecUtils::SpectrumType::SecondForeground) )
    m_removeFore2Button->show();
    
  if( m_viewer->measurment(SpecUtils::SpectrumType::Background) )
    m_removeBackButton->show();
}//void selectionChanged()


void SpecMeasManager::deleteSpectrumManager()
{
  if( !m_spectrumManagerWindow )
    return;
  
  // Save any in-progress name/title edit (its undo/redo step is added once the window is gone).
  if( m_treeView )
    m_treeView->closeEditors( true );
  
  // Take the table back from the window before deleting it, so it survives for reuse.
  if( m_treeView )
    m_parkedTreeView = m_spectrumManagertreeDiv->removeWidget( m_treeView.get() );
  AuxWindow::deleteAuxWindow( m_spectrumManagerWindow.get() );
  assert( !m_spectrumManagerWindow );
  
  UndoRedoManager *undoRedo = m_viewer->undoRedoManager();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    auto undo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecMeasManager *manager = viewer->fileManager();
      if( manager )
        manager->startSpectrumManager();
    };
    auto redo = [](){
      InterSpec *viewer = InterSpec::instance();
      SpecMeasManager *manager = viewer->fileManager();
      if( manager )
        manager->deleteSpectrumManager();
    };
    
    undoRedo->addUndoRedoStep( std::move(undo), std::move(redo), "Close Spectrum Manager.");
  }//if( undoRedo && undoRedo->canAddUndoRedoNow() )
}//deleteSpectrumManager()


WContainerWidget *SpecMeasManager::createTreeViewDiv()
{
  assert( m_treeView );
  assert( m_fileModel );

  m_spectrumManagertreeDiv = new WContainerWidget();
  m_spectrumManagertreeDiv->setStyleClass( "treeDiv" );
  m_spectrumManagertreeDiv->setOverflow( Overflow::Auto );

  assert( m_parkedTreeView && (m_parkedTreeView.get() == m_treeView.get()) );
  m_treeView->setHeight( WLength(98.0,WLength::Unit::Percentage) );
  m_spectrumManagertreeDiv->addWidget( std::move(m_parkedTreeView) );

  

  m_treeView->setSortingEnabled( true );
  m_treeView->setSelectionMode( Wt::SelectionMode::Extended /*SingleSelection*/ );
  //m_treeView->setColumn1Fixed( false );  // setColumn1Fixed not available in Wt4
  updateColumnLayout();

  auto delegate = std::make_shared<WItemDelegate>();
  delegate->setTextFormat( "%.2f" );
  m_treeView->setItemDelegateForColumn( SpectraFileModel::kLiveTime, delegate );
  m_treeView->setItemDelegateForColumn( SpectraFileModel::kRealTime, delegate );
  m_treeView->setItemDelegateForColumn( SpectraFileModel::kGammaCounts, delegate );

  return m_spectrumManagertreeDiv;
} // WContainerWidget *SpecMeasManager::createTreeViewDiv()


WContainerWidget *SpecMeasManager::createButtonBar()
{
  WContainerWidget *buttonBar = new WContainerWidget();
  buttonBar->setStyleClass( "SpectraFileManagerButtonDiv" );

  auto buttonAlignmentOwned = std::make_unique<WGridLayout>();
  WGridLayout *buttonAlignment = buttonAlignmentOwned.get();
  buttonAlignment->setContentsMargins( 0, 0, 0, 0 );
  WContainerWidget *buttonHost = buttonBar->addNew<WContainerWidget>();
  buttonHost->setLayout( std::move(buttonAlignmentOwned) );

  // ---- try new bar ----
  auto newDiv1Owned = std::make_unique<WContainerWidget>();
  WContainerWidget *m_newDiv = newDiv1Owned.get();
  buttonAlignment->addWidget( std::move(newDiv1Owned), 1, 0 );
  m_newDiv->setStyleClass( "LoadSpectrumUploadDiv" );
  m_newDiv->addNew<WLabel>( WString::tr("smm-selected-spec-label") );

  m_setButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-disp-as-btn") );
  m_setButton->setIcon( "InterSpec_resources/images/bullet_arrow_down.png" );

  {
    auto setPopupOwned = std::make_unique<WPopupMenu>();
    WPopupMenu *setPopup = setPopupOwned.get();
    m_setAsForeground = setPopup->addItem( WString::tr("Foreground") );
    m_setAsForeground->triggered().connect( this, [this](){ loadSelected( SpecUtils::SpectrumType::Foreground, true ); } );
    m_setAsBackground = setPopup->addItem( WString::tr("Background") );
    m_setAsBackground->triggered().connect( this, [this](){ loadSelected( SpecUtils::SpectrumType::Background, true ); } );
    m_setAsSecForeground = setPopup->addItem( WString::tr("second-foreground") );
    m_setAsSecForeground->triggered().connect( this, [this](){ loadSelected( SpecUtils::SpectrumType::SecondForeground, true ); } );
    m_setButton->setMenu( std::move(setPopupOwned) );
  }
  m_setButton->hide();

  // Note: the only difference between the m_combineToNewFileButton and
  //  m_subsetOfMeasToNewFileButton buttons are the icons, and a slight difference in text, but the
  //  functionality they trigger is the same either way.
  m_combineToNewFileButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-to-new-file") );
  m_combineToNewFileButton->setToolTip( WString::tr("smm-tt-to-new-file") );
  m_combineToNewFileButton->addStyleClass("InvertInDark");
  m_combineToNewFileButton->setIcon( "InterSpec_resources/images/arrow_join.svg" );
  m_combineToNewFileButton->clicked().connect( this, [this](){ newFileFromSelection(); } );
  m_combineToNewFileButton->hide();

  m_subsetOfMeasToNewFileButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-as-new-file") );
  m_subsetOfMeasToNewFileButton->setToolTip( WString::tr("smm-tt-as-new-file") );
  m_subsetOfMeasToNewFileButton->addStyleClass("InvertInDark");
  m_subsetOfMeasToNewFileButton->setIcon( "InterSpec_resources/images/partial.svg" );
  m_subsetOfMeasToNewFileButton->clicked().connect( this, [this](){ newFileFromSelection(); } );
  m_subsetOfMeasToNewFileButton->hide();

  m_sumSpectraButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-sum-spectra") );
  m_sumSpectraButton->setToolTip( WString::tr("smm-tt-sum-spectra") );
  m_sumSpectraButton->addStyleClass("InvertInDark");
  m_sumSpectraButton->setIcon( "InterSpec_resources/images/sum_symbol.svg" );
  m_sumSpectraButton->clicked().connect( this, [this](){ sumSelectedSpectra(); } );
  m_sumSpectraButton->hide();

  m_saveButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-export-btn") );
  m_saveButton->clicked().connect( this, &SpecMeasManager::startSaveSelected );
  m_saveButton->hide();

  m_deleteButton = m_newDiv->addNew<WPushButton>( WString::tr("smm-unload-btn") );
  m_deleteButton->setIcon( "InterSpec_resources/images/minus_min_white.png" );
  m_deleteButton->clicked().connect( this, [this](){ removeSelected(); } );
  m_deleteButton->hide();

  // ---- try new bar 2 ----
  auto newDiv2Owned = std::make_unique<WContainerWidget>();
  WContainerWidget *m_newDiv2 = newDiv2Owned.get();
  buttonAlignment->addWidget( std::move(newDiv2Owned), 2, 0 );
  m_newDiv2->setStyleClass( "LoadSpectrumUploadDiv" );

  //WLabel *text =
  m_newDiv2->addNew<WLabel>( WString::tr("smm-unassign-label") );

  m_removeForeButton = m_newDiv2->addNew<WPushButton>( WString::tr("Foreground") );
//      m_removeForeButton->setIcon( "InterSpec_resources/images/minus_min.png" );
  m_removeForeButton->clicked().connect( this, [this](){ unDisplay( SpecUtils::SpectrumType::Foreground ); } );
  m_removeForeButton->setHidden( true, WAnimation() );
//  m_removeForeButton->setHiddenKeepsGeometry( true );

  m_removeBackButton = m_newDiv2->addNew<WPushButton>( WString::tr("Background") );
//          m_removeBackButton->setIcon( "InterSpec_resources/images/minus_min.png" );
  m_removeBackButton->clicked().connect( this, [this](){ unDisplay( SpecUtils::SpectrumType::Background ); } );
  m_removeBackButton->setHidden( true, WAnimation() );
//  m_removeBackButton->setHiddenKeepsGeometry( true );

  m_removeFore2Button = m_newDiv2->addNew<WPushButton>( WString::tr("second-foreground") );
//              m_removeFore2Button->setIcon( "InterSpec_resources/images/minus_min.png" );
  m_removeFore2Button->clicked().connect( this, [this](){ unDisplay( SpecUtils::SpectrumType::SecondForeground ); } );
  m_removeFore2Button->setHidden( true, WAnimation() );
//  m_removeFore2Button->setHiddenKeepsGeometry( true );
  
//  Wt::WPushButton *m_removeButton = new Wt::WPushButton("Remove",m_newDiv);
  
  return buttonBar;
} // WContainerWidget *SpecMeasManager::createButtonBar()


SpectraFileModel *SpecMeasManager::model()
{
  return m_fileModel.get();
} // SpectraFileModel *SpecMeasManager::model()


const SpectraFileModel *SpecMeasManager::model() const
{
  return m_fileModel.get();
} // const SpectraFileModel *SpecMeasManager::model() const


std::shared_ptr<SpectraFileModel> SpecMeasManager::modelShared()
{
  return m_fileModel;
} // std::shared_ptr<SpectraFileModel> SpecMeasManager::modelShared()


RowStretchTreeView *SpecMeasManager::treeView()
{
  return m_treeView.get();
} // RowStretchTreeView *SpecMeasManager::treeView()

const RowStretchTreeView *SpecMeasManager::treeView() const
{
  return m_treeView.get();
} // const RowStretchTreeView *SpecMeasManager::treeView() const


const InterSpec *SpecMeasManager::viewer() const
{
  return m_viewer;
} // const InterSpec *SpecMeasManager::viewer() const

void SpecMeasManager::displayIsBeingShown()
{
//  m_displayShowing = true;
//  clearTempSpectrumInfoCache();
} // void SpecMeasManager::displayIsBeingShown()


void SpecMeasManager::displayIsBeingHidden()
{
//  m_displayShowing = false;
  clearTempSpectrumInfoCache();
} // void SpecMeasManager::displayIsBeingHidden()

#if( USE_DB_TO_STORE_SPECTRA )
void SpecMeasManager::saveToDatabase( std::shared_ptr<const SpecMeas> input ) const
{
  //Make sure we are in the event loop - for thread safety.
  if( !wApp )
    throw runtime_error( "SpecMeasManager::saveToDatabase() must be called from within the event loop." );
  
  std::shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader( input );
  
  if( !!header )
  {
    if( !header->shouldSaveToDb() )
      return;
    
    std::shared_ptr<SpecMeas> meas = header->parseFile();
    
    // Instead of posting immediately, we'll wait a little
    std::function<void ()> fallback = [](){
      cerr << "Failed to save file to database." << endl;
    };
    
    post_save_to_database( meas, header, std::chrono::milliseconds(50), fallback );
  }//if( headermeas && (headermeas==meas) )
}//void saveToDatabase( std::shared_ptr<const SpecMeas> meas ) const


int SpecMeasManager::setDbEntry( Wt::Dbo::ptr<UserFileInDb> dbfile,
                                 std::shared_ptr<SpectraFileHeader> &header,
                                 std::shared_ptr<SpecMeas> &measurement,
                                 bool enforceUser )
{
  if( !dbfile )
    throw runtime_error( "SpecMeasManager::setDbEntry(...): invalid dbentry" );
  
  if( enforceUser && (dbfile->user != m_viewer->user()) )
    throw runtime_error( "SpecMeasManager::setDbEntry(...): invalid user" );
  
  int row = -1;
  header.reset();
  measurement.reset();
  header.reset( new SpectraFileHeader( false, m_viewer ) );
  measurement = header->resetFromDatabase( dbfile );
  addToTempSpectrumInfoCache( measurement );
  row = m_fileModel->addRow( header );
  return row;
}//int setDbEntry(...)


void SpecMeasManager::userCanceledResumeFromPreviousOpened( shared_ptr<SpectraFileHeader> header )
{
  std::shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
  
  if( meas )
    post_save_to_database( meas, header );
  else
    AppUtils::post_to_session( wApp->sessionId(), [header](){ header->saveToDatabaseFromTempFileWorker(); } );
}//userCanceledResumeFromPreviousOpened(..)



void SpecMeasManager::showPreviousSpecFileUsesDialog( std::shared_ptr<SpectraFileHeader> header,
                                    const SpecUtils::SpectrumType type,
                                    const std::vector<Wt::Dbo::ptr<UserFileInDb>> &modifiedFiles,
                                    const std::vector<Wt::Dbo::ptr<UserFileInDb>> &unModifiedFiles,
                                    const std::vector<Wt::Dbo::ptr<UserState>> &userStatesWithFile )
{
  assert( header );
  if( !header )
    return;
  
  // The only place we call this function from has already taken care of the case where
  //  both modifiedFiles and userStatesWithFile are empty.
  assert( !modifiedFiles.empty() || !userStatesWithFile.empty() );
  
  if( modifiedFiles.empty() && unModifiedFiles.empty() && userStatesWithFile.empty() )
    return;

  if( unModifiedFiles.size() )
  {
    try
    {
      Dbo::ptr<UserFileInDb> f = unModifiedFiles.front();
      
      Wt::log("info") << "Setting file with UUID=" << header->m_uuid << ", and filename '"
      << header->m_displayName << "' to be connected to DB entry from "
      << "upload at "
      << f->uploadTime.toString(DATE_TIME_FORMAT_STR).toUTF8()
      << " until user determines if they want to resume from a modified"
      << " session.";
      
      header->setDbEntry( f );
    }catch( std::exception &e )
    {
      cerr << "Failed to set DB entry to SpectraFileHeader: " << e.what() << endl;
      
      assert( 0 );
    }//try / catch
  }//if( unModifiedFiles.size() )

  if( m_previousStatesDialog )
    handleCancelPreviousStatesDialog( m_previousStatesDialog.get() );
  
  AuxWindow *window = AuxWindow::make( WString::tr("smm-prev-states-window-title"),
                                    (AuxWindowProperties::DisableCollapse
                                     | AuxWindowProperties::EnableResize
                                     | AuxWindowProperties::TabletNotFullScreen
                                     | AuxWindowProperties::SetCloseable) );
  window->rejectWhenEscapePressed();
  window->addStyleClass( "ShowPrevSpecFileUses" );
  WPushButton *cancel = window->addCloseButtonToFooter();
  cancel->clicked().connect( window, &AuxWindow::hide );
  
  //bool auto_save_states = false;
  std::unique_ptr<SnapshotBrowser> snapshotsOwned;
  std::unique_ptr<AutosavedSpectrumBrowser> auto_savedOwned;

  try
  {
    //auto_save_states = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", m_viewer );

    if( userStatesWithFile.size() )
    {
      // TODO: pass userStatesWithFile into SnapshotBrowser
      snapshotsOwned = std::make_unique<SnapshotBrowser>( this, m_viewer, header );
      snapshotsOwned->finished().connect( this, [this, window](){ handleClosePreviousStatesDialogAfterSelect( window ); } );
    }//if( userStatesWithFile.size() )


    if( !modifiedFiles.empty() )
    {
      auto_savedOwned = std::make_unique<AutosavedSpectrumBrowser>( modifiedFiles, type, m_fileModel.get(), this, header );
      auto_savedOwned->loadedASpectrum().connect( this, [this, window](){ handleClosePreviousStatesDialogAfterSelect( window ); } );

      if( unModifiedFiles.empty() )
      {
        window->finished().connect( this, [this, header](){ userCanceledResumeFromPreviousOpened( header ); } );
      }
    }//if( !modifiedFiles.empty() )
  }catch( std::exception &e )
  {
    snapshotsOwned.reset();
    auto_savedOwned.reset();
    if( window )
      AuxWindow::deleteAuxWindow( window );
    window = nullptr;

    WString msg = WString::tr("smm-err-prev-state-unexpected").arg( e.what() );
    passMessage( msg, WarningWidget::WarningMsgLevel::WarningMsgHigh)
    return;
  }// try / catch

  SnapshotBrowser *snapshots = snapshotsOwned.get();
  AutosavedSpectrumBrowser *auto_saved = auto_savedOwned.get();

  if( !snapshots && !auto_saved )
  {
    assert( 0 );
    if( window ) AuxWindow::deleteAuxWindow( window );
    return;
  }

  WGridLayout *layout = window->stretcher();
  if( snapshots && auto_saved )
  {
    auto tabbedOwned = std::make_unique<WTabWidget>();
    WTabWidget *tabbed = tabbedOwned.get();
    layout->addWidget( std::move(tabbedOwned), 0, 0 );

    tabbed->addTab( std::move(snapshotsOwned), WString::tr("smm-tab-saved-states"), ContentLoading::Eager );
    tabbed->addTab( std::move(auto_savedOwned), WString::tr("smm-tab-auto-saved"), ContentLoading::Eager );
  }else
  {
    if( snapshots )
      layout->addWidget( std::move(snapshotsOwned), 0, 0 );
    else
      layout->addWidget( std::move(auto_savedOwned), 0, 0 );
  }//if( snapshots && auto_saved ) / else

  auto cbOwned = std::make_unique<WCheckBox>( WString::tr("smm-auto-check-prev-cb") );
  WCheckBox *cb = cbOwned.get();
  cb->addStyleClass( "PrefCb CbNoLineBreak" );
  layout->addWidget( std::move(cbOwned), 1, 0 );
  layout->setRowStretch( 0, 1 );
  
  UserPreferences::associateWidget( "CheckForPrevOnSpecLoad", cb, m_viewer );
  
  
  const int width = std::min( 500, static_cast<int>(0.95*m_viewer->renderedWidth()) );
  const int height = std::min( 475, static_cast<int>(0.95*m_viewer->renderedHeight()) );
  window->resize( WLength(width), WLength(height) );
  
  window->centerWindow();
  window->show();
  
  m_previousStatesDialog = window;
  window->finished().connect( this, [this, window](){ handleCancelPreviousStatesDialog( window ); } );
  
  wApp->triggerUpdate();
}//void showPreviousSpecFileUsesDialog(..)


void postErrorMessage( const WString msg, const WarningWidget::WarningMsgLevel level )
{
  passMessage( msg, level );
  wApp->triggerUpdate();
}//void postErrorMessage( string msg )


void SpecMeasManager::checkIfPreviouslyOpened( const std::string sessionID,
                                 std::shared_ptr<SpectraFileHeader> header,
                                 SpecUtils::SpectrumType type,
                                 std::shared_ptr< std::mutex > mutex,
                                 std::shared_ptr<bool> destructed )
{
  std::lock_guard<std::mutex> lock( *mutex );
  
  if( *destructed )
  {
    cerr << "checkIfPreviouslyOpened(): manager destructed before I could do ish" << endl;
    return;
  }
  
  try
  {
    const bool storeInDb
      = UserPreferences::preferenceValue<bool>( "CheckForPrevOnSpecLoad", m_viewer );

    if( !storeInDb )
      return;
    
    if( !header )
      throw runtime_error( "Invalid SpectraFileHeader passed in" );

    if( !m_viewer || !m_viewer->user() )
      throw runtime_error( "Invalid InterSpec or user pointer" );
    
    vector<Dbo::ptr<UserState>> userStatesWithFile;
    vector< Wt::Dbo::ptr<UserFileInDb> > modifiedFiles, unModifiedFiles;
    
    {//begin interaction with database
      std::shared_ptr<DataBaseUtils::DbSession> sql = m_viewer->sql();
      const Wt::Dbo::ptr<InterSpecUser> &user = m_viewer->user();
      DataBaseUtils::DbTransaction transaction( *sql );
      
      typedef Dbo::collection< Dbo::ptr<UserFileInDb> > UserFileInDbColl;

//      UserFileInDbColl files = m_viewer->m_user->userFiles().find()
//                                          .where( "UUID = ? AND Filename = ? "
//                                                  "AND IsPartOfSaveState = 0" )
//                                          .bind( header->m_uuid )
//                                          .bind( header->m_displayName );
      UserFileInDbColl files = user->userFiles().find()
                                 .where( "UUID = ? AND IsPartOfSaveState = 0" )
                                 .bind( header->m_uuid );

      for( UserFileInDbColl::iterator i = files.begin(); i != files.end(); ++i )
      {
        if( (*i)->userHasModified )
          modifiedFiles.push_back( *i );
        else
          unModifiedFiles.push_back( *i );
      }//for( loop over matching files in DB )
   
      
      // Now get user-saved states with this spectrum file in them
      Dbo::collection< Dbo::ptr<UserState> > states_query
                    = SnapshotBrowser::get_user_states_collection( user, sql, header );
      
      for( auto iter = states_query.begin(); iter != states_query.end(); ++iter )
        userStatesWithFile.push_back( *iter );
      
      user.modify()->incrementSpectraFileOpened();
      
      transaction.commit();
    }//end interaction with database
    
    
    if( modifiedFiles.empty() && unModifiedFiles.empty() && userStatesWithFile.empty() )
    {
      cerr << "File with UUID=" << header->m_uuid << ", and filename "
           << header->m_displayName << " has not been saved to DB before"
           << endl;
      
      try
      {
        if( storeInDb && header->shouldSaveToDb() )
        {
          //see if there is a background measurment
          std::shared_ptr<SpecMeas> meas = header->measurementIfInMemory();
          if( meas )
            SpectraFileHeader::saveToDatabase( meas, header );
          else
            header->saveToDatabaseFromTempFile();
        }//if( header->shouldSaveToDb() )
      }catch( FileToLargeForDbException &e )
      {
        const string save_size = SpecUtils::printCompact(e.m_saveSize/(1024.0*1024.0), 3) + " MB";
        const string limit_size = SpecUtils::printCompact(e.m_limit/(1024.0*1024.0), 3) + " MB";

        WString msg = WString::tr("smm-cant-save")
          .arg( save_size )
          .arg( limit_size );

        WServer::instance()->post( sessionID,
                  [msg](){ postErrorMessage( msg, WarningWidget::WarningMsgMedium ); } );
      }
      return;
    }//if( this is a new-to-us file )

    
    if( modifiedFiles.empty() && userStatesWithFile.empty() )
    {
      Dbo::ptr<UserFileInDb> dbentry = unModifiedFiles.front();
      cerr << "Setting file with UUID=" << header->m_uuid << ", and filename "
           << header->m_displayName << " to be connected to DB entry from "
           << "upload at "
           << dbentry->uploadTime.toString(DATE_TIME_FORMAT_STR).toUTF8()
           << endl;
      
      AppUtils::post_to_session( sessionID, [header, dbentry](){ setHeadersDbEntry( header, dbentry ); } );
      
      return;
    }//if( user has opened the file, but didnt modify or save it )
    
    
    // If we are here, the user has either modified the file, or has it as part of the save-state.
#if( USE_LLM_INTERFACE )
    // Don't interrupt an automated LLM benchmark run with the "previously stored
    //  states" dialog - the benchmark re-loads spectra it has seen before.
    LlmToolGui * const llmTool = m_viewer ? m_viewer->currentLlmTool() : nullptr;
    if( llmTool && llmTool->isBenchmarkRunning() )
      return;
#endif

    AppUtils::post_to_session( sessionID,
                              [this, header, type, modifiedFiles, unModifiedFiles, userStatesWithFile, mutex, destructed](){
                                {// Runs in the session; make sure we havent been destructed since posting
                                  std::lock_guard<std::mutex> lock( *mutex );
                                  if( *destructed )
                                    return;
                                }
                                showPreviousSpecFileUsesDialog( header, type, modifiedFiles, unModifiedFiles, userStatesWithFile );
                              } );
    
  }catch( std::exception &e )
  {
    cerr << "Error checking if this file had been opened previously: " << e.what() << endl;
    WServer::instance()->post( sessionID,
                              [](){ postErrorMessage(
                                WString("Error checking if this file had been opened previously"),
                                WarningWidget::WarningMsgHigh );
                              } );
  }//try / catch
}//void checkIfPreviouslyOpened(...)
#endif  //#if( USE_DB_TO_STORE_SPECTRA )


std::shared_ptr<SpectraFileHeader> SpecMeasManager::addFile( const std::string &displayName,
                              std::shared_ptr<SpecMeas> measurement )
{
  if( !measurement )
    throw runtime_error( "SpecMeasManager::addFile(): invalid input" );

  // Dont add a second row for a file already in the model
  const WModelIndex existing = m_fileModel->index( measurement );
  if( existing.isValid() )
    return m_fileModel->fileHeader( existing.row() );

  std::shared_ptr<SpectraFileHeader> header
        = std::make_shared<SpectraFileHeader>( false, m_viewer );
  header->setMeasurmentInfo( measurement );

  addToTempSpectrumInfoCache( measurement );
  m_fileModel->addRow( header );

  return header;
}//std::shared_ptr<SpectraFileHeader> SpecMeasManager::addFile(...)


void SpecMeasManager::ensureInFileModel( const std::shared_ptr<SpecMeas> &meas )
{
  if( !meas || m_fileModel->index( meas ).isValid() )
    return;

#if( PERFORM_DEVELOPER_CHECKS && !BUILD_AS_UNIT_TEST_SUITE )
  const string msg = "A displayed spectrum file ('" + meas->filename() + "') was not in the"
                     " file model; adding it.  Whatever displayed it should have added it first.";
  log_developer_error( __func__, msg.c_str() );
#endif

  // `setMeasurmentInfo(...)` (in `addFile(...)`) will set the header display name from the filename
  addFile( meas->filename(), meas );
}//void ensureInFileModel( const std::shared_ptr<SpecMeas> &meas )


int SpecMeasManager::setFile( const std::string &displayName,
                              const std::string &filename,
                              std::shared_ptr<SpectraFileHeader> &header,
                              std::shared_ptr<SpecMeas> &measurement,
                              SpecUtils::ParserType parser_type )
{
  //We are relying on SpectraFileHeader::setFile(...) to throw an exception
  //  whenever it isnt successful in loading the file, because we want this
  //  function to throw an exception upon failure
  int row = -1;
  header.reset();
  measurement.reset();
  
  std::shared_ptr<SpectraFileHeader> new_header
     = std::make_shared<SpectraFileHeader>( false, m_viewer );
  
  std::shared_ptr<SpecMeas> new_measurement
                   = new_header->setFile( displayName, filename, parser_type );
  
  header = new_header;
  measurement = new_measurement;
  
  addToTempSpectrumInfoCache( measurement );
  
  row = m_fileModel->addRow( header );
  
  return row;
} // int SpecMeasManager::setFile(...)


bool SpecMeasManager::loadFromFileSystem( const string &name, SpecUtils::SpectrumType type,
                                         SpecUtils::ParserType parseType )
{
  return loadFromFileSystem( name, type, parseType,
                             VariantChecksToDo::DerivedDataAndMultiEnergyAndMultipleVirtualDets );
}


bool SpecMeasManager::loadFromFileSystem( const string &name, SpecUtils::SpectrumType type,
                                         SpecUtils::ParserType parseType,
                                         const VariantChecksToDo viewingChecks )
{
  if( m_previousStatesDialog )
    handleCancelPreviousStatesDialog( m_previousStatesDialog.get() );
  
  const string origName = SpecUtils::filename( name );

#if( USE_USER_LIBRARY )
  // A user library package opened from the file system (e.g. "open with").
  if( UserLibrary::available() && UserLibraryPackage::looksLikePackage( origName, name ) )
  {
    UserLibraryImportDialog::start( name, origName );
    return true;
  }
#endif
  
  try
  {
    std::shared_ptr<SpecMeas> measurement;
    std::shared_ptr<SpectraFileHeader> header;
    int row = setFile( origName, name, header, measurement, parseType );
    if( row < 0 )
      throw runtime_error( "invalid file" );
     
    if( m_treeView )
      m_treeView->setSelectedIndexes( WModelIndexSet() );

    displayFile( row, measurement, type, true, true, viewingChecks );
  }catch( const std::exception &e )
  {
    {
      if( isZipFile( name )
         /*&& SpecUtils::iequals_ascii( origName.substr(origName.length()-4), ".zip")*/
         && handleZippedFile( origName, name, type ) )
      return true;
    }
    
    if( !handleNonSpectrumFile( origName, name, type ) )
    {
      displayInvalidFileMsg(origName,e.what());
    }
    return false;
  }// try/catch
  
  return true;
}//void loadFromFileSystem( std::string filename )


void SpecMeasManager::clearTempSpectrumInfoCache()
{
  typedef std::deque< std::shared_ptr<const SpecMeas> > queue_type;

  for( queue_type::iterator iter = m_tempSpectrumInfoCache.begin();
      iter != m_tempSpectrumInfoCache.end(); ++iter )
  {
    serializeToTempFile( *iter );
  }//for( loop over m_tempSpectrumInfoCache to save them to disk )
    
  m_tempSpectrumInfoCache.clear();
} // void SpecMeasManager::clearTempSpectrumInfoCache()


void SpecMeasManager::serializeToTempFile( std::shared_ptr<const SpecMeas> meas ) const
{
  for( int row = 0; row < m_fileModel->rowCount(); ++row )
  {
    std::shared_ptr<SpectraFileHeader> header = m_fileModel->fileHeader(row);
    std::shared_ptr<SpecMeas> headermeas = header->measurementIfInMemory();
    if( headermeas && (headermeas==meas) )
    {
      header->saveToFileSystem( headermeas );
      return;
    }//if( headermeas && (headermeas==meas) )
  }//for( int row = 0; row < m_fileModel->rowCount(); ++row )
}//void serializeToTempFile( std::shared_ptr<const SpecMeas> meas ) const



void SpecMeasManager::removeFromSpectrumInfoCache( std::shared_ptr<const SpecMeas> meas,
                                                   bool saveToDisk ) const
{
  if( !meas )
    return;

  typedef std::deque< std::shared_ptr<const SpecMeas> > queue_type;

  //Only put the ptr in the queue if its not already in there
  const queue_type::iterator pos = std::find( m_tempSpectrumInfoCache.begin(),
                                               m_tempSpectrumInfoCache.end(),
                                               meas );
  if( pos == m_tempSpectrumInfoCache.end() )
    return;

  if( saveToDisk )
    serializeToTempFile( meas );
  
#if( USE_DB_TO_STORE_SPECTRA )
  const bool storeInDb
     = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", m_viewer );
  if( saveToDisk && storeInDb )
    saveToDatabase( meas );
#endif
  
  m_tempSpectrumInfoCache.erase( pos );
}//void SpecMeasManager::removeFromSpectrumInfoCache(...) const


void SpecMeasManager::addToTempSpectrumInfoCache( std::shared_ptr<const SpecMeas> meas ) const
{
  if( sm_maxTempCacheSize == 0 )
    return;

  if( !meas )
    return;

  typedef std::deque< std::shared_ptr<const SpecMeas> > queue_type;

  //Only put the ptr in the queue if its not already in there
  const queue_type::iterator pos = std::find( m_tempSpectrumInfoCache.begin(),
                                               m_tempSpectrumInfoCache.end(),
                                               meas );

  if( pos == m_tempSpectrumInfoCache.end() )
  {
    m_tempSpectrumInfoCache.push_back( meas );
  }else
  {
    return; //maybe shouldnt do this because this function isnt real real expensive?
  }
  
#if( USE_DB_TO_STORE_SPECTRA )
  const bool storeInDb
      = UserPreferences::preferenceValue<bool>( "AutoSaveSpectraToDb", m_viewer );
#endif

  size_t curr_size = 0;
  for( queue_type::reverse_iterator riter = m_tempSpectrumInfoCache.rbegin();
       riter != m_tempSpectrumInfoCache.rend();
       ++riter )
  {
    curr_size += (*riter)->memmorysize();
    if( curr_size > sm_maxTempCacheSize )
    {
      //lets give the SpectraFileHeader class a chance to write the SpecMeas
      //  objects we're about to delete, to disk.  This avoids writing them
      //  to disk in the SpecMeas destructors thread
      for( queue_type::iterator saveiter = m_tempSpectrumInfoCache.begin();
          saveiter != riter.base(); ++saveiter )
      {
        serializeToTempFile( *saveiter );
        
#if( USE_DB_TO_STORE_SPECTRA )
        if( storeInDb )
          saveToDatabase( *saveiter );
#endif
      }//for( loop over measurments about to be removed from cache )
      
      m_tempSpectrumInfoCache.erase( m_tempSpectrumInfoCache.begin(),
                                    riter.base() );
      break;
    } // if( curr_size > sm_maxTempCacheSize )
  } // for( loop over m_tempSpectrumInfoCache )
} // void SpecMeasManager::addToTempSpectrumInfoCache()


void SpecMeasManager::fileTooLarge( const ::int64_t size_tried )
{
  const int max_size = static_cast<int>( WApplication::instance()->maximumRequestSize() );
  
  WString msg = WString::tr("smm-max-file-to-large")
                  .arg( static_cast<int>(max_size/1024) )
                  .arg( static_cast<int>(size_tried/1024) );
  
  passMessage( msg, WarningWidget::WarningMsgHigh );
} // void SpecMeasManager::fileTooLarge()


void SpecMeasManager::uploadSpectrum() {
  AuxWindow::make<UploadBrowser>(this/*, m_viewer*/);
}


void SpecMeasManager::startSaveSelected()
{
  if (!m_spectrumManagerWindow || m_spectrumManagerWindow->isHidden())
    return;
  
  // We shouldnt see these error messages (unless there is a logic error), so we
  //  wont internationalize.
  
  // The selection may be of the file row, or just some of its records
  const map<shared_ptr<SpectraFileHeader>,set<int>> files
                       = samplesForIndexes( m_treeView ? m_treeView->selectedIndexes() : WModelIndexSet() );
  if( files.size() != 1 )
  {
    passMessage( WString::tr("smm-select-single-file"), WarningWidget::WarningMsgHigh );
    return;
  }
  
  const shared_ptr<SpectraFileHeader> &header = files.begin()->first;
  const set<int> &sample_numbers = files.begin()->second;
  
  shared_ptr<SpecMeas> spec;
  try
  {
    spec = header ? header->parseFile() : nullptr;
  }catch( std::exception &e )
  {
    passMessage( WString::tr("smm-err-export").arg( Wt::Utils::htmlEncode( std::string(e.what()) ) ),
                 WarningWidget::WarningMsgHigh );
    return;
  }
  
  if( !spec || sample_numbers.empty() )
  {
    passMessage( "Programming logic error: couldn't locate spectrum file to export.", WarningWidget::WarningMsgHigh );
    return;
  }
  
  // The undo/redo wont be perfect, because if the user does undo, and then redo, the dialog
  //  wont have the specific spectrum file we want.
  //  We could do things properly, but then we have to trac the created ExportSpecFileWindow
  //  window in this class; for a first go this added complexity isnt worth it for the edge-case.
  ExportSpecFileWindow *window = m_viewer->createExportSpectrumFileDialog();
  if( !window )
  {
    passMessage( "Programming logic error creating export dialog", WarningWidget::WarningMsgHigh );
    return;
  }
  
  window->setSpecificSpectrum( spec, sample_numbers, spec->detector_names(), m_viewer );
}//void startSaveSelected()


#if( USE_DB_TO_STORE_SPECTRA )
void SpecMeasManager::browsePrevSpectraAndStatesDb()
{
  // TODO: Make this be the same implementation as SpecMeasManager::showPreviousSpecFileUsesDialog; but to do that, need to make AutosavedSpectrumBrowser be a MVC widget so we dont put like a million elements into the DOM

  // An open window lists what was in the database when it was opened; replace it with a current one.
  closePrevSpectraAndStatesDb();
  m_dbFileBrowser = AuxWindow::make<DbFileBrowser>( this, m_viewer, nullptr );

  UndoRedoManager *undoRedo = m_viewer->undoRedoManager();
  if( undoRedo && undoRedo->canAddUndoRedoNow() )
  {
    // Look the window up when undoing (see UndoRedoManager::addUndoRedoStep), rather than capture it.
    undoRedo->addUndoRedoStep( [](){
      InterSpec * const viewer = InterSpec::instance();
      SpecMeasManager * const manager = viewer ? viewer->fileManager() : nullptr;
      if( manager )
        manager->closePrevSpectraAndStatesDb();
    }, nullptr, "Show browse previous spectra." );
  }//if( add undo )
}//void browsePrevSpectraAndStatesDb()


void SpecMeasManager::closePrevSpectraAndStatesDb()
{
  if( !m_dbFileBrowser )
    return;

  AuxWindow::deleteAuxWindow( m_dbFileBrowser.get() );
  assert( !m_dbFileBrowser );
}//void closePrevSpectraAndStatesDb()


#endif //#if( USE_DB_TO_STORE_SPECTRA )
