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
#include <cassert>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <functional>

#include <Wt/WText.h>
#include <Wt/WServer.h>
#include <Wt/WIOService.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>


#include "SpecUtils/SpecFile.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/SpecMeas.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/BatchGuiInputFile.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"

#include "InterSpec/ReferenceLineInfo.h"

#if ( USE_REL_ACT_TOOL )
#include "InterSpec/RelActCalc.h"
#endif

#include "rapidxml/rapidxml.hpp"

using namespace Wt;
using namespace std;



BatchGuiInputFile::BatchGuiInputFile( const std::string display_name,
                                      const std::string path_to_file,
                                      const bool should_cleanup )
: Wt::WContainerWidget(),
  m_filename( path_to_file ),
  m_display_name( display_name ),
  m_should_cleanup( should_cleanup ),
  m_txt( nullptr ),
  m_remove_self_request_signal()
{
  addStyleClass( "BatchGuiInputFile" );

  InterSpec * const interspec = InterSpec::instance();
  interspec->useMessageResourceBundle( "BatchGuiInputFile" );

  wApp->useStyleSheet( "InterSpec_resources/BatchGuiInputFile.css" );
  
  m_txt = addNew<WText>( display_name );
  m_txt->addStyleClass( "FilenameText" );
  m_txt->setToolTip( "Full path of disk file: '" + path_to_file + "'" );

  WContainerWidget *close_icon = addNew<WContainerWidget>();
  close_icon->addStyleClass( "closeicon-wtdefault" );
  close_icon->clicked().connect( this, [this](){ requestRemoveSelf(); } );
  close_icon->clicked().preventPropagation();
}// BatchGuiInputFile constructor

BatchGuiInputFile::~BatchGuiInputFile()
{
  if( m_should_cleanup )
  {
    const bool success = SpecUtils::remove_file( m_filename );
    if( !success )
      cerr << "BatchGuiDialog::BatchGuiInputFile: Warning, could not delete file '" << m_filename << "'" << endl;
  }
}//~BatchGuiInputFile()

void BatchGuiInputFile::requestRemoveSelf()
{
  m_remove_self_request_signal.emit( this );
}// void requestRemoveSelf()

const std::string &BatchGuiInputFile::display_name() const
{
  return m_display_name;
}

const std::string &BatchGuiInputFile::path_to_file() const
{
  return m_filename;
}

Wt::Signal<BatchGuiInputFile *> &BatchGuiInputFile::remove_self_request()
{
  return m_remove_self_request_signal;
}


BatchGuiInputSpectrumFile::BatchGuiInputSpectrumFile( const std::string display_name,
                                                      const std::string path_to_file,
                                                      const bool should_cleanup,
                                                      const BatchGuiInputSpectrumFile::ShowPreviewOption preview )
: Wt::WContainerWidget(),
  m_filename( path_to_file ),
  m_display_name( display_name ),
  m_should_cleanup( should_cleanup ),
  m_show_preview( preview ),
  m_preview_container( nullptr ),
  m_spectrum( nullptr ),
  m_preview_created( false ),
  m_spec_meas( nullptr ),
  m_is_peaks_csv( false ),
  m_preview_created_signal(),
  m_remove_self_request_signal()
{
  init_gui( display_name, path_to_file );

  const string sessionid = wApp->sessionId();
  std::shared_ptr<int> status_ptr = make_shared<int>( 0 );
  std::shared_ptr<SpecMeas> spec_meas = make_shared<SpecMeas>();
  // Wt4: this callback fires ~1s later on the session thread; this widget (it lives in a SimpleDialog
  //  and can be removed by the user) may be gone by then.  Re-resolve via findById() instead of
  //  capturing a raw `this`.  (findById is thread-safe here - we capture a plain id string and only
  //  touch wApp on the session thread; an observing_ptr would race, as the std::function is copied
  //  onto the worker thread by WServer::schedule.)  Avoids use-after-free.
  const string thisid = id();
  std::function<void( void )> updateGuiCallback =
    [thisid, spec_meas, status_ptr](){
      BatchGuiInputSpectrumFile *self = dynamic_cast<BatchGuiInputSpectrumFile *>( wApp->domRoot() ? wApp->domRoot()->findById(thisid) : nullptr );
      if( self )
        self->set_spectrum( spec_meas, status_ptr );
    };

  boost::asio::post( WServer::instance()->ioService(),
    [updateGuiCallback, spec_meas, status_ptr, display_name, path_to_file, sessionid]()
    {
      const bool success = spec_meas->load_file( path_to_file, SpecUtils::ParserType::Auto, display_name );
      if( success )
      {
        *status_ptr = 1;
        spec_meas->set_filename( SpecUtils::filename( display_name ) );
      } else
      {
        // If a peak CSV file, set the status to 2, otherwise 3.
        bool is_csv = false;

        // We will just check the first line of the file to see if it is a peaks CSV file.
        //  The full parsing function, `PeakModel::csv_to_candidate_fit_peaks(...)` requires
        //  a SpecUtils::Measurement, that we dont have here.
#ifdef _WIN32
        ifstream in_file( SpecUtils::convert_from_utf8_to_utf16( path_to_file ).c_str() );
#else
        ifstream in_file( path_to_file.c_str() );
#endif
        if( in_file )
        {
          string line;
          while( line.empty() && SpecUtils::safe_get_line( in_file, line, 8 * 1024 ) )
          {
          }

          is_csv = (SpecUtils::icontains( line, "Centroid" )
                   && SpecUtils::icontains( line, "Net_Area" )
                   && SpecUtils::icontains( line, "FWHM" ));
        }// if( in_file )

        *status_ptr = is_csv ? 2 : 3;
      }// if( parsed as spectrum file ) / else

      //If this next call uses a timeout below about 50, we get JS errors on macOS app.
      //  Not quite sure why; elements arent being found in the JS to set their contents.
      //  The obvious thing is that its something to do with us being in a SimpleDialog.
      //  TODO: figure out why we need this next timeout!
      WServer::instance()->schedule( std::chrono::milliseconds(1000), sessionid, updateGuiCallback );
    } );
}// BatchGuiInputSpectrumFile constructor


BatchGuiInputSpectrumFile::BatchGuiInputSpectrumFile( const std::string display_name,
                                                      const std::string path_to_file,
                                                      std::shared_ptr<SpecMeas> spec_meas,
                                                      const BatchGuiInputSpectrumFile::ShowPreviewOption preview )
: Wt::WContainerWidget(),
  m_filename( path_to_file ),
  m_display_name( display_name ),
  m_should_cleanup( false ),  //we dont own the file on disk, if there even is one
  m_show_preview( preview ),
  m_preview_container( nullptr ),
  m_spectrum( nullptr ),
  m_preview_created( false ),
  m_spec_meas( nullptr ),
  m_is_peaks_csv( false ),
  m_preview_created_signal(),
  m_remove_self_request_signal()
{
  init_gui( display_name, path_to_file );

  // Unlike the disk-loading constructor, there is nothing to parse, so the measurement is
  //  available right away - only creating the preview chart has to be deferred.  Setting it now
  //  means callers dont have to wait a second before this file counts as an input.
  m_spec_meas = spec_meas;

  std::shared_ptr<int> status_ptr = make_shared<int>( spec_meas ? 1 : 3 );

  // Wt4 removed WApplication::bind().  This fires ~1s later on the session thread, and this widget
  //  lives in a SimpleDialog the user can dismiss before then, so re-resolve it by id rather than
  //  capturing `this` (same pattern as the disk-loading constructor).
  const std::string widget_id = id();
  std::function<void(void)> updateGuiCallback = [widget_id, spec_meas, status_ptr](){
    WApplication * const app = WApplication::instance();
    if( !app )
      return;
    BatchGuiInputSpectrumFile * const self
        = dynamic_cast<BatchGuiInputSpectrumFile *>( app->domRoot()->findById( widget_id ) );
    if( self )
      self->set_spectrum( spec_meas, status_ptr );
  };

  // There is nothing to parse here, but we still cant create the preview chart synchronously -
  //  see the comment in the other constructor for why the delay is needed.
  WServer::instance()->schedule( std::chrono::milliseconds(1000), wApp->sessionId(), updateGuiCallback );
}// BatchGuiInputSpectrumFile in-memory constructor


void BatchGuiInputSpectrumFile::init_gui( const std::string &display_name, const std::string &path_to_file )
{
  addStyleClass( "BatchGuiInputSpectrumFile" );

  InterSpec * const interspec = InterSpec::instance();
  interspec->useMessageResourceBundle( "BatchGuiInputFile" );

  wApp->useStyleSheet( "InterSpec_resources/BatchGuiInputFile.css" );

  m_preview_container = addNew<Wt::WContainerWidget>();
  m_preview_container->addStyleClass( "InputFilePreview" );

  WText *filename_text = addNew<WText>( display_name );
  filename_text->addStyleClass( "FilenameText" );
  if( path_to_file.empty() )
    filename_text->setToolTip( WString::fromUTF8(display_name) );
  else
    filename_text->setToolTip( "Full path of disk file: '" + path_to_file + "'" );

  WContainerWidget *close_icon = addNew<WContainerWidget>();
  close_icon->addStyleClass( "closeicon-wtdefault" );
  close_icon->clicked().connect( this, [this](){ requestRemoveSelf(); } );
  close_icon->clicked().preventPropagation();
}// void BatchGuiInputSpectrumFile::init_gui(...)


void BatchGuiInputSpectrumFile::set_spectrum( std::shared_ptr<SpecMeas> spec_meas, std::shared_ptr<int> status_ptr )
{
  if( status_ptr && ( ( *status_ptr ) == 2 ) )
  {
    m_is_peaks_csv = true;

    WText *preview = m_preview_container->addNew<WText>();
    preview->setText( WString::tr( "bgw-peaks-csv-txt" ) );
    preview->setStyleClass( "PeaksCsvFile" );
  } else if( !status_ptr || !spec_meas || ( spec_meas->num_measurements() == 0 ) || ( ( *status_ptr ) != 1 ) )
  {
    WText *preview = m_preview_container->addNew<WText>();
    preview->setText( WString::tr( "bgw-not-spec-preview" ) );
    preview->setStyleClass( "NotSpectrumFile" );
  } else
  {
    shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = nullptr;
    vector<shared_ptr<const ReferenceLineInfo>> reflines;

    const bool compact = true;
    const int width_px = 120, height_px = 70;
    //const shared_ptr<const ColorTheme> theme = InterSpec::instance()->getColorTheme();

    // Find most likely foreground.  If passthrough, sum everything
    shared_ptr<const SpecUtils::Measurement> preview_meas;

    const std::set<int> &samples = spec_meas->sample_numbers();
    const vector<string> &det_names = spec_meas->detector_names();
    if( spec_meas->passthrough() )
    {
      try
      {
        preview_meas = spec_meas->sum_measurements( samples, det_names, nullptr );
      } catch( std::exception & )
      {
        WText *preview = m_preview_container->addNew<WText>();
        preview->setText( WString::tr( "bgw-passthrough-sum-error" ) );
        return;
      }
    } else
    {
      // If not first passthrough, we'll take the first marked Foreground, Unknown,
      //  Background, sample number, in that order
      shared_ptr<const SpecUtils::Measurement> first_back, first_unk, first_fore;

      for( int sample_num : spec_meas->sample_numbers() )
      {
        shared_ptr<const SpecUtils::Measurement> sample_meas;
        try
        {
          if( det_names.size() == 1 )
            sample_meas = spec_meas->measurement( sample_num, det_names.front() );
          else
            sample_meas = spec_meas->sum_measurements( { sample_num }, det_names, nullptr );
        } catch( std::exception &e )
        {}// try / catch

        if( !sample_meas )
          continue;

        switch( sample_meas->source_type() )
        {
        case SpecUtils::SourceType::IntrinsicActivity:
        case SpecUtils::SourceType::Calibration:
          break;
        case SpecUtils::SourceType::Background:
          if( !first_back )
            first_back = sample_meas;
          break;
        case SpecUtils::SourceType::Foreground:
          if( !first_fore )
            first_fore = sample_meas;
          break;
        case SpecUtils::SourceType::Unknown:
          if( !first_unk )
            first_unk = sample_meas;
          break;
        }// switch( sample_meas->source_type() )

        if( first_fore )
          break;
      }// for( int sample_num : spec_meas->sample_numbers() )

      if( first_fore )
        preview_meas = first_fore;
      else if( first_unk )
        preview_meas = first_unk;
      else
        preview_meas = first_back;
    }// if( spec_meas->passthrough() ) / else

    if( preview_meas && (m_show_preview == ShowPreviewOption::DontShow) )
    {
      WText *preview = m_preview_container->addNew<WText>();
      preview->setText( WString::tr( "bgw-preview-skip" ) );
      preview->setStyleClass( "PreviewSkip" );
    }else if( preview_meas )
    {
      if( !m_spectrum )
      {
        m_spectrum = m_preview_container->addNew<D3SpectrumDisplayDiv>();
        m_spectrum->clicked().preventPropagation();
        m_spectrum->setThumbnailMode();
        m_spectrum->resize( WLength( 100, WLength::Unit::Percentage ), WLength( 100, WLength::Unit::Percentage ) );

        // We dont currently need to explicitly set the color theme, as all color theme styling for
        //   D3SpectrumDisplayDiv is globally applied...
        // InterSpec *interspec = InterSpec::instance();
        // spec->applyColorTheme( interspec->getColorTheme() );
        // interspec->colorThemeChanged().connect( boost::bind( &D3SpectrumDisplayDiv::applyColorTheme, spec,
        // boost::placeholders::_1 ) );
      }//if( !m_spectrum )
      
      m_spectrum->setData( preview_meas, false );
    } else
    {
      WText *preview = m_preview_container->addNew<WText>();
      preview->setText( WString::tr( "bgw-preview-error" ) );
      preview->setStyleClass( "PreviewError" );
    }

    m_spec_meas = spec_meas;
    m_preview_created = true;
  }// if( !status_ptr || !spec_meas || (spec_meas->num_measurements() == 0) || ((*status_ptr) != 1) )

  m_preview_created_signal.emit( !!m_spec_meas );

  wApp->triggerUpdate();
}// void set_spectrum()

Wt::Signal<bool> &BatchGuiInputSpectrumFile::preview_created_signal()
{
  return m_preview_created_signal;
}

BatchGuiInputSpectrumFile::~BatchGuiInputSpectrumFile()
{
  if( m_should_cleanup )
  {
    const bool success = SpecUtils::remove_file( m_filename );
    if( !success )
      cerr << "BatchGuiDialog::BatchGuiInputSpectrumFile: Warning, could not delete file '" << m_filename << "'"
           << endl;
  }
}//~BatchGuiInputSpectrumFile()

std::shared_ptr<SpecMeas> BatchGuiInputSpectrumFile::spec_meas() const
{
  return m_spec_meas;
}

bool BatchGuiInputSpectrumFile::is_peaks_csv() const
{
  return m_is_peaks_csv;
}

void BatchGuiInputSpectrumFile::requestRemoveSelf()
{
  m_remove_self_request_signal.emit( this );
}// void requestRemoveSelf()

const std::string &BatchGuiInputSpectrumFile::display_name() const
{
  return m_display_name;
}

const std::string &BatchGuiInputSpectrumFile::path_to_file() const
{
  return m_filename;
}

Wt::Signal<BatchGuiInputSpectrumFile *> &BatchGuiInputSpectrumFile::remove_self_request()
{
  return m_remove_self_request_signal;
}
