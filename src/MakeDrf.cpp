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
#include <regex>
#include <deque>
#include <limits>
#include <cstdint>
#include <fstream>
#include <algorithm>

#include <Wt/Utils.h>
#include <Wt/WText.h>
#include <Wt/WPoint.h>
#include <Wt/WImage.h>
#include <Wt/WPanel.h>
#include <Wt/WLabel.h>
#include <Wt/WTable.h>
#include <Wt/WAnchor.h>
#include <Wt/WTimer.h>
#include <Wt/WServer.h>
#include <Wt/WPainter.h>
#include <Wt/WResource.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WCheckBox.h>
#include <Wt/WSvgImage.h>

#include <Wt/WTemplate.h>
#include <Wt/WProgressBar.h>
#include <Wt/WTextArea.h>
#include <Wt/WTableCell.h>
#include <Wt/WFormWidget.h>
#include <Wt/WTabWidget.h>
#include <Wt/WIOService.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WVBoxLayout.h>
#include <Wt/WEnvironment.h>
#include <Wt/WApplication.h>
#include <Wt/WPopupWidget.h>
#include <Wt/Http/Response.h>
#include <Wt/WDoubleSpinBox.h>
#include <Wt/WDoubleValidator.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WSuggestionPopup.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/MakeDrf.h"
#include "InterSpec/MakeMcResponseForDrf.h"

// CeeLo (external_libs/CeeLo/src): MC-parameterized response + grounding.
#include "io/DetectorResponse.h"
#include "io/ResponseGenerator.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/MakeDrfChart.h"
#include "InterSpec/DrfChart.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/SwitchCheckbox.h"
#include "InterSpec/DetectorGeometryInput.h"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/PeakFitDetPrefsGui.h"
#include "InterSpec/FitSkewParamsTool.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/DataBaseUtils.h"
#include "InterSpec/MakeDrfSrcDef.h"
#include "InterSpec/MakeDrfPeakEditWindow.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SpectraFileModel.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/PeakSearchGuiUtils.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/GroupBox.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/PhysicalUnitsLocalized.h"

#if( USE_QR_CODES )
#include "InterSpec/QrCode.h"
#endif


// The regex in GCC 4.8.x does not have working regex
#if( defined(__GLIBCXX__) && (__cplusplus < 201402L) )
static_assert( defined(_GLIBCXX_REGEX_DFS_QUANTIFIERS_LIMIT) \
              || defined(_GLIBCXX_REGEX_STATE_LIMIT) \
              || (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE > 4), "GCC 4.8 is not supported due to buggy regex implementation" );
#endif

using namespace std;
using namespace Wt;


namespace
{
  /** Sets a flag for the life of the scope; used to block a re-fit while the source widgets are
   only part-way through a bulk update.
   */
  struct BlockSourceUpdates
  {
    bool &m_flag;
    const bool m_was;  //so one inside another leaves the outer one's block in place
    BlockSourceUpdates( bool &flag ) : m_flag( flag ), m_was( flag ){ m_flag = true; }
    ~BlockSourceUpdates(){ m_flag = m_was; }
  };//struct BlockSourceUpdates


  /** Width of the "Make Detector Response" window, for an app `app_width` pixels wide. */
  int make_drf_dialog_width( const int app_width )
  {
    return std::min( 1200, (app_width > 840) ? (9*app_width)/10 : (app_width - 20) );
  }


  /** The coarse kind of detector a crystal material is - for the ones that are clear-cut; Unknown
   for the rest.  `name` is one of `CeeLoUtils::crystalMaterialNames()`. */
  PeakFitUtils::CoarseResolutionType crystal_resolution_type( std::string name )
  {
    SpecUtils::to_lower_ascii( name );
    if( (name == "hpge") || (name == "ge") )
      return PeakFitUtils::CoarseResolutionType::High;
    if( (name == "nai") || (name == "csi") || (name == "bgo") || (name == "pvt") )
      return PeakFitUtils::CoarseResolutionType::Low;
    if( SpecUtils::istarts_with( name, "labr" ) || SpecUtils::istarts_with( name, "cebr" )
       || SpecUtils::istarts_with( name, "lacl" ) )
      return PeakFitUtils::CoarseResolutionType::LaBr;
    if( (name == "czt") || (name == "cdte") )
      return PeakFitUtils::CoarseResolutionType::CZT;
    return PeakFitUtils::CoarseResolutionType::Unknown;
  }//crystal_resolution_type(...)


  /** Whether two detector kinds plainly disagree: one is HPGe and the other is a scintillator or
   CZT.  The fuzzier kinds (medium resolution, low-or-medium, unknown) never disagree. */
  bool resolution_types_conflict( const PeakFitUtils::CoarseResolutionType a,
                                  const PeakFitUtils::CoarseResolutionType b )
  {
    auto is_hpge = []( PeakFitUtils::CoarseResolutionType t ){
      return (t == PeakFitUtils::CoarseResolutionType::High);
    };
    auto is_not_hpge = []( PeakFitUtils::CoarseResolutionType t ){
      return (t == PeakFitUtils::CoarseResolutionType::Low)
             || (t == PeakFitUtils::CoarseResolutionType::LaBr)
             || (t == PeakFitUtils::CoarseResolutionType::CZT);
    };
    return (is_hpge(a) && is_not_hpge(b)) || (is_not_hpge(a) && is_hpge(b));
  }//resolution_types_conflict(...)


  bool source_info_from_lib_file( string srcname, const string &filename,
                                  double &activity, boost::posix_time::ptime &activityDate, string &comments )
  {
    cout << "Will try to find '" << srcname << "' from " << filename << endl;
#ifdef _WIN32
    const std::wstring wfilename = SpecUtils::convert_from_utf8_to_utf16(filename);
    ifstream file( wfilename.c_str(), ios::in | ios::binary );
#else
    ifstream file( filename.c_str(), ios::in | ios::binary );
#endif
    if( !file )
      return false;
   
    SpecUtils::trim( srcname );
    
    string line;
    while( SpecUtils::safe_get_line( file, line) )
    {
      vector<string> fields;
      SpecUtils::split( fields, line, " \t" );
      if( fields.size() < 3 )
        continue;
      if( !SpecUtils::iequals_ascii(fields[0], srcname) )
        continue;
      try
      {
        activity = stod(fields[1]) * PhysicalUnits::bq;
      }catch(...)
      {
        continue;
      }
      
      const SpecUtils::time_point_t datestr = SpecUtils::time_from_string( fields[2] );
      activityDate = to_ptime(datestr);
      
      comments = "";
      for( size_t i = 3; i < fields.size(); ++i )
        comments += ((i==3) ? "" : " ") + fields[i];
      
      return true;
    }//while( SpecUtils::safe_get_line( file, line) )
    
    return false;
  }//source_info_from_lib_file(...)


  /** Class to download either a N42-2012, or PCF file. */
  class CalFileDownloadResource : public Wt::WResource
  {
    const bool m_pcf;
    MakeDrf * const m_makedrf;
    string m_filename;
    string m_description;
    Wt::WApplication *m_app;
    
  public:
    CalFileDownloadResource( const bool pcf, MakeDrf *parent )
     : Wt::WResource(), m_pcf(pcf), m_makedrf( parent ), m_filename( "" ),
       m_app( WApplication::instance() )
    {
      assert( m_app );

      // Have Wt hold the session lock across handleRequest instead of dropping it for us: by
      //  default `WResource::handle` unlocks before invoking us, so the session thread can be
      //  inside `~WResource`'s `beingDeleted()` - waiting on our use-count - while we block
      //  acquiring the lock it holds.  That is a deadlock.  Free: the `WApplication::UpdateLock`
      //  in handleRequest already spanned the whole body, so this only moves it earlier.
      setTakesUpdateLock( true );
    }
    
    virtual ~CalFileDownloadResource()
    {
      beingDeleted();
    }
    
    void setSuggestFileName( string filename )
    {
      m_filename = filename;
    }

    void setDescription( string description )
    {
      m_description = description;
    }
    
    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
      
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in CalFileDownloadResource.";
        
        response.out() << "Error grabbing application lock to form CalFileDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
        
        return;
      }//if( !lock )
      
      if( !m_makedrf )
        return;
      
      shared_ptr<SpecMeas> calfile = m_makedrf->assembleCalFile( m_filename, m_description );
      if( !calfile )
        return;
      
      string filename = m_filename.empty() ? calfile->filename() : m_filename;
      if( filename.empty() )
        filename = "MakeDrfData";
      
      //Remove bad filename characters
      const string notallowed = "\\/:?\"<>|*";
      for( auto it = begin(filename) ; it < end(filename) ; ++it )
      {
        if( notallowed.find(*it) != string::npos )
          *it = ' ';
      }
      
      const char * const extension = (m_pcf ? ".pcf" : ".n42");
      if( !SpecUtils::iequals_ascii( SpecUtils::file_extension(filename), extension ) )
        filename += extension;
      
      suggestFileName( filename, ContentDisposition::Attachment );
      response.setMimeType( "application/octet-stream" );
      
      if( m_pcf)
        calfile->write_pcf( response.out() );
      else
        calfile->write_2012_N42( response.out() );
    }
  };//class CalFileDownloadResource
  
  
  /** Class to downlaod CSV that contains info fit for. */
  class DrfSummaryBase : public Wt::WResource
  {
  protected:
    string m_filename;
    string m_description;
    MakeDrf * const m_makedrf;
    Wt::WApplication *m_app;
    
  public:
    DrfSummaryBase( MakeDrf *parent )
    : WResource(), m_filename(""), m_makedrf( parent ), m_app( WApplication::instance() )
    {
      assert( m_app );

      // Have Wt hold the session lock across handleRequest instead of dropping it for us: by
      //  default `WResource::handle` unlocks before invoking us, so the session thread can be
      //  inside `~WResource`'s `beingDeleted()` - waiting on our use-count - while we block
      //  acquiring the lock it holds.  That is a deadlock.  Free: the `WApplication::UpdateLock`
      //  in handleRequest already spanned the whole body, so this only moves it earlier.
      setTakesUpdateLock( true );
    }
    
    virtual ~DrfSummaryBase()
    {
      beingDeleted();
    }
    
    void setSuggestFileName( string filename )
    {
      m_filename = filename;
      
      if( filename.empty() )
        filename = "drf";
      filename += fileNameSeparator();
      filename += fileEnding();

      // The DRF name may hold characters a file name cant (as DrfLibraryWidgets' export replaces)
      for( char &c : filename )
      {
        if( string("\\/:?\"<>|*").find( c ) != string::npos )
          c = '_';
      }

      suggestFileName( filename, ContentDisposition::Attachment );
    }

    /** Between the DRF name and #fileEnding in the suggested file name. */
    virtual const char *fileNameSeparator() const { return "_"; }
    
    void setDescription( const string &desc )
    {
      m_description = desc;
    }
    
    virtual const char *fileEnding() const = 0; //"drfinfo.csv"
    
    virtual void handleRequest( const Wt::Http::Request &request, Wt::Http::Response &response ) = 0;
  };//class DrfSummaryBase


  class CsvDrfDownloadResource : public DrfSummaryBase
  {
  public:
    CsvDrfDownloadResource( MakeDrf *parent )
    : DrfSummaryBase( parent )
    {
      suggestFileName( fileEnding(), ContentDisposition::Attachment );
    }
    
    virtual const char *fileEnding() const { return "drfinfo.csv"; };
    
    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
      
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in CsvDrfDownloadResource.";
        
        response.out() << "Error grabbing application lock to form CsvDrfDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
        
        return;
      }//if( !lock )
      
      response.setMimeType( "text/csv" );
      if( m_makedrf )
        m_makedrf->writeCsvSummary( response.out(), m_filename, m_description );
    }//void handleRequest(...)
  };//class CsvDrfDownloadResource
  
  

  /** Class to download CSV that contains info fit for. */
  class RefSheetDownloadResource : public DrfSummaryBase
  {
  
  public:
    RefSheetDownloadResource( MakeDrf *parent )
     : DrfSummaryBase( parent )
    {
      suggestFileName( fileEnding(), ContentDisposition::Attachment );
    }
  
    virtual const char *fileEnding() const { return "ref_sheet.html"; };
  
    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
    
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in RefSheetDownloadResource.";
      
        response.out() << "Error grabbing application lock to form RefSheetDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
      
        return;
      }//if( !lock )
    
      response.setMimeType( "text/csv" );
      if( m_makedrf )
        m_makedrf->writeRefSheet( response.out(), m_filename, m_description );
    }//void handleRequest(...)
  };//class RefSheetDownloadResource


  /** The DRF as InterSpec's own XML - what the DRF library stores, and what "Detector Response
   Select" imports - named "<name>.drf.xml" like the library's own export. */
  class DrfXmlDownloadResource : public DrfSummaryBase
  {
  public:
    DrfXmlDownloadResource( MakeDrf *parent )
     : DrfSummaryBase( parent )
    {
      suggestFileName( fileEnding(), ContentDisposition::Attachment );
    }

    virtual const char *fileEnding() const { return "drf.xml"; }
    virtual const char *fileNameSeparator() const { return "."; }

    virtual void handleRequest( const Wt::Http::Request &request,
                               Wt::Http::Response &response )
    {
      WApplication::UpdateLock lock( m_app );
      if( !lock )
      {
        log("error") << "Failed to WApplication::UpdateLock in DrfXmlDownloadResource.";
        response.out() << "Error grabbing application lock to form DrfXmlDownloadResource resource; please report to InterSpec@sandia.gov.";
        response.setStatus(500);
        assert( 0 );
        return;
      }//if( !lock )

      try
      {
        const shared_ptr<DetectorPeakResponse> drf
             = m_makedrf->assembleDrf( m_filename.empty() ? string("Created DRF") : m_filename,
                                       m_description );
        if( !drf || !drf->isValid() )
          throw runtime_error( "the response is not valid" );

        response.setMimeType( "application/octet-stream" );
        rapidxml::xml_document<char> doc;
        drf->toXml( &doc, &doc );
        rapidxml::print( response.out(), doc, 0 );
      }catch( std::exception &e )
      {
        log("error") << "Failed to write DRF XML: " << e.what();
        response.setMimeType( "text/plain" );
        response.setStatus( 500 );
        response.out() << "Could not create the detector response: " << e.what();
      }//try / catch
    }//void handleRequest(...)
  };//class DrfXmlDownloadResource
  

  class DrfPeak : public WContainerWidget
  {
  public:
    std::shared_ptr<const PeakDef> m_peak;
    const double m_livetime;
    Wt::WCheckBox *m_useForEffCb;
    WText *m_descTxt;
    WText *m_backSubTxt;
    WDoubleSpinBox *m_userBr;
    WPushButton *m_previewBtn;
    WPopupWidget *m_previewPopup;
    std::shared_ptr<const SpecUtils::Measurement> m_summed_meas;
    Wt::Signal<DrfPeak *> m_peakPreviewShow;
    bool m_isBackground;

    
    DrfPeak( std::shared_ptr<const PeakDef> peak, double livetime,
             std::shared_ptr<const SpecUtils::Measurement> summed_meas,
             WContainerWidget * /*parent*/ = nullptr )
    : WContainerWidget(),
      m_peak( peak ),
      m_livetime( livetime ),
      m_useForEffCb( nullptr ),
      m_descTxt( nullptr ),
      m_backSubTxt( nullptr ),
      m_userBr( nullptr ),
      m_previewBtn( nullptr ),
      m_previewPopup( nullptr ),
      m_summed_meas( summed_meas ),
      m_isBackground( false )
    {
      addStyleClass( "DrfPeak" );
      m_useForEffCb = addNew<WCheckBox>( WString::tr("dp-use-cb") );
      m_useForEffCb->addStyleClass( "DrfPeakUseCb" );
      
      if( peak && peak->parentNuclide() && peak->nuclearTransition() )
      {
        m_useForEffCb->setChecked( peak->useForDrfIntrinsicEffFit() );
      }else
      {
        m_userBr = new WDoubleSpinBox();
        //m_userBr->addStyleClass( "DrfPeakNoNucBr" );
        m_userBr->setRange( 0.0, 1.0 );
        m_userBr->setSingleStep( 0.01 );
        m_userBr->setValue( 1.0 );
        m_userBr->setMargin( 5, Wt::Side::Left );
        m_userBr->setTextSize( 8 );
        
        m_useForEffCb->setUnChecked();
        m_userBr->hide();
        m_useForEffCb->checked().connect( this, [this](){
          m_userBr->setHidden( !m_useForEffCb->isChecked() || m_isBackground );
        } );
        m_useForEffCb->unChecked().connect( this, [this](){
          m_userBr->setHidden( !m_useForEffCb->isChecked() || m_isBackground );
        } );
      }
      
      m_descTxt = addNew<WText>( descriptionText() );
      // This is totally bizarre, but Safari (version 16.5 at least), and Chrome, will crash
      //  (the rendering process for the tab, by running up huge amounts of memory), the
      //  second time we create the "Make Detector Response" window, under some
      //  circumstances (seems to happen most reliably with multiple spectrum files open
      //  with lots of peaks).  If we either limit the text length of `m_descTxt`, or
      //  explicitly set its width to be less than 100%, then this crash doesnt happen.
      //  Again, totally bizarre, and took quiet a while to pin down.
      //  Perhaps there is something else going on???  Has to be, right?
      m_descTxt->setWidth( WLength(70,WLength::Unit::Percentage) );
      m_descTxt->addStyleClass( "DrfPeakInfoTxt" );
      m_descTxt->addStyleClass( "SelectableTxt" );
      m_backSubTxt = addNew<WText>( WString::fromUTF8("") );
      m_backSubTxt->addStyleClass( "DrfPeakBackSubTxt" );
      m_backSubTxt->hide();
      
      if( m_userBr )
      {
        WLabel *l = addNew<WLabel>( WString::fromUTF8("BR=") );
        l->addStyleClass( "DrfPeakNoNucBrLbl" );
        l->setBuddy( m_userBr );
        addWidget( std::unique_ptr<WWidget>(m_userBr) );
      }

      m_previewBtn = addNew<WPushButton>( WString::fromUTF8("") );
      m_previewBtn->setStyleClass( "DrfPeakShowChart" );
      m_previewBtn->setIcon( "InterSpec_resources/images/peak_small.png" );
      //m_previewBtn = new WImage( "InterSpec_resources/images/peak_small.png", this );
      
      m_previewBtn->clicked().connect( this, [this]( WMouseEvent a1 ){ togglePeakPreview( a1 ); } );
    }//DrfPeak constructor;
    
    /** The text describing the peak to the user. */
    WString descriptionText() const
    {
      char buffer[256];
      if( m_peak && m_peak->parentNuclide() && m_peak->nuclearTransition() )
      {
        const char *gammatype = "";
        switch( m_peak->sourceGammaType() )
        {
          case PeakDef::SourceGammaType::NormalGamma:
            break;
          case PeakDef::SourceGammaType::AnnihilationGamma:
            gammatype = " (annih.)";
            break;
          case PeakDef::SourceGammaType::DoubleEscapeGamma:
            gammatype = " (D.E.)";
            break;
          case PeakDef::SourceGammaType::SingleEscapeGamma:
            gammatype = " (S.E.)";
            break;
          case PeakDef::SourceGammaType::XrayGamma:
            gammatype = " (x-ray)";
            break;
          case PeakDef::SourceGammaType::SumPeak:   //has no nuclearTransition()
            break;
        }//switch( m_peak->sourceGammaType() )

        snprintf( buffer, sizeof(buffer), "%s: %.2f keV peak with %.1f cps for %.2f keV gamma%s.",
                  m_peak->parentNuclide()->symbol.c_str(),
                  m_peak->mean(),
                  (m_peak->amplitude() / m_livetime),
                  m_peak->gammaParticleEnergy(),
                  gammatype );
      }else
      {
        snprintf( buffer, sizeof(buffer), "%.2f keV peak - no nuc. associated", (m_peak ? m_peak->mean() : 0.0) );
      }

      return WString::fromUTF8( buffer );
    }//WString descriptionText() const


    /** Replaces the peak (e.g., refit with a new peak shape); whether it is used, and any user entered
     branching ratio, are kept.
     */
    void setPeak( const std::shared_ptr<const PeakDef> &peak )
    {
      assert( peak );
      if( !peak || (peak == m_peak) )
        return;

      m_peak = peak;
      m_descTxt->setText( descriptionText() );

      // The preview chart is of the old peak; it gets re-made when next shown
      if( m_previewPopup )
      {
        m_previewBtn->removeStyleClass( "active", true );
        removeWidget( m_previewPopup );
        m_previewPopup = nullptr;
      }
    }//void setPeak( const std::shared_ptr<const PeakDef> &peak )


    bool useForEffFit() const
    {
      return m_useForEffCb->isChecked();
    }
    
    void setUse( const bool use )
    {
      m_useForEffCb->setChecked( use );
      if( m_userBr )
        m_userBr->setHidden( !use || m_isBackground );
    }
    
    void setIsBackground( const bool back )
    {
      m_isBackground = back;
      
      //if( m_userBr && back )
      //  m_userBr->setValue( 1.0 );
      
      if( m_userBr )
        m_userBr->setHidden( !m_useForEffCb->isChecked() || m_isBackground );
    }//void setIsBackground( const bool back )
    
    void setBackgroundBeingSubtractedInfo( const bool beingsubtracted, const float background_cps )
    {
      const bool wasSubtractedFrom = !m_backSubTxt->isHidden();
      if( !wasSubtractedFrom && !beingsubtracted )
        return;

      // The rate can change while it stays subtracted (e.g., a background peak is toggled)
      if( beingsubtracted )
      {
        char buffer[64];
        snprintf( buffer, sizeof(buffer)-1, "%.3f", background_cps );
        m_backSubTxt->setText( WString::tr("dp-back-sub-txt").arg(buffer) );
        m_backSubTxt->show();
      }else
      {
        m_backSubTxt->setText( "" );
        m_backSubTxt->hide();
      }
    }
    
    void hidePeakPreview()
    {
      if( m_previewPopup && !m_previewPopup->isHidden() )
      {
        m_previewBtn->removeStyleClass( "active", true );
        m_previewPopup->setHidden( true );
      }
    }//void hidePeakPreview()
    
    void togglePeakPreview( WMouseEvent event )
    {
      //WAnimation animation(WAnimation::AnimationEffect::Pop, WAnimation::Linear, 250 );
      if( m_previewPopup )
      {
        if( m_previewPopup->isHidden() )
        {
          m_previewBtn->addStyleClass( "active" );
          m_previewPopup->setHidden( false );
          m_peakPreviewShow.emit( this );
        }else
        {
          m_previewBtn->removeStyleClass( "active", true );
          m_previewPopup->setHidden( true );
        }
        
        return;
      }//if( m_previewPopup )
      
      try
      {
        if( !m_peak )
          throw runtime_error( "No peak for preview" );
        
        auto peakdeque = make_shared<std::deque<std::shared_ptr<const PeakDef>>>( 1, m_peak );
        vector<shared_ptr<const ReferenceLineInfo>> reflines;  //ToDo: actually fill these out
        const double lower_energy = m_peak->mean() - 0.75*m_peak->roiWidth();
        const double upper_energy = m_peak->mean() + 0.75*m_peak->roiWidth();
        
        const int chart_width_px = 225;
        const int chart_height_px = 125;
        std::shared_ptr<const ColorTheme> theme; //ToDo: actually get this from the InterSpec class...
        
        shared_ptr<WSvgImage> svg
        = PeakSearchGuiUtils::renderChartToSvg( m_summed_meas, peakdeque,
                                               reflines, lower_energy, upper_energy,
                                               chart_width_px, chart_height_px, theme, true );
        if( !svg )
          throw runtime_error( "No preview svg chart" );
        
        stringstream strm;
        svg->write( strm );
        
        auto chartWidget = std::make_unique<WText>( strm.str(), Wt::TextFormat::UnsafeXHTML );
        chartWidget->addStyleClass( "DrfPeakChart" );
        m_previewPopup = addNew<WPopupWidget>( std::move(chartWidget) );

        //ToDo: add a "X" in the corner so users can close the showing window.
      }catch( std::exception & )
      {
        m_previewPopup = addNew<WPopupWidget>( std::make_unique<WText>( WString::tr("dp-no-peak-preview") ) );
      }//try / catch make a chart
      
#if( WT_VERSION < 0x3070000 ) //I'm not sure what version of Wt "wtNoReparent" went away.
      m_previewPopup->setAnchorWidget( m_previewBtn, Wt::Orientation::Vertical );
      m_previewPopup->setJavaScriptMember("wtNoReparent", "true");
      m_previewPopup->show();
#else
      // In Wt 3.7.1, it looks like there is no way to keep the JS from "re-parenting" the
      //  popup-widget when you call positionAtWidget (See positionAtWidget in Wt.js); Wt will
      //  re-parent the widget to the first ancestor of the anchor widget with scrollbars or
      //  something.
      //  This causes our window to then expand to scroll left/right, which is not what we want.
      //  So we'll hack around this by just positioning the popup at the mouse click.
      m_previewPopup->show();
      
      // Positioning taken from WPopupMenu.C
      m_previewPopup->setOffsets(42, Wt::Side::Left | Wt::Side::Top);
      m_previewPopup->setOffsets(-10000, Wt::Side::Left | Wt::Side::Top);
      doJavaScript(WT_CLASS ".positionXY('" + m_previewPopup->id() + "',"
                   + std::to_string(event.window().x) + ","
                   + std::to_string(event.window().y) + ");");
      
      m_previewPopup->setTransient( true, 0 );
      // connecting to WWebWidget::removeStyleClass(...) fails for some reason I cant quite tell why,
      //  and I dont want to use the std::bind(lamda) version for possible life-time issues, so we'll
      //  just remove the "active" style class in JS - has the downside if we then show the chart
      //  again, the "active" style class wont be added since then the C++ and JS are out of sync,
      //  so to fix this up, we'll also add the "active" style class in JS when its shown.  Of
      //  course now the roundtrips from JS -> C++ -> make notable delays, but this is a minor
      //  detail for the moment.
      //m_previewPopup->hidden().connect( boost::bind( &WPushButton::removeStyleClass, m_previewBtn, WString("active"), true ) );
      //m_previewPopup->hidden().connect( std::bind([this](){ m_previewBtn->removeStyleClass("active",true); }));
      m_previewPopup->hidden().connect( this, [btn = m_previewBtn, js = "document.getElementById('" + m_previewBtn->id() + "').classList.remove('active');"](){
        btn->doJavaScript( js );
      } );
      m_previewPopup->shown().connect( this, [btn = m_previewBtn, js = "document.getElementById('" + m_previewBtn->id() + "').classList.add('active');"](){
        btn->doJavaScript( js );
      } );
#endif
      
      m_previewBtn->addStyleClass( "active" );
      m_peakPreviewShow.emit( this );
    }//void togglePeakPreview()
    
  };//class DrfPeak
  
  
  class DrfSpecFileSample : public WPanel
  {
    std::shared_ptr<SpecMeas> m_meas;
    set<int> m_samples;
    double m_livetime;  ///< Summed over the samples and detectors
    double m_realtime;  ///< Summed over the samples; the detectors count at the same time

    WContainerWidget *m_peaks;
    WContainerWidget *m_sources;
    WCheckBox *m_background;
    WText *m_backgroundTxt;
    WCheckBox *m_allNoneSome;
    WText *m_peakCountTxt;  ///< "(using N of M peaks)", in the title bar, after the title
    Wt::Signal<> m_srcInfoUpdated;
    Wt::Signal<DrfPeak *> m_peakPreviewShown;
    Wt::Signal<DrfSpecFileSample *> m_editPeaksRequested;
    DetectorPeakResponse::EffGeometryType m_geometry_type;

    /** The spectrum the peaks are of - the sum over the sample numbers and detectors, if more than one. */
    std::shared_ptr<const SpecUtils::Measurement> m_summedMeas;
    
    void updateTitle()
    {
      if( !m_meas )
        return;
      
      string title;
      
      const vector<string> &detnames = m_meas->detector_names();
      for( const int sample : m_samples )
      {
        for( const string &detname : detnames )
        {
          shared_ptr<const SpecUtils::Measurement> m = m_meas->measurement( sample, detname );
          if( m && !m->title().empty() )
            title = m->title();
        }//
      }//for( const int sample : samples )

      // The title is XHTML: escape the spectrum title and file name, which could have '&', '<', etc.
      title = Wt::Utils::htmlEncode( title );
      const string filename = Wt::Utils::htmlEncode( SpecUtils::filename( m_meas->filename() ) );
      if( m_meas->sample_numbers().size()==1 && !title.empty() )
      {
        title = filename + (filename.empty() ? "" : ": ") + title;
      }else if( m_samples.size() == 1 && !title.empty() )
      {
        title = filename + (filename.empty() ? "" : ": ") + WString::tr("dsfs-sample").toUTF8()
                  + " " + std::to_string(*m_samples.begin()) + ", &quot;" + title + "&quot;";
      }else if( m_samples.size() == 1 && title.empty() )
      {
        title = filename + (filename.empty() ? " " : ":  ") + WString::tr("dsfs-sample").toUTF8()
                + " " + std::to_string(*m_samples.begin());
      }else if( title.empty() )
      {
        title = filename + (filename.empty() ? " " : ":  ") + WString::tr("dsfs-samples").toUTF8() + " {";
        for( auto iter = begin(m_samples); iter != end(m_samples); ++iter )
          title += (iter==begin(m_samples) ? "" : ",") + std::to_string(*iter);
        title += "}";
      }else  //we have a title and multiple sample numbers
      {
        title = filename + ": &quot;" + title + "&quot; " + WString::tr("dsfs-samples").toUTF8() + " {";
        for( auto iter = begin(m_samples); iter != end(m_samples); ++iter )
          title += (iter==begin(m_samples) ? "" : ",") + std::to_string(*iter);
        title += "}";
      }//if / else: choose how to structure the title
      
      //Count the number of peaks being used
      int npeaks = 0, npeaksused = 0;
      
      for( auto w : m_peaks->children() )
      {
        auto p = dynamic_cast<DrfPeak *>( w );
        npeaks += (p ? 1 : 0);
        npeaksused += ((p && p->useForEffFit()) ? 1 : 0);
      }
      
      const WString peakCount = WString::tr("dsfs-using-num-peaks").arg(npeaksused).arg(npeaks);
      if( m_peakCountTxt )
        m_peakCountTxt->setText( peakCount );
      else
        title += peakCount.toUTF8();
      
      if( m_allNoneSome )
      {
        if( npeaksused == npeaks )
          m_allNoneSome->setCheckState( CheckState::Checked );
        else if( npeaksused )
          m_allNoneSome->setCheckState( CheckState::PartiallyChecked );
        else
          m_allNoneSome->setCheckState( CheckState::Unchecked );
      }//if( m_allNoneSome )
      
      setTitle( WString::fromUTF8(title) );

      // A long title is cut short with an ellipsis (see MakeDrf.css), so give it the whole thing as
      //  a tooltip.  WPanel doesnt expose its title widget, but it is the title bar's only other WText.
      for( WWidget *w : titleBarWidget()->children() )
      {
        WText * const titleTxt = dynamic_cast<WText *>( w );
        if( titleTxt && (titleTxt != m_peakCountTxt) )
        {
          titleTxt->addStyleClass( "DrfSpecFileSampleTitle" );
          titleTxt->setToolTip( WString::fromUTF8( plainTitle() ) + peakCount, Wt::TextFormat::Plain );
        }
      }//for( WWidget *w : titleBarWidget()->children() )
    }//void updateTitle()
    
    
    void isBackgroundToggled()
    {
      m_backgroundTxt->setHidden( !m_background->isChecked() );
      m_sources->setHidden( m_background->isChecked() );
      
      for( auto w : m_peaks->children() )
      {
        if( auto p = dynamic_cast<DrfPeak *>( w ) )
        {
          if( p->m_userBr )
            p->setIsBackground( m_background->isChecked() );
        }//
      }//for( auto w : m_peaks->children() )
      
      m_srcInfoUpdated.emit();
    }//void isBackgroundToggled()
    
    
  public:
    DrfSpecFileSample( std::shared_ptr<SpecMeas> meas, set<int> samples,
                      WContainerWidget * /*parent*/ = nullptr )
    : WPanel(),
      m_meas( meas ),
      m_samples( samples ),
      m_livetime( 0.0 ),
      m_realtime( 0.0 ),
      m_peaks( nullptr ),
      m_sources( nullptr ),
      m_background( nullptr ),
      m_backgroundTxt( nullptr ),
      m_allNoneSome( nullptr ),
      m_peakCountTxt( nullptr ),
      m_geometry_type( DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic )
    {
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      
      addStyleClass( "DrfSpecFileSample" );
      
      auto bodyOwned = std::make_unique<WContainerWidget>();
      WContainerWidget *body = bodyOwned.get();
      setCentralWidget( std::move(bodyOwned) );

      m_peaks = body->addNew<WContainerWidget>();

      WContainerWidget *bckgrndDiv = body->addNew<WContainerWidget>();
      bckgrndDiv->addStyleClass( "DrfSpecFileSampleBackground" );
      m_background = bckgrndDiv->addNew<WCheckBox>( WString::tr("dsfs-is-background-cb") );
      m_background->checked().connect( this, &DrfSpecFileSample::isBackgroundToggled );
      m_background->unChecked().connect( this, &DrfSpecFileSample::isBackgroundToggled );
      m_background->setChecked( false );
      m_backgroundTxt = bckgrndDiv->addNew<WText>( WString::tr("dsfs-back-peak-txt") );
      m_backgroundTxt->addStyleClass( "DrfSpecFileSampleBackgroundTxt" );
      m_backgroundTxt->hide();

      m_sources = body->addNew<WContainerWidget>();
      m_sources->addStyleClass( "DrfSampleSources" );
      
      setCollapsible( true );
      
      std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > peaksptr = meas->peaks( samples );
      
      //Make a widget representing sample number combination with peaks in file
      auto peaks = make_shared< deque<shared_ptr<const PeakDef>> >( *peaksptr );
      assert( peaks && !peaks->empty() );
      
      string title;
      //ToDo: The peaks may not belong to all the detectors (the user may have
      //      chosen to not show some detectors)
      const vector<string> &detnames = meas->detector_names();
      for( const int sample : samples )
      {
        for( const string &detname : detnames )
        {
          shared_ptr<const SpecUtils::Measurement> m = meas->measurement( sample, detname );
          if( m && !m->title().empty() )
            title = m->title();
        }//for( const string &detname : detnames )
      }//for( const int sample : samples )

      const MakeDrfCalc::SampleTimes times = MakeDrfCalc::sampleTimes( *meas, samples, detnames );
      m_livetime = times.liveTime;
      m_realtime = times.realTime;
      
      std::shared_ptr<const SpecUtils::Measurement> summed_meas;
      if( samples.size()==1 && detnames.size()==1 )
        summed_meas = meas->measurement( *begin(samples), detnames[0] );
      if( !summed_meas )
        summed_meas = meas->sum_measurements( samples, meas->detector_names(), nullptr );
      m_summedMeas = summed_meas;
      
      //ToDo: in principle, summed_meas->live_time() should equal livetime; should check
      
      int npeaks = 0;
      for( auto peak : *peaks )
      {
        addPeakRow( peak, npeaks );
        ++npeaks;
      }//for( auto peak : *peaks )


      if( npeaks > 1 )
      {
        m_allNoneSome = titleBarWidget()->addNew<WCheckBox>( WString::tr("dsfs-all-peaks-cb") );
        m_allNoneSome->clicked().preventPropagation();
        m_allNoneSome->addStyleClass( "DrfSpecFileAllNoneSomeCb" );
        m_allNoneSome->checked().connect( this, &DrfSpecFileSample::handleUserToggleAllNoneSum );
        m_allNoneSome->unChecked().connect( this, &DrfSpecFileSample::handleUserToggleAllNoneSum );
      }

      WPushButton *editPeaksBtn = titleBarWidget()->addNew<WPushButton>( WString::tr("dsfs-edit-peaks-btn") );
      editPeaksBtn->setStyleClass( "LinkBtn DrfSpecFileEditPeaksBtn" );
      editPeaksBtn->clicked().preventPropagation();
      editPeaksBtn->clicked().connect( this, [this](){ m_editPeaksRequested.emit( this ); } );

      m_peakCountTxt = titleBarWidget()->addNew<WText>();
      m_peakCountTxt->addStyleClass( "DrfSpecFileSampleCount" );

      
      refreshSourcesVisible();
      
      // Now loop over sources and check for information in the remarks about
      // the source - we assume the GADRAS convention for things.
      
      
      auto try_set_info = [meas,samples,db]( MakeDrfSrcDef *srcdef ){
        
        assert( srcdef );
        assert( srcdef->nuclide() );
        assert( !srcdef->nuclide()->isStable() );
        
        // A characterization file records everything about its sources (see
        //  MakeDrfCalc::assembleCalFile); remarks and titles are for files that do not.
        for( const MakeDrfCalc::CalFileSource &recorded : MakeDrfCalc::calFileSources( *meas, samples ) )
        {
          if( recorded.spec.nuclide == srcdef->nuclide() )
          {
            srcdef->setFromSourceSpec( recorded.spec );
            return;
          }
        }//for( loop over the sources the file records for these samples )
        
        string shielding;
        boost::posix_time::ptime activityDate;
        double title_distance = -1.0;
        double distance = -1.0, activity = -1.0, age_at_meas = -1.0;
        
        bool have_set_nuc_info = false;
        
        string srcinfo;
        const vector<string> &dets = meas->detector_names();
        for( const string &det : dets )
        {
          if( have_set_nuc_info )
            break;
          
          for( const int sample : samples )
          {
            if( have_set_nuc_info )
              break;
            
            auto m = meas->measurement(sample, det);
            if( !m )
              continue;
            
            string spectitle = m->title();
            
            //Look for a distance after an '@' in the title. Examples:
            //  "U-232 @ 100 cm, H=100 cm"
            //  "60Co,58.599uCi @ 100cm H=83.5cm"   (the H=... measurement height is not used)
            //  "Background, H=100 cm"              (no distance)
            if( title_distance <= 0.0 )
              title_distance = MakeDrfCalc::distanceFromSpectrumTitle( spectitle );
            
            //ToDo: make this more robust for finding end of the nuclide, like requiring both numbers and letters.
            
            vector<string> remarks = m->remarks();
            if( !spectitle.empty() )
              remarks.push_back( "Source:" + spectitle );
            
            for( string remark : remarks )
            {
              if( !SpecUtils::istarts_with(remark, "Source:") )
                continue;

              remark = remark.substr(7);
              
              SpecUtils::trim( remark );
              
              //Look for a string like "Age= 13y 5d 3s something something something"
              //  sm_timeDurationRegex is anchored with a leading "^" and trailing "$" that would
              //  never match mid-string; strip just those two (it has a "(?!$)" inside to keep).
              string age_regex = PhysicalUnits::sm_timeDurationRegex;
              if( !age_regex.empty() && (age_regex.front() == '^') )
                age_regex.erase( 0, 1 );
              if( !age_regex.empty() && (age_regex.back() == '$') )
                age_regex.pop_back();

              std::smatch mtch;
              std::regex expr( string(".+(Age\\s*\\=\\s*(") + age_regex + ")).*?", std::regex::icase );
                
              if( std::regex_match( remark, mtch, expr ) )
              {
                try
                {
                  age_at_meas = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( mtch[2].str(), srcdef->nuclide()->halfLife );
                }catch( std::exception & )
                {
                  cerr << "Failed to convert '" << mtch[2].str() << "' to an age." << endl;
                }
               
                const string str_to_remove = mtch[1].str();
                const size_t removepos = remark.find( str_to_remove );
                if( removepos != string::npos )
                {
                  remark = remark.substr(0,removepos) + " " + remark.substr( removepos + str_to_remove.length() );
                  cout << "After removing matching substr, string = '" << remark << "'" << endl;
                }else
                {
                  //This shouldnt ever happen right?
                  cerr << "Failed to find regex group '" << str_to_remove << "' in '" << remark << "' - ignoring" << endl;
                }
              }//if( found "age = ..." )
              
              
              
              /*
               //Untested regex equivalent (or maybe a bit stricter) of the above.
               std::smatch shieldmtch;
               std::regex expr( ".+({\\s*[+]?[0-9]*\\.?[0-9]+\\s*,\\s*[+]?[0-9]*\\.?[0-9]+\\s*}).*?" );  //could be optimized, and extended to arbitrary number of floats
               if( std::regex_match( remark, shieldmtch, expr ) )
               {
                 shielding = shieldmtch[1].str();
                 const size_t removepos = remark.find( shielding );
                 if( removepos != string::npos )
                   remark = remark.substr(0,removepos) + " " + remark.substr( removepos + shielding.length() );
               }
               */
              
              
              // This next line wont give a nuclide if there is anything invalid trailing the nuclide (ex, 'Ba133,10uCi')
              const SandiaDecay::Nuclide *nuc = db->nuclide( remark );
              
              size_t commapos = remark.find(',');
              size_t underscorpos = remark.find('_'); //For a source database name like "133BA_<serial number>"
              
              if( !nuc && (commapos != string::npos) )
                nuc = db->nuclide( remark.substr(0,commapos) );
              
              if( !nuc && (underscorpos != string::npos) )
                nuc = db->nuclide( remark.substr(0,underscorpos) );
              
              if( !nuc || (nuc != srcdef->nuclide()) )
                continue;
              
              have_set_nuc_info = true;
              
              const size_t openCurlyPos = remark.find( '{' );
              if( shielding.empty() && (openCurlyPos != string::npos) )
              {
                const size_t closeCurlyPos = remark.find( '}', openCurlyPos );
                if( (closeCurlyPos != string::npos) && ((openCurlyPos+4)<closeCurlyPos) )
                {
                  shielding = remark.substr(openCurlyPos+1, closeCurlyPos-openCurlyPos-1);
                  // Keep what follows the shielding too - MakeDrfSrcDef::toGadrasLikeSourceString
                  //  writes " Age=... Distance=..." after it.
                  remark = remark.substr(0,openCurlyPos) + " " + remark.substr(closeCurlyPos+1);
                  SpecUtils::trim(remark);
                  
                  commapos = remark.find(',');
                  underscorpos = remark.find('_'); //For a source database name like "133BA_<serial number>"
                }
              }//if( source had shielding defined )
              
              
              distance = title_distance;
              
              std::smatch dist_mtch;
              
              // By default PhysicalUnits::sm_distanceRegex has a "^" character at begining, and "$"
              //  character at end - lets get rid of these
              string dist_regex = PhysicalUnits::sm_distanceRegex;
              SpecUtils::ireplace_all( dist_regex, "^", "" );
              SpecUtils::ireplace_all( dist_regex, "$", "" );
              
              // "dist=" or "distance=", as a whole word (so e.g. "Age=" or "H=" isnt taken as a distance)
              std::regex dist_expr( string(".*?\\b((?:dist|distance)\\s*\\=\\s*(") + dist_regex + ")).*?", std::regex::icase );
              
              if( std::regex_match( remark, dist_mtch, dist_expr ) )
              {
                try
                {
                  double trial_distance = PhysicalUnits::stringToDistance( dist_mtch[2].str() );
                  if( trial_distance >= 0.0 && !IsNan(trial_distance) && !IsInf(trial_distance) )
                    distance = trial_distance;
                }catch( std::exception & )
                {
                  cerr << "Failed to convert '" << dist_mtch[2].str() << "' to a distance." << endl;
                }
              }//if( std::regex_match( remark, dist_mtch, dist_expr ) )
              
              
              if( underscorpos != string::npos )
              {
                auto pos = remark.find_first_of( " \t", underscorpos );
                string src_name = remark.substr(0,pos); //fine if pos==string::npos
                SpecUtils::trim( src_name );
                
                for( const SrcLibLineInfo &src : srcdef->lib_srcs_for_nuc() )
                {
                  if( SpecUtils::icontains( src_name, src.m_source_name)  )
                  {
                    activityDate = src.m_activity_date;
                    activity = src.m_activity;
                    break;
                  }
                }//for(
              }//if( maybe a source name from a Source.lib )
              
              if( (commapos < underscorpos) && (activity <= 0.0) )
              {
                //We have something like "133Ba,10uCi"
                //ToDo: There may be multiple nuclides specified, for example:
                //      "232U,10uC{26,10}+137Cs,3.2mC{13,5}" - should handle
                try
                {
                  string activitystr = remark.substr(commapos+1);
                  SpecUtils::trim( activitystr );
                  
                  //search for a positive decimal number foloowed by some letters; take fir occirance
                  std::smatch mtch;
                  std::regex expr( "(\\+?\\s*((\\d+(\\.\\d*)?)|(\\.\\d*))\\s*(?:[Ee][+\\-]?\\d+)?)\\s*([a-zA-Z \\-]+)" );
                  if( std::regex_search( activitystr, mtch, expr ) )
                    activitystr = SpecUtils::trim_copy( mtch[0] );
                  
                  activity = PhysicalUnits::stringToActivity( activitystr );
                }catch( std::exception & )
                {
                }
              }//if( commapos < underscorpos )
            }//for( string remark : m->remarks() )
          }//for( const int sample : samples )
        }//for( const string &det : dets )
        
        if( distance > 0.0 )
          srcdef->setDistance( distance );
        else if( title_distance > 0.0 )
          srcdef->setDistance( title_distance );
        
        if( (activity > 0.0) && activityDate.is_special() )
          srcdef->setActivity( activity );
        else if( activity > 0.0 )
          srcdef->setAssayInfo( activity, activityDate );
        
        if( age_at_meas >= 0.0 )
          srcdef->setAgeAtMeas( age_at_meas );
        
        if( !shielding.empty() )
        {
          try
          {
            vector<float> an_ad;
            SpecUtils::split_to_floats( shielding, an_ad );
            
            if( an_ad.size() >= 2
               && an_ad[0] >= 1.0f && an_ad[0] <= 100.0f
               && an_ad[1] >= 0.0f && an_ad[1] <= GammaInteractionCalc::sm_max_areal_density_g_cm2 )
            {
              srcdef->setShielding( an_ad[0], an_ad[1]*PhysicalUnits::gram/PhysicalUnits::cm2 );
            }
          }catch( std::exception &e )
          {
            cerr << "DrfSpecFileSample: Caught exception setting shielding from '" << shielding << "': " << e.what() << endl;
          }
        }//if( !shielding.empty() )
        
      };// try_set_info lamda
      
      
      bool is_background = false;
      if( samples.size() == 1 )
      {
        for( const string &det : meas->detector_names() )
        {
          for( const int sample : samples )
          {
            auto m = meas->measurement(sample, det);
            if( !m )
              continue;
            
            is_background |= (m->source_type()==SpecUtils::SourceType::Background);
            is_background |= SpecUtils::icontains( m->title(), "back" );
            is_background |= SpecUtils::icontains( m->title(), "bgr" );
          }//for( const int sample : samples )
        }//for( const string &det : dets )
      }//if( samples.size() == 1 )
      
      
      if( is_background )
      {
        m_background->setChecked( true );
        m_backgroundTxt->show();
        m_sources->hide();
      
        for( auto w : m_peaks->children() )
        {
          if( auto p = dynamic_cast<DrfPeak *>( w ) )
            p->setIsBackground( is_background );
        }//for( auto w : m_peaks->children() )
      }else
      {
        for( auto w : m_sources->children() )
        {
          auto src = dynamic_cast<MakeDrfSrcDef *>(w);
          if( src && src->nuclide() )
            try_set_info( src );
        }//for( auto w : m_sources->children() )
      }//if( is_background ) / else
      
    }//DrfSpecFileSample constructor
    
    void handleUserToggleAllNoneSum()
    {
      assert( m_allNoneSome );
      
      bool useAll = true;
      switch( m_allNoneSome->checkState() )
      {
        case Wt::CheckState::Checked:          useAll = true;  break;
        case Wt::CheckState::Unchecked:        useAll = false; break;
        case Wt::CheckState::PartiallyChecked: useAll = false; break;
      }//switch( m_allNoneSome->checkState() )
      
      for( auto w : m_peaks->children() )
      {
        auto p = dynamic_cast<DrfPeak *>( w );
        if( p )
          p->setUse( useAll );
      }//for( auto w : m_peaks->children() )
      
      refreshSourcesVisible();
      storeUseFlags();
    }//void handleUserToggleAllNoneSum()
    
    void setIsEffGeometryType( const DetectorPeakResponse::EffGeometryType type )
    {
      m_geometry_type = type;
      for( auto w : m_sources->children() )
      {
        MakeDrfSrcDef *src = dynamic_cast<MakeDrfSrcDef *>( w );
        if( src )
          src->setIsEffGeometryType( static_cast<int>(type) );
      }//for( auto w : m_sources->children() )
      
      refreshSourcesVisible(); //I dont actually think this is necassary, but JIC
    }//void setIsFixedGeometry( const bool isFixedGeometry )
    
    
    void refreshSourcesVisible()
    {
      //ToDo: order nuclides by some predictable reasonable way, instead of sorted by pointer
      set<const SandiaDecay::Nuclide *> selectedNucs;
      map<const SandiaDecay::Nuclide *,MakeDrfSrcDef *> nucToWidget;
      
      for( auto w : m_peaks->children() )
      {
        auto p = dynamic_cast<DrfPeak *>( w );
        if( p && p->useForEffFit() )
          selectedNucs.insert( p->m_peak->parentNuclide() );
      }
      
      for( auto w : m_sources->children() )
      {
        auto p = dynamic_cast<MakeDrfSrcDef *>( w );
        if( p )
          nucToWidget[p->nuclide()] = p;
      }
      
      // The sources the file records for this spectrum get a widget too, hidden while none of their
      //  peaks are used: so a save keeps them (the spectrum may be one left out of the fit), and
      //  using one of their peaks starts from what the file says, not a blank source
      set<const SandiaDecay::Nuclide *> wantedNucs = selectedNucs;
      map<const SandiaDecay::Nuclide *,MakeDrfCalc::SourceSpec> recorded;
      for( const MakeDrfCalc::CalFileSource &source : MakeDrfCalc::calFileSources( *m_meas, m_samples ) )
      {
        if( source.spec.nuclide && !isBackground() )
        {
          recorded.emplace( source.spec.nuclide, source.spec );
          wantedNucs.insert( source.spec.nuclide );
        }
      }//for( loop over the sources the file records )
      
      for( auto n : wantedNucs )
      {
        if( !nucToWidget.count(n) )
        {
          boost::posix_time::ptime measDate;
          const vector<string> &detNames = m_meas->detector_names();
          for( size_t i = 0; measDate.is_special() && i < detNames.size(); ++i )
          {
            for( const int sample : m_samples )
            {
              auto m = m_meas->measurement( sample, detNames[i] );
              if( m && !SpecUtils::is_special(m->start_time()) )
              {
                measDate = to_ptime(m->start_time());
                break;
              }
            }//for( const int sample : m_samples )
          }//for( size_t i = 0; i < detNames.size(); ++i )
          
          // Wt4: MakeDrfSrcDef has no parent ctor arg, so `new MakeDrfSrcDef(...)` would be orphaned
          //  (leaked + never rendered).  addNew<> constructs and parents it to m_sources.
          MakeDrfSrcDef *src = m_sources->addNew<MakeDrfSrcDef>( n, measDate );
          src->setIsEffGeometryType( static_cast<int>(m_geometry_type) );
          const auto pos = recorded.find( n );
          if( pos != end(recorded) )
            src->setFromSourceSpec( pos->second );
          src->updated().connect( this, [this](){ m_srcInfoUpdated.emit(); } );
          
          nucToWidget[n] = src;
        }//if( we dont have a source widget for a nuclide )
      }//for( auto n : wantedNucs )
      
      for( auto &p : nucToWidget )
        p.second->setHidden( !selectedNucs.count(p.first) );
      
      updateTitle();
      
      m_srcInfoUpdated.emit();
    }//void refreshSourcesVisible()
    
    bool isBackground()
    {
      return m_background->isChecked();
    }
    
    vector<DrfPeak *> peaks()
    {
      vector<DrfPeak *> answer;
      for( auto w : m_peaks->children() )
      {
        auto p = dynamic_cast<DrfPeak *>( w );
        if( p )
          answer.push_back( p );
      }
      
      return answer;
    }//vector<DrfPeak *> peaks()
    
    vector<MakeDrfSrcDef *> sources()
    {
      vector<MakeDrfSrcDef *> answer;
      for( auto w : m_sources->children() )
      {
        auto p = dynamic_cast<MakeDrfSrcDef *>( w );
        if( p )
          answer.push_back( p );
      }
      
      return answer;
    }//vector<MakeDrfSrcDef *> sources()
    
    
    /** Returns only peaks selected for use with a source nuclide. */
    vector<pair<DrfPeak *,MakeDrfSrcDef *>> selected_peak_to_sources()
    {
      vector<pair<DrfPeak *,MakeDrfSrcDef *>> answer;
      
      const auto peakWidgets = peaks();
      const auto sourceWidgets = sources();
      
      for( auto peakw : peakWidgets )
      {
        if( !peakw->useForEffFit() )
          continue;
        
        const auto nuc = peakw->m_peak->parentNuclide();
        
        MakeDrfSrcDef *src = nullptr;
        for( auto sourcew : sourceWidgets )
        {
          if( sourcew->nuclide() == nuc )
          {
            src = sourcew;
            break;
          }
        }//for( auto sourcew : sourceWidgets )
        
        if( src )
          answer.push_back( make_pair(peakw, src) );
      }//for( auto peakw : peakWidgets )
      
      return answer;
    }//vector<pair<DrfPeak *,MakeDrfSrcDef *>> peak_to_sources()
    
    
    void addSourceLibrary( const vector<shared_ptr<const SrcLibLineInfo>> &srcs, 
                          const bool auto_populate )
    {
      for( MakeDrfSrcDef *src : sources() )
        src->addSourceLibrary( srcs, auto_populate );
    }//void addSourceLibrary(...)
    
    
    Wt::Signal<> &srcInfoUpdated(){ return m_srcInfoUpdated; };
    
    std::shared_ptr<const SpecMeas> measurement() { return m_meas; }
    const set<int> &samples(){ return m_samples; }
    double liveTime() const { return m_livetime; }
    double realTime() const { return m_realtime; }

    /** Where this sample is, for messages: "file.n42", or "file.n42, Sample 3" when the file has
     more than one sample.  Plain text. */
    std::string locationLabel() const
    {
      string answer = m_meas ? SpecUtils::filename( m_meas->filename() ) : string();
      if( m_meas && (m_meas->sample_numbers().size() > 1) && !m_samples.empty() )
      {
        const string samples = (m_samples.size() == 1)
                                ? (WString::tr("dsfs-sample").toUTF8() + " " + std::to_string(*begin(m_samples)))
                                : (WString::tr("dsfs-samples").toUTF8() + " " + SpecUtils::sequencesToBriefString(m_samples));
        answer += (answer.empty() ? "" : ", ") + samples;
      }
      return answer;
    }//std::string locationLabel() const

    std::shared_ptr<const SpecUtils::Measurement> summedMeasurement() const { return m_summedMeas; }

    /** The file the peaks are of; non-const, as the peaks may be edited in it. */
    std::shared_ptr<SpecMeas> fileMeasurement() { return m_meas; }

    /** Emitted when the preview chart of one of the peaks is shown. */
    Wt::Signal<DrfPeak *> &peakPreviewShown() { return m_peakPreviewShown; }

    /** Emitted when the user clicks to edit this sample's peaks. */
    Wt::Signal<DrfSpecFileSample *> &editPeaksRequested() { return m_editPeaksRequested; }


    /** Adds a row for `peak`, at position `index` among the peak rows. */
    DrfPeak *addPeakRow( const shared_ptr<const PeakDef> &peak, const int index )
    {
      // Wt4: the DrfPeak ctor ignores its (commented-out) parent arg; insertNew<> constructs and
      //  parents it to m_peaks.
      DrfPeak *p = m_peaks->insertNew<DrfPeak>( index, peak, m_livetime, m_summedMeas );
      p->m_useForEffCb->changed().connect( this, &DrfSpecFileSample::refreshSourcesVisible );
      p->m_useForEffCb->changed().connect( this, &DrfSpecFileSample::storeUseFlags );
      if( p->m_userBr )
      {
        p->m_userBr->changed().connect( this, &DrfSpecFileSample::refreshSourcesVisible );
        p->m_userBr->enterPressed().connect( this, &DrfSpecFileSample::refreshSourcesVisible );
        p->setIsBackground( m_background->isChecked() );
      }
      p->m_peakPreviewShow.connect( this, [this]( DrfPeak *shown ){ m_peakPreviewShown.emit( shown ); } );

      return p;
    }//DrfPeak *addPeakRow(...)


    /** Brings the peak rows up to date with the peaks in the file, after they were edited (see
     MakeDrfPeakEditWindow), then re-fits.

     Edits replace peaks (refits, ROI changes), so a row whose peak is gone takes the new peak it
     became: one with the same source (down to the gamma line), within the row's old ROI - keeping
     whether it is used, and any branching ratio entered.  Rows with no such peak are removed (e.g.,
     the ROI was dragged to nothing, or narrowed so a peak was dropped from it).
     */
    void syncPeaksFromFile()
    {
      const shared_ptr<const SpecMeas> const_meas = m_meas;
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> file_peaks = const_meas->peaks( m_samples );
      vector<shared_ptr<const PeakDef>> unclaimed;
      if( file_peaks )
        unclaimed.insert( end(unclaimed), begin(*file_peaks), end(*file_peaks) );

      const vector<DrfPeak *> rows = peaks();
      vector<DrfPeak *> unmatched_rows;
      for( DrfPeak *row : rows )
      {
        const auto pos = std::find( begin(unclaimed), end(unclaimed), row->m_peak );
        if( pos != end(unclaimed) )
          unclaimed.erase( pos );
        else
          unmatched_rows.push_back( row );
      }//for( DrfPeak *row : rows )

      // Already up to date (e.g., an undo/redo of some other spectrum's peaks): dont re-fit for nothing
      if( unmatched_rows.empty() && unclaimed.empty() )
        return;

      // The energy of the line a peak is assigned to; negative if none.
      auto line_energy = []( const PeakDef &p ) -> double {
        try
        {
          return p.hasSourceGammaAssigned() ? p.gammaParticleEnergy() : -1.0;
        }catch( std::exception & )
        {
          return -1.0;
        }
      };

      // Every (row, peak) pairing that could be right, closest first: a row cant then take the new
      //  peak of a neighbor that is nearer to that neighbor than to it.
      struct Pairing
      {
        double dist;
        size_t row, peak;
      };

      vector<Pairing> pairings;
      for( size_t row_index = 0; row_index < unmatched_rows.size(); ++row_index )
      {
        const PeakDef &old_peak = *unmatched_rows[row_index]->m_peak;
        const double old_line = line_energy( old_peak );

        for( size_t peak_index = 0; peak_index < unclaimed.size(); ++peak_index )
        {
          const PeakDef &p = *unclaimed[peak_index];
          if( (p.parentNuclide() == old_peak.parentNuclide())
             && (p.xrayElement() == old_peak.xrayElement())
             && (p.reaction() == old_peak.reaction())
             && (p.sourceGammaType() == old_peak.sourceGammaType())
             && (fabs( line_energy(p) - old_line ) < 0.01)
             && (p.mean() >= old_peak.lowerX()) && (p.mean() <= old_peak.upperX()) )
          {
            pairings.push_back( { fabs( p.mean() - old_peak.mean() ), row_index, peak_index } );
          }
        }//for( loop over unclaimed peaks )
      }//for( loop over unmatched rows )

      std::stable_sort( begin(pairings), end(pairings),
                        []( const Pairing &lhs, const Pairing &rhs ){ return lhs.dist < rhs.dist; } );

      vector<bool> row_matched( unmatched_rows.size(), false ), peak_taken( unclaimed.size(), false );
      for( const Pairing &pairing : pairings )
      {
        if( row_matched[pairing.row] || peak_taken[pairing.peak] )
          continue;

        unmatched_rows[pairing.row]->setPeak( unclaimed[pairing.peak] );
        row_matched[pairing.row] = peak_taken[pairing.peak] = true;
      }//for( const Pairing &pairing : pairings )

      for( size_t row_index = 0; row_index < unmatched_rows.size(); ++row_index )
      {
        if( !row_matched[row_index] )
          m_peaks->removeWidget( unmatched_rows[row_index] );
      }

      // Peaks no row took - e.g., ones a Cancel put back after their rows were removed - get a row,
      //  in order of energy
      for( size_t peak_index = 0; peak_index < unclaimed.size(); ++peak_index )
      {
        if( peak_taken[peak_index] )
          continue;

        const shared_ptr<const PeakDef> &peak = unclaimed[peak_index];
        const vector<DrfPeak *> current = peaks();
        int index = 0;
        while( (index < static_cast<int>(current.size())) && (current[index]->m_peak->mean() < peak->mean()) )
          ++index;
        addPeakRow( peak, index );
      }//for( loop over unclaimed peaks )

      refreshSourcesVisible(); //updates the title, and emits m_srcInfoUpdated, so the fit is redone
    }//void syncPeaksFromFile()


    /** A plain-text title for the sample (no markup): #locationLabel, then the spectrum title, if any. */
    std::string plainTitle() const
    {
      std::string spectitle;
      for( const int sample : m_samples )
      {
        for( const string &detname : m_meas->detector_names() )
        {
          const shared_ptr<const SpecUtils::Measurement> m = m_meas->measurement( sample, detname );
          if( m && !m->title().empty() )
            spectitle = m->title();
        }
      }//for( const int sample : m_samples )
      SpecUtils::trim( spectitle );

      std::string answer = locationLabel();
      if( !spectitle.empty() )
        answer += (answer.empty() ? "\"" : ", \"") + spectitle + "\"";

      return answer;
    }//std::string plainTitle() const


    /** Replaces peaks of this sample, both in the peak rows and in the file, with the ones they map to
     in `old_to_new`.  If `peak_model` is non-null (i.e., this sample is the displayed foreground), the
     peaks are set through it, so the spectrum chart updates too.  Returns if any peak was replaced.
     */
    bool replacePeaks( const map<shared_ptr<const PeakDef>,shared_ptr<const PeakDef>> &old_to_new,
                       PeakModel * const peak_model )
    {
      bool any_replaced = false;
      for( DrfPeak *peakw : peaks() )
      {
        const auto iter = old_to_new.find( peakw->m_peak );
        if( (iter != end(old_to_new)) && iter->second )
        {
          peakw->setPeak( iter->second );
          any_replaced = true;
        }
      }//for( DrfPeak *peakw : peaks() )

      if( !any_replaced )
        return false;

      // Copy the file's peaks by value, as `setPeaks(...)` refills its deque in place
      const shared_ptr<const SpecMeas> const_meas = m_meas;
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> file_peaks = const_meas->peaks( m_samples );
      vector<shared_ptr<const PeakDef>> updated;
      if( file_peaks )
      {
        for( const shared_ptr<const PeakDef> &peak : *file_peaks )
        {
          const auto iter = old_to_new.find( peak );
          updated.push_back( ((iter != end(old_to_new)) && iter->second) ? iter->second : peak );
        }
      }//if( file_peaks )

      if( peak_model )
        peak_model->setPeaks( updated );
      else
        m_meas->setPeaks( deque<shared_ptr<const PeakDef>>( begin(updated), end(updated) ), m_samples );

      updateTitle();

      return true;
    }//bool replacePeaks(...)


    /** Records whether each peak of a source is used for the efficiency on the peak itself
     (PeakDef::useForDrfIntrinsicEffFit), in the file, so the choice is there when Make Detector
     Response is opened again, and in the saved session.  A peak with no nuclide is left as it is:
     it needs a branching ratio entered here, which is not kept anyway.
     */
    void storeUseFlags()
    {
      map<shared_ptr<const PeakDef>,shared_ptr<const PeakDef>> old_to_new;
      for( DrfPeak *peakw : peaks() )
      {
        const shared_ptr<const PeakDef> &peak = peakw->m_peak;
        if( !peak || !peak->parentNuclide() || !peak->nuclearTransition()
            || (peak->useForDrfIntrinsicEffFit() == peakw->useForEffFit()) )
          continue;

        const shared_ptr<PeakDef> changed = make_shared<PeakDef>( *peak );
        changed->setUseForDrfIntrinsicEffFit( peakw->useForEffFit() );
        old_to_new[peak] = changed;
      }//for( DrfPeak *peakw : peaks() )

      if( old_to_new.empty() )
        return;

      // The displayed foreground's peaks are changed in its PeakModel, in place: nothing displayed
      //  shows the flag, so the chart, and an editor open on a peak, are left be
      InterSpec * const viewer = InterSpec::instance();
      const shared_ptr<PeakModel> peak_model = viewer ? viewer->peakModel() : nullptr;
      const bool is_foreground = peak_model
                  && (viewer->measurment( SpecUtils::SpectrumType::Foreground ) == m_meas)
                  && (viewer->displayedSamples( SpecUtils::SpectrumType::Foreground ) == m_samples);
      if( !is_foreground )
      {
        replacePeaks( old_to_new, nullptr );
        return;
      }

      for( DrfPeak *peakw : peaks() )
      {
        if( !old_to_new.count( peakw->m_peak ) )
          continue;
        try
        {
          peakw->setPeak( peak_model->setPeakUseForDrfIntrinsicEff( peakw->m_peak, peakw->useForEffFit() ) );
        }catch( std::exception &e )
        {
          cerr << "DrfSpecFileSample::storeUseFlags: " << e.what() << endl;
        }
      }//for( DrfPeak *peakw : peaks() )
    }//void storeUseFlags()

  };//class DrfSpecFileSample
  
  
  class DrfSpecFile : public WPanel
  {
    std::shared_ptr<SpecMeas> m_meas;
    WContainerWidget *m_sampleWidgets;
    Wt::Signal<> m_updated;
    
  public:
    DrfSpecFile( std::shared_ptr<SpecMeas> meas,
                WContainerWidget */*parent*/ = nullptr )
      : WPanel(),
        m_meas( meas ),
        m_sampleWidgets( nullptr )
    {
      addStyleClass( "DrfSpecFile" );

      const set<set<int>> sampsWithPeaks = meas->sampleNumsWithPeaks();

      auto bodyOwned = std::make_unique<WContainerWidget>();
      m_sampleWidgets = bodyOwned.get();
      setCentralWidget( std::move(bodyOwned) );

      int nsamples = 0;
      for( const set<int> &peakSamps : sampsWithPeaks )
      {
        std::shared_ptr<const std::deque< std::shared_ptr<const PeakDef> > > peaksptr = meas->peaks( peakSamps );
        if( !peaksptr || peaksptr->empty() )
          continue;

        ++nsamples;
        DrfSpecFileSample *sample = m_sampleWidgets->addNew<DrfSpecFileSample>( meas, peakSamps, nullptr );
        sample->srcInfoUpdated().connect( this, [this](){ m_updated.emit(); } );
      }//for( const set<int> &peakSamps : sampsWithPeaks )
      
      if( nsamples < 2 )
      {
        addStyleClass( "SingleSample" );
      }else
      {
        const string filename = meas->filename();
        if( !filename.empty() )
          setTitle( WString::fromUTF8( Wt::Utils::htmlEncode( filename ) ) ); //the title is XHTML
      }
    }//DrfSpecFile(...)
    
    Wt::Signal<> &updated() { return m_updated; }
    
    vector<DrfSpecFileSample *> fileSamples()
    {
      vector<DrfSpecFileSample *> answer;
      for( auto w : m_sampleWidgets->children() )
      {
        auto p = dynamic_cast<DrfSpecFileSample *>(w);
        if( p )
          answer.push_back( p );
      }
      return answer;
    }//fileSamples()
    
    void setIsEffGeometryType( const DetectorPeakResponse::EffGeometryType type )
    {
      for( DrfSpecFileSample *fs : fileSamples() )
        fs->setIsEffGeometryType( type );
    }//void setIsEffGeometryType( const bool is_fixed_geom )
    
    std::shared_ptr<const SpecMeas> measurement(){ return m_meas; }
  };//class DrfSpecFile


  /** The highest gamma energy (keV) of the spectra of the DrfSpecFile widgets in `files`, or 0. */
  double highestSpectrumEnergy( WContainerWidget * const files )
  {
    double answer = 0.0;
    if( !files )
      return answer;

    for( WWidget * const w : files->children() )
    {
      DrfSpecFile * const file = dynamic_cast<DrfSpecFile *>( w );
      const shared_ptr<const SpecMeas> meas = file ? file->measurement() : nullptr;
      if( !meas )
        continue;
      for( const shared_ptr<const SpecUtils::Measurement> &m : meas->measurements() )
      {
        if( m && (m->num_gamma_channels() > 1) )
          answer = std::max( answer, static_cast<double>( m->gamma_energy_max() ) );
      }
    }//for( WWidget * const w : files->children() )

    return answer;
  }//highestSpectrumEnergy(...)
}//namespace to implement DrfSpecFile and DrfSpecFileSample



MakeDrfWindow::MakeDrfWindow( InterSpec *viewer )
: AuxWindow( WString::tr("window-title-create-drf"),
            (AuxWindowProperties::TabletNotFullScreen
             | AuxWindowProperties::SetCloseable
             | AuxWindowProperties::DisableCollapse
             | AuxWindowProperties::EnableResize
             | AuxWindowProperties::IsModal) ),
  m_tool( nullptr )
{
  const int ww = viewer->renderedWidth();
  const int wh = viewer->renderedHeight();
  if( ww > 100 && wh > 100 )
  {
    const int width = make_drf_dialog_width( ww );
    const int height = ((wh < 420) ? wh : (19*wh)/20 );
    
    resizeWindow( width, height );
    setMinimumSize( std::min(width,720), std::min(height,480) );
  }//if( ww > 100 && wh > 100 )
    
  auto toolOwned = std::make_unique<MakeDrf>( viewer );
  m_tool = toolOwned.get();

  stretcher()->addWidget( std::move(toolOwned), 0, 0 );
  stretcher()->setContentsMargins( 0, 0, 0, 0 );

  AuxWindow::addHelpInFooter( footer(), "make-drf" );

  WPushButton *closeButton = addCloseButtonToFooter( WString::tr("Close") );
  closeButton->clicked().connect( this, &AuxWindow::hide );

  WPushButton *saveAs = footer()->addNew<WPushButton>( WString::tr("md-export-btn") );
  WidgetUtils::applyButtonRole( saveAs, WidgetUtils::ButtonRole::Neutral );
  saveAs->clicked().connect( m_tool, &MakeDrf::requestStoreExport );
  m_tool->farFieldIntrinsicEfficiencyIsValid().connect( saveAs, [saveAs]( bool a1 ){ saveAs->setEnabled( a1 ); } );
  saveAs->disable();

  // No characterization data: build an approximate response by hand in the Modify DRF tool
  WPushButton *noDataBtn = footer()->addNew<WPushButton>( WString::tr("md-make-without-data-btn") );
  WidgetUtils::applyButtonRole( noDataBtn, WidgetUtils::ButtonRole::Neutral );
  noDataBtn->clicked().connect( std::bind( [viewer,this](){
    hide();
    viewer->showDrfModifyWindow( nullptr, true );
  } ) );

  show();
    
  resizeToFitOnScreen();
  centerWindow();
  rejectWhenEscapePressed( false );
  
  m_tool->m_finished.connect( this, &AuxWindow::hide );
}//MakeDrfWindow constructor
  

MakeDrf *MakeDrfWindow::tool()
{
  return m_tool;
}
  


MakeDrf::MakeDrf( InterSpec *viewer )
: WContainerWidget(),
  m_interspec( viewer ),
  m_intrinsicEfficiencyIsValid(),
  m_finished(),
  m_chart( nullptr ),
  m_files( nullptr ),
  m_sidebar( nullptr ),
  m_detSection( nullptr ),
  m_detSectionBody( nullptr ),
  m_detNotUsedTxt( nullptr ),
  m_geomMode( nullptr ),
  m_geomGuidance( nullptr ),
  m_diameterDiv( nullptr ),
  m_mcTool( nullptr ),
  m_geomSeeded( false ),
  m_phoneTabs( nullptr ),
  m_blockSourceUpdates( false ),
  m_detDiameter( nullptr ),
  m_detSetback( nullptr ),
  m_efficiencyMultiple( nullptr ),
  m_geometry( nullptr ),
  m_showFwhmPoints( nullptr ),
  m_fwhmOptionGroup( nullptr ),
  m_fwhmEqnType( nullptr ),
  m_sqrtEqnOrder( nullptr ),
  m_sqrtEqnOrderLabel( nullptr ),
  m_effEqnOrder( nullptr ),
  m_effEqnUnits( nullptr ),
  m_effOptionGroup( nullptr ),
  m_airAttenuate( nullptr ),
  m_summingCb( nullptr ),
  m_summingTauRow( nullptr ),
  m_summingTauEdit( nullptr ),
  m_summingTauFit( nullptr ),
  m_summingTauEntered(),
  m_summingStatus( nullptr ),
  m_summingResult(),
  m_summingError(),
  m_summingPending( false ),
  m_bgMcResponse(),
  m_bgMcKey(),
  m_bgMcRunKey(),
  m_bgMcError(),
  m_bgMcRunId( 0 ),
  m_bgMcRunning( false ),
  m_bgMcCancel(),
  m_bgMcProgress(),
  m_bgMcDelay( nullptr ),
  m_bgMcRow( nullptr ),
  m_bgMcProgressBar( nullptr ),
  m_bgMcText( nullptr ),
  m_mcCurveDrf(),
  m_mcCurveKey(),
  m_fitNeedsDataTxt( nullptr ),
  m_pfpPanel( nullptr ),
  m_chartRangeSet( false ),
  m_statusArea( nullptr ),
  m_statusSummary( nullptr ),
  m_problemList( nullptr ),
  m_intrinsicEffAnswer( nullptr ),
  m_inputProblems{},
  m_fitProblems{},
  m_numPeaksSelected( 0 ),
  m_numPeaksUsed( 0 ),
  m_peaksResolutionType( PeakFitUtils::CoarseResolutionType::Unknown ),
  m_storeAfterGenerationId( -1 ),
  m_storeAfterFit( false ),
  m_fwhmFitId( 0 ),
  m_effEqnFitId( 0 ),
  m_fwhmEqnChi2( -999.9 ),
  m_effEqnChi2( -999.9 ),
  m_effEqnDof( 0 ),
  m_effEqnUserTerms( -1 ),
  m_sqrtEqnUserTerms( -1 ),
  m_effLowerEnergy( 0.0f ),
  m_effUpperEnergy( 0.0f ),
  m_effBirgeScale( 1.0 ),
  m_dataDiameter( 0.0 ),
  m_dataEfficiencyMultiple( 1.0 ),
  m_peakFitDetPrefsGui( nullptr )
{
  assert( m_interspec );
  assert( MaterialDB::instance() );

  wApp->useStyleSheet( "InterSpec_resources/MakeDrf.css" );
  if( m_interspec )
    m_interspec->useMessageResourceBundle( "MakeDrf" );
  
  addStyleClass( "MakeDrf" );
  
  const bool showToolTips = UserPreferences::preferenceValue<bool>("ShowTooltips", m_interspec );
  const bool isPhone = m_interspec->isPhone();

  // ===== Left: the setup sidebar - what the detector is, how to fit, peak fit preferences =====
  //  The scrolling is on an inner div rather than on the layout item: Wt force-sets the size of a
  //  layout item that has a scroll-bar, after which it no longer follows updateSidebarWidth().
  auto sidebarOwned = std::make_unique<WContainerWidget>();
  m_sidebar = sidebarOwned.get();
  m_sidebar->addStyleClass( "MakeDrfSidebar" );
  WContainerWidget *sidebarScroll = m_sidebar->addNew<WContainerWidget>();
  sidebarScroll->addStyleClass( "MakeDrfSidebarScroll" );

  // Adds a "label: widget" row to a two-column form grid
  auto add_form_row = []( WContainerWidget *grid, const WString &label, WFormWidget *input ) -> WLabel * {
    WLabel *l = grid->insertWidget( grid->count() - 1, std::make_unique<WLabel>( label ) );
    l->setBuddy( input );
    return l;
  };

  // --- Detector: just its diameter, or its full geometry ---
  m_detSection = sidebarScroll->addNew<GroupBox>( WString::tr("md-section-detector") );
  m_detSection->addStyleClass( "MakeDrfSection" );
  m_detSectionBody = m_detSection->addNew<WContainerWidget>();

  WContainerWidget *modeRow = m_detSectionBody->addNew<WContainerWidget>();
  modeRow->addStyleClass( "MakeDrfGeomModeRow" );
  m_geomMode = modeRow->addNew<SwitchCheckbox>( WString::tr("md-geom-mode-diameter"),
                                                 WString::tr("md-geom-mode-geometry") );
  m_geomMode->setChecked( false );
  m_geomMode->checked().connect( this, &MakeDrf::handleGeometryModeChanged );
  m_geomMode->unChecked().connect( this, &MakeDrf::handleGeometryModeChanged );
  HelpSystem::attachToolTipOn( modeRow, WString::tr("md-tt-geom-mode"), showToolTips );

  // Tells the user what the "Detector geometry" mode buys them; only shown in diameter mode
  m_geomGuidance = m_detSectionBody->addNew<WText>( WString::tr("md-geom-guidance") );
  m_geomGuidance->addStyleClass( "MakeDrfGeomGuidance" );
  m_geomGuidance->setInline( false );

  m_diameterDiv = m_detSectionBody->addNew<WContainerWidget>();
  m_diameterDiv->addStyleClass( "MakeDrfFormGrid MakeDrfDiameterDiv" );

  auto distValidator = std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex );
  distValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  distValidator->setInvalidNoMatchText( WString::tr("msd-tt-dist-format") );

  m_detDiameter = m_diameterDiv->addNew<WLineEdit>();
  add_form_row( m_diameterDiv, WString::tr("md-det-diam"), m_detDiameter );
  m_detDiameter->setValidator( distValidator );
  m_detDiameter->setText( "2.54 cm" );
  m_detDiameter->changed().connect( this, &MakeDrf::handleSourcesUpdates );
  m_detDiameter->enterPressed().connect( this, &MakeDrf::handleSourcesUpdates );
#if( BUILD_AS_OSX_APP || IOS )
  m_detDiameter->setAttributeValue( "autocorrect", "off" );
  m_detDiameter->setAttributeValue( "spellcheck", "off" );
#endif

  m_detSetback = m_diameterDiv->addNew<WLineEdit>();
  add_form_row( m_diameterDiv, WString::tr("md-det-setback"), m_detSetback );
  m_detSetback->setValidator( distValidator );
  m_detSetback->setPlaceholderText( WString::tr("md-det-setback-ph") );
  m_detSetback->changed().connect( this, &MakeDrf::handleSourcesUpdates );
  m_detSetback->enterPressed().connect( this, &MakeDrf::handleSourcesUpdates );
#if( BUILD_AS_OSX_APP || IOS )
  m_detSetback->setAttributeValue( "autocorrect", "off" );
  m_detSetback->setAttributeValue( "spellcheck", "off" );
#endif
  HelpSystem::attachToolTipOn( m_diameterDiv, WString::tr("md-tt-det-diam"), showToolTips );

  // Full geometry + location support: the same tool the Modify DRF dialog embeds.  Defaults to the
  //  instant measured-curve transfer (no Monte Carlo); the user can pick an MC method and generate.
  auto mcToolOwned = std::make_unique<MakeMcResponseForDrf>( m_interspec, nullptr );
  m_mcTool = mcToolOwned.get();
  m_mcTool->addStyleClass( "MakeDrfMcTool" );
  m_mcTool->setChartHidden( true );
  m_mcTool->setMethod( MakeMcResponseForDrf::Method::CurveTransfer );
  m_mcTool->geometryInput()->setCompact( true );
  m_mcTool->geometryInput()->setDiagramBelow( true );  //the sidebar has no room beside the form
  m_mcTool->setAutoBuildTransfer( false );  //assembleDrf builds it from the fit
  m_mcTool->setAnchorHidden( true );  //assembleDrf anchors the transfer itself
  m_mcTool->setSpectrumMaxEnergyProvider( [this]() -> double { return highestSpectrumEnergy( m_files ); } );
  m_mcTool->geometryChanged().connect( this, &MakeDrf::handleSourcesUpdates );
  m_mcTool->responseGenerated().connect( this, &MakeDrf::setGeneratedMcResponse );
  // The tool drops its result whenever the geometry, method or an option changes; a response held
  //  past that describes some other detector, so let it go too.
  // A run the user asked to store after that ended without a response - cancelled, failed, or
  //  superseded (a method change or restored state bumps the generation id) - is said so, rather
  //  than leave them waiting for a dialog that wont come.  A successful run has a result when
  //  validationChanged(true) comes, and is disarmed by setGeneratedMcResponse before userChanged().
  auto check_store_run = [this](){
    if( m_storeAfterGenerationId < 0 )
      return;
    const bool superseded = (m_storeAfterGenerationId != m_mcTool->generationId());
    if( !superseded && (m_mcTool->isGenerating() || m_mcTool->hasResult()) )
      return;
    m_storeAfterGenerationId = -1;
    passMessage( WString::tr("md-mc-not-stored"), WarningWidget::WarningMsgMedium );
  };//check_store_run

  m_mcTool->validationChanged().connect( this, [this,check_store_run]( const bool valid ){
    if( !valid )
      m_generatedMcResponse.reset();
    check_store_run();
  } );
  m_mcTool->userChanged().connect( this, check_store_run );
  m_detSectionBody->addWidget( std::move(mcToolOwned) );
  m_mcTool->hide();  //diameter mode to start

  // The quick Monte Carlo of the geometry made in the background (see #m_bgMcResponse), and how it
  //  is coming along
  m_bgMcRow = m_detSectionBody->addNew<WContainerWidget>();
  m_bgMcRow->addStyleClass( "MakeDrfBgMcRow" );
  m_bgMcText = m_bgMcRow->addNew<WText>( WString(), TextFormat::Plain );
  m_bgMcText->addStyleClass( "FainterTxt MakeDrfSectionNote" );
  m_bgMcProgressBar = m_bgMcRow->addNew<WProgressBar>();
  m_bgMcProgressBar->addStyleClass( "MakeDrfBgMcProgress" );
  m_bgMcProgressBar->setRange( 0.0, 100.0 );
  m_bgMcProgressBar->hide();
  HelpSystem::attachToolTipOn( m_bgMcRow, WString::tr("md-tt-bgmc"), showToolTips );
  m_bgMcRow->hide();

  m_bgMcDelay = addChild( std::make_unique<WTimer>() );
  m_bgMcDelay->setSingleShot( true );
  m_bgMcDelay->setInterval( std::chrono::milliseconds( 1500 ) );
  m_bgMcDelay->timeout().connect( this, &MakeDrf::startBackgroundMc );

  // A detector file's geometry can be imported from "Diameter only" mode too; doing so switches to
  //  the geometry form, since a full geometry is the point.
  WPushButton *importGeomBtn = m_diameterDiv->addNew<WPushButton>( WString::tr("mmr-import-geom-btn") );
  importGeomBtn->addStyleClass( "LinkBtn MakeDrfImportGeom" );
  importGeomBtn->setToolTip( WString::tr("mmr-tt-import-geom") );
  importGeomBtn->clicked().connect( m_mcTool, &MakeMcResponseForDrf::showImportGeometryDialog );
  m_mcTool->geometryImported().connect( this, [this](){
    if( m_geomMode->isChecked() )
      return;
    m_geomSeeded = true;  //the imported geometry, not one guessed from the diameter
    m_geomMode->setChecked( true );
    handleGeometryModeChanged();
  } );

  // For either description: e.g., a 2x2 CZT array described as one of its crystals.
  WContainerWidget *multipleRow = m_detSectionBody->addNew<WContainerWidget>();
  multipleRow->addStyleClass( "MakeDrfMultipleRow" );
  WLabel *multipleLabel = multipleRow->addNew<WLabel>( WString::tr("md-eff-multiple") );
  m_efficiencyMultiple = multipleRow->addNew<WLineEdit>();
  multipleLabel->setBuddy( m_efficiencyMultiple );
  auto multipleValidator = std::make_shared<WRegExpValidator>( "^\\s*([0-9]+\\.?[0-9]*|\\.[0-9]+)([eE][+-]?[0-9]+)?\\s*$" );
  m_efficiencyMultiple->setValidator( multipleValidator );
  m_efficiencyMultiple->setPlaceholderText( "1" );
  m_efficiencyMultiple->changed().connect( this, &MakeDrf::handleSourcesUpdates );
  m_efficiencyMultiple->enterPressed().connect( this, &MakeDrf::handleSourcesUpdates );
#if( BUILD_AS_OSX_APP || IOS )
  m_efficiencyMultiple->setAttributeValue( "autocorrect", "off" );
  m_efficiencyMultiple->setAttributeValue( "spellcheck", "off" );
#endif
  HelpSystem::attachToolTipOn( multipleRow, WString::tr("md-tt-eff-multiple"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );

  // Fixed-geometry efficiencies dont use the detector description; say so rather than vanish
  m_detNotUsedTxt = m_detSection->addNew<WText>( WString::tr("md-det-not-used-fixed") );
  m_detNotUsedTxt->addStyleClass( "FainterTxt MakeDrfSectionNote" );
  m_detNotUsedTxt->setInline( false );
  m_detNotUsedTxt->hide();

  // --- Efficiency fit ---
  m_effOptionGroup = sidebarScroll->addNew<GroupBox>( WString::tr("md-section-eff") );
  m_effOptionGroup->addStyleClass( "MakeDrfSection" );
  WContainerWidget *effGrid = m_effOptionGroup->addNew<WContainerWidget>();
  effGrid->addStyleClass( "MakeDrfFormGrid" );

  m_effEqnOrder = effGrid->addNew<WComboBox>();
  add_form_row( effGrid, WString::tr("md-lbl-eqn-terms"), m_effEqnOrder );
  m_effEqnOrder->setNoSelectionEnabled( true );
  m_effEqnOrder->changed().connect( this, &MakeDrf::handleEffEqnOrderChange );

  m_effEqnUnits = effGrid->addNew<WComboBox>();
  add_form_row( effGrid, WString::tr("md-lbl-eqn-units"), m_effEqnUnits );
  m_effEqnUnits->addItem( WString::tr("md-eqn-in-kev") );
  m_effEqnUnits->addItem( WString::tr("md-eqn-in-mev") );
  m_effEqnUnits->setCurrentIndex( 1 );
  m_effEqnUnits->changed().connect( this, &MakeDrf::handleSourcesUpdates );

  m_geometry = effGrid->addNew<WComboBox>();
  add_form_row( effGrid, WString::tr("md-lbl-eff-type"), m_geometry );
  m_geometry->addItem( WString::tr("md-geom-intrinsic-eff") );
  m_geometry->addItem( WString::tr("md-geom-fixed-geom") );
  m_geometry->addItem( WString::tr("md-geom-fixed-cm2") );
  m_geometry->addItem( WString::tr("md-geom-fixed-m2") );
  m_geometry->addItem( WString::tr("md-geom-fixed-gram") );
  m_geometry->setCurrentIndex( 0 );
  HelpSystem::attachToolTipOn( m_geometry, WString::tr("md-tt-eff-interpret"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );
  m_geometry->activated().connect( this, &MakeDrf::handleFixedGeometryChanged );

  m_airAttenuate = m_effOptionGroup->addNew<WCheckBox>( WString::tr("md-atten-for-air-cb") );
  m_airAttenuate->setChecked( true );
  m_airAttenuate->setInline( false );
  m_airAttenuate->addStyleClass( "AirAttenCb" );
  m_airAttenuate->checked().connect( this, &MakeDrf::handleSourcesUpdates );
  m_airAttenuate->unChecked().connect( this, &MakeDrf::handleSourcesUpdates );
  HelpSystem::attachToolTipOn( m_airAttenuate, WString::tr("md-tt-atten-for-air"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );

  // Coincidence summing in the calibration spectra (MakeDrfSumming.h): off by default
  m_summingCb = m_effOptionGroup->addNew<WCheckBox>( WString::tr("md-summing-cb") );
  m_summingCb->setChecked( false );
  m_summingCb->setInline( false );
  m_summingCb->addStyleClass( "SummingCorrCb" );
  m_summingCb->checked().connect( this, &MakeDrf::handleSummingOptionsChanged );
  m_summingCb->unChecked().connect( this, &MakeDrf::handleSummingOptionsChanged );
  HelpSystem::attachToolTipOn( m_summingCb, WString::tr("md-tt-summing"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );

  // One pile-up resolving time for the detector, optional: entered, or - when the spectra have sum
  //  peaks it can be fit to - fit to them
  m_summingTauRow = m_effOptionGroup->addNew<WContainerWidget>();
  m_summingTauRow->addStyleClass( "SummingTauRow" );
  m_summingTauRow->addNew<WText>( WString::tr("md-summing-tau-label") )->addStyleClass( "SummingTauLabel" );
  m_summingTauEdit = m_summingTauRow->addNew<WLineEdit>();
  m_summingTauEdit->addStyleClass( "SummingTauEdit" );
  m_summingTauEdit->setAutoComplete( false );
  m_summingTauEdit->setPlaceholderText( WString::tr("md-summing-tau-placeholder") );
  auto tau_validator = std::make_shared<WDoubleValidator>( 0.0, 50.0 );
  tau_validator->setMandatory( false );
  m_summingTauEdit->setValidator( tau_validator );
  m_summingTauEdit->changed().connect( this, &MakeDrf::handleSummingTauEdited );
  m_summingTauEdit->enterPressed().connect( this, &MakeDrf::handleSummingTauEdited );
  m_summingTauRow->addNew<WText>( WString::tr("md-summing-tau-units") )->addStyleClass( "SummingTauUnits" );
  m_summingTauFit = m_summingTauRow->addNew<WCheckBox>( WString::tr("md-summing-tau-fit-n").arg( 0 ) );
  m_summingTauFit->addStyleClass( "SummingTauFit" );
  m_summingTauFit->setChecked( true );  //as the Activity/Shielding fit: fit when there is something to fit to
  m_summingTauFit->checked().connect( this, &MakeDrf::handleSummingOptionsChanged );
  m_summingTauFit->unChecked().connect( this, &MakeDrf::handleSummingOptionsChanged );
  m_summingTauFit->hide();  //until there are sum peaks to fit to
  HelpSystem::attachToolTipOn( m_summingTauRow, WString::tr("md-tt-summing-tau"), showToolTips,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );
  m_summingTauRow->hide();

  m_summingStatus = m_effOptionGroup->addNew<WText>( WString(), TextFormat::Plain );
  m_summingStatus->addStyleClass( "FainterTxt MakeDrfSectionNote SummingStatus" );
  m_summingStatus->setInline( false );
  m_summingStatus->hide();

  m_fitNeedsDataTxt = m_effOptionGroup->addNew<WText>( WString::tr("md-fit-needs-data") );
  m_fitNeedsDataTxt->addStyleClass( "FainterTxt MakeDrfSectionNote" );
  m_fitNeedsDataTxt->setInline( false );

  // --- FWHM fit ---
  m_fwhmOptionGroup = sidebarScroll->addNew<GroupBox>( WString::tr("md-section-fwhm") );
  m_fwhmOptionGroup->addStyleClass( "MakeDrfSection" );
  WContainerWidget *fwhmGrid = m_fwhmOptionGroup->addNew<WContainerWidget>();
  fwhmGrid->addStyleClass( "MakeDrfFormGrid" );

  m_fwhmEqnType = fwhmGrid->addNew<WComboBox>();
  add_form_row( fwhmGrid, WString::tr("md-lbl-fwhm-form"), m_fwhmEqnType );
  m_fwhmEqnType->setNoSelectionEnabled( true );
  for( auto i = DetectorPeakResponse::ResolutionFnctForm(0);
      i < DetectorPeakResponse::ResolutionFnctForm::kNumResolutionFnctForm;
      i = DetectorPeakResponse::ResolutionFnctForm(i+1) )
  {
    switch( i )
    {
      case DetectorPeakResponse::kGadrasResolutionFcn:
        m_fwhmEqnType->addItem( WString::tr("md-fwhm-gadras") );
        break;
        
      case DetectorPeakResponse::kSqrtEnergyPlusInverse:
        m_fwhmEqnType->addItem( "sqrt(A + B*E + C/E)" );
        break;
        
      case DetectorPeakResponse::kConstantPlusSqrtEnergy:
        m_fwhmEqnType->addItem( "A + B*sqrt(E)" );
        break;
        
      case DetectorPeakResponse::kSqrtPolynomial:
        m_fwhmEqnType->addItem( WString::tr("md-sqrt-series") );
        break;
        
      case DetectorPeakResponse::kNumResolutionFnctForm:
        assert( 0 );
        break;
    }//switch( i )
  }//for( loop over DetectorPeakResponse::ResolutionFnctForm )
  m_fwhmEqnType->setCurrentIndex( 0 );
  m_fwhmEqnType->changed().connect( this, &MakeDrf::handleFwhmTypeChanged );

  m_sqrtEqnOrder = fwhmGrid->addNew<WComboBox>();
  m_sqrtEqnOrderLabel = add_form_row( fwhmGrid, WString::tr("md-lbl-eqn-terms"), m_sqrtEqnOrder );
  m_sqrtEqnOrder->setNoSelectionEnabled( true );
  m_sqrtEqnOrder->changed().connect( this, &MakeDrf::handleSqrtEqnOrderChange );
  m_sqrtEqnOrder->hide();
  m_sqrtEqnOrderLabel->hide();

  m_showFwhmPoints = m_fwhmOptionGroup->addNew<WCheckBox>( WString::tr("md-show-fwhm-markers") );
  m_showFwhmPoints->setChecked( true );
  m_showFwhmPoints->setInline( false );
  m_showFwhmPoints->checked().connect( this, &MakeDrf::handleShowFwhmPointsToggled );
  m_showFwhmPoints->unChecked().connect( this, &MakeDrf::handleShowFwhmPointsToggled );

  // --- Peak fit preferences (optional; saved into the DRF).  Collapsed to a one-line summary,
  //  since they are rarely changed, and expand to a tall block when a skew is chosen.
  m_pfpPanel = sidebarScroll->addNew<WPanel>();
  m_pfpPanel->addStyleClass( "MakeDrfPfpPanel" );
  m_peakFitDetPrefsGui = m_pfpPanel->setCentralWidget( std::make_unique<PeakFitDetPrefsGui>( m_interspec, false ) );
  m_pfpPanel->setCollapsible( true );
  m_pfpPanel->setCollapsed( true );
  m_interspec->peakFitDetPrefsChanged().connect( this, &MakeDrf::handlePeakFitPrefsChanged );

  // An undo/redo (e.g., Ctrl-Z of a peak edit made in this tool's peak editor, or before it was
  //  opened) may change the peaks of a displayed spectrum we have rows for - bring the rows up to date.
  UndoRedoManager * const undoRedo = UndoRedoManager::instance();
  if( undoRedo )
  {
    undoRedo->undoOrRedoExecuted().connect( this, [this](){
      if( !m_files )
        return;
      for( WWidget *w : m_files->children() )
      {
        DrfSpecFile * const fileWidget = dynamic_cast<DrfSpecFile *>( w );
        if( fileWidget )
        {
          for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
            sample->syncPeaksFromFile();
        }
      }//for( WWidget *w : m_files->children() )
    } );
  }//if( undoRedo )

  // ===== Right: the chart, the status (problems and the fitted equation), the peaks and sources =====
  auto chartOwned = std::make_unique<DrfChart>();
  m_chart = chartOwned.get();
  m_chart->addStyleClass( "MakeDrfChart" );
  m_chart->setKeepZoomOnUpdate( true );
  m_chart->setShowUnusedPoints( PLOT_UNUSED_EFF_POINTS );
  m_chart->setMinimumSize( WLength::Auto, WLength(160, WLength::Unit::Pixel) );

  auto statusOwned = std::make_unique<WContainerWidget>();
  m_statusArea = statusOwned.get();
  m_statusArea->addStyleClass( "MakeDrfStatus" );
  m_statusSummary = m_statusArea->addNew<WText>( "", Wt::TextFormat::Plain );
  m_statusSummary->addStyleClass( "MakeDrfStatusSummary" );
  m_statusSummary->setInline( false );
  m_problemList = m_statusArea->addNew<WContainerWidget>();
  m_problemList->addStyleClass( "MakeDrfProblems" );
  m_problemList->hide();
  m_intrinsicEffAnswer = m_statusArea->addNew<WText>( WString::fromUTF8(""), Wt::TextFormat::XHTML );
  m_intrinsicEffAnswer->addStyleClass( "MakeDrfEqnAnswer" );
  m_intrinsicEffAnswer->addStyleClass( "SelectAllTxt" );
  m_intrinsicEffAnswer->setInline( false );
  m_intrinsicEffAnswer->hide();

  auto fileHolderOwned = std::make_unique<WContainerWidget>();
  WContainerWidget *fileHolder = fileHolderOwned.get();
  fileHolder->setOverflow( Overflow::Auto, Wt::Orientation::Vertical );
  fileHolder->addStyleClass( "MakeDrfFiles" );
  m_files = fileHolder->addNew<WContainerWidget>();

  WGridLayout *layout = setLayout( std::make_unique<WGridLayout>() );
  layout->setContentsMargins( 0, 0, 0, 0 );
  
  if( isPhone )
  {
    // One thing at a time: setup, then the chart, then the peaks and their sources.  The tabs load
    //  eagerly so a field the status list points at is always there to focus.
    m_phoneTabs = layout->addWidget( std::make_unique<WTabWidget>(), 0, 0 );
    m_phoneTabs->addTab( std::move(sidebarOwned), WString::tr("md-tab-setup"), ContentLoading::Eager );

    auto chartTabOwned = std::make_unique<WContainerWidget>();
    WGridLayout *chartLayout = chartTabOwned->setLayout( std::make_unique<WGridLayout>() );
    chartLayout->setContentsMargins( 0, 0, 0, 0 );
    chartLayout->addWidget( std::move(chartOwned), 0, 0 );
    chartLayout->addWidget( std::move(statusOwned), 1, 0 );
    chartLayout->setRowStretch( 0, 1 );
    m_phoneTabs->addTab( std::move(chartTabOwned), WString::tr("md-tab-chart"), ContentLoading::Eager );

    m_phoneTabs->addTab( std::move(fileHolderOwned), WString::tr("md-mi-peaks-phone"), ContentLoading::Eager );
  }else
  {
    layout->setHorizontalSpacing( 8 );
    layout->addWidget( std::move(sidebarOwned), 0, 0 );

    auto rightOwned = std::make_unique<WContainerWidget>();
    WContainerWidget *rightCol = rightOwned.get();
    rightCol->addStyleClass( "MakeDrfRight" );
    // A CSS flex layout (resize handles in flex layouts need Wt >= 4.15), so the browser does the
    //  sizing, rather than Wt's JavaScript layout.
    WVBoxLayout *rightLayout = rightCol->setLayout( std::make_unique<WVBoxLayout>() );
    rightLayout->setPreferredImplementation( LayoutImplementation::Flex );
    rightLayout->setContentsMargins( 0, 0, 0, 0 );
    rightLayout->setSpacing( 8 );
    rightLayout->addWidget( std::move(chartOwned) );
    rightLayout->addWidget( std::move(statusOwned) );
    rightLayout->addWidget( std::move(fileHolderOwned), 1 );
    fileHolder->setMinimumSize( WLength::Auto, WLength(120, WLength::Unit::Pixel) );

    // The divider between the chart and what is below it can be dragged.  Set once: setting it
    //  again would throw away the height the user dragged to.
    const int wh = m_interspec->renderedHeight();
    const double chart_height = (wh > 100) ? std::clamp( 0.45*(0.95*wh - 110.0), 200.0, 300.0 ) : 300.0;
    rightLayout->setResizable( 0, true );
    // Wt 4.15's flex layout JS replaces the `initialSize` setResizable() would give an item of a
    //  vertical layout with the widgets own height, so set that instead.
    m_chart->setHeight( WLength(chart_height, WLength::Unit::Pixel) );

    layout->addWidget( std::move(rightOwned), 0, 1 );
    layout->setColumnStretch( 1, 1 );
    layout->setRowStretch( 0, 1 );

    updateSidebarWidth();
  }//if( isPhone ) / else
  
  SpecMeasManager *manager = viewer->fileManager();
  SpectraFileModel *measmodel = manager->model();
  
  vector<DrfSpecFile *> added;
  shared_ptr<const SpecMeas> characterization;  //the foreground, if it is one; else the first that is
  const shared_ptr<const SpecMeas> foreground = viewer->measurment( SpecUtils::SpectrumType::Foreground );
  const int nLoadedFiles = measmodel->rowCount();
  for( int filenum = 0; filenum < nLoadedFiles; ++filenum )
  {
    std::shared_ptr<SpectraFileHeader> header = measmodel->fileHeader( filenum );
    if( !header )
      continue;
    
    std::shared_ptr<SpecMeas> meas = header->parseFile();
    if( !meas )
      continue; //JIC
    
    const set<set<int>> sampsWithPeaks = meas->sampleNumsWithPeaks();
    if( sampsWithPeaks.empty() )
      continue;
    
    if( !meas->radItems().empty() && meas->detectorFromFile() && (!characterization || (meas == foreground)) )
      characterization = meas;
    
    //Make a widget representing each file
    DrfSpecFile *fileWidget = m_files->addNew<DrfSpecFile>( meas );
    fileWidget->updated().connect( this, &MakeDrf::handleSourcesUpdates );
    added.push_back( fileWidget );
    

    for( DrfSpecFileSample *fs : fileWidget->fileSamples() )
    {
      fs->peakPreviewShown().connect( this, &MakeDrf::peakPreviewShown );
      fs->editPeaksRequested().connect( this, &MakeDrf::showSamplePeakEditor );
    }

  }//for( loop over opened files )
  
  if( added.size() == 1 )
  {
    added[0]->addStyleClass( "SingleFile" );
    if( !added[0]->title().empty() )
      added[0]->setTitle( "" );
  }
  
  // A saved characterization is picked up where it was left: its sources were set as its file
  //  widget was made, and the detector and fit options are those of the response it has.
  if( characterization )
    seedFromCharacterization( *characterization );
  
  handlePeakFitPrefsChanged();
  updateStatusDisplay();

  //If we directly call handleSourcesUpdates() now, getting the activity
  //  uncertainty will throw an exception because they wont validate.... whatever.
  //  Re-resolve by DOM id rather than capturing `this`: we live in a transient MakeDrfWindow and
  //  `WServer::post` only guarantees the session is alive (same pattern as fitFwhmEqn() below).
  const WidgetUtils::WidgetHandle self( this );
  WServer::instance()->post( wApp->sessionId(), [self](){
    MakeDrf * const drf = self.resolve_as<MakeDrf>();
    if( drf )
      drf->handleSourcesUpdates();
  } );
}//MakeDrf( constructor )


MakeDrf::~MakeDrf()
{
  if( m_bgMcCancel )
    m_bgMcCancel->store( true );  //the run would otherwise go on for nothing

  if( m_saveAsWindow )
    AuxWindow::deleteAuxWindow( m_saveAsWindow.get() );

  if( m_peakEditWindow )
    AuxWindow::deleteAuxWindow( m_peakEditWindow.get() );
}//~MakeDrf()


void MakeDrf::startSaveAs()
{
  Wt::WFlags<AuxWindowProperties> windowprop = (AuxWindowProperties::IsModal
                                               | AuxWindowProperties::PhoneNotFullScreen
                                               | AuxWindowProperties::SetCloseable
                                               | AuxWindowProperties::DisableCollapse);
  if( m_effEqnCoefs.empty() )
  {
    AuxWindow *w = AuxWindow::make( WString::tr("md-err-window-title"), windowprop );
    WText *t = w->contents()->addNew<WText>( WString::tr("md-drf-not-valid"), Wt::TextFormat::XHTML );
    t->setInline( false );
    WPushButton *b = w->footer()->addNew<WPushButton>( WString::tr("Close") );
    WidgetUtils::applyButtonRole( b, WidgetUtils::ButtonRole::Dismiss );
    b->clicked().connect( w, &AuxWindow::hide );
    w->finished().connect( w, [w](Wt::DialogCode){ AuxWindow::deleteAuxWindow( w ); } );
    w->rejectWhenEscapePressed();
    w->show();
    w->centerWindow();
    return;
  }//if( m_effEqnCoefs.empty() )
  
  
  //ToDo: - add download link to CSV/TSV absolute eff file (e.g., for S.M.)
  //      - consider creating a log file for user to see all the details; maybe
  //        put this on a popup of the main widget
  //        Could get most info from const m_chart->currentDataPoints();
  //      - add in a interface to select previously characterized detectors, and
  //        also upload them
  
  if( m_saveAsWindow )
    AuxWindow::deleteAuxWindow( m_saveAsWindow.get() );

  AuxWindow *w = AuxWindow::make( WString::tr("md-export-window-title"), windowprop );
  m_saveAsWindow = w;

  WTable *table = w->contents()->addNew<WTable>();
  table->addStyleClass( "MakeDrfSaveAsTable" );

  WTableCell *cell = table->elementAt(0, 0);
  WLabel *label = cell->addNew<WLabel>( WString::tr("Name") );

  cell = table->elementAt(0, 1);
  WLineEdit *name = cell->addNew<WLineEdit>();
  label->setBuddy( name );
  name->setTextSize( 32 );
  name->setMaxLength( 255 );
  name->setAutoComplete( false );

#if( BUILD_AS_OSX_APP || IOS )
  name->setAttributeValue( "autocorrect", "off" );
  name->setAttributeValue( "spellcheck", "off" );
#endif

  //const char *valid_file_name_regex = "(^(?!\\.)(?!com[0-9]$)(?!con$)(?!lpt[0-9]$)(?!nul$)(?!prn$)[^\\|*\\?\\\\:<>/$\"]*[^\\.\\|*\\?\\\\:<>/$\"]+$";
  const char *valid_file_name_regex = R"MyRegexDelim(^[^\\\/\:\*\?\"\'\,\;\<\>\|]+$)MyRegexDelim";
  auto validatorOwned = std::make_shared<WRegExpValidator>( valid_file_name_regex );
  WRegExpValidator *validator = validatorOwned.get();
  name->setValidator( validatorOwned );

  cell = table->elementAt(0, 2);
  WImage *help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-name"), true,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );

  cell = table->elementAt(1, 0);
  label = cell->addNew<WLabel>( WString::tr("Description") );
  cell = table->elementAt(1, 1);
  cell->setRowSpan( 2 );
  WTextArea *description = cell->addNew<WTextArea>();
  label->setBuddy( description );
  description->setWidth( WLength(97,WLength::Unit::Percentage) );

  cell = table->elementAt(1, 2);
  help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-desc"), true,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );
  
  std::shared_ptr<const SpecMeas> representative_meas;
  
  for( auto w : m_files->children() )
  {
    auto f = dynamic_cast<DrfSpecFile *>( w );
    if( !f )
      continue;
    size_t npeaks = 0;
    for( auto sample : f->fileSamples() )
    {
      for( auto peak : sample->peaks() )
        npeaks += peak->useForEffFit();
    }
    
    if( npeaks )
    {
      representative_meas = f->measurement();
      break;
    }
  }//for( auto w : m_files->children() )

  WCheckBox *def_for_serial_cb = nullptr;
  WCheckBox *def_for_model_cb = nullptr;
  
  int currentRow = table->rowCount();
  if( representative_meas )
  {
    string serial_number = representative_meas->instrument_id();
    
    if( !serial_number.empty() )
    {
      cell = table->elementAt(currentRow, 0);
      cell->setColumnSpan( 2 );
    
      def_for_serial_cb = cell->addNew<WCheckBox>( WString::tr("md-make-default-for-serial-cb").arg(serial_number) );
      cell = table->elementAt(currentRow, 2);
      help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
      help->addStyleClass( "MakeDrfSaveHelp" );
      HelpSystem::attachToolTipOn( help, WString::tr("md-tt-make-default-serial"),
                                  true, HelpSystem::ToolTipPrefOverride::AlwaysShow );
    }//if( serial_number.size() )
    
    string model;
    if( representative_meas->detector_type() == SpecUtils::DetectorType::Unknown )
      model = representative_meas->instrument_model();
    else
      model = detectorTypeToString( representative_meas->detector_type() );
    
    if( !model.empty() )
    {
      currentRow = table->rowCount();
      cell = table->elementAt(currentRow, 0);
      cell->setColumnSpan( 2 );
      def_for_model_cb = cell->addNew<WCheckBox>( WString::tr("md-make-default-for-model-cb").arg(model) );
      cell = table->elementAt(currentRow, 2);
      help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
      help->addStyleClass( "MakeDrfSaveHelp" );
      HelpSystem::attachToolTipOn( help, WString::tr("md-tt-make-default-model"),
                                  true, HelpSystem::ToolTipPrefOverride::AlwaysShow );
    }//if( !model.empty() )
  }//if( representative_meas )
  
  
  currentRow = table->rowCount();
  cell = table->elementAt(currentRow, 0);
  cell->setColumnSpan( 2 );
  auto n42ResourceOwned = std::make_shared<CalFileDownloadResource>( false, this );
  CalFileDownloadResource *n42Resource = n42ResourceOwned.get();
  {
    Wt::WLink lnk( n42ResourceOwned );
    lnk.setTarget( Wt::LinkTarget::NewWindow );
    WAnchor *n42anchor = cell->addNew<WAnchor>( lnk, WString::tr("md-export-n42-anchor") );
    (void)n42anchor;
  }
  cell = table->elementAt(currentRow, 2);
  help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-export-n42"), true,
                  HelpSystem::ToolTipPrefOverride::AlwaysShow );

  currentRow = table->rowCount();
  cell = table->elementAt(currentRow, 0);
  cell->setColumnSpan( 2 );
  auto xmlResourceOwned = std::make_shared<DrfXmlDownloadResource>( this );
  DrfXmlDownloadResource *xmlResource = xmlResourceOwned.get();
  {
    Wt::WLink lnk( xmlResourceOwned );
    lnk.setTarget( Wt::LinkTarget::NewWindow );
    cell->addNew<WAnchor>( lnk, WString::tr("md-export-drf-xml") );
  }
  cell = table->elementAt(currentRow, 2);
  help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-export-drf-xml"), true,
                  HelpSystem::ToolTipPrefOverride::AlwaysShow );

  currentRow = table->rowCount();
  cell = table->elementAt(currentRow, 0);
  cell->setColumnSpan( 2 );
  auto csvResourceOwned = std::make_shared<CsvDrfDownloadResource>( this );
  CsvDrfDownloadResource *csvResource = csvResourceOwned.get();
  {
    Wt::WLink lnk( csvResourceOwned );
    lnk.setTarget( Wt::LinkTarget::NewWindow );
    WAnchor *csvanchor = cell->addNew<WAnchor>( lnk, WString::tr("md-export-as-csv") );
    (void)csvanchor;
  }

  cell = table->elementAt(currentRow, 2);
  help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-export-as-csv"), true,
                  HelpSystem::ToolTipPrefOverride::AlwaysShow );


  currentRow = table->rowCount();
  cell = table->elementAt(currentRow, 0);
  cell->setColumnSpan( 2 );
  auto refSheetResourceOwned = std::make_shared<RefSheetDownloadResource>( this );
  RefSheetDownloadResource *refSheetResource = refSheetResourceOwned.get();
  {
    Wt::WLink lnk( refSheetResourceOwned );
    lnk.setTarget( Wt::LinkTarget::NewWindow );
    WAnchor *refSheetAnchor = cell->addNew<WAnchor>( lnk, WString::tr("md-export-quick-ref") );
    (void)refSheetAnchor;
  }
  cell = table->elementAt(currentRow, 2);
  help = cell->addNew<WImage>( Wt::WLink("InterSpec_resources/images/help_mobile.svg") );
  help->addStyleClass( "MakeDrfSaveHelp" );
  HelpSystem::attachToolTipOn( help, WString::tr("md-tt-export-quick-ref"), true,
                  HelpSystem::ToolTipPrefOverride::AlwaysShow );


  auto updateName = [name,csvResource,n42Resource,refSheetResource,xmlResource](){
    const string drfname = (name->validate() == Wt::ValidationState::Valid) ? name->text().toUTF8()
                                                                            : string();
    n42Resource->setSuggestFileName( drfname );
    csvResource->setSuggestFileName( drfname );
    refSheetResource->setSuggestFileName( drfname );
    xmlResource->setSuggestFileName( drfname );
  };
  
  name->changed().connect( this, updateName );
  name->enterPressed().connect( this, updateName );
  name->blurred().connect( this, updateName );


  auto updateDesc = [description,n42Resource,csvResource,refSheetResource,xmlResource](){
    n42Resource->setDescription( description->text().toUTF8() );
    csvResource->setDescription( description->text().toUTF8() );
    refSheetResource->setDescription( description->text().toUTF8() );
    xmlResource->setDescription( description->text().toUTF8() );
  };

  description->changed().connect( this, updateDesc );
  description->enterPressed().connect( this, updateDesc );
  description->blurred().connect( this, updateDesc );

  
  
  WPushButton *b = w->addCloseButtonToFooter( WString::tr("Cancel") );
  b->clicked().connect( w, &AuxWindow::hide );
  
  // TODO: Need to display messsage to user about how it is saved, how to access it again, and figure out why menus go away for people (maybe only on Windows?) - also should consider not closing AuxWindow - also fix assay date being invalid error (seems to cause uncaught exception).
  auto doSave = [this, w, validator, name, description,
                 def_for_serial_cb, def_for_model_cb,
                 representative_meas ](){
    auto state = validator->validate(name->text()).state();
    if( name->text().empty() || state!=WValidator::State::Valid )
    {
      passMessage( WString::tr("md-det-name-not-valid"), 3 );
      return;
    }
    
    if( m_effEqnCoefs.empty() )
    {
      passMessage( WString::tr("md-eqn-not-valid"), 3 );
      return;
    }
    
    string drfname = name->text().toUTF8();
    string drfdescrip = description->text().toUTF8();
    SpecUtils::trim( drfname );
    SpecUtils::trim( drfdescrip );
    
    std::shared_ptr<DetectorPeakResponse> drf;
    try
    {
      drf = assembleDrf( drfname, drfdescrip );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("md-err-creating-drf").arg(e.what()), 3 );
      return;
    }
    
    try
    {
      storeDrf( m_interspec, drf, true, false );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("md-err-saving-to-db").arg(e.what()), WarningWidget::WarningMsgHigh );
      return;
    }//try / catch
    
    // Not within the try above: what a listener of this does is not the saving
    m_interspec->detectorChanged().emit( drf );
    
    std::shared_ptr<DataBaseUtils::DbSession> sql = m_interspec->sql();
    const Wt::Dbo::ptr<InterSpecUser> &user = m_interspec->user();
    
    // On this (the session) thread: copying the `Dbo::ptr` user is not thread safe.
    if( def_for_serial_cb && def_for_serial_cb->isChecked() && representative_meas )
      DrfSelect::setUserPrefferedDetector( drf, sql, user, UseDrfPref::UseDrfType::UseDetectorSerialNumber,
                                           representative_meas );

    if( def_for_model_cb && def_for_model_cb->isChecked() && representative_meas )
      DrfSelect::setUserPrefferedDetector( drf, sql, user, UseDrfPref::UseDrfType::UseDetectorModelName,
                                           representative_meas );
    
    w->hide();
    
    //m_finished.emit();
    passMessage( WString::tr("md-saved-to-db").arg(drfname), 0 );
  };//auto doSave
  
  WPushButton *save = w->addCloseButtonToFooter( WString::tr("Save"), WidgetUtils::ButtonRole::Affirm );
  save->clicked().connect( this, doSave );
  save->disable();
  
  auto updateSaveBtn = [name,save,validator](){
    bool enable = false;
    switch( validator->validate(name->text()).state() )
    {
      case WValidator::State::Invalid:      enable = false; break;
      case WValidator::State::InvalidEmpty: enable = false; break;
      case WValidator::State::Valid:        enable = !name->text().empty(); break;
    }
    save->setEnabled( enable );
  };
  
  name->validated().connect( this, updateSaveBtn );  //doesnt seem to ever get called...
  //name->changed().connect( this, updateSaveBtn );
  //name->enterPressed().connect( this, updateSaveBtn );
  name->keyPressed().connect( this, updateSaveBtn ); //Uhg, I guess we'll just use this until I figure out whats wrong with above so save button will update in real time
  
  
  w->finished().connect( w, [w](Wt::DialogCode){ AuxWindow::deleteAuxWindow( w ); } );
  w->rejectWhenEscapePressed();
  w->show();
  w->centerWindow();
}//void startSaveAs();


void MakeDrf::storeDrf( InterSpec *interspec, std::shared_ptr<DetectorPeakResponse> drf,
                        const bool addToLibrary, const bool makeActive )
{
  if( !interspec || !drf )
    throw runtime_error( "No detector response to store." );

  // As the Detector Response Select tool stores one: a DRF already there (the same hash) is not added
  //  again, only marked as used now
  if( addToLibrary && !DrfSelect::updateLastUsedTimeOrAddToDb( drf, interspec->user().id(), interspec->sql() ) )
    throw runtime_error( "The detector response could not be written to the database." );

  if( makeActive )
    interspec->detectorChanged().emit( drf );
}//storeDrf(...)


Wt::Signal<bool> &MakeDrf::farFieldIntrinsicEfficiencyIsValid()
{
  return m_intrinsicEfficiencyIsValid;
}


bool MakeDrf::isIntrinsicEfficiencyValid()
{
  return !m_effEqnCoefs.empty();
}//bool MakeDrf::isDrfValid()


/** How far the background Monte Carlo run has got; written by its worker, read on the session thread. */
struct MakeDrf::BackgroundMcProgress
{
  std::atomic<int> nodesDone{ 0 };
  std::atomic<int> nodesTotal{ 0 };

  /** A progress update is posted to the session and not yet shown: no other is posted until it is,
   so a run of many quick nodes does not queue an update for each. */
  std::atomic<bool> updatePosted{ false };
};//struct MakeDrf::BackgroundMcProgress


std::string MakeDrf::mcGeometryKey( const MakeDrfCalc::GeometryChoice &geom )
{
  if( geom.fixedGeometry || !geom.geometry )
    return string();
  return geom.geometry->to_xml_string() + "|" + SpecUtils::printCompact( geom.efficiencyMultiple, 10 );
}//mcGeometryKey(...)


std::string MakeDrf::backgroundMcRunKey( const MakeDrfCalc::GeometryChoice &geom, double &eMin, double &eMax ) const
{
  vector<double> energies;
  for( const MeasuredEffPoint &p : m_measuredPoints.points() )
    energies.push_back( p.energy );
  const pair<double,double> range = CeeLoUtils::monteCarloEnergyRange( energies, highestSpectrumEnergy( m_files ) );
  eMin = range.first;
  eMax = range.second;

  const string key = mcGeometryKey( geom );
  if( key.empty() )
    return key;
  return key + "|" + SpecUtils::printCompact( eMin, 4 ) + "-" + SpecUtils::printCompact( eMax, 4 );
}//backgroundMcRunKey(...)


std::shared_ptr<const ceelo::DetectorResponse> MakeDrf::mcResponseFor( const MakeDrfCalc::GeometryChoice &geom ) const
{
  const string key = mcGeometryKey( geom );
  if( key.empty() )
    return nullptr;

  // One generated with the geometry tool - whose result goes whenever the geometry changes - by any
  //  Monte Carlo method
  if( m_generatedMcResponse && (m_generatedMcResponse->provenance.method != ceelo::ProductionMethod::CurveTransfer) )
    return m_generatedMcResponse;

  if( m_bgMcResponse && (m_bgMcKey == key) )
    return m_bgMcResponse;

  return nullptr;
}//mcResponseFor(...)


void MakeDrf::updateBackgroundMc( const MakeDrfCalc::GeometryChoice &geom )
{
  const string key = mcGeometryKey( geom );
  double e_min = 0.0, e_max = 0.0;
  const string run_key = backgroundMcRunKey( geom, e_min, e_max );
  const bool generated = m_generatedMcResponse
                  && (m_generatedMcResponse->provenance.method != ceelo::ProductionMethod::CurveTransfer);
  const bool tool_running = m_mcTool && m_mcTool->isGenerating();

  // A response made for this geometry, over the energies of the points now there
  const bool have_response = m_bgMcResponse && (m_bgMcKey == key)
                    && (m_bgMcResponse->provenance.valid_e_min_keV <= 1.0001*e_min)
                    && (m_bgMcResponse->provenance.valid_e_max_keV >= 0.9999*e_max);

  if( key.empty() || generated || tool_running )
  {
    // Nothing to make one for, or the geometry tool's response (made, or being made) is the one
    cancelBackgroundMc();
  }else if( !have_response && (run_key != m_bgMcRunKey) )
  {
    // A geometry with no response yet (or points beyond the energies its response covers): wait for
    //  it to stop changing, then make one.  A response of this geometry over fewer energies is used
    //  meanwhile.
    cancelBackgroundMc();
    m_bgMcRunKey = run_key;
    m_bgMcError.clear();
    m_bgMcDelay->start();
  }

  updateBackgroundMcRow();
  updateMcCurve( geom );
}//updateBackgroundMc(...)


void MakeDrf::startBackgroundMc()
{
  MakeDrfCalc::GeometryChoice geom;
  try
  {
    geom = geometryChoice();
  }catch( std::exception & )
  {
    return;
  }

  double e_min = 0.0, e_max = 0.0;
  const string run_key = backgroundMcRunKey( geom, e_min, e_max );
  if( run_key.empty() || (run_key != m_bgMcRunKey) || m_bgMcRunning )
    return;

  // Quick: the on-axis energy backbone only (the ray-traced kernel carries distance and angle), at
  //  1% per node - enough for summing corrections, and to compare with the points
  ceelo::GenerationOptions opts;
  opts.transfer_mode = true;
  opts.n_anchor_angles = 1;
  opts.node_fep_precision = 0.01;
  opts.num_threads = CeeLoUtils::monteCarloThreadCount();
  opts.efficiency_scale = geom.efficiencyMultiple;
  opts.detector_name = "Make Detector Response geometry";
  opts.base_seed = 1;
  CeeLoUtils::setMonteCarloEnergyGrid( opts, *geom.geometry, e_min, e_max );  //see backgroundMcRunKey

  if( m_bgMcCancel )
    m_bgMcCancel->store( true );
  m_bgMcCancel = make_shared<std::atomic<bool>>( false );
  opts.cancel = m_bgMcCancel;

  m_bgMcProgress = make_shared<BackgroundMcProgress>();
  const shared_ptr<BackgroundMcProgress> progress = m_bgMcProgress;
  ++m_bgMcRunId;
  const int run_id = m_bgMcRunId;
  const string sessionId = wApp->sessionId();
  const string widgetId = id();

  opts.node_progress = [progress, sessionId, widgetId, run_id]( const ceelo::NodeProgress &p ){
    progress->nodesDone = p.nodes_done;
    progress->nodesTotal = p.nodes_total;
    if( progress->updatePosted.exchange( true ) )
      return;  //the one already posted will show this node too
    WServer::instance()->post( sessionId, [progress, widgetId, run_id](){
      progress->updatePosted = false;
      MakeDrf * const tool = dynamic_cast<MakeDrf *>( wApp->domRoot()->findById( widgetId ) );
      if( tool )
        tool->backgroundMcProgressed( run_id );
      wApp->triggerUpdate();
    } );
  };

  const ceelo::GeometryDescriptor gd = *geom.geometry;
  auto worker = [gd, opts, sessionId, widgetId, run_id](){
    shared_ptr<ceelo::DetectorResponse> response;
    string error;
    try
    {
      response = ceelo::ResponseGenerator::generate( gd, opts );
    }catch( ceelo::GenerationCancelled & )
    {
      error = "cancelled";
    }catch( std::exception &e )
    {
      error = e.what();
    }

    WServer::instance()->post( sessionId, [widgetId, run_id, response, error](){
      MakeDrf * const tool = dynamic_cast<MakeDrf *>( wApp->domRoot()->findById( widgetId ) );
      if( tool )
        tool->backgroundMcFinished( run_id, response, error );
      wApp->enableUpdates( false );  //balances startBackgroundMc's enableUpdates(true)
      wApp->triggerUpdate();
    } );
  };//worker

  m_bgMcRunning = true;
  wApp->enableUpdates( true );
  boost::asio::post( WServer::instance()->ioService(), worker );
  updateBackgroundMcRow();
}//startBackgroundMc()


void MakeDrf::backgroundMcProgressed( const int runId )
{
  if( runId == m_bgMcRunId )
    updateBackgroundMcRow();
}//backgroundMcProgressed(...)


void MakeDrf::backgroundMcFinished( const int runId, std::shared_ptr<ceelo::DetectorResponse> response,
                                    const std::string &error )
{
  if( runId != m_bgMcRunId )
    return;  //cancelled, or superseded

  m_bgMcRunning = false;
  if( !response || !error.empty() )
  {
    m_bgMcError = error.empty() ? string("no response") : error;
    updateBackgroundMcRow();
    if( summingOptions().enabled )
      handleSourcesUpdates();  //says why there is no correction
    return;
  }

  m_bgMcResponse = response;
  m_bgMcKey = m_bgMcRunKey.substr( 0, m_bgMcRunKey.rfind( '|' ) );  //the geometry part (backgroundMcRunKey)
  m_bgMcRunKey.clear();
  m_bgMcError.clear();

  // The summing correction was waiting for it; the dashed curve can be drawn now either way
  if( summingOptions().enabled )
  {
    handleSourcesUpdates();
  }else
  {
    updateBackgroundMcRow();
    try
    {
      updateMcCurve( geometryChoice() );
    }catch( std::exception & )
    {
    }
  }
}//backgroundMcFinished(...)


void MakeDrf::cancelBackgroundMc()
{
  if( m_bgMcDelay )
    m_bgMcDelay->stop();
  if( m_bgMcCancel )
    m_bgMcCancel->store( true );
  m_bgMcCancel.reset();
  if( m_bgMcRunning )
    ++m_bgMcRunId;  //its result, if it still comes, is not wanted
  m_bgMcRunning = false;
  m_bgMcRunKey.clear();
}//cancelBackgroundMc()


void MakeDrf::updateBackgroundMcRow()
{
  if( !m_bgMcRow )
    return;

  MakeDrfCalc::GeometryChoice geom;
  try
  {
    geom = geometryChoice();
  }catch( std::exception & )
  {
  }
  const string key = mcGeometryKey( geom );
  const bool generated = m_generatedMcResponse
                  && (m_generatedMcResponse->provenance.method != ceelo::ProductionMethod::CurveTransfer);

  // Only for a full geometry, and not once the geometry tool has made its own response
  if( key.empty() || generated || (m_mcTool && m_mcTool->isGenerating()) )
  {
    m_bgMcRow->hide();
    return;
  }

  m_bgMcRow->show();
  if( m_bgMcRunning && m_bgMcProgress )
  {
    const int total = m_bgMcProgress->nodesTotal.load();
    const int done = m_bgMcProgress->nodesDone.load();
    m_bgMcProgressBar->setValue( (total > 0) ? (100.0 * done / total) : 0.0 );
    m_bgMcProgressBar->show();
    m_bgMcText->setText( WString::tr("md-bgmc-running") );
  }else if( !m_bgMcRunKey.empty() && !m_bgMcError.empty() )
  {
    m_bgMcProgressBar->hide();
    m_bgMcText->setText( WString::tr("md-bgmc-failed").arg( m_bgMcError ) );
  }else if( !m_bgMcRunKey.empty() )
  {
    m_bgMcProgressBar->setValue( 0.0 );
    m_bgMcProgressBar->show();
    m_bgMcText->setText( WString::tr("md-bgmc-waiting") );
  }else
  {
    // Done (the dashed curve says so), or nothing to do
    m_bgMcRow->hide();
  }
}//updateBackgroundMcRow()


void MakeDrf::updateMcCurve( const MakeDrfCalc::GeometryChoice &geom )
{
  if( !m_chart )
    return;

  const shared_ptr<const ceelo::DetectorResponse> response = mcResponseFor( geom );

  // The curve is the response's absolute efficiency at the points' typical distance, through the
  //  points' geometry, so it is redrawn when any of them changes
  vector<float> distances;
  for( const MeasuredEffPoint &p : m_measuredPoints.points() )
  {
    if( p.distance > 0.0f )
      distances.push_back( p.distance );
  }
  std::sort( begin(distances), end(distances) );
  const float distance = distances.empty() ? static_cast<float>( 25.0*PhysicalUnits::cm )
                                           : distances[distances.size()/2];
  const string curve_key = response
              ? (std::to_string( reinterpret_cast<std::uintptr_t>(response.get()) ) + "|" + mcGeometryKey( geom )
                 + "|" + SpecUtils::printCompact( distance, 8 ) + "|" + SpecUtils::printCompact( geom.diameter, 8 ))
              : string();
  if( response && (curve_key == m_mcCurveKey) && m_mcCurveDrf )
    return;  //already drawn

  shared_ptr<const DetectorPeakResponse> drf;
  if( response )
  {
    try
    {
      // The simulation as it is: not corrected to the points
      const shared_ptr<const ceelo::DetectorResponse> bare
                  = response->grounding.empty() ? response : CeeLoUtils::withoutGrounding( *response );

      // A DRF of it, to ask its efficiency at a distance; the curve is a placeholder, as the attached
      //  response answers every efficiency query
      MakeDrfCalc::FitResults fit;
      fit.eff.coefs = m_effEqnCoefs.empty() ? vector<float>{ -2.0f } : m_effEqnCoefs;
      fit.effInMeV = isEffEqnInMeV();
      const double e_lo = (bare->provenance.valid_e_min_keV > 0.0) ? bare->provenance.valid_e_min_keV : 35.0;
      const double e_hi = (bare->provenance.valid_e_max_keV > e_lo) ? bare->provenance.valid_e_max_keV : 3000.0;
      fit.lowerEnergy = static_cast<float>( e_lo );
      fit.upperEnergy = static_cast<float>( e_hi );
      fit.geometryType = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
      const shared_ptr<const DetectorPeakResponse> sim_drf
            = MakeDrfCalc::assembleDrf( "simulation", "", MeasuredDrfPoints(), geom, fit,
                                        std::const_pointer_cast<ceelo::DetectorResponse>( bare ) );  //only read

      // The chart's curve is the stored efficiency (an attached response is not drawn), so the
      //  simulation goes to it as energy/efficiency pairs - put on the footing the points are drawn
      //  on, the same way they are: its absolute efficiency at the points' typical distance, through
      //  MakeDrfCalc::intrinsicFitPoints, times the efficiency multiple (the chart is the whole
      //  detector's).
      const size_t num_energies = 150;
      vector<MeasuredEffPoint> sim_points;
      for( size_t i = 0; i < num_energies; ++i )
      {
        const double energy = e_lo * std::pow( e_hi / e_lo, double(i) / (num_energies - 1) );
        MeasuredEffPoint p;
        p.energy = static_cast<float>( energy );
        p.efficiency = static_cast<float>( sim_drf->efficiency( static_cast<float>(energy), distance ) );
        p.fracStatUncert = 0.01f;
        p.distance = distance;
        p.sourceKey = "simulation";
        if( (p.efficiency > 0.0f) && std::isfinite( p.efficiency ) )
          sim_points.push_back( p );
      }//for( loop over energies )

      MeasuredDrfPoints sim_measured;
      sim_measured.setPoints( sim_points );
      const vector<MakeDrfFit::EffFitPoint> intrinsic
                        = MakeDrfCalc::intrinsicFitPoints( sim_measured, geom, /*inMeV=*/false );

      vector<DetectorPeakResponse::EnergyEffPoint> pairs;
      for( const MakeDrfFit::EffFitPoint &fp : intrinsic )
      {
        DetectorPeakResponse::EnergyEffPoint pair;
        pair.energy = fp.energy;
        pair.efficiency = static_cast<float>( geom.efficiencyMultiple * fp.efficiency );
        pairs.push_back( pair );
      }

      if( pairs.size() < 2 )
        throw runtime_error( "the simulation gave no efficiencies" );

      auto curve = make_shared<DetectorPeakResponse>( WString::tr("md-mc-curve-label").toUTF8(), "" );
      curve->setEfficiencyPoints( pairs, static_cast<float>( geom.diameter ), -1.0,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
      drf = curve;
    }catch( std::exception &e )
    {
      cerr << "MakeDrf::updateMcCurve: " << e.what() << endl;
      drf.reset();
    }
  }//if( response )

  if( !drf && !m_mcCurveDrf )
    return;

  m_mcCurveDrf = drf;
  m_mcCurveKey = drf ? curve_key : string();
  m_chart->setReferenceDetector( drf, drf ? WString::tr("md-mc-curve-label") : WString() );
}//updateMcCurve(...)


void MakeDrf::setGeneratedMcResponse( std::shared_ptr<ceelo::DetectorResponse> response )
{
  // The summing factors are computed with a Monte Carlo response's total efficiency
  const bool refit_for_summing = summingOptions().enabled && (response != m_generatedMcResponse)
       && ((response && (response->provenance.method != ceelo::ProductionMethod::CurveTransfer))
           || (m_generatedMcResponse && (m_generatedMcResponse->provenance.method != ceelo::ProductionMethod::CurveTransfer)));

  m_generatedMcResponse = response;

  // A response the geometry tool made is the one used: the background run is not needed (and the
  //  dashed curve follows); without one, the background run may be wanted again
  if( refit_for_summing )
  {
    handleSourcesUpdates();  //updates the background run and the curve too
  }else
  {
    try
    {
      updateBackgroundMc( geometryChoice() );
    }catch( std::exception & )
    {
      updateBackgroundMc( MakeDrfCalc::GeometryChoice() );
    }
  }

  // Only the run "Generate, then store" (or "Store when done") armed: a run the user started
  //  themselves, or the instant transfer rebuilding itself, must not pop up the dialog.
  const bool armed = (m_storeAfterGenerationId >= 0) && m_mcTool
                     && (m_storeAfterGenerationId == m_mcTool->generationId());
  m_storeAfterGenerationId = -1;
  if( armed && response )
  {
    // The re-fit for summing just started has cleared the equation; store what it gives
    if( refit_for_summing && m_summingPending )
      m_storeAfterFit = true;
    else
      startSaveAs();
  }
}//setGeneratedMcResponse(...)


void MakeDrf::requestStoreExport()
{
  m_storeAfterGenerationId = -1;  //this request replaces any earlier one
  m_storeAfterFit = false;

  // Only a Monte-Carlo method has to be generated first; the instant transfer from the measured
  //  curve (the default) is built as the DRF is assembled.
  const bool full_geom = m_mcTool && (m_geometry->currentIndex() == 0) && m_geomMode->isChecked();
  const bool mc_method = full_geom
                && (m_mcTool->selectedMethod() != MakeMcResponseForDrf::Method::CurveTransfer);
  const bool have_mc = m_generatedMcResponse
                && (m_generatedMcResponse->provenance.method != ceelo::ProductionMethod::CurveTransfer);

  if( !mc_method || have_mc || m_effEqnCoefs.empty() )
  {
    startSaveAs();
    return;
  }

  const bool running = m_mcTool->isGenerating();
  const bool can_generate = m_mcTool->generationReady();

  WString body;
  if( running )
    body = WString::tr("md-mc-running-body");
  else if( can_generate )
    body = WString::tr("md-mc-none-body");
  else  //the reason can quote typed text, so is escaped for the XHTML
    body = WString::tr("md-mc-cant-body")
             .arg( Wt::Utils::htmlEncode( m_mcTool->geometryProblem() ) );

  SimpleDialog *dialog = SimpleDialog::make<SimpleDialog>(
                  WString::tr( running ? "md-mc-running-title" : "md-mc-none-title" ), body );

  if( running )
  {
    WPushButton *wait = dialog->addButton( WString::tr("md-mc-store-when-done"),
                                           WidgetUtils::ButtonRole::Affirm );
    wait->clicked().connect( this, [this](){
      // Re-checked: the run may have finished while the dialog was up
      if( m_mcTool->isGenerating() )
      {
        m_storeAfterGenerationId = m_mcTool->generationId();
        passMessage( WString::tr("md-mc-will-store"), WarningWidget::WarningMsgInfo );
      }else
      {
        requestStoreExport();
      }
    } );
  }else if( can_generate )
  {
    WPushButton *generate = dialog->addButton( WString::tr("md-mc-generate-then-store"),
                                               WidgetUtils::ButtonRole::Affirm );
    generate->clicked().connect( this, [this](){
      // Armed to THIS run only: one that never starts must not leave a later one armed
      const bool started = m_mcTool->startGeneration();
      m_storeAfterGenerationId = started ? m_mcTool->generationId() : -1;
      if( started )
      {
        passMessage( WString::tr("md-mc-will-store"), WarningWidget::WarningMsgInfo );
      }else
      {
        passMessage( WString::tr("md-mc-not-started")
                       .arg( Wt::Utils::htmlEncode( m_mcTool->geometryProblem() ) ),
                     WarningWidget::WarningMsgHigh );
      }
    } );
  }//if( running ) / else if( can_generate )

  WPushButton *without = dialog->addButton( WString::tr("md-mc-store-without"),
                                            WidgetUtils::ButtonRole::Neutral );
  without->clicked().connect( this, &MakeDrf::startSaveAs );
  dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
}//void requestStoreExport()


/** What #fitEffEqn needs to correct the points for coincidence summing; copies, so it can be done on
 a worker thread. */
struct MakeDrf::SummingJob
{
  MakeDrfCalc::SummingOptions options;
  bool airAttenuation = true;
  MakeDrfCalc::GeometryChoice geometry;

  /** Everything the DRF the factors are computed with needs, but the efficiency fit. */
  MakeDrfCalc::FitResults fitTemplate;
  std::shared_ptr<const ceelo::DetectorResponse> mcResponse;

  /** The points as measured (in the order made, not sorted), their sources, and for each point the
   index of its spectrum in #spectra and of its peak in that spectrum's SampleInput::peaks. */
  std::vector<MeasuredEffPoint> rawPoints;
  std::vector<MeasuredSourceInfo> sources;
  std::vector<std::pair<size_t,size_t>> rawKeys;
  std::vector<MakeDrfCalc::SummingSpectrum> spectra;
};//struct MakeDrf::SummingJob


/** What the summing correction of a fit gave. */
struct MakeDrf::SummingOutcome
{
  /** Empty if the correction was made; else why not (the fit is then to the points as measured). */
  std::string error;

  MakeDrfCalc::SummingResult result;

  /** Parallel to SummingJob::rawPoints: each point's factor. */
  std::vector<MakeDrfCalc::SummingFactor> pointFactors;

  /** The corrected points (sorted, with their sources), and what the equation was fit to. */
  MeasuredDrfPoints measured;
  std::vector<MakeDrfFit::EffFitPoint> effPoints;
};//struct MakeDrf::SummingOutcome


void MakeDrf::handleSourcesUpdates()
{
  // While the source widgets are being updated in bulk, they are not all in a consistent state
  //  (e.g. some still have their distance input hidden, while m_geometry already says far-field),
  //  so dont look at them until whoever is changing them is done and calls us itself.
  if( m_blockSourceUpdates )
    return;

  size_t numchan = 0;
  vector< std::shared_ptr<const PeakDef> > peaks, fwhm_peaks;  //the peaks used, and the ones the FWHM fit uses

  // Raw per-peak points (absolute efficiency at each source's own distance) and the sources they
  //  came from; per-source keys keep each source's certificate/distance error a common-mode block.
  vector<MeasuredEffPoint> measured_points;
  vector<pair<MakeDrfSrcDef *,MakeDrfCalc::CalSource>> used_sources;  //in the order first used, as read

  const bool is_fixed_geometry = (m_geometry->currentIndex() != 0);

  // What is wrong with the inputs, for the list under the chart: the detector first, then sources
  vector<StatusItem> problems = validateDetectorInputs();
  const bool detector_inputs_ok = std::none_of( begin(problems), end(problems),
                                                []( const StatusItem &i ){ return i.isError; } );

  // How the detector is described (a diameter, or its full geometry)
  string geomErrMsg;
  MakeDrfCalc::GeometryChoice geom_choice;
  try
  {
    geom_choice = geometryChoice();
  }catch( std::exception &e )
  {
    geomErrMsg = e.what();
    if( detector_inputs_ok )  //else validateDetectorInputs() has already said what is wrong
      problems.push_back( makeStatusItem( WString::fromUTF8(geomErrMsg), nullptr, true ) );
  }
  const double diameter = geom_choice.diameter;
  
  const bool doAirAtten = (!is_fixed_geometry && m_airAttenuate->isChecked());
  
  // The background peaks, with the background spectrum each is from; and how many source spectra
  //  there are - messages name the file and sample a source is in, unless there is only the one.
  vector<MakeDrfCalc::BackgroundPeak> backgroundpeaks;
  size_t num_source_samples = 0, num_background_samples = 0;
  for( auto w : m_files->children() )
  {
    auto fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget )
      continue;
    
    numchan = std::max( numchan, fileWidget->measurement()->num_gamma_channels() );
    
    for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
    {
      // A peak shows it is background subtracted only while it is (set below)
      for( DrfPeak *peak : sample->peaks() )
        peak->setBackgroundBeingSubtractedInfo( false, 0.0 );

      if( !sample->isBackground() )
      {
        num_source_samples += 1;
        continue;
      }
      
      for( DrfPeak *peak : sample->peaks() )
      {
        if( !peak->useForEffFit() )
          continue;

        MakeDrfCalc::BackgroundPeak back;
        back.peak = peak->m_peak;
        back.liveTime = sample->liveTime();
        back.spectrum = num_background_samples;
        backgroundpeaks.push_back( back );
      }

      num_background_samples += 1;
    }//for( DrfSpecFileSample *sample : sampleWidgets )
  }//for( auto w : m_files->children()  )

  // A status item for a source: "<b>Na24</b> - file.n42, Sample 2: the problem"
  auto source_item = [num_source_samples]( MakeDrfSrcDef *src, DrfSpecFileSample *sample,
                                           const WString &msg, WFormWidget *field,
                                           const bool is_error ) -> StatusItem {
    const SandiaDecay::Nuclide * const nuc = src ? src->nuclide() : nullptr;
    const string nucname = nuc ? nuc->symbol : WString::tr("msd-non-specified-nuc").toUTF8();
    const string location = (num_source_samples > 1) ? sample->locationLabel() : string();
    const char * const key = location.empty() ? "md-prob-src-noloc" : "md-prob-src";

    StatusItem item;
    item.html = WString::tr(key).arg( "<b>" + Wt::Utils::htmlEncode(nucname) + "</b>" )
                                .arg( Wt::Utils::htmlEncode(location) )
                                .arg( Wt::Utils::htmlEncode(msg.toUTF8()) ).toUTF8();
    item.plain = WString::tr(key).arg( nucname ).arg( location ).arg( msg ).toUTF8();
    item.field = field;
    item.isError = is_error;
    return item;
  };//source_item

  //Go through and make MakeDrfCalc::EffDataPoint points, and also make sure to
  //  indicate which peaks are being background subtracted.
  size_t num_peaks_selected = 0;
  float minenergy = 999999.0f, maxenergy = -9999999.0f;
  vector<MakeDrfCalc::EffDataPoint> datapoints;
  vector<pair<string,float>> datapoint_fit_keys;  //source key and energy of a used point; parallel to `datapoints`
  vector<int> datapoint_raw_index;  //index into `measured_points`, or -1; parallel to `datapoints`

  // For the summing correction: each sample's sources, peaks, and spectrum, and for each of
  //  `measured_points` the sample and peak it is of
  const MakeDrfCalc::SummingOptions summing_options = summingOptions();
  vector<MakeDrfCalc::SummingSpectrum> summing_spectra;
  vector<pair<size_t,size_t>> raw_summing_keys;  //parallel to `measured_points`
  for( auto w : m_files->children()  )
  {
    auto fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget )
      continue;
    
    for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
    {
      if( sample->isBackground() )
        continue;
      
      auto meas = sample->measurement();
      for( auto det : meas->detector_names() )
      {
        for( auto samplenum : sample->samples() )
        {
          auto m = meas->measurement( samplenum, det );
          if( m && m->num_gamma_channels() > 7 )
          { 
            minenergy = std::min( m->gamma_energy_min(), minenergy );
            maxenergy = std::max( m->gamma_energy_max(), maxenergy );
          }
        }
      }//for( auto det : meas->detector_names() )
      

      const vector<pair<DrfPeak *,MakeDrfSrcDef *>> peaks_to_sources = sample->selected_peak_to_sources();
      num_peaks_selected += peaks_to_sources.size();

      // The sample's peaks and sources, as MakeDrfCalc::samplePoints takes them.  A source whose
      //  inputs have a problem is left out, but only it - the other sources in the sample are still
      //  used (save for peaks it would add to).
      const vector<DrfPeak *> sample_peaks = sample->peaks();
      vector<MakeDrfSrcDef *> src_widgets;  //parallel to `input.sources`
      vector<Wt::Core::observing_ptr<WFormWidget>> src_problem_field;  //an unusable source's first problem input
      MakeDrfCalc::SampleInput input;
      input.liveTime = sample->liveTime();
      input.realTime = sample->realTime();

      auto read_source = [&]( MakeDrfSrcDef * const src ) -> MakeDrfCalc::CalSource {
        MakeDrfCalc::CalSource cs;
        cs.nuclide = src->nuclide();

        Wt::Core::observing_ptr<WFormWidget> first_problem;
        for( const MakeDrfSrcDef::InputProblem &p : src->validate() )
        {
          problems.push_back( source_item( src, sample, p.message, p.field, p.blocking ) );
          if( p.blocking && cs.usable )
          {
            cs.usable = false;
            first_problem = p.field;
          }
        }//for( loop over problems with this source )
        src_problem_field.push_back( first_problem );

        if( !cs.usable )
          return cs;

        try
        {
          cs.activity = src->activityAtSpectrumTime();
          cs.fracActivityUncert = src->fractionalActivityUncertainty();
          if( cs.nuclide )
            cs.age = src->ageAtSpectrumTime();
          if( !is_fixed_geometry )
          {
            cs.distance = src->distance();
            cs.distanceUncert = src->distanceUncertainty();
          }

          ShieldingSelect * const shield = src->shielding();
          if( shield && shield->isGenericMaterial() )
          {
            cs.shieldAtomicNumber = shield->atomicNumber();
            cs.shieldArealDensity = shield->arealDensity();
          }else if( shield )
          {
            cs.shieldMaterial = shield->material();
            if( cs.shieldMaterial )
              cs.shieldThickness = shield->thickness();
          }
        }catch( std::exception &e )
        {
          problems.push_back( source_item( src, sample, WString::fromUTF8(e.what()), nullptr, true ) );
          cs.usable = false;
        }//try / catch

        return cs;
      };//read_source lambda

      for( DrfPeak * const drfPeak : sample_peaks )
      {
        MakeDrfCalc::SamplePeak sp;
        sp.peak = drfPeak->m_peak;

        const auto pos = std::find_if( begin(peaks_to_sources), end(peaks_to_sources),
                                [drfPeak]( const pair<DrfPeak *,MakeDrfSrcDef *> &pp ){ return pp.first == drfPeak; } );
        if( pos != end(peaks_to_sources) )
        {
          MakeDrfSrcDef * const src = pos->second;
          const auto src_pos = std::find( begin(src_widgets), end(src_widgets), src );
          sp.source = static_cast<int>( src_pos - begin(src_widgets) );
          if( src_pos == end(src_widgets) )
          {
            src_widgets.push_back( src );
            input.sources.push_back( read_source( src ) );
          }

          // A peak with no nuclide uses the branching ratio the user entered for it
          if( !src->nuclide() && drfPeak->m_userBr
             && (drfPeak->m_userBr->validate() == WValidator::State::Valid) )
            sp.userBr = drfPeak->m_userBr->value();
        }//if( the peak is used, for a source )

        input.peaks.push_back( sp );
      }//for( DrfPeak * const drfPeak : sample_peaks )

      const MakeDrfCalc::SampleResult result = MakeDrfCalc::samplePoints( input, backgroundpeaks, doAirAtten );

      const size_t summing_index = summing_spectra.size();
      if( summing_options.enabled )
      {
        MakeDrfCalc::SummingSpectrum spec;
        spec.input = input;
        spec.spectrum = sample->summedMeasurement();
        spec.label = sample->locationLabel();
        if( spec.label.empty() )
          spec.label = SpecUtils::filename( fileWidget->measurement()->filename() );
        summing_spectra.push_back( std::move(spec) );
      }//if( summing_options.enabled )

      for( const pair<size_t,string> &err : result.sourceErrors )
        problems.push_back( source_item( src_widgets[err.first], sample, WString::fromUTF8(err.second), nullptr, true ) );

      // Peaks left out for each (usable source, unusable source) pair, so one message lists them
      map<pair<size_t,size_t>,vector<double>> interfered_peaks;

      for( const MakeDrfCalc::PeakPoint &pt : result.points )
      {
        DrfPeak * const drfPeak = sample_peaks[pt.peak];
        const std::shared_ptr<const PeakDef> &peak = drfPeak->m_peak;
        const size_t src_index = static_cast<size_t>( input.peaks[pt.peak].source );
        MakeDrfSrcDef * const srcDef = src_widgets[src_index];
        const SandiaDecay::Nuclide * const nuc = srcDef->nuclide();

        char energy_str[32] = { '\0' };
        snprintf( energy_str, sizeof(energy_str), "%.1f", pt.energy );

        pair<string,float> fit_key;  //set for a peak that gives an efficiency point
        int raw_index = -1;          //likewise, its index in `measured_points`
        switch( pt.status )
        {
          case MakeDrfCalc::PeakPoint::Status::NoUserBranchRatio:
            snprintf( energy_str, sizeof(energy_str), "%.2f", peak->mean() );
            problems.push_back( source_item( srcDef, sample, WString::tr("md-err-peak-br").arg(energy_str),
                                             drfPeak->m_userBr, true ) );
            continue;

          case MakeDrfCalc::PeakPoint::Status::NeedsUnusableSource:
            interfered_peaks[{src_index, static_cast<size_t>(pt.interferer)}].push_back( pt.energy );
            continue;

          // The peak gives no efficiency; say why it is not being used rather than drop it silently
          //  (its width is still good for the FWHM fit)
          case MakeDrfCalc::PeakPoint::Status::NoSourceGammas:
            problems.push_back( source_item( srcDef, sample,
                                             WString::tr("md-warn-peak-no-src-gammas").arg(energy_str),
                                             nullptr, false ) );
            break;

          case MakeDrfCalc::PeakPoint::Status::NoNetArea:
            problems.push_back( source_item( srcDef, sample,
                                             WString::tr("md-warn-peak-no-net-area").arg(energy_str),
                                             nullptr, false ) );
            break;

          case MakeDrfCalc::PeakPoint::Status::Used:
          {
            // Per-source keys keep each source's certificate/distance error a common-mode block
            auto used_pos = std::find_if( begin(used_sources), end(used_sources),
                     [srcDef]( const pair<MakeDrfSrcDef *,MakeDrfCalc::CalSource> &u ){ return u.first == srcDef; } );
            if( used_pos == end(used_sources) )
            {
              used_sources.emplace_back( srcDef, input.sources[src_index] );
              used_pos = end(used_sources) - 1;
            }

            MeasuredEffPoint raw = pt.measured;
            raw.sourceKey = (nuc ? nuc->symbol : string("user"))
                            + "#" + std::to_string( used_pos - begin(used_sources) );
            raw.fileName = SpecUtils::filename( fileWidget->measurement()->filename() );
            raw.sampleNumbers = SpecUtils::sequencesToBriefString( sample->samples() );
            fit_key = { raw.sourceKey, raw.energy };
            raw_index = static_cast<int>( measured_points.size() );
            measured_points.push_back( std::move(raw) );
            raw_summing_keys.push_back( { summing_index, pt.peak } );
            break;
          }
        }//switch( pt.status )

        const bool sub_back = (pt.bkgLiveTime > 0.0);
        drfPeak->setBackgroundBeingSubtractedInfo( sub_back, (sub_back ? (pt.bkgArea / pt.bkgLiveTime) : 0.0) );

        MakeDrfCalc::EffDataPoint point = MakeDrfCalc::effDataPoint( pt, input );

        char counts[32] = { '\0' };
        snprintf( counts, sizeof(counts), "%.1f", point.peak_area );
        if( nuc )
        {
          point.source_information = WString::tr("md-peak-counts")
                                      .arg(nuc->symbol)
                                      .arg(energy_str)
                                      .arg(counts)
                                      .toUTF8();
        }else
        {
          point.source_information = WString::tr("md-peak-no-nuc")
                                      .arg(energy_str)
                                      .arg(counts)
                                      .toUTF8();
        }

        if( pt.useForFwhm )
          fwhm_peaks.push_back( peak );
        peaks.push_back( peak );
        datapoints.push_back( point );
        datapoint_fit_keys.push_back( fit_key );
        datapoint_raw_index.push_back( raw_index );
      }//for( const MakeDrfCalc::PeakPoint &pt : result.points )

      for( const auto &interfered : interfered_peaks )
      {
        string energies;
        for( const double energy : interfered.second )
        {
          char buffer[32] = { '\0' };
          snprintf( buffer, sizeof(buffer), "%.1f", energy );
          energies += (energies.empty() ? "" : ", ") + string(buffer);
        }

        const size_t bad_index = interfered.first.second;
        const SandiaDecay::Nuclide * const bad_nuc = src_widgets[bad_index]->nuclide();
        problems.push_back( source_item( src_widgets[interfered.first.first], sample,
                                         WString::tr("md-warn-peak-needs-bad-src")
                                           .arg( energies ).arg( bad_nuc ? bad_nuc->symbol : string() ),
                                         src_problem_field[bad_index].get(), false ) );
      }//for( const auto &interfered : interfered_peaks )
    }//for( DrfSpecFileSample *sample : sampleWidgets )
  }//for( auto w : m_files->children()  )
  
  
  if( maxenergy < minenergy )
  {
    minenergy = 0.0;
    maxenergy = 3000.0;
  }
  
  // The sources table (one entry per calibration source), for the DRFs provenance
  vector<MeasuredSourceInfo> sources;
  for( size_t i = 0; i < used_sources.size(); ++i )
  {
    const MakeDrfCalc::CalSource &cs = used_sources[i].second;
    const string source_key = (cs.nuclide ? cs.nuclide->symbol : string("user")) + "#" + std::to_string( i );

    string assay_info;
    try
    {
      assay_info = used_sources[i].first->assayInfoString();
    }catch( std::exception & )
    {
    }

    sources.push_back( MakeDrfCalc::measuredSourceInfo( cs, source_key, assay_info ) );
  }//for( size_t i = 0; i < used_sources.size(); ++i )

  MeasuredDrfPoints measured;
  try
  {
    measured.setPoints( measured_points );
    measured.setSources( sources );
  }catch( std::exception &e )
  {
    cerr << "handleSourcesUpdates: failed to set measured points: " << e.what() << endl;
  }
  m_measuredPoints = measured;

  // The points the equation is fit to: far-field intrinsic, in the equations energy units
  const bool inMeV = isEffEqnInMeV();
  vector<MakeDrfFit::EffFitPoint> effpoints;
  if( geomErrMsg.empty() && !measured.empty() )
  {
    try
    {
      effpoints = MakeDrfCalc::intrinsicFitPoints( measured, geom_choice, inMeV );
    }catch( std::exception &e )
    {
      geomErrMsg = e.what();
      problems.push_back( makeStatusItem( WString::fromUTF8(geomErrMsg), nullptr, true ) );
    }
  }//if( geomErrMsg.empty() && !measured.empty() )

  m_inputProblems = std::move( problems );
  m_numPeaksSelected = num_peaks_selected;
  m_numPeaksUsed = effpoints.size();
  m_peaksResolutionType = peaks.empty() ? PeakFitUtils::CoarseResolutionType::Unknown
                                        : PeakFitUtils::coarse_resolution_from_peaks( peaks );
  
  
  // The equation term counts on offer follow the number of points.  By default two degrees of
  //  freedom are left (one, for three points), so chi2/dof can say how well the curve describes the
  //  points; a count the user picked is kept, as far as there are points for it.
  const auto update_terms_combo = []( WComboBox *combo, const int npoints, const int max_offered,
                                      const int max_default, const int user_terms ){
    const int num_offered = std::min( npoints, max_offered );
    if( combo->count() != num_offered )
    {
      combo->clear();
      for( int order = 0; order < num_offered; ++order )
        combo->addItem( WString::tr("md-n-fit-pars").arg(order+1) );
    }

    if( num_offered < 1 )
      return;

    const int default_terms = MakeDrfCalc::defaultEquationTerms( npoints, max_default );
    const int terms = (user_terms > 0) ? std::min( user_terms, num_offered ) : default_terms;
    combo->setCurrentIndex( terms - 1 );
  };//update_terms_combo

  update_terms_combo( m_effEqnOrder, static_cast<int>(effpoints.size()), 8, 7, m_effEqnUserTerms );
  update_terms_combo( m_sqrtEqnOrder, static_cast<int>(fwhm_peaks.size()), 6, 5, m_sqrtEqnUserTerms );
  
  m_dataPoints = datapoints;
  m_dataDiameter = diameter;
  m_dataEfficiencyMultiple = geom_choice.efficiencyMultiple;
  m_dataFitKeys = datapoint_fit_keys;
  m_dataRawPointIndex = datapoint_raw_index;
  assert( m_dataFitKeys.size() == m_dataPoints.size() );
  assert( m_dataRawPointIndex.size() == m_dataPoints.size() );

  // The fit point each peak gave (corrected for summing, later, if it is to be)
  assignDataFitPoints( effpoints );

  // The summing correction is made with the fit, on its worker thread; until then there is none
  m_summingResult.reset();
  m_summingError.clear();
  m_summingPending = false;
  shared_ptr<SummingJob> summing_job;
  if( summing_options.enabled && !effpoints.empty() && (m_effEqnOrder->currentIndex() >= 0) )
  {
    if( is_fixed_geometry )
    {
      m_summingError = WString::tr("md-summing-err-fixed-geom").toUTF8();
    }else if( !geom_choice.geometry )
    {
      m_summingError = WString::tr("md-summing-err-need-geom").toUTF8();
    }else if( !mcResponseFor( geom_choice ) )
    {
      // The background Monte Carlo of the geometry is on its way (updateBackgroundMc, below), and
      //  this is all done again when it is in
      m_summingError = m_bgMcError.empty() ? WString::tr("md-summing-err-mc-pending").toUTF8()
                                           : WString::tr("md-summing-err-mc-failed").arg( m_bgMcError ).toUTF8();
    }else
    {
      summing_job = make_shared<SummingJob>();
      summing_job->options = summing_options;
      summing_job->airAttenuation = doAirAtten;
      summing_job->geometry = geom_choice;
      summing_job->fitTemplate = currentFitResults();
      summing_job->fitTemplate.pileupResolvingTime.reset();
      summing_job->mcResponse = mcResponseFor( geom_choice );
      summing_job->rawPoints = measured_points;
      summing_job->sources = sources;
      summing_job->rawKeys = raw_summing_keys;
      summing_job->spectra = std::move( summing_spectra );

      // The random sum-in is a fraction of the area the point came from, after any background subtraction
      for( size_t i = 0; (i < raw_summing_keys.size()) && (i < measured_points.size()); ++i )
      {
        const pair<size_t,size_t> &key = raw_summing_keys[i];
        if( key.first >= summing_job->spectra.size() )
          continue;
        MakeDrfCalc::SummingSpectrum &spec = summing_job->spectra[key.first];
        spec.netAreas.resize( spec.input.peaks.size(), 0.0 );
        if( key.second < spec.netAreas.size() )
          spec.netAreas[key.second] = measured_points[i].peakArea;
      }

      m_summingPending = true;
    }
  }//if( the points are to be corrected for summing )

  // The resolving time can be fit only to sum peaks of the spectra whose two peaks are there too (the
  //  Activity/Shielding fit's first test of one); only then is the choice offered
  size_t num_sum_peaks = 0;
  for( const MakeDrfCalc::SummingSpectrum &spec : (summing_job ? summing_job->spectra : summing_spectra) )
  {
    vector<shared_ptr<const PeakDef>> spec_peaks;
    bool has_source_peak = false;
    for( const MakeDrfCalc::SamplePeak &sp : spec.input.peaks )
    {
      if( sp.peak )
        spec_peaks.push_back( sp.peak );
      has_source_peak = has_source_peak || (sp.peak && (sp.source >= 0));
    }
    if( !has_source_peak )
      continue;
    for( const shared_ptr<const PeakDef> &p : spec_peaks )
    {
      if( p->isSumPeak() && SumPeakUtils::resolve_constituents( *p, spec_peaks, spec.input.liveTime ) )
        ++num_sum_peaks;
    }
  }//for( loop over the spectra )
  m_summingTauFit->setText( WString::tr("md-summing-tau-fit-n").arg( static_cast<int>(num_sum_peaks) ) );
  m_summingTauFit->setHidden( !num_sum_peaks );
  updateSummingTauBox();

  // With nothing to fit the resolving time to (the box is then hidden), the entered one is used
  if( summing_job && !num_sum_peaks )
    summing_job->options.fitResolvingTime = false;

  updateSummingStatus();

  // The quick Monte Carlo of the geometry, and the chart's dashed curve of it
  updateBackgroundMc( (geomErrMsg.empty() && !is_fixed_geometry) ? geom_choice : MakeDrfCalc::GeometryChoice() );

  // fitEffEqn() starts a fit (whose residuals follow) when there are points and terms to fit
  updateChartPoints( !effpoints.empty() && (m_effEqnOrder->currentIndex() >= 0) );
  
  // The fit options stay where they are; only the choices that need data wait for it
  m_effEqnOrder->setDisabled( datapoints.empty() );
  m_sqrtEqnOrder->setDisabled( datapoints.empty() );
  m_fitNeedsDataTxt->setHidden( !datapoints.empty() );
  
  fitEffEqn( effpoints, summing_job );
  fitFwhmEqn( fwhm_peaks );

  updateStatusDisplay();
  
  wApp->triggerUpdate();
}//void handleSourcesUpdates()


void MakeDrf::handleFwhmTypeChanged()
{
  applyFwhmTypeChoice();

  //We could update *just* the FWHM equation like:
  //size_t numchan = 0;
  //vector< std::shared_ptr<const PeakDef> > peaks;
  // ... get peaks and numchan ...
  //fitFwhmEqn( peaks, numchan );
  //But instead we'll be lazy and update everything

  handleSourcesUpdates();
}//void handleFwhmTypeChanged()


void MakeDrf::applyFwhmTypeChoice()
{
  const auto fwhm_form = DetectorPeakResponse::ResolutionFnctForm( m_fwhmEqnType->currentIndex() );
  
  bool valid_fwhm_form = false;
  switch( fwhm_form )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:
    case DetectorPeakResponse::kSqrtEnergyPlusInverse:
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:
    case DetectorPeakResponse::kNumResolutionFnctForm:
      m_sqrtEqnOrder->hide();
      m_sqrtEqnOrderLabel->hide();
      valid_fwhm_form = true;
      break;
      
    case DetectorPeakResponse::kSqrtPolynomial:
      m_sqrtEqnOrder->show();
      m_sqrtEqnOrderLabel->show();
      valid_fwhm_form = true;
      break;
  }//switch( fwhm_form )
  
  assert( valid_fwhm_form );
}//void applyFwhmTypeChoice()


void MakeDrf::handleEffEqnOrderChange()
{
  m_effEqnUserTerms = m_effEqnOrder->currentIndex() + 1;
  handleSourcesUpdates();
}//void handleEffEqnOrderChange()


void MakeDrf::handleSqrtEqnOrderChange()
{
  m_sqrtEqnUserTerms = m_sqrtEqnOrder->currentIndex() + 1;

  //We could update *just* the FWHM equation like:
  //size_t numchan = 0;
  //vector< std::shared_ptr<const PeakDef> > peaks;
  // ... get peaks and numchan ...
  //fitFwhmEqn( peaks, numchan );
  //But instead we'll be lazy and update everything
  
  handleSourcesUpdates();
}//void handleSqrtEqnOrderChange()


void MakeDrf::handleShowFwhmPointsToggled()
{
  m_chart->setShowFwhmPoints( m_showFwhmPoints->isChecked() );
}//void handleShowFwhmPointsToggled()


void MakeDrf::handleFixedGeometryChanged()
{
  applyFixedGeometryChoice();
  handleSourcesUpdates();
}//void handleFixedGeometryChanged()


void MakeDrf::applyFixedGeometryChoice()
{
  const bool is_fixed_geom = (m_geometry->currentIndex() != 0);

  // Fixed-geometry efficiencies dont use the detectors size or shape, nor the air between it and
  //  the source; say so, rather than have those inputs vanish.
  m_detSectionBody->setHidden( is_fixed_geom );
  m_detNotUsedTxt->setHidden( !is_fixed_geom );
  m_airAttenuate->setDisabled( is_fixed_geom );
  m_summingCb->setDisabled( is_fixed_geom );  //only made for sources at a distance
  updateSidebarWidth();
  
  DetectorPeakResponse::EffGeometryType geom_type = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  switch( m_geometry->currentIndex() )
  {
    case 0: geom_type = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;   break;
    case 1: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;   break;
    case 2: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2;  break;
    case 3: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2;   break;
    case 4: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram; break;
    default: assert( 0 ); break;
  }//switch( m_geometry->currentIndex() )
  
  // Go through all the sources and set distances visible/hidden.
  //  Each source emits "updated" as we change it, which would re-enter handleSourcesUpdates()
  //  while the sources we havent gotten to yet still show the previous geometrys inputs - so
  //  block those updates; the caller does the single re-fit.
  {
    const BlockSourceUpdates block( m_blockSourceUpdates );

    for( auto w : m_files->children() )
    {
      DrfSpecFile *fileWidget = dynamic_cast<DrfSpecFile *>( w );
      if( fileWidget )
        fileWidget->setIsEffGeometryType( geom_type );
    }//for( auto w : m_files->children() )
  }
}//void applyFixedGeometryChoice()


void MakeDrf::handleGeometryModeChanged()
{
  applyGeometryModeChoice();
  handleSourcesUpdates();
}//handleGeometryModeChanged()


void MakeDrf::applyGeometryModeChoice()
{
  const bool full = m_geomMode->isChecked();

  if( full && !m_geomSeeded )
  {
    // Carry the diameter/setback over into the geometry form, once
    double diam = 0.0;
    try{ diam = PhysicalUnits::stringToDistance( m_detDiameter->text().toUTF8() ); }catch( std::exception & ){}
    m_mcTool->geometryInput()->seedFromDiameter( diam, enteredSetback(), detectorTypeHint() );
    m_geomSeeded = true;
  }else if( !full )
  {
    // ...and back-fill the diameter and setback from the geometry: its active crystal face, which is
    //  what a DRF fit to this geometry would state (see #geometryChoice) - else the entered crystal
    //  diameter, for a form not yet complete enough to describe a detector.
    double d = 0.0, setback = -1.0;
    try
    {
      if( m_mcTool->geometryValid() )
      {
        const ceelo::GeometryDescriptor gd = m_mcTool->geometryDescriptor();
        d = 2.0 * CeeLoUtils::activeFaceRadius( gd ) * PhysicalUnits::cm;
        setback = CeeLoUtils::activeFaceSetback( gd ) * PhysicalUnits::cm;
      }
    }catch( std::exception & )
    {
      d = 0.0;
      setback = -1.0;
    }

    if( !(d > 0.0) )
      d = m_mcTool->geometryInput()->enteredDiameter();
    if( d > 0.0 )
      m_detDiameter->setText( WString::fromUTF8( PhysicalUnits::printToBestLengthUnits(d) ) );
    if( setback >= 0.0 )
      m_detSetback->setText( (setback > 0.0)
                  ? WString::fromUTF8( PhysicalUnits::printToBestLengthUnitsCompact( setback, 4 ) ) : WString() );
  }

  m_diameterDiv->setHidden( full );
  m_mcTool->setHidden( !full );
  m_geomGuidance->setHidden( full );

  // The geometry form needs a wider sidebar; the chart keeps whatever height the user gave it.
  updateSidebarWidth();
}//applyGeometryModeChoice()


void MakeDrf::seedFromCharacterization( const SpecMeas &file )
{
  // The response the file itself has - not one chosen for it since
  const shared_ptr<const DetectorPeakResponse> drf = file.detectorFromFile();
  if( !drf || !drf->isValid() || file.radItems().empty() )
    return;

  // Only a response that was made from the file's own spectra and sources: not, say, the default
  //  response of the detector model, on a file whose items are something else
  const shared_ptr<const MeasuredDrfPoints> measured_points = drf->measuredPoints();
  const MakeDrfCalc::CalFileContents contents = MakeDrfCalc::parseCalFile( file );
  if( !contents.sourcesFromItems || !measured_points || measured_points->empty() )
    return;

  // Nothing is fit until everything is set; the caller re-fits
  const BlockSourceUpdates block( m_blockSourceUpdates );

  try
  {
    int geom_index = 0;
    switch( drf->geometryType() )
    {
      case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
      case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
        geom_index = 0;
        break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:   geom_index = 1; break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:  geom_index = 2; break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:   geom_index = 3; break;
      case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram: geom_index = 4; break;
    }//switch( drf->geometryType() )

    m_geometry->setCurrentIndex( geom_index );
    applyFixedGeometryChoice();

    if( geom_index == 0 )
    {
      const bool full = (m_mcTool && drf->monteCarloGeometry());
      if( full )
      {
        m_mcTool->geometryInput()->seedFromDrf( drf );
        m_geomSeeded = true;
      }

      m_geomMode->setChecked( full );
      applyGeometryModeChoice();

      if( !full )
      {
        m_detDiameter->setText( WString::fromUTF8( PhysicalUnits::printToBestLengthUnitsCompact( drf->detectorDiameter(), 7 ) ) );
        const double setback = drf->detectorSetback();
        m_detSetback->setText( (setback > 0.0)
                    ? WString::fromUTF8( PhysicalUnits::printToBestLengthUnitsCompact( setback, 7 ) ) : WString() );
      }
    }//if( a far-field response )

    const double multiple = drf->efficiencyMultiple();
    m_efficiencyMultiple->setText( (multiple != 1.0) ? WString::fromUTF8( SpecUtils::printCompact( multiple, 8 ) )
                                                     : WString() );

    if( drf->efficiencyFcnType() == DetectorPeakResponse::kExpOfLogPowerSeries )
    {
      const bool in_mev = (drf->efficiencyEnergyUnits() > 10.0f*static_cast<float>(PhysicalUnits::keV));
      m_effEqnUnits->setCurrentIndex( in_mev ? 1 : 0 );
      m_effEqnUserTerms = static_cast<int>( drf->efficiencyExpOfLogsCoeffs().size() );
    }

    if( drf->hasResolutionInfo()
        && (drf->resolutionFcnType() != DetectorPeakResponse::kNumResolutionFnctForm) )
    {
      m_fwhmEqnType->setCurrentIndex( static_cast<int>( drf->resolutionFcnType() ) );
      if( drf->resolutionFcnType() == DetectorPeakResponse::kSqrtPolynomial )
        m_sqrtEqnUserTerms = static_cast<int>( drf->resolutionFcnCoefficients().size() );
      applyFwhmTypeChoice();
    }

    // (the records say only when the air was not corrected for)
    m_airAttenuate->setChecked( contents.airAttenuation.value_or( true ) );

    // The coincidence-summing correction, if its points had one, with its resolving time
    const bool summing = std::any_of( begin(measured_points->points()), end(measured_points->points()),
                                      []( const MeasuredEffPoint &p ){ return p.summingCorrected(); } );
    m_summingCb->setChecked( summing );
    if( summing )
    {
      const optional<DetectorPeakResponse::PileupResolvingTime> &tau = drf->pileupResolvingTime();
      m_summingTauFit->setChecked( !tau || tau->fromSumPeaks );
      m_summingTauEntered = (tau && !tau->fromSumPeaks)
                             ? SpecUtils::printCompact( tau->value / (1.0E-6*PhysicalUnits::second), 4 ) : string();
      updateSummingTauBox();
    }
    m_summingTauRow->setHidden( !summing );
  }catch( std::exception &e )
  {
    cerr << "MakeDrf::seedFromCharacterization: " << e.what() << endl;
  }//try / catch
}//seedFromCharacterization(...)


void MakeDrf::updateSidebarWidth()
{
  if( m_phoneTabs || !m_sidebar )
    return;  //on phones the sidebar is a tab, and fills it

  const bool fixed_geom = (m_geometry && (m_geometry->currentIndex() != 0));
  const bool full_geom = !fixed_geom && m_geomMode && m_geomMode->isChecked();

  int width = 340;
  if( full_geom )
  {
    // Enough for the geometry form's layer table; but leave the chart and peaks most of the window
    const int app_width = m_interspec ? m_interspec->renderedWidth() : 0;
    width = (app_width > 100) ? std::clamp( (45*make_drf_dialog_width(app_width))/100, 340, 450 ) : 450;
  }

  m_sidebar->setWidth( WLength(width, WLength::Unit::Pixel) );
}//void updateSidebarWidth()


std::string MakeDrf::detectorTypeHint() const
{
  // The crystal the spectra's instrument implies (its model text may name one, e.g. "LaBr3"),
  //  else the one the fitted peak widths imply.
  string hint;
  for( auto w : m_files->children() )
  {
    auto fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget || !fileWidget->measurement() )
      continue;
    const shared_ptr<const SpecMeas> meas = fileWidget->measurement();
    const PeakFitUtils::CoarseResolutionType type
                               = PeakFitUtils::coarse_type_for_detector_type( meas->detector_type() );
    hint += " " + meas->instrument_model() + " " + CeeLoUtils::crystalNameForResolutionType( type );
  }

  if( CeeLoUtils::crystalNameFromText( hint ).empty() )
    hint += " " + CeeLoUtils::crystalNameForResolutionType( m_peaksResolutionType );

  return hint;
}//detectorTypeHint()


MakeDrfCalc::GeometryChoice MakeDrf::geometryChoice() const
{
  MakeDrfCalc::GeometryChoice choice;
  choice.fixedGeometry = (m_geometry->currentIndex() != 0);
  if( choice.fixedGeometry )
    return choice;  //the detector section (multiple included) is hidden, and not used

  choice.efficiencyMultiple = enteredEfficiencyMultiple();

  if( m_geomMode && m_geomMode->isChecked() && m_mcTool )
  {
    if( !m_mcTool->geometryValid() )
      throw runtime_error( WString::tr("md-err-geometry-invalid").toUTF8() );

    // The DRF is quoted against the active crystal face - less the side dead layer (the equal-area
    //  circle for a box), the endcap layers and front dead layer in front of it - as everything
    //  else that reads an intrinsic efficiency off a geometry does (CeeLoUtils::activeFaceRadius).
    const ceelo::GeometryDescriptor gd = m_mcTool->geometryDescriptor();
    choice.diameter = 2.0 * CeeLoUtils::activeFaceRadius( gd ) * PhysicalUnits::cm;
    choice.setback = CeeLoUtils::activeFaceSetback( gd ) * PhysicalUnits::cm;

    // The full geometry counts only once it is more than the fabricated diameter guess (see
    //  DetectorGeometryInput::generationReady); until then it is a flat disk like diameter mode.
    if( m_mcTool->generationReady() )
      choice.geometry = make_shared<const ceelo::GeometryDescriptor>( gd );

    return choice;
  }//if( geometry mode )

  try
  {
    choice.diameter = PhysicalUnits::stringToDistance( m_detDiameter->text().toUTF8() );
  }catch( std::exception & )
  {
    throw runtime_error( WString::tr("md-err-det-diam-invalid").toUTF8() );
  }
  if( (choice.diameter <= 0.0) || IsNan(choice.diameter) || IsInf(choice.diameter) )
    throw runtime_error( WString::tr("md-err-det-diam-invalid").toUTF8() );

  // Blank means no setback; anything else has to be a real one - a typo is not silently zero
  const string setback_txt = SpecUtils::trim_copy( m_detSetback->text().toUTF8() );
  if( !setback_txt.empty() )
  {
    double setback = -1.0;
    try
    {
      setback = PhysicalUnits::stringToDistance( setback_txt );
    }catch( std::exception & )
    {
    }

    if( !(setback >= 0.0) || IsInf(setback) )
      throw runtime_error( WString::tr("md-err-setback-invalid").toUTF8() );
    choice.setback = setback;
  }//if( !setback_txt.empty() )

  return choice;
}//geometryChoice()


MakeDrf::StatusItem MakeDrf::makeStatusItem( const Wt::WString &message, Wt::WFormWidget *field,
                                             const bool is_error )
{
  StatusItem item;
  item.plain = message.toUTF8();
  item.html = Wt::Utils::htmlEncode( item.plain );
  item.field = field;
  item.isError = is_error;
  return item;
}//makeStatusItem(...)


std::vector<MakeDrf::StatusItem> MakeDrf::validateDetectorInputs()
{
  vector<StatusItem> items;
  bool diameter_value_error = false, setback_value_error = false;

  const bool fixed_geom = (m_geometry->currentIndex() != 0);
  const bool full_geom = m_geomMode->isChecked();

  if( fixed_geom )
  {
    // The detector description isnt used
  }else if( full_geom )
  {
    if( !m_mcTool->geometryValid() )
    {
      const string problem = m_mcTool->geometryProblem();
      const WString msg = problem.empty() ? WString::tr("md-err-geometry-invalid")
                                          : WString::tr("md-err-geometry").arg( problem );
      items.push_back( makeStatusItem( msg, m_mcTool->geometryInput()->problemField(), true ) );
    }
  }else
  {
    const string diam_txt = SpecUtils::trim_copy( m_detDiameter->text().toUTF8() );
    if( diam_txt.empty() )
    {
      items.push_back( makeStatusItem( WString::tr("md-err-det-diam-missing"), m_detDiameter, true ) );
      diameter_value_error = true;
    }else
    {
      try
      {
        const double diam = PhysicalUnits::stringToDistance( diam_txt );
        if( !(diam > 0.0) || IsInf(diam) )
        {
          items.push_back( makeStatusItem( WString::tr("md-err-det-diam-nonpos"), m_detDiameter, true ) );
          diameter_value_error = true;
        }else if( (diam < 0.5*PhysicalUnits::cm) || (diam > 150.0*PhysicalUnits::cm) )
        {
          // Usable, but likely a unit slip (e.g. "3" meant as inches, but taken as cm, is fine;
          //  "76" meant as mm but taken as cm is not)
          items.push_back( makeStatusItem( WString::tr("md-warn-det-diam-unusual")
                                             .arg( PhysicalUnits::printToBestLengthUnits(diam) ),
                                           m_detDiameter, false ) );
        }
      }catch( std::exception & )
      {
        items.push_back( makeStatusItem( WString::tr("md-err-det-diam-invalid"), m_detDiameter, true ) );
      }
    }//if( diam_txt.empty() ) / else

    const string setback_txt = SpecUtils::trim_copy( m_detSetback->text().toUTF8() );
    if( !setback_txt.empty() )
    {
      try
      {
        const double setback = PhysicalUnits::stringToDistance( setback_txt );
        if( !(setback >= 0.0) || IsInf(setback) )
        {
          items.push_back( makeStatusItem( WString::tr("md-err-setback-invalid"), m_detSetback, true ) );
          setback_value_error = true;
        }
      }catch( std::exception & )
      {
        items.push_back( makeStatusItem( WString::tr("md-err-setback-invalid"), m_detSetback, true ) );
      }
    }//if( !setback_txt.empty() )
  }//if( fixed_geom ) / else if( full_geom ) / else

  // The scalar multiple goes with either description
  bool multiple_value_error = false;
  if( !fixed_geom )
  {
    try
    {
      enteredEfficiencyMultiple();
    }catch( std::exception & )
    {
      items.push_back( makeStatusItem( WString::tr("md-err-eff-multiple-invalid"), m_efficiencyMultiple, true ) );
      multiple_value_error = (m_efficiencyMultiple->validate() == Wt::ValidationState::Valid);  //e.g., "0"
    }
  }//if( !fixed_geom )

  WidgetUtils::setInputValueError( m_detDiameter, diameter_value_error );
  WidgetUtils::setInputValueError( m_detSetback, setback_value_error );
  WidgetUtils::setInputValueError( m_efficiencyMultiple, multiple_value_error );

  return items;
}//validateDetectorInputs()


std::vector<MakeDrf::StatusItem> MakeDrf::detectorTypeMismatch() const
{
  vector<StatusItem> items;
  if( !m_peakFitDetPrefsGui || (m_geometry->currentIndex() != 0) )
    return items;

  const shared_ptr<const PeakFitDetPrefs> prefs = m_peakFitDetPrefsGui->currentPrefs();
  if( !prefs || (prefs->m_det_type == PeakFitUtils::CoarseResolutionType::Unknown) )
    return items;

  // What the detector looks like: its crystal, when the geometry is given, else its peak widths
  const bool full_geom = m_geomMode->isChecked();
  const string crystal = full_geom ? m_mcTool->geometryInput()->crystalMaterialName() : string();
  const PeakFitUtils::CoarseResolutionType seen = full_geom ? crystal_resolution_type( crystal )
                                                            : m_peaksResolutionType;
  if( !resolution_types_conflict( prefs->m_det_type, seen ) )
    return items;

  const WString prefs_type = PeakFitDetPrefsGui::detectorTypeLabel( prefs->m_det_type );
  const WString msg = full_geom
         ? WString::tr("md-warn-det-type-crystal").arg( prefs_type ).arg( crystal )
         : WString::tr("md-warn-det-type-peaks").arg( prefs_type )
                                                .arg( PeakFitDetPrefsGui::detectorTypeLabel(seen) );

  items.push_back( makeStatusItem( msg, m_peakFitDetPrefsGui->detectorTypeCombo(), false ) );
  return items;
}//detectorTypeMismatch()


void MakeDrf::updateStatusDisplay()
{
  m_problemList->clear();

  vector<StatusItem> items = m_inputProblems;
  for( const StatusItem &i : detectorTypeMismatch() )
    items.push_back( i );
  for( const StatusItem &i : m_fitProblems )
    items.push_back( i );

  for( const StatusItem &item : items )
  {
    WText *row = m_problemList->addNew<WText>( WString::fromUTF8(item.html), Wt::TextFormat::XHTML );
    row->setInline( false );
    row->addStyleClass( "MakeDrfProblem" );
    row->addStyleClass( item.isError ? "ErrorTxt" : "WarnTxt" );

    if( item.field )
    {
      row->addStyleClass( "HasField" );
      const Wt::Core::observing_ptr<WFormWidget> field = item.field;
      row->clicked().connect( this, [this,field](){ focusProblemField( field.get() ); } );
    }
  }//for( const StatusItem &item : items )

  m_problemList->setHidden( items.empty() );

  // A one-liner on how much of what was selected is going into the fit
  WString summary;
  if( m_numPeaksSelected == 0 )
    summary = WString::tr("md-status-no-peaks");
  else if( m_numPeaksUsed < m_numPeaksSelected )
    summary = WString::tr("md-status-using").arg( static_cast<int>(m_numPeaksUsed) )
                                             .arg( static_cast<int>(m_numPeaksSelected) );

  m_statusSummary->setText( summary );
  m_statusSummary->setHidden( summary.empty() );
}//void updateStatusDisplay()


void MakeDrf::focusProblemField( Wt::WFormWidget *field )
{
  if( !field )
    return;

  // On phones, first go to the tab the input is on
  if( m_phoneTabs )
  {
    for( int i = 0; i < m_phoneTabs->count(); ++i )
    {
      const WWidget * const content = m_phoneTabs->widget( i );
      for( const WWidget *p = field; p; p = p->parent() )
      {
        if( p == content )
        {
          m_phoneTabs->setCurrentIndex( i );
          break;
        }
      }
    }//for( loop over tabs )
  }//if( m_phoneTabs )

  WidgetUtils::revealAndFocus( field );
}//void focusProblemField( Wt::WFormWidget *field )


void MakeDrf::handlePeakFitPrefsChanged()
{
  if( !m_peakFitDetPrefsGui || !m_pfpPanel )
    return;

  m_peakFitDetPrefsGui->handlePrefsChanged();

  const string summary = m_peakFitDetPrefsGui->summaryText().toUTF8();
  m_pfpPanel->setTitle( WString::fromUTF8( WString::tr("md-peak-fit-prefs-title").toUTF8()
                                           + " <span class=\"MakeDrfPfpSummary\">"
                                           + Wt::Utils::htmlEncode( summary ) + "</span>" ) );

  updateStatusDisplay();
}//void handlePeakFitPrefsChanged()


void MakeDrf::peakPreviewShown( DrfPeak *peak )
{
  //Hide all other previews showing.
  for( auto w : m_files->children() )
  {
    auto fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget )
      continue;
    
    for( DrfSpecFileSample *fs : fileWidget->fileSamples() )
    {
      for( DrfPeak *p : fs->peaks() )
      {
        if( p != peak )
          p->hidePeakPreview();
      }//for( DrfPeak *p : fs->peaks() )
    }//for( DrfSpecFileSample *fs : fileWidget->fileSamples() )
  }//for( auto w : m_files->children() )
}//void peakPreviewShown( DrfPeak *peak )


void MakeDrf::showSamplePeakEditor( DrfSpecFileSample *sample )
{
  assert( sample );
  if( !sample || !sample->fileMeasurement() || !sample->summedMeasurement() )
    return;

  if( m_peakEditWindow )
    AuxWindow::deleteAuxWindow( m_peakEditWindow.get() );

  MakeDrfPeakEditWindow * const window
             = AuxWindow::make<MakeDrfPeakEditWindow>( m_interspec, sample->fileMeasurement(),
                                                        sample->samples(), sample->summedMeasurement(),
                                                        WString::fromUTF8( sample->plainTitle() ) );
  m_peakEditWindow = window;

  const Wt::Core::observing_ptr<DrfSpecFileSample> samplePtr( sample );
  window->peaksEdited().connect( this, [this,samplePtr](){
    if( samplePtr )
      handleSamplePeaksEdited( samplePtr.get() );
  } );
}//void showSamplePeakEditor( DrfSpecFileSample *sample )


void MakeDrf::handleSamplePeaksEdited( DrfSpecFileSample *sample )
{
  const shared_ptr<SpecMeas> meas = sample->fileMeasurement();
  const shared_ptr<PeakModel> peakModel = m_interspec->peakModel();

  // The displayed foreground was edited through the main PeakModel already; if this spectrum is shown
  //  as the background or secondary, the main PeakModel has to be told its peaks changed, so the main
  //  chart redraws them.
  for( const SpecUtils::SpectrumType type : { SpecUtils::SpectrumType::Background,
                                              SpecUtils::SpectrumType::SecondForeground } )
  {
    if( peakModel && (m_interspec->measurment( type ) == meas)
        && (m_interspec->displayedSamples( type ) == sample->samples()) )
    {
      peakModel->setPeakFromSpecMeas( meas, sample->samples(), type );
    }
  }//for( Background and SecondForeground )

  sample->syncPeaksFromFile();
}//void handleSamplePeaksEdited( DrfSpecFileSample *sample )


void MakeDrf::fitFwhmEqn( std::vector< std::shared_ptr<const PeakDef> > peaks )
{
  ++m_fwhmFitId;
  
  const int fitid = m_fwhmFitId;
  const string sessionId = wApp->sessionId();
  
  m_fwhmEqnChi2 = -999.9;
  m_fwhmCoefs.clear();
  m_fwhmCoefUncerts.clear();
  updateChartDetector();

  int sqrtEqnOrder = -1;
  const auto fnctnlForm = DetectorPeakResponse::ResolutionFnctForm(m_fwhmEqnType->currentIndex());
  
  switch( fnctnlForm )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:
    case DetectorPeakResponse::kNumResolutionFnctForm:
    case DetectorPeakResponse::kSqrtEnergyPlusInverse:
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      break;
      
    case DetectorPeakResponse::kSqrtPolynomial:
      sqrtEqnOrder = m_sqrtEqnOrder->currentIndex() + 1;
      break;
      
    default:
      assert( 0 );
      return;
  }//switch( fnctnlForm )
  
  
  //ToDo: I'm not entirely sure the next line protects against updateFwhmEqn()
  //  not being called if this widget is deleted before fit is done.
  auto updater = [this, fnctnlForm = static_cast<int>(fnctnlForm), fitid](
      std::vector<float> coefs, std::vector<float> uncerts, double chi2 ){
    updateFwhmEqn( coefs, uncerts, chi2, fnctnlForm, fitid );
  };
  
  const string thisid = id();
  MakeDrf * const self = this;
  
  auto worker = [sessionId,fnctnlForm,peaks,sqrtEqnOrder,updater,thisid,self]() {
    try
    {
      auto peakdequ = std::make_shared<std::deque< std::shared_ptr<const PeakDef> > >( peaks.begin(), peaks.end() );
    
      //Takes between 5 and 500ms for a HPGe detector
      const double start_time = SpecUtils::get_wall_time();
      vector<float> fwhm_coefs, fwhm_coefs_uncert;
      const double chi2 = MakeDrfFit::performResolutionFit( peakdequ, fnctnlForm, sqrtEqnOrder, fwhm_coefs, fwhm_coefs_uncert );
    
      const double end_time = SpecUtils::get_wall_time();
    
      assert( fwhm_coefs.size() == fwhm_coefs_uncert.size() );
      (void)start_time;
      (void)end_time;
      
      WServer::instance()->post( sessionId, std::bind( [updater,fwhm_coefs,fwhm_coefs_uncert,thisid,chi2,self](){
        if( wApp->domRoot() && (dynamic_cast<MakeDrf *>(wApp->domRoot()->findById(thisid)) == self) )
          updater(fwhm_coefs,fwhm_coefs_uncert,chi2);
        else
          cerr << "MakeDrf widget was deleted while calculating FWHM coefs" << endl;
      } ) );
    }catch( std::exception &e )
    {
      cout << "Failed to fit FWHM coefs: " << e.what() << endl;
    }//try / catch fit FWHM
  };
  
  boost::asio::post( WServer::instance()->ioService(), worker );
}//void fitFwhmEqn( std::vector< std::shared_ptr<const PeakDef> > peaks )


void MakeDrf::updateFwhmEqn( std::vector<float> coefs,
                             std::vector<float> uncerts,
                             const double chi2,
                             const int functionalForm,
                             const int fitid )
{
  if( fitid != m_fwhmFitId )
    return;
  
  const auto fcntform = DetectorPeakResponse::ResolutionFnctForm( functionalForm );
  if( fcntform == DetectorPeakResponse::ResolutionFnctForm::kNumResolutionFnctForm )
  {
    m_fwhmEqnType->setCurrentIndex( -1 );
    return;
  }

  m_fwhmEqnType->setCurrentIndex( static_cast<int>(fcntform) );
  m_fwhmEqnChi2 = chi2;
  m_fwhmCoefs = coefs;
  m_fwhmCoefUncerts = uncerts;
  updateChartDetector();
  
  wApp->triggerUpdate();
}//void updateFwhmEqn(...)




void MakeDrf::fitEffEqn( std::vector<MakeDrfFit::EffFitPoint> data, std::shared_ptr<const SummingJob> summing )
{
  ++m_effEqnFitId;
  
  const int fitid = m_effEqnFitId;
  const string sessionId = wApp->sessionId();
  
  m_effEqnChi2 = -999.9;
  m_effEqnDof = 0;
  m_effEqnCoefs.clear();
  m_effEqnCoefUncerts.clear();
  m_effEqnCov.clear();
  m_effBirgeScale = 1.0;
  m_intrinsicEfficiencyIsValid.emit( false );
  m_intrinsicEffAnswer->setText( "" );
  m_intrinsicEffAnswer->hide();
  m_fitProblems.clear();

  // Residuals against the old curve mean nothing for the new one; updateEffEqn() sets new ones
  for( MakeDrfCalc::EffDataPoint &d : m_dataPoints )
    d.residual = MakeDrfCalc::EffResidual();

  // With nothing to fit, the data range is gone too (else the chart keeps shading the old one)
  if( data.empty() )
  {
    m_effLowerEnergy = m_effUpperEnergy = 0.0f;
    m_effEqnChi2 = -999.9;
  }

  updateChartDetector();
  
  const int eqnOrderIndex = m_effEqnOrder->currentIndex();
  if( data.empty() || (eqnOrderIndex < 0) )
  {
    if( m_storeAfterFit )  //no fit to wait for; the dialog says what is missing
    {
      m_storeAfterFit = false;
      startSaveAs();
    }
    return;
  }
  
  const int nfitpars = std::min( eqnOrderIndex+1, 8 );
  const bool inMeV = isEffEqnInMeV();
  
  // Re-resolve by DOM id rather than capturing `this`: the fit runs on a worker thread and the
  //  user may have closed the window before it finishes.
  auto updater = [this, fitid]( MakeDrfFit::EffFitResult result, float lowestEnergy,
                                float highestEnergy, std::string errmsg,
                                std::shared_ptr<const SummingOutcome> outcome ){
    if( fitid != m_effEqnFitId )
      return;
    if( outcome )
    {
      applySummingOutcome( *outcome );
    }else if( m_summingPending )
    {
      m_summingPending = false;  //the fit to the points as measured failed, so there was none
      updateSummingStatus();
    }
    updateEffEqn( result, lowestEnergy, highestEnergy, fitid, errmsg );

    // A "Generate, then store" waiting on this fit (see setGeneratedMcResponse)
    if( m_storeAfterFit )
    {
      m_storeAfterFit = false;
      startSaveAs();
    }
  };
  const string thisid = id();
  MakeDrf * const self = this;
  
  auto worker = [sessionId,thisid,data,nfitpars,updater,inMeV,self,summing]() {
    MakeDrfFit::EffFitResult result;
    string errmsg;
    try
    {
      result = MakeDrfFit::performEfficiencyFit( data, nfitpars );
    }catch( std::exception &e )
    {
      errmsg = e.what();
    }
    
    float lowestEnergy = 99999.0f, highestEnergy = -99999.0f;
    for( const MakeDrfFit::EffFitPoint &p : data )
    {
      lowestEnergy = std::min( lowestEnergy, (inMeV ? 1000.0f : 1.0f) * p.energy );
      highestEnergy = std::max( highestEnergy, (inMeV ? 1000.0f : 1.0f) * p.energy );
    }

    // The summing correction: the factors from the DRF of this fit, then the fit again to the points
    //  with them divided out
    shared_ptr<SummingOutcome> outcome;
    if( summing && errmsg.empty() )
    {
      outcome = make_shared<SummingOutcome>();
      try
      {
        MakeDrfCalc::FitResults fit_results = summing->fitTemplate;
        fit_results.eff = result;
        fit_results.lowerEnergy = lowestEnergy;
        fit_results.upperEnergy = highestEnergy;

        MeasuredDrfPoints measured;
        measured.setPoints( summing->rawPoints );
        measured.setSources( summing->sources );

        // The factors from the DRF of the fit to the points as measured - and, when the correction
        //  is large enough to change the efficiency they go by, once more from the corrected fit's
        for( int pass = 0; pass < 2; ++pass )
        {
          const shared_ptr<const DetectorPeakResponse> drf
                 = MakeDrfCalc::summingDrf( (pass ? outcome->measured : measured), summing->geometry,
                                            fit_results, summing->mcResponse );

          outcome->result = MakeDrfCalc::summingFactors( summing->spectra, drf, summing->options,
                                                         summing->airAttenuation );

          vector<MeasuredEffPoint> corrected = summing->rawPoints;
          outcome->pointFactors.assign( corrected.size(), MakeDrfCalc::SummingFactor() );
          assert( summing->rawKeys.size() == corrected.size() );
          for( size_t i = 0; (i < corrected.size()) && (i < summing->rawKeys.size()); ++i )
          {
            const pair<size_t,size_t> &key = summing->rawKeys[i];
            if( (key.first < outcome->result.factors.size()) && (key.second < outcome->result.factors[key.first].size()) )
            {
              outcome->pointFactors[i] = outcome->result.factors[key.first][key.second];
              MakeDrfCalc::applySummingFactor( corrected[i], outcome->pointFactors[i] );
            }
          }//for( size_t i = 0; i < corrected.size(); ++i )

          outcome->measured.setPoints( corrected );
          outcome->measured.setSources( summing->sources );
          outcome->effPoints = MakeDrfCalc::intrinsicFitPoints( outcome->measured, summing->geometry, inMeV );
          fit_results.eff = MakeDrfFit::performEfficiencyFit( outcome->effPoints, nfitpars );

          if( !MakeDrfCalc::summingSecondPassWanted( outcome->result ) )
            break;
        }//for( int pass = 0; pass < 2; ++pass )

        result = fit_results.eff;
      }catch( std::exception &e )
      {
        outcome->error = e.what();  //the fit is then to the points as measured (`result`, unchanged)
      }
    }//if( summing && errmsg.empty() )
    
    WServer::instance()->post( sessionId, std::bind( [updater,thisid,result,lowestEnergy,highestEnergy,errmsg,self,outcome](){
      //Make sure *this is still in the widget tree (incase user closed window while computation was being done)
      if( wApp->domRoot() && (dynamic_cast<MakeDrf *>(wApp->domRoot()->findById(thisid)) == self) )
        updater( result, lowestEnergy, highestEnergy, errmsg, outcome );
      else
        cerr << "MakeDrf widget was deleted while efficiency was being calculated" << endl;
    } ) );
  };
  
  boost::asio::post( WServer::instance()->ioService(), worker );
}//void fitEffEqn(...)


void MakeDrf::applySummingOutcome( const SummingOutcome &outcome )
{
  m_summingPending = false;
  if( !outcome.error.empty() )
  {
    m_summingResult.reset();
    m_summingError = outcome.error;
    updateSummingStatus();
    return;
  }

  m_summingError.clear();
  m_summingResult = outcome.result;
  m_measuredPoints = outcome.measured;

  // Each peak's point now has its factor: the chart divides it out, and its tooltip says what it was
  assert( m_dataRawPointIndex.size() == m_dataPoints.size() );
  for( size_t i = 0; (i < m_dataPoints.size()) && (i < m_dataRawPointIndex.size()); ++i )
  {
    const int raw_index = m_dataRawPointIndex[i];
    if( (raw_index < 0) || (static_cast<size_t>(raw_index) >= outcome.pointFactors.size()) )
      continue;

    const MakeDrfCalc::SummingFactor &f = outcome.pointFactors[static_cast<size_t>(raw_index)];
    if( !f.computed )
      continue;

    MakeDrfCalc::EffDataPoint &d = m_dataPoints[i];
    d.summing_factor = f.factor;
    d.cascade_factor = f.cascadeFactor();
    d.pileup_loss = f.pileupLoss;
    d.source_information += " " + WString::tr( f.cascadeComputed ? "md-summing-point-tt" : "md-summing-point-tt-no-cascade" )
                                    .arg( SpecUtils::printCompact( f.factor, 5 ) )
                                    .arg( SpecUtils::printCompact( f.cascadeFactor(), 5 ) )
                                    .arg( SpecUtils::printCompact( f.pileupLoss, 5 ) ).toUTF8();
  }//for( loop over data points )

  assignDataFitPoints( outcome.effPoints );
  updateSummingStatus();
  updateSummingTauBox();  //the time fit, if it was
}//applySummingOutcome(...)


void MakeDrf::assignDataFitPoints( const std::vector<MakeDrfFit::EffFitPoint> &effpoints )
{
  // Found by source key and energy (converted exactly as intrinsicFitPoints does); points sharing
  //  both keep their order through the fit.
  const bool inMeV = isEffEqnInMeV();
  m_dataFitPoints.assign( m_dataPoints.size(), std::nullopt );
  assert( m_dataFitKeys.size() == m_dataPoints.size() );

  map<pair<string,float>,deque<const MakeDrfFit::EffFitPoint *>> fit_points;
  for( const MakeDrfFit::EffFitPoint &fp : effpoints )
    fit_points[{fp.sourceKey, fp.energy}].push_back( &fp );

  for( size_t index = 0; (index < m_dataPoints.size()) && (index < m_dataFitKeys.size()); ++index )
  {
    const pair<string,float> &key = m_dataFitKeys[index];
    const auto pos = key.first.empty() ? end(fit_points)
                       : fit_points.find( {key.first, inMeV ? (key.second / 1000.0f) : key.second} );
    if( (pos != end(fit_points)) && !pos->second.empty() )
    {
      m_dataFitPoints[index] = *pos->second.front();
      pos->second.pop_front();
    }
  }//for( size_t index = 0; index < m_dataPoints.size(); ++index )
}//assignDataFitPoints(...)


MakeDrfCalc::SummingOptions MakeDrf::summingOptions() const
{
  MakeDrfCalc::SummingOptions options;
  if( !m_summingCb || !m_summingTauFit || !m_summingTauEdit )
    return options;

  options.enabled = m_summingCb->isChecked() && !m_summingCb->isDisabled();
  // Fit when asked to - which, with no sum peaks that can be fit to (the box is then hidden), the
  //  correction does not (see handleSourcesUpdates)
  options.fitResolvingTime = m_summingTauFit->isChecked();

  double value_us = 0.0;
  const string txt = SpecUtils::trim_copy( m_summingTauEntered );
  if( !txt.empty() && SpecUtils::parse_double( txt.c_str(), txt.size(), value_us )
      && (value_us > 0.0) && (value_us <= 50.0) )
    options.resolvingTime = value_us * 1.0E-6 * PhysicalUnits::second;

  return options;
}//summingOptions()


void MakeDrf::handleSummingOptionsChanged()
{
  m_summingTauRow->setHidden( !m_summingCb->isChecked() );
  updateSummingTauBox();
  handleSourcesUpdates();
}//handleSummingOptionsChanged()


void MakeDrf::handleSummingTauEdited()
{
  if( !summingTauIsFit() )  //(the box can not be edited while the time is fit)
    m_summingTauEntered = m_summingTauEdit->text().toUTF8();
  handleSummingOptionsChanged();
}//handleSummingTauEdited()


bool MakeDrf::summingTauIsFit() const
{
  return m_summingTauFit && !m_summingTauFit->isHidden() && m_summingTauFit->isChecked();
}//summingTauIsFit()


void MakeDrf::updateSummingTauBox()
{
  if( !m_summingTauEdit )
    return;

  const bool fit = summingTauIsFit();
  m_summingTauEdit->setDisabled( fit );
  if( fit )
  {
    const bool have_fit = m_summingResult && m_summingResult->resolvingTimeFit && (m_summingResult->resolvingTime > 0.0);
    m_summingTauEdit->setText( have_fit
                  ? WString::fromUTF8( SpecUtils::printCompact( m_summingResult->resolvingTime / (1.0E-6*PhysicalUnits::second), 3 ) )
                  : WString() );
    m_summingTauEdit->setPlaceholderText( WString::tr("md-summing-tau-fit-placeholder") );
  }else
  {
    m_summingTauEdit->setText( WString::fromUTF8( m_summingTauEntered ) );
    m_summingTauEdit->setPlaceholderText( WString::tr("md-summing-tau-placeholder") );
  }
}//updateSummingTauBox()


void MakeDrf::updateSummingStatus()
{
  if( !m_summingStatus || !m_summingCb )
    return;

  const MakeDrfCalc::SummingOptions options = summingOptions();
  m_summingTauRow->setHidden( !m_summingCb->isChecked() );

  WString status;
  WString tooltip;
  if( !options.enabled )
  {
    status = WString();
  }else if( !m_summingError.empty() )
  {
    status = WString::tr("md-summing-status-error").arg( m_summingError );
  }else if( !m_summingResult )
  {
    status = m_summingPending ? WString::tr("md-summing-status-pending") : WString();
  }else
  {
    const MakeDrfCalc::SummingResult &r = *m_summingResult;
    const double us = 1.0E-6 * PhysicalUnits::second;
    const string range = SpecUtils::printCompact( r.minFactor, 4 ) + " - " + SpecUtils::printCompact( r.maxFactor, 4 );
    if( !(r.resolvingTime > 0.0) )
      status = WString::tr("md-summing-status-no-tau").arg( range );
    else if( r.resolvingTimeFit )
      status = WString::tr("md-summing-status-fit")
                  .arg( PhysicalUnits::printValueWithUncertainty( r.resolvingTime / us, r.resolvingTimeUncert / us, 3 ) )
                  .arg( static_cast<int>(r.numSumPeaks) )
                  .arg( static_cast<int>(r.numSumPeakSpectra) )
                  .arg( range );
    else
      status = WString::tr("md-summing-status-entered").arg( SpecUtils::printCompact( r.resolvingTime / us, 4 ) ).arg( range );

    if( !r.warnings.empty() )
    {
      string notes;
      for( const string &w : r.warnings )
        notes += (notes.empty() ? "" : "\n") + w;
      tooltip = WString::fromUTF8( notes );
      status = WString::tr("md-summing-status-with-notes").arg( status ).arg( static_cast<int>(r.warnings.size()) );
    }
  }//if( off ) / else if( error ) / ...

  m_summingStatus->setText( status );
  m_summingStatus->setToolTip( tooltip );
  m_summingStatus->setHidden( status.empty() );
}//updateSummingStatus()


void MakeDrf::updateEffEqn( MakeDrfFit::EffFitResult result,
                            const float lowestEnergy, const float highestEnergy,
                            const int fitid, const string errmsg )
{
  if( fitid != m_effEqnFitId )
    return;

  m_effEqnChi2 = result.chi2;
  m_effEqnDof = errmsg.empty() ? result.dof : 0;
  m_effLowerEnergy = lowestEnergy;
  m_effUpperEnergy = highestEnergy;
  m_effEqnCoefs = errmsg.empty() ? result.coefs : vector<float>{};
  m_effEqnCoefUncerts = errmsg.empty() ? result.uncerts : vector<float>{};
  m_effEqnCov = errmsg.empty() ? result.covRowMajor : vector<float>{};
  m_effBirgeScale = result.birgeScale;
  m_intrinsicEfficiencyIsValid.emit( !m_effEqnCoefs.empty() );

  // How each point compares with the new curve - computed once, here, so the chart and the reference
  //  sheet show the same numbers
  {
    if( !errmsg.empty() )
      result.coefs.clear();

    vector<MakeDrfFit::EffFitPoint> fit_points;
    vector<size_t> point_index;
    for( size_t i = 0; i < m_dataFitPoints.size(); ++i )
    {
      if( m_dataFitPoints[i] )
      {
        fit_points.push_back( *m_dataFitPoints[i] );
        point_index.push_back( i );
      }
    }//for( size_t i = 0; i < m_dataFitPoints.size(); ++i )

    vector<bool> used( fit_points.size() );
    for( size_t i = 0; i < point_index.size(); ++i )
      used[i] = m_dataPoints[point_index[i]].used_in_fit;

    const vector<MakeDrfCalc::EffResidual> residuals
                                = MakeDrfCalc::efficiencyResiduals( fit_points, result, used );
    assert( residuals.size() == point_index.size() );
    for( MakeDrfCalc::EffDataPoint &d : m_dataPoints )
      d.residual = MakeDrfCalc::EffResidual();
    for( size_t i = 0; i < point_index.size(); ++i )
      m_dataPoints[point_index[i]].residual = residuals[i];

    updateChartPoints( false );
  }
  
  // Fit problems go below the source/geometry ones handleSourcesUpdates() found
  m_fitProblems.clear();
  if( !errmsg.empty() )
    m_fitProblems.push_back( makeStatusItem( WString::fromUTF8(errmsg), nullptr, true ) );
  if( m_effBirgeScale > 1.5 )
  {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.1f", m_effBirgeScale );
    m_fitProblems.push_back( makeStatusItem( WString::tr("md-fit-warning-birge").arg(buffer), nullptr, false ) );
  }
  if( !result.warnings.empty() )
    m_fitProblems.push_back( makeStatusItem( WString::fromUTF8(result.warnings), nullptr, false ) );
  updateStatusDisplay();
  
  if( !m_effEqnCoefs.empty() )
  {
    const vector<float> &coefs = m_effEqnCoefs;
    // The equation as fit and stored: one element's, so the multiple is written out in front of it.
    string eqn = "Eff<sub>int.</sub>(x) = ";
    if( m_dataEfficiencyMultiple != 1.0 )
      eqn += SpecUtils::printCompact( m_dataEfficiencyMultiple, 6 ) + " × ";
    eqn += "exp( ";
    for( size_t i = 0; i < coefs.size(); ++i )
    {
      const float val = fabs(coefs[i]);
      char buffer[64] = {'\0'};
      
      //We will print to 5 significant digits, AFTER the decimal place since
      //  this is a sum of terms.
      const string frmtstr = (val > 1.0) ? ("%." + std::to_string( static_cast<int>(std::ceil(std::log10(val)))+5 ) + "g") : string("%.5g");
      snprintf( buffer, sizeof(buffer), frmtstr.c_str(), val );
      
      eqn += (coefs[i]>=0.0) ? "+" : "-";
      eqn += i ? " " : "";
      eqn += buffer;
      eqn += i ? "*log(x)" : "";
      eqn += (i > 1) ? ("<sup>" + std::to_string(i) + "</sup> ") : string(" ");
    }
    eqn += ")&nbsp;&nbsp;" + WString::tr("md-eqn-x-units").arg( isEffEqnInMeV() ? "MeV" : "keV" ).toUTF8();
    
    m_intrinsicEffAnswer->setText( eqn );
    m_intrinsicEffAnswer->show();
  }else
  {
    m_intrinsicEffAnswer->setText( "" );
    m_intrinsicEffAnswer->hide();
  }//if( !coefs.empty() ) / else

  updateChartDetector();
  
  wApp->triggerUpdate();
}//void updateEffEqn(...)


void MakeDrf::updateChartPoints( const bool fitPending )
{
  assert( m_dataFitPoints.size() == m_dataPoints.size() );

  // The intrinsic efficiency each peak gave, with the total 1-sigma as its error bar, and the peak's
  //  FWHM; and, once there is a curve, how the point compares with it.
  vector<DrfChartPoint> chart_pts;
  for( size_t index = 0; index < m_dataPoints.size(); ++index )
  {
    const MakeDrfCalc::EffDataPoint &d = m_dataPoints[index];
    DrfChartPoint cp;
    cp.energy = d.energy;
    cp.fwhm = d.use_for_fwhm_fit ? d.peak_fwhm : 0.0f;  //only the widths the FWHM fit uses
    cp.fwhmUncert = d.use_for_fwhm_fit ? d.peak_fwhm_uncertainty : 0.0f;
    cp.label = d.source_information;
    cp.color = d.peak_color;
    cp.usedInFit = d.used_in_fit;

    if( (index < m_dataFitPoints.size()) && m_dataFitPoints[index] )
    {
      // The fit points are one element's, the chart's curve the whole detector's (as the DRF
      //  reports it), so the points get the multiple back.
      const MakeDrfFit::EffFitPoint &fp = *m_dataFitPoints[index];
      cp.efficiency = static_cast<float>( m_dataEfficiencyMultiple * fp.efficiency );
      cp.efficiencyUncert = cp.efficiency * sqrt( fp.fracStatUncert*fp.fracStatUncert
                                                  + fp.fracCertUncert*fp.fracCertUncert
                                                  + fp.fracDistUncert*fp.fracDistUncert );
    }//if( the peak gave a fit point )

    if( d.residual.valid() )
    {
      cp.residual = d.residual.relative;
      cp.residualUncert = d.residual.relativeUncert;
      cp.pull = d.residual.pull;
    }

    chart_pts.push_back( std::move(cp) );
  }//for( size_t index = 0; index < m_dataPoints.size(); ++index )

  m_chart->setDataPoints( chart_pts, fitPending );
}//void updateChartPoints()


void MakeDrf::updateChartDetector()
{
  shared_ptr<DetectorPeakResponse> preview;
  try
  {
    preview = assembleLegacyDrf();
  }catch( std::exception & )
  {
    //no valid fit yet
  }

  // The data range first: the chart scales its efficiency axis to the curve over that range
  m_chart->setDataRange( m_effLowerEnergy, m_effUpperEnergy );
  m_chart->updateChart( preview );

  if( !m_chartRangeSet && (m_effUpperEnergy > m_effLowerEnergy) )
  {
    const float span = m_effUpperEnergy - m_effLowerEnergy;
    m_chart->setXAxisRange( std::max( 0.0f, m_effLowerEnergy - 0.05f*span ), m_effUpperEnergy + 0.05f*span );
    m_chartRangeSet = true;
  }

  // The geometry/MC tool anchors and grounds to the DRF being made
  if( m_mcTool )
    m_mcTool->setSeedDrf( preview );
}//updateChartDetector()


MakeDrfCalc::FitResults MakeDrf::currentFitResults() const
{
  MakeDrfCalc::FitResults fit;
  fit.eff.coefs = m_effEqnCoefs;
  fit.eff.uncerts = m_effEqnCoefUncerts;
  fit.eff.covRowMajor = m_effEqnCov;
  fit.eff.chi2 = m_effEqnChi2;
  fit.eff.dof = m_effEqnDof;
  fit.eff.birgeScale = m_effBirgeScale;
  fit.effInMeV = isEffEqnInMeV();
  fit.lowerEnergy = m_effLowerEnergy;
  fit.upperEnergy = m_effUpperEnergy;
  fit.fwhm.coefs = m_fwhmCoefs;
  fit.fwhm.uncerts = m_fwhmCoefUncerts;
  fit.fwhm.chi2 = m_fwhmEqnChi2;
  fit.fwhmForm = m_fwhmCoefs.empty() ? DetectorPeakResponse::kNumResolutionFnctForm
                        : DetectorPeakResponse::ResolutionFnctForm( m_fwhmEqnType->currentIndex() );

  switch( m_geometry->currentIndex() )
  {
    case 0: fit.geometryType = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;   break;
    case 1: fit.geometryType = DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;   break;
    case 2: fit.geometryType = DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2;  break;
    case 3: fit.geometryType = DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2;   break;
    case 4: fit.geometryType = DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram; break;
    default: assert( 0 ); break;
  }//switch( m_geometry->currentIndex() )

  if( m_peakFitDetPrefsGui )
    fit.peakFitPrefs = m_peakFitDetPrefsGui->currentPrefs();

  // The resolving time the points were corrected for summing with travels with the DRF
  if( m_summingResult && (m_summingResult->resolvingTime > 0.0) && summingOptions().enabled )
  {
    DetectorPeakResponse::PileupResolvingTime tau;
    tau.value = m_summingResult->resolvingTime;
    tau.uncert = m_summingResult->resolvingTimeUncert;
    tau.fromSumPeaks = m_summingResult->resolvingTimeFit;
    if( tau.fromSumPeaks )
    {
      tau.fitValue = tau.value;
      tau.fitUncert = tau.uncert;
    }
    fit.pileupResolvingTime = tau;
  }

  return fit;
}//currentFitResults()


std::shared_ptr<DetectorPeakResponse> MakeDrf::assembleLegacyDrf() const
{
  MakeDrfCalc::GeometryChoice geom = geometryChoice();
  geom.geometry.reset();  //no response, no geometry: the plain fitted curve
  return MakeDrfCalc::assembleDrf( "preview", "", m_measuredPoints, geom, currentFitResults(), nullptr );
}//assembleLegacyDrf()


std::shared_ptr<SpecMeas> MakeDrf::assembleCalFile( const std::string &drfname,
                                                    const std::string &drfdescrip )
{
  try
  {
    MakeDrfCalc::CalFileInput input;
    input.fixedGeometry = (m_geometry->currentIndex() != 0);
    input.airAttenuation = m_airAttenuate->isChecked();

    for( auto w : m_files->children() )
    {
      auto fileWidget = dynamic_cast<DrfSpecFile *>( w );
      if( !fileWidget )
        continue;

      for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
      {
        const shared_ptr<const SpecMeas> meas = sample->measurement();
        const set<int> samplenums = sample->samples();
        if( !meas )
          continue;  //shouldnt happen

        MakeDrfCalc::CalFileSample cal_sample;

        bool beingUsed = false;
        for( DrfPeak * const peak : sample->peaks() )
        {
          cal_sample.peaks.emplace_back( peak->m_peak, peak->useForEffFit() );
          beingUsed = (beingUsed || peak->useForEffFit());
        }

        // A spectrum none of whose peaks are used is kept if the file recorded its sources: one left
        //  out of the fit (another distance, to compare the curve with, say), not one that is no
        //  calibration spectrum at all
        bool recorded = false;
        for( const int sample_num : samplenums )
          recorded = (recorded || !meas->radItemStates( sample_num ).empty());
        if( !beingUsed && !recorded )
          continue;
        cal_sample.inFit = beingUsed;

        const vector<string> detnames = meas->detector_names();
        if( detnames.size() == 1 && samplenums.size()==1 )
        {
          cal_sample.spectrum = meas->measurement( *samplenums.begin(), detnames[0] );
        }

        if( !cal_sample.spectrum )
          cal_sample.spectrum = meas->sum_measurements( samplenums, detnames, nullptr );
        if( !cal_sample.spectrum )
          continue;  //shouldnt happen

        cal_sample.isBackground = sample->isBackground();
        cal_sample.manufacturer = meas->manufacturer();
        cal_sample.detectorType = meas->detector_type();
        cal_sample.instrumentId = meas->instrument_id();
        cal_sample.instrumentType = meas->instrument_type();
        cal_sample.instrumentModel = meas->instrument_model();

        for( MakeDrfSrcDef *source : (sample->isBackground() ? vector<MakeDrfSrcDef *>{} : sample->sources()) )
        {
          try
          {
            cal_sample.sourceRemarks.push_back( "Source: " + source->toGadrasLikeSourceString() );
          }catch( std::exception &e )
          {
            //ToDo: Do we need to handle the error better here?
            cerr << "Caught exception calling MakeDrfSrcDef::toGadrasLikeSourceString(): " << e.what() << endl;
          }

          // Everything about the source, as it was entered - recorded as an item of the file,
          //  which this tool reads back (the GADRAS form above cannot carry the uncertainties or
          //  assay details)
          try
          {
            MakeDrfCalc::CalFileSource recorded;
            recorded.spec = source->toSourceSpec();
            recorded.activityAtMeasurement = source->activityAtSpectrumTime();

            // Its peaks the curve is not fit to, so a reader can still compare them with the curve
            for( DrfPeak * const peak : sample->peaks() )
            {
              if( peak->m_peak && !peak->useForEffFit() && peak->m_peak->nuclearTransition()
                  && (peak->m_peak->parentNuclide() == source->nuclide()) )
                recorded.peaksNotFitTo.push_back( MakeDrfCalc::peakGammaEnergy( *peak->m_peak ) );
            }

            cal_sample.sources.push_back( std::move(recorded) );
          }catch( std::exception & )
          {
          }

          //If we have a distance, it goes in the title
          if( !input.fixedGeometry )
          {
            try
            {
              cal_sample.titleDistance = source->distance();
            }catch(...){}
          }//if( !input.fixedGeometry )

          // A spectrum with no start time is given the date its source was decayed to, which the
          //  user entered: the file then says when it was taken, as its sources need it to
          const string meas_date = source->measurementDateIso();
          if( !meas_date.empty() && SpecUtils::is_special( cal_sample.spectrum->start_time() ) )
          {
            const SpecUtils::time_point_t start = SpecUtils::time_from_string( meas_date.c_str() );
            if( !SpecUtils::is_special( start ) )
            {
              const shared_ptr<SpecUtils::Measurement> dated = make_shared<SpecUtils::Measurement>( *cal_sample.spectrum );
              dated->set_start_time( start );
              cal_sample.spectrum = dated;
            }
          }//if( the spectrum has no start time, but its source has a measurement date )
        }//for( MakeDrfSrcDef *source : sample->sources() )

        input.samples.push_back( std::move(cal_sample) );
      }//for( DrfSpecFileSample *sample : sampleWidgets )
    }//for( auto w : m_files->children()  )

    // The DRF itself - equation, covariance, measured points with their sources, geometry and
    //  response - so the N42 file is the complete record of the characterization.
    try
    {
      input.drf = assembleDrf( drfname.empty() ? string("Created DRF") : drfname, drfdescrip );
    }catch( std::exception &e )
    {
      cerr << "assembleCalFile: not embedding DRF: " << e.what() << endl;
    }

    return MakeDrfCalc::assembleCalFile( input );
  }catch( std::exception &e )
  {
    cerr << "Caught exception in assembleCalFile(): " << e.what();
  }//try / catch

  return nullptr;
}//std::shared_ptr<SpecMeas> assembleCalFile()


shared_ptr<DetectorPeakResponse> MakeDrf::assembleDrf( const string &name, const string &descrip ) const
{
  // A Monte-Carlo response generated in the embedded tool, or the one the tool currently holds
  //  (the measured-curve transfer is rebuilt from the fit by MakeDrfCalc::assembleDrf itself)
  shared_ptr<ceelo::DetectorResponse> mc_response = m_generatedMcResponse;
  if( mc_response && (mc_response->provenance.method == ceelo::ProductionMethod::CurveTransfer) )
    mc_response.reset();

  return MakeDrfCalc::assembleDrf( name, descrip, m_measuredPoints, geometryChoice(),
                                   currentFitResults(), mc_response );
}//std::make_shared<DetectorPeakResponse> assembleDrf() const;


void MakeDrf::writeCsvSummary( std::ostream &out,
                               std::string drfname, std::string drfdescription )
{
  // Line endings in the name and description are not read back (see MakeDrfCalc::writeCsvSummary);
  //  taken out here too, so the DRF assembled below is named as the file says.
  SpecUtils::ireplace_all( drfname, "\r", " ");
  SpecUtils::ireplace_all( drfname, "\n", " ");
  SpecUtils::ireplace_all( drfdescription, "\r", " ");
  SpecUtils::ireplace_all( drfdescription, "\n", " ");

  MakeDrfCalc::CsvSummaryInput input;
  input.name = drfname;
  input.description = drfdescription;
  input.fit = currentFitResults();
  input.dataPoints = m_dataPoints;
  input.measured = m_measuredPoints;
  input.efficiencyMultiple = m_dataEfficiencyMultiple;

  input.setback = detectorSetback();
  try
  {
    input.diameter = detectorDiameter();
  }catch( std::exception &e )
  {
    input.diameterError = e.what();
  }//try / catch

  for( const StatusItem &item : m_inputProblems )
    input.problems.push_back( item.plain );
  for( const StatusItem &item : m_fitProblems )
    input.problems.push_back( item.plain );

  try
  {
    input.geometry = geometryChoice().geometry;
  }catch( std::exception & )
  {
  }

  // For the IEEE 325 relative efficiency of the DRF being saved
  try
  {
    input.drf = assembleDrf( drfname, drfdescription );
  }catch( std::exception & )
  {
  }

  if( wApp )
    input.tzOffset = wApp->environment().timeZoneOffset();

  MakeDrfCalc::writeCsvSummary( out, input );
}//void writeCsvSummary( std::ostream & )




void MakeDrf::writeRefSheet( std::ostream &output, std::string drfname, std::string drfdescrip )
{
  // Use a lambda to read in the template XML, mostly just to control scope and have result be const
  auto get_tmplt_txt = []() -> string {
    const string docroot = wApp->docRoot();
    const string tmpltpath = SpecUtils::append_path(docroot,"InterSpec_resources/static_text/drf_ref_card.xml");
    
    std::ifstream tmpltfile( tmpltpath.c_str(), ios::in | ios::binary );
    if( !tmpltfile )
      return "Error opening reference card template text '" + tmpltpath + "'\n";
    
    std::stringstream tmplttxtstrm;
    tmplttxtstrm << tmpltfile.rdbuf();
    
    return tmplttxtstrm.str();
  };//get_tmplt_txt lamda
  
  // Lets gather all our general information
  const string tmplttxt = get_tmplt_txt();
  
  
  DetectorPeakResponse::EffGeometryType geom_type = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
  switch( m_geometry->currentIndex() )
  {
    case 0: geom_type = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;   break;
    case 1: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct;   break;
    case 2: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2;  break;
    case 3: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2;   break;
    case 4: geom_type = DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram; break;
    default: assert( 0 ); break;
  }//switch( m_geometry->currentIndex() )
  
  const double diam = [this]() -> double {try{return detectorDiameter();}catch(...){return 0.0;}}();
  const double setback = detectorSetback();
  const WString diameter = ((geom_type == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic) || (diam > 0.0))
                              ? WString::fromUTF8( PhysicalUnits::printToBestLengthUnits(diam) ) : WString("N/A");

  // One line on how the detector was described: its full geometry, or just the flat disk
  string geometry_txt;
  try
  {
    const MakeDrfCalc::GeometryChoice geom = geometryChoice();
    if( geom.geometry )
    {
      const ceelo::GeometryDescriptor &gd = *geom.geometry;
      char buffer[128];
      if( gd.shape == ceelo::DetectorShape::Cylinder )
      {
        const ceelo::CylinderDims dims = gd.cylinder_dims();
        snprintf( buffer, sizeof(buffer), "%.3g cm dia. x %.3g cm long cylinder", 2.0*dims.radius_cm, dims.full_length_cm );
      }else
      {
        snprintf( buffer, sizeof(buffer), "%.3g x %.3g cm face rectangular crystal",
                  2.0*gd.dimensions_cm[0], 2.0*gd.dimensions_cm[1] );
      }
      geometry_txt = string("Geometry: ") + buffer;
      if( (gd.crystal_material_index >= 0) && (gd.crystal_material_index < static_cast<int>(gd.materials.size())) )
        geometry_txt += ", " + gd.materials[gd.crystal_material_index].name;
      if( !gd.layers.empty() )
        geometry_txt += ", " + std::to_string( gd.layers.size() ) + " housing layer" + (gd.layers.size() > 1 ? "s" : "");
    }else if( setback > 0.0 )
    {
      geometry_txt = "Flat disk model, crystal setback " + PhysicalUnits::printToBestLengthUnits(setback);
    }else
    {
      geometry_txt = "Flat disk model";
    }
  }catch( std::exception & )
  {
  }
  
  const int tzOffsetSecs = static_cast<int>( wApp->environment().timeZoneOffset().count() ) * 60;
  const WDateTime now = WDateTime::currentDateTime().addSecs( tzOffsetSecs );
  const string date = now.date().toString("MMM d yyyy").toUTF8();
  
  // Energy range, m_chartLowerE, m_chartUpperE
  string eff_eqn = m_intrinsicEffAnswer->text().toUTF8();
  //SpecUtils::ireplace_all( eff_eqn, "*", "&times;" );
  
  // Lets keep the equation from spilling over to the next line without some proper formatting
  if( eff_eqn.size() > 110 )
  {
    const string::size_type plus_pos = eff_eqn.find( " + ", 100 );
    const string::size_type minus_pos = eff_eqn.find( " - ", 100 );
    const string::size_type break_pos = (plus_pos < minus_pos) ? plus_pos : minus_pos;
    if( break_pos != string::npos )
    {
      eff_eqn = "<div>" + eff_eqn.substr( 0, break_pos ) + "</div>"
                "<div style=\"padding-left: 7em\">" + eff_eqn.substr( break_pos ) + "</div>";
    }
  }//if( eff_eqn.size() > 110 )
  
  

  const bool effInMeV = isEffEqnInMeV();
  const auto fwhmForm = DetectorPeakResponse::ResolutionFnctForm( m_fwhmEqnType->currentIndex() );

  // The DRF being saved: its own efficiency (with a full geometry, its CeeLo response) gives the
  //  relative efficiency and the distance rows of the table, and it is what the QR code encodes.
  shared_ptr<const DetectorPeakResponse> drf;
  string drf_error;
  try
  {
    drf = assembleDrf( drfname, drfdescrip );
  }catch( std::exception &e )
  {
    drf_error = e.what();
  }

  // IEEE 325 relative efficiency (what vendor data sheets quote) - none for a fixed geometry, or a
  //  fit that does not reach 1332 keV - and the resolution at 661 keV.  Without a CeeLo response it
  //  is the flat-disk scaling of the intrinsic curve to 25 cm, which ignores the interaction depth,
  //  so is marked approximate.
  string rel_eff_txt;
  const double relEffPercent = drf ? drf->relativeEfficiencyIeee325() : -1.0;
  if( relEffPercent > 0.0 )
  {
    const char * const msg_id = drf->ceeloResponse() ? "md-html-rel-eff" : "md-html-rel-eff-approx";
    rel_eff_txt = WString::tr(msg_id).arg( SpecUtils::printCompact(relEffPercent, 3) ).toUTF8();
  }

  if( !m_fwhmCoefs.empty() )
  {
    const float fwhm661 = DetectorPeakResponse::peakResolutionFWHM( 661.7f, fwhmForm, m_fwhmCoefs );
    const string fwhm_txt = SpecUtils::printCompact( 100.0*fwhm661/661.7, 2 );
    rel_eff_txt += (rel_eff_txt.empty() ? "" : ", ") + WString::tr("md-html-fwhm-661").arg( fwhm_txt ).toUTF8();
  }//if( we have FWHM )

  string fwhm_eqn;
  if( m_fwhmCoefs.size() )
  {
    switch( fwhmForm )
    {
      case DetectorPeakResponse::kGadrasResolutionFcn:
      {
        // Mirrors DetectorPeakResponse::peakResolutionFWHM (GADRAS "form C"): a power law above
        //  661 keV; below it, the sign of P6 picks the branch.
        const float P6 = m_fwhmCoefs[0];
        const float P7 = (m_fwhmCoefs.size() > 1) ? m_fwhmCoefs[1] : 0.0f;
        const float P8 = (m_fwhmCoefs.size() > 2) ? m_fwhmCoefs[2] : 0.0f;

        char high_buffer[256] = { '\0' }, low_buffer[512] = { '\0' };
        snprintf( high_buffer, sizeof(high_buffer), "FWHM(keV) = 6.61 * %.5g * (x/661)<sup>%.5g</sup>", P7, P8 );

        if( P6 == 0.0f )
        {
          fwhm_eqn = high_buffer;
        }else
        {
          if( P6 > 0.0f )
          {
            snprintf( low_buffer, sizeof(low_buffer),
                      "FWHM(keV) = sqrt( (%.5g * (661 - x)/661)<sup>2</sup>"
                      " + (6.61 * %.5g * (x/661)<sup>%.5g</sup>)<sup>2</sup> )", P6, P7, P8 );
          }else
          {
            // The low-energy power is a constant, P8^(1/ln(1 - P6)); give its value
            const double power = std::pow( static_cast<double>(P8), 1.0/std::log(1.0 - P6) );
            snprintf( low_buffer, sizeof(low_buffer),
                      "FWHM(keV) = 6.61 * %.5g * (max(x,30)/661)<sup>%.5g</sup>", P7, power );
          }

          fwhm_eqn = "<div class=\"gadras-fcn\">x &#8804; 661: " + string(low_buffer) + "</div>"
                     "<div class=\"gadras-fcn\">x &gt; 661: " + string(high_buffer) + "</div>";
        }//if( P6 == 0 ) / else
        break;
      }//case DetectorPeakResponse::kGadrasResolutionFcn:
        
      case DetectorPeakResponse::kSqrtEnergyPlusInverse:
      {
        fwhm_eqn = "FWHM(keV) = sqrt(";
        for( size_t i = 0; i < m_fwhmCoefs.size(); ++i )
        {
          if( i == 0 )
            fwhm_eqn += ((m_fwhmCoefs[i] < 0.0) ? " -" : "");
          else
            fwhm_eqn += ((m_fwhmCoefs[i] < 0.0) ? " - " : " + ");
          
          char buffer[64] = { '\0' };
          snprintf( buffer, sizeof(buffer), "%.4g", fabs(m_fwhmCoefs[i]) );
          fwhm_eqn += buffer;
          
          if( i == 1 )
            fwhm_eqn += "*x";
          else if( i == 2 )
            fwhm_eqn += "/x";
        }
        fwhm_eqn += ")";
        break;
      }//case DetectorPeakResponse::kSqrtEnergyPlusInverse:
        
      case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      {
        assert( m_fwhmCoefs.size() == 2 );
        const float A0 = (m_fwhmCoefs.size()) > 0 ? m_fwhmCoefs[0] : 0.0f;
        const float A1 = (m_fwhmCoefs.size()) > 1 ? m_fwhmCoefs[1] : 0.0f;
        
        char buffer[128] = { '\0' };
        snprintf( buffer, sizeof(buffer), "FWHM(keV) = %.4g + %.4g*sqrt(x)", A0, A1 );
        fwhm_eqn = buffer;
        break;
      }//case DetectorPeakResponse::kConstantPlusSqrtEnergy:
        
      case DetectorPeakResponse::kSqrtPolynomial:
      {
        fwhm_eqn = "FWHM(keV) = sqrt(";
        for( size_t i = 0; i < m_fwhmCoefs.size(); ++i )
        {
          if( i == 0 )
            fwhm_eqn += ((m_fwhmCoefs[i] < 0.0) ? " -" : "");
          else
            fwhm_eqn += ((m_fwhmCoefs[i] < 0.0) ? " - " : " + ");
          
          // The polynomial is in MeV: FWHM = sqrt( A0 + A1*(x/1000) + A2*(x/1000)^2 + ... )
          char buffer[64] = { '\0' };
          snprintf( buffer, sizeof(buffer), "%.4g", fabs(m_fwhmCoefs[i]) );
          fwhm_eqn += buffer;
          
          if( i == 1 )
            fwhm_eqn += "*(x/1000)";
          else if( i > 1 )
            fwhm_eqn += "*(x/1000)<sup>" + std::to_string(i) + "</sup>";
        }
        fwhm_eqn += ")";
        
        break;
      }//case DetectorPeakResponse::kSqrtPolynomial:
        
        
      case DetectorPeakResponse::kNumResolutionFnctForm:
        assert( 0 );
        break;
    }//switch( fwhmForm )
  }//if( m_fwhmCoefs.size() )
  
  stringstream efftable;
  const double eff_energies[] = { 59.5, 185.7, 413.7, 661.7, 1001.0, 1460.8, 2614.5 };
  const int eff_dist_cm[] = { 25, 50, 75, 100, 250 };
  
  efftable << "<table class=\"eff-table\">\n"
              "\t\t<caption>" << WString::tr("md-html-eff-table-caption").toUTF8() << "</caption>\n"
              "\t<thead>\n"
              "\t\t<tr><th></th>";
  char buffer[128] = { '\0' };
  for( const double energy : eff_energies )
  {
    if( (energy < (m_effLowerEnergy - 10)) || (energy > (m_effUpperEnergy + 10)) )
      continue;
    
    snprintf( buffer, sizeof(buffer), "<th>%.0f&nbsp;keV</th>", std::round(energy) );
    efftable << buffer;
  }
  efftable << "</tr>\n\t</thead>\n"
              "\t<tbody>\n";
  
  switch( geom_type )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
      efftable << "\t<tr><th>" << WString::tr("md-html-Intrinsic").toUTF8() << "</th>";
      break;
    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
      efftable << "\t<tr><th>" << WString::tr("md-html-Intrinsic").toUTF8() << "</th>";
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      efftable << "\t<tr><th>" << WString::tr("Efficiency").toUTF8() << "</th>";
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      efftable << "\t<tr><th>" << WString::tr("Efficiency").toUTF8() << "/cm2</th>";
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      efftable << "\t<tr><th>" << WString::tr("Efficiency").toUTF8() << "/m2</th>";
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      efftable << "\t<tr><th>" << WString::tr("Efficiency").toUTF8() << "/gram</th>";
      break;
  }//switch( geom_type )
  
 
  for( double raw_energy : eff_energies )
  {
    if( (raw_energy < (m_effLowerEnergy - 10)) || (raw_energy > (m_effUpperEnergy + 10)) )
      continue;
    
    const float energy = raw_energy / (effInMeV ? 1000.0f : 1.0f);
    const float intrinsic_eff = static_cast<float>( m_dataEfficiencyMultiple
                            * DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, m_effEqnCoefs ) );
    snprintf( buffer, sizeof(buffer), "<td>%.3G</td>", 100.0*intrinsic_eff );
    efftable << buffer;
  }
  efftable << "\t</tr>\n";
  
  if( (geom_type == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
     || (geom_type == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute) )
  {
    assert( geom_type != DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
    
    // The DRF's own answer at each distance - with a full geometry that includes the near field,
    //  which the flat-disk product below (the fallback) does not.
    for( const int dist_cm : eff_dist_cm )
    {
      efftable << "\t<tr><th>" << dist_cm << " cm</th>";
      for( double raw_energy : eff_energies )
      {
        if( (raw_energy < (m_effLowerEnergy - 10)) || (raw_energy > (m_effUpperEnergy + 10)) )
          continue;
        
        const float energy = raw_energy / (effInMeV ? 1000.0f : 1.0f);
        double abs_eff = -1.0;
        try
        {
          if( drf && drf->isValid() )
            abs_eff = drf->efficiency( static_cast<float>(raw_energy), dist_cm*PhysicalUnits::cm );
        }catch( std::exception & )
        {
        }

        if( abs_eff < 0.0 )
        {
          const float intrinsic_eff = static_cast<float>( m_dataEfficiencyMultiple
                              * DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, m_effEqnCoefs ) );
          abs_eff = intrinsic_eff * DetectorPeakResponse::fractionalSolidAngle( diam, dist_cm*PhysicalUnits::cm + setback );
        }

        snprintf( buffer, sizeof(buffer), "<td>%.2G</td>", 100.0*abs_eff );
        efftable << buffer;
      }
      efftable << "\t</tr>\n";
    }//for( const auto dist : eff_dist )
  }//if( !is_fixed_geometry )
  
  efftable << "\t</tbody>\n"
              "</table>\n";
  
  WLength chart_width(5*96,WLength::Unit::Pixel), chart_height(3*96,WLength::Unit::Pixel);
  
  Wt::WSvgImage eff_chart( chart_width, chart_height, false );

  {// begin make DRF chart
    MakeDrfChart::FitImageInput input;
    input.fit = currentFitResults();
    try
    {
      input.geometry = geometryChoice();
    }catch( std::exception & )
    {
      //An unusable geometry: the points are drawn on the flat disk
    }
    input.geometry.diameter = m_dataDiameter;
    input.geometry.setback = setback;
    input.geometry.efficiencyMultiple = m_dataEfficiencyMultiple;
    input.points = m_dataPoints;
    input.showUnusedPoints = PLOT_UNUSED_EFF_POINTS;
    input.theme = nullptr;  //A printable page: the default (light) colors, whatever the app's theme

    MakeDrfChart::paintFitImage( eff_chart, input );
  }// end make DRF chart
  
  stringstream eff_chart_svg;
  eff_chart.write( eff_chart_svg );
  
  // The sheet has no QR code if this build cant make them
  string qr_code, qr_note;
#if( USE_QR_CODES )
  try
  {
    if( !drf )
      throw runtime_error( drf_error );
    
    // The URL carries the detector's shape, but not a Monte-Carlo response - that is orders of
    //  magnitude past what a QR code holds.  Say so on the sheet.
    if( drf->ceeloResponse() )
      qr_note = WString::tr("md-qr-no-mc-note").toUTF8();
    
    const string url = drf->toAppUrlQr();
    
    tuple<std::string,int,QrCode::ErrorCorrLevel> qr_and_size
              = QrCode::utf8_string_to_svg_qr( url, QrCode::ErrorCorrLevel::About30Percent, 5 );
    
    qr_code = get<0>(qr_and_size);
  }catch(std::exception &e )
  {
    qr_code = WString::tr("app-qr-err").arg(e.what()).toUTF8();
    cerr << qr_code << endl;
  }
#endif //USE_QR_CODES
  
  
  WTemplate tmplt;
  // tmplttxt is unsafe HTML because of <head> tag and stuff, so we dont want Wt to filter it
  tmplt.setTemplateText( WString::fromUTF8(tmplttxt), TextFormat::UnsafeXHTML );
  // User-entered text goes into the HTML as text, not markup
  const string drfname_html = Wt::Utils::htmlEncode( drfname );
  const string drfdescrip_html = Wt::Utils::htmlEncode( drfdescrip );
  tmplt.bindString("drf-name", drfname_html, TextFormat::UnsafeXHTML );
  tmplt.bindString("drf-desc", drfdescrip_html, TextFormat::UnsafeXHTML );
  tmplt.bindString("diameter", diameter, TextFormat::UnsafeXHTML );
  tmplt.bindString("geometry", Wt::Utils::htmlEncode(geometry_txt), TextFormat::UnsafeXHTML );
  tmplt.bindString("date", date, TextFormat::UnsafeXHTML );
  tmplt.bindString("rel-eff", rel_eff_txt, TextFormat::UnsafeXHTML );
  tmplt.bindString("eff-eqn", eff_eqn, TextFormat::UnsafeXHTML );
  tmplt.bindString("fwhm-eqn", fwhm_eqn, TextFormat::UnsafeXHTML );
  tmplt.bindString("eff-table", efftable.str(), TextFormat::UnsafeXHTML );
  tmplt.bindString("eff-svg", eff_chart_svg.str(), TextFormat::UnsafeXHTML );
  tmplt.bindString("qr-code-title", drfname_html, TextFormat::UnsafeXHTML );
  tmplt.bindString("qr-code", qr_code, TextFormat::UnsafeXHTML );
  tmplt.bindString("qr-code-summary", drfdescrip_html, TextFormat::UnsafeXHTML );
  tmplt.bindString("qr-code-note", qr_note, TextFormat::UnsafeXHTML );
  
  
  tmplt.renderTemplate( output );
}//void writeRefSheet(...)


bool MakeDrf::isEffEqnInMeV() const
{
  return (m_effEqnUnits->currentIndex() == 1);
}//bool isEffEqnInMeV() const


double MakeDrf::detectorDiameter() const
{
  const double diam = geometryChoice().diameter;
  if( diam <= 0.0 )
    throw runtime_error( "Detector diameter less than or equal to zero." );
  return diam;
}//double detectorDiameter() const


double MakeDrf::detectorSetback() const
{
  // In geometry mode the entered setback is a hidden, stale field; the geometry places the crystal.
  if( m_geomMode && m_geomMode->isChecked() )
  {
    try
    {
      return geometryChoice().setback;
    }catch( std::exception & )
    {
      return 0.0;
    }
  }//if( geometry mode )

  return enteredSetback();
}//double detectorSetback() const


double MakeDrf::enteredEfficiencyMultiple() const
{
  const string txt = SpecUtils::trim_copy( m_efficiencyMultiple ? m_efficiencyMultiple->text().toUTF8() : string() );
  if( txt.empty() )
    return 1.0;

  double multiple = 0.0;
  if( !SpecUtils::parse_double( txt.c_str(), txt.size(), multiple )
      || !(multiple > 0.0) || !std::isfinite(multiple) )
    throw runtime_error( WString::tr("md-err-eff-multiple-invalid").toUTF8() );

  return multiple;
}//double enteredEfficiencyMultiple() const


double MakeDrf::enteredSetback() const
{
  try
  {
    const double sb = PhysicalUnits::stringToDistance( m_detSetback->text().toUTF8() );
    return (sb > 0.0) ? sb : 0.0;
  }catch(...)
  {
  }

  return 0.0;
}//double enteredSetback() const


void MakeDrf::useSourceLibrary( const vector<shared_ptr<const SrcLibLineInfo>> &srcs, 
                               const bool auto_populate )
{
  for( auto w : m_files->children() )
  {
    auto f = dynamic_cast<DrfSpecFile *>( w );
    if( f )
    {
      for( DrfSpecFileSample *sample : f->fileSamples() )
        sample->addSourceLibrary( srcs, auto_populate );
    }//if( this is a DrfSpecFile widget )
  }//for( auto w : m_files->children() )
  
}//void useSourceLibrary( const vector<SrcLibLineInfo> &srcs );


vector<FitSkewSpectrumInput> MakeDrf::skewFitSpectra()
{
  const shared_ptr<const SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const set<int> &foreground_samples = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );

  vector<FitSkewSpectrumInput> answer;
  for( WWidget *w : m_files->children() )
  {
    DrfSpecFile * const fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget )
      continue;

    for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
    {
      FitSkewSpectrumInput input;
      input.spectrum = sample->summedMeasurement();
      input.title = WString::fromUTF8( sample->plainTitle() );
      input.isBackground = sample->isBackground();
      input.isDisplayedForeground = foreground && (sample->measurement() == foreground)
                                    && (sample->samples() == foreground_samples);

      // The "selected" peaks are whole ROIs: every peak sharing a continuum with a peak being used
      set<shared_ptr<const PeakContinuum>> used_rois;
      for( DrfPeak *peak : sample->peaks() )
      {
        input.allPeaks.push_back( peak->m_peak );
        if( peak->useForEffFit() )
          used_rois.insert( peak->m_peak->continuum() );
      }

      for( const shared_ptr<const PeakDef> &peak : input.allPeaks )
      {
        if( used_rois.count( peak->continuum() ) )
          input.selectedPeaks.push_back( peak );
      }

      if( input.spectrum && !input.allPeaks.empty() )
        answer.push_back( std::move(input) );
    }//for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
  }//for( WWidget *w : m_files->children() )

  return answer;
}//vector<FitSkewSpectrumInput> skewFitSpectra()


void MakeDrf::replacePeaks( const map<shared_ptr<const PeakDef>,shared_ptr<const PeakDef>> &old_to_new )
{
  if( old_to_new.empty() )
    return;

  const shared_ptr<const SpecMeas> foreground = m_interspec->measurment( SpecUtils::SpectrumType::Foreground );
  const set<int> &foreground_samples = m_interspec->displayedSamples( SpecUtils::SpectrumType::Foreground );
  const shared_ptr<PeakModel> peak_model = m_interspec->peakModel();

  bool any_replaced = false;
  for( WWidget *w : m_files->children() )
  {
    DrfSpecFile * const fileWidget = dynamic_cast<DrfSpecFile *>( w );
    if( !fileWidget )
      continue;

    for( DrfSpecFileSample *sample : fileWidget->fileSamples() )
    {
      // The displayed foreground's peaks go through the PeakModel, so the spectrum chart shows them
      const bool is_foreground = foreground && (sample->measurement() == foreground)
                                 && (sample->samples() == foreground_samples);
      if( sample->replacePeaks( old_to_new, is_foreground ? peak_model.get() : nullptr ) )
        any_replaced = true;
    }
  }//for( WWidget *w : m_files->children() )

  if( any_replaced )
    handleSourcesUpdates();
}//void replacePeaks(...)
