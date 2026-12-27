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
#include <cmath>
#include <string>
#include <iostream>
#include <algorithm>

#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WComboBox.h>
#include <Wt/WCheckBox.h>
#include <Wt/WGridLayout.h>
#include <Wt/WPushButton.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WImage.h>

#include <Wt/Json/Array.h>
#include <Wt/Json/Value.h>
#include <Wt/Json/Object.h>
#include <Wt/Json/Parser.h>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/ParseUtils.h"
#include "SpecUtils/StringAlgo.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/GpsSpeed.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/LeafletRadMap.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/HelpSystem.h"

#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
#include <Wt/Utils.h>
#include "SpecUtils/Filesystem.h"
#include "InterSpec/InterSpecServer.h"
#endif


#if( IOS )
#include "InterSpec/InterSpecApp.h"
#endif

using namespace Wt;
using namespace std;

namespace
{
  void showMapWindow( const std::shared_ptr<const SpecMeas> meas,
                     const set<int> &sample_numbers,
                     const vector<string> &detector_names,
                     std::function<void(LeafletRadMapWindow *)> on_create )
  {
    LeafletRadMapWindow *window = AuxWindow::make<LeafletRadMapWindow>();
    
    LeafletRadMap *gpsmap = window->map();
    gpsmap->displayMeasurementOnMap( meas, sample_numbers, detector_names );
    
    if( on_create )
      on_create( window );
  }//void showMapWindow(...)
}//namespace


SimpleDialog *LeafletRadMap::showForMeasurement( const std::shared_ptr<const SpecMeas> meas,
                                                 const set<int> &sample_numbers,
                                                 const vector<string> &detector_names,
                                                 function<void(LeafletRadMapWindow *)> on_create,
                                                 const bool forceNoWarning )
{
  InterSpec *viewer = InterSpec::instance();
  viewer->useMessageResourceBundle( "LeafletRadMap" );
  
  const bool showWarning = UserPreferences::preferenceValue<bool>( "ShowMapDataWarning", viewer );
  
  if( forceNoWarning || !showWarning )
  {
    showMapWindow( meas, sample_numbers, detector_names, on_create );
    return nullptr;
  }//if( !showWarning )
  
  // Show a warning dialog about requesting the data, before proceeding
  
  WString msg = WString::tr("lrm-pre-warn-content");
  
  const string user_key = LeafletRadMap::get_user_arcgis_key();
  if( user_key.length() > 6 )
  {
    msg.arg( WString::tr("lrm-pre-warn-user-key").arg(user_key.substr(0,6)) );
  }else if( !user_key.empty() )
  {
    msg.arg( WString::tr("lrm-pre-warn-invalid-user-key") );
  }else
  {
    msg.arg( "" );
  }
  
  SimpleDialog *dialog = SimpleDialog::make( WString::tr("lrm-pre-warn-title") );
  dialog->setWidth( 400 );
  
  WText *message = dialog->contents()->addNew<WText>( msg );
  message->addStyleClass( "content" );
  message->setInline( false );

  WCheckBox *cb = dialog->contents()->addNew<WCheckBox>( WString::tr("lrm-pre-warn-dont-ask") );
  cb->addStyleClass( "DialogOptions" );
  cb->setInline( false );
  cb->checked().connect( cb, [cb](){
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
      UserPreferences::setPreferenceValue("ShowMapDataWarning", !cb->isChecked(), viewer);
  } );
  
  WPushButton *accept = dialog->addButton( WString::tr("lrm-pre-warn-proceed-btn"), WidgetUtils::ButtonRole::Affirm );
  accept->clicked().connect( accept, [meas, sample_numbers, detector_names, on_create](){
    showMapWindow( meas, sample_numbers, detector_names, on_create );
  } );
  WPushButton *cancel = dialog->addButton( WString::tr("Cancel"), WidgetUtils::ButtonRole::Dismiss );
  cancel->clicked().connect( cancel, [](){
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
      UserPreferences::setPreferenceValue("ShowMapDataWarning", true, viewer);
  } );
  accept->setFocus();
  
  return dialog;
}//


LeafletRadMapWindow::LeafletRadMapWindow()
: AuxWindow( WString::tr("lrm-window-title"),
            (Wt::WFlags<AuxWindowProperties>(AuxWindowProperties::TabletNotFullScreen)
             | AuxWindowProperties::SetCloseable
             | AuxWindowProperties::EnableResize) ),
  m_map( nullptr ),
  m_tileLoadWarningBtn( nullptr )
{
  InterSpec *viewer = InterSpec::instance();
  viewer->useMessageResourceBundle( "LeafletRadMap" );

  m_map = contents()->addNew<LeafletRadMap>();
  m_map->setHeight( WLength(100,WLength::Unit::Percentage) );

  m_map->tileLoadFailed().connect( this, &LeafletRadMapWindow::handleTileLoadFailed );

  AuxWindow::addHelpInFooter( footer(), "leaflet-rad-map" );

  WPushButton *closeButton = addCloseButtonToFooter();
  closeButton->clicked().connect( this, &AuxWindow::hide );

  finished().connect( this, [this](){ AuxWindow::deleteAuxWindow( this ); } );
  
  resizeScaledWindow( 0.8, 0.8 );
  
  show();
  
  if( viewer && (viewer->renderedHeight() > 100) )
  {
    float safeAreas[4] = { 0.0f };
    
#if( IOS )
    InterSpecApp *app = dynamic_cast<InterSpecApp *>(wApp);
    if( app )
    {
      InterSpecApp::DeviceOrientation orientation = InterSpecApp::DeviceOrientation::Unknown;
      app->getSafeAreaInsets( orientation, safeAreas[0], safeAreas[1], safeAreas[2], safeAreas[3] );
    }//if( app )
#endif
    setMaximumSize( WLength::Auto, viewer->renderedHeight() - std::max(0.5f*(safeAreas[0]+safeAreas[2]),6.0f) );
  }//if( we know the screens size )
  
  resizeToFitOnScreen();
  centerWindowHeavyHanded();
}//LeafletRadMapWindow constructor
  
  
LeafletRadMapWindow::~LeafletRadMapWindow()
{
}


LeafletRadMap *LeafletRadMapWindow::map()
{
  return m_map;
}


void LeafletRadMapWindow::handleTileLoadFailed()
{
  if( m_tileLoadWarningBtn )
    return;

  m_tileLoadWarningBtn = footer()->insertWidget( 0, std::make_unique<WPushButton>( WString::tr( "lrm-tile-load-btn" ) ) );

  m_tileLoadWarningBtn->clicked().connect( m_tileLoadWarningBtn, [](){
    SimpleDialog *dialog = SimpleDialog::make( WString::tr( "lrm-tile-load-dialog-title"),
                                            WString::tr( "lrm-tile-load-dialog-content" ) );
    dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
  } );
}//void LeafletRadMapWindow::handleTileLoadFailed()


LeafletRadMap::LeafletRadMap()
 : Wt::WContainerWidget(),
  m_meas(),
  m_map_holder( nullptr ),
  m_energy_range_row( nullptr ),
  m_filter_type( nullptr ),
  m_filter_lower_energy_grp( nullptr ),
  m_filter_lower_energy( nullptr ),
  m_filter_upper_energy_grp( nullptr ),
  m_filter_upper_energy( nullptr ),
  // Attach signal to InterSpec instance, to avoid signal not being exposed when we should this in a AuxWindow
  m_displaySamples( /* this */ InterSpec::instance(), "loadSamples", false ),
  m_tileLoadFailed( InterSpec::instance(), "tileLoadFailed", false ),
  m_loadSelected()
{
  //addStyleClass( "LeafletRadMap" );
  addStyleClass( "LeafletRadMapWidget" );

  // Load Leaflet 1.9.3 (20221118), see https://leafletjs.com/index.html
  wApp->useStyleSheet( "InterSpec_resources/assets/js/leaflet/leaflet_1.9.3/leaflet.css" );
  wApp->require( "InterSpec_resources/assets/js/leaflet/leaflet_1.9.3/leaflet.js" );

  // Load Esri Leaflet 3.1.10 (20230117), see https://github.com/Esri/esri-leaflet
  wApp->require( "InterSpec_resources/assets/js/leaflet/esri-leaflet_3.1.10/esri-leaflet.js" );
  
  // Load Esri Leaflet Vector Tile Plugin 4.0.0 (20220902), see https://github.com/Esri/esri-leaflet-vector
  wApp->require( "InterSpec_resources/assets/js/leaflet/esri-leaflet-vector_4.0.0/esri-leaflet-vector.js" );

  // Load Leaflet-Geoman 2.14.1 (20230118), see https://github.com/geoman-io/leaflet-geoman
  wApp->useStyleSheet( "InterSpec_resources/assets/js/leaflet/leaflet-geoman-free_2.14.1/leaflet-geoman.css" );
  wApp->require( "InterSpec_resources/assets/js/leaflet/leaflet-geoman-free_2.14.1/leaflet-geoman.min.js" );
      
  // Include d3-polygon 3.0.1 (20210605), see https://github.com/d3/d3-polygon
  wApp->require( "InterSpec_resources/assets/js/leaflet/d3-polygon/d3-polygon.min.js" );
    
  // Include Leaflet.heat 0.2.0 (20151026), see https://github.com/Leaflet/Leaflet.heat
  wApp->require( "InterSpec_resources/assets/js/leaflet/leaflet-heat_0.2.0/leaflet-heat.js" );

  // Include leaflet-markercluster 1.5.3 (20211017), see https://github.com/Leaflet/Leaflet.markercluster
  wApp->require( "InterSpec_resources/assets/js/leaflet/leaflet-markercluster_1.5.3/leaflet.markercluster-src.js" );
      
  // Include Leaflet.EasyButton 2.4.0 (20190110), see https://github.com/CliffCloud/Leaflet.EasyButton
  wApp->useStyleSheet( "InterSpec_resources/assets/js/leaflet/leaflet-EasyButton_2.4.0/easy-button.css" );
  wApp->require( "InterSpec_resources/assets/js/leaflet/leaflet-EasyButton_2.4.0/easy-button.js" );
  
  // Include Leaflet.Measure 20e0e7d (20230426), see https://github.com/ptma/Leaflet.Measure/commits/master/
  wApp->useStyleSheet( "InterSpec_resources/assets/js/leaflet/Leaflet.Measure/src/leaflet.measure.css" );
  wApp->require( "InterSpec_resources/assets/js/leaflet/Leaflet.Measure/src/leaflet.measure.js" );
  
  // Finally include our JS/CSS
  wApp->useStyleSheet( "InterSpec_resources/LeafletRadMap.css" );
  wApp->require( "InterSpec_resources/LeafletRadMap.js" );

  
  m_displaySamples.connect( this, [this]( const std::string &s1, const std::string &s2 ){
    handleLoadSamples( s1, s2 );
  } );

  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( viewer )
  {
    viewer->useMessageResourceBundle( "LeafletRadMap" );
    viewer->displayedSpectrumChanged().connect( this, &LeafletRadMap::handleDisplayedSpectrumChanged );
  }

  WGridLayout *grid = setLayout( std::make_unique<WGridLayout>() );
  grid->setContentsMargins(0, 0, 0, 0);
  grid->setVerticalSpacing( 0 );
  grid->setHorizontalSpacing( 0 );
  grid->setRowStretch( 0, 1 );
  grid->setColumnStretch( 0, 1 );

  m_map_holder = grid->addWidget( std::make_unique<WContainerWidget>(), 0, 0 );
  m_map_holder->addStyleClass( "LeafletRadMap" );

  m_energy_range_row = grid->addWidget( std::make_unique<WContainerWidget>(), 1, 0 );
  m_energy_range_row->addStyleClass( "EnergyRangeRow" );

  WContainerWidget *ene_grp = m_energy_range_row->addNew<WContainerWidget>();
  ene_grp->addStyleClass( "EnergyRangeGrp" );
  WLabel *label = ene_grp->addNew<WLabel>( WString::tr("lrm-filter-label") );
  m_filter_type = ene_grp->addNew<WComboBox>();
  label->setBuddy( m_filter_type );
  m_filter_type->addItem( WString::tr("lrm-filter-none") );
  m_filter_type->addItem( WString::tr("lrm-filter-energy-range") );
  m_filter_type->addItem( WString::tr("lrm-filter-peaks-in-range") );
  m_filter_type->activated().connect( this, &LeafletRadMap::handleEnergyFilterChange );

  m_filter_lower_energy_grp = m_energy_range_row->addNew<WContainerWidget>();
  m_filter_lower_energy_grp->addStyleClass( "EnergyRangeGrp" );
  label = m_filter_lower_energy_grp->addNew<WLabel>( WString::tr("lrm-lower-energy") );
  m_filter_lower_energy = m_filter_lower_energy_grp->addNew<NativeFloatSpinBox>();
  m_filter_lower_energy->setSpinnerHidden();
  m_filter_lower_energy->setWidth( 45 );
  m_filter_lower_energy->valueChanged().connect( this, &LeafletRadMap::handleEnergyFilterChange );
  m_filter_lower_energy->setValue( 0.0f );

  m_filter_upper_energy_grp = m_energy_range_row->addNew<WContainerWidget>();
  m_filter_upper_energy_grp->addStyleClass( "EnergyRangeGrp" );
  label = m_filter_upper_energy_grp->addNew<WLabel>( WString::tr("lrm-upper-energy") );
  m_filter_upper_energy = m_filter_upper_energy_grp->addNew<NativeFloatSpinBox>();
  m_filter_upper_energy->setSpinnerHidden();
  m_filter_upper_energy->setWidth( 45 );
  m_filter_upper_energy->valueChanged().connect( this, &LeafletRadMap::handleEnergyFilterChange );
  m_filter_upper_energy->setValue( 0.0f );

  m_filter_type->setCurrentIndex( 0 );
  m_filter_lower_energy_grp->hide();
  m_filter_upper_energy_grp->hide();

  // Add spacer div to push help icon to the right
  WContainerWidget *spacer = m_energy_range_row->addNew<WContainerWidget>();
  spacer->addStyleClass( "EnergyFilterSpacer" );

  // Add help icon
  const WString tt = WString::tr("lrm-energy-filter-help");
  WImage *img = m_energy_range_row->addNew<WImage>();
  img->setImageLink(Wt::WLink("InterSpec_resources/images/help_minimal.svg") );
  img->setStyleClass("Wt-icon EnergyFilterHelp");
  img->decorationStyle().setCursor( Wt::Cursor::WhatsThis );

  HelpSystem::attachToolTipOn( img, tt, true,
                              HelpSystem::ToolTipPrefOverride::AlwaysShow );

  m_energy_range_row->hide();
}//LeafletRadMap


LeafletRadMap::~LeafletRadMap()
{
}//~LeafletRadMap()


Wt::JSignal<> &LeafletRadMap::tileLoadFailed()
{
  return m_tileLoadFailed;
}//tileLoadFailed()


#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
std::string LeafletRadMap::get_user_arcgis_key()
{
  try
  {
    // A user specified arcgis 
    const string user_data_dir = InterSpec::writableDataDirectory();
    const string user_key_file = SpecUtils::append_path(user_data_dir, "arcgis_key.txt" );
    
    string user_key;
    
    
    if( !SpecUtils::is_file( user_key_file ) )
    {
#if( BUILD_AS_ELECTRON_APP || BUILD_AS_OSX_APP || BUILD_AS_WX_WIDGETS_APP )
      try
      {
        const string app_data_dir = InterSpec::staticDataDirectory();
        
        const InterSpecServer::DesktopAppConfig app_config
                      = InterSpecServer::DesktopAppConfig::init( app_data_dir, user_data_dir );
        
        if( app_config.m_arcgis_key.empty() )
          return "";
        
        user_key = app_config.m_arcgis_key;
      }catch( std::exception & )
      {
        // This error would have already been reported to the user on application startup.
        return "";
      }
#else
      return "";
#endif
    }else
    {
      std::vector<char> data;
      SpecUtils::load_file_data( user_key_file.c_str(), data );
      user_key = string( begin(data), end(data) );
    }//if( "arcgis_key.txt" not present ) / else ( "arcgis_key.txt" is present )
    
    // Remove characters we dont expect
    while( !user_key.empty() )
    {
      const size_t pos = user_key.find_first_of( "\t\n \r\n{}'\"" );
      if( pos == std::string::npos )
        break;
      user_key.erase( begin(user_key) + pos );
    }//while( !user_key.empty() )
      
    SpecUtils::trim(user_key); //jic other white-space characters?
      
    // And to be super-careful
    auto wkey = WString::fromUTF8(user_key);
    Wt::Utils::removeScript(wkey);
    user_key = wkey.toUTF8();
      
    //We could test the key starts with "AAPK", but we wont right now
    //  Also, looks like it should just contain letters, numbers, _, and -  
    
    return user_key;
  }catch( std::exception &e )
  {
    
  }//
  
  return "empty";
}//std::string LeafletRadMap::get_user_arcgis_key()
#endif


void LeafletRadMap::defineJavaScript()
{
  string key = LEAFLET_MAPS_KEY;
  
  // Look for a user specified maps key.
#if( BUILD_AS_ELECTRON_APP || IOS || ANDROID || BUILD_AS_OSX_APP || BUILD_AS_LOCAL_SERVER || BUILD_AS_WX_WIDGETS_APP )
  key = LeafletRadMap::get_user_arcgis_key();
  
  if( key.length() > 6 )
  {
    passMessage( WString::tr("lrm-will-use-user-key").arg(key.substr(0,6)),
                WarningWidget::WarningMsgLevel::WarningMsgInfo );
  }else if( key.length() )
  {
    passMessage( WString::tr("lrm-user-key-invalid"),
                WarningWidget::WarningMsgLevel::WarningMsgHigh );
  }
#endif
  
  if( key.length() < 6 )
    key = LEAFLET_MAPS_KEY;
  
  // The translations may have quotes in them (e.g., "Copier l'URL" in French)
  const string options = "{apiKey: " + WString::fromUTF8(key).jsStringLiteral() +
    ", foregroundTxt: " + WString::tr("Foreground").jsStringLiteral() +
    ", backgroundTxt: " + WString::tr("Background").jsStringLiteral() +
    ", secondaryTxt: " + WString::tr("Secondary").jsStringLiteral() +
    ", gammaTxt: " + WString::tr("Gamma").jsStringLiteral() +
    ", displayedAsTxt: " + WString::tr("lrm-displayed-as").jsStringLiteral() +
    ", cpsText: " + WString::tr("CPS").jsStringLiteral() +
    ", loadTxt: " + WString::tr("Load").jsStringLiteral() +
    ", measurementsAsTxt: " + WString::tr("lrm-measurements-as").jsStringLiteral() +
    ", loadTxtShort: " + WString::tr("lrm-load-meas-as-short").jsStringLiteral() +
    ", realTimeTxt: " + WString::tr("Real Time").jsStringLiteral() +
    ", liveTimeTxt: " + WString::tr("Live Time").jsStringLiteral() +
    ", speedTxt: " + WString::tr("Speed").jsStringLiteral() +
    ", copyGoogleMapsTxt: " + WString::tr("lrm-copy-google-maps").jsStringLiteral() +
    ", copyBingMapsTxt: " + WString::tr("lrm-copy-bing-maps").jsStringLiteral() +
    ", copyUrlSuccessTxt: " + WString::tr("lrm-copy-url-success").jsStringLiteral() +
    ", copyUrlFailTxt: " + WString::tr("lrm-copy-url-fail").jsStringLiteral() +
    ", copyUrlNoGpsTxt: " + WString::tr("lrm-copy-url-no-gps").jsStringLiteral() +
  "}";
  
  setJavaScriptMember( "map", "new LeafletRadMap(" + m_map_holder->jsRef() + "," + options + ");");

  for( const string &js : m_pendingJs )
    doJavaScript( js );
  m_pendingJs.clear();
  m_pendingJs.shrink_to_fit();
}//void defineJavaScript()


void LeafletRadMap::doJavaScript( const std::string& js )
{
  if( isRendered() )
    WContainerWidget::doJavaScript( js );
  else
    m_pendingJs.push_back( std::move(js) );
}//doJavaScript(...)


void LeafletRadMap::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  const bool renderFull = flags.test( Wt::RenderFlag::Full );
  
  WContainerWidget::render( flags );
  
  if( renderFull )
    defineJavaScript();
}//void render( Wt::WFlags<Wt::RenderFlag> flags )



std::string LeafletRadMap::createGeoLocationJson( const std::shared_ptr<const SpecMeas> &meas,
                                                 const std::set<int> &sample_to_include,
                                                 const std::vector<std::string> &det_to_include,
                                                 const std::set<int> &foreground_samples,
                                                 const std::set<int> &background_samples,
                                                 const std::set<int> &secondary_samples,
                                                 const EnergyFilterType filter_type,
                                                 const std::optional<double> lower_energy,
                                                 const std::optional<double> upper_energy )
{
  if( !meas || !meas->has_gps_info() )
  {
    cout << "createGeoLocationJson: no measurement, or no GPS info" << endl;
    return "null";
  }
  
  Wt::Json::Object json;//( {{"userLabel", Wt::Json::Value( Wt::WString::fromUTF8(label) )} } );
  json["fileName"] = Wt::WString::fromUTF8( meas->filename() );
  
  const vector<string> &det_names = meas->detector_names();
  Wt::Json::Array detectors;
  for( const auto det : det_names )
    detectors.push_back( Wt::WString::fromUTF8(det) );
  json["detectors"] = detectors;
  
  Wt::Json::Array samplesData;
  
  size_t numSamplesNoGps = 0;
  SpecUtils::time_point_t start_times_offset{};
  
  // Fill in missing energy bounds if only one is specified
  std::optional<double> effective_lower_energy = lower_energy;
  std::optional<double> effective_upper_energy = upper_energy;
  
  if( filter_type != EnergyFilterType::None && (lower_energy || upper_energy) )
  {
    // Get the gamma energy range from the first measurement with gamma data
    double gamma_min = 0.0, gamma_max = 0.0;
    bool found_gamma_range = false;
    
    for( const int sample : meas->sample_numbers() )
    {
      vector<shared_ptr<const SpecUtils::Measurement>> sample_meass = meas->sample_measurements(sample);
      for( const auto &m : sample_meass )
      {
        if( m->num_gamma_channels() >= 1 )
        {
          gamma_min = m->gamma_energy_min();
          gamma_max = m->gamma_energy_max();
          found_gamma_range = true;
          break;
        }
      }
      if( found_gamma_range )
        break;
    }
    
    if( found_gamma_range )
    {
      if( !effective_lower_energy )
        effective_lower_energy = gamma_min;
      if( !effective_upper_energy )
        effective_upper_energy = gamma_max;
    }
  }
  
  // Speed (m/s) for samples where the file records it, or it can be estimated from the GPS track
  const map<int,float> sample_speeds = GpsSpeed::sample_speeds( *meas );
  
  // Create sample sets to iterate over based on filter type
  std::set<std::set<int>> sample_sets_to_iterate;
  
  if( filter_type == EnergyFilterType::PeaksInEnergyRange )
  {
    // Get all sample number sets that have peaks
    const set<set<int>> sample_nums_with_peaks = meas->sampleNumsWithPeaks();
    
    // Filter by energy range if specified
    for( const std::set<int> &sample_set : sample_nums_with_peaks )
    {
      // Check if any peak in this sample set falls within the energy range
      bool has_peak_in_range = false;
      
      if( effective_lower_energy && effective_upper_energy )
      {
        const auto peaks = meas->peaks( sample_set );
        if( peaks )
        {
          for( const auto &peak : *peaks )
          {
            const double peak_energy = peak->mean();
            if( (peak_energy >= effective_lower_energy.value()) && (peak_energy <= effective_upper_energy.value()) )
            {
              has_peak_in_range = true;
              break;
            }
          }
        }
      }
      else
      {
        // If no energy range specified, include all sample sets with peaks
        has_peak_in_range = true;
      }
      
      if( has_peak_in_range )
        sample_sets_to_iterate.insert( sample_set );
    }
  }
  else
  {
    // For None and EnergyRange filters, iterate over individual samples
    for( const int sample : meas->sample_numbers() )
    {
      if( !sample_to_include.count(sample) && !sample_to_include.empty() )
        continue;
      sample_sets_to_iterate.insert( {sample} );
    }
  }
  
  // Track sample counts for PeaksInEnergyRange filter info
  size_t total_sample_count = 0;
  std::set<int> included_sample_numbers;
  
  // Count total samples for PeaksInEnergyRange filter info
  if( filter_type == EnergyFilterType::PeaksInEnergyRange )
  {
    for( const int sample : meas->sample_numbers() )
    {
      if( sample_to_include.empty() || sample_to_include.count(sample) )
        total_sample_count++;
    }
  }
  
  for( const std::set<int> &sample_set : sample_sets_to_iterate )
  {
    // Check if any sample in the set should be included
    bool should_include = false;
    for( const int sample : sample_set )
    {
      if( sample_to_include.empty() || sample_to_include.count(sample) )
      {
        should_include = true;
        break;
      }
    }
    
    if( !should_include )
      continue;
    
    // Collect all measurements for all samples in this set
    vector<shared_ptr<const SpecUtils::Measurement>> meass;
    for( const int sample : sample_set )
    {
      vector<shared_ptr<const SpecUtils::Measurement>> sample_meass = meas->sample_measurements(sample);
      meass.insert( meass.end(), sample_meass.begin(), sample_meass.end() );
    }
    
    meass.erase( std::remove_if(meass.begin(), meass.end(),
      [&](shared_ptr<const SpecUtils::Measurement> a){
        return !a || (end(det_names) == std::find(begin(det_names), end(det_names), a->detector_name()));
    }), meass.end() );
    
    
    bool hadGps = false;
    double latitude = -999.99, longitude = -999.99;
    int numGammaDet = 0, numNeutDet = 0;
    float realTime = 0.0f;
    SpecUtils::SourceType source_type = SpecUtils::SourceType::Unknown;
    double gammaRealTime = 0.0, gammaLiveTime = 0.0, gammaCounts = 0.0;
    double neutronRealTime = 0.0, neutronCounts = 0.0;
    
    // For GPS averaging when multiple samples are involved
    double weighted_lat_sum = 0.0, weighted_lon_sum = 0.0, total_live_time = 0.0;
    
    SpecUtils::time_point_t meas_start_time{};

    if( (filter_type == EnergyFilterType::PeaksInEnergyRange) && effective_lower_energy && effective_upper_energy )
    {
      if( const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = meas->peaks(sample_set) )
      {
        for( const auto &peak : *peaks )
        {
          const double peak_energy = peak->mean();
          if( (peak_energy < effective_lower_energy.value()) || (peak_energy > effective_upper_energy.value()) )
            continue;

          if( peak->gausPeak() )
          {
            gammaCounts += peak->amplitude();
          }else
          {
            if( meass.size() == 1 )
            {
              gammaCounts += peak->netAreaFromData(meass[0]);
            }else
            {
              const float lower_x = static_cast<float>(peak->lowerX());
              const float upper_x = static_cast<float>(peak->upperX());
              for( const auto &m : meass )
                gammaCounts += m->gamma_integral( lower_x, upper_x );

              // Group this peak's ROI peers for offset_integral
              vector<const PeakDef *> roi_peer_ptrs;
              for( const shared_ptr<const PeakDef> &p : *peaks )
              {
                if( p->continuum() == peak->continuum() )
                  roi_peer_ptrs.push_back( p.get() );
              }

              // For step types that need data, sum the measurement spectra
              std::shared_ptr<const SpecUtils::Measurement> step_data;
              if( PeakContinuum::is_step_continuum( peak->continuum()->type() ) )
              {
                if( meass.size() == 1 )
                {
                  step_data = meass[0];
                }else
                {
                  // TODO: sum all `meass` for step continua; for now use nullptr and
                  //  accept that step continuum subtraction wont be correct for multi-meas
                  cerr << "Not accounting for stepped continua on data-defined peaks with multiple meass" << endl;
                }
              }//if( step type )

              gammaCounts -= peak->continuum()->offset_integral( lower_x, upper_x, step_data,
                                                                 roi_peer_ptrs.data(), roi_peer_ptrs.size() );
            }//if( meass.size() == 1 ) / else
          }//if( peak->gausPeak() ) / else
        }//for( const auto &peak : *peaks )
      }else
      {
        assert( 0 );
      }//if( const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = meas->peaks(sample_set) ) / else
    }//if( (filter_type == EnergyFilterType::PeaksInEnergyRange) && effective_lower_energy && effective_upper_energy )


    for( const shared_ptr<const SpecUtils::Measurement> &m : meass )
    {
      const string &det_name = m->detector_name();
      if( !det_to_include.empty()
         && std::find( begin(det_to_include), end(det_to_include), det_name ) == end(det_to_include) )
        continue;
        
      if( m->has_gps_info() )
      {
        hadGps = true;
        double live_time = m->live_time();
        // Protection: if live time is 0 or negative, make it 1
        if( live_time <= 0.0 )
          live_time = 1.0;
          
        weighted_lat_sum += m->latitude() * live_time;
        weighted_lon_sum += m->longitude() * live_time;
        total_live_time += live_time;
        
        // For single sample case, just use the measurement's GPS directly
        if( sample_set.size() == 1 )
        {
          latitude = m->latitude();
          longitude = m->longitude();
        }
      }
      
      if( SpecUtils::is_special(meas_start_time) && !SpecUtils::is_special(m->start_time()) )
      {
        meas_start_time = m->start_time();
        if( SpecUtils::is_special(start_times_offset) )
          start_times_offset = meas_start_time;
      }
      
      if( m->num_gamma_channels() >= 1 )
      {
        numGammaDet += 1;
        realTime = std::max( realTime, m->real_time() );
        gammaLiveTime += m->live_time();
        gammaRealTime += m->real_time();
        
        // Use gamma_integral for EnergyRange filter, otherwise use gamma_count_sum
        if( filter_type == EnergyFilterType::EnergyRange && effective_lower_energy && effective_upper_energy )
        {
          gammaCounts += m->gamma_integral( *effective_lower_energy, *effective_upper_energy );
        }else if( (filter_type == EnergyFilterType::None) || !effective_lower_energy.has_value() || !effective_upper_energy.has_value() )
        {
          gammaCounts += m->gamma_count_sum();
        }
      }
      
      if( m->contained_neutron() )
      {
        numNeutDet += 1;
        neutronRealTime += m->real_time();
        neutronCounts += m->neutron_counts_sum();
      }
      
      realTime = std::max( realTime, m->real_time() );
      
      if( m->source_type() != SpecUtils::SourceType::Unknown )
        source_type = m->source_type();
    }//for( const auto m : meass )
    
    // Calculate weighted average GPS coordinates for multiple samples
    if( hadGps && sample_set.size() > 1 && total_live_time > 0.0 )
    {
      latitude = weighted_lat_sum / total_live_time;
      longitude = weighted_lon_sum / total_live_time;
    }
    
    if( !hadGps )
    {
      numSamplesNoGps += sample_set.size();
      continue;
    }
    
    // Update included sample numbers for PeaksInEnergyRange filter info
    if( filter_type == EnergyFilterType::PeaksInEnergyRange )
    {
      included_sample_numbers.insert( begin(sample_set), end(sample_set) );
    }
    
    if( !numNeutDet && !numGammaDet )
      continue;
    
    Wt::Json::Object sample_json;
    if( !SpecUtils::is_special(meas_start_time) )
    {
      const auto duration = meas_start_time - start_times_offset;
      const auto millisecs = chrono::duration_cast<chrono::milliseconds>(duration);
      sample_json["timeOffset"] = static_cast<long long int>( millisecs.count() );
    }//if( SpecUtils::is_special(meas_start_time) )
    
    sample_json["nGDet"] = numGammaDet;
    if( numGammaDet )
    {
      sample_json["gSum"] = gammaCounts;
      sample_json["gRT"] = gammaRealTime;
      sample_json["gLT"] = gammaLiveTime;
    }
    
    sample_json["nNDet"] = numNeutDet;
    if( numNeutDet )
    {
      sample_json["nSum"] = neutronCounts;
      sample_json["nRT"] = neutronRealTime;
    }
    
    sample_json["rt"] = realTime;
    sample_json["src"] = static_cast<int>(source_type);
    
    int displ_type = 3;
    // Check if any sample in the set matches foreground/secondary/background
    for( const int sample : sample_set )
    {
      if( foreground_samples.count(sample) )
      {
        displ_type = 0;
        break;
      }
      else if( secondary_samples.count(sample) )
      {
        displ_type = 1;
        break;
      }
      else if( background_samples.count(sample) )
      {
        displ_type = 2;
        break;
      }
    }
    sample_json["disp"] = displ_type;
    
    
    Wt::Json::Array gps;
    gps.push_back(latitude);
    gps.push_back(longitude);
    sample_json["gps"] = gps;
    
    // Real-time weighted mean speed of the samples in this set that have one, as the time chart does
    double speed_sum = 0.0, speed_weight = 0.0;
    for( const int sample : sample_set )
    {
      const map<int,float>::const_iterator speed_iter = sample_speeds.find( sample );
      if( speed_iter == end(sample_speeds) )
        continue;
      
      float sample_real_time = 0.0f;
      for( const shared_ptr<const SpecUtils::Measurement> &m : meas->sample_measurements(sample) )
        sample_real_time = std::max( sample_real_time, m ? m->real_time() : 0.0f );
      
      const double weight = (sample_real_time > 0.0f) ? static_cast<double>(sample_real_time) : 1.0;
      speed_sum += weight * speed_iter->second;
      speed_weight += weight;
    }//for( const int sample : sample_set )
    
    if( speed_weight > 0.0 )
      sample_json["spd"] = std::round( 100.0 * speed_sum / speed_weight ) / 100.0;
    
    // For single sample, use the sample number directly
    // For multiple samples, use the first sample number as representative, and add the samples both as text to display, and
    //  as an array of all their numbers
    if( sample_set.size() == 1 )
    {
      sample_json["sample"] = *sample_set.begin();
    }
    else
    {
      sample_json["sample"] = *sample_set.begin(); // Use first sample as representative
      sample_json["samples"] = WString::fromUTF8( SpecUtils::sequencesToBriefString(sample_set) );
      Wt::Json::Array all_samples;
      for( const int sample : sample_set )
        all_samples.push_back( sample );
      sample_json["allSamples"] = all_samples;
    }
    
    samplesData.push_back( sample_json );
  }//for( const std::set<int> &sample_set : sample_sets_to_iterate )
  
  if( !SpecUtils::is_special(start_times_offset) )
  {
    const auto dur = start_times_offset.time_since_epoch();
    const auto millisecs = chrono::duration_cast<chrono::milliseconds>(dur);
    json["startTime"] = static_cast<long long int>( millisecs.count() );
  }//if( !SpecUtils::is_special(start_times_offset) )
  
  json["samples"] = samplesData;
  
  // Add filter metadata if filter is active
  Wt::Json::Object filterInfo;
  if( filter_type != EnergyFilterType::None )
  {
    if( filter_type == EnergyFilterType::EnergyRange )
    {
      filterInfo["type"] = "EnergyRange";
    }
    else if( filter_type == EnergyFilterType::PeaksInEnergyRange )
    {
      filterInfo["type"] = "PeaksInEnergyRange";
      filterInfo["totalSampleNumbers"] = static_cast<long long int>(total_sample_count);
      filterInfo["includedSampleNumbers"] = static_cast<long long int>(included_sample_numbers.size());
    }
    
    if( effective_lower_energy )
      filterInfo["lowerEnergy"] = *effective_lower_energy;
    if( effective_upper_energy )
      filterInfo["upperEnergy"] = *effective_upper_energy;
  }else
  {
    filterInfo["type"] = "None";
  }

  json["filterInfo"] = filterInfo;

  return Wt::Json::serialize(json);
}//void createGeoLocationJson(...)


void LeafletRadMap::handleDisplayedSpectrumChanged( const SpecUtils::SpectrumType type,
                                                   const std::shared_ptr<const SpecMeas> meas )
{
  if( type != SpecUtils::SpectrumType::Foreground )
    return;

  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( !viewer )
    return;

  const bool reset_energy_fiter = (m_meas != meas);
  m_meas = meas;

  if( reset_energy_fiter )
    removeEnergyFiltering();

  showOrHideEnergyRangeFilter();

  if( !m_meas )
  {
    doJavaScript( jsRef() +  ".map.setData( null, true );" );
    return;
  }

  const shared_ptr<const SpecMeas> fore_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
  set<int> foreground_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
  if( fore_meas != m_meas )
    foreground_samples.clear();
  
  const shared_ptr<const SpecMeas> back_meas = viewer->measurment( SpecUtils::SpectrumType::Background );
  set<int> background_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Background);
  if( back_meas != m_meas )
    background_samples.clear();
  
  const shared_ptr<const SpecMeas> second_meas = viewer->measurment( SpecUtils::SpectrumType::SecondForeground );
  set<int> secondary_samples = viewer->displayedSamples(SpecUtils::SpectrumType::SecondForeground);
  if( second_meas != m_meas )
    secondary_samples.clear();
  
  vector<string> det_to_include = viewer->detectorsToDisplay(SpecUtils::SpectrumType::Foreground);
  if( fore_meas != m_meas )
    det_to_include = m_meas->detector_names();

  const EnergyRangeInfo filter_info = getEnergyRangeInfo();

  const string json = createGeoLocationJson( m_meas, m_meas->sample_numbers(),
                                             det_to_include, foreground_samples,
                                             background_samples, secondary_samples,
                                             filter_info.filter_type, filter_info.lower_energy, filter_info.upper_energy );
  
  doJavaScript( jsRef() +  ".map.setData( " + json + ", true );" );
}//void handleDisplayedSpectrumChanged();


void LeafletRadMap::handleLoadSamples( const std::string &samples, const std::string &meas_type )
{
  try
  {
    SpecUtils::SpectrumType type = SpecUtils::SpectrumType::Foreground;
    
    if( meas_type == "foreground" )
      type = SpecUtils::SpectrumType::Foreground;
    else if( meas_type == "background" )
      type = SpecUtils::SpectrumType::Background;
    else if( meas_type == "secondary" )
      type = SpecUtils::SpectrumType::SecondForeground;
    else
      throw runtime_error( "couldnt decode spectrum type '" + meas_type + "'." );
    
    vector<int> sample_numbers;
    SpecUtils::split_to_ints( samples.c_str(), samples.length(), sample_numbers );
    
    if( sample_numbers.empty() )
    {
      string samples_str = samples;
      if( samples_str.length() > 12 )
        samples_str = samples_str.substr(0,12) + "...";
      throw runtime_error( "couldnt decode sample numbers, invalid format? ('" + samples_str + "')" );
    }//if( sample_numbers.empty() )
    
    const set<int> samplenums( begin(sample_numbers), end(sample_numbers) );
    
    InterSpec *viewer = InterSpec::instance();
    assert( viewer );
    if( !viewer )
      throw logic_error( "No valid InterSpec instance" );
    
    const std::shared_ptr<SpecMeas> prev_meas = viewer->measurment( type );
    
    if( prev_meas && (prev_meas == m_meas) )
    {
      viewer->changeDisplayedSampleNums( samplenums, type );
    }else
    {
      const std::shared_ptr<SpecMeas> fore_meas = viewer->measurment( SpecUtils::SpectrumType::Foreground );
      const std::shared_ptr<SpecMeas> back_meas = viewer->measurment( SpecUtils::SpectrumType::Background );
      const std::shared_ptr<SpecMeas> second_meas = viewer->measurment( SpecUtils::SpectrumType::SecondForeground );
      
      std::shared_ptr<SpecMeas> non_const_meas;
      if( m_meas == fore_meas )
        non_const_meas = fore_meas;
      else if( m_meas == back_meas )
        non_const_meas = back_meas;
      else if( m_meas == second_meas )
        non_const_meas = second_meas;
      
      if( !non_const_meas )
        throw runtime_error( "Spectrum file map was loaded from is not currently displayed." );
      
      viewer->setSpectrum( non_const_meas, samplenums, type );
    }
  }catch( std::exception &e )
  {
    passMessage( WString::tr("lrm-err-loading-samples").arg(e.what()),
                WarningWidget::WarningMsgLevel:: WarningMsgHigh );
  }//try / catch
}//void handleLoadSamples( const std::vector<int> &samples, std::string meas_type );


void LeafletRadMap::handleEnergyFilterChange()
{
  const int selectIndex = m_filter_type->currentIndex();
  if( selectIndex == 0 )
  {
    //No filter
    m_filter_lower_energy_grp->hide();
    m_filter_upper_energy_grp->hide();
  }else if( (selectIndex == 1) || (selectIndex == 2) )
  {
    //Energy Range, or Peaks in Range
    m_filter_lower_energy_grp->show();
    m_filter_upper_energy_grp->show();
  }else
  {
    assert( 0 );
  }

  handleDisplayedSpectrumChanged( SpecUtils::SpectrumType::Foreground, m_meas );
}//void handleEnergyFilterChange()


void LeafletRadMap::removeEnergyFiltering()
{
  if( m_meas )
  {
    float min_energy = 999999.9f, max_energy = -999999.9f;
    const vector<shared_ptr<const SpecUtils::Measurement>> meass = m_meas->measurements();
    for( const shared_ptr<const SpecUtils::Measurement> &m : meass )
    {
      if( m->energy_calibration() && m->energy_calibration()->valid() )
      {
        min_energy = std::min( min_energy, m->energy_calibration()->lower_energy() );
        max_energy = std::max( max_energy, m->energy_calibration()->upper_energy() );
      }
    }

    m_filter_lower_energy->setValue( std::min(min_energy, 0.0f) );
    m_filter_upper_energy->setValue( std::max(max_energy, 0.0f) );
  }else
  {
    m_filter_lower_energy->setValue( 0 );
    m_filter_upper_energy->setValue( 3000 );
  }

  if( m_filter_type->currentIndex() == 0 )
    return;

  m_filter_type->setCurrentIndex( 0 );
  m_filter_lower_energy_grp->hide();
  m_filter_upper_energy_grp->hide();

  handleEnergyFilterChange();
}//void removeEnergyFiltering()


void LeafletRadMap::showOrHideEnergyRangeFilter()
{
  set<double> unique_lats, unique_longs;
  vector<shared_ptr<const SpecUtils::Measurement>> meass;
  if( m_meas )
    meass = m_meas->SpecFile::measurements();

  for( const auto &m : meass )
  {
    if( m->has_gps_info() )
    {
      unique_lats.insert( m->latitude() );
      unique_longs.insert( m->longitude() );
    }
  }//for( const auto &m : meass )

  const bool show_energy_countrate = ((unique_lats.size() > 1) || (unique_longs.size() > 1));

  if( show_energy_countrate == m_energy_range_row->isHidden() )
    m_energy_range_row->setHidden( !show_energy_countrate );

  if( show_energy_countrate )
  {
    const float lower_value = m_filter_lower_energy->value();
    const float upper_value = m_filter_upper_energy->value();
    if( lower_value > upper_value )
    {
      m_filter_lower_energy->setValue( upper_value );
      m_filter_upper_energy->setValue( lower_value );
    }
  }
}//void showOrHideEnergyRangeFilter()


EnergyRangeInfo LeafletRadMap::getEnergyRangeInfo() const
{
  EnergyRangeInfo info;
  
  if( m_energy_range_row->isVisible() && (m_filter_type->currentIndex() != 0) )
  {
    const int filter_index = m_filter_type->currentIndex();
    if( filter_index == 1 )
    {
      info.filter_type = EnergyFilterType::EnergyRange;
    }
    else if( filter_index == 2 )
    {
      info.filter_type = EnergyFilterType::PeaksInEnergyRange;
    }
    
    info.lower_energy = m_filter_lower_energy->value();
    info.upper_energy = m_filter_upper_energy->value();
    
    // If both energies are zero, don't apply a filter
    if( info.lower_energy && info.upper_energy && 
        *info.lower_energy == 0.0 && *info.upper_energy == 0.0 )
    {
      info.filter_type = EnergyFilterType::None;
      info.lower_energy = std::nullopt;
      info.upper_energy = std::nullopt;
    }
    // If lower energy is larger than upper energy, swap them
    else if( info.lower_energy && info.upper_energy && 
             *info.lower_energy > *info.upper_energy )
    {
      std::swap( info.lower_energy, info.upper_energy );
    }
  }
  
  return info;
}//EnergyRangeInfo getEnergyRangeInfo() const


void LeafletRadMap::displayMeasurementOnMap( const std::shared_ptr<const SpecMeas> &meas,
                                            std::set<int> sample_numbers,
                                            std::vector<std::string> detector_names )
{
  if( sample_numbers.empty() && meas )
    sample_numbers = meas->sample_numbers();
  if( detector_names.empty() && meas )
    detector_names = meas->detector_names();
  
  InterSpec *viewer = InterSpec::instance();
  assert( viewer );
  if( !viewer )
    return;

  const bool reset_energy_fiter = (m_meas != meas);
  m_meas = meas;
  if( reset_energy_fiter )
    removeEnergyFiltering();

  showOrHideEnergyRangeFilter();

  const auto foremeas = viewer->measurment(SpecUtils::SpectrumType::Foreground);
  const auto backmeas = viewer->measurment(SpecUtils::SpectrumType::Background);
  const auto secondmeas = viewer->measurment(SpecUtils::SpectrumType::SecondForeground);
  
  set<int> fore_samples, back_samples, secon_samples;
  if( meas == foremeas )
    fore_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Foreground);
  if( meas == backmeas )
    back_samples = viewer->displayedSamples(SpecUtils::SpectrumType::Background);
  if( meas == secondmeas )
    secon_samples = viewer->displayedSamples(SpecUtils::SpectrumType::SecondForeground);
  
  const EnergyRangeInfo filter_info = getEnergyRangeInfo();
  
  const string json = createGeoLocationJson( meas, sample_numbers, detector_names,
                                            fore_samples, back_samples, secon_samples,
                                            filter_info.filter_type, filter_info.lower_energy, filter_info.upper_energy );
  
  //cout << "displayMeasurementOnMap --> " << json << endl;

  doJavaScript( jsRef() +  ".map.setData( " + json + ", false );" );
}//void displayMeasurementOnMap(...)


