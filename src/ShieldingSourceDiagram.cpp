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

#include <array>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <iomanip>
#include <iostream>

#include <Wt/WText.h>
#include <Wt/WString.h>
#include <Wt/WLogger.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLayoutItem.h>
#include <Wt/WVBoxLayout.h>
#include <Wt/WApplication.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WWidget.h>

#include <nlohmann/json.hpp>

#include "SandiaDecay/SandiaDecay.h"

#include "io/DetectorResponse.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/DrfAppearance.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/ShieldingSourceDiagram.h"
#include "InterSpec/DetectorGeometryDiagram.h"

using namespace Wt;
using namespace std;

Shielding2DView::Shielding2DView( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
                                  GammaInteractionCalc::GeometryType geometry,
                                  double detectorDistance,
                                  double detectorDiameter,
                                  double sourceOffset0,
                                  double sourceOffset1,
                                  std::shared_ptr<const DetectorPeakResponse> drf )
  : Wt::WContainerWidget(),
    m_shieldings( shieldings ),
    m_sources( sources ),
    m_geometry( geometry ),
    m_detectorDistance( detectorDistance ),
    m_detectorDiameter( detectorDiameter ),
    m_sourceOffsets{ sourceOffset0, sourceOffset1 },
    m_drf( drf )
{
  setStyleClass("Shielding2DView");
  
  // Load JS and CSS
  Wt::WApplication *app = Wt::WApplication::instance();
  app->require("InterSpec_resources/d3.v3.min.js", "d3.v3.js");
  app->require("InterSpec_resources/Shielding2DView.js?v=4");
  app->useStyleSheet("InterSpec_resources/Shielding2DView.css");
  
  defineJavaScript();
}

void Shielding2DView::defineJavaScript()
{
  std::string jsonData = createJsonData();
  
  // Create options object with default padding
  string options = "{ padding: { top: 40, right: 40, bottom: 40, left: 40 } }";
  string js = "var c=" + jsRef() + ";if(c){c.chart=new Shielding2DView('" + id() + "', " + jsonData + ", " + options + ");}";
  
  doJavaScript( js );
  
  // Set up ResizeObserver
  setJavaScriptMember( "resizeObserver",
    "new ResizeObserver(entries => {"
      "for (let entry of entries) {"
        "if( entry.target && (entry.target.id === '" + id() + "') ){"
          "const c=" + jsRef() + ";"
          "if(c && c.chart)"
            "c.chart.handleResize();"
        "}"
      "}"
    "});"
  );
  
  callJavaScriptMember( "resizeObserver.observe", jsRef() );
}

// JSON creation code (moved from ShieldingJsonUtils)
std::string createShieldingDiagramJson(
    const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
    const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
    GammaInteractionCalc::GeometryType geometry,
    double detectorDistance,
    double detectorDiameter,
    double sourceOffset0,
    double sourceOffset1,
    std::shared_ptr<const DetectorPeakResponse> drf
)
{
  nlohmann::json j;
    
  // Geometry
  std::string geomStr;
  switch( geometry )
  {
    case GammaInteractionCalc::GeometryType::Spherical:
      geomStr = "Spherical";
      break;
      
    case GammaInteractionCalc::GeometryType::CylinderEndOn:
      geomStr = "CylinderEndOn";
      break;
      
    case GammaInteractionCalc::GeometryType::CylinderSideOn:
      geomStr = "CylinderSideOn";
      break;
      
    case GammaInteractionCalc::GeometryType::Rectangular:
      geomStr = "Rectangular";
      break;
      
    case GammaInteractionCalc::GeometryType::NumGeometryType:
      assert( 0 );
      geomStr = "Unknown";
      break;
  }//switch( geometry )
  
  j["geometry"] = geomStr;
  
  // Distance in mm
  j["distance"] = detectorDistance / PhysicalUnits::mm;

  // Detector Diameter in mm
  j["detectorDiameter"] = detectorDiameter / PhysicalUnits::mm;

  // User-set off-axis source offsets (mm), in the source_offsets[0]/[1] convention.
  //  The JS interprets them per geometry (see Shielding2DView/Shielding3DView).
  j["sourceOffset0"] = sourceOffset0 / PhysicalUnits::mm;
  j["sourceOffset1"] = sourceOffset1 / PhysicalUnits::mm;

  // For the 2D view: the instrument's side-view icon (mm, with the detector face centre at (0,0);
  //  see DrfAppearance) and its crystal and layers (the 3D view's profiles, without the 3D model).
  if( drf )
  {
    const shared_ptr<const DrfAppearance> look = drf->appearance();
    if( look && !look->icon_svg.empty() )
    {
      try
      {
        const array<double,4> vb = look->icon_view_box();
        j["detectorIcon"] = { {"uri", look->icon_data_uri()}, {"viewBox", {vb[0], vb[1], vb[2], vb[3]}} };
      }catch( std::exception &e )
      {
        cerr << "createShieldingDiagramJson: ignoring the DRF's icon: " << e.what() << endl;
      }
    }//if( an icon )

    const string det_json = Shielding3DView::createDetectorJson( drf, false );
    if( det_json != "null" )
      j["detector"] = nlohmann::json::parse( det_json );
  }//if( drf )

  j["fitSources"] = nlohmann::json::array();
  for( const ShieldingSourceFitCalc::SourceFitDef &src : sources )
  {
    nlohmann::json src_json;
    std::string symbol = src.nuclide ? src.nuclide->symbol : "Unknown";
    src_json["nuclide"] = symbol;
    
    // Type
    std::string typeStr;
    switch( src.sourceType ) {
      case ShieldingSourceFitCalc::ModelSourceType::Point: typeStr = "Point"; break;
      case ShieldingSourceFitCalc::ModelSourceType::Intrinsic: typeStr = "Intrinsic"; break;
      case ShieldingSourceFitCalc::ModelSourceType::Trace: typeStr = "Trace"; break;
    }
    src_json["type"] = typeStr;
    
    // Activity
    src_json["activity"] = src.activity;
    src_json["activityPretty"] = PhysicalUnits::printToBestActivityUnits( src.activity );
    
    if( src.activityUncertainty.has_value() && (src.activityUncertainty.value() > 0.0) ) {
      src_json["activityUncert"] = src.activityUncertainty.value();
    }
    
    // Age
    src_json["age"] = src.age;
    
    j["fitSources"].push_back( src_json );
  }
  
  j["shieldings"] = nlohmann::json::array();
  
  // Logic to track inner dimensions for volume calculation
  double inner_rad = 0.0;
  double inner_cyl_rad = 0.0;
  double inner_cyl_half_len = 0.0;
  double inner_half_width = 0.0;
  double inner_half_height = 0.0;
  double inner_half_depth = 0.0;
  
  for( const ShieldingSourceFitCalc::ShieldingInfo &s : shieldings )
  {
    nlohmann::json s_json;
    
    std::string matName = "Generic";
    double density = 0.0;
    
    if( s.m_material ) {
      matName = s.m_material->name;
      density = s.m_material->density / (PhysicalUnits::g / PhysicalUnits::cm3);
    } else if( s.m_isGenericMaterial ) {
      matName = "Generic(Z=" + std::to_string(int(s.m_dimensions[0])) + ")";
      density = 0.0;
      s_json["atomicNumber"] = s.m_dimensions[0];
      s_json["arealDensity"] = s.m_dimensions[1] / (PhysicalUnits::g / (PhysicalUnits::cm2));
    }
    
    s_json["material"] = matName;
    s_json["density"] = density;
    
    s_json["dimensions"] = {
      s.m_dimensions[0] / PhysicalUnits::mm,
      s.m_dimensions[1] / PhysicalUnits::mm,
      s.m_dimensions[2] / PhysicalUnits::mm
    };
    
    std::vector<std::string> sourcesList;
    
    for( const auto &ts : s.m_traceSources )
    {
      string ss_src = "Trace: ";
      if( ts.m_nuclide )
        ss_src += ts.m_nuclide->symbol;
      
      ss_src += " (" + PhysicalUnits::printToBestActivityUnits( ts.m_activity );
      
      switch( ts.m_type )
      {
        case GammaInteractionCalc::TraceActivityType::TotalActivity:
        case GammaInteractionCalc::TraceActivityType::NumTraceActivityType:
          break;
          
        case GammaInteractionCalc::TraceActivityType::ActivityPerCm3:
          ss_src += "/cm3";
          break;
          
        case GammaInteractionCalc::TraceActivityType::ActivityPerGram:
          ss_src += "/g";
          break;
          
        case GammaInteractionCalc::TraceActivityType::ExponentialDistribution:
          ss_src += "/m2";
          break;
      }//switch( ts.m_type )
      
      ss_src += ")";
      
      sourcesList.push_back( std::move(ss_src) );
    }//for( const auto &ts : s.m_traceSources )
    
    for( const auto &elemPair : s.m_nuclideFractions_ )
    {
      for( const auto &tup : elemPair.second )
      {
        if( std::get<0>(tup) )
          sourcesList.push_back( std::string("Self: ") + std::get<0>(tup)->symbol );
      }
    }
    
    s_json["sources"] = sourcesList;
    s_json["hasSource"] = !sourcesList.empty();
    
    double volume = 0.0;
    double mass = 0.0;
    
    if( !s.m_isGenericMaterial )
    {
      const double pi = PhysicalUnits::pi;
      
      switch( geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
        {
          const double thickness = s.m_dimensions[0];
          const double outer_rad = inner_rad + thickness;
          const double innerVol = (4.0/3.0) * pi * inner_rad * inner_rad * inner_rad;
          const double outerVol = (4.0/3.0) * pi * outer_rad * outer_rad * outer_rad;
          volume = outerVol - innerVol;
          inner_rad = outer_rad;
          break;
        }
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
        {
          const double radThickness = s.m_dimensions[0];
          const double lenThickness = s.m_dimensions[1];
          const double rad = inner_cyl_rad + radThickness;
          const double half_len = inner_cyl_half_len + lenThickness;
          const double innerVol = pi * inner_cyl_rad * inner_cyl_rad * (2.0 * inner_cyl_half_len);
          const double outerVol = pi * rad * rad * (2.0 * half_len);
          volume = outerVol - innerVol;
          inner_cyl_rad = rad;
          inner_cyl_half_len = half_len;
          break;
        }
          
        case GammaInteractionCalc::GeometryType::Rectangular:
        {
          const double wThick = s.m_dimensions[0];
          const double hThick = s.m_dimensions[1];
          const double dThick = s.m_dimensions[2];
          const double half_width = inner_half_width + wThick;
          const double half_height = inner_half_height + hThick;
          const double half_depth = inner_half_depth + dThick;
          const double innerVol = 8.0 * inner_half_width * inner_half_height * inner_half_depth;
          const double outerVol = 8.0 * half_width * half_height * half_depth;
          volume = outerVol - innerVol;
          inner_half_width = half_width;
          inner_half_height = half_height;
          inner_half_depth = half_depth;
          break;
        }
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( geometry )
      
      if( s.m_material )
        mass = volume * s.m_material->density;
    }//if( !s.m_isGenericMaterial )
    
    s_json["mass"] = mass / PhysicalUnits::gram;
    s_json["volume"] = volume / PhysicalUnits::cm3;
    
    j["shieldings"].push_back(s_json);
  }//for( const ShieldingSourceFitCalc::ShieldingInfo &s : shieldings )
  
  return j.dump();
}//std::string createShieldingDiagramJson(...)


std::string Shielding2DView::createJsonData() const
{
  return createShieldingDiagramJson( m_shieldings, m_sources, m_geometry, m_detectorDistance,
                                     m_detectorDiameter, m_sourceOffsets[0], m_sourceOffsets[1], m_drf );
}

void Shielding2DView::updateData( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
                                  GammaInteractionCalc::GeometryType geometry,
                                  double detectorDistance,
                                  double detectorDiameter,
                                  double sourceOffset0,
                                  double sourceOffset1,
                                  std::shared_ptr<const DetectorPeakResponse> drf )
{
  m_shieldings = shieldings;
  m_sources = sources;
  m_geometry = geometry;
  m_detectorDistance = detectorDistance;
  m_detectorDiameter = detectorDiameter;
  m_sourceOffsets[0] = sourceOffset0;
  m_sourceOffsets[1] = sourceOffset1;
  m_drf = drf;

  // Update JavaScript chart with new data
  if( isRendered() )
  {
    string jsonData = createJsonData();
    string js = "var c=" + jsRef() + ";if(c && c.chart && typeof c.chart.setData === 'function'){c.chart.setData(" + jsonData + ");}";
    doJavaScript( js );
  }
}//void Shielding2DView::updateData(...)

// Shielding3DView implementation (moved from Shielding3DView.cpp)
Shielding3DView::Shielding3DView( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
                                  GammaInteractionCalc::GeometryType geometry,
                                  double detectorDistance,
                                  double detectorDiameter,
                                  double sourceOffset0,
                                  double sourceOffset1,
                                  std::shared_ptr<const DetectorPeakResponse> drf )
  : Wt::WContainerWidget(),
    m_shieldings( shieldings ),
    m_sources( sources ),
    m_geometry( geometry ),
    m_detectorDistance( detectorDistance ),
    m_detectorDiameter( detectorDiameter ),
    m_sourceOffsets{ sourceOffset0, sourceOffset1 },
    m_drf( drf )
{
  setStyleClass("Shielding3DView");

  Wt::WApplication *app = Wt::WApplication::instance();
  app->require("InterSpec_resources/GltfMini.js?v=2");
  app->require("InterSpec_resources/Shielding3DView.js?v=9");
  app->useStyleSheet("InterSpec_resources/Shielding3DView.css");

  defineJavaScript();
}

void Shielding3DView::defineJavaScript()
{
  const string jsonData = createJsonData();
  const string detJson = createDetectorJson( m_drf );
  const string js = "var c=" + jsRef() + ";if(c){c.chart=new Shielding3DView('" + id() + "', "
                    + jsonData + ", " + detJson + ");}";
  doJavaScript( js );
}

std::string Shielding3DView::createJsonData() const
{
  nlohmann::json j = nlohmann::json::parse( createShieldingDiagramJson( m_shieldings, m_sources,
                      m_geometry, m_detectorDistance, m_detectorDiameter, m_sourceOffsets[0], m_sourceOffsets[1] ) );

  // The hover annotations' labels; the offsets are named as the Activity/Shielding fit's fields are
  //  (see ShieldingSourceDisplay::offsetFieldsForGeometry).
  InterSpec *viewer = InterSpec::instance();
  if( viewer )
    viewer->useMessageResourceBundle( "ShieldingSourceDisplay" );

  const char *offset0_key = "ssd-offset-spherical", *offset1_key = "ssd-offset-spherical";
  switch( m_geometry )
  {
    case GammaInteractionCalc::GeometryType::Spherical:
      break;

    case GammaInteractionCalc::GeometryType::CylinderEndOn:
      offset0_key = offset1_key = "ssd-offset-radial";
      break;

    case GammaInteractionCalc::GeometryType::CylinderSideOn:
      offset0_key = "ssd-offset-radial";
      offset1_key = "ssd-offset-axial";
      break;

    case GammaInteractionCalc::GeometryType::Rectangular:
      offset0_key = "ssd-offset-width";
      offset1_key = "ssd-offset-height";
      break;

    case GammaInteractionCalc::GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( m_geometry )

  j["labels"]["toSurface"] = WString::tr("ssd-diag-to-surface").toUTF8();
  j["labels"]["toCenter"] = WString::tr("ssd-diag-to-center").toUTF8();
  j["labels"]["distance"] = WString::tr("distance-label").toUTF8();
  j["labels"]["offset0"] = WString::tr(offset0_key).toUTF8();
  j["labels"]["offset1"] = WString::tr(offset1_key).toUTF8();

  return j.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
}//std::string Shielding3DView::createJsonData() const


std::string Shielding3DView::createDetectorJson( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                                 const bool include_exterior )
{
  nlohmann::json j = nlohmann::json::object();

  const shared_ptr<const ceelo::GeometryDescriptor> gd = drf ? drf->geometry() : nullptr;
  if( gd )
  {
    // buildModel writes (unused here) tooltip text through WString::tr
    InterSpec *viewer = InterSpec::instance();
    if( viewer )
      viewer->useMessageResourceBundle( "DetectorGeometryDiagram" );

    const DetectorGeometryDiagram::Model model = DetectorGeometryDiagram::buildModel( *gd );

    nlohmann::json regions = nlohmann::json::array();
    for( const DetectorGeometryDiagram::Region &region : model.regions )
    {
      if( region.kind == "void" )  //vacuum gaps and the bore are left empty
        continue;

      nlohmann::json profile = nlohmann::json::array();
      for( const DetectorGeometryDiagram::Plane &p : region.profile )
        profile.push_back( { p.z, p.rmin, p.rmax } );

      nlohmann::json r;
      r["kind"] = region.kind;
      r["profile"] = profile;
      regions.push_back( r );
    }//for( each region )

    if( !regions.empty() )
    {
      const vector<double> &dims = gd->dimensions_cm;

      j["box"] = model.box;
      // A box crystal's y half-extent exceeds its x half-extent (the profiles' "radius") by the same
      //  amount for the crystal and every layer, since each layer grows both by its side thickness.
      j["boxDy"] = (model.box && (dims.size() >= 2)) ? (dims[1] - dims[0]) : 0.0;
      j["endcapOffset"] = gd->endcap_front_offset_cm();
      j["regions"] = regions;
    }//if( !regions.empty() )
  }//if( gd )

  const shared_ptr<const DrfAppearance> look = drf ? drf->appearance() : nullptr;
  if( include_exterior && look && !look->model_gltf.empty() )
  {
    try
    {
      j["exterior"] = nlohmann::json::parse( look->model_gltf );
    }catch( std::exception &e )
    {
      cerr << "Shielding3DView::createDetectorJson: ignoring the DRF's model: " << e.what() << endl;
    }
  }//if( a model )

  if( j.empty() )
    return "null";

  return j.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
}//createDetectorJson(...)


void Shielding3DView::updateData( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
                                  GammaInteractionCalc::GeometryType geometry,
                                  double detectorDistance,
                                  double detectorDiameter,
                                  double sourceOffset0,
                                  double sourceOffset1,
                                  std::shared_ptr<const DetectorPeakResponse> drf )
{
  m_shieldings = shieldings;
  m_sources = sources;
  m_geometry = geometry;
  m_detectorDistance = detectorDistance;
  m_detectorDiameter = detectorDiameter;
  m_sourceOffsets[0] = sourceOffset0;
  m_sourceOffsets[1] = sourceOffset1;
  m_drf = drf;

  // Update JavaScript 3D view with new data
  if( isRendered() )
  {
    const string jsonData = createJsonData();
    const string detJson = createDetectorJson( m_drf );
    const string js = "var c=" + jsRef() + ";if(c && c.chart && typeof c.chart.setData === 'function'){"
                      "c.chart.setData(" + jsonData + ", " + detJson + ");}";
    doJavaScript( js );
  }
}//void Shielding3DView::updateData(...)


void Shielding3DView::setVolumetricLines( const std::string &json )
{
  doJavaScript( "var c=" + jsRef() + ";if(c && c.chart && typeof c.chart.setLines === 'function'){"
                "c.chart.setLines(" + json + ");}" );
}//setVolumetricLines(...)

namespace
{
  /** Sizes a diagram view to exactly the dialog's view cell. */
  void fill_view_holder( Wt::WWidget *view )
  {
    view->setPositionScheme( Wt::PositionScheme::Absolute );
    view->setOffsets( WLength( 0.0, WLength::Unit::Pixel ) );
  }
}//namespace


// ShieldingDiagramDialog implementation
ShieldingDiagramDialog::ShieldingDiagramDialog(
  const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
  GammaInteractionCalc::GeometryType geometry,
  double detectorDistance,
  double detectorDiameter,
  double sourceOffset0,
  double sourceOffset1,
  std::shared_ptr<const DetectorPeakResponse> drf
)
  : SimpleDialog( Wt::WString::tr("ssd-shield-source-diagram") ),
    m_2DView( nullptr ),
    m_3DView( nullptr ),
    m_select( nullptr ),
    m_layout( nullptr ),
    m_viewHolder( nullptr ),
    m_linesControls( nullptr ),
    m_showLines( nullptr ),
    m_lineEnergy( nullptr ),
    m_linesMsg( nullptr ),
    m_shieldings( shieldings ),
    m_sources( sources ),
    m_geometry( geometry ),
    m_detectorDistance( detectorDistance ),
    m_detectorDiameter( detectorDiameter ),
    m_sourceOffsets{ sourceOffset0, sourceOffset1 },
    m_drf( drf )
{
  InterSpec *viewer = InterSpec::instance();
  if( viewer )
    viewer->useMessageResourceBundle( "ShieldingSourceDisplay" );
  
  resize( WLength(95,WLength::Unit::ViewportWidth), WLength(95,WLength::Unit::ViewportHeight) );
  
  // A box layout is laid out with CSS flex, so the view's stretch follows the dialog body's
  //  flex-computed height (a JavaScript-implemented grid layout only sees the body's `height: auto`).
  m_layout = contents()->setLayout( std::make_unique<WVBoxLayout>() );
  m_layout->setContentsMargins( 0, 0, 0, 0 );
  contents()->setOverflow( Wt::Overflow::Hidden );

  // The views are swapped inside one stretching cell (removing a widget from the layout leaves its
  //  empty cell behind, still stretching), and fill it absolutely, so they never size it.
  m_viewHolder = m_layout->addWidget( std::make_unique<WContainerWidget>(), 1 );
  m_viewHolder->setPositionScheme( Wt::PositionScheme::Relative );

  // Create initial 2D view
  m_2DView = m_viewHolder->addNew<Shielding2DView>( m_shieldings, m_sources, m_geometry, m_detectorDistance, m_detectorDiameter, m_sourceOffsets[0], m_sourceOffsets[1], m_drf );
  fill_view_holder( m_2DView );

  WContainerWidget *type_row = m_layout->addWidget( std::make_unique<WContainerWidget>() );
  m_select = type_row->addNew<WComboBox>();
  m_select->setFloatSide( Wt::Side::Right );
  m_select->addItem( "2D View" );
  m_select->addItem( "3D View" );
  m_select->setCurrentIndex( 0 );
  m_select->activated().connect( this, &ShieldingDiagramDialog::handleViewTypeToggle );

  // The 3D view's integration lines: off until asked for, since they cost a fit-function build.
  m_linesControls = type_row->addNew<WContainerWidget>();
  m_linesControls->addStyleClass( "ShieldingDiagramLines" );
  m_showLines = m_linesControls->addNew<WCheckBox>( WString::tr("ssd-diag-show-lines") );
  m_showLines->setToolTip( WString::tr("ssd-diag-tt-show-lines") );
  m_showLines->changed().connect( this, &ShieldingDiagramDialog::handleShowLinesToggled );
  m_lineEnergy = m_linesControls->addNew<WComboBox>();
  m_lineEnergy->setToolTip( WString::tr("ssd-diag-tt-line-energy") );
  m_lineEnergy->activated().connect( this, &ShieldingDiagramDialog::handleLineEnergyChanged );
  m_lineEnergy->hide();
  m_linesMsg = m_linesControls->addNew<WText>();
  m_linesMsg->setTextFormat( Wt::TextFormat::Plain );   //may carry an exception's text
  m_linesMsg->addStyleClass( "ShieldingDiagramLinesMsg" );
  m_linesControls->hide();

  // Cap the dialog at 95% of the viewport; setMaximumSize keeps the scrollable body in sync.
  setMaximumSize( WLength(95,WLength::Unit::ViewportWidth), WLength(95,WLength::Unit::ViewportHeight) );

  // The views stretch to fill the body, so it needs a definite height - otherwise SimpleDialog sizes
  //  it to content, and the 3D view (which has no minimum height) collapses to nothing.  Asking for
  //  more than any window allows gets the whole dialog, re-clamped as the window resizes.
  const int windowHeight = viewer ? viewer->renderedHeight() : 0;
  setBodyPreferredHeight( (windowHeight > 100) ? 1.0E4 : 600.0 );

  addButton( WString::tr("Close"), WidgetUtils::ButtonRole::Dismiss );
}


void ShieldingDiagramDialog::handleViewTypeToggle()
{
  const bool show3D = (m_select->currentIndex() == 1);
  switchView( show3D );
}//void handleViewTypeToggle()

void ShieldingDiagramDialog::updateData( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                         const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
                                         GammaInteractionCalc::GeometryType geometry,
                                         double detectorDistance,
                                         double detectorDiameter,
                                         double sourceOffset0,
                                         double sourceOffset1,
                                         std::shared_ptr<const DetectorPeakResponse> drf )
{
  // Update stored data
  m_shieldings = shieldings;
  m_sources = sources;
  m_geometry = geometry;
  m_detectorDistance = detectorDistance;
  m_detectorDiameter = detectorDiameter;
  m_sourceOffsets[0] = sourceOffset0;
  m_sourceOffsets[1] = sourceOffset1;
  m_drf = drf;

  // Update whichever view(s) exist, so switching views shows updated data.
  if( m_2DView )
    m_2DView->updateData( shieldings, sources, geometry, detectorDistance, detectorDiameter, sourceOffset0, sourceOffset1, drf );

  if( m_3DView )
    m_3DView->updateData( shieldings, sources, geometry, detectorDistance, detectorDiameter, sourceOffset0, sourceOffset1, drf );

  // Lines drawn for the old model would be wrong now (the 3D view has already dropped them); new ones
  //  are computed now if the 3D view is showing, else when it next is.
  m_linesJson.clear();
  m_linesControls->setHidden( !m_3DView || !linesPossible() );
  if( m_3DView && m_showLines->isChecked() && linesPossible() )
    requestLines();
}//void ShieldingDiagramDialog::updateData(...)


bool ShieldingDiagramDialog::linesPossible() const
{
  // Lines need a volumetric source, and a detector geometry for the fit to integrate them through.
  bool any_volumetric = false;
  for( const ShieldingSourceFitCalc::SourceFitDef &src : m_sources )
    any_volumetric = (any_volumetric || (src.sourceType != ShieldingSourceFitCalc::ModelSourceType::Point));
  return any_volumetric && m_drf && m_drf->geometry();
}//linesPossible()


void ShieldingDiagramDialog::switchView( bool show3D )
{
  if( show3D && !m_3DView )
  {
    if( m_2DView )
    {
      // removeWidget returns unique_ptr; letting it go out of scope destroys it
      m_viewHolder->removeWidget( m_2DView );
      m_2DView = nullptr;
    }

    m_3DView = m_viewHolder->addNew<Shielding3DView>( m_shieldings, m_sources, m_geometry, m_detectorDistance, m_detectorDiameter, m_sourceOffsets[0], m_sourceOffsets[1], m_drf );
    fill_view_holder( m_3DView );
    if( m_showLines->isChecked() && !m_linesJson.empty() )
      m_3DView->setVolumetricLines( m_linesJson );
    else if( m_showLines->isChecked() && linesPossible() )
      requestLines();   //the model changed while the 2D view was showing
  }//if( show3D && !m_3DView )

  m_linesControls->setHidden( !show3D || !linesPossible() );

  if( !show3D && !m_2DView )
  {
    if( m_3DView )
    {
      m_viewHolder->removeWidget( m_3DView );
      m_3DView = nullptr;
    }

    m_2DView = m_viewHolder->addNew<Shielding2DView>( m_shieldings, m_sources, m_geometry, m_detectorDistance, m_detectorDiameter, m_sourceOffsets[0], m_sourceOffsets[1], m_drf );
    fill_view_holder( m_2DView );
  }//if( !show3D && !m_2DView )
}

Wt::Signal<double> &ShieldingDiagramDialog::volumetricLinesRequested()
{
  return m_linesRequested;
}


void ShieldingDiagramDialog::requestLines()
{
  const int index = m_lineEnergy->currentIndex();
  const double energy = ((index >= 0) && (static_cast<size_t>(index) < m_lineEnergies.size()))
                          ? m_lineEnergies[static_cast<size_t>(index)] : -1.0;
  // The owner computes the lines off the session thread; its answer replaces this message (which
  //  the CSS shows only after a moment, so a quick answer does not flash it).
  m_linesMsg->setText( WString::tr("ssd-calculating") );
  m_linesMsg->addStyleClass( "S3dLinesCalc" );
  m_linesRequested.emit( energy );
}//requestLines()


void ShieldingDiagramDialog::handleShowLinesToggled()
{
  if( m_showLines->isChecked() )
  {
    requestLines();
    return;
  }

  m_linesJson.clear();
  m_lineEnergy->hide();
  m_linesMsg->setText( "" );
  m_linesMsg->removeStyleClass( "S3dLinesCalc" );
  if( m_3DView )
    m_3DView->setVolumetricLines( "null" );
}//handleShowLinesToggled()


void ShieldingDiagramDialog::handleLineEnergyChanged()
{
  if( m_showLines->isChecked() )
    requestLines();
}//handleLineEnergyChanged()


void ShieldingDiagramDialog::setVolumetricLinesError( const Wt::WString &message )
{
  m_linesMsg->removeStyleClass( "S3dLinesCalc" );
  if( !m_showLines->isChecked() )
    return;   //the user turned the lines off while they were computed

  m_showLines->setChecked( false );
  m_linesJson.clear();
  m_lineEnergies.clear();
  m_lineEnergy->clear();
  m_lineEnergy->hide();
  m_linesMsg->setText( message );
  if( m_3DView )
    m_3DView->setVolumetricLines( "null" );
}//setVolumetricLinesError(...)


void ShieldingDiagramDialog::setVolumetricLines( const GammaInteractionCalc::VolumetricLineSample &sample )
{
  using GammaInteractionCalc::VolumetricLineSample;

  m_linesMsg->removeStyleClass( "S3dLinesCalc" );
  if( !m_showLines->isChecked() )
    return;   //the user turned the lines off while they were computed

  if( sample.energies.empty() )
  {
    setVolumetricLinesError( WString::tr("ssd-diag-lines-none") );
    return;
  }

  const auto energy_str = []( const double energy ) -> string {
    char buffer[32];
    snprintf( buffer, sizeof(buffer), "%.2f", energy );
    return buffer;
  };

  // The energies to pick from: every gamma integrated along lines, the drawn one selected.
  m_lineEnergies = sample.energies;
  m_lineEnergy->clear();
  for( size_t i = 0; i < m_lineEnergies.size(); ++i )
  {
    m_lineEnergy->addItem( WString::tr("ssd-diag-line-energy").arg( energy_str(m_lineEnergies[i]) ) );
    if( m_lineEnergies[i] == sample.energy )
      m_lineEnergy->setCurrentIndex( static_cast<int>( i ) );
  }
  m_lineEnergy->setHidden( m_lineEnergies.size() < 2 );

  if( sample.lines.empty() )
  {
    // Nothing reaches the crystal at this energy; the option stays on, so another can be picked.
    m_linesJson.clear();
    m_linesMsg->setText( WString::tr("ssd-diag-lines-none-at").arg( energy_str(sample.energy) ) );
    if( m_3DView )
      m_3DView->setVolumetricLines( "null" );
    return;
  }

  // Assembly frame (PhysicalUnits) -> the 3D view's scene (mm, detector along +z at +offsets): a
  //  half turn about z, or for a side-on cylinder the rotation taking the detector's x axis to +z
  //  (the same maps the detector drawing implies; see detector_geom_from_config).
  const bool side_on = (m_geometry == GammaInteractionCalc::GeometryType::CylinderSideOn);
  const auto add_point = [side_on]( const double *p, nlohmann::json &out ) {
    const double x = p[0]/PhysicalUnits::mm, y = p[1]/PhysicalUnits::mm, z = p[2]/PhysicalUnits::mm;
    const double scene[3] = { side_on ? -y : -x, side_on ? -z : -y, side_on ? x : z };
    for( const double v : scene )
      out.push_back( std::round( 100.0*v ) / 100.0 );   //0.01 mm is plenty for a drawing
  };
  const auto segment_json = [&add_point]( const std::array<double,6> &seg ) -> nlohmann::json {
    nlohmann::json arr = nlohmann::json::array();
    add_point( &seg[0], arr );
    add_point( &seg[3], arr );
    return arr;
  };

  nlohmann::json lines = nlohmann::json::array();
  for( const VolumetricLineSample::Line &line : sample.lines )
  {
    nlohmann::json src = nlohmann::json::array(), cry = nlohmann::json::array();
    for( const std::array<double,6> &seg : line.source_segments )
      src.push_back( segment_json( seg ) );
    for( const std::array<double,6> &seg : line.crystal_segments )
      cry.push_back( segment_json( seg ) );

    nlohmann::json l;
    l["e"] = segment_json( line.extent );
    l["s"] = src;
    l["c"] = cry;
    lines.push_back( l );
  }//for( lines )

  nlohmann::json j;
  j["lines"] = lines;
  j["caption"] = WString::tr("ssd-diag-lines-caption").arg( static_cast<int>(sample.lines.size()) )
                    .arg( static_cast<int>(sample.num_lines_in_set) ).arg( energy_str(sample.energy) ).toUTF8();
  j["labels"]["src"] = WString::tr("ssd-diag-lines-src").toUTF8();
  j["labels"]["crystal"] = WString::tr("ssd-diag-lines-crystal").toUTF8();
  j["labels"]["path"] = WString::tr("ssd-diag-lines-path").toUTF8();
  m_linesJson = j.dump( -1, ' ', false, nlohmann::json::error_handler_t::replace );
  m_linesMsg->setText( "" );

  if( m_3DView )
    m_3DView->setVolumetricLines( m_linesJson );
}//setVolumetricLines(...)


// Static factory method
ShieldingDiagramDialog *ShieldingDiagramDialog::createShieldingDiagram(
  const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &sources,
  GammaInteractionCalc::GeometryType geometry,
  double detectorDistance,
  double detectorDiameter,
  double sourceOffset0,
  double sourceOffset1,
  std::shared_ptr<const DetectorPeakResponse> drf
)
{
  return SimpleDialog::make<ShieldingDiagramDialog>( shieldings, sources, geometry, detectorDistance,
                                                    detectorDiameter, sourceOffset0, sourceOffset1, drf );
}

