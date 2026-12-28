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

/** The painter-based DRF images: the efficiency chart with its residual strip
 (MakeDrfChart::paintFitImage), and the detector-geometry cross-section (DetectorGeometryDiagram::paintImage).
 SVG output is checked for content; raster output only for being an image (fonts differ between
 backends).  Set INTERSPEC_DRF_IMAGES_DIR to a directory to write the images there for a look.
 */

#include "InterSpec_config.h"

#include <cmath>
#include <memory>
#include <string>
#include <vector>
#include <cstdlib>
#include <regex>
#include <fstream>
#include <functional>

#include <Wt/WColor.h>
#include <Wt/WApplication.h>
#include <Wt/WPaintDevice.h>
#include <Wt/Test/WTestEnvironment.h>

#define BOOST_TEST_MODULE test_DrfImages
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "io/DetectorResponse.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/MakeDrfChart.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DetectorGeometryDiagram.h"

using namespace std;

namespace
{
  /** Writes `data` to $INTERSPEC_DRF_IMAGES_DIR/`name`, if that is set. */
  void maybe_dump( const string &name, const string &data )
  {
    const char *dir = std::getenv( "INTERSPEC_DRF_IMAGES_DIR" );
    if( !dir || !dir[0] )
      return;
    ofstream out( SpecUtils::append_path( dir, name ).c_str(), ios::binary );
    out.write( data.data(), static_cast<streamsize>( data.size() ) );
  }


  bool is_png( const string &data )
  {
    return (data.size() > 33) && (data.compare( 0, 8, "\x89PNG\r\n\x1a\n" ) == 0);
  }


  bool contains( const string &haystack, const string &needle )
  {
    return haystack.find( needle ) != string::npos;
  }


  void set_data_dir()
  {
    static bool s_have_set = false;
    if( s_have_set )
      return;
    s_have_set = true;

    const int argc = boost::unit_test::framework::master_test_suite().argc;
    char ** const argv = boost::unit_test::framework::master_test_suite().argv;

    string datadir;
    for( int i = 1; i < argc; ++i )
    {
      const string arg = argv[i];
      if( SpecUtils::istarts_with( arg, "--datadir=" ) )
        datadir = arg.substr( 10 );
    }
    SpecUtils::ireplace_all( datadir, "%20", " " );

    if( datadir.empty() )
    {
      for( const char * const d : { "data", "../data", "../../data", "../../../data" } )
      {
        if( SpecUtils::is_file( SpecUtils::append_path(d, "sandia.decay.xml") ) )
        {
          datadir = d;
          break;
        }
      }
    }//if( datadir.empty() )

    BOOST_REQUIRE_MESSAGE( SpecUtils::is_file( SpecUtils::append_path(datadir, "sandia.decay.xml") ),
                           "sandia.decay.xml not in '" << datadir << "'; pass --datadir=" );
    BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( datadir ) );
    DecayDataBaseServer::setDecayXmlFile( SpecUtils::append_path( datadir, "sandia.decay.xml" ) );
  }//set_data_dir()


  // ---- an efficiency fit, as Make Detector Response would have it --------------------------------

  const vector<float> ns_curve = { -4.5f, 1.9f, -0.22f };   //intrinsic efficiency, energies in keV
  const double ns_diameter = 5.0 * PhysicalUnits::cm;
  const double ns_distance = 25.0 * PhysicalUnits::cm;

  /** One peak, `ratio` times the curve. */
  struct TestPoint
  {
    float energy;
    double ratio;
    bool used;
    const char *color;
  };

  /** The chart input for points at `ratio` times the curve, with their residuals computed as
   Make Detector Response computes them (from the fit points, against the fitted curve). */
  MakeDrfChart::FitImageInput fit_input( const vector<TestPoint> &test_points, const bool with_residuals )
  {
    MakeDrfChart::FitImageInput input;
    input.fit.eff.coefs = ns_curve;
    input.fit.eff.uncerts = { 0.03f, 0.006f, 0.0005f };
    input.fit.eff.covRowMajor = { 9.0e-4f, 0.0f, 0.0f,
                                  0.0f, 3.6e-5f, 0.0f,
                                  0.0f, 0.0f, 2.5e-7f };
    input.fit.eff.birgeScale = 1.0;
    input.fit.effInMeV = false;
    input.fit.fwhm.coefs = { 1.0f, 1.0f, 0.1f };
    input.fit.fwhmForm = DetectorPeakResponse::kSqrtPolynomial;
    input.fit.geometryType = DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic;
    input.geometry.diameter = ns_diameter;
    input.geometry.setback = 0.0;

    float lower = 1.0E9f, upper = -1.0E9f;
    const double solid_angle = DetectorPeakResponse::fractionalSolidAngle( ns_diameter, ns_distance );
    vector<MakeDrfFit::EffFitPoint> fit_points;
    vector<bool> used;
    for( const TestPoint &t : test_points )
    {
      const double eff = t.ratio * DetectorPeakResponse::expOfLogPowerSeriesEfficiency( t.energy, ns_curve );

      MakeDrfCalc::EffDataPoint d;
      d.energy = t.energy;
      d.livetime = 300.0f;
      d.source_count_rate = 1.0E4f;
      d.source_count_rate_uncertainty = 200.0f;
      d.distance = static_cast<float>( ns_distance );
      d.peak_area = static_cast<float>( eff * solid_angle * d.source_count_rate * d.livetime );
      d.peak_area_uncertainty = std::sqrt( d.peak_area );
      d.peak_fwhm = static_cast<float>( std::sqrt( 1.0 + 1.0e-3*t.energy + 1.0e-7*t.energy*t.energy ) );
      d.peak_fwhm_uncertainty = 0.02f;
      d.source_information = "test " + std::to_string( static_cast<int>(t.energy) ) + " keV";
      d.peak_color = t.color;
      d.used_in_fit = t.used;
      input.points.push_back( d );

      MakeDrfFit::EffFitPoint fp;
      fp.energy = t.energy;
      fp.efficiency = static_cast<float>( eff );
      fp.fracStatUncert = d.peak_area_uncertainty / d.peak_area;
      fp.fracCertUncert = 0.02f;
      fp.sourceKey = "src#0";
      fit_points.push_back( fp );
      used.push_back( t.used );

      if( t.used )
      {
        lower = std::min( lower, t.energy );
        upper = std::max( upper, t.energy );
      }
    }//for( const TestPoint &t : test_points )

    input.fit.lowerEnergy = lower;
    input.fit.upperEnergy = upper;

    if( with_residuals )
    {
      const vector<MakeDrfCalc::EffResidual> res = MakeDrfCalc::efficiencyResiduals( fit_points, input.fit.eff, used );
      BOOST_REQUIRE_EQUAL( res.size(), input.points.size() );
      for( size_t i = 0; i < res.size(); ++i )
        input.points[i].residual = res[i];
    }

    return input;
  }//fit_input(...)


  const vector<TestPoint> ns_good_points = {
    { 59.5f, 1.03, true, "rgb(0,100,200)" },
    { 122.1f, 0.98, true, "rgb(200,60,0)" },
    { 344.3f, 1.01, true, "rgb(200,60,0)" },
    { 661.7f, 0.99, true, "rgb(0,150,0)" },
    { 1173.2f, 1.02, true, "rgb(120,0,160)" },
    { 1332.5f, 0.97, true, "rgb(120,0,160)" }
  };


  string render_fit( const MakeDrfChart::FitImageInput &input, const string &format,
                     const int width = 600, const int height = 400 )
  {
    return SpectrumChartImage::renderImage( width, height, format,
                                            [&input]( Wt::WPaintDevice &device ){
      MakeDrfChart::paintFitImage( device, input );
    } );
  }


  /** A headless InterSpec session, as the MCP servers have. */
  class SessionFixture
  {
  public:
    std::unique_ptr<Wt::Test::WTestEnvironment> m_env;
    InterSpecApp *m_app = nullptr;
    std::unique_ptr<Wt::WApplication::UpdateLock> m_lock;

    SessionFixture()
    {
      set_data_dir();
      string app_root = SpecUtils::append_path( InterSpec::staticDataDirectory(), ".." );
      app_root = SpecUtils::lexically_normalize_path( app_root );

      m_env.reset( new Wt::Test::WTestEnvironment( "", "", Wt::EntryPointType::Application ) );
      m_env->setAppRoot( app_root );
      m_app = new InterSpecApp( *m_env );
      m_lock.reset( new Wt::WApplication::UpdateLock( m_app ) );
      BOOST_REQUIRE( m_app->viewer() );
    }

    ~SessionFixture()
    {
      // `m_app` is owned by the environment
      m_lock.reset();
      m_env.reset();
      m_app = nullptr;
    }
  };//class SessionFixture


  // ---- detector geometries -----------------------------------------------------------------------

  ceelo::LayerSpec layer( const int material, const double front, const double side, const double L )
  {
    ceelo::LayerSpec spec;
    spec.material_index = material;
    spec.front_thickness_cm = front;
    spec.side_thickness_cm = side;
    spec.z_start_cm = 0.0;
    spec.z_end_cm = L;
    return spec;
  }

  /** A 3x3 NaI in a 1 mm Al can. */
  ceelo::GeometryDescriptor nai_cylinder()
  {
    ceelo::GeometryDescriptor gd;
    gd.set_dimensions( ceelo::CylinderDims{ 3.81, 7.62 } );
    gd.materials = { ceelo::MaterialSpec::from( ceelo::make_NaI() ),
                     ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
    gd.crystal_material_index = 0;
    gd.layers.push_back( layer( 1, 0.1, 0.1, 7.62 ) );
    return gd;
  }

  /** A coaxial HPGe: fillet, rounded bore, dead layer, a vacuum gap and an Al endcap. */
  ceelo::GeometryDescriptor hpge_coax()
  {
    ceelo::GeometryDescriptor gd;
    gd.set_dimensions( ceelo::CylinderDims{ 3.0, 6.0 } );
    gd.materials = { ceelo::MaterialSpec::from( ceelo::make_HPGe() ),
                     ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
    gd.crystal_material_index = 0;
    gd.bullet_radius_cm = 0.8;
    gd.bore = ceelo::BoreHoleConfig{ 0.5, 5.0, true };
    gd.dead_layer = ceelo::DeadLayerConfig{ 0.07, 0.07, 0.0 };
    gd.layers.push_back( layer( 1, 0.15, 0.15, 6.0 ) );
    gd.layers.push_back( layer( 1, 0.1, 0.1, 6.0 ) );
    return gd;
  }

  ceelo::GeometryDescriptor czt_box()
  {
    ceelo::GeometryDescriptor gd;
    gd.set_dimensions( ceelo::BoxDims{ 0.5, 0.75, 1.0 } );
    gd.symmetry = ceelo::ResponseSymmetry::Quadrant;
    gd.materials = { ceelo::MaterialSpec::from( ceelo::make_CZT() ),
                     ceelo::MaterialSpec::from( ceelo::make_Aluminum() ) };
    gd.crystal_material_index = 0;
    gd.layers.push_back( layer( 1, 0.05, 0.05, 1.0 ) );
    return gd;
  }

  ceelo::GeometryDescriptor collimated_nai()
  {
    ceelo::GeometryDescriptor gd = nai_cylinder();
    ceelo::CollimatorSpec coll;
    coll.material_index = 1;
    coll.side_thickness_cm = 0.5;
    coll.z_start_cm = -1.0;
    coll.z_end_cm = 7.62;
    gd.collimator = coll;
    return gd;
  }


  string render_geometry( const ceelo::GeometryDescriptor &gd, const string &format,
                          const int width, const int height,
                          const DetectorGeometryDiagram::ImageOptions &options = DetectorGeometryDiagram::ImageOptions() )
  {
    return SpectrumChartImage::renderImage( width, height, format,
                                            [&gd, &options]( Wt::WPaintDevice &device ){
      BOOST_CHECK( DetectorGeometryDiagram::paintImage( device, gd, options ) );
    } );
  }
}//namespace


/** The strip shows exactly when the points have residuals; no key is drawn with every point used
 and on the scale. */
BOOST_AUTO_TEST_CASE( EfficiencyImageStrip )
{
  const string with = render_fit( fit_input( ns_good_points, true ), "svg" );
  maybe_dump( "eff_strip.svg", with );
  BOOST_CHECK( contains( with, "<svg" ) );
  BOOST_CHECK( !contains( with, "<foreignObject" ) );
  BOOST_CHECK( contains( with, "%" ) );    // the strip's y ticks, e.g. "+5%"
  BOOST_CHECK( contains( with, ">0<" ) );  // ...and its zero
  BOOST_CHECK( !contains( with, "used in fit" ) );  // nothing to explain: no key
  BOOST_CHECK( !contains( with, "??" ) );               // no session: English, not message keys
  BOOST_CHECK( contains( with, "Fit Intrinsic Eff." ) );
  BOOST_CHECK( contains( with, "Intrinsic Eff." ) );

  const string without = render_fit( fit_input( ns_good_points, false ), "svg" );
  maybe_dump( "eff_no_strip.svg", without );
  BOOST_CHECK( contains( without, "<svg" ) );
  BOOST_CHECK( !contains( without, "%" ) );

  // No points at all: just the curves
  MakeDrfChart::FitImageInput empty = fit_input( ns_good_points, true );
  empty.points.clear();
  const string no_points = render_fit( empty, "svg" );
  BOOST_CHECK( contains( no_points, "<svg" ) );
  BOOST_CHECK( !contains( no_points, "%" ) );
}//EfficiencyImageStrip


/** A point not used in the fit, way off the curve, must not set the strip's scale: it goes in a
 lane with its value, and the key explains the markers. */
BOOST_AUTO_TEST_CASE( EfficiencyImageOffScale )
{
  vector<TestPoint> points = ns_good_points;
  points.push_back( { 244.7f, 10.0, false, "rgb(0,0,0)" } );  //+900%, not fit to
  points.push_back( { 778.9f, 1.04, false, "rgb(0,0,0)" } );  //+4%, not fit to: hollow, on scale

  const MakeDrfChart::FitImageInput input = fit_input( points, true );
  BOOST_REQUIRE( input.points[6].residual.valid() );
  BOOST_CHECK_CLOSE( input.points[6].residual.relative, 9.0, 0.01 );
  BOOST_CHECK( !input.points[6].residual.usedInFit );

  const string svg = render_fit( input, "svg" );
  maybe_dump( "eff_offscale.svg", svg );
  BOOST_CHECK( contains( svg, "+900%" ) );
  BOOST_CHECK( contains( svg, "not used in fit" ) );
  BOOST_CHECK( contains( svg, "not used, off scale (value shown)" ) );

  // Not drawn when asked not to: no lane, no key
  {
    MakeDrfChart::FitImageInput hidden = input;
    hidden.showUnusedPoints = false;
    const string hidden_svg = render_fit( hidden, "svg" );
    BOOST_CHECK( !contains( hidden_svg, "+900%" ) );
    BOOST_CHECK( !contains( hidden_svg, "not used in fit" ) );
    BOOST_CHECK( contains( hidden_svg, "Fit Intrinsic Eff." ) );
  }

  // The main axis is the same with or without the unused points (its top tick, at least - the lane
  //  above the plot leaves a little less height, which can thin the ticks out)
  const auto max_eff_tick = []( const string &svg ) -> double {
    double answer = -1.0;
    const std::regex tick( ">(0\\.[0-9]+)<" );
    for( std::sregex_iterator it( begin(svg), end(svg), tick ), last; it != last; ++it )
      answer = std::max( answer, std::stod( (*it)[1].str() ) );
    return answer;
  };
  const string without_unused = render_fit( fit_input( ns_good_points, true ), "svg" );
  BOOST_CHECK_GT( max_eff_tick( without_unused ), 0.0 );
  BOOST_CHECK_CLOSE( max_eff_tick( svg ), max_eff_tick( without_unused ), 1.0e-6 );

  // The strip's scale follows the used points (a few percent), not the +900% one
  BOOST_CHECK( !contains( svg, "+1000%" ) );
  BOOST_CHECK( !contains( svg, "+2000%" ) );
  BOOST_CHECK( contains( svg, "+5%" ) || contains( svg, "+10%" ) || contains( svg, "+2%" ) );
}//EfficiencyImageOffScale


BOOST_AUTO_TEST_CASE( EfficiencyImageThemeAndRaster )
{
  auto dark = make_shared<ColorTheme>();
  dark->spectrumChartBackground = Wt::WColor( 30, 30, 30 );
  dark->spectrumChartMargins = Wt::WColor( 20, 20, 20 );
  dark->spectrumAxisLines = Wt::WColor( 220, 220, 220 );
  dark->spectrumChartText = Wt::WColor( 220, 220, 220 );
  dark->foregroundLine = Wt::WColor( 255, 120, 120 );

  MakeDrfChart::FitImageInput input = fit_input( ns_good_points, true );
  input.theme = dark;
  const string svg = render_fit( input, "svg" );
  maybe_dump( "eff_dark.svg", svg );
  BOOST_CHECK( contains( svg, "<svg" ) );
  BOOST_CHECK( contains( svg, "rgb(20,20,20)" ) );  //the margins
  BOOST_CHECK( contains( svg, "rgb(30,30,30)" ) );  //the plot and strip background

  SpectrumChartImage::setDefaultRasterRenderer();
  if( !SpectrumChartImage::canRenderRaster() )
  {
    BOOST_TEST_MESSAGE( "No raster renderer in this build (Browser backend); skipping PNG." );
    return;
  }

  const string png = render_fit( input, "png" );
  maybe_dump( "eff_dark.png", png );
  BOOST_CHECK( is_png( png ) );

  input.theme = nullptr;
  const string light_png = render_fit( input, "png", 800, 500 );
  maybe_dump( "eff_light.png", light_png );
  BOOST_CHECK( is_png( light_png ) );

  vector<TestPoint> points = ns_good_points;
  points.push_back( { 244.7f, 10.0, false, "rgb(0,0,0)" } );
  points.push_back( { 778.9f, 1.04, false, "rgb(0,0,0)" } );
  const string offscale_png = render_fit( fit_input( points, true ), "png", 800, 500 );
  maybe_dump( "eff_offscale.png", offscale_png );
  BOOST_CHECK( is_png( offscale_png ) );
}//EfficiencyImageThemeAndRaster


/** A peak color given by name, or as hsl(...), is converted before it is painted, as Wt's WRasterImage (used
 on Windows) would draw it black.  An SVG has the text of the colors the painter used. */
BOOST_AUTO_TEST_CASE( EfficiencyImageNamedColors )
{
  vector<TestPoint> points = ns_good_points;
  points[0].color = "yellow";
  points[1].color = "hsl(240, 100%, 50%)";
  points.push_back( { 244.7f, 10.0, false, "yellow" } );              //off scale
  points.push_back( { 778.9f, 1.04, false, "hsl(240, 100%, 50%)" } );  //hollow

  const string svg = render_fit( fit_input( points, true ), "svg" );
  BOOST_CHECK( contains( svg, "rgb(255,255,0)" ) );
  BOOST_CHECK( contains( svg, "rgb(0,0,255)" ) );
  BOOST_CHECK( !contains( svg, "yellow" ) );
  BOOST_CHECK( !contains( svg, "hsl(" ) );
}//EfficiencyImageNamedColors


/** In a session, as the MCP servers and the reference sheet have one: the text is translated. */
BOOST_AUTO_TEST_CASE( EfficiencyImageInSession )
{
  SessionFixture session;

  vector<TestPoint> points = ns_good_points;
  points.push_back( { 244.7f, 10.0, false, "rgb(0,0,0)" } );
  const string svg = render_fit( fit_input( points, true ), "svg" );
  maybe_dump( "eff_session.svg", svg );
  BOOST_CHECK( contains( svg, "<svg" ) );
  BOOST_CHECK( !contains( svg, "??" ) );  //every message found
  BOOST_CHECK( contains( svg, "not used in fit" ) );
}//EfficiencyImageInSession


/** In a `WApplication` that is not InterSpec's (so has not loaded InterSpec's message bundles):
 the English, never "??key??". */
BOOST_AUTO_TEST_CASE( ImagesInPlainApplication )
{
  Wt::Test::WTestEnvironment env( "", "", Wt::EntryPointType::Application );
  Wt::WApplication *app = new Wt::WApplication( env );  //owned by `env`
  Wt::WApplication::UpdateLock lock( app );

  vector<TestPoint> points = ns_good_points;
  points.push_back( { 244.7f, 10.0, false, "rgb(0,0,0)" } );
  const string svg = render_fit( fit_input( points, true ), "svg" );
  maybe_dump( "eff_plain_app.svg", svg );
  BOOST_CHECK( !contains( svg, "??" ) );
  BOOST_CHECK( contains( svg, "Fit Intrinsic Eff." ) );
  BOOST_CHECK( contains( svg, "not used, off scale (value shown)" ) );

  const string geom = render_geometry( hpge_coax(), "svg", 600, 400 );
  BOOST_CHECK( !contains( geom, "??" ) );
  BOOST_CHECK( contains( geom, "front (source side)" ) );
  BOOST_CHECK( contains( geom, "Active crystal volume" ) );
}//ImagesInPlainApplication


BOOST_AUTO_TEST_CASE( GeometryImages )
{
  SpectrumChartImage::setDefaultRasterRenderer();

  const vector<pair<string,ceelo::GeometryDescriptor>> geometries = {
    { "nai", nai_cylinder() },
    { "hpge_coax", hpge_coax() },
    { "czt_box", czt_box() },
    { "collimated_nai", collimated_nai() }
  };

  for( const auto &g : geometries )
  {
    BOOST_TEST_CONTEXT( g.first )
    {
      BOOST_REQUIRE( g.second.problems().empty() );

      for( const pair<int,int> &size : { pair<int,int>{600, 400}, pair<int,int>{360, 520} } )
      {
        const string svg = render_geometry( g.second, "svg", size.first, size.second );
        maybe_dump( "geom_" + g.first + "_" + std::to_string(size.first) + ".svg", svg );
        BOOST_CHECK( contains( svg, "<svg" ) );
        BOOST_CHECK( !contains( svg, "<foreignObject" ) );
        BOOST_CHECK( contains( svg, "front (source side)" ) );
        BOOST_CHECK( contains( svg, "Active crystal volume" ) );  //the legend
        BOOST_CHECK( !contains( svg, "dgd-" ) );                  //no untranslated keys

        if( SpectrumChartImage::canRenderRaster() )
        {
          const string png = render_geometry( g.second, "png", size.first, size.second );
          maybe_dump( "geom_" + g.first + "_" + std::to_string(size.first) + ".png", png );
          BOOST_CHECK( is_png( png ) );
        }
      }//for( a landscape and a portrait image )
    }
  }//for( each geometry )

  // The coax has its bore and dead layer in the legend, and a cylinder's diameter is dimensioned
  const string coax = render_geometry( hpge_coax(), "svg", 600, 400 );
  BOOST_CHECK( contains( coax, "Bore hole" ) );
  BOOST_CHECK( contains( coax, "Dead layer" ) );
  BOOST_CHECK( contains( coax, "Layer 2" ) );
  BOOST_CHECK( contains( coax, "\xc3\x98" ) );   //"Ø"

  // A box's width and height
  const string box = render_geometry( czt_box(), "svg", 600, 400 );
  BOOST_CHECK( contains( box, "\xc3\x97" ) );    //"×"

  // Without a legend or dimensions
  DetectorGeometryDiagram::ImageOptions bare;
  bare.legend = bare.dimensions = false;
  const string plain = render_geometry( nai_cylinder(), "svg", 300, 300, bare );
  BOOST_CHECK( !contains( plain, "Active crystal volume" ) );
  BOOST_CHECK( !contains( plain, "\xc3\x98" ) );

  // A small image of a detector with many regions: the legend gives way, the drawing stays
  {
    ceelo::GeometryDescriptor crowded = hpge_coax();
    crowded.layers.push_back( layer( 1, 0.2, 0.2, 6.0 ) );
    crowded.layers.push_back( layer( 1, 0.3, 0.3, 6.0 ) );
    ceelo::CollimatorSpec coll;
    coll.material_index = 1;
    coll.side_thickness_cm = 0.5;
    coll.z_start_cm = -1.0;
    coll.z_end_cm = 6.0;
    crowded.collimator = coll;
    BOOST_REQUIRE( crowded.problems().empty() );
    for( const pair<int,int> &size : { pair<int,int>{260, 260}, pair<int,int>{400, 200}, pair<int,int>{200, 420} } )
    {
      const string svg = render_geometry( crowded, "svg", size.first, size.second );  //checks paint() is true
      const string name = "geom_crowded_" + std::to_string(size.first) + "x" + std::to_string(size.second);
      maybe_dump( name + ".svg", svg );
      BOOST_CHECK( contains( svg, "front (source side)" ) );
      if( SpectrumChartImage::canRenderRaster() )
        maybe_dump( name + ".png", render_geometry( crowded, "png", size.first, size.second ) );
    }
  }

  // Too small to draw anything sensible
  const string tiny = SpectrumChartImage::renderImage( 40, 40, "svg", []( Wt::WPaintDevice &device ){
    BOOST_CHECK( !DetectorGeometryDiagram::paintImage( device, nai_cylinder(), DetectorGeometryDiagram::ImageOptions() ) );
  } );
  BOOST_CHECK( contains( tiny, "<svg" ) );
}//GeometryImages


/** The D3 chart's curve must carry the DRF's efficiency multiple, as its points do. */
BOOST_AUTO_TEST_CASE( DrfJsonEfficiencyMultiple )
{
  DetectorPeakResponse drf( "test", "" );
  drf.fromExpOfLogPowerSeries( ns_curve, {}, 0.0, static_cast<float>( 5*PhysicalUnits::cm ),
                               1.0f, 50.0f, 3000.0f, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
  BOOST_REQUIRE( drf.isValid() );
  BOOST_CHECK( !contains( drf.toJSON( 50.0f, 3000.0f ), "efficiencyMultiple" ) );

  drf.setEfficiencyMultiple( 2.0 );
  BOOST_CHECK( contains( drf.toJSON( 50.0f, 3000.0f ), "\"efficiencyMultiple\":2" ) );
}//DrfJsonEfficiencyMultiple
