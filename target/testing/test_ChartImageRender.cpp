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
#include <cstdint>

#define BOOST_TEST_MODULE test_ChartImageRender
#include <boost/test/included/unit_test.hpp>

#include <Wt/WPen.h>
#include <Wt/WFont.h>
#include <Wt/WBrush.h>
#include <Wt/WColor.h>
#include <Wt/WRectF.h>
#include <Wt/WConfig.h>
#include <Wt/WString.h>
#include <Wt/WPainter.h>
#include <Wt/WSvgImage.h>
#include <Wt/WPaintDevice.h>

#if( INTERSPEC_RASTER_NATIVE && !defined(__APPLE__) )
#include <Wt/WRasterImage.h>
#endif

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/EnergyCalibration.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/ClientImageRasterizer.h"

#if( defined(__APPLE__) )
#include "InterSpec/CGPaintDevice.h"
#endif

#if( INTERSPEC_RASTER_PLUTOVG )
#include "InterSpec/PlutoPaintDevice.h"
#endif

using namespace std;

// Smoke tests of turning painters into images with this build's raster backend
//  (CMake INTERSPEC_RASTER_BACKEND), and of the text-width helper.  Raster output is only checked
//  for being a valid image of the right size: fonts differ between backends, so layout comparisons
//  belong on SVG output.

namespace
{
  /** A spectrum of a flat 100 counts per channel, plus a peak at 500 keV. */
  shared_ptr<const SpecUtils::Measurement> make_spectrum()
  {
    const size_t nchannel = 2048;
    auto cal = make_shared<SpecUtils::EnergyCalibration>();
    cal->set_polynomial( nchannel, { 0.0f, 1.5f }, {} );

    auto counts = make_shared<vector<float>>( nchannel, 100.0f );
    const PeakDef peak( 500.3, 1.2, 2.0E4 );
    for( size_t i = 0; i < nchannel; ++i )
      (*counts)[i] += static_cast<float>( peak.gauss_integral( 1.5*i, 1.5*(i + 1) ) );

    auto meas = make_shared<SpecUtils::Measurement>();
    meas->set_gamma_counts( counts, 300.0f, 310.0f );
    meas->set_energy_calibration( cal );
    meas->set_title( "Test spectrum" );
    return meas;
  }//make_spectrum()


  void paint_spectrum( Wt::WPaintDevice &device )
  {
    SpectrumChartImage::SpectrumOptions options;
    options.foreground = make_spectrum();
    options.title = "Chart image test";
    BOOST_REQUIRE( SpectrumChartImage::paintSpectrum( device, options ) );
  }//paint_spectrum(...)


  uint32_t big_endian_u32( const string &data, const size_t pos )
  {
    return (uint32_t( uint8_t( data[pos] ) ) << 24) | (uint32_t( uint8_t( data[pos+1] ) ) << 16)
           | (uint32_t( uint8_t( data[pos+2] ) ) << 8) | uint32_t( uint8_t( data[pos+3] ) );
  }


  /** Checks `png` is a PNG of the given size (signature, then the IHDR chunk). */
  void check_png( const string &png, const int width, const int height )
  {
    BOOST_REQUIRE_GT( png.size(), size_t(33) );
    BOOST_CHECK( png.compare( 0, 8, "\x89PNG\r\n\x1a\n" ) == 0 );
    BOOST_CHECK( png.compare( 12, 4, "IHDR" ) == 0 );
    BOOST_CHECK_EQUAL( big_endian_u32( png, 16 ), uint32_t( width ) );
    BOOST_CHECK_EQUAL( big_endian_u32( png, 20 ), uint32_t( height ) );
  }//check_png(...)
}//namespace


BOOST_AUTO_TEST_CASE( SvgOutput )
{
  const string svg = SpectrumChartImage::renderImage( 800, 400, "svg", paint_spectrum );
  BOOST_CHECK_GT( svg.size(), size_t(1000) );
  BOOST_CHECK( svg.find( "<svg" ) != string::npos );
  BOOST_CHECK( svg.find( "width=\"800" ) != string::npos );   // (WSvgImage writes "800.0px")
  BOOST_CHECK( svg.find( "height=\"400" ) != string::npos );
  BOOST_CHECK( svg.find( "Chart image test" ) != string::npos );  // the title
  BOOST_CHECK( svg.find( "<foreignObject" ) == string::npos );    // the browser path refuses these
}//BOOST_AUTO_TEST_CASE( SvgOutput )


BOOST_AUTO_TEST_CASE( RasterOutput )
{
  SpectrumChartImage::setDefaultRasterRenderer();

  // Every backend but Browser renders on the server.
  BOOST_CHECK_EQUAL( SpectrumChartImage::canRenderRaster(), !INTERSPEC_RASTER_BROWSER );
  if( !SpectrumChartImage::canRenderRaster() )
  {
    BOOST_TEST_MESSAGE( "No server-side raster renderer in this build (Browser backend); skipping." );
    return;
  }

  const string png = SpectrumChartImage::renderImage( 640, 320, "png", paint_spectrum );
  check_png( png, 640, 320 );
  BOOST_CHECK_GT( png.size(), size_t(2000) );  // a chart, not a blank image

  // A small, compact chart, and an arbitrary painter on a colored background.
  check_png( SpectrumChartImage::renderImage( 200, 120, "png", paint_spectrum ), 200, 120 );

  const string blank = SpectrumChartImage::renderImage( 64, 48, "png", []( Wt::WPaintDevice &device ){
    Wt::WPainter p( &device );
    p.fillRect( Wt::WRectF( 8, 8, 16, 16 ), Wt::WBrush( Wt::WColor( 0, 0, 255 ) ) );
  }, Wt::WColor( 255, 0, 0 ) );
  check_png( blank, 64, 48 );

  const string jpeg = SpectrumChartImage::renderImage( 640, 320, "jpeg", paint_spectrum );
  BOOST_REQUIRE_GT( jpeg.size(), size_t(4) );
  BOOST_CHECK( jpeg.compare( 0, 3, "\xFF\xD8\xFF" ) == 0 );
  BOOST_CHECK( jpeg.compare( jpeg.size() - 2, 2, "\xFF\xD9" ) == 0 );

  BOOST_CHECK_THROW( SpectrumChartImage::renderImage( 64, 48, "gif", paint_spectrum ), std::exception );
  BOOST_CHECK_THROW( SpectrumChartImage::renderImage( 0, 48, "png", paint_spectrum ), std::exception );
}//BOOST_AUTO_TEST_CASE( RasterOutput )


BOOST_AUTO_TEST_CASE( TextWidth )
{
  const Wt::WString digits = Wt::WString::fromUTF8( "1234567890" );
  const double font_px = 14.0;
  const double estimate = SpectrumChartImage::estimatedTextWidth( digits, font_px );
  BOOST_CHECK_CLOSE( estimate, 0.65 * font_px * 10, 1.0E-6 );

  // Code points, not bytes or UTF-16 units: "µSv/h" is five characters.
  BOOST_CHECK_CLOSE( SpectrumChartImage::estimatedTextWidth( Wt::WString::fromUTF8( "\xC2\xB5Sv/h" ), 10.0 ),
                     0.65 * 10.0 * 5, 1.0E-6 );

  Wt::WFont font;
  font.setFamily( Wt::FontFamily::SansSerif );
  font.setSize( Wt::WLength( font_px ) );

  // The browser draws an SVG's text, so it is never measured on the server.
  {
    Wt::WSvgImage svg( 400, 100 );
    Wt::WPainter p( &svg );
    BOOST_CHECK_CLOSE( SpectrumChartImage::textWidth( p, digits, font ), estimate, 1.0E-6 );
  }

  // A device that draws its own text measures it; the estimate should be a little generous, for
  //  Helvetica/Arial (CoreGraphics, Direct2D) and DejaVu Sans (plutovg, Linux browsers) alike.
  [[maybe_unused]] const auto check_measured = [&]( Wt::WPaintDevice &device ){
    Wt::WPainter p( &device );
    const double measured = SpectrumChartImage::textWidth( p, digits, font );
    BOOST_TEST_MESSAGE( "Measured " << measured << " px, estimated " << estimate << " px" );
    BOOST_CHECK_GT( measured, 0.5 * estimate );
    BOOST_CHECK_LT( measured, 1.05 * estimate );
  };

#if( defined(__APPLE__) )
  {
    CGPaintDevice device( 400, 100 );
    check_measured( device );
  }
#endif

#if( INTERSPEC_RASTER_PLUTOVG )
  {
    PlutoPaintDevice device( 400, 100 );
    check_measured( device );
  }
#endif

#if( INTERSPEC_RASTER_NATIVE && !defined(__APPLE__) )
  {
    Wt::WRasterImage device( "png", Wt::WLength( 400 ), Wt::WLength( 100 ) );
    check_measured( device );
  }
#endif
}//BOOST_AUTO_TEST_CASE( TextWidth )


#if( INTERSPEC_RASTER_PLUTOVG )
// An ellipse drawn on its own is just the ellipse.  plutovg starts a path that begins with a line
//  at the origin, which drew a line from the image's corner to every marker of a chart.
BOOST_AUTO_TEST_CASE( PlutoEllipseHasNoStrayLine )
{
  PlutoPaintDevice device( 200, 200 );
  {
    Wt::WPainter painter( &device );
    Wt::WPen pen( Wt::WColor( 0, 0, 0 ) );
    pen.setWidth( 3 );
    painter.setPen( pen );
    painter.setBrush( Wt::WBrush( Wt::WColor( 255, 0, 0 ) ) );
    painter.drawEllipse( Wt::WRectF( 120.0, 120.0, 40.0, 40.0 ) );
  }

  // Filled...
  const Wt::WColor inside = device.pixel( 140, 140 );
  BOOST_CHECK_GT( inside.red(), 200 );
  BOOST_CHECK_LT( inside.green(), 60 );

  // ...outlined...
  const Wt::WColor edge = device.pixel( 160, 140 );
  BOOST_CHECK_LT( edge.red() + edge.green() + edge.blue(), 200 );

  // ...and nothing between the corner and where the outline starts, (160,140)
  for( const double frac : { 0.1, 0.3, 0.5, 0.7 } )
  {
    const Wt::WColor c = device.pixel( static_cast<int>( 160*frac ), static_cast<int>( 140*frac ) );
    BOOST_CHECK_MESSAGE( (c.red() > 250) && (c.green() > 250) && (c.blue() > 250),
                         "A stray line at " << frac << " of the way from the corner to the ellipse" );
  }

  BOOST_CHECK_THROW( device.pixel( 200, 0 ), std::exception );
}//BOOST_AUTO_TEST_CASE( PlutoEllipseHasNoStrayLine )
#endif //INTERSPEC_RASTER_PLUTOVG


#if( defined(__APPLE__) )
BOOST_AUTO_TEST_CASE( CGPaintDeviceEncode )
{
  // As the Quick Look extension uses it: a sub-region device sharing the parent's bitmap.
  CGPaintDevice device( 300, 200 );
  device.fill( Wt::WColor( 255, 255, 255 ) );
  {
    CGPaintDevice top( device, 0, 0, 300, 100 );
    paint_spectrum( top );
  }
  check_png( device.encode( "png" ), 300, 200 );

  const string jpeg = device.encode( "jpeg" );
  BOOST_CHECK( jpeg.compare( 0, 3, "\xFF\xD8\xFF" ) == 0 );

  BOOST_CHECK_THROW( device.encode( "bmp" ), std::exception );
}//BOOST_AUTO_TEST_CASE( CGPaintDeviceEncode )
#endif


BOOST_AUTO_TEST_CASE( NoBrowserNoClientImage )
{
  // With no session (and in test builds, no browser at all), there is no one to rasterize SVG.
  BOOST_CHECK( !ClientImageRasterizer::clientUnavailableReason().empty() );

  SpectrumChartImage::ImageResult result;
  BOOST_CHECK( !result.ok() );
  result.base64 = "AAAA";
  result.width = 1;
  result.height = 1;
  BOOST_CHECK( result.ok() );
}//BOOST_AUTO_TEST_CASE( NoBrowserNoClientImage )
