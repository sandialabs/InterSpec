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

#include <cctype>
#include <chrono>
#include <string>
#include <vector>
#include <cassert>
#include <stdexcept>

#include <Wt/Utils.h>
#include <Wt/WColor.h>
#include <Wt/WLogger.h>
#include <Wt/WWebWidget.h>
#include <Wt/WApplication.h>
#include <Wt/WEnvironment.h>
#include <Wt/WJavaScriptPreamble.h>

#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SessionTimer.h"
#include "InterSpec/ClientImageRasterizer.h"

using namespace std;
using namespace Wt;


/** Rasterizes SVG markup in the browser; `callback(base64, mimeType, width, height, error)` is called
 exactly once, with empty strings (never null - JSignal arguments go through encodeURIComponent, so a
 null would arrive as the text "null") and an error message on failure.

 The canvas is exactly width x height pixels (no devicePixelRatio scaling), filled with `background`
 first (JPEG has no transparency).  The SVG is loaded from a Blob URL, which is revoked once loaded.
 */
WT_DECLARE_WT_MEMBER
(SvgToImageData, Wt::JavaScriptFunction, "SvgToImageData",
 function( svgMarkup, format, width, height, background, callback )
{
  var done = false;
  var finish = function( b64, mime, w, h, err ){
    if( done )
      return;
    done = true;
    clearTimeout( fallback );
    callback( b64, mime, w, h, err );
  };

  /* Backstop for an image that fires neither onload nor onerror.  It MUST stay below the C++ timeout
     (ClientImageRasterizer::sm_request_timeout_ms, 15 s): a D3 chart capture restores the chart's
     state in its callback, which has to happen before the next capture is sent. */
  var fallback = setTimeout( function(){ finish( "", "", 0, 0, 'The browser did not finish drawing the image.' ); }, 12000 );

  try
  {
    if( format === 'svg' )
    {
      finish( btoa( unescape( encodeURIComponent( svgMarkup ) ) ), 'image/svg+xml', width, height, "" );
      return;
    }

    var canvas = document.createElement( 'canvas' );
    canvas.width = width;
    canvas.height = height;
    var ctx = canvas.getContext( '2d' );
    if( !ctx )
    {
      finish( "", "", 0, 0, 'The browser could not create a canvas.' );
      return;
    }

    ctx.fillStyle = background ? background : 'white';
    ctx.fillRect( 0, 0, width, height );

    var url = window.URL.createObjectURL( new Blob( [svgMarkup], {type: 'image/svg+xml;charset=utf-8'} ) );
    var img = new Image();

    img.onerror = function(){
      window.URL.revokeObjectURL( url );
      finish( "", "", 0, 0, 'The browser could not load the SVG image.' );
    };

    /* Asynchronous, so not covered by the outer try/catch.  The URL is only revoked once the image
       has been drawn, as WebKit can otherwise lose an SVG image's content. */
    img.onload = function(){
      try
      {
        ctx.drawImage( img, 0, 0, width, height );
        window.URL.revokeObjectURL( url );

        var mime = (format === 'jpeg') ? 'image/jpeg' : 'image/png';
        var dataUrl = canvas.toDataURL( mime, (format === 'jpeg') ? 0.85 : undefined );
        canvas.width = 0;
        canvas.height = 0;

        /* A canvas too big for the browser gives "data:," */
        var pos = dataUrl.indexOf( 'base64,' );
        if( (pos < 0) || (dataUrl.length <= (pos + 7)) )
          finish( "", "", 0, 0, 'The browser could not encode the image (it may be too large).' );
        else
          finish( dataUrl.substring( pos + 7 ), mime, width, height, "" );
      }catch( e )
      {
        window.URL.revokeObjectURL( url );
        finish( "", "", 0, 0, 'Browser error drawing the image: ' + e );
      }
    };

    img.src = url;
  }catch( e )
  {
    finish( "", "", 0, 0, 'Browser error: ' + e );
  }
}
);


/** Images a SpectrumChartD3 or D3TimeChart: its static SVG, at the chart's size on screen (without the
 slider chart or scaler widget), scaled down to at most `maxSize` pixels on its longest side and
 `maxPixels` in total, with the background it has on screen.  `callback` is as for SvgToImageData.
 */
WT_DECLARE_WT_MEMBER
(ChartToImageData, Wt::JavaScriptFunction, "ChartToImageData",
 function( chart, format, maxSize, maxPixels, callback )
{
  try
  {
    var svgMarkup = chart.getStaticSvg();

    /* The static SVG gives no font-family for most of its text, which a browser would then draw in
       its default (serif) font, unlike the chart on screen. */
    svgMarkup = svgMarkup.replace( /<svg(?![^>]*font-family)/, '<svg font-family="sans-serif"' );

    var height = chart.svg.attr( "height" );
    var width = chart.svg.attr( "width" );
    if( chart.sliderChart && chart.size && chart.size.sliderChartHeight )
      height -= chart.size.sliderChartHeight;
    if( chart.scalerWidget )
      width -= chart.scalerWidget.node().getBBox().width;
    width = Math.round( width );
    height = Math.round( height );

    if( !(width > 0) || !(height > 0) )
    {
      callback( "", "", 0, 0, 'The chart has no size; is it showing?' );
      return;
    }

    /* Unless the color theme gives the chart a background, it is transparent, and on screen the page shows
       through - which the colors of its lines and text were chosen for - so give the image the page's color. */
    var isClear = function( color ){
      var parts = (color || 'transparent').split( ',' );  /* e.g., "rgb(44, 45, 48)", or "rgba(0, 0, 0, 0)" */
      return (parts[0] === 'transparent') || ((parts.length === 4) && !(parseFloat( parts[3] ) > 0));
    };
    var page = document.querySelector( '.Wt-domRoot' );
    var pageColor = page ? window.getComputedStyle( page ).backgroundColor : "";
    if( isClear( pageColor ) )
      pageColor = 'rgb(255, 255, 255)';

    if( format === 'svg' )
    {
      /* On a white page, SVGs are left transparent. */
      var chartIsClear = isClear( window.getComputedStyle( chart.svg.node() ).backgroundColor );
      if( chartIsClear && (pageColor !== 'rgb(255, 255, 255)') )
        svgMarkup = svgMarkup.replace( '<svg', '<svg style="background: ' + pageColor + ';"' );

      Wt.WT.SvgToImageData( svgMarkup, format, width, height, pageColor, callback );
      return;
    }

    var scale = 1.0;
    if( (maxSize > 0) && (Math.max( width, height ) > maxSize) )
      scale = maxSize / Math.max( width, height );
    if( (width * height * scale * scale) > maxPixels )
      scale = Math.sqrt( maxPixels / (width * height) );

    var targetWidth = Math.max( 1, Math.round( width * scale ) );
    var targetHeight = Math.max( 1, Math.round( height * scale ) );

    Wt.WT.SvgToImageData( svgMarkup, format, targetWidth, targetHeight, pageColor, callback );
  }catch( e )
  {
    callback( "", "", 0, 0, 'Browser error capturing the chart: ' + e );
  }
}
);


namespace
{
  void fail_request( const SpectrumChartImage::ImageCallback &callback, const string &message )
  {
    SpectrumChartImage::ImageResult result;
    result.error = message;
    if( callback )
      callback( std::move( result ) );
  }//fail_request(...)


  /** Returns an empty string if `svg` only refers to data URIs or within itself, else why not. */
  string svg_external_reference( const string &svg )
  {
    if( svg.find( "<foreignObject" ) != string::npos )
      return "The SVG contains a foreignObject.";

    // href="..." / xlink:href="..." / url(...), in tags (not the text): only "#id" and "data:" are
    //  allowed.
    for( const string &token : { string( "href=" ), string( "url(" ) } )
    {
      for( size_t pos = svg.find( token ); pos != string::npos; pos = svg.find( token, pos + 1 ) )
      {
        const size_t tag_open = svg.rfind( '<', pos ), tag_close = svg.rfind( '>', pos );
        const bool in_tag = (tag_open != string::npos)
                            && ((tag_close == string::npos) || (tag_close < tag_open));
        if( !in_tag )
          continue;

        size_t start = pos + token.size();
        while( (start < svg.size()) && ((svg[start] == '"') || (svg[start] == '\'') || (svg[start] == ' ')) )
          ++start;
        if( (svg.compare( start, 1, "#" ) != 0) && (svg.compare( start, 5, "data:" ) != 0) )
          return "The SVG refers to an external resource ('" + svg.substr( pos, 40 ) + "...').";
      }
    }//for( loop over reference tokens )

    return string();
  }//svg_external_reference(...)


  /** Adds a sans-serif font-family to the root `<svg>` element if it has none: `WSvgImage` writes no
   font-family for a default `WFont`, and a browser then uses its default font, usually a serif one.
   */
  void add_default_font_family( string &svg )
  {
    // The root element: "<svg" followed by whitespace or '>' (not, e.g., "<svg:svg").
    size_t start = svg.find( "<svg" );
    while( (start != string::npos) && ((start + 4) < svg.size())
           && !std::isspace( static_cast<unsigned char>( svg[start + 4] ) ) && (svg[start + 4] != '>') )
      start = svg.find( "<svg", start + 4 );
    if( (start == string::npos) || ((start + 4) >= svg.size()) )
      return;
    const size_t end = svg.find( '>', start );
    if( (end == string::npos) || (svg.substr( start, end - start ).find( "font-family" ) != string::npos) )
      return;
    svg.insert( start + 4, " font-family=\"sans-serif\"" );
  }//add_default_font_family(...)
}//namespace


ClientImageRasterizer::ClientImageRasterizer()
  : Wt::WObject(),
    m_reply( this, "rasterizedImage", false ),
    m_timer( nullptr ),
    m_startTimeoutTimer( nullptr ),
    m_queue{},
    m_activeId( 0 ),
    m_draining( false ),
    m_activeCallback{},
    m_nextId( 1 )
{
  // The JSignal's owner is this (non-widget) object, not a widget: Wt drops signals of widgets that
  //  are not "exposed" - e.g., everything outside a modal dialog while one is showing.
  m_reply.connect( this, &ClientImageRasterizer::handleReply );

  m_timer = std::make_unique<SessionTimer>( [this](){ handleTimeout(); } );
  m_timer->setSingleShot( true );

  // Fires in the session once the event that issued a request is done (see issueNext()).
  m_startTimeoutTimer = std::make_unique<SessionTimer>( [this](){ startRequestTimeout(); } );
  m_startTimeoutTimer->setSingleShot( true );
  m_startTimeoutTimer->setInterval( std::chrono::milliseconds( 0 ) );
}//ClientImageRasterizer constructor


ClientImageRasterizer::~ClientImageRasterizer()
{
  m_timer.reset();
  m_startTimeoutTimer.reset();

  vector<SpectrumChartImage::ImageCallback> pending;
  if( m_activeCallback )
    pending.push_back( std::move( m_activeCallback ) );
  for( Request &request : m_queue )
    pending.push_back( std::move( request.callback ) );
  m_queue.clear();
  m_activeId = 0;

  for( const SpectrumChartImage::ImageCallback &callback : pending )
  {
    try
    {
      fail_request( callback, "The session is ending." );
    }catch( std::exception &e )
    {
      Wt::log("error") << "ClientImageRasterizer: image callback threw while ending: " << e.what();
    }catch( ... )
    {
      Wt::log("error") << "ClientImageRasterizer: image callback threw while ending.";
    }
  }//for( const auto &callback : pending )
}//~ClientImageRasterizer()


std::string ClientImageRasterizer::clientUnavailableReason()
{
#if( NO_WT_HTTP_SERVER )
  return "There is no browser connected to this session to make the image.";
#else
  const WApplication * const app = WApplication::instance();
  if( !app )
    return "There is no session to make the image in.";

  if( app->hasQuit() )
    return "The session is ending.";

  if( !app->environment().ajax() )
    return "The browser is not running JavaScript.";

#if( !BUILD_FOR_WEB_DEPLOYMENT )
  const InterSpecApp * const isapp = dynamic_cast<const InterSpecApp *>( app );
  if( isapp && isapp->clientWindowClosed() )
    return "The InterSpec window for this session has been closed.";
#endif

  return string();
#endif
}//clientUnavailableReason()


void ClientImageRasterizer::rasterizeSvg( std::string svg, const std::string &format,
                                          const int width, const int height,
                                          const Wt::WColor &background,
                                          SpectrumChartImage::ImageCallback callback )
{
  if( !callback )
    throw std::logic_error( "ClientImageRasterizer::rasterizeSvg: no callback" );

  if( (format != "png") && (format != "jpeg") && (format != "svg") )
  {
    fail_request( callback, "Unsupported image format '" + format + "'." );
    return;
  }

  if( (width <= 0) || (height <= 0) || (width > sm_max_side_px) || (height > sm_max_side_px)
      || ((static_cast<double>( width ) * height) > sm_max_pixels) )
  {
    fail_request( callback, "Invalid image size " + std::to_string( width ) + "x"
                            + std::to_string( height ) + " pixels." );
    return;
  }

  const string bad_reference = svg_external_reference( svg );
  if( !bad_reference.empty() )
  {
    fail_request( callback, bad_reference );
    return;
  }

  add_default_font_family( svg );

  if( format == "svg" )
  {
    SpectrumChartImage::ImageResult result;
    result.base64 = Wt::Utils::base64Encode( svg, false );
    result.mime_type = "image/svg+xml";
    result.width = width;
    result.height = height;
    callback( std::move( result ) );
    return;
  }//if( format == "svg" )

  const string bg = background.isDefault() ? string( "white" ) : background.cssText( true );
  const string js = "Wt.WT.SvgToImageData(" + WWebWidget::jsStringLiteral( svg ) + ",'" + format + "',"
                    + std::to_string( width ) + "," + std::to_string( height ) + ","
                    + WWebWidget::jsStringLiteral( bg ) + ",reply);";

  requestClientImage( js, std::move( callback ) );
}//rasterizeSvg(...)


void ClientImageRasterizer::requestClientImage( std::string js, SpectrumChartImage::ImageCallback callback )
{
  if( !callback )
    throw std::logic_error( "ClientImageRasterizer::requestClientImage: no callback" );

  const string unavailable = clientUnavailableReason();
  if( !unavailable.empty() )
  {
    fail_request( callback, unavailable );
    return;
  }

  if( m_queue.size() >= sm_max_queued )
  {
    Wt::log("warning") << "ClientImageRasterizer: " << m_queue.size()
                       << " images already queued; failing this request.";
    fail_request( callback, "Other images are still being made; try again once they finish." );
    return;
  }

  Request request;
  request.id = m_nextId++;
  request.js = std::move( js );
  request.callback = std::move( callback );
  m_queue.push_back( std::move( request ) );

  issueNext();
}//requestClientImage(...)


void ClientImageRasterizer::issueNext()
{
  if( (m_activeId != 0) || m_queue.empty() )
    return;

  const string unavailable = clientUnavailableReason();
  if( !unavailable.empty() )
  {
    std::deque<Request> failed;
    failed.swap( m_queue );
    for( const Request &request : failed )
      fail_request( request.callback, unavailable );
    return;
  }//if( !unavailable.empty() )

  WApplication * const app = WApplication::instance();
  assert( app );
  if( !app )
    return;

  Request request = std::move( m_queue.front() );
  m_queue.pop_front();

  m_activeId = request.id;
  m_draining = false;
  m_activeCallback = std::move( request.callback );

  LOAD_JAVASCRIPT( app, "src/ClientImageRasterizer.cpp", "ClientImageRasterizer", wtjsSvgToImageData );
  LOAD_JAVASCRIPT( app, "src/ClientImageRasterizer.cpp", "ClientImageRasterizer", wtjsChartToImageData );

  // `reply` makes sure exactly one, well-formed, not-too-large answer is sent back.
  const string emit = m_reply.createCall( { std::to_string( request.id ), "b", "m", "w", "h", "e" } );
  string js;
  js.reserve( request.js.size() + 1024 );
  js += "(function(){";
  js += "var done=false;";
  js += "var reply=function(b,m,w,h,e){";
  js +=   "if(done)return;done=true;";
  js +=   "b=b?String(b):'';m=m?String(m):'';e=e?String(e):'';w=w|0;h=h|0;";
  js +=   "if(b.length>" + std::to_string( sm_max_reply_base64 ) + ")"
            "e='The image is too large to send back ('+b.length+' base64 characters).';";
  js +=   "if(!e&&(!b||!m||(w<=0)||(h<=0)))e='The browser returned no image.';";
  js +=   "if(e){b='';m='';w=0;h=0;}";
  js +=   emit + ";";
  js += "};";
  js += "try{" + request.js + "}catch(x){reply('','',0,0,'Browser error: '+x);}";
  js += "})();";

  app->doJavaScript( js );
  app->triggerUpdate();  // when issued from the timeout, or from a scheduled (not browser) event

  // The browser only gets the JavaScript once the current event is done - and an LLM tool round may
  //  go on to run a long calculation in this same event - so the timeout is started from a timer
  //  that fires in the session after this event, rather than from now.
  m_timer->stop();
  m_startTimeoutTimer->start();
}//issueNext()


void ClientImageRasterizer::startRequestTimeout()
{
  // (Nothing to do if the request has already been answered, or has timed out and is draining.)
  if( (m_activeId == 0) || m_draining )
    return;

  m_timer->setInterval( std::chrono::milliseconds( sm_request_timeout_ms ) );
  m_timer->start();
}//startRequestTimeout()


void ClientImageRasterizer::handleReply( const int id, std::string base64, std::string mimeType,
                                         const int width, const int height, std::string error )
{
  if( (id <= 0) || (id != m_activeId) )
  {
    Wt::log("info") << "ClientImageRasterizer: ignoring a stale image (request " << id
                    << ", waiting for " << m_activeId << ").";
    return;
  }

  m_timer->stop();
  m_activeId = 0;

  if( m_draining )
  {
    // Its caller was already told it timed out; the browser is done with it, so move on.
    m_draining = false;
    issueNext();
    return;
  }//if( m_draining )

  const SpectrumChartImage::ImageCallback callback = std::move( m_activeCallback );
  m_activeCallback = nullptr;

  // Before the callback, so a request made from within it queues behind the ones already waiting.
  issueNext();

  SpectrumChartImage::ImageResult result;
  const bool is_image = (mimeType.compare( 0, 6, "image/" ) == 0);
  if( error.empty() && !base64.empty() && is_image && (width > 0) && (height > 0) )
  {
    result.base64 = std::move( base64 );
    result.mime_type = std::move( mimeType );
    result.width = width;
    result.height = height;
  }else
  {
    result.error = error.empty() ? string( "The browser returned no image." ) : error;
  }

  if( callback )
    callback( std::move( result ) );
}//handleReply(...)


void ClientImageRasterizer::handleTimeout()
{
  if( m_activeId == 0 )
    return;

  if( m_draining )
  {
    // No late reply came either; give up on it.
    m_draining = false;
    m_activeId = 0;
    issueNext();
    return;
  }//if( m_draining )

  Wt::log("warning") << "ClientImageRasterizer: the browser did not return image " << m_activeId
                     << " within " << (sm_request_timeout_ms / 1000) << " s.";

  const SpectrumChartImage::ImageCallback callback = std::move( m_activeCallback );
  m_activeCallback = nullptr;

  // Keep the request "in progress" a little longer, in case it is just slow.
  m_draining = true;
  m_timer->setInterval( std::chrono::milliseconds( sm_stale_grace_ms ) );
  m_timer->start();

  fail_request( callback, "The browser did not return the image within "
                          + std::to_string( sm_request_timeout_ms / 1000 )
                          + " seconds; is the InterSpec window still open?" );
}//handleTimeout()
