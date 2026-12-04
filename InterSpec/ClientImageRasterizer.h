#ifndef ClientImageRasterizer_h
#define ClientImageRasterizer_h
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

#include <deque>
#include <memory>
#include <string>

#include <Wt/WObject.h>
#include <Wt/WJavaScript.h>

#include "InterSpec/SpectrumChartImage.h"

class SessionTimer;

namespace Wt
{
  class WColor;
}


/** Has the browser connected to this session make PNG/JPEG images: of an SVG made on the server (for
 builds without a server-side raster renderer - see `SpectrumChartImage`), or of whatever some
 JavaScript produces (the D3 chart captures).

 Owned by `InterSpec` (`InterSpec::clientImageRasterizer()`); everything is on the session's thread.
 Each request is a browser round trip, and they are made one at a time, so a capture that temporarily
 changes a chart (zoom, log/linear, ...) can not overlap another.

 Every request's callback is called exactly once, on the session thread - possibly before the
 request function returns (e.g., when there is no browser):
 - with the image;
 - with an error, right away, if there is no browser to ask (`clientUnavailableReason()`), or
   `sm_max_queued` requests are already waiting;
 - with an error after `sm_request_timeout_ms`, if the browser never answers; this is a server-side
   timer, so it fires even if the browser has gone (a `Wt::WTimer` runs in the browser, so would not).
   It counts from the end of the event that made the request, which is when the browser gets it;
 - with an error when this object is destroyed (the session ending).  These callbacks must not use
   `InterSpec`, which is being torn down.

 The browser's reply is capped at `sm_max_reply_base64` characters: a bigger one would exceed Wt's
 `max-formdata-size` (5120 KB in our wt_config files), which makes Wt end the session.
 */
class ClientImageRasterizer : public Wt::WObject
{
public:
  /** How long the browser has to return an image, once asked. */
  static constexpr int sm_request_timeout_ms = 15000;

  /** After a request times out, how long its late reply may still arrive before the next request is
   sent - so a late chart-state restore can not land on the next capture.
   */
  static constexpr int sm_stale_grace_ms = 5000;

  /** How many requests may wait behind the one in progress; more are failed right away. */
  static constexpr size_t sm_max_queued = 2;

  /** The longest reply (base64 characters) accepted from the browser; see class documentation. */
  static constexpr size_t sm_max_reply_base64 = 4000000;

  /** Largest images made: WKWebView (iOS) limits canvases to about 16.7 megapixels. */
  static constexpr int sm_max_side_px = 4096;
  static constexpr int sm_max_pixels = 16000000;

  /** The longest a request can take to resolve, queueing included; consumers with their own deadline
   (e.g., `LlmTools::SharedTool::asyncTimeoutMs`) must allow at least this.
   */
  static constexpr int sm_worst_case_latency_ms
                          = static_cast<int>( sm_max_queued + 1 ) * (sm_request_timeout_ms + sm_stale_grace_ms);


  /** Must be created in the session (`wApp` set). */
  ClientImageRasterizer();
  ~ClientImageRasterizer() override;

  /** Rasterizes `svg` in the browser, to a `width` x `height` pixel `format` ("png" or "jpeg") image,
   on a `background` fill.  For "svg", gives back `svg` itself, without a browser.

   The SVG must be self-contained: no `foreignObject`, and only `data:` or in-document (`#...`)
   references (e.g., images as data URIs); otherwise it is refused.  If the root `<svg>` has no
   font-family, a sans-serif one is added.
   */
  void rasterizeSvg( std::string svg, const std::string &format, int width, int height,
                     const Wt::WColor &background, SpectrumChartImage::ImageCallback callback );

  /** Runs `js` in the browser; it must eventually call the JavaScript function
   `reply(base64, mimeType, width, height, error)` (in scope) exactly once - with empty strings and
   zeros, and an error message, on failure.  An exception thrown synchronously by `js` is reported as
   an error.  `Wt.WT.SvgToImageData(...)` and `Wt.WT.ChartToImageData(...)` are available to it (see
   ClientImageRasterizer.cpp).  For the D3 chart captures.
   */
  void requestClientImage( std::string js, SpectrumChartImage::ImageCallback callback );

  /** Empty if a browser plausibly is connected to the current session; otherwise why not: no browser
   in this build, the session ending, or a desktop shell having marked the session's token dead or no
   longer authorized (`InterSpecApp::clientWindowClosed()`; not every shell does, on closing a
   window).  A browser that went away otherwise is only found out by the request timing out.
   */
  static std::string clientUnavailableReason();

private:
  struct Request
  {
    int id = 0;
    std::string js;
    SpectrumChartImage::ImageCallback callback;
  };//struct Request

  void issueNext();
  void startRequestTimeout();
  void handleReply( int id, std::string base64, std::string mimeType, int width, int height,
                    std::string error );
  void handleTimeout();

  Wt::JSignal<int, std::string, std::string, int, int, std::string> m_reply;

  /** The request timeout (or, while `m_draining`, the grace period). */
  std::unique_ptr<SessionTimer> m_timer;

  /** Starts `m_timer` for a newly issued request, once the event that issued it is done. */
  std::unique_ptr<SessionTimer> m_startTimeoutTimer;

  std::deque<Request> m_queue;

  /** The request the browser is working on (0 if none); while `m_draining`, one that already timed
   out, whose late reply is waited for (up to `sm_stale_grace_ms`) before the next is sent.
   */
  int m_activeId;
  bool m_draining;
  SpectrumChartImage::ImageCallback m_activeCallback;

  int m_nextId;
};//class ClientImageRasterizer

#endif //ClientImageRasterizer_h
