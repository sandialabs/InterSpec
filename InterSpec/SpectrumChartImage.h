#ifndef SpectrumChartImage_h
#define SpectrumChartImage_h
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

#include <set>
#include <deque>
#include <memory>
#include <string>
#include <vector>
#include <utility>
#include <optional>
#include <functional>

#include <Wt/WColor.h>

// Forward declarations
class PeakDef;
class SpecMeas;
struct ColorTheme;
struct ReferenceLineInfo;

namespace SpecUtils
{
  class Measurement;
}

namespace Wt
{
  class WFont;
  class WString;
  class WPainter;
  class WPaintDevice;
}


/** Draws spectrum and time-history charts with `Wt::WPainter`, onto any `Wt::WPaintDevice`, with no
 browser or `WApplication` needed: for the macOS Quick Look extension (CoreGraphics), and for chart
 images made on the server (see `InterSpec::renderPaintedImage(...)`).

 Turning a painter into PNG/JPEG: a "raster renderer" (`setDefaultRasterRenderer()`) does it
 synchronously where the build has one (CMake `INTERSPEC_RASTER_BACKEND`: CoreGraphics on Apple,
 Direct2D `WRasterImage` on Windows, plutovg in the stdio MCP server); elsewhere the painter is drawn
 to SVG, and the connected browser rasterizes it (`ClientImageRasterizer`).

 Rules for painters, so they look right through every backend:
 - Text widths: use `textWidth(...)`.  It measures with the device when the device can, and
   otherwise (`WSvgImage`, whose text the browser later draws with its own fonts) returns a slightly
   generous estimate; so leave a few pixels of slack beside right-aligned or clipped labels, and
   compare layouts using SVG output, which is the same for every backend.
 - Fonts: give an explicit generic family (e.g. `Wt::FontFamily::SansSerif`) - an SVG with no
   font-family is drawn in the browser's default font, usually a serif one.  (The browser path adds a
   sans-serif default to the root `<svg>` as a backstop.)
 - Colors: pass those from users or files through `ColorTheme::forPainting(...)`, as Wt's `WRasterImage`
   draws a color given by name (e.g., "yellow", or "transparent"), or as "hsl(...)", black.
 - Images drawn into a painter must be data URIs, not files or URLs, to survive the browser path, and
   nothing may use `foreignObject` (Safari would refuse to rasterize it).
 - Use one `WPainter` per device (or at least no clipping in any but the last): Wt's Direct2D
   `WRasterImage` mishandles a clip left from an earlier painter on the same device.
 */
namespace SpectrumChartImage
{
  /** What to draw for a spectrum chart. */
  struct SpectrumOptions
  {
    std::shared_ptr<const SpecUtils::Measurement> foreground;
    std::shared_ptr<const SpecUtils::Measurement> background;
    std::shared_ptr<const SpecUtils::Measurement> secondary;

    /** Factors the background and secondary spectra are multiplied by when drawn (e.g.,
     `InterSpec::displayScaleFactor(...)`); if not positive, the ratio of live times to the foreground.
     */
    double background_scale = -1.0;
    double secondary_scale = -1.0;

    /** Peaks of the foreground. */
    std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks;

    /** Reference lines to draw; the first is drawn as the currently showing one. */
    std::vector<std::shared_ptr<const ReferenceLineInfo>> reference_lines;

    /** The energy range shown, in keV; the whole spectrum if not set. */
    std::optional<std::pair<double,double>> energy_range;

    bool log_y = true;

    /** Draw the foreground minus the scaled background. */
    bool background_subtract = false;

    /** Title drawn above the chart, if not empty (and the image is wide enough). */
    std::string title;

    /** If true, the legend labels each spectrum by its legend title below (if not empty), without its
     counts, as the GUI does with `D3SpectrumDisplayDiv::legendShowsTitles()`; see
     `SpectrumChart::setLegendTitles(...)`.
     */
    bool legend_shows_titles = false;
    std::string foreground_legend_title, background_legend_title, secondary_legend_title;

    /** One line per spectrum in the legend, as `D3SpectrumDisplayDiv::compactLegend()`. */
    bool compact_legend = false;

    /** For small thumbnails: axis lines without labels, a thin spectrum line, and (if
     `logo_path` is not empty) the logo in the upper right.
     */
    bool thumbnail = false;
    std::string logo_path;

    /** Colors; InterSpec's defaults if null. */
    std::shared_ptr<const ColorTheme> theme;
  };//struct SpectrumOptions

  /** Paints a spectrum chart filling `device`.  Returns false if there is no foreground. */
  bool paintSpectrum( Wt::WPaintDevice &device, const SpectrumOptions &options );


  /** What to draw for a time-history (gross count rate versus time) chart. */
  struct TimeSeriesOptions
  {
    std::shared_ptr<const SpecMeas> meas;

    /** Detectors to sum; all of them if empty. */
    std::vector<std::string> detectors;

    /** Sample numbers to highlight, as the foreground, background, and secondary spectra. */
    std::set<int> foreground_samples;
    std::set<int> background_samples;
    std::set<int> secondary_samples;

    /** If true, highlights the occupied samples as foreground, instead of `foreground_samples`. */
    bool highlight_occupied = false;

    std::shared_ptr<const ColorTheme> theme;
  };//struct TimeSeriesOptions

  /** Paints a time-history chart filling `device`.  Returns false if there are fewer than two
   samples.
   */
  bool paintTimeSeries( Wt::WPaintDevice &device, const TimeSeriesOptions &options );


  /** An encoded image, or why there is none, as given to an `ImageCallback`. */
  struct ImageResult
  {
    /** The encoded image, base64 (no "data:" prefix); empty on failure. */
    std::string base64;

    /** E.g. "image/png"; empty on failure. */
    std::string mime_type;

    int width = 0;
    int height = 0;

    /** Why there is no image (shown to users and LLMs); empty on success. */
    std::string error;

    bool ok() const { return !base64.empty() && (width > 0) && (height > 0); }
  };//struct ImageResult

  /** Called once with an image made asynchronously (e.g., in the browser). */
  using ImageCallback = std::function<void( ImageResult )>;


  /** Renders `paint` (which paints onto the device it is given, of the given size) onto a
   `background`-filled image, and returns it encoded as `format` ("png" or "jpeg").
   Must be safe to call from any thread, as sessions render on their own threads.  (Direct2D's
   `WRasterImage` initializes COM multithreaded, so must not be used on a UI thread, e.g. wxWidgets'
   or a WebView2 callback's; Wt's session threads are fine.)
   */
  using RasterRenderer = std::function<std::string( int width, int height, const std::string &format,
                                                    const Wt::WColor &background,
                                                    const std::function<void( Wt::WPaintDevice & )> &paint )>;

  void setRasterRenderer( RasterRenderer renderer );

  /** Sets the `RasterRenderer` of this build's `INTERSPEC_RASTER_BACKEND`: CoreGraphics or Direct2D
   (Native), or plutovg; with the Browser backend, there is none.  Called once at startup (by
   `InterSpecServer` and the stdio MCP server).
   */
  void setDefaultRasterRenderer();

  /** If a `RasterRenderer` has been set. */
  bool canRenderRaster();

  /** Renders `paint` to an image of `format`: "svg" (with `Wt::WSvgImage`; `background` is not drawn),
   or "png"/"jpeg" (with the `RasterRenderer`; a default `WColor` background is white).  Returns the
   encoded image.
   @throws std::exception if the format can not be rendered.
   */
  std::string renderImage( int width, int height, const std::string &format,
                           const std::function<void( Wt::WPaintDevice & )> &paint,
                           const Wt::WColor &background = Wt::WColor( 255, 255, 255 ) );


  /** The width, in pixels, of `text` drawn with the painter's current font: measured by the paint
   device if it can measure text that it also draws itself, or else `estimatedTextWidth(...)`.
   */
  double textWidth( Wt::WPainter &painter, const Wt::WString &text );

  /** As above, for `text` drawn with `font`. */
  double textWidth( Wt::WPainter &painter, const Wt::WString &text, const Wt::WFont &font );

  /** A slightly generous estimate of the width of `text` in a font `font_px` pixels tall, for when it
   can not be measured: 0.65 em per character (digits are 0.56 em in Helvetica/Arial, 0.64 em in
   DejaVu Sans, a common Linux sans-serif).
   */
  double estimatedTextWidth( const Wt::WString &text, double font_px );
}//namespace SpectrumChartImage

#endif //SpectrumChartImage_h
