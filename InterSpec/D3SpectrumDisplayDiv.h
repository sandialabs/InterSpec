#ifndef D3SpectrumDisplayDiv_h
#define D3SpectrumDisplayDiv_h

#include "InterSpec_config.h"

#include <map>
#include <deque>
#include <tuple>
#include <chrono>
#include <memory>
#include <string>
#include <vector>
#include <utility>
#include <optional>
#include <functional>

#include <Wt/WColor.h>
#include <Wt/WEvent.h>
#include <Wt/WSignal.h>
#include <Wt/WContainerWidget.h>
#include <Wt/Core/observing_ptr.hpp>

#include "InterSpec/ReferenceLineInfo.h"
#include "InterSpec/SpectrumChartImage.h"


//Forward declarations
class PeakDef;
class PeakModel;
struct ColorTheme;
class PopupDivMenu;
struct PeakContinuum;
class RefLineDynamic;

namespace Wt
{
  class WCssTextRule;
  class WMemoryResource;
}//namespace Wt

enum class PeakLabelType : int;
enum class FeatureMarkerType : int;
namespace SpecUtils{ class Measurement; }
namespace SpecUtils{ enum class SpectrumType : int; }
namespace D3SpectrumExport{ struct D3SpectrumOptions; }

/**
 ToDo:
 - When new foreground/background/secondary histogram is set, should set
   internal flag, call WWidget::scheduleRender(0), and not load the JS/JSON to
   client until D3SpectrumDisplayDiv::render() is called.  Same thing with
   colors and scale factors.
 - The y-axis range is not propagated from the client to server after many
   operations; this should be fixed.  Also, not sure if x-axis range is always
   propagated.
 - showHistogramIntegralsInLegend() is not implemented client side
 - setTextInMiddleOfChart() is not implemented client side
 - assign unique spectrum ID's in the JSON for each spectrum; convert JS to
   use this info.
 - Upgrade to use v5 of d3.js.
 */


class D3SpectrumDisplayDiv : public Wt::WContainerWidget
{
public:
  D3SpectrumDisplayDiv();
  virtual ~D3SpectrumDisplayDiv();
  
  /** Function called when the locale is changed. */
  virtual void refresh();
  
  /** Returns the JSON object containing the localized strings to use within the chart. */
  std::string localizedStringsJson() const;
  
  //setTextInMiddleOfChart(...): draws some large text over the middle of the
  //  chart - used int the spectrum quizzer for text based questions.
  void setTextInMiddleOfChart( const Wt::WString &s );
  
  //setCompactAxis(): whether to slim down axis for small displays (e.g. on
  //  phone).  Note that effects wont be seen until next time chart is rendered.
  //  You should also adjust padding axis title text appropriately; x-axis
  //  padding of 23px seems to be a reasonable value.
  //Currently only effects x-axis.
  void setCompactAxis( const bool compact );
  bool isAxisCompacted() const;
  
  Wt::Signal<double/*keV*/,double/*counts*/,int/*pageX*/,int/*pageY*/,std::string/*ref-line name*/> &chartClicked();
  Wt::Signal<double/*kev*/,double/*counts*/,int/*pageX*/,int/*pageY*/,std::string/*ref-line name*/> &rightClicked();
  Wt::Signal<double/*keV*/,double/*counts*/,std::string/*ref-line name*/,Wt::WFlags<Wt::KeyboardModifier>> &doubleLeftClick();
  /** Shift-drag to erase peaks; the spectrum is the background or secondary when the user held B or S. */
  Wt::Signal<double/*keV start*/,double/*keV end*/,SpecUtils::SpectrumType> &shiftKeyDragged();
  
  /** When a previously existing ROI gets dragged by its edge, this signal will be emitted as it
   is being dragged, as well as when the mouse is finally let up.
   
   Note that by default #performExistingRoiEdgeDragWork is not hooked up to this signal, which you
   want to do for the primary spectrum display in InterSpec
   
   \sa performExistingRoiEdgeDragWork
   */
  Wt::Signal<double /*new roi lower energy*/,
             double /*new roi upper energy*/,
             double /*new roi px (upper edge minus lower edge)*/,
             double /*original roi lower energy*/,
             std::string /*Spectrum type ROI belongs to {"FOREGROUND","BACKGROUND","SECONDARY"}*/,
             bool /*isFinalRange*/> &existingRoiEdgeDragUpdate();
  
  /** When a ROI is being created by holding the ctrl-key and dragging, this signal is emitted as
   as the user drags, and when the user lets up.
   
   The spectrum to fit peaks in is the background or secondary when the user held B or S.

   Note that by default #performDragCreateRoiWork is not hooked up to the signal, which you want
   to do for the primary spectrum display in InterSpec
   
   \sa performDragCreateRoiWork
   */
  Wt::Signal<double /*lower energy*/,
             double /*upper energy*/,
             int    /*num peaks to force*/,
             bool /*isFinalRange*/,
             double /*window_xpx*/,
             double /*window_ypx*/,
             SpecUtils::SpectrumType> &dragCreateRoiUpdate();
  
  /** Signal emitted when the background or secondary scale-factor is changed. */
  Wt::Signal<double/*new SF*/, double/*old SF*/, SpecUtils::SpectrumType> &yAxisScaled();
  
  /** Signal for when the energy range slider chart is shown. */
  Wt::Signal<bool> &xAxisSliderShown();
  
  /** Signal for when the y-axis type (log vs linear) gets changed.  A value of true indicates log, a value of false is linear. */
  Wt::Signal<bool> &yAxisLogLinChanged();
  
  /** Signal for when the x-axis label is made compact (true) or not (false). */
  Wt::Signal<bool> &xAxisCompactnessChanged();
  
  /** Signal for when the user switches, using the legend's header button, between the legend showing the
   spectrum titles (true; see #setLegendInfo) and the spectrum types ("Foreground", ...; false).
   */
  Wt::Signal<bool> &legendShowsTitlesChanged();
  
  /** Signal for when the user switches, using the legend's header button, to a compact (true) or full (false)
   legend.
   */
  Wt::Signal<bool> &compactLegendChanged();
  
  /** Performs the work for the primary spectrum display in InterSpec that causes the peaks
   in an existing ROI to get re-fit as the user drags the edge.  To get this behavior, you
   need to hook this function up to the #existingRoiEdgeDragUpdate() signal.
   */
  void performExistingRoiEdgeDragWork( double new_lower_energy, double new_upper_energy,
                                      double new_roi_px,
                                      double original_lower_energy,
                                      std::string spectrum_type,
                                      bool isfinal );
  
  /** Does the the work for the primary spectrum display in InterSpec that lets you ctrl-drag
   to define a ROI with peaks in it.  To enable this functionality, you must hook this function
   up to the #dragCreateRoiUpdate() signal.
   
   \sa dragCreateRoiUpdate
   */
  void performDragCreateRoiWork( double lower_energy, double upper_energy,
                                int npeaks, bool isfinal,
                                double window_xpx, double window_ypx,
                                SpecUtils::SpectrumType spec_type );
  
  
  
  
  
  void setPeakModel( std::shared_ptr<PeakModel> model );
  
  void setData( std::shared_ptr<const SpecUtils::Measurement> data_hist, const bool keep_curent_xrange );
  void setSecondData( std::shared_ptr<const SpecUtils::Measurement> hist );
  void setBackground( std::shared_ptr<const SpecUtils::Measurement> background );

  /** Displays an arbitrary number of spectra, one chart line each - the underlying
   SpectrumChartD3 JS accepts any number of spectra; only the foreground/background/secondary
   C++ interface is limited to three.

   This replaces ALL chart data: any spectra previously given via
   setData()/setBackground()/setSecondData() are cleared, and those setters should not be
   mixed with this call.  Intended for dedicated preview charts (e.g., the energy-cal
   "Gain Match" dialog), not the primary spectrum display; peaks are not drawn.

   Set each entrys #D3SpectrumExport::D3SpectrumOptions line_color, title, and
   display_scale_factor as desired; spectrum_type should normally be
   SpecUtils::SpectrumType::Foreground for every entry (the legend and y-range handle any
   number of lines, but background-subtraction logic is bypassed this way).

   The Measurement pointers are retained until the next call.  An empty vector clears the
   chart.

   As with #setData, if you also call #setXAxisRange in the same event loop, pass
   reset_x_domain false.
   */
  void setMultipleSpectra( std::vector<std::pair<std::shared_ptr<const SpecUtils::Measurement>,
                                                 D3SpectrumExport::D3SpectrumOptions>> spectra,
                           const bool reset_x_domain );
  
  void scheduleUpdateForeground();
  void scheduleUpdateBackground();
  void scheduleUpdateSecondData();
  
  /** Sets the legend label for the foreground, background, or secondary spectrum, shown (instead of
   "Foreground", etc.) when #legendShowsTitles, and the lines of the legend entry's hover tooltip.
   
   The values are sent with the spectrum, so call this before (or along with) #setData, #setBackground,
   or #setSecondData to avoid sending the spectrum twice.
   
   \sa SpecMeas::displayLabel
   */
  void setLegendInfo( const SpecUtils::SpectrumType type, const std::string &title,
                      const std::vector<std::string> &tooltip_lines );
  
  /** Sets if the legend shows each spectrum's legend title (see #setLegendInfo), when it has one, instead
   of its type ("Foreground", etc).
   */
  void setLegendShowsTitles( const bool show );
  bool legendShowsTitles() const;
  
  /** Sets if the legend shows one line per spectrum, with live/real time, neutrons, etc shown on hover. */
  void setCompactLegend( const bool compact );
  bool compactLegend() const;


  /** A single stacked-template histogram, drawn as a filled area beneath the spectrum lines.
      Templates are typically expected/simulated components (e.g., background + Ba-133 sim + Co-60 sim);
      they stack bottom-to-top in array order so users can visually compare expected composition to measured data.
   */
  struct TemplateSpec
  {
    std::shared_ptr<const SpecUtils::Measurement> meas;
    std::string title;            //empty => use meas->title()
    Wt::WColor   color;           //fills with this color; defaults to a neutral grey if default()
    double       scaleFactor = 1.0;
  };

  /** Replaces the current set of stacked-template histograms shown beneath the spectrum lines.
      Pass an empty vector to remove all templates.
      Schedules an UpdateTemplates render.  The chart takes templates only through its
      setData(...), so the next render re-pushes the current foreground/background/secondary
      alongside them, and re-sends all three spectra's peaks afterwards (setData replaces them).
   */
  void setTemplates( std::vector<TemplateSpec> templates );
  void clearTemplates();
  void scheduleUpdateTemplates();
  
  
  /** Schedules the peaks to be re-loaded to the client, for the specified spectrum, during the
   next call to #render (which Wt takes care of calling).
   */
  void schedulePeakRedraw( const SpecUtils::SpectrumType spectrum_type );
  
  /** Applies the color theme globally to all D3SpectrumDisplayDiv instances in the current app.
      Should be called once when the color theme changes, typically from InterSpec::applyColorTheme().
      If nullptr, then sets to default colors.

      Uses InterSpecApp::setGlobalD3SpectrumCssRule() to track the global CSS rules per app instance.
   */
  static void applyColorTheme( std::shared_ptr<const ColorTheme> theme );

  /** Updates the default peak color for this specific instance based on the color theme.
      This is needed because peak color is passed in JSON, not via CSS variables.
      Also updates peak label size/rotation and log Y-axis min from theme.
   */
  void updateDefaultPeakColorForColorTheme( std::shared_ptr<const ColorTheme> theme );
  
  void overrideForegroundSpectrumColor( const Wt::WColor &color );
  void overrideBackgroundSpectrumColor( const Wt::WColor &color );
  void overrideSecondarySpectrumColor( const Wt::WColor &color );
  void overrideTextColor( const Wt::WColor &color );
  void overrideAxisLineColor( const Wt::WColor &color );
  void overrideChartMarginColor( const Wt::WColor &color );
  void overrideChartBackgroundColor( const Wt::WColor &color );
  void setDefaultPeakColor( const Wt::WColor &color );
  
  /** Sets the charts font size.
   
   Example values: "8px", "smaller", "12", "10px", "x-small", etc.
   An empty string sets to default chart font size.
   
   Does not cause the chart to be re-rendered.
   */
  void setPeakLabelSize( const std::string &fontSize );
  
  /** Sets the Peak label rotation angle.
   
   A negative value rotates it the direction you probably want.
   A value of 0 is horizontal, a value of -90 is vertical (i.e. up-and-down).  Only tested [0,-90]
   
   Does not cause the chart to be re-rendered.
   */
  void setPeakLabelRotation( const double rotation );

  /** Sets the y-axis minimum value that will be displayed, if using log-y axis, and there is a zero or negative data count.
   
   If a value of 0.0 or is given, an exception will be thrown.
   */
  void setLogYAxisMin( const double ymin );
  
  /** Returns the `m_logYAxisMin` value */
  double logYAxisMin() const;
  
  // These 3 functions retrieve the corresponding info from the model.
  std::shared_ptr<const SpecUtils::Measurement> data()       const;
  std::shared_ptr<const SpecUtils::Measurement> secondData() const;
  std::shared_ptr<const SpecUtils::Measurement> background() const;
  
  float foregroundLiveTime() const;
  float foregroundRealTime() const;
  
  float backgroundLiveTime() const;
  float backgroundRealTime() const;
  
  float secondForegroundLiveTime() const;
  float secondForegroundRealTime() const;
  
  std::shared_ptr<const SpecUtils::Measurement> histUsedForXAxis() const;
  
  //displayScaleFactor():  This is the multiple
  float displayScaleFactor( const SpecUtils::SpectrumType spectrum_type ) const;
  

  //setDisplayScaleFactor(): set the effective live time of 'spectrum_type'
  //  to be 'sf' times the live time of 'spectrum_type'.
  void setDisplayScaleFactor( const float sf,
                             const SpecUtils::SpectrumType spectrum_type );
  
  
  void visibleRange( double &xmin, double &xmax,
                    double &ymin, double &ymax ) const;
  
  /** Sets the x-axis title, overriding whatever is set by the current localization. */
  virtual void setXAxisTitle( const Wt::WString &title );
  
  /** Sets the y-axis title, overriding whatever is set by the current localization.
   
   @param title Y-axis title when there is one channel per bin, defaults to "Counts"
   @param titleMulti Y-axis title when there is more than one channel per bin, where the
          substring {1} will be replaced with number of channels per bin. Default is  "Counts per {1} Channels"
   */
  virtual void setYAxisTitle( const Wt::WString &title, const Wt::WString &titleMulti );
  
  const Wt::WString &xAxisTitle() const;
  const Wt::WString &yAxisTitle() const;

  void setChartTitle( const Wt::WString &title );
  const Wt::WString &chartTitle() const;

  void enableLegend();
  void disableLegend();
  bool legendIsEnabled() const;
  
  Wt::Signal<> &legendEnabled();
  Wt::Signal<> &legendDisabled();
  
  void showHistogramIntegralsInLegend( const bool show );

  
  Wt::Signal<double,double,double,double,bool> &xRangeChanged();
  Wt::Signal<double,double> &rightMouseDragg();
  
  Wt::Signal<double,double> &shiftAltKeyDragged();

  /** Set search energies.  First number is energy, second number is window;
     you can have how ever many pairs you want.  Calling with zero pairs removes
     all things on the chart.
   */
  void setSearchEnergies( const std::vector<std::pair<double,double>> &energy_windows );
  
  bool removeDecorativeHighlightRegion( size_t regionid );
  
  /** How the highlight region is to be drawn. */
  enum class HighlightRegionFill : int
  {
    /** Fills the full y-range of the chart. */
    Full,
    
    /** Fills just the y-range of the chart, below the data. */
    BelowData
  };//enum class HighlightRegionFill

  /** Reference line thickness options. */
  enum class RefLineThickness : int
  {
    Light = 0,   ///< Light Lines: width=0.5, hover=1.0
    Normal = 1,  ///< Normal Lines: width=1.0, hover=2.0 (default)
    Thick = 2,   ///< Thick Lines: width=2.0, hover=3.0
    Thicker = 3  ///< Thicker Lines: width=3.0, hover=5.0
  };//enum class RefLineThickness

  /** Reference line verbosity options for extension lines. */
  enum class RefLineVerbosity : int
  {
    None = 0,       ///< No extension lines shown
    OnHover = 1,    ///< Extension lines shown only on hover
    MajorAlways = 2 ///< Major lines always show extensions, all lines show on hover
  };//enum class RefLineVerbosity
  
  size_t addDecorativeHighlightRegion( const float lowerx,
                                      const float upperx,
                                      const Wt::WColor &color,
                                      const HighlightRegionFill fillType,
                                      const Wt::WString &txt );
  void removeAllDecorativeHighlightRegions();
  
  //For the case of auto-ranging x-axis, the below _may_ return 0 when auto
  //  range is set, but chart hasnt been rendered  (although maybe +-DBL_MAX)
  double xAxisMinimum() const;
  double xAxisMaximum() const;
  
  double chartWidthInPixels() const;
  double chartHeightInPixels() const;
  
  double yAxisMinimum() const;
  double yAxisMaximum() const;
  
  bool yAxisIsLog() const;
  void setYAxisLog( bool log );
  
  void showGridLines( bool show );  //shows horizantal and vertical
  void showVerticalLines( const bool draw );
  void showHorizontalLines( const bool draw );
  bool verticalLinesShowing() const;  // Added by christian (20170425)
  bool horizontalLinesShowing() const;
  
  bool backgroundSubtract() const;
  void setBackgroundSubtract( bool subtract );
  
  void setFeatureMarkerOption( FeatureMarkerType option, bool show );
  void setComptonPeakAngle( int angle );
  int comptonPeakAngle() const;
  
  void showXAxisSliderChart( const bool show );
  bool xAxisSliderChartIsVisible() const;
  
  void showYAxisScalers( const bool show );
  bool yAxisScalersIsVisible() const;
  
  void setXAxisMinimum( const double minimum );
  void setXAxisMaximum( const double maximum );
  
  /** Set the visible energy range.
   
   Note that if you are setting the range in the same Wt event loop as you are calling 
   `setData(data_hist,keep_curent_xrange)`, then you should have
   `keep_curent_xrange = true`, or else the x-range wont have effect, since
   the data isn't set to client until after all JS is sent.
   */
  void setXAxisRange( const double minimum, const double maximum );

  /** Set peak ROI data directly from a JSON string (from PeakDef::peak_json).
   Useful for displaying peaks without a PeakModel, e.g., in visual previews.
   */
  void setRoiData( const std::string &peak_json,
                   const SpecUtils::SpectrumType spectrum_type );

  void setYAxisMinimum( const double minimum );
  void setYAxisMaximum( const double maximum );
  
  /** Set the y-axis range.
   
   Returns the actual set y-range, and if this is different than the requested range, a message as to why it couldnt be set
   (e.x., a value less than or equal to 0 was requested for a log axis).
   */
  std::tuple<double,double,Wt::WString> setYAxisRange( double minimum, double maximum );
    
  void setShowPeakLabel( PeakLabelType peakLabel, bool show );
  bool showingPeakLabel( PeakLabelType peakLabel ) const;
    
  void setReferncePhotoPeakLines( const ReferenceLineInfo &nuc );
  void persistCurrentReferncePhotoPeakLines();
  void clearAllReferncePhotoPeakLines();
  
  //setShowRefLineInfoForMouseOver(): set wether or not the text information
  //  should be shown for the line that the mouse is currently over.  Default is
  //  to show the information.
  void setShowRefLineInfoForMouseOver( const bool show );

  /** Sets the width of reference lines. Default is 1 for normal width, 2 for hover width. */
  void setRefLineWidths( const double width, const double hoverWidth );

  /** Sets reference line thickness from RefLineThickness enum. */
  void setRefLineThickness( const RefLineThickness thickness );

  /** Gets the line widths for a given RefLineThickness enum value. */
  static std::pair<double,double> getRefLineWidths( const RefLineThickness thickness );

  /** Callback for RefLineThickness preference changes (takes int parameter). */
  void handleRefLineThicknessPreferenceChangeCallback( int thickness );

  /** Sets reference line verbosity from RefLineVerbosity enum. */
  void setRefLineVerbosity( const RefLineVerbosity verbosity );

  /** Callback for RefLineVerbosity preference changes (takes int parameter). */
  void handleRefLineVerbosityPreferenceChangeCallback( int verbosity );
    
  /** To avoid duplicate calculations of dynamic reference lines, the `RefLineDynamic` class will notify this class
   that it has updates, by calling the `scheduleRenderDynamicRefLine()` function; this will also trigger a render
   update for this class.  Then in the render function for this class, it will call back into RefLineDynamic, to have it do the
   calculations and give the results to this class (see #m_dynamicRefLines and #m_dynamicRefLinesJsFwhmFcn), to then be
   sent to the client.
   */
  void setDynamicRefLineController( RefLineDynamic *dynamic );
  
  /** Marks it so this class will call the  `RefLineDynamic` instance to give this class the updated lines, on the next render cycle,
   and mark that this instance needs to be rendered.
   */
  void scheduleRenderDynamicRefLine();
  
  /** Set the reference lines that update as you move the mouse.
   
   @param ref_lines The ReferenceLines for a source, as well as a thier relative weights.
   The higher the weight, the more likely
   @param js_fwhm_fcnt The JavaScript function that gives the FWHM as a function of energy.  Ex "function(e){ return 20 + 3*sqrt(e); }*"
   
   If this widget is rendered, then lines are also put to `doJavaScript(...)` immediately during this call; if not rendered, then will wait until
   the render cycle to do this.
   */
  void setDynamicRefernceLines( std::vector<std::pair<double,ReferenceLineInfo>> &&ref_lines,
                               std::string &&js_fwhm_fcnt );
  
  /** Highlights a peak, at the specified energy, as if you had moused over it.
   
   Energy must match the peak mean to to places past the decimal; otherwise no action is taken.
   */
  void highlightPeakAtEnergy( const double energy );
  
  void updateRoiBeingDragged( const std::vector<std::shared_ptr<const PeakDef> > &roiBeingDragged );
  
  
  /** Executes appropriate javascript to generate and download a PNG or SVG based on
   the currently showing spectrum.  PNG or SVG generation is done client side.
   */
  void saveChartToImg( const std::string &name, const bool asPng );

  /** Captures the chart as an image, in the browser (through `ClientImageRasterizer`, which bounds
   the wait, queues captures one at a time, and fails them right away if there is no browser).

   @param format Image format: "png", "jpeg", or "svg"
   @param maxLongestSide Maximum size of longest side in pixels (0 = no resize; images are always
                         capped at ClientImageRasterizer::sm_max_side_px / sm_max_pixels)
   @param energyRange If set, zoom to {min_keV, max_keV} before capture; nullopt = use current view.
                      Original range is restored after capture.
   @param yAxisLog If set, force log (true) or linear (false) y-axis; nullopt = no change.
                   Original scale is restored after capture.
   @param backgroundSubtract If set, force background-subtract on (true) or off (false) before
                   capture; nullopt = no change.  Only has visible effect if a background spectrum
                   is loaded.  Original state is restored after capture.
   @param callback Called exactly once, on the session thread (possibly before this returns), with
                   the image or why there is none.
   */
  void captureChartImage( const std::string &format, int maxLongestSide,
                          std::optional<std::pair<double,double>> energyRange,
                          std::optional<bool> yAxisLog,
                          std::optional<bool> backgroundSubtract,
                          SpectrumChartImage::ImageCallback callback );

  void setThumbnailMode();
protected:

  //updates the data JSON for the D3 spectrum on the JS side
  void renderForegroundToClient();
  void renderMultiSpectraToClient();
  void renderBackgroundToClient();
  void renderSecondDataToClient();
  void renderTemplatesToClient();
  
  
  void defineJavaScript();
  
  void initUserTools();
  
  /** In order to change some chart colors after intial load, we have to use
      WCssTextRule's, which dont seem to overide the text css files loaded, and
      using our own WCssStyleSheet (instead of WApplications) didnt seem to work
      out super easily on first try...
   */
  void initChangeableCssRules();
  
  void doBackgroundLiveTimeNormalization();
  void doSecondaryLiveTimeNormalization();
  
  /** Sets the highlight regions to client - currently unimplemented. */
  void setHighlightRegionsToClient();
  
  void setReferenceLinesToClient();

protected:
  /** Helper function to set peaks for secondary or background spectra to client. */
  void setPeaksToClient( const SpecUtils::SpectrumType spectrum_type );
  
  void setDynamicRefLinesToClient();
  
  /** Sets the legend title and tooltip lines (see #setLegendInfo) of `type` into `opts`. */
  void applyLegendInfo( D3SpectrumExport::D3SpectrumOptions &opts, const SpecUtils::SpectrumType type ) const;
  
  virtual void render( Wt::WFlags<Wt::RenderFlag> flags );
  
  /** Flags */
  enum D3RenderActions
  {
    UpdateForegroundPeaks = 0x0001,
    
    UpdateForegroundSpectrum = 0x0002,
    UpdateBackgroundSpectrum = 0x0004,
    UpdateSecondarySpectrum = 0x0008,
    
    ResetXDomain = 0x0010,
    
    UpdateHighlightRegions = 0x0020,
    
    UpdateRefLines = 0x0040,
    
    UpdateDynamicRefLines = 0x80,

    UpdateBackgroundPeaks = 0x0100,
    UpdateSecondaryPeaks  = 0x0200,

    UpdateMultiSpectra = 0x0400,

    /** Push the current m_templates vector to the JS chart.  Templates can only be delivered
     through the chart's setData(...), so this re-pushes the spectra alongside them - see
     `renderTemplatesToClient()`.
     */
    UpdateTemplates = 0x0800,
    //ToDo: maybe add a few other things to this mechanism.
  };//enum D3RenderActions
  
  Wt::WFlags<D3RenderActions> m_renderFlags;

  /** The peak model this chart displays.  Co-owned (shared_ptr) so the model cannot dangle while the
   chart still references it - see `PeakModel::create()`. */
  std::shared_ptr<PeakModel> m_peakModel;
  
  std::shared_ptr<const SpecUtils::Measurement> m_foreground;
  std::shared_ptr<const SpecUtils::Measurement> m_secondary;
  std::shared_ptr<const SpecUtils::Measurement> m_background;
  float m_secondaryScale;
  float m_backgroundScale;

  /** Spectra set via #setMultipleSpectra; empty unless that (preview-chart) mode is used. */
  std::vector<std::pair<std::shared_ptr<const SpecUtils::Measurement>,
                        D3SpectrumExport::D3SpectrumOptions>> m_multiSpectra;

  /** Stacked-template histograms drawn as filled areas under the spectrum lines.  Empty when none set. */
  std::vector<TemplateSpec> m_templates;
  
  /** Compact axis applies only when the xAxis slider chart is not showing. */
  bool m_compactAxis;
  bool m_legendEnabled;
  bool m_yAxisIsLog;
  bool m_backgroundSubtract;
  
  bool m_showVerticalLines;
  bool m_showHorizontalLines;
  bool m_showHistogramIntegralsInLegend;  //Not currently used/implemented
  
  bool m_showXAxisSliderChart;
  bool m_compactXAxisWithSliderChart;
  bool m_showYAxisScalers;
  
  bool m_legendShowsTitles;
  bool m_compactLegend;
  
  /** The legend label and tooltip lines of the foreground, secondary, and background; see #setLegendInfo. */
  struct LegendInfo
  {
    std::string title;
    std::vector<std::string> tooltip_lines;
  };//struct LegendInfo
  
  LegendInfo m_foregroundLegendInfo, m_secondaryLegendInfo, m_backgroundLegendInfo;
  
  std::vector<std::pair<double,double> > m_searchEnergies;
  
  //HighlightRegion is what is used to overlay a color on the chart.
  //  The "Energy Range Sum" tool uses them, as well as the "Nuclide Search"
  //  tool.
  //  These regions are added and removed by addDecorativeHighlightRegion(...), and
  //  removeDecorativeHighlightRegion(...).  When a region is added, a
  //  unique ID is returned, so that region can be removed, without
  //  effecting other decorative regions.
  struct HighlightRegion
  {
    float lowerx, upperx;
    size_t hash;
    Wt::WColor color;
    
    HighlightRegionFill fill_type;
    Wt::WString display_txt;
  };//HighlightRegion
  
  std::vector<HighlightRegion> m_highlights;
  
  std::map<PeakLabelType,bool> m_peakLabelsToShow;
  
  Wt::WString m_xAxisTitle;
  Wt::WString m_yAxisTitle;
  Wt::WString m_yAxisTitleMulti;
  Wt::WString m_chartTitle;
  
  // JSignals
  //for all the bellow, the doubles are all the <x,y> coordinated of the action
  //  where x is in energy, and y is in counts.
  std::unique_ptr<Wt::JSignal<double, double, std::string /*spectrum type*/> > m_shiftKeyDraggJS;
  std::unique_ptr<Wt::JSignal<double, double> > m_shiftAltKeyDraggJS;
  std::unique_ptr<Wt::JSignal<double, double> > m_rightMouseDraggJS;
  /** The rel-line name std::string below is the ReferenceLine (including for dynamic ref lines) cooresponding to what the mouse is over at click time.
   It will be empty if no line was actively showing its info, or else it will be the line cooresponding to the JS `SpectrumChartD3.mousedOverRefLine` variable.
   
   The name of the reference lines (e.g., "U238", "H(n,g)") _may_ be followed by a semicolon, then information about the specific line.
   E.x. "Th232;S.E. of 2614.5 keV"
   
   The `unsigned int` is modifier keys pressed
   */
  std::unique_ptr<Wt::JSignal<double, double, std::string, unsigned int> > m_doubleLeftClickJS;
  std::unique_ptr<Wt::JSignal<double,double,double/*pageX*/,double/*pageY*/,std::string /*ref-line name*/> > m_leftClickJS;
  std::unique_ptr<Wt::JSignal<double,double,double/*pageX*/,double/*pageY*/,std::string /*ref-line name*/> > m_rightClickJS;
  /** Currently including chart area in pixels in xRange changed from JS; this
      size in pixels is only approximate, since chart may not have been totally layed out
      and rendered when this signal was emmitted.
   ToDo: Should create dedicated signals for chart size in pixel, and also Y-range.
   */
  std::unique_ptr<Wt::JSignal<double,double,double,double,bool> > m_xRangeChangedJS;
  std::unique_ptr<Wt::JSignal<double,double,double,double,std::string,bool> > m_existingRoiEdgeDragJS;
  std::unique_ptr<Wt::JSignal<double,double,int,bool,double,double,std::string /*spectrum type*/> > m_dragCreateRoiJS;
  std::unique_ptr<Wt::JSignal<double,std::string> > m_yAxisDraggedJS;
  
  std::unique_ptr<Wt::JSignal<> > m_legendClosedJS;
  
  std::unique_ptr<Wt::JSignal<bool> > m_sliderDisplayed;
  std::unique_ptr<Wt::JSignal<bool> > m_legendTitleModeChangedJS;
  std::unique_ptr<Wt::JSignal<bool> > m_legendCompactChangedJS;
  std::unique_ptr<Wt::JSignal<std::string> > m_yAxisTypeChanged;
  Wt::WMemoryResource *m_downloadResource;

  /** Handles downloading an image captured by captureChartImage, for saveChartToImg. */
  void handleChartImageForDownload( const std::string &filename, SpectrumChartImage::ImageResult image );

  // Wt Signals
  //for all the bellow, the doubles are all the <x,y> coordinated of the action
  //  where x is in energy, and y is in counts.
  Wt::Signal<> m_legendEnabledSignal;
  Wt::Signal<> m_legendDisabledSignal;
  Wt::Signal<double/*xlow*/,double/*xhigh*/,double/*old low*/,double/*old high*/,bool /*user interaction*/> m_xRangeChanged;
  Wt::Signal<double,double,SpecUtils::SpectrumType> m_shiftKeyDragg;
  Wt::Signal<double,double> m_shiftAltKeyDragg;
  Wt::Signal<double,double> m_rightMouseDragg;
  Wt::Signal<double,double,int/*pageX*/,int/*pageY*/,std::string /*ref-line name*/> m_leftClick;
  Wt::Signal<double,double,std::string /*ref-line name*/,Wt::WFlags<Wt::KeyboardModifier>> m_doubleLeftClick;
  Wt::Signal<double,double,int/*pageX*/,int/*pageY*/,std::string /*ref-line name*/> m_rightClick;
  
  Wt::Signal<double /*new roi lower energy*/,
             double /*new roi upper energy*/,
             double /*new roi width in px (upper px minus lower px) */,
             double /*original roi lower energy*/,
             std::string /* spectrum type - maye change to ID in the future */,
             bool /*isFinalRange*/> m_existingRoiEdgeDrag;
  
  Wt::Signal<double /*lower energy*/,
             double /*upper energy*/,
             int /*force n peaks*/,
             bool /*isFinalRange*/,
             double /*window_xpx*/,
             double /*window_ypx*/,
             SpecUtils::SpectrumType> m_dragCreateRoi;
  
  Wt::Signal<double /*new SF*/, double /*prev SF*/,SpecUtils::SpectrumType> m_yAxisScaled;
  
  Wt::Signal<bool> m_xAxisSliderShown;
  Wt::Signal<bool> m_yAxisLogLinChanged;
  Wt::Signal<bool> m_xAxisCompactnessChanged;
  Wt::Signal<bool> m_legendShowsTitlesChanged;
  Wt::Signal<bool> m_compactLegendChanged;
  
  
  // Signal Callbacks
  void chartShiftKeyDragCallback( double x0, double x1, const std::string &spectrum_type );
  void chartShiftAltKeyDragCallback( double x0, double x1 );
  void chartRightMouseDragCallback( double x0, double x1 );
  void chartLeftClickCallback( double x, double y, double pageX, double pageY, const std::string &ref_line_name );
  void chartDoubleLeftClickCallback( double x, double y, const std::string &ref_line_name, unsigned int modifiers );
  void chartRightClickCallback( double x, double y, double pageX, double pageY, const std::string &ref_line_name );
  
  void existingRoiEdgeDragCallback( double new_lower_energy, double new_upper_energy,
                                   double new_roi_px,
                                   double original_lower_energy,
                                   const std::string &spectrum_type,
                                   bool isfinal );
  
  void dragCreateRoiCallback( double lower_energy, double upper_energy,
                                int npeaks, bool isfinal,
                                double window_xpx, double window_ypx,
                                SpecUtils::SpectrumType spec_type );
  
  /** Uses the result of a fit started by #performDragCreateRoiWork: shows the peaks, or if `isfinal`, adds the
   peaks last shown to the #PeakModel, and offers other numbers of peaks.  Does nothing if `fit_data` is not displayed
   any more.
   
   @param fit_peaks The peaks fit; empty if the fit failed.
   @param num_peaks_fit_for The number of peaks asked for in the fit.
   */
  void useDragCreateRoiFit( std::vector<std::shared_ptr<PeakDef>> fit_peaks,
                            const size_t num_peaks_fit_for,
                            const std::shared_ptr<const SpecUtils::Measurement> &fit_data,
                            const double lower_energy, const double upper_energy,
                            const bool isfinal,
                            const double window_xpx, const double window_ypx,
                            const SpecUtils::SpectrumType spec_type );
  
  void yAxisScaled( const double scale, const std::string &spectrum );
  
  //chartXRangeChangedCallback(...): rebins the displayed data, and sets the
  //  y-axis to be auto-range
  void chartXRangeChangedCallback( double x, double y, double chart_width_px, double chart_height_px,
                                   bool user_action );
  
  /** Called when user shows or closes the slider chart, by using the SVG buttons */
  void sliderChartDisplayedCallback( const bool madeVisisble );
  
  /** Called when the user double-clicks on y-axis title, which toggles between linear and log y-axis */
  void yAxisTypeChangedCallback( const std::string &type );
  
  /** The javascript variable name used to refer to the SpecrtumChartD3 object.
      Currently is `jsRef() + ".chart"`.
   */
  const std::string m_jsgraph;
  
  std::size_t m_num_render_calls;
  
  // X-axis and Y-axis values
  double m_xAxisMinimum;
  double m_xAxisMaximum;
  double m_yAxisMinimum;
  double m_yAxisMaximum;
  
  /** The width of the plotting area. */
  double m_chartWidthPx;
  double m_chartHeightPx;
  
  ReferenceLineInfo m_referencePhotoPeakLines;
  std::vector<ReferenceLineInfo> m_persistedPhotoPeakLines;

  bool m_showRefLineInfoForMouseOver;
  double m_refLineWidth;
  double m_refLineWidthHover;
  
  RefLineVerbosity m_refLineVerbosity;
  
  RefLineDynamic *m_dynamic;
  std::vector<std::pair<double,ReferenceLineInfo>> m_dynamicRefLines;
  std::string m_dynamicRefLinesJsFwhmFcn;
  
  /** Indexed by `FeatureMarkerType`; sized here without including InterSpec.h, where it is defined,
   with a static_assert in the .cpp checking the size is `FeatureMarkerType::NumFeatureMarkers`.
   */
  bool m_showFeatureMarker[4];
  
  /** Current compton angle used - note there is a bug in the WSpinBox inside
     WMenu (at least in Wt 3.3.4) so this value is likely not valid, and instead
     a JS only mehtod is used for setting this value client-side.
   */
  int m_comptonPeakAngle;
  
  // Member variables for instance-specific color overrides
  // When default (isDefault() == true), the global CSS variable from the theme is used
  Wt::WColor m_foregroundLineColorOverride;
  Wt::WColor m_backgroundLineColorOverride;
  Wt::WColor m_secondaryLineColorOverride;
  Wt::WColor m_textColorOverride;
  Wt::WColor m_axisColorOverride;
  Wt::WColor m_chartMarginColorOverride;
  Wt::WColor m_chartBackgroundColorOverride;

  // Default peak color - used directly in JSON, not via CSS
  Wt::WColor m_defaultPeakColor;
  
  std::string m_peakLabelFontSize;
  double m_peakLabelRotationDegrees;
  double m_logYAxisMin;

  /** Holds the CSS rules this instance of the class has created.

   However, most of the rules set are like `":root", "--d3spec-grid-major-color: #b3b3b3;"`,
   which actually apply to all instances of this class - so should instead be applied globally, not in a per-instance fashion.
   */
  std::map<std::string,Wt::WCssTextRule *> m_cssRules;
  
  /** JS calls requested before the widget has been rendered, so wouldnt have
     ended up doing anything are saved here, and then executed once the widget
     is rendered.
     Note that not all calls to the D3 chart before Wt's rendering need to go
     here as they will be options set to the D3 chart during first rendering.
   */
  std::vector<std::string> m_pendingJs;

  /** Pending ROI data from setRoiData() to be applied after foreground is rendered.
   Map from spectrum type name ("FOREGROUND", etc.) to peak JSON string.
   */
  std::map<std::string, std::string> m_pendingRoiJson;

  /** Some variables to track when users drag the ROI edge. */
  std::chrono::steady_clock::time_point m_last_drag_time;
  std::shared_ptr<const PeakContinuum> m_continuum_being_drug;
  std::vector<std::shared_ptr<const PeakDef>> m_last_being_drug_peaks;
  
  /** A variable to track when users are CNTRL/ALT-dragging to ad aROI - these peaks are the ones currently
   being shown to the user.
   
   Will be cleared when `performDragCreateRoiWork(...)` is called with `isfinal == true`, but if the
   user hits escape to cancel the operation, no call will be made, so this variable wont be cleared.
   */
  std::vector<std::shared_ptr<const PeakDef>> m_last_being_added_peaks;

  /** The spectrum `m_last_being_added_peaks` were fit in. */
  SpecUtils::SpectrumType m_last_being_added_type;
  std::weak_ptr<const SpecUtils::Measurement> m_last_being_added_data;

  /** The "Peaks To Keep In ROI:" menu put up by `dragCreateRoiCallback()`, so the next one can drop
   it.  Its normal teardown is its own `aboutToHide()`, but that signal does not always fire (see the
   creation site), which would otherwise leak one menu per drag-created ROI, forever.
   */
  Wt::Core::observing_ptr<PopupDivMenu> m_roiPeakCountMenu;

#if( INCLUDE_ANALYSIS_TEST_SUITE )
  friend class SpectrumViewerTester;
#endif
};//class SpectrumDisplayDiv


#endif
