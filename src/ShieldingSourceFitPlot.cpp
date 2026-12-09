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

#include <cmath>
#include <string>
#include <vector>
#include <sstream>

#include "rapidxml/rapidxml.hpp"

#include "3rdparty/date/include/date/date.h"

#include <Wt/Utils.h>
#include <Wt/WColor.h>
#include <Wt/WString.h>
#include <Wt/WApplication.h>
#include <Wt/WJavaScript.h>
#include <Wt/WStringStream.h>
#include <Wt/WCssStyleSheet.h>
#include <Wt/WContainerWidget.h>

#include "InterSpec/InterSpec.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/ShieldSourcePullTrend.h"
#include "InterSpec/ShieldingSourceFitPlot.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/GammaInteractionCalc.h"

#include "3rdparty/inja/inja.hpp"

using namespace Wt;
using namespace std;


ShieldingSourceFitPlot::ShieldingSourceFitPlot()
: WContainerWidget(),
  m_jsgraph( jsRef() + ".chart" ),
  m_xAxisTitle{},
  m_yAxisTitleChi{},
  m_yAxisTitleMult{},
  m_topMargin( 5 ),
  m_rightMargin( 5 ),
  m_bottomMargin( 0 ),
  m_leftMargin( 5 ),
  m_titlePadding( -3 ),
  m_showChi( true ),
  m_clickToToggle( false )
{
  addStyleClass( "ShieldingSourceFitPlot" );
  setOverflow( Overflow::Hidden );

  wApp->useStyleSheet( "InterSpec_resources/ShieldingSourceFitPlot.css" );
    
  // Set default localized titles
  m_xAxisTitle = WString::tr("Energy (keV)");
  m_yAxisTitleChi = WString::tr("x2g-yaxis-title-chi");
  m_yAxisTitleMult = WString::tr("x2g-yaxis-title-mult");

  setCssRules();
  InterSpec *interspec = InterSpec::instance();
  assert( interspec );
  if( interspec )
  {
    interspec->useMessageResourceBundle( "ShieldingSourceDisplay" );
    interspec->colorThemeChanged().connect( this, &ShieldingSourceFitPlot::setCssRules );
  }
    
  wApp->require( "InterSpec_resources/d3.v3.min.js", "d3.v3.js" );
  wApp->require( "InterSpec_resources/ShieldingSourceFitPlot.js" );
}//ShieldingSourceFitPlot constructor


void ShieldingSourceFitPlot::defineJavaScript()
{
  const WString yAxisTitle = m_showChi ? m_yAxisTitleChi : m_yAxisTitleMult;

  string options = "{ "
  "margins: {"
  " top: " + std::to_string(m_topMargin) + ","
  " right: " + std::to_string(m_rightMargin) + ","
  " bottom: " + std::to_string(m_bottomMargin) + ","
  " left: " + std::to_string(m_leftMargin) +
  " }, "
  " titleToAxisPadding: " + std::to_string(m_titlePadding) + ","
  " showChi: " + (m_showChi ? "true" : "false") + ","
  " clickToToggle: " + (m_clickToToggle ? "true" : "false");

  if( !m_xAxisTitle.empty() )
    options += ", xAxisTitle: " + m_xAxisTitle.jsStringLiteral();
  if( !yAxisTitle.empty() )
    options += ", yAxisTitle: " + yAxisTitle.jsStringLiteral();
  options += " }";

  setJavaScriptMember( "chart", "new ShieldingSourceFitPlot(" + jsRef() + ", " + options + ");" );

  // Send all localized strings to JavaScript on first render
  doJavaScript( m_jsgraph + ".setLocalizations( " + localizedStringsJson() + " );" );

  setJavaScriptMember( "resizeObserver",
    "new ResizeObserver(entries => {"
      "for (let entry of entries) {"
        "if( entry.target && (entry.target.id === '" + id() + "') ){"
          // When we "Clear Session", jsRef() will give a null result temporarily, so we'll protect against that
          "const c=" + jsRef() + ";"
          "if(c && c.chart)"
            "c.chart.handleResize();"
        "}"
      "}"
    "});"
  );

  callJavaScriptMember( "resizeObserver.observe", jsRef() );

  // Initialize JSignals for communication from JavaScript to C++
  m_displayModeChangedJS.reset( new JSignal<bool>( this, "displayModeChanged", true ) );
  m_displayModeChangedJS->connect( [this]( bool showChi ){ handleDisplayModeChanged( showChi ); } );

  m_dataPointClickedJS.reset( new JSignal<double>( this, "dataPointClicked", true ) );
  m_dataPointClickedJS->connect( [this]( double peak_mean ){ handleDataPointClicked( peak_mean ); } );

  for( const string &js : m_pendingJs )
    doJavaScript( js );
  m_pendingJs.clear();
  m_pendingJs.shrink_to_fit();
}//void defineJavaScript()


void ShieldingSourceFitPlot::render( Wt::WFlags<Wt::RenderFlag> flags )
{
  const bool renderFull = flags.test( Wt::RenderFlag::Full );

  WContainerWidget::render( flags );

  if( renderFull )
    defineJavaScript();
}


void ShieldingSourceFitPlot::refresh()
{
  WContainerWidget::refresh();

  // Update localized titles
  m_xAxisTitle = WString::tr("Energy (keV)");
  m_yAxisTitleChi = WString::tr("x2g-yaxis-title-chi");
  m_yAxisTitleMult = WString::tr("x2g-yaxis-title-mult");

  if( isRendered() )
    doJavaScript( m_jsgraph + ".setLocalizations( " + localizedStringsJson() + " );" );
}


std::string ShieldingSourceFitPlot::localizedStringsJson()
{
  stringstream json;
  json << "{"
       << "\"xAxisTitle\": " << m_xAxisTitle.jsStringLiteral() << ","
       << "\"yAxisTitleChi\": " << m_yAxisTitleChi.jsStringLiteral() << ","
       << "\"yAxisTitleMult\": " << m_yAxisTitleMult.jsStringLiteral() << ","
       << "\"tooltipChi\": " << WString::tr("x2g-tt-chi-axis").jsStringLiteral() << ","
       << "\"tooltipMult\": " << WString::tr("x2g-tt-scale-axis").jsStringLiteral() << ","
       << "\"ttNumObserved\": " << WString::tr("x2g-tt-num-observed").jsStringLiteral() << ","
       << "\"ttNumExpected\": " << WString::tr("x2g-tt-num-expected").jsStringLiteral() << ","
       << "\"ttNumSigmaOff\": " << WString::tr("x2g-tt-num-sigma-off").jsStringLiteral() << ","
       << "\"ttObsOverExp\": " << WString::tr("x2g-tt-obs-over-exp").jsStringLiteral() << ","
       << "\"ttNumForeground\": " << WString::tr("x2g-tt-num-foreground").jsStringLiteral() << ","
       << "\"ttNumBackground\": " << WString::tr("x2g-tt-num-background").jsStringLiteral() << ","
       << "\"ttSourcesContributing\": " << WString::tr("x2g-tt-sources-contributing").jsStringLiteral() << ","
       << "\"ttCountsAbbrev\": " << WString::tr("x2g-tt-counts-abbrev").jsStringLiteral() << ","
       << "\"ttBrAbbrev\": " << WString::tr("x2g-tt-br-abbrev").jsStringLiteral() << ","
       << "\"ttNotUsed\": " << WString::tr("x2g-tt-not-used").jsStringLiteral() << ","
       << "\"ttClickToUse\": " << WString::tr("x2g-tt-click-to-use").jsStringLiteral() << ","
       << "\"ttClickToRemove\": " << WString::tr("x2g-tt-click-to-remove").jsStringLiteral() << ","
       << "\"devLabel\": " << WString::tr("x2g-dev-label").jsStringLiteral() << ","
       << "\"effCorrNote\": " << WString::tr("x2g-eff-corr-note").jsStringLiteral()
       << "}";
  return json.str();
}


void ShieldingSourceFitPlot::setData( const ShieldingSourceFitCalc::ModelFitResults &results )
{
  std::string jsonData = jsonForData( results );
  sendDataToJavaScript( jsonData );
}


std::string ShieldingSourceFitPlot::jsonForData( const ShieldingSourceFitCalc::ModelFitResults &results )
{
  nlohmann::json json_obj;
  json_obj["data_points"] = nlohmann::json::array();

  const vector<GammaInteractionCalc::PeakResultPlotInfo> *peak_comparisons = results.peak_comparisons.get();
  const vector<GammaInteractionCalc::PeakDetail> *peak_details = results.peak_calc_details.get();

  if( !peak_comparisons || !peak_details )
  {
    return json_obj.dump();
  }

  // Ensure we have matching data
  if( peak_comparisons->size() != peak_details->size() )
  {
    cerr << "ShieldingSourceFitPlot::jsonForData: peak_comparisons and peak_details size mismatch: "
         << peak_comparisons->size() << " vs " << peak_details->size() << endl;
  }

  const size_t npoints = std::min( peak_comparisons->size(), peak_details->size() );

  // nlohmann::json::dump() throws on NaN/Inf, which would abort the whole chart update; a
  //  degenerate fit (e.g. a peak with zero uncertainty) can yield non-finite chi/mult values, so
  //  sanitize every numeric field to a finite number before serializing.
  const auto fin = []( const double v ) -> double { return std::isfinite(v) ? v : 0.0; };

  const auto add_point = [&json_obj, &fin]( const GammaInteractionCalc::PeakResultPlotInfo &comparison,
                                            const GammaInteractionCalc::PeakDetail &detail,
                                            const bool used ){
    nlohmann::json point;
    point["used"] = used;
    point["energy"] = fin( comparison.energy );
    point["peak_mean"] = fin( detail.energy );  //PeakDef::mean(); identifies the peak when clicked
    point["chi"] = fin( comparison.numSigmaOff );
    point["mult"] = fin( comparison.observedOverExpected );
    point["mult_uncert"] = fin( comparison.observedOverExpectedUncert );
    point["color"] = comparison.peakColor.cssText(false);
    point["nuclide"] = detail.assignedNuclide;
    point["numForeground"] = fin( comparison.foregroundCounts );
    point["numForegroundUncert"] = fin( comparison.foregroundUncert );
    point["numObserved"] = fin( comparison.observedCounts );
    point["numObservedUncert"] = fin( comparison.observedUncert );
    point["numExpected"] = fin( comparison.expectedCounts );
    point["numBackground"] = fin( comparison.backgroundCounts );
    point["numBackgroundUncert"] = fin( comparison.backgroundUncert );

    // Add source contributions
    double totalCountsAtSource = 0.0;
    for( const GammaInteractionCalc::PeakDetailSrc &s : detail.m_sources )
      totalCountsAtSource += s.countsAtSource;

    point["sources"] = nlohmann::json::array();
    for( const GammaInteractionCalc::PeakDetailSrc &src : detail.m_sources )
    {
      // Fraction that this source contributes to the peak
      const double fraction = (totalCountsAtSource > 0.0) ? (src.countsAtSource / totalCountsAtSource) : 0.0;

      nlohmann::json source;
      source["nuclide"] = src.nuclide ? src.nuclide->symbol : string("unknown");
      source["fraction"] = fin( fraction );
      source["counts"] = fin( src.modelContribToPeak );
      source["br"] = fin( src.br );
      source["energy"] = fin( src.energy );
      point["sources"].push_back( source );
    }

    json_obj["data_points"].push_back( point );
  };//add_point lambda

  for( size_t i = 0; i < npoints; ++i )
    add_point( (*peak_comparisons)[i], (*peak_details)[i], true );

  // Peaks of the fit nuclides that were not used in the fit; see SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS
  const vector<GammaInteractionCalc::PeakResultPlotInfo> * const unused_comparisons = results.unused_peak_comparisons.get();
  const vector<GammaInteractionCalc::PeakDetail> * const unused_details = results.unused_peak_calc_details.get();
  if( unused_comparisons && unused_details )
  {
    assert( unused_comparisons->size() == unused_details->size() );
    const size_t nunused = std::min( unused_comparisons->size(), unused_details->size() );
    for( size_t i = 0; i < nunused; ++i )
      add_point( (*unused_comparisons)[i], (*unused_details)[i], false );
  }//if( unused_comparisons && unused_details )

  // Add the fitted pull-trend curve(s), when a model was determined.  Sampled curve points
  //  (not coefficients) are sent so the JS stays agnostic to the regressor basis.  These are
  //  only meaningful in Chi mode; the JS draws them only then.
  const ShieldSourcePullTrend::TrendResult * const trend = results.pull_trend.get();
  if( trend && (trend->model != ShieldSourcePullTrend::TrendModel::None) )
  {
    json_obj["trend_lines"] = nlohmann::json::array();
    for( const ShieldSourcePullTrend::NuclideTrend &nt : trend->nuclideTrends )
    {
      if( nt.curve.empty() )
        continue;

      nlohmann::json line;
      line["nuclide"] = nt.nuclide;
      line["color"] = nt.cssColor;
      line["is_quadratic"] = (trend->model == ShieldSourcePullTrend::TrendModel::Quadratic);
      line["points"] = nlohmann::json::array();
      for( const std::pair<double,double> &pt : nt.curve )
      {
        nlohmann::json p;
        p["energy"] = pt.first;
        p["chi"] = pt.second;
        line["points"].push_back( p );
      }
      json_obj["trend_lines"].push_back( line );
    }//for( loop over nuclide trends )

    nlohmann::json stats;
    stats["model"] = (trend->model == ShieldSourcePullTrend::TrendModel::Quadratic) ? "quadratic" : "linear";
    stats["slope_t"] = trend->slopeT;
    stats["curvature_t"] = trend->curvatureT;
    json_obj["trend"] = stats;
  }//if( have a trend model )

  // The average per-peak deviation "<dev>" shown on the chart, single-sourced from the fit chi2 so
  //  it matches the C++ fit-warning value (see `average_peak_deviation`): dev = sqrt(chi2 / N), N =
  //  number of peaks used in the fit.  The JS falls back to computing it from the pulls if this is absent.
  //
  // Only a COMPLETED fit has a chi2 to single-source from; the live-edit chart passes a stack
  //  `ModelFitResults` that never sets one, and must take the JS fallback deliberately rather than
  //  by accident.
  if( (results.successful == ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final)
      && (peak_comparisons->size() > 0) && std::isfinite(results.chi2) && (results.chi2 > 0.0) )
    json_obj["dev"] = std::sqrt( results.chi2 / static_cast<double>(peak_comparisons->size()) );

  // WI-5: In state 3 (Likelihood) the fit shares one small common efficiency adjustment across every
  //  peak, so a nonzero adjustment shifts every residual the same way - the pulls sit coherently
  //  off-zero even when the model fits well.  `efficiency_whitening` is non-empty ONLY when the
  //  correlated band actually entered the fit (Likelihood + a real covariance); it is empty in states
  //  None/ErrorPropagation and on the live-edit stack `ModelFitResults`, which then produces no note.
  //  Report the signed mean of the plotted (marginal) pulls so the chart can annotate that coherent
  //  shift; for a fully-correlated band this mean is the common offset.
  if( !results.efficiency_whitening.empty() && (npoints > 0) )
  {
    double sum_chi = 0.0;
    for( size_t i = 0; i < npoints; ++i )
      sum_chi += fin( (*peak_comparisons)[i].numSigmaOff );
    json_obj["eff_corr_bias_sigma"] = sum_chi / static_cast<double>( npoints );
  }//if( the correlated efficiency band entered the fit )

  return json_obj.dump();
}


void ShieldingSourceFitPlot::sendDataToJavaScript( const std::string &jsonData )
{
  const string js = m_jsgraph + ".setData(" + jsonData + ");";

  if( isRendered() )
    doJavaScript( js );
  else
    m_pendingJs.push_back( js );
}


void ShieldingSourceFitPlot::setShowChi( bool show_chi )
{
  m_showChi = show_chi;

  const string js = m_jsgraph + ".setShowChi(" + (show_chi ? "true" : "false") + ");";

  if( isRendered() )
    doJavaScript( js );
  else
    m_pendingJs.push_back( js );
}


void ShieldingSourceFitPlot::setClickToToggle( const bool enable )
{
  m_clickToToggle = enable;
  if( isRendered() )
    doJavaScript( m_jsgraph + ".setClickToToggle(" + (enable ? "true" : "false") + ");" );
}//void setClickToToggle( const bool enable )


void ShieldingSourceFitPlot::setXAxisTitle( const Wt::WString &title )
{
  m_xAxisTitle = title;
  if( isRendered() )
    doJavaScript( m_jsgraph + ".setXAxisTitle(" + title.jsStringLiteral() + ", true);" );
}


void ShieldingSourceFitPlot::setYAxisTitleChi( const Wt::WString &title )
{
  m_yAxisTitleChi = title;
  if( isRendered() && m_showChi )
    doJavaScript( m_jsgraph + ".setYAxisTitle(" + title.jsStringLiteral() + ", true);" );
}


void ShieldingSourceFitPlot::setYAxisTitleMult( const Wt::WString &title )
{
  m_yAxisTitleMult = title;
  if( isRendered() && !m_showChi )
    doJavaScript( m_jsgraph + ".setYAxisTitle(" + title.jsStringLiteral() + ", true);" );
}


void ShieldingSourceFitPlot::setContentMargins( int top, int right, int bottom, int left )
{
  m_topMargin = top;
  m_rightMargin = right;
  m_bottomMargin = bottom;
  m_leftMargin = left;

  if( isRendered() )
  {
    const string margins = "{"
    " top: " + std::to_string(m_topMargin) + ","
    " right: " + std::to_string(m_rightMargin) + ","
    " bottom: " + std::to_string(m_bottomMargin) + ","
    " left: " + std::to_string(m_leftMargin) +
    " }";
    doJavaScript( m_jsgraph + ".setMargins(" + margins + ");" );
  }//if( isRendered() )
}//void setContentMargins( int top, int right, int bottom, int left )


Wt::Signal<bool> &ShieldingSourceFitPlot::displayModeChanged()
{
  return m_displayModeChanged;
}


Wt::Signal<double> &ShieldingSourceFitPlot::dataPointClicked()
{
  return m_dataPointClicked;
}


void ShieldingSourceFitPlot::setCssRules()
{
  InterSpec *interspec = InterSpec::instance();
  assert( interspec );
  std::shared_ptr<const ColorTheme> theme = interspec ? interspec->getColorTheme() : nullptr;

  assert( theme );
  if( !theme )
    return;

  WCssStyleSheet &style = wApp->styleSheet();

  // Set tooltip styling
  string rulename = "div.ShieldingSourceFitPlotTooltip";
  if( !m_cssRules.count(rulename) )
    m_cssRules[rulename] = style.addRule( "#" + id() + " div.ShieldingSourceFitPlotTooltip",
                                         "position: fixed;"
                                         " padding: 6px;"
                                         " font: 12px sans-serif;"
                                         " background: #ffffcc;"
                                         " border: 0px;"
                                         " border-radius: 8px;"
                                         " pointer-events: none;"
                                         " color: #444422;" );

  // Set y-axis area cursor
  rulename = ".ShieldingSourceFitPlot .yaxisarea - cursor";
  if( !m_cssRules.count(rulename) )
    m_cssRules[rulename] = style.addRule( "#" + id() + " .ShieldingSourceFitPlot .yaxisarea", "cursor: pointer;" );
}//void setCssRules()


void ShieldingSourceFitPlot::handleDisplayModeChanged( bool showChi )
{
  m_displayModeChanged.emit( showChi );
}//void handleDisplayModeChanged( bool showChi )


void ShieldingSourceFitPlot::handleDataPointClicked( double peak_mean )
{
  if( m_clickToToggle )
    m_dataPointClicked.emit( peak_mean );
}//void handleDataPointClicked( double peak_mean )


ShieldingSourceFitPlot::~ShieldingSourceFitPlot()
{
  Wt::WApplication *app = Wt::WApplication::instance();
  if( app )
  {
    WCssStyleSheet &style = app->styleSheet();
    for( const auto &rule : m_cssRules )
      style.removeRule( rule.second );
    m_cssRules.clear();
  }//if( app )
}//~ShieldingSourceFitPlot()
