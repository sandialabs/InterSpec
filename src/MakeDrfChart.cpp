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
#include <memory>
#include <string>
#include <vector>
#include <cstdio>
#include <limits>
#include <algorithm>

#include <Wt/WFont.h>
#include <Wt/WRectF.h>
#include <Wt/WPointF.h>
#include <Wt/WPainter.h>
#include <Wt/Chart/WAxis.h>
#include <Wt/WApplication.h>
#include <Wt/WPaintDevice.h>
#include <Wt/WPainterPath.h>
#include <Wt/cpp17/any.hpp>
#include <Wt/Chart/WCartesianChart.h>
#include <Wt/WStandardItemModel.h>
#include <Wt/Chart/WAbstractChartModel.h>
#include <Wt/Chart/WStandardChartProxyModel.h>

#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/ColorTheme.h"
#include "InterSpec/MakeDrfChart.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/SpectrumChartImage.h"
#include "InterSpec/DetectorPeakResponse.h"

using namespace std;
using namespace Wt;

namespace
{
  const int sm_energy_col = 0;
  const int sm_data_eff_col = 1;
  const int sm_data_fwhm_col = 2;
  const int sm_equation_eff_col = 3;
  const int sm_equation_fwhm_col = 4;
  const int sm_equation_eff_neg_uncert_col = 5; //Currently set data for this, but not displaying pending validation of values
  const int sm_equation_eff_pos_uncert_col = 6; //Currently set data for this, but not displaying pending validation of values
  
  const int sm_num_model_cols = 7;
  /** The first `sm_num_eqn_energy_rows` rows in the model will all be points
   to chart the effificency and FWHM equations.  After that there will be
   MakeDrfChart::m_datapoints.size() more rows to represent the actual data
   points.
   */
  const int sm_num_eqn_energy_rows = 125; //ToDo: customize this based on chart size...


  /** An x-axis whose tick labels can be read back after a paint, so the residual strip can put
   the energy labels under itself, at the very ticks the chart drew. */
  class TickReadableAxis : public Wt::Chart::WAxis
  {
  public:
    struct Tick
    {
      double value;
      bool major;
      WString label;
    };//struct Tick

    /** The ticks of the last paint. */
    std::vector<Tick> ticks() const
    {
      std::vector<TickLabel> labels;
      getLabelTicks( labels, 0, Wt::Chart::AxisConfig() );

      std::vector<Tick> answer;
      for( const TickLabel &t : labels )
        answer.push_back( Tick{ t.u, (t.tickLength == Wt::Chart::TickLength::Long), t.label } );
      return answer;
    }
  };//class TickReadableAxis


  /** Gap, in pixels, between the plot area and the residual strip under it. */
  const double ns_strip_gap = 8.0;

  /** Room, in pixels, under the plot (or the strip) for the energy tick labels. */
  const double ns_x_label_room = 25.0;

  /** Height, in pixels, of the lane at the edge of a panel that off-scale points are drawn in. */
  const double ns_lane_px = 11.0;

  /** Font size, in pixels, of the residual strip's labels and of the marker key. */
  const double ns_small_font_px = 10.0;

  /** The translated text of `key`; or `english` when it can not be translated - no `WApplication`
   (e.g., an image painted in a test), or one that has not loaded the message bundle (where
   `WString::tr` would give "??key??"). */
  WString chart_text( const char *key, const char *english )
  {
    if( Wt::WApplication::instance() )
    {
      const WString text = WString::tr( key );
      const std::string utf8 = text.toUTF8();
      if( (utf8.size() < 4) || (utf8.compare( 0, 2, "??" ) != 0) )
        return text;
    }
    return WString::fromUTF8( english );
  }

  /** A CSS color string as a `WColor`, with its red, green and blue; the default color for an empty one. */
  WColor css_color( const std::string &css )
  {
    return css.empty() ? WColor() : ColorTheme::withRgb( WColor( WString::fromUTF8(css) ) );
  }

  /** `value` (a fraction) as a signed percent for the residual strip, e.g. "+5%", "\u221212.5%"
   (a true minus sign, as DrfChart.js writes it). */
  std::string percent_label( const double value )
  {
    const double pct = 100.0 * value;
    if( std::fabs(pct) < 1.0E-9 )
      return "0";

    const double mag = std::fabs( pct );
    char buffer[32] = { '\0' };
    if( (mag >= 10.0) || (std::fabs(mag - std::round(mag)) < 1.0E-6) )
      snprintf( buffer, sizeof(buffer), "%.0f%%", mag );
    else
      snprintf( buffer, sizeof(buffer), "%.1f%%", mag );
    return std::string( (pct > 0.0) ? "+" : "\xe2\x88\x92" ) + buffer;
  }

  /** The smallest of 1, 2, 5 x 10^n that is at least `value` (> 0). */
  double nice_ceil( const double value )
  {
    const double decade = std::pow( 10.0, std::floor( std::log10(value) ) );
    for( const double m : { 1.0, 2.0, 5.0, 10.0 } )
    {
      if( (m * decade) >= (value * (1.0 - 1.0E-9)) )
        return m * decade;
    }
    return 10.0 * decade;
  }

  /** A triangle marker pointing up (or down) with its tip at `tip`. */
  WPainterPath triangle_path( const WPointF &tip, const bool up, const double size )
  {
    const double dy = up ? size : -size;
    WPainterPath path;
    path.moveTo( tip );
    path.lineTo( tip.x() - 0.6*size, tip.y() + dy );
    path.lineTo( tip.x() + 0.6*size, tip.y() + dy );
    path.closeSubPath();
    return path;
  }

  /** A small axis-break mark (two short slanted strokes) across a vertical axis at (`x`,`y`). */
  void draw_break_mark( WPainter &painter, const double x, const double y, const WColor &color,
                        const WColor &background )
  {
    painter.save();
    painter.setBrush( WBrush(background.isDefault() ? WColor(255,255,255) : background) );
    painter.setPen( WPen(Wt::PenStyle::None) );
    painter.drawRect( WRectF( x - 4.0, y - 2.0, 8.0, 4.0 ) );
    WPen pen( color );
    pen.setWidth( 1 );
    painter.setPen( pen );
    painter.drawLine( x - 4.0, y + 1.0, x + 4.0, y - 3.0 );
    painter.drawLine( x - 4.0, y + 3.0, x + 4.0, y - 1.0 );
    painter.restore();
  }

  WFont small_font()
  {
    WFont font;
    font.setFamily( Wt::FontFamily::SansSerif );
    font.setSize( WLength( ns_small_font_px, WLength::Unit::Pixel ) );
    return font;
  }

  /** The energy range (keV) the curve was fit over: of the points with a residual that were fit to
   (each gave a fit point), else of the points fit to, else of all the points; false when there are
   no points. */
  bool measured_range( const std::vector<MakeDrfChart::DataPoint> &points, float &lower, float &upper )
  {
    for( int level = 0; level < 3; ++level )
    {
      lower = std::numeric_limits<float>::max();
      upper = -std::numeric_limits<float>::max();
      for( const MakeDrfChart::DataPoint &d : points )
      {
        if( (level < 2) && !d.used_in_fit )
          continue;
        if( (level < 1) && !d.residual.valid() )
          continue;
        lower = std::min( lower, d.energy );
        upper = std::max( upper, d.energy );
      }
      if( upper >= lower )
        return true;
    }//for( ever less strict about which points count )
    return false;
  }//measured_range(...)

  /** The color a brush fills with; the default color when it does not fill. */
  WColor fill_color( const WBrush &brush )
  {
    return (brush.style() == Wt::BrushStyle::None) ? WColor() : brush.color();
  }

  /** The faint shading over the energies outside those measured: the axis color, mostly clear. */
  WColor shade_color( const WColor &axis_color )
  {
    return WColor( axis_color.red(), axis_color.green(), axis_color.blue(), 25 );
  }

  /** The energy of an equation row; the rows span `lower` to `upper`. */
  double eqn_row_energy( const double lower, const double upper, const int row )
  {
    return lower + (upper - lower) * row / (sm_num_eqn_energy_rows - 1.0);
  }

  /** The efficiency a data point gives, on the curve's footing, and its 1-sigma uncertainty from
   the peak area and the source rate; false if it can not be computed. */
  bool point_efficiency( const MakeDrfChart::DataPoint &data, const float det_diameter,
                         const float det_setback, double &eff, double &eff_uncert )
  {
    if( !(data.peak_area > 0.0f) || !(data.source_count_rate > 0.0f) || !(data.livetime > 0.0f)
        || !((det_diameter > 0.0f) || (data.distance < 0.0) || (data.geometric_factor > 0.0)) )
      return false;

    const double fracSolidAngle
         = (data.geometric_factor > 0.0) ? data.geometric_factor
         : ((data.distance < 0.0) ? 1.0
                                  : DetectorPeakResponse::fractionalSolidAngle( det_diameter, data.distance + det_setback ));
    // With the points corrected for coincidence summing, the efficiency is that of the line alone
    const double summing = (data.summing_factor > 0.0) ? data.summing_factor : 1.0;
    const double expected = data.source_count_rate * data.livetime * fracSolidAngle * summing;
    eff = data.peak_area / expected;

    double fracUncert2 = 0.0;
    if( data.peak_area_uncertainty > 0.0f )
      fracUncert2 += std::pow( data.peak_area_uncertainty / data.peak_area, 2.0f );
    if( data.source_count_rate_uncertainty > 0.0f )
      fracUncert2 += std::pow( data.source_count_rate_uncertainty / data.source_count_rate, 2.0f );
    eff_uncert = eff * std::sqrt( fracUncert2 );

    return (eff > 0.0) && std::isfinite( eff );
  }//point_efficiency(...)

}//namespace


DrfChartHolder::DrfChartHolder( std::unique_ptr<MakeDrfChart> chart )
  : WContainerWidget(),
    m_chart( chart.get() )
{
  setLayoutSizeAware( true );
  addWidget( std::move( chart ) );
}
  
DrfChartHolder::~DrfChartHolder()
{
};
  
void DrfChartHolder::layoutSizeChanged( int width, int height )
{
  m_chart->resize( width, height );
}




MakeDrfChart::MakeDrfChart()
: Wt::Chart::WCartesianChart(),
  m_det_diameter( 1.0*PhysicalUnits::cm ),
  m_det_setback( 0.0f ),
  m_det_lower_energy( 0.0 ),
  m_det_upper_energy( 3000.0 ),
  m_datapoints{},
  m_fwhmEnergyUnits( EqnEnergyUnits::keV ),
  m_fwhmCoefs{},
  m_fwhmCoefUncerts{},
  m_efficiencyEnergyUnits( EqnEnergyUnits::keV ),
  m_efficiencyCoefs{},
  m_efficiencyCoefUncerts{},
  m_efficiencyCoefCov{},
  m_efficiencyCovEnergy( 1.0 ),
  m_fwhmEqnType( FwhmCoefType::Gadras ),
  m_xRangeChanged(),
  m_chartMarginBrush(),
  m_textPen( WColor(Wt::StandardColor::Black) ),
  m_axisColor( Wt::StandardColor::Black ),
  m_stripHeight( 0.0 ),
  m_showEfficiency( true ),
  m_showFwhm( true ),
  m_imageOnly( false )
{
  //setAutoLayoutEnabled( true );
  setLayoutSizeAware( true );

  setPreferredMethod( Wt::RenderMethod::HtmlCanvas );

  // Off-screen (e.g., a chart image made for a tool) there may be no InterSpec
  InterSpec *viewer = InterSpec::instance();
  if( viewer )
    viewer->useMessageResourceBundle( "MakeDrf" );

  // The residual strip draws the energy labels under itself, at the ticks this axis chose
  setAxis( std::make_unique<TickReadableAxis>(), Chart::Axis::X );

  setType( Chart::ChartType::Scatter );
  //m_chart->axis(Chart::Axis::X).setLabelFormat( "%.2f" );
  axis(Chart::Axis::X).setScale( Chart::AxisScale::Linear );
  axis(Chart::Axis::Y).setLabelFormat( "%.3g" );
  axis(Chart::Axis::Y2).setLabelFormat( "%.3g" );

  axis(Chart::Axis::X).setMinimum( m_det_lower_energy );
  axis(Chart::Axis::X).setMaximum( m_det_upper_energy );
  
  auto itemModel = std::make_shared<WStandardItemModel>();
  auto proxyModel = std::make_shared<Chart::WStandardChartProxyModel>( itemModel );
  setModel( proxyModel );
  WStandardItemModel *m = itemModel.get();
    
  m->insertColumns( 0, sm_num_model_cols );
  m->insertRows( 0, sm_num_eqn_energy_rows );
  setXSeriesColumn( sm_energy_col );
  
  {
    auto data_eff_series = std::make_unique<Chart::WDataSeries>( sm_data_eff_col, Chart::SeriesType::Point, Chart::Axis::Y );
    data_eff_series->setMarker( Chart::MarkerType::Circle );
    data_eff_series->setMarkerSize( 6 );
    addSeries( std::move(data_eff_series) );
  }
  {
    auto eqn_eff_series = std::make_unique<Chart::WDataSeries>( sm_equation_eff_col, Chart::SeriesType::Curve, Chart::Axis::Y );
    eqn_eff_series->setMarker( Wt::Chart::MarkerType::None );
    addSeries( std::move(eqn_eff_series) );
  }
  
  //For the moment we wont show the errors since I havent verified they are actually reasonable and correct
  /*
  Chart::WDataSeries eqn_eff_neg_uncert_series( sm_equation_eff_neg_uncert_col, Chart::SeriesType::Curve, Chart::Axis::Y );
  eqn_eff_neg_uncert_series.setMarker( Wt::Chart::MarkerType::None );
  eqn_eff_neg_uncert_series.setPen( WPen(Wt::green) );
  addSeries( eqn_eff_neg_uncert_series );
  
  Chart::WDataSeries eqn_eff_pos_uncert_series( sm_equation_eff_pos_uncert_col, Chart::SeriesType::Curve, Chart::Axis::Y );
  eqn_eff_pos_uncert_series.setMarker( Wt::Chart::MarkerType::None );
  eqn_eff_pos_uncert_series.setPen( WPen(Wt::red) );
  addSeries( eqn_eff_pos_uncert_series );
  */
  
  
  {
    auto data_fwhm_series = std::make_unique<Chart::WDataSeries>( sm_data_fwhm_col, Chart::SeriesType::Point, Chart::Axis::Y2 );
    data_fwhm_series->setMarker( Chart::MarkerType::XCross );
    data_fwhm_series->setMarkerSize( 6 );
    addSeries( std::move(data_fwhm_series) );
  }
  {
    auto eqn_fwhm_series = std::make_unique<Chart::WDataSeries>( sm_equation_fwhm_col, Chart::SeriesType::Curve, Chart::Axis::Y2 );
    eqn_fwhm_series->setMarker( Wt::Chart::MarkerType::None );
    addSeries( std::move(eqn_fwhm_series) );
  }
  
  setPlotAreaPadding(0, Wt::Side::Top);
  setPlotAreaPadding(55, Wt::Side::Right | Wt::Side::Left);
  //axis(Chart::Axis::X).setTitle( "Energy (keV)" );
  setPlotAreaPadding(25, Wt::Side::Bottom);
  
  axis(Chart::Axis::Y).setVisible( true );
  axis(Chart::Axis::Y).setTitle( chart_text("md-geom-intrinsic-eff", "Intrinsic Eff.") );

  axis(Chart::Axis::Y2).setVisible( true );
  axis(Chart::Axis::Y2).setTitle( chart_text("FWHM", "FWHM") );

  axis(Wt::Chart::Axis::Y1).setTitleOrientation( Wt::Orientation::Vertical );
  axis(Wt::Chart::Axis::Y2).setTitleOrientation( Wt::Orientation::Vertical );

  setAxisPadding( 0 );
  axis(Chart::Axis::Y1).setMargin( 0 );
  axis(Chart::Axis::Y2).setMargin( 0 );
  
  m->setHeaderData( sm_energy_col, Wt::Orientation::Horizontal, Wt::cpp17::any( chart_text("Energy (keV)", "Energy (keV)") ), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_data_eff_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-data-intrinsic-eff-label", "Data Intrinsic Eff.")), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_data_fwhm_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-data-fwhm-label", "Data FWHM")), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_equation_eff_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-fit-intrinsic-eff-label", "Fit Intrinsic Eff.")), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_equation_eff_neg_uncert_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-intrinsic-eff-plus-label", "Intrinsic Eff. +2\xcf\x83")), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_equation_eff_pos_uncert_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-intrinsic-eff-minus-label", "Fit Intrinsic Eff. -2\xcf\x83")), Wt::ItemDataRole::Display );
  m->setHeaderData( sm_equation_fwhm_col, Wt::Orientation::Horizontal, Wt::cpp17::any(chart_text("md-chart-fit-fwhm-label", "Fit FWHM")), Wt::ItemDataRole::Display );
  
  setLegendEnabled( true );
  setLegendLocation( Wt::Chart::LegendLocation::Inside, Wt::Side::Top, Wt::AlignmentFlag::Right );
  setLegendColumns( 1, WLength(125,WLength::Unit::Pixel) );
  
  updateDataToModel();
  updateEqnEnergyToModel();
  updateEffEquationToModel();
  updateFwhmEquationToModel();

  if( viewer )
  {
    updateColorTheme( viewer->getColorTheme() );
    viewer->colorThemeChanged().connect( this, &MakeDrfChart::updateColorTheme );
  }else
  {
    updateColorTheme( nullptr );
  }
}//MakeDrfChart(...)


MakeDrfChart::~MakeDrfChart()
{
}


void MakeDrfChart::layoutSizeChanged( int width, int height )
{
  //ToDo: customize number of energy points based on chart size
  prepareLayout( width, height );
}//void layoutSizeChanged( int width, int height )


bool MakeDrfChart::haveResiduals() const
{
  if( !m_showEfficiency || m_efficiencyCoefs.empty() )
    return false;

  for( const DataPoint &d : m_datapoints )
  {
    if( d.residual.valid() )
      return true;
  }
  return false;
}//bool haveResiduals() const


void MakeDrfChart::prepareLayout( const double width, const double height )
{
  // The strip takes about a quarter of the height under the plot, if there is room for it to say
  //  anything; the energy labels then go under the strip.
  const double plot_and_strip = height - plotAreaPadding(Wt::Side::Top) - ns_x_label_room - ns_strip_gap;
  const bool strip = haveResiduals() && (plot_and_strip >= 140.0) && (width > 150.0);
  m_stripHeight = strip ? std::round( 0.25 * plot_and_strip ) : 0.0;

  const int bottom = static_cast<int>( ns_x_label_room + (strip ? (ns_strip_gap + m_stripHeight) : 0.0) );
  if( plotAreaPadding(Wt::Side::Bottom) != bottom )
    setPlotAreaPadding( bottom, Wt::Side::Bottom );

  // A point the curve was not fit to, above the efficiency axis, goes in a lane over the plot area
  bool lane = false;
  if( m_showEfficiency )
  {
    const double xmin = axis(Chart::Axis::X).minimum(), xmax = axis(Chart::Axis::X).maximum();
    const double ymax = axis(Chart::Axis::Y).maximum();
    for( const DataPoint &d : m_datapoints )
    {
      double eff = 0.0, eff_uncert = 0.0;
      lane = (lane || (!d.used_in_fit && (d.energy >= xmin) && (d.energy <= xmax)
                       && point_efficiency( d, m_det_diameter, m_det_setback, eff, eff_uncert )
                       && (eff > ymax)));
    }
  }//if( m_showEfficiency )

  const int top = lane ? static_cast<int>( ns_lane_px ) : 0;
  if( plotAreaPadding(Wt::Side::Top) != top )
    setPlotAreaPadding( top, Wt::Side::Top );

  // With the strip, the chart's own energy labels (which would sit between the plot and the strip)
  //  are not drawn; the strip draws them under itself.
  const WPen label_pen = strip ? WPen( WColor(0, 0, 0, 0) ) : m_textPen;
  if( axis(Chart::Axis::X).textPen() != label_pen )
    axis(Chart::Axis::X).setTextPen( label_pen );
}//void prepareLayout( const double width, const double height )


WRectF MakeDrfChart::plotAreaFor( const double w, const double h ) const
{
  const double padLeft = plotAreaPadding(Wt::Side::Left);
  const double padRight = plotAreaPadding(Wt::Side::Right);
  const double padTop = plotAreaPadding(Wt::Side::Top);
  const double padBottom = plotAreaPadding(Wt::Side::Bottom);

  return WRectF( padLeft, padTop, std::max(10.0, w - padLeft - padRight),
                 std::max(10.0, h - padTop - padBottom) );
}//WRectF plotAreaFor( const double width, const double height ) const


void MakeDrfChart::updateYAxisRange()
{
  const double xmin = axis(Chart::Axis::X).minimum();
  const double xmax = axis(Chart::Axis::X).maximum();

  double miny = 9999.9f, maxy = -9999.9f, miny2 = 9999.9f, maxy2 = -9999.9f;

  auto proxyModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  WAbstractItemModel *m = proxyModel ? proxyModel->sourceModel().get() : nullptr;
  
  assert( m );
  if( !m )
    return;

  const int nrows = m->rowCount();
  
  for( int row = 0; row < nrows; ++row )
  {
    const double x = Wt::asNumber( m->data(row, sm_energy_col) );
    if( x < xmin || x > xmax || IsNan(x) || IsInf(x) )
      continue;
    
    double eff, fwhm;
    if( row < sm_num_eqn_energy_rows )
    {
      eff = Wt::asNumber( m->data(row, sm_equation_eff_col) );
      fwhm = Wt::asNumber( m->data(row, sm_equation_fwhm_col) );
    }else
    {
      eff = Wt::asNumber( m->data(row, sm_data_eff_col) );
      fwhm = Wt::asNumber( m->data(row, sm_data_fwhm_col) );
    }
    
    //Let the data efficiency be whatever, but clamp equation eff from 0 to 5.
    if( !IsNan(eff) && !IsInf(eff)
        && ((row >= sm_num_eqn_energy_rows) || (eff >= 0.0 && eff < 5.0)) )
    {
      miny = std::min( miny, eff );
      maxy = std::max( maxy, eff );
    }
    
    if( !IsNan(fwhm) && !IsInf(fwhm) )
    {
      miny2 = std::min( miny2, fwhm );
      maxy2 = std::max( maxy2, fwhm );
    }
  }//for( int row = 0; row < nrows; ++row )
  
  if( maxy <= miny )
  {
    axis(Chart::Axis::Y).setRange(0.0, 1.0);
  }else
  {
    miny = (miny < 0.1) ? 0.0 : std::floor(9*miny)/10.0;
    maxy = ((11.0*maxy) > 1.5) ? (std::ceil(11.0*maxy)/10.0) : 1.15*maxy;

    // A point the curve was not fit to never stretches the axis: below it, the axis just goes down
    //  to zero (an efficiency is never negative); above it, the point goes in a lane over the plot
    //  (see prepareLayout and paintUnusedAndOffScale).
    for( const DataPoint &d : m_datapoints )
    {
      double eff = 0.0, eff_uncert = 0.0;
      if( !d.used_in_fit && (d.energy >= xmin) && (d.energy <= xmax)
          && point_efficiency( d, m_det_diameter, m_det_setback, eff, eff_uncert ) && (eff < miny) )
        miny = 0.0;
    }

    axis(Chart::Axis::Y).setRange(miny, maxy);
  }

  if( maxy2 < miny2 )
  {
    axis(Chart::Axis::Y2).setRange(0.0, 1.0);
  }else
  {
    miny2 = (miny2 < 0.1) ? 0.0 : std::floor(9*miny2)/10.0;
    maxy2 = std::ceil(11.0*maxy2)/10.0;
    axis(Chart::Axis::Y2).setRange(miny2, maxy2);
  }
}//void updateYAxisRange()


void MakeDrfChart::updateDataToModel()
{
  auto proxyModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  WAbstractItemModel *m = proxyModel ? proxyModel->sourceModel().get() : nullptr;
  
  assert( m );
  if( !m )
    return;
  
  if( m->rowCount() > sm_num_eqn_energy_rows )
    m->removeRows( sm_num_eqn_energy_rows, (m->rowCount()-sm_num_eqn_energy_rows) );
  
  const int ndata = static_cast<int>( m_datapoints.size() );
  
  if( !ndata )
    return;
  
  m->insertRows( sm_num_eqn_energy_rows, ndata );
  
  for( int i = 0; i < ndata; ++i )
  {
    const DataPoint &data = m_datapoints[i];
    const int row = i + sm_num_eqn_energy_rows;
    const double energy = data.energy;
    
    m->setData( row, sm_energy_col, energy, Wt::ItemDataRole::Display );

    // Points the curve was not fit to are drawn by paint(), hollow, and don't set the axis range
    double eff = 0.0, eff_uncert = 0.0;
    if( data.used_in_fit && point_efficiency( data, m_det_diameter, m_det_setback, eff, eff_uncert ) )
    {
      const WColor color = css_color( data.peak_color );
      m->setData( row, sm_data_eff_col, Wt::cpp17::any(eff), Wt::ItemDataRole::Display );
      if( eff_uncert > 0.0 )
        m->setData( row, sm_data_eff_col, Wt::cpp17::any(eff_uncert), Wt::ItemDataRole::User );
      m->setData( row, sm_data_eff_col, Wt::cpp17::any(color), Wt::ItemDataRole::MarkerPenColor );
      m->setData( row, sm_data_eff_col, Wt::cpp17::any(color), Wt::ItemDataRole::MarkerBrushColor );
      if( data.source_information.size() && !m_imageOnly )
        m->setData( row, sm_data_eff_col, Wt::cpp17::any( WString::fromUTF8(data.source_information)), Wt::ItemDataRole::ToolTip );
    }//if( we can calculate a efficiency )

    if( data.peak_fwhm > 0.0f )
    {
      const double fwhm = data.peak_fwhm;
      m->setData( row, sm_data_fwhm_col, Wt::cpp17::any( fwhm ), Wt::ItemDataRole::Display );
      if( data.peak_fwhm_uncertainty > 0.0f )
        m->setData( row, sm_data_fwhm_col, Wt::cpp17::any( static_cast<double>(data.peak_fwhm_uncertainty) ), Wt::ItemDataRole::User );
      m->setData( row, sm_data_fwhm_col, Wt::cpp17::any(css_color(data.peak_color)), Wt::ItemDataRole::MarkerPenColor );
      m->setData( row, sm_data_fwhm_col, Wt::cpp17::any(css_color(data.peak_color)), Wt::ItemDataRole::MarkerBrushColor );
    }//if( we have FWHM info )
  }//for( int i = 0; i < ndata; ++i )
  
  updateYAxisRange();
}//void updateDataToModel()


void MakeDrfChart::updateEqnEnergyToModel()
{
  auto proxyModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  WAbstractItemModel *m = proxyModel ? proxyModel->sourceModel().get() : nullptr;
  
  assert( m );
  assert( m->rowCount() >= sm_num_eqn_energy_rows );
  if( !m )
    return;
  
  if( m_det_upper_energy < m_det_lower_energy )
    std::swap( m_det_lower_energy, m_det_upper_energy );
  
  if( m_det_lower_energy == m_det_upper_energy )
  {
    //Shouldnt ever happen, but JIC
    for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
      m->setData( row, sm_energy_col, Wt::cpp17::any() );
    return;
  }//if( m_det_lower_energy == m_det_upper_energy )
  
  //ToDO: we could check the first/last energies and if equal, not bother to update
  
  for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
  {
    const double energy = eqn_row_energy( m_det_lower_energy, m_det_upper_energy, row );
    m->setData( row, sm_energy_col, Wt::cpp17::any(energy) );
  }//for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
}//void updateEqnEnergyToModel()


void MakeDrfChart::updateEffEquationToModel()
{
  auto proxyModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  WAbstractItemModel *m = proxyModel ? proxyModel->sourceModel().get() : nullptr;
  
  assert( m );
  if( !m )
    return;
  
  assert( m->rowCount() >= sm_num_eqn_energy_rows );
  
  if( m_efficiencyCoefs.empty() )
  {
    if( !Wt::cpp17::any_has_value(m->data(0, sm_equation_eff_col)) )
      return;
    
    for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
    {
      m->setData( row, sm_equation_eff_col, Wt::cpp17::any() );
      m->setData( row, sm_equation_eff_pos_uncert_col, Wt::cpp17::any() );
      m->setData( row, sm_equation_eff_neg_uncert_col, Wt::cpp17::any() );
    }
    return;
  }//if( no equation )
  
  const float units = ((m_efficiencyEnergyUnits==EqnEnergyUnits::keV) ? 1.0f : 0.001f);
  
  for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
  {
    const float energy = static_cast<float>( eqn_row_energy( m_det_lower_energy, m_det_upper_energy, row ) );
    const double eff = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy*units, m_efficiencyCoefs );
    
    if( IsNan(eff) || IsInf(eff) )
    {
      m->setData( row, sm_equation_eff_col, Wt::cpp17::any() );
      m->setData( row, sm_equation_eff_pos_uncert_col, Wt::cpp17::any() );
      m->setData( row, sm_equation_eff_neg_uncert_col, Wt::cpp17::any() );
    }else
    {
      m->setData( row, sm_equation_eff_col, Wt::cpp17::any(eff) );
      
      Wt::cpp17::any lowerval, upperval;
      
      // A 2-sigma band from the coefficient covariance (linear propagation, d(eff)/d(c_i) =
      //  eff*ln(x)^i).  The individual coefficient uncertainties alone are not usable - the
      //  coefficients are strongly correlated, so combining them overstates the band hugely.
      const double sigma = DetectorPeakResponse::expOfLogPowerSeriesEfficiencyUncert( energy*units,
                                                         m_efficiencyCoefs, m_efficiencyCoefCov,
                                                         m_efficiencyCovEnergy );
      if( sigma >= 0.0 )
      {
        upperval = Wt::cpp17::any( eff + 2.0*sigma );
        lowerval = Wt::cpp17::any( std::max( 0.0, eff - 2.0*sigma ) );
      }
      
      m->setData( row, sm_equation_eff_pos_uncert_col, upperval );
      m->setData( row, sm_equation_eff_neg_uncert_col, lowerval );
    }//if( valid eff value ) / else
  }//for( loop over eqn rows )
}//void updateEffEquationToModel()


void MakeDrfChart::updateFwhmEquationToModel()
{
  auto proxyModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  WAbstractItemModel *m = proxyModel ? proxyModel->sourceModel().get() : nullptr;

  assert( m );
  if( !m )
    return;
  
  assert( m->rowCount() >= sm_num_eqn_energy_rows );
  
  if( ((m_fwhmEqnType==FwhmCoefType::Gadras) && m_fwhmCoefs.size() != 3)
     || ((m_fwhmEqnType==FwhmCoefType::SqrtEnergyPlusInverse) && m_fwhmCoefs.size() != 3)
     || ((m_fwhmEqnType==FwhmCoefType::ConstantPlusSqrtEnergy) && m_fwhmCoefs.size() != 2)
     || (m_fwhmEqnType==FwhmCoefType::SqrtEqn && m_fwhmCoefs.size() < 1) )
  {
    if( !Wt::cpp17::any_has_value(m->data(0, sm_equation_fwhm_col)) )  //
      return;
    
    for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
      m->setData( row, sm_equation_fwhm_col, Wt::cpp17::any() );
    return;
  }//if( no equation )
  
  const float units = 1.0f; //For the moment always using keV  ((m_fwhmEnergyUnits==EqnEnergyUnits::keV) ? 1.0f : 0.001f);
  DetectorPeakResponse::ResolutionFnctForm eqnType;
  switch( m_fwhmEqnType )
  {
    case FwhmCoefType::Gadras:
      eqnType = DetectorPeakResponse::ResolutionFnctForm::kGadrasResolutionFcn;
      break;
      
    case FwhmCoefType::SqrtEnergyPlusInverse:
      eqnType = DetectorPeakResponse::ResolutionFnctForm::kSqrtEnergyPlusInverse;
      break;
    
    case FwhmCoefType::ConstantPlusSqrtEnergy:
      eqnType = DetectorPeakResponse::ResolutionFnctForm::kConstantPlusSqrtEnergy;
      break;
      
    case FwhmCoefType::SqrtEqn:
      eqnType = DetectorPeakResponse::ResolutionFnctForm::kSqrtPolynomial;
      break;
  }//switch( m_fwhmEqnType )

  for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
  {
    const float energy = static_cast<float>( eqn_row_energy( m_det_lower_energy, m_det_upper_energy, row ) );
    const double fwhm = DetectorPeakResponse::peakResolutionFWHM( units*energy, eqnType, m_fwhmCoefs );
    m->setData( row, sm_equation_fwhm_col, Wt::cpp17::any(fwhm) );
  }//for( loop over eqn rows )
}//void updateFwhmEquationToModel()


void MakeDrfChart::setColorTheme( std::shared_ptr<const ColorTheme> theme )
{
  updateColorTheme( theme );
}//void setColorTheme( std::shared_ptr<const ColorTheme> theme )


void MakeDrfChart::updateColorTheme( std::shared_ptr<const ColorTheme> theme )
{
  // No theme: InterSpec's default (light) colors
  if( !theme )
    theme = std::make_shared<const ColorTheme>();

  m_axisColor = theme->spectrumAxisLines.isDefault() ? WColor(Wt::StandardColor::Black)
                                                     : theme->spectrumAxisLines;

  if( theme->spectrumAxisLines.isDefault() )
    m_textPen = WPen( WColor(Wt::StandardColor::Black) );
  else
    m_textPen = WPen( theme->spectrumAxisLines );
  setTextPen( m_textPen );
#if( WT_VERSION >= 0x040E0000 )
  setLegendStyle( legendFont(), legendBorder(), legendBackground(), m_textPen.color() );
#endif //Before Wt 4.14 the legend text is always black
  if( m_stripHeight > 0.0 )  //the strip draws the energy labels; see prepareLayout()
    axis(Chart::Axis::X).setTextPen( WPen( WColor(0, 0, 0, 0) ) );
  
  if( theme->spectrumAxisLines.isDefault() )
  {
    axis(Chart::Axis::X).setPen( WPen(Wt::StandardColor::Black) );
    axis(Chart::Axis::Y).setPen( WPen(Wt::StandardColor::Black) );
    axis(Chart::Axis::Y2).setPen( WPen(Wt::StandardColor::Black) );
  }else
  {
    axis(Chart::Axis::X).setPen( WPen(theme->spectrumAxisLines) );
    axis(Chart::Axis::Y).setPen( WPen(theme->spectrumAxisLines) );
    axis(Chart::Axis::Y2).setPen( WPen(theme->spectrumAxisLines) );
  }

  const WColor &marginColor = theme->spectrumChartMargins.isDefault() ? theme->spectrumChartBackground
                                                                      : theme->spectrumChartMargins;
  if( marginColor.isDefault() )
    m_chartMarginBrush = WBrush();
  else
    m_chartMarginBrush = WBrush(marginColor);

  if( theme->spectrumChartBackground.isDefault() )
    setBackground( WBrush() );
  else
    setBackground( WBrush(theme->spectrumChartBackground) );
  
  auto setSeriesColor = []( Wt::Chart::WDataSeries &s, const WColor &color ){
    WPen pen = s.pen();
    WBrush brush = s.brush();
    pen.setColor( color );
    brush.setColor( color );
    s.setPen( pen );
    s.setBrush( brush );
  };//setSeriesColor lambda
  
  // Data series are drawn with a marker that is the same color as the peak, so we dont need to set
  //  those colors, but we do need to set the colors of the equation line.
  //Wt::Chart::WDataSeries &dataEffSeries = series(sm_data_eff_col);
  //Wt::Chart::WDataSeries &dataFwhmSeries = series(sm_data_fwhm_col);
  
  Wt::Chart::WDataSeries &eqnEffSeries = series(sm_equation_eff_col);
  WColor effcolor = theme->foregroundLine;
  if( effcolor.isDefault() )
    effcolor = WColor(Wt::StandardColor::Black);
  setSeriesColor( eqnEffSeries, effcolor );
  
  Wt::Chart::WDataSeries &eqnFwhmSeries = series(sm_equation_fwhm_col);
  WColor fwhmcolor = theme->backgroundLine;
  if( fwhmcolor.isDefault() )
    fwhmcolor = WColor(Wt::StandardColor::Gray);
  setSeriesColor( eqnFwhmSeries, fwhmcolor );
  
  //Efficiency series not yet implemented
  //WDataSeries &negEffUncertSeries = series(sm_equation_eff_neg_uncert_col);
  //WDataSeries &posEffUncertSeries = series(sm_equation_eff_pos_uncert_col);
  
  update(); //trigger re-render
}//void updateColorTheme();


void MakeDrfChart::paint( Wt::WPainter &painter, const Wt::WRectF &rectangle ) const
{
  const WRectF rect = (rectangle.isNull() || rectangle.isEmpty()) ? painter.window() : rectangle;
  const double width = rect.width();
  const double height = rect.height();
  const WRectF area = plotAreaFor( width, height );

  // Fill the margins around the plot area first; the base class then fills the plot area itself
  //  with `background()`, and draws on top.  (DecayActivityChart::paint has a copy of this.)
  if( m_chartMarginBrush.style() != Wt::BrushStyle::None )
  {
    if( area.top() > 0.0 )
      painter.fillRect( WRectF(area.left(), 0.0, area.width(), area.top()), m_chartMarginBrush );
    if( area.bottom() < height )
      painter.fillRect( WRectF(area.left(), area.bottom(), area.width(), height - area.bottom()), m_chartMarginBrush );
    if( area.left() > 0.0 )
      painter.fillRect( WRectF(0.0, 0.0, area.left(), height), m_chartMarginBrush );
    if( area.right() < width )
      painter.fillRect( WRectF(area.right(), 0.0, width - area.right(), height), m_chartMarginBrush );
  }//if( we have a margin color )

  painter.save();
  painter.setPen( m_textPen );
  WCartesianChart::paint( painter, rectangle );
  painter.restore();

  painter.save();

  //Draw error bars of the points the curve was fit to (the others are drawn below)
  auto proxyChartModel = std::dynamic_pointer_cast<Chart::WStandardChartProxyModel>( model() );
  assert( proxyChartModel );
  std::shared_ptr<WAbstractItemModel> itemModelPtr = proxyChartModel ? proxyChartModel->sourceModel() : nullptr;
  assert( itemModelPtr );
  if( proxyChartModel && itemModelPtr && m_showEfficiency )
  {
    WAbstractItemModel *itemModel = itemModelPtr.get();
    const int nrows = proxyChartModel->rowCount();

    // Within the axis range: a long bar would otherwise run down into the residual strip
    const double ymin = axis(Chart::Axis::Y).minimum();
    const double ymax = axis(Chart::Axis::Y).maximum();

    painter.setPen( m_textPen );
    for( int row = sm_num_eqn_energy_rows; row < nrows; ++row )
    {
      const double energy = proxyChartModel->data(row,sm_energy_col);
      const double eff = proxyChartModel->data(row,sm_data_eff_col);
      const double uncert = Wt::asNumber( itemModel->data(row,sm_data_eff_col,Wt::ItemDataRole::User) );

      if( IsNan(energy) || IsNan(eff) || IsNan(uncert) )
        continue;

      const WPointF upper_uncert = mapToDevice( energy, std::min( ymax, eff + uncert ) );
      const WPointF lower_uncert = mapToDevice( energy, std::max( ymin, eff - uncert ) );
      painter.drawLine( upper_uncert, lower_uncert );
    }
  }//if( we have a model )

  // Shade the energies outside those measured, here and (in paintResidualStrip) in the strip
  float mindata = 0.0f, maxdata = 0.0f;
  if( !m_efficiencyCoefs.empty() && measured_range( m_datapoints, mindata, maxdata ) )
  {
    const double left_x = std::max( area.left(), std::min( area.right(), mapToDevice( mindata, 0.0 ).x() ) );
    const double right_x = std::max( area.left(), std::min( area.right(), mapToDevice( maxdata, 0.0 ).x() ) );

    painter.setBrush( WBrush( shade_color( m_axisColor ) ) );
    painter.setPen( WPen(Wt::PenStyle::None) );
    if( left_x > area.left() )
      painter.drawRect( WRectF( area.left(), area.top(), left_x - area.left(), area.height() ) );
    if( right_x < area.right() )
      painter.drawRect( WRectF( right_x, area.top(), area.right() - right_x, area.height() ) );
  }//if( we have equation and data )

  bool anyUnused = false, anyOffScale = false;
  paintUnusedAndOffScale( painter, area, anyUnused, anyOffScale );

  WRectF key_area = area;
  if( m_stripHeight > 0.0 )
  {
    anyOffScale = (paintResidualStrip( painter, area ) || anyOffScale);
    key_area = WRectF( area.left(), area.bottom() + ns_strip_gap, area.width(), m_stripHeight );
  }else
  {
    // The chart's legend is at the top right of the plot, so the key goes left of it, at the top -
    //  where a falling efficiency curve usually leaves room
    key_area = WRectF( area.left(), area.top(), 0.6*area.width(), ns_small_font_px + 8.0 );
  }

  paintMarkerKey( painter, key_area, anyUnused, anyOffScale );

  painter.restore();
}//MakeDrfChart::paint(


void MakeDrfChart::paintUnusedAndOffScale( Wt::WPainter &painter, const Wt::WRectF &area,
                                           bool &anyUnused, bool &anyOffScale ) const
{
  anyUnused = anyOffScale = false;
  if( !m_showEfficiency )
    return;

  const double ymin = axis(Chart::Axis::Y).minimum();
  const double ymax = axis(Chart::Axis::Y).maximum();
  // What a hollow marker is filled with: the plot's background, else the margins
  const WColor background = !fill_color( this->background() ).isDefault() ? fill_color( this->background() )
                                                                          : fill_color( m_chartMarginBrush );

  painter.save();
  painter.setFont( small_font() );

  bool any_above = false, any_below = false;
  for( const DataPoint &d : m_datapoints )
  {
    double eff = 0.0, eff_uncert = 0.0;
    if( !point_efficiency( d, m_det_diameter, m_det_setback, eff, eff_uncert ) )
      continue;

    const double x = mapToDevice( d.energy, ymin ).x();
    if( (x < area.left() - 0.5) || (x > area.right() + 0.5) )
      continue;

    const WColor color = d.peak_color.empty() ? m_axisColor : css_color( d.peak_color );
    anyUnused = (anyUnused || !d.used_in_fit);

    // The curve's points set the axis range; only a point it wasn't fit to can be off it
    if( d.used_in_fit )
      continue;

    if( (eff > ymax) || (eff < ymin) )
    {
      const bool above = (eff > ymax);
      any_above = (any_above || above);
      any_below = (any_below || !above);
      // Above: in the lane prepareLayout left over the plot area.  (Below can't happen: the axis
      //  then starts at zero.)
      const double lane_top = area.top() - ns_lane_px;
      const double tip_y = above ? (lane_top + 1.0) : (area.bottom() - 1.0);
      painter.setPen( WPen(color) );
      painter.setBrush( WBrush() );
      painter.drawPath( triangle_path( WPointF(x, tip_y), above, 8.0 ) );

      char buffer[32] = { '\0' };
      snprintf( buffer, sizeof(buffer), "%.3g", eff );
      painter.setPen( m_textPen );
      const double label_y = above ? lane_top : (area.bottom() - ns_small_font_px - 1.0);
      painter.drawText( WRectF( x + 6.0, label_y, 80.0, ns_small_font_px + 2.0 ),
                        Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Top, Wt::TextFlag::SingleLine,
                        WString::fromUTF8(buffer) );
      continue;
    }//if( off scale )

    const WPointF center = mapToDevice( d.energy, eff );
    painter.setPen( m_textPen );
    if( eff_uncert > 0.0 )
      painter.drawLine( mapToDevice( d.energy, std::min(ymax, eff + eff_uncert) ),
                        mapToDevice( d.energy, std::max(ymin, eff - eff_uncert) ) );
    WPen pen( color );
    pen.setWidth( 1.5 );
    painter.setPen( pen );
    painter.setBrush( WBrush( background.isDefault() ? WColor(255,255,255) : background ) );
    painter.drawEllipse( WRectF( center.x() - 3.0, center.y() - 3.0, 6.0, 6.0 ) );
  }//for( const DataPoint &d : m_datapoints )

  anyOffScale = (any_above || any_below);
  if( any_above )
    draw_break_mark( painter, area.left(), area.top(), m_axisColor, background );
  if( any_below )
    draw_break_mark( painter, area.left(), area.bottom() - ns_lane_px, m_axisColor, background );

  painter.restore();
}//void paintUnusedAndOffScale(...)


bool MakeDrfChart::paintResidualStrip( Wt::WPainter &painter, const Wt::WRectF &area ) const
{
  const WRectF strip( area.left(), area.bottom() + ns_strip_gap, area.width(), m_stripHeight );
  // What a hollow marker is filled with: the plot's background, else the margins
  const WColor background = !fill_color( this->background() ).isDefault() ? fill_color( this->background() )
                                                                          : fill_color( m_chartMarginBrush );

  struct StripPoint
  {
    double x, rel, uncert;
    WColor color;
    bool used;
  };//struct StripPoint

  vector<StripPoint> points;
  for( const DataPoint &d : m_datapoints )
  {
    if( !d.residual.valid() )
      continue;
    const double x = mapToDevice( d.energy, 0.0 ).x();
    if( (x < area.left() - 0.5) || (x > area.right() + 0.5) )
      continue;
    const WColor color = d.peak_color.empty() ? m_axisColor : css_color( d.peak_color );
    const double uncert = std::isfinite(d.residual.relativeUncert) ? d.residual.relativeUncert : 0.0;
    points.push_back( StripPoint{ x, d.residual.relative, uncert, color, d.used_in_fit } );
  }//for( const DataPoint &d : m_datapoints )

  // The fit's own 1-sigma band, as drawn on the main chart's band (Birge scaled)
  MakeDrfFit::EffFitResult curve;
  curve.coefs = m_efficiencyCoefs;
  curve.covRowMajor = m_efficiencyCoefCov;
  curve.covEnergy = m_efficiencyCovEnergy;
  const double units = (m_efficiencyEnergyUnits == EqnEnergyUnits::keV) ? 1.0 : 0.001;

  float mindata = 0.0f, maxdata = 0.0f;
  const bool have_range = measured_range( m_datapoints, mindata, maxdata );

  vector<pair<double,double>> band;  //{x, fractional uncertainty}; negative uncertainty breaks the band
  for( int row = 0; row < sm_num_eqn_energy_rows; ++row )
  {
    const double energy = eqn_row_energy( m_det_lower_energy, m_det_upper_energy, row );
    const double x = mapToDevice( energy, 0.0 ).x();
    if( (x < area.left() - 0.5) || (x > area.right() + 0.5) )
      continue;
    band.emplace_back( x, MakeDrfCalc::efficiencyFracUncert( units*energy, curve ) );
  }//for( loop over equation rows )

  // The scale: symmetric about zero, set by the points the curve was fit to (and the band over the
  //  measured energies) - a point that wasn't fit to never stretches it, it goes in a lane instead.
  //  An error bar adds at most the point's own distance from zero: a weak peak's huge bar would
  //  otherwise flatten everything else (longer bars run off the edge).
  double span = 0.0;
  for( const StripPoint &p : points )
  {
    if( p.used )
      span = std::max( span, std::fabs(p.rel) + std::min( p.uncert, std::fabs(p.rel) ) );
  }
  for( int row = 0; have_range && (row < sm_num_eqn_energy_rows); ++row )
  {
    const double energy = eqn_row_energy( m_det_lower_energy, m_det_upper_energy, row );
    if( (energy < mindata) || (energy > maxdata) )
      continue;
    const double frac = MakeDrfCalc::efficiencyFracUncert( units*energy, curve );
    if( frac > 0.0 )
      span = std::max( span, frac );
  }
  span = (span > 0.0) ? std::max( 0.02, nice_ceil( 1.05 * span ) ) : 0.02;
  const double low = -std::min( span, 1.0 );  //data/fit - 1 is never below -100%

  bool lane_top = false, lane_bottom = false;
  for( const StripPoint &p : points )
  {
    lane_top = (lane_top || (p.rel > span));
    lane_bottom = (lane_bottom || (p.rel < low));
  }

  const double top = strip.top() + (lane_top ? ns_lane_px : 0.0);
  const double bottom = strip.bottom() - (lane_bottom ? ns_lane_px : 0.0);
  const auto ymap = [top, bottom, low, span]( double value ) -> double {
    value = std::max( low, std::min( span, value ) );
    return bottom - (value - low) / (span - low) * (bottom - top);
  };

  painter.save();
  painter.setFont( small_font() );

  // The strip is part of the plot: the plot area's background (the margin color is under it)
  if( this->background().style() != Wt::BrushStyle::None )
    painter.fillRect( strip, this->background() );

  // The measured-range shading continues from the plot above
  if( have_range && !m_efficiencyCoefs.empty() )
  {
    const double left_x = std::max( strip.left(), std::min( strip.right(), mapToDevice( mindata, 0.0 ).x() ) );
    const double right_x = std::max( strip.left(), std::min( strip.right(), mapToDevice( maxdata, 0.0 ).x() ) );
    painter.setBrush( WBrush( shade_color( m_axisColor ) ) );
    painter.setPen( WPen(Wt::PenStyle::None) );
    if( left_x > strip.left() )
      painter.drawRect( WRectF( strip.left(), strip.top(), left_x - strip.left(), strip.height() ) );
    if( right_x < strip.right() )
      painter.drawRect( WRectF( right_x, strip.top(), strip.right() - right_x, strip.height() ) );
  }//if( we have a measured range )

  // The band, one filled polygon per run of energies it is known for
  {
    WColor band_color = m_axisColor;
    band_color.setRgb( band_color.red(), band_color.green(), band_color.blue(), 46 );
    painter.setBrush( WBrush(band_color) );
    painter.setPen( WPen(Wt::PenStyle::None) );

    size_t start = 0;
    while( start < band.size() )
    {
      while( (start < band.size()) && !(band[start].second > 0.0) )
        ++start;
      size_t end = start;
      while( (end < band.size()) && (band[end].second > 0.0) )
        ++end;
      if( (end - start) >= 2 )
      {
        WPainterPath path;
        path.moveTo( band[start].first, ymap( band[start].second ) );
        for( size_t i = start + 1; i < end; ++i )
          path.lineTo( band[i].first, ymap( band[i].second ) );
        for( size_t i = end; i > start; --i )
          path.lineTo( band[i-1].first, ymap( -band[i-1].second ) );
        path.closeSubPath();
        painter.drawPath( path );
      }
      start = end;
    }//while( start < band.size() )
  }

  // Axes: left and bottom, as on the plot above; the zero line; the y ticks
  WPen axis_pen( m_axisColor );
  painter.setPen( axis_pen );
  painter.drawLine( strip.left(), strip.top(), strip.left(), strip.bottom() );
  painter.drawLine( strip.left(), strip.bottom(), strip.right(), strip.bottom() );

  WPen zero_pen( m_axisColor );
  zero_pen.setStyle( Wt::PenStyle::DashLine );
  painter.setPen( zero_pen );
  painter.drawLine( strip.left(), ymap(0.0), strip.right(), ymap(0.0) );

  painter.setPen( m_textPen );
  for( const double value : { low, 0.0, span } )
  {
    const double y = ymap( value );
    painter.drawLine( strip.left() - 4.0, y, strip.left(), y );
    const WString label = WString::fromUTF8( percent_label( value ) );
    const double text_w = SpectrumChartImage::textWidth( painter, label ) + 4.0;
    painter.drawText( WRectF( strip.left() - 7.0 - text_w, y - 0.5*ns_small_font_px - 1.0,
                              text_w, ns_small_font_px + 2.0 ),
                      Wt::AlignmentFlag::Right | Wt::AlignmentFlag::Middle, Wt::TextFlag::SingleLine,
                      label );
  }//for( the three y ticks )

  // The energy ticks and labels, under the strip, where the chart drew its own
  const TickReadableAxis *xaxis = dynamic_cast<const TickReadableAxis *>( &axis(Chart::Axis::X) );
  assert( xaxis );
  if( xaxis )
  {
    painter.save();
    painter.setFont( xaxis->labelFont() );
    painter.setPen( m_textPen );
    for( const TickReadableAxis::Tick &tick : xaxis->ticks() )
    {
      const double x = mapToDevice( tick.value, 0.0 ).x();
      if( (x < strip.left() - 0.5) || (x > strip.right() + 0.5) )
        continue;
      const double len = tick.major ? 5.0 : 3.0;
      painter.drawLine( x, strip.bottom(), x, strip.bottom() + len );
      if( !tick.label.empty() )
        painter.drawText( WRectF( x - 50.0, strip.bottom() + len + 1.0, 100.0, 16.0 ),
                          Wt::AlignmentFlag::Center | Wt::AlignmentFlag::Top, Wt::TextFlag::SingleLine,
                          tick.label );
    }//for( const auto &tick : xaxis->ticks() )
    painter.restore();
  }//if( xaxis )

  // The points: error bars, then markers - hollow for those the curve was not fit to
  for( const StripPoint &p : points )
  {
    if( (p.rel > span) || (p.rel < low) )
      continue;
    painter.setPen( m_textPen );
    if( p.uncert > 0.0 )
      painter.drawLine( p.x, ymap( p.rel + p.uncert ), p.x, ymap( p.rel - p.uncert ) );
  }

  for( const StripPoint &p : points )
  {
    WPen pen( p.color );
    pen.setWidth( 1.5 );
    painter.setPen( pen );
    painter.setBrush( p.used ? WBrush(p.color)
                             : WBrush( background.isDefault() ? WColor(255,255,255) : background ) );

    if( (p.rel <= span) && (p.rel >= low) )
    {
      painter.drawEllipse( WRectF( p.x - 3.0, ymap(p.rel) - 3.0, 6.0, 6.0 ) );
      continue;
    }

    // Off the scale: a triangle in the lane, pointing out, and the value beside it
    const bool above = (p.rel > span);
    const double tip_y = above ? (strip.top() + 1.0) : (strip.bottom() - 1.0);
    painter.drawPath( triangle_path( WPointF(p.x, tip_y), above, 8.0 ) );

    painter.setPen( m_textPen );
    const double label_y = above ? strip.top() : (strip.bottom() - ns_small_font_px - 2.0);
    painter.drawText( WRectF( p.x + 6.0, label_y, 80.0, ns_small_font_px + 2.0 ),
                      Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Top, Wt::TextFlag::SingleLine,
                      WString::fromUTF8( percent_label( p.rel ) ) );
  }//for( const StripPoint &p : points )

  if( lane_top )
    draw_break_mark( painter, strip.left(), top, m_axisColor, background );
  if( lane_bottom )
    draw_break_mark( painter, strip.left(), bottom, m_axisColor, background );

  painter.restore();

  return (lane_top || lane_bottom);
}//void paintResidualStrip(...)


void MakeDrfChart::paintMarkerKey( Wt::WPainter &painter, const Wt::WRectF &area,
                                   const bool anyUnused, const bool anyOffScale ) const
{
  if( !anyUnused && !anyOffScale )
    return;

  enum class Marker{ Used, Unused, OffScale };
  vector<pair<Marker,WString>> entries;
  entries.emplace_back( Marker::Used, chart_text( "md-chart-key-used", "used in fit" ) );
  if( anyUnused )
    entries.emplace_back( Marker::Unused, chart_text( "md-chart-key-unused", "not used in fit" ) );
  if( anyOffScale )
    entries.emplace_back( Marker::OffScale, chart_text( "md-chart-key-offscale", "not used, off scale (value shown)" ) );

  painter.save();
  painter.setFont( small_font() );

  const double marker_w = 12.0, gap = 10.0, pad = 3.0;
  double total_w = 0.0;
  vector<double> text_w;
  for( const auto &e : entries )
  {
    text_w.push_back( SpectrumChartImage::textWidth( painter, e.second ) + 2.0 );
    total_w += marker_w + text_w.back() + gap;
  }
  total_w += 2.0*pad - gap;

  const double h = ns_small_font_px + 2.0*pad;
  const double x0 = std::max( area.left() + 2.0, area.right() - total_w - 2.0 );
  const double y0 = area.top() + 2.0;

  WColor box = !fill_color( this->background() ).isDefault() ? fill_color( this->background() )
                                                             : fill_color( m_chartMarginBrush );
  if( box.isDefault() )
    box = WColor( 255, 255, 255 );
  box.setRgb( box.red(), box.green(), box.blue(), 210 );
  painter.setPen( WPen(Wt::PenStyle::None) );
  painter.setBrush( WBrush(box) );
  painter.drawRect( WRectF( x0, y0, total_w, h ) );

  double x = x0 + pad;
  const double cy = y0 + 0.5*h;
  for( size_t i = 0; i < entries.size(); ++i )
  {
    WPen pen( m_axisColor );
    pen.setWidth( 1.5 );
    painter.setPen( pen );
    switch( entries[i].first )
    {
      case Marker::Used:
        painter.setBrush( WBrush(m_axisColor) );
        painter.drawEllipse( WRectF( x + 3.0, cy - 3.0, 6.0, 6.0 ) );
        break;
      case Marker::Unused:
        painter.setBrush( WBrush(box) );
        painter.drawEllipse( WRectF( x + 3.0, cy - 3.0, 6.0, 6.0 ) );
        break;
      case Marker::OffScale:
        painter.setBrush( WBrush() );
        painter.drawPath( triangle_path( WPointF( x + 6.0, cy - 4.0 ), true, 8.0 ) );
        break;
    }//switch( entries[i].first )

    painter.setPen( m_textPen );
    painter.drawText( WRectF( x + marker_w, y0 + pad - 1.0, text_w[i], ns_small_font_px + 2.0 ),
                      Wt::AlignmentFlag::Left | Wt::AlignmentFlag::Middle, Wt::TextFlag::SingleLine,
                      entries[i].second );
    x += marker_w + text_w[i] + gap;
  }//for( size_t i = 0; i < entries.size(); ++i )

  painter.restore();
}//void paintMarkerKey(...)


void MakeDrfChart::paintFitImage( Wt::WPaintDevice &device, const FitImageInput &input )
{
  const double device_width = device.width().toPixels();
  const double device_height = device.height().toPixels();

  // The chart is drawn inside the margin, if there is room for one
  const bool use_margin = (input.margin > 0.0) && (device_width > 4.0*input.margin)
                          && (device_height > 4.0*input.margin);
  const double margin = use_margin ? input.margin : 0.0;
  const double width = device_width - 2.0*margin;
  const double height = device_height - 2.0*margin;

  const MakeDrfCalc::FitResults &fit = input.fit;
  const MakeDrfCalc::GeometryChoice &geom = input.geometry;

  MakeDrfChart chart;
  chart.m_imageOnly = true;
  chart.setColorTheme( input.theme );
  chart.resize( WLength(width, WLength::Unit::Pixel), WLength(height, WLength::Unit::Pixel) );

  // With a full geometry, the curve was fit to points divided by the geometry kernel's factor
  //  (MakeDrfCalc::intrinsicFitPoints), not the flat disk; draw them the same way, or near-field
  //  points sit off the curve they were fit to.
  std::vector<DataPoint> data = input.points;
  if( !input.showUnusedPoints )
    data.erase( std::remove_if( begin(data), end(data), []( const DataPoint &d ){ return !d.used_in_fit; } ),
                end(data) );
  if( !geom.fixedGeometry && geom.geometry )
  {
    try
    {
      CeeLoUtils::GeometryKernel kernel( *geom.geometry, 2048, geom.diameter / PhysicalUnits::cm );
      for( DataPoint &d : data )
      {
        if( (d.geometric_factor <= 0.0) && (d.distance >= 0.0f) && (d.energy > 0.0f) )
          d.geometric_factor = kernel.intrinsicFactor( d.energy, d.distance / PhysicalUnits::cm );
      }
    }catch( std::exception & )
    {
      //Fall back to the flat disk for any point not done
    }
  }//if( a full geometry )

  const bool far_field = ((fit.geometryType == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
                          || (fit.geometryType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute));
  const float detDiam = far_field ? static_cast<float>( geom.diameter ) : -1.0f;
  const float setback = static_cast<float>( geom.setback );

  float lower = fit.lowerEnergy, upper = fit.upperEnergy;
  if( !(upper > lower) )
  {
    float mindata = 0.0f, maxdata = 0.0f;
    if( measured_range( data, mindata, maxdata ) )
    {
      lower = mindata;
      upper = maxdata;
    }else
    {
      lower = 0.0f;
      upper = 3000.0f;
    }
  }//if( no energy range given )

  const float chartLower = std::max( 0.0f, 10.0f * std::round( 0.1f*(lower - 6.0f) ) );
  const float chartUpper = 10.0f * std::round( 0.1f*(upper + 6.0f) );

  chart.setDataPoints( data, detDiam, setback, chartLower, chartUpper );

  const auto units = fit.effInMeV ? EqnEnergyUnits::MeV : EqnEnergyUnits::keV;

  FwhmCoefType fwhmEqnType = FwhmCoefType::Gadras;
  bool have_fwhm = !fit.fwhm.coefs.empty();
  switch( fit.fwhmForm )
  {
    case DetectorPeakResponse::kGadrasResolutionFcn:   fwhmEqnType = FwhmCoefType::Gadras;                 break;
    case DetectorPeakResponse::kSqrtEnergyPlusInverse: fwhmEqnType = FwhmCoefType::SqrtEnergyPlusInverse;  break;
    case DetectorPeakResponse::kConstantPlusSqrtEnergy:fwhmEqnType = FwhmCoefType::ConstantPlusSqrtEnergy; break;
    case DetectorPeakResponse::kSqrtPolynomial:        fwhmEqnType = FwhmCoefType::SqrtEqn;                break;
    case DetectorPeakResponse::kNumResolutionFnctForm: have_fwhm = false;                                  break;
  }//switch( fit.fwhmForm )

  if( have_fwhm )
    chart.setFwhmCoefficients( fit.fwhm.coefs, fit.fwhm.uncerts, fwhmEqnType, units );

  // The equation is one element's; drawn for the whole detector, like the points, by folding the
  //  multiple into the constant term of exp( sum c_i ln(E)^i ) - which leaves the coefficient
  //  covariance as it is.
  vector<float> eqn_coefs = fit.eff.coefs;
  if( !eqn_coefs.empty() && (geom.efficiencyMultiple > 0.0) && (geom.efficiencyMultiple != 1.0) )
    eqn_coefs[0] += static_cast<float>( std::log( geom.efficiencyMultiple ) );
  chart.setEfficiencyCoefficients( eqn_coefs, fit.eff.uncerts, fit.eff.covRowMajor, fit.eff.covEnergy, units );

  chart.showFwhmPoints( input.showFwhm );
  chart.prepareLayout( width, height );

  WPainter p( &device );
  if( margin > 0.0 )
    p.translate( margin, margin );
  chart.paint( p, WRectF(0.0, 0.0, width, height) );
  p.end();
}//void paintFitImage(...)


void MakeDrfChart::paintEvent( Wt::WPaintDevice *device )
{
  // The strip, and any off-scale lane, follow the data as well as the size
  if( device )
    prepareLayout( device->width().toPixels(), device->height().toPixels() );

  Wt::Chart::WCartesianChart::paintEvent( device );
}//void paintEvent( Wt::WPaintDevice *paintDevice )


void MakeDrfChart::setFwhmCoefficients( const std::vector<float> &coeffs,
                                        const std::vector<float> &uncerts,
                                        const FwhmCoefType eqnType,
                                        const EqnEnergyUnits units )
{
  m_fwhmCoefs = coeffs;
  m_fwhmCoefUncerts = uncerts;
  m_fwhmEqnType = eqnType;
  m_fwhmEnergyUnits = units;
  updateFwhmEquationToModel();
  updateYAxisRange();
}//void setFwhmCoefficients( const std::vector<double> &coeffs )


void MakeDrfChart::setEfficiencyCoefficients( const std::vector<float> &coeffs,
                                              const std::vector<float> &uncerts,
                                              const std::vector<double> &covariance,
                                              const double cov_energy,
                                              const EqnEnergyUnits units )
{
  m_efficiencyCoefs = coeffs;
  m_efficiencyCoefUncerts = uncerts;
  m_efficiencyCoefCov = covariance;
  m_efficiencyCovEnergy = cov_energy;
  m_efficiencyEnergyUnits = units;
  updateEffEquationToModel();
  updateYAxisRange();
}//void setEfficiencyCoefficients( const std::vector<double> &coeffs )


void MakeDrfChart::setDataPoints( const std::vector<MakeDrfChart::DataPoint> &datapoints,
                                  const float det_diameter,
                                  const float det_setback,
                                  const float lower_energy, const float upper_energy )
{
  m_datapoints = datapoints;
  m_det_diameter = det_diameter;
  m_det_setback = det_setback;
  
  const bool update_xrange = ((lower_energy != m_det_lower_energy) || (upper_energy != m_det_upper_energy));
  
  if( update_xrange )
  {
    m_det_lower_energy = lower_energy;
    m_det_upper_energy = upper_energy;
    
    updateEqnEnergyToModel();
    updateEffEquationToModel();
    updateFwhmEquationToModel();
    
    axis(Chart::Axis::X).setRange( lower_energy, upper_energy );
  }//if( energy range changed )

  updateDataToModel();

  if( det_diameter > 0.0 )
    axis(Chart::Axis::Y).setTitle( chart_text("md-geom-intrinsic-eff", "Intrinsic Eff.") );
  else
    axis(Chart::Axis::Y).setTitle( chart_text("Efficiency", "Efficiency") );
  
  if( update_xrange )
    m_xRangeChanged.emit(m_det_lower_energy,m_det_upper_energy);
  
  updateYAxisRange();
}//void setDataPoints(...)


const std::vector<MakeDrfChart::DataPoint> &MakeDrfChart::currentDataPoints() const
{
  return m_datapoints;
}


float MakeDrfChart::currentDiameter() const
{
  return m_det_diameter;
}

void MakeDrfChart::showFwhmPoints( const bool show )
{
  m_showFwhm = show;
  series(sm_data_fwhm_col).setHidden( !show );
  series(sm_equation_fwhm_col).setHidden( !show );
  axis(Chart::Axis::Y2).setVisible( show );
  setPlotAreaPadding( (show ? 55 : 10), Wt::Side::Right );
}//void showFwhmPoints( const bool show )


void MakeDrfChart::showEfficiencyPoints( const bool show )
{
  m_showEfficiency = show;
  series(sm_data_eff_col).setHidden( !show );
  series(sm_equation_eff_col).setHidden( !show );
  axis(Chart::Axis::Y1).setVisible( show );
  setPlotAreaPadding( (show ? 55 : 10), Wt::Side::Left );
}//void showEfficiencyPoints( const bool show )


void MakeDrfChart::setXRange( double lower, double upper )
{
  if( upper < lower )
    std::swap( lower, upper );
  
  if( fabs(lower-upper) < 1.0 || IsNan(lower) || IsNan(upper) || IsInf(lower) || IsInf(upper) )
    return;
  
  axis(Chart::Axis::X).setRange( lower, upper );
  updateYAxisRange();
}//void setXRange( double lower, upper )


Wt::Signal<double,double> &MakeDrfChart::xRangeChanged()
{
  return m_xRangeChanged;
}
