#ifndef MakeDrfChart_h
#define MakeDrfChart_h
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

#include <Wt/WColor.h>
#include <Wt/Chart/WCartesianChart.h>

#include "InterSpec/MakeDrfCalc.h"


struct ColorTheme;

class MakeDrfChart : public Wt::Chart::WCartesianChart
{
public:
  
  /** Units efficiency and FWHM equation coefficients are given in. */
  enum class EqnEnergyUnits{ keV, MeV };
  
  /** Fwhm equation type; equivalent to DetectorPeakResponse::ResolutionFnctForm
   but redifined here to not have to include that header.
   */
  enum class FwhmCoefType{ Gadras, SqrtEnergyPlusInverse, SqrtEqn, ConstantPlusSqrtEnergy };
  
  /** A peak's efficiency point, as drawn on the chart (see MakeDrfCalc::EffDataPoint). */
  using DataPoint = MakeDrfCalc::EffDataPoint;

  /** Everything #paintFitImage draws: the efficiency curve and the points it was fit to (with the
   residual strip under them, when the points have residuals), and the FWHM.
   */
  struct FitImageInput
  {
    /** The efficiency fit (the coefficients are one element's - #geometry's multiple is folded
     back in to draw the whole detector), the FWHM fit, and the measured energy range. */
    MakeDrfCalc::FitResults fit;

    /** How the detector was described: puts the points on the curve's footing (the flat disk, or a
     full geometry's kernel factor), and gives the efficiency multiple. */
    MakeDrfCalc::GeometryChoice geometry;

    /** The points, with their residuals (MakeDrfCalc::efficiencyResiduals) filled in. */
    std::vector<MakeDrfCalc::EffDataPoint> points;

    bool showFwhm = true;

    /** Whether the points the curve was not fit to (EffDataPoint::used_in_fit false) are drawn;
     see PLOT_UNUSED_EFF_POINTS (DrfChart.h). */
    bool showUnusedPoints = true;

    /** Colors; InterSpec's default (light) colors when null. */
    std::shared_ptr<const ColorTheme> theme;

    /** Pixels left clear around the chart, for an image that stands on its own: the outermost
     axis labels reach a little past the chart's own rectangle. */
    double margin = 0.0;
  };//struct FitImageInput

  /** Paints the efficiency chart of a fit (curve, points, residual strip, and the FWHM if asked
   for) filling `device`; for the Make Detector Response reference sheet, and for chart images made
   on the server (see SpectrumChartImage::renderImage).  Needs a `Wt::WApplication` only for
   translated text.
   */
  static void paintFitImage( Wt::WPaintDevice &device, const FitImageInput &input );
  
public:
  MakeDrfChart();
  virtual ~MakeDrfChart();
  virtual void paint( Wt::WPainter &painter,
                     const Wt::WRectF &rectangle = Wt::WRectF() ) const;
  virtual void paintEvent( Wt::WPaintDevice *paintDevice );
  
  virtual void layoutSizeChanged( int width, int height );
  
  /** Set the coefficients to draw the FWHM response with.
      Setting with zero coefficients will remove line from chart.
  */
  void setFwhmCoefficients( const std::vector<float> &coeffs,
                            const std::vector<float> &uncerts,
                            const FwhmCoefType eqnType,
                            const EqnEnergyUnits units  );
  
  
  /** Set the coefficients to draw the detector efficiency response with.
      Setting with zero coefficients will remove line from chart.
      The uncertainty band is drawn only when the coefficient covariance (row-major) is given; see
      MakeDrfFit::EffFitResult for it and `cov_energy`.
   */
  void setEfficiencyCoefficients( const std::vector<float> &coeffs,
                                  const std::vector<float> &uncerts,
                                  const std::vector<double> &covariance,
                                  const double cov_energy,
                                  const EqnEnergyUnits units );
  
  /**
   */
  void setDataPoints( const std::vector<DataPoint> &datapoints,
                      const float det_diameter,
                      const float det_setback,
                      const float det_low_energy, const float det_up_energy );
  
  /** Returns the current data points. */
  const std::vector<DataPoint> &currentDataPoints() const;
  float currentDiameter() const;
  
  /** Sets whether the FWHM data points and equation should be shown. */
  void showFwhmPoints( const bool show );
  
  /** Sets whether the efficiecncy data points and equation should be shown. */
  void showEfficiencyPoints( const bool show );
  
  /** Set the displayed x-range, in keV. */
  void setXRange( double lower, double upper );

  /** Colors to draw with; InterSpec's default (light) colors when null.  A chart in a session
   follows the session's color theme on its own; this is for charts drawn off-screen.
   */
  void setColorTheme( std::shared_ptr<const ColorTheme> theme );

  /** Sets the plot-area padding (and so the residual strip's room under the plot) for a chart of
   the given size, in pixels.  Called on resize, and by #paintFitImage before painting.
   */
  void prepareLayout( const double width, const double height );
  
  /** Emitted when the x-range changes due to data; not emitted when setXRange
     called.
   */
  Wt::Signal<double,double> &xRangeChanged();
  
protected:
  void updateYAxisRange();
  void updateDataToModel();
  void updateEqnEnergyToModel();
  void updateEffEquationToModel();
  void updateFwhmEquationToModel();
  
  void updateColorTheme( std::shared_ptr<const ColorTheme> theme );

  /** If any point has a residual to show (and efficiency is shown). */
  bool haveResiduals() const;

  /** Draws the residual strip under `plotArea`, its axes, and the energy labels under it;
   returns whether any point was off its scale. */
  bool paintResidualStrip( Wt::WPainter &painter, const Wt::WRectF &plotArea ) const;

  /** Draws the points not used in the fit (hollow), and any off-scale point at the plot's edge. */
  void paintUnusedAndOffScale( Wt::WPainter &painter, const Wt::WRectF &plotArea, bool &anyUnused,
                               bool &anyOffScale ) const;

  /** Draws the key explaining hollow and off-scale markers, at the right of `area`'s top. */
  void paintMarkerKey( Wt::WPainter &painter, const Wt::WRectF &area, const bool anyUnused,
                       const bool anyOffScale ) const;

  /** The plot area for a chart `width` x `height` pixels, from the padding. */
  Wt::WRectF plotAreaFor( const double width, const double height ) const;

  float m_det_diameter;
  float m_det_setback;
  float m_det_lower_energy;
  float m_det_upper_energy;
  std::vector<DataPoint> m_datapoints;  //probably dont need this, but whtaever for now
  
  /** Energy units equation for FWHM is given in.  */
  EqnEnergyUnits m_fwhmEnergyUnits;
  
  /** We are currently using a GADRAS style FWHM equation with exactly three
      coefficients, so this vector should have either zero or three entries.
   */
  std::vector<float> m_fwhmCoefs;
  
  std::vector<float> m_fwhmCoefUncerts;
  
  /** Energy units equation for detector efficiency is given in.  */
  EqnEnergyUnits m_efficiencyEnergyUnits;
  
  /** Coefficients for intrinsic efficiency formula.
      E.x., exp( a + log(energy)^1 + log(energy)^2 + ...
   */
  std::vector<float> m_efficiencyCoefs;
  
  std::vector<float> m_efficiencyCoefUncerts;

  /** Row-major covariance of #m_efficiencyCoefs; empty if not known (then no band is drawn). */
  std::vector<double> m_efficiencyCoefCov;

  /** See MakeDrfFit::EffFitResult::covEnergy. */
  double m_efficiencyCovEnergy;
  
  FwhmCoefType m_fwhmEqnType;
  
  Wt::Signal<double,double> m_xRangeChanged;
  
  Wt::WBrush m_chartMarginBrush;
  Wt::WPen m_textPen;

  /** The color of the axes (and of the residual strip's frame, zero line, and band). */
  Wt::WColor m_axisColor;

  /** Height, in pixels, of the residual strip under the plot area; zero when not shown. */
  double m_stripHeight;

  /** Whether the efficiency curve and points are shown (see #showEfficiencyPoints). */
  bool m_showEfficiency;

  /** Whether the FWHM is shown (see #showFwhmPoints). */
  bool m_showFwhm;

  /** Drawn only as an image (#paintFitImage): no tooltips, which the chart would otherwise make
   into areas of the widget - needing a `WApplication`, and of no use in an image. */
  bool m_imageOnly;
};//class MakeDrfChart

/** MakeDrfChart need resize() explicitly called when its size changes, and
   its not happening when placed directly into the WGridLayout, so this class
   just does that explicitly
 */
class DrfChartHolder : public Wt::WContainerWidget
{
  MakeDrfChart *m_chart;
  
public:
  DrfChartHolder( std::unique_ptr<MakeDrfChart> chart );
  virtual ~DrfChartHolder();
  virtual void layoutSizeChanged(int width, int height);
};//class DrfChartHolder

#endif  //MakeDrfChart_h
