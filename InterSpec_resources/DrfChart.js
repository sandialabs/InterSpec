// Requires: DetectorPeakResponseJS.js

// Format a single value with `sigFigs` significant figures, choosing the
// shorter of fixed (toPrecision) and scientific (toExponential) notation,
// with ties broken in favour of scientific to avoid leading-zero clutter.
function drfChartFormatSigFigs(d, sigFigs) {
  if (d === 0) return "0";
  const absD = Math.abs(d);
  if ((absD > 1.0) && (absD < 1.0e5)) {
    // For moderate values above 1, plain fixed notation is compact enough; past that toFixed()
    // gives long strings of digits (and, from 1e21, every digit of an exponent form).
    const decimalPlaces = Math.max(0, sigFigs - Math.floor(Math.log10(absD)) - 1);
    return d.toFixed(decimalPlaces);
  }
  const sci = d.toExponential(sigFigs - 1);
  const fix = d.toPrecision(sigFigs);
  return fix.length < sci.length ? fix : sci;
}

// Compute the [min, max] domain for the left (efficiency) Y-axis.
// When the efficiency is flat (min === max), use [0, value * 1.1] so the
// line is visible and the axis has a sensible scale.  Otherwise add 10%
// padding above and below, clamping the minimum to 0.
// Curves are not drawn below this energy; a fit extrapolated towards 0 keV is meaningless, and a
//  high-order polynomial can be off by many orders of magnitude there.
const DRF_CHART_MIN_CURVE_KEV = 10;

function drfChartEfficiencyDomain(extent) {
  const lo = extent[0], hi = extent[1];
  if (lo === hi) {
    // Flat line: anchor at zero, show 10% headroom above the value.
    return [0, hi > 0 ? hi * 1.1 : 1];
  }
  const pad = (hi - lo) * 0.1;
  return [Math.max(0, lo - pad), hi + pad];
}

// A fraction as a signed percent for the residual strip: "+5%", "-12.5%", "0".
function drfChartPercent(f) {
  const pct = 100 * f;
  if (Math.abs(pct) < 1e-9) return "0";
  const sign = pct > 0 ? "+" : "\u2212";
  const a = Math.abs(pct);
  const txt = (a >= 10 || Math.abs(a - Math.round(a)) < 1e-6) ? a.toFixed(0) : a.toFixed(1);
  return sign + txt + "%";
}

// The smallest of 1, 2, 5 x 10^n that is at least v (> 0).
function drfChartNiceCeil(v) {
  const decade = Math.pow(10, Math.floor(Math.log10(v)));
  const ms = [1, 2, 5, 10];
  for (let i = 0; i < ms.length; ++i)
    if (ms[i] * decade >= v * (1 - 1e-9)) return ms[i] * decade;
  return 10 * decade;
}

// Whether a point has a residual (computed by the server; the chart never computes one).
function drfChartHasResidual(p) {
  return (typeof p.res === "number") && isFinite(p.res);
}

// SVG path of a triangle with its tip at (x,y), pointing up (or down).
function drfChartTriangle(x, y, up, size) {
  const dy = up ? size : -size;
  return `M${x},${y}L${x - 0.6*size},${y + dy}L${x + 0.6*size},${y + dy}Z`;
}

DrfChart = function (elem, options) {
  const self = this;
  
  this.chart = typeof elem === "string" ? document.getElementById(elem) : elem;
  this.options = options ? options : {};
  
  // Set default margins
  if (!this.options.margins)
    this.options.margins = {};
  if (typeof this.options.margins.top !== "number")
    this.options.margins.top = 5;
  if (typeof this.options.margins.right !== "number")
    this.options.margins.right = 50; // Extra space for right Y axis (when present)
  if (typeof this.options.margins.bottom !== "number")
    this.options.margins.bottom = 40;
  if (typeof this.options.margins.left !== "number")
    this.options.margins.left = 3; // px from SVG left edge to "Efficiency" title centre
  // computedLeft is derived dynamically from title + tick label widths; seed
  // it from margins.left so updateDimensions() has a valid value before the
  // first adjustLeftMargin() call.
  if (typeof this.options.margins.computedLeft !== "number")
    this.options.margins.computedLeft = 60;  // replaced by adjustLeftMargin() after first render

  // The residual strip under the efficiency plot: shown when any measured point has a residual.
  //  `chartAreaHeight` is the efficiency plot's height; the strip adds `pullGap + pullHeight` below it.
  this.pullGap = 0;
  this.pullHeight = 0;
  this.pullPending = false;     // a new fit (and so residuals) is on its way: keep the strip's room
  this.pullLabelWidth = 0;      // widest strip tick label, for the left margin
  this.mainOffScale = false;    // an unused point is off the efficiency axis (drawn at its edge)

  // Initialize chart dimensions
  this.updateDimensions();

  // Wt re-emits every JavaScript member when it recreates a widget's DOM, so this constructor can
  //  run again on an element that already holds our SVG and tooltip.  Clear them rather than
  //  stacking a second set on top of the first.
  d3.select(this.chart).selectAll("svg,div.DrfChartTooltip").remove();

  // Setup the tooltip
  this.tooltip = d3.select(this.chart).append("div")
    .attr("class", "DrfChartTooltip")
    .style("opacity", 0);

  // Create the SVG
  this.svg = d3.select(this.chart)
    .append("svg")
    .attr("width", "100%")
    .attr("height", "100%")
    .attr("class", "DrfChart");

  // Create the chart area
  this.chartArea = this.svg.append("g")
    .attr("transform", `translate(${this.options.margins.computedLeft}, ${this.options.margins.top})`);
    
  // Add chart area background rectangle (will be sized properly later)
  this.chartAreaBg = this.chartArea.append("rect")
    .attr("class", "chart-area")
    .attr("x", 0)
    .attr("y", 0);

  // Initialize scales
  this.xScale = d3.scale.linear()
    .domain([0, 3000])
    .range([0, this.chartAreaWidth]);
    
  this.efficiencyScale = d3.scale.linear()
    .domain([0, 1])
    .range([this.chartAreaHeight, 0]);
    
  this.fwhmScale = d3.scale.linear()
    .domain([0, 10])
    .range([this.chartAreaHeight, 0]);

  // Create axes
  this.xAxis = d3.svg.axis()
    .scale(this.xScale)
    .orient("bottom")
    .tickFormat(d => `${d.toFixed(0)}`);

  this.leftYAxis = d3.svg.axis()
    .scale(this.efficiencyScale)
    .orient("left")
    .tickFormat(d => drfChartFormatSigFigs(d, 2));

  this.rightYAxis = d3.svg.axis()
    .scale(this.fwhmScale)
    .orient("right")
    .tickFormat(d => {
      if (d === 0) return "0";
      if (d <= 10.0) return d.toFixed(1);
      return d.toFixed(0);
    });

  // Add axes to chart
  this.xAxisGroup = this.chartArea.append("g")
    .attr("class", "x-axis")
    .attr("transform", `translate(0, ${this.xAxisY()})`)
    .call(this.xAxis);

  this.leftYAxisGroup = this.chartArea.append("g")
    .attr("class", "y-axis left")
    .call(this.leftYAxis);

  this.rightYAxisGroup = this.chartArea.append("g")
    .attr("class", "y-axis right")
    .attr("transform", `translate(${this.chartAreaWidth}, 0)`)
    .call(this.rightYAxis);

  // Add axis labels
  this.xAxisLabel = this.svg.append("text")
    .attr("class", "axis-label x-axis-label")
    .attr("text-anchor", "middle")
    .attr("x", this.options.margins.computedLeft + this.chartAreaWidth / 2)
    .attr("y", this.svg.node().getBoundingClientRect().height - 5)
    .text("Energy (keV)");

  this.leftYAxisLabel = this.svg.append("text")
    .attr("class", "axis-label y-axis-label left")
    .attr("text-anchor", "middle")
    .attr("transform", "rotate(-90)")
    .attr("x", -(this.options.margins.top + this.chartAreaHeight / 2))
    .attr("y", 15)   // will be recomputed by adjustLeftMargin()
    .text("Efficiency");

  this.rightYAxisLabel = this.svg.append("text")
    .attr("class", "axis-label y-axis-label right")
    .attr("text-anchor", "middle")
    .attr("transform", "rotate(90)")
    .attr("x", this.options.margins.top + this.chartAreaHeight / 2)
    .attr("y", -(this.svg.node().getBoundingClientRect().width - 15))
    .text("FWHM (keV)");

  // Initialize line generators
  this.efficiencyLine = d3.svg.line()
    .x(d => this.xScale(d.energy))
    .y(d => this.clampedY(this.efficiencyScale, d.efficiency));

  this.fwhmLine = d3.svg.line()
    .x(d => this.xScale(d.energy))
    .y(d => this.clampedY(this.fwhmScale, d.fwhm));

  // Filled envelope showing +-1 fractional-uncertainty around the efficiency line.
  this.effUncertArea = d3.svg.area()
    .x(d => this.xScale(d.energy))
    .y0(d => this.clampedY(this.efficiencyScale, d.lower))
    .y1(d => this.clampedY(this.efficiencyScale, d.upper));

  // Create clipping path for chart area
  this.chartArea.append("defs")
    .append("clipPath")
    .attr("id", "drfchart-clip-" + this.chart.id)
    .append("rect")
    .attr("x", 0)
    .attr("y", 0)
    .attr("width", this.chartAreaWidth)
    .attr("height", this.chartAreaHeight);

  // Create group for clipped content
  this.plotGroup = this.chartArea.append("g")
    .attr("clip-path", "url(#drfchart-clip-" + this.chart.id + ")");

  // Shading of the energy regions outside the measured data (drawn under everything).
  this.dataRangeGroup = this.plotGroup.append("g")
    .attr("class", "drf-data-range");

  // Group for the per-angle response curves + uncertainty bands (drawn under
  // the flat efficiency/FWHM lines).
  this.angleGroup = this.plotGroup.append("g")
    .attr("class", "drf-angle-series");

  // Efficiency uncertainty bands, drawn under the efficiency line.  Two of them: the wider one is
  // the total the analysis propagates, the inner one only the part this detector's own data
  // supports - the difference is the ad hoc model envelope of whatever model answers the query.
  this.effUncertModelBandPath = this.plotGroup.append("path")
    .attr("class", "drf-eff-uncert-band drf-eff-uncert-band-model")
    .style("display", "none");
  this.effUncertBandPath = this.plotGroup.append("path")
    .attr("class", "drf-eff-uncert-band")
    .style("display", "none");

  // A second detector to compare against (e.g., the one in use), drawn dashed under the main curves.
  this.refEffPath = this.plotGroup.append("path")
    .attr("class", "efficiency-line drf-ref-line")
    .style("display", "none");
  this.refFwhmPath = this.plotGroup.append("path")
    .attr("class", "fwhm-line drf-ref-line")
    .style("display", "none");

  // Add paths for lines
  this.efficiencyPath = this.plotGroup.append("path")
    .attr("class", "efficiency-line")
    .style("fill", "none")
    .style("stroke-width", "2px");

  this.fwhmPath = this.plotGroup.append("path")
    .attr("class", "fwhm-line")
    .style("fill", "none")
    .style("stroke-width", "2px");

  // Measured data points (efficiency markers + error bars, FWHM markers), drawn over the lines.
  this.effPointsGroup = this.plotGroup.append("g")
    .attr("class", "drf-eff-points");
  this.fwhmPointsGroup = this.plotGroup.append("g")
    .attr("class", "drf-fwhm-points");
  this.dataPoints = null;       // the points drawn: allDataPoints, less those not fit to unless showUnused
  this.allDataPoints = null;    // [{e,eff,effSig,fwhm,fwhmSig,label,color,fit,res,resSig,pull}] or null
  this.showUnused = true;       // draw the points the curve was not fit to (fit:0)

  // Off-scale markers (points not used in the fit that lie off the efficiency axis), drawn at the
  //  plot's edge, unclipped.
  this.mainOffScaleGroup = this.chartArea.append("g")
    .attr("class", "drf-offscale");

  // The residual strip: (data/fit - 1) of each point, with the fit's own band around zero.
  this.pullGroup = this.chartArea.append("g")
    .attr("class", "drf-pull-strip")
    .style("display", "none");
  this.pullBg = this.pullGroup.append("rect")
    .attr("class", "chart-area");
  this.pullGroup.append("defs")
    .append("clipPath")
    .attr("id", "drfchart-pull-clip-" + this.chart.id)
    .append("rect")
    .attr("x", 0)
    .attr("y", 0);
  this.pullPlot = this.pullGroup.append("g")
    .attr("clip-path", "url(#drfchart-pull-clip-" + this.chart.id + ")");
  this.pullShadeGroup = this.pullPlot.append("g");
  this.pullBandPath = this.pullPlot.append("path")
    .attr("class", "drf-eff-uncert-band");
  this.pullZeroLine = this.pullPlot.append("line")
    .attr("class", "drf-pull-zero");
  this.pullPointsGroup = this.pullPlot.append("g")
    .attr("class", "drf-pull-points");
  this.pullAxisGroup = this.pullGroup.append("g")
    .attr("class", "y-axis left drf-pull-axis");
  this.pullBaseline = this.pullGroup.append("line")
    .attr("class", "drf-pull-baseline");
  this.pullOffScaleGroup = this.pullGroup.append("g")
    .attr("class", "drf-offscale");
  this.keyGroup = this.chartArea.append("g")
    .attr("class", "drf-marker-key");
  this.pullAxisLabel = this.svg.append("text")
    .attr("class", "axis-label drf-pull-label")
    .attr("text-anchor", "middle")
    .attr("transform", "rotate(-90)")
    .style("display", "none")
    .text("Residual");
  this.showEffPoints = true;
  this.showFwhmPts = true;
  this.dataRange = null;        // [low,high] keV or null
  this.keepZoom = false;        // keep the x-range across setDetectorData calls

  // Legend for the per-angle curves (only shown when response angles are set).
  this.angleLegend = this.chartArea.append("g")
    .attr("class", "drf-angle-legend");

  // Per-angle response visualization state.
  this.responseSeries = null;     // parsed {angles, onAxisSolidAngleFraction, ...} or null
  this.effMode = "absolute";      // "absolute" (per emitted gamma) | "intrinsic"
  // Whether the DRFs FWHM curve (and its right-hand axis) is drawn at all; the response-preview
  // chart in the MC tool turns it off, since FWHM says nothing about the geometry being previewed.
  this.showFwhm = true;
  // Whether the efficiency is drawn; when it is not, the FWHM takes the left-hand axis.
  this.showEff = true;
  this.refDetector = null;        // DetectorPeakResponseJS drawn dashed, or null
  this.refLabel = null;           // its legend text, or null for no legend entry
  this.refLegend = null;          // the <g> of that legend entry
  // Colors for 0, 22.5, 45, 62.5, 90 degrees.
  this.angleColors = ["#1f77b4", "#2ca02c", "#ff7f0e", "#9467bd", "#d62728"];

  // Initialize mouse interaction variables
  this.leftMouseDown = null;
  this.zooming = false;
  
  // Setup mouse interactions
  this.setupMouseInteractions();
  
  // Initialize data storage
  this.data = null;
  this.m_minEnergy = 0;
  this.m_maxEnergy = 3000;
};

DrfChart.prototype.updateDimensions = function() {
  const parentWidth = this.chart.clientWidth;
  const parentHeight = this.chart.clientHeight;
  // Only the right-hand FWHM axis needs the right margin; showing one quantity, there is none.
  const oneQuantity = (this.showFwhm === false) || (this.showEff === false);
  const right = oneQuantity ? Math.min(12, this.options.margins.right) : this.options.margins.right;
  this.chartAreaWidth = Math.max(0, parentWidth - this.options.margins.computedLeft - right);
  const total = Math.max(0, parentHeight - this.options.margins.top - this.options.margins.bottom);

  // The residual strip takes about a quarter of the height, when there is room for it to say anything
  const strip = this.wantPullStrip() && (total >= 150);
  this.pullGap = strip ? 8 : 0;
  this.pullHeight = strip ? Math.round(0.25 * (total - this.pullGap)) : 0;
  this.chartAreaHeight = total - this.pullGap - this.pullHeight;

  // Fewer ticks when the chart is small, so their labels dont run into each other.  (The axes do
  // not exist yet on the first call, from the constructor.)
  if (this.xAxis)
    this.xAxis.ticks(Math.max(2, Math.floor(this.chartAreaWidth / 70)));
  if (this.leftYAxis)
    this.leftYAxis.ticks(Math.max(2, Math.floor(this.chartAreaHeight / 35)));
  if (this.rightYAxis)
    this.rightYAxis.ticks(Math.max(2, Math.floor(this.chartAreaHeight / 35)));
  
  // Update chart area background dimensions if it exists
  if (this.chartAreaBg) {
    this.chartAreaBg
      .attr("width", this.chartAreaWidth)
      .attr("height", this.chartAreaHeight);
  }
};

DrfChart.prototype.setupMouseInteractions = function() {
  const self = this;
  
  // Add mouse interaction to the chart area
  this.chartArea.append("rect")
    .attr("class", "mouse-capture")
    .attr("width", this.chartAreaWidth)
    .attr("height", this.xAxisY())
    .style("fill", "none")
    .style("pointer-events", "all")
    .on("mousedown", function() {
      const mouse = d3.mouse(this);
      self.leftMouseDown = mouse;
      self.zoomStartX = self.xScale.invert(mouse[0]);
      d3.event.preventDefault();
      
      // Add document listeners for mouse move and up
      d3.select(document)
        .on("mousemove.drfzoom", function() { self.handleMouseMove(); })
        .on("mouseup.drfzoom", function() { self.handleMouseUp(); });
    })
    .on("mousemove", function() {
      if (!self.leftMouseDown) {
        self.updateTooltip(d3.mouse(this));
      }
    })
    .on("mouseout", function() {
      self.hideTooltip();
    });
};

DrfChart.prototype.handleMouseMove = function() {
  if (!this.leftMouseDown) return;
  
  const currentMouse = d3.mouse(this.chartArea.select(".mouse-capture").node());
  const startX = this.leftMouseDown[0];
  const currentX = currentMouse[0];
  
  // Determine if zooming in (left to right) or out (right to left)
  const zoomingIn = currentX > startX;
  
  // Update zoom box visual indicator
  this.updateZoomBox(startX, currentX, zoomingIn);
};

DrfChart.prototype.handleMouseUp = function() {
  if (!this.leftMouseDown) return;
  
  const currentMouse = d3.mouse(this.chartArea.select(".mouse-capture").node());
  const startX = this.leftMouseDown[0];
  const currentX = currentMouse[0];
  
  // Remove zoom box and text
  this.chartArea.select(".zoom-box").remove();
  this.chartArea.select(".zoom-text").remove();
  
  const startEnergy = this.xScale.invert(startX);
  const endEnergy = this.xScale.invert(currentX);
  
  // Determine if zooming in or out
  const zoomingIn = currentX > startX;
  
  if (Math.abs(currentX - startX) > 5) { // Minimum drag distance
    if (zoomingIn) {
      // Zoom in to the selected range
      this.setXAxisRange(Math.min(startEnergy, endEnergy), Math.max(startEnergy, endEnergy));
    } else {
      // Zoom out
      this.zoomOut();
    }
  }
  
  // Clean up
  this.leftMouseDown = null;
  this.zoomStartX = null;
  
  // Remove document listeners
  d3.select(document)
    .on("mousemove.drfzoom", null)
    .on("mouseup.drfzoom", null);
};

DrfChart.prototype.updateZoomBox = function(startX, currentX, zoomingIn) {
  const minX = Math.min(startX, currentX);
  const width = Math.abs(currentX - startX);
  
  let zoomBox = this.chartArea.select(".zoom-box");
  let zoomText = this.chartArea.select(".zoom-text");
  
  if (zoomBox.empty()) {
    zoomBox = this.chartArea.append("rect")
      .attr("class", "zoom-box")
      .style("stroke-width", 1);
      
    zoomText = this.chartArea.append("text")
      .attr("class", "zoom-text chartLineText")
      .style("text-anchor", "middle")
      .style("dominant-baseline", "middle")
      .style("pointer-events", "none");
  }
  
  // Apply appropriate CSS class and text
  if (zoomingIn) {
    zoomBox.attr("class", "zoom-box leftbuttonzoombox");
    zoomText.text("Zoom In");
  } else {
    zoomBox.attr("class", "zoom-box leftbuttonzoomoutboxy");
    zoomText.text("Zoom Out");
  }
  
  zoomBox
    .attr("x", minX)
    .attr("y", 0)
    .attr("width", width)
    .attr("height", this.chartAreaHeight);
    
  // Position text in center of zoom box
  zoomText
    .attr("x", minX + width / 2)
    .attr("y", this.chartAreaHeight / 2)
    .style("visibility", width > 50 ? "visible" : "hidden"); // Hide text if box too small
};

DrfChart.prototype.setXAxisRange = function(minEnergy, maxEnergy) {
  // Update energy range
  this.m_minEnergy = minEnergy;
  this.m_maxEnergy = maxEnergy;
  
  // Update x scale domain
  this.xScale.domain([minEnergy, maxEnergy]);
  
  // Update x axis
  this.xAxisGroup.call(this.xAxis);
  
  // Update y axis ranges based on visible data
  this.updateYAxisRanges();
  
  // Update efficiency line
  this.updateEfficiencyLine();

  // Update FWHM line if available
  this.updateFwhmLine();

  // Update the per-angle response curves
  this.updateAngleSeries();

  this.updateDataPoints();
  this.updateDataRangeShading();
};

DrfChart.prototype.zoomOut = function() {
  // Zoom all the way out to show the full data range
  let minEnergy = 50;
  let maxEnergy = 3000;
  
  // Use detector extent if available
  if (this.detector) {
    const extent = this.detector.getEnergyExtent();
    minEnergy = extent[0];
    maxEnergy = extent[1];
  }

  // ...widened to include the measured points (with a little margin)
  const pe = this.pointEnergyExtent();
  if (pe) {
    const pad = 0.03 * (pe[1] - pe[0]);
    if (!this.detector) { minEnergy = pe[0] - pad; maxEnergy = pe[1] + pad; }
    else { minEnergy = Math.min(minEnergy, pe[0] - pad); maxEnergy = Math.max(maxEnergy, pe[1] + pad); }
    minEnergy = Math.max(0, minEnergy);
  }
  
  this.setXAxisRange(minEnergy, maxEnergy);
};

DrfChart.prototype.updateYAxisRanges = function() {
  if (!this.data || this.data.length === 0) return;
  
  const xDomain = this.xScale.domain();
  const visibleData = this.data.filter(d => 
    d.energy >= xDomain[0] && d.energy <= xDomain[1]
  );
  
  if (visibleData.length === 0) return;

  // Update efficiency scale (skipped in angle mode: updateAngleSeries owns the
  // logarithmic efficiency axis there).
  if (!this.responseSeries) {
    const efficiencyExtent = d3.extent(visibleData, d => d.efficiency);
    if (efficiencyExtent[0] !== undefined && efficiencyExtent[1] !== undefined) {
      this.setEfficiencyDomain( drfChartEfficiencyDomain(efficiencyExtent) );
      this.leftYAxisGroup.call(this.leftYAxis);
      this.adjustLeftMargin();
    }
  }

  // Update FWHM scale if we have FWHM data
  if (this.showFwhm !== false && this.fwhmData && this.fwhmData.length > 0) {
    const visibleFwhmData = this.fwhmData.filter(d => 
      d.energy >= xDomain[0] && d.energy <= xDomain[1]
    );
    if (visibleFwhmData.length > 0) {
      const fwhmExtent = d3.extent(visibleFwhmData, d => d.fwhm);
      if (fwhmExtent[0] !== undefined && fwhmExtent[1] !== undefined) {
        const fwhmRange = fwhmExtent[1] - fwhmExtent[0];
        const fwhmPadding = fwhmRange * 0.1;
        this.fwhmScale.domain([
          Math.max(0, fwhmExtent[0] - fwhmPadding),
          fwhmExtent[1] + fwhmPadding
        ]);
        this.rightYAxisGroup.call(this.rightYAxis).style("display", null);
        this.rightYAxisLabel.style("display", null);
      }
    } else {
      this.rightYAxisGroup.style("display", "none");
      this.rightYAxisLabel.style("display", "none");
    }
  } else {
    this.rightYAxisGroup.style("display", "none");
    this.rightYAxisLabel.style("display", "none");
  }
};


DrfChart.prototype.setDetectorData = function(detectorData) {
  if (detectorData) {
    this.detector = new DetectorPeakResponseJS(detectorData);
  } else {
    this.detector = null;
  }
  
  // Start on the detector's initial range (unless the owner asked to keep the zoom); zooming out
  //  goes to its whole extent.
  if (this.detector && !this.keepZoom) {
    const initialRange = this.detector.getInitialEnergyRange();
    this.setXAxisRange(initialRange[0], initialRange[1]);
  }
  
  this.updateEfficiencyLine();
  this.updateFwhmLine();
  this.updateDataPoints();
  this.updateDataRangeShading();
};


// Samples `det[fn](energy)` across the visible energy range, skipping invalid values (and any at or
//  above `maxValue`, if given).  With `ownRange`, only within the detector's own valid range - for a
//  compared-against curve, which would otherwise be extrapolated across the main detector's range.
DrfChart.prototype.sampleCurve = function(det, fn, maxValue, ownRange) {
  const pts = [];
  if (!det) return pts;
  const xDomain = this.xScale.domain().slice();
  xDomain[0] = Math.max(xDomain[0], DRF_CHART_MIN_CURVE_KEV);
  if (!(xDomain[1] > xDomain[0])) return pts;
  if (ownRange) {
    const r = det.getInitialEnergyRange();
    xDomain[0] = Math.max(xDomain[0], r[0]);
    xDomain[1] = Math.min(xDomain[1], r[1]);
    if (!(xDomain[1] > xDomain[0])) return pts;
  }
  const n = Math.max(100, Math.min(600, Math.floor(this.chartAreaWidth / 2)));
  for (let i = 0; i < n; i++) {
    const energy = xDomain[0] + (i / (n - 1)) * (xDomain[1] - xDomain[0]);
    const v = det[fn](energy);
    if (v !== null && isFinite(v) && v >= 0 && !(maxValue && v >= maxValue))
      pts.push({ energy: energy, value: v });
  }
  return pts;
};


DrfChart.prototype.updateEfficiencyLine = function() {
  // The compared-against detector's curve, in the plain efficiency view only.  Its values join the
  //  axis range, so it is drawn after the main curve has set that.
  const angleMode = !!this.responseSeries;
  const showRef = (this.showEff !== false) && !angleMode && this.refDetector && this.refDetector.hasEfficiency();
  const refPoints = showRef
    ? this.sampleCurve(this.refDetector, "efficiency", null, true).map(d => ({ energy: d.energy, efficiency: d.value }))
    : [];

  this.updateMainEfficiencyLine(refPoints);

  if (refPoints.length)
    this.refEffPath.datum(refPoints).attr("d", this.efficiencyLine).style("display", null);
  else
    this.refEffPath.style("display", "none");
  this.refEffPath.classed("drf-ref-labelled", !!this.refLabel);
  this.updateRefLegend(refPoints.length > 0);
};


DrfChart.prototype.updateMainEfficiencyLine = function(refPoints) {
  // In angle mode the flat curve is the angle-flat (far-field / infinite-plane)
  // intrinsic reference; it is only meaningful in the intrinsic view, and the
  // efficiency axis is owned by updateAngleSeries (do not reset it here).
  const angleMode = !!this.responseSeries;
  if ((angleMode && this.effMode === "absolute") || (this.showEff === false)) {
    this.efficiencyPath.style("display", "none");
    this.effUncertBandPath.style("display", "none");
    this.effUncertModelBandPath.style("display", "none");
    return;
  }

  if (!this.detector || !this.detector.hasEfficiency()) {
    this.efficiencyPath.style("display", "none");
    this.effUncertBandPath.style("display", "none");
    this.effUncertModelBandPath.style("display", "none");
    // No curve: the measured points, and any compared-against curve, set the efficiency axis
    let ptExt = this.pointValueExtent("eff");
    if (refPoints.length)
      ptExt = d3.extent((ptExt || []).concat(refPoints.map(d => d.efficiency)));
    // With nothing at all to show, go back to a plain default rather than keep a stale range
    this.setEfficiencyDomain( ptExt ? drfChartEfficiencyDomain(ptExt) : [0, 1] );
    this.leftYAxisGroup.call(this.leftYAxis);
    this.adjustLeftMargin();
    return;
  }

  // Generate efficiency data points
  let efficiencyPoints = [];

  // Get current x-axis domain
  const xDomain = this.xScale.domain();
  const minEnergy = Math.max(xDomain[0], DRF_CHART_MIN_CURVE_KEV);
  const maxEnergy = xDomain[1];
  const numPoints = Math.max(100, Math.min(600, Math.floor(this.chartAreaWidth / 2)));

  // Generate points using the detector class
  for (let i = 0; i < numPoints; i++) {
    const energy = minEnergy + (i / (numPoints - 1)) * (maxEnergy - minEnergy);
    const efficiency = this.detector.efficiency(energy);

    // Skip invalid efficiency values
    if (efficiency === null || !isFinite(efficiency) || efficiency < 0) {
      continue;
    }

    efficiencyPoints.push({ energy: energy, efficiency: efficiency });
  }

  if (efficiencyPoints.length === 0) {
    this.efficiencyPath.style("display", "none");
    this.effUncertBandPath.style("display", "none");
    this.effUncertModelBandPath.style("display", "none");
    return;
  }

  // Build the +-1 fractional-uncertainty envelopes (only in the flat efficiency
  // view; angle mode's flat line is a far-field reference the band wouldn't fit).
  // `bandPoints` is the data-derived part, `modelBandPoints` the total including
  // the model envelope; drawing both says which part of the uncertainty is a
  // measurement of this detector and which is an allowance for the model.
  let bandPoints = [], modelBandPoints = [];
  if (!angleMode && this.detector.hasEffUncert()) {
    const envelope = (d, frac) => {
      const f = (frac !== null && isFinite(frac) && frac > 0) ? frac : 0;
      return { energy: d.energy, lower: Math.max(d.efficiency * (1 - f), 0), upper: d.efficiency * (1 + f) };
    };
    bandPoints = efficiencyPoints.map(d => envelope(d, this.detector.dataFracUncert(d.energy)));
    // Only when there IS a model envelope: for a plain curve DRF the two are the same envelope, and
    // drawing both composites their fill opacities into a darker band than either specifies.
    const anyModel = efficiencyPoints.some(d => this.detector.modelFracUncert(d.energy) > 0);
    if (anyModel)
      modelBandPoints = efficiencyPoints.map(d => envelope(d, this.detector.fracUncert(d.energy)));
  }

  // Update efficiency scale based on the generated points (in angle mode
  // updateAngleSeries owns the efficiency domain).  Include the upper band so
  // the envelope is not clipped off the top of the plot.
  if (!angleMode) {
    // The axis is set only by what is within the energy range of the data points (the curve, its
    //  band, the points, and any compared-against curve); outside it the curve is an extrapolation
    //  that, for a poor or high-order fit, can be wildly off and squash the measured region flat.
    const range = this.pointsFitEnergyExtent() || this.dataRange;
    const inRange = d => !range || ((d.energy >= range[0]) && (d.energy <= range[1]));
    const band = modelBandPoints.length ? modelBandPoints : bandPoints;
    let effValues = efficiencyPoints.filter(inRange).map(d => d.efficiency)
      .concat(band.filter(inRange).map(d => d.upper))
      .concat(refPoints.filter(inRange).map(d => d.efficiency));
    const ptExt = this.pointValueExtent("eff");
    if (ptExt)
      effValues = effValues.concat(ptExt);
    if (!effValues.length)  // e.g., zoomed in away from all the points
      effValues = efficiencyPoints.map(d => d.efficiency);
    const efficiencyExtent = d3.extent(effValues);
    if (efficiencyExtent[0] !== undefined && efficiencyExtent[1] !== undefined) {
      this.setEfficiencyDomain( drfChartEfficiencyDomain(efficiencyExtent) );
      this.leftYAxisGroup.call(this.leftYAxis);
      this.adjustLeftMargin();
    }
  }

  // Draw (or hide) the uncertainty envelopes under the efficiency line; the total goes down first,
  // so the data-derived part sits on top of it.
  if (modelBandPoints.length) {
    this.effUncertModelBandPath.datum(modelBandPoints)
      .attr("d", this.effUncertArea)
      .style("display", null);
  } else {
    this.effUncertModelBandPath.style("display", "none");
  }

  if (bandPoints.length) {
    this.effUncertBandPath.datum(bandPoints)
      .attr("d", this.effUncertArea)
      .style("display", null);
  } else {
    this.effUncertBandPath.style("display", "none");
  }

  // Update the efficiency line (in intrinsic angle mode this is the far-field
  // reference; a non-positive efficiency is not a meaningful reference point).
  if (angleMode)
    efficiencyPoints = efficiencyPoints.filter(d => d.efficiency > 0);
  this.efficiencyPath.datum(efficiencyPoints)
    .attr("d", this.efficiencyLine)
    .classed("drf-far-ref", angleMode)  // dashed far-field reference in angle mode
    .style("display", null);
};


// --- per-angle response visualization --------------------------------------

// Receives the JSON from DetectorPeakResponse::responseAngleSeriesJSON (or null
// to clear).  The efficiency Y-axis stays linear in every mode - the angle curves span
// enough of a range to tempt a log axis, but a log efficiency axis reads badly for the
// side-by-side comparison these curves are for.
DrfChart.prototype.setResponseSeries = function(series) {
  this.responseSeries = (series && series.angles && series.angles.length) ? series : null;

  this.updateEfficiencyLine();  // flat reference (intrinsic) / hidden (absolute)
  this.updateAngleSeries();
};


// Selects intrinsic (per-gamma-striking-face) vs absolute (per-emitted-gamma).
DrfChart.prototype.setEfficiencyMode = function(mode) {
  this.effMode = (mode === "intrinsic") ? "intrinsic" : "absolute";
  this.updateEfficiencyLine();
  this.updateAngleSeries();
};


// Maps a stored {energy,eff,sigma,flagged} pair to the plotted efficiency for
// the current mode (absolute as-sampled; intrinsic = absolute / on-axis solid
// angle fraction).
DrfChart.prototype.anglePlotValue = function(rawEff) {
  if (this.effMode !== "intrinsic")
    return rawEff;
  const f = this.responseSeries ? this.responseSeries.onAxisSolidAngleFraction : 0;
  return (f > 0) ? (rawEff / f) : rawEff;
};


DrfChart.prototype.updateAngleSeries = function() {
  const g = this.angleGroup;

  if (!this.responseSeries) {
    g.selectAll("*").remove();
    this.angleLegend.selectAll("*").remove();
    this.leftYAxisLabel.text(this.showEff === false ? "FWHM (keV)" : "Efficiency");
    return;
  }

  const self = this;
  const xDomain = this.xScale.domain();

  // Build the plotted series (energy, val, lo, hi) within the visible x-range.
  const series = this.responseSeries.angles.map(function(a, idx) {
    const pts = [];
    for (let i = 0; i < a.pairs.length; i++) {
      const p = a.pairs[i];
      if (p.energy < xDomain[0] || p.energy > xDomain[1]) continue;
      const v = self.anglePlotValue(p.eff);
      if (!(v > 0) || !isFinite(v)) continue;
      const s = self.anglePlotValue(p.sigma);
      pts.push({ energy: p.energy, val: v,
                 lo: Math.max(v - s, v * 0.02), hi: v + s, flagged: p.flagged });
    }
    return { thetaDeg: a.thetaDeg, worstFlag: a.worstFlag,
             color: self.angleColors[idx % self.angleColors.length], pts: pts };
  }).filter(s => s.pts.length > 1);

  if (series.length === 0) {
    g.selectAll("*").remove();
    this.angleLegend.selectAll("*").remove();
    return;
  }

  // Efficiency Y-domain over every plotted point (+ its upper band), and the flat
  // far-field reference when it is shown (intrinsic mode).
  let vmin = Infinity, vmax = -Infinity;
  series.forEach(s => s.pts.forEach(function(d){
    vmin = Math.min(vmin, d.val); vmax = Math.max(vmax, d.hi);
  }));
  if (this.effMode === "intrinsic" && this.detector && this.detector.hasEfficiency()) {
    for (let i = 0; i <= 20; i++) {
      const e = xDomain[0] + (i/20)*(xDomain[1]-xDomain[0]);
      const eff = this.detector.efficiency(e);
      if (eff > 0 && isFinite(eff)) { vmin = Math.min(vmin, eff); vmax = Math.max(vmax, eff); }
    }
  }
  if (!isFinite(vmin) || !isFinite(vmax) || vmax <= 0) {
    g.selectAll("*").remove(); this.angleLegend.selectAll("*").remove(); return;
  }
  this.efficiencyScale.domain( drfChartEfficiencyDomain([vmin, vmax]) );
  this.leftYAxis.tickFormat(d => drfChartFormatSigFigs(d, 2));
  this.leftYAxisGroup.call(this.leftYAxis);
  this.leftYAxisLabel.text(this.effMode === "intrinsic"
      ? "Intrinsic efficiency"
      : ("Absolute efficiency @ " + drfChartFormatSigFigs(this.responseSeries.distanceCm, 3) + " cm"));
  this.adjustLeftMargin();

  const line = d3.svg.line()
    .x(d => self.xScale(d.energy))
    .y(d => self.clampedY(self.efficiencyScale, d.val));
  const band = d3.svg.area()
    .x(d => self.xScale(d.energy))
    .y0(d => self.clampedY(self.efficiencyScale, Math.max(d.lo, self.efficiencyScale.domain()[0])))
    .y1(d => self.clampedY(self.efficiencyScale, d.hi));

  // Uncertainty bands (accuracy cue), drawn under the lines.
  const bandSel = g.selectAll("path.drf-angle-band").data(series);
  bandSel.enter().append("path").attr("class", "drf-angle-band");
  bandSel.exit().remove();
  g.selectAll("path.drf-angle-band")
    .attr("d", d => band(d.pts))
    .style("fill", d => d.color)
    .style("stroke", "none")
    .style("opacity", 0.12);

  // Angle lines.
  const lineSel = g.selectAll("path.drf-angle-line").data(series);
  lineSel.enter().append("path").attr("class", "drf-angle-line")
    .style("fill", "none").style("stroke-width", "1.5px");
  lineSel.exit().remove();
  g.selectAll("path.drf-angle-line")
    .attr("d", d => line(d.pts))
    .style("stroke", d => d.color);

  this.updateEfficiencyLine();  // reflow the flat reference onto the new scale
  this.drawAngleLegend(series);
};


DrfChart.prototype.drawAngleLegend = function(series) {
  const lg = this.angleLegend;
  lg.selectAll("*").remove();

  const fmtDeg = d => (Math.abs(d - Math.round(d)) < 0.05) ? d.toFixed(0) : d.toFixed(1);
  const rows = series.map(s => ({
    color: s.color, cls: null,
    text: fmtDeg(s.thetaDeg) + "°" + ((s.worstFlag && s.worstFlag !== "ok") ? " (" + s.worstFlag + ")" : "")
  }));
  // The dashed flat curve (drawn only in the intrinsic view) is the angle-flat
  // far-field / infinite-plane reference; give it a matching dashed swatch.
  if (this.effMode === "intrinsic")
    rows.push({ color: null, cls: "efficiency-line drf-far-ref", text: "far-field (∞)" });

  const x = this.chartAreaWidth - 150, y0 = 6, dy = 14;
  const g = lg.append("g").attr("transform", `translate(${x},${y0})`);
  rows.forEach(function(r, i){
    const row = g.append("g").attr("transform", `translate(0,${i*dy})`);
    const swatch = row.append("line").attr("x1", 0).attr("x2", 16).attr("y1", 4).attr("y2", 4)
      .style("stroke-width", "2px");
    if (r.cls)
      swatch.attr("class", r.cls);          // inherit line color + dash from CSS
    else
      swatch.style("stroke", r.color);
    row.append("text").attr("x", 20).attr("y", 8)
      .attr("class", "drf-angle-legend-text").text(r.text);
  });
};


// Shows or hides the FWHM axis: the right-hand one, or the left-hand one when the efficiency is not
//  drawn (see setShowEfficiency).
DrfChart.prototype.setFwhmAxisVisible = function(visible) {
  if (this.showEff === false) {
    this.rightYAxisGroup.style("display", "none");
    this.rightYAxisLabel.style("display", "none");
    if (visible) {
      this.leftYAxisGroup.call(this.leftYAxis);
      this.adjustLeftMargin();
    }
    return;
  }

  if (visible)
    this.rightYAxisGroup.call(this.rightYAxis);
  this.rightYAxisGroup.style("display", visible ? null : "none");
  this.rightYAxisLabel.style("display", visible ? null : "none");
};


DrfChart.prototype.updateFwhmLine = function() {
  const showRef = (this.showFwhm !== false) && this.refDetector && this.refDetector.hasFwhm();
  const refPoints = showRef
    ? this.sampleCurve(this.refDetector, "fwhm", 9999.9, true).map(d => ({ energy: d.energy, fwhm: d.value }))
    : [];

  // Main curve values, measured FWHM markers and the compared-against curve all set the axis.
  const mainPoints = (this.showFwhm !== false && this.detector && this.detector.hasFwhm())
    ? this.sampleCurve(this.detector, "fwhm", 9999.9).map(d => ({ energy: d.energy, fwhm: d.value }))
    : [];

  let fwhmValues = mainPoints.concat(refPoints).map(d => d.fwhm);
  const ptExt = (this.showFwhm !== false) ? this.pointValueExtent("fwhm") : null;
  if (ptExt)
    fwhmValues = fwhmValues.concat(ptExt);

  const fwhmExtent = d3.extent(fwhmValues);
  if (fwhmExtent[0] !== undefined && fwhmExtent[1] !== undefined) {
    // A little padding; with markers only, at least a fraction of the value (one marker has no range).
    const range = fwhmExtent[1] - fwhmExtent[0];
    const curves = mainPoints.length + refPoints.length;
    const pad = 0.1 * (curves ? range : Math.max(range, 0.1 * fwhmExtent[1]));
    this.fwhmScale.domain([Math.max(0, fwhmExtent[0] - pad), fwhmExtent[1] + pad]);
    this.setFwhmAxisVisible(true);
  } else {
    this.setFwhmAxisVisible(false);
  }

  if (mainPoints.length)
    this.fwhmPath.datum(mainPoints).attr("d", this.fwhmLine).style("display", null);
  else
    this.fwhmPath.style("display", "none");

  if (refPoints.length)
    this.refFwhmPath.datum(refPoints).attr("d", this.fwhmLine).style("display", null);
  else
    this.refFwhmPath.style("display", "none");
};

DrfChart.prototype.updateTooltip = function(mouse) {
  // A measured point under the cursor wins over the curve
  const near = this.nearestDataPoint(mouse, 8);
  if (near) {
    let html = near.label ? `<div>${near.label}</div>` : "";
    html += `<div>Energy: ${near.e.toFixed(1)} keV</div>`;
    if (near.eff > 0) {
      const effStr = near.eff < 0.01 ? near.eff.toExponential(3) : near.eff.toFixed(4);
      const sigStr = (near.effSig > 0) ? ` &plusmn; ${(100*near.effSig/near.eff).toFixed(1)}%` : "";
      html += `<div>Efficiency: ${effStr}${sigStr}</div>`;
    }
    if (near.fwhm > 0) {
      const sigStr = (near.fwhmSig > 0) ? ` &plusmn; ${near.fwhmSig.toFixed(2)}` : "";
      html += `<div>FWHM: ${near.fwhm.toFixed(2)}${sigStr} keV</div>`;
    }
    if (drfChartHasResidual(near)) {
      const sigStr = (near.resSig > 0) ? ` &plusmn; ${(100*near.resSig).toFixed(1)}%` : "";
      html += `<div>Data/fit &minus; 1: ${drfChartPercent(near.res)}${sigStr}</div>`;
      if ((typeof near.pull === "number") && isFinite(near.pull))
        html += `<div>Pull: ${near.pull.toFixed(1)}&sigma;</div>`;
    }
    if (near.fit === 0)
      html += `<div><i>Not used in the fit</i></div>`;
    this.tooltip.html(html)
      .style("left", (d3.event.pageX + 10) + "px")
      .style("top", (d3.event.pageY - 10) + "px")
      .transition().duration(200).style("opacity", 0.9);
    return;
  }

  // Check if we have any data to show (efficiency or FWHM)
  if (!this.detector) return;
  
  const energy = this.xScale.invert(mouse[0]);
  
  // Calculate efficiency using the detector class
  let efficiency = null;
  if (this.showEff !== false && this.detector.hasEfficiency()) {
    efficiency = this.detector.efficiency(energy);
    
    // Validate efficiency value
    if (!isFinite(efficiency) || efficiency < 0) {
      efficiency = null;
    }
  }
  
  // Calculate FWHM using the detector class
  let fwhm = null;
  if (this.showFwhm !== false && this.detector.hasFwhm()) {
    fwhm = this.detector.fwhm(energy);
    
    // Validate FWHM value
    if (!isFinite(fwhm) || fwhm < 0 || fwhm >= 9999.9) {
      fwhm = null;
    }
  }
  
  // Only show tooltip if we have at least one valid value
  if (efficiency === null && fwhm === null) return;
  
  // Show tooltip
  let tooltipContent = `<div>Energy: ${energy.toFixed(1)} keV</div>`;
  if (efficiency !== null) {
    const efficiencyStr = efficiency < 0.01 ? efficiency.toExponential(3) : efficiency.toFixed(4);
    tooltipContent += `<div>Efficiency: ${efficiencyStr}</div>`;

    // The two bands, in words: the total the analysis propagates, and how much of it is a model
    // allowance rather than a measurement of this detector.
    const total = this.detector.hasEffUncert() ? this.detector.fracUncert(energy) : null;
    if (total !== null && isFinite(total) && total > 0) {
      const model = this.detector.modelFracUncert(energy);
      const data = this.detector.dataFracUncert(energy);
      const assumed = this.detector.uncertDataIsAssumed();
      tooltipContent += `<div>Uncertainty: &plusmn;${(100*total).toFixed(1)}%</div>`;
      if (model > 0)
        tooltipContent += `<div>&nbsp;&nbsp;${(100*data).toFixed(1)}% `
                          + (assumed ? "assumed (this detector states none)" : "from data")
                          + `, ${(100*model).toFixed(1)}% model envelope</div>`;
      else if (assumed)
        tooltipContent += `<div>&nbsp;&nbsp;assumed - this detector states no uncertainty</div>`;
    }
  }
  if (fwhm !== null) {
    tooltipContent += `<div>FWHM: ${fwhm.toFixed(2)} keV</div>`;
  }
  
  this.tooltip
    .html(tooltipContent)
    .style("left", (d3.event.pageX + 10) + "px")
    .style("top", (d3.event.pageY - 10) + "px")
    .transition()
    .duration(200)
    .style("opacity", 0.9);
};

DrfChart.prototype.hideTooltip = function() {
  this.tooltip
    .transition()
    .duration(500)
    .style("opacity", 0);
};

DrfChart.prototype.handleResize = function() {
  this.updateDimensions();
  
  // Update scales range (the y scales, with any off-scale lane, in applyMainLanes below)
  this.xScale.range([0, this.chartAreaWidth]);
  
  // Update chart area transform
  this.chartArea.attr("transform", `translate(${this.options.margins.computedLeft}, ${this.options.margins.top})`);
  
  // Update chart area background
  if (this.chartAreaBg) {
    this.chartAreaBg
      .attr("width", this.chartAreaWidth)
      .attr("height", this.chartAreaHeight);
  }
  
  // Update clipping path, and the y scales
  this.chartArea.select("#drfchart-clip-" + this.chart.id + " rect")
    .attr("width", this.chartAreaWidth)
    .attr("height", this.chartAreaHeight);
  this.applyMainLanes();
    
  // Update mouse capture rect
  this.chartArea.select(".mouse-capture")
    .attr("width", this.chartAreaWidth)
    .attr("height", this.xAxisY());
  
  // Update axes
  this.xAxisGroup
    .attr("transform", `translate(0, ${this.xAxisY()})`)
    .call(this.xAxis);
    
  this.rightYAxisGroup
    .attr("transform", `translate(${this.chartAreaWidth}, 0)`)
    .call(this.rightYAxis);
    
  this.leftYAxisGroup.call(this.leftYAxis);
  this.adjustLeftMargin();

  // Update axis labels
  const svgRect = this.svg.node().getBoundingClientRect();
  this.xAxisLabel
    .attr("x", this.options.margins.computedLeft + this.chartAreaWidth / 2)
    .attr("y", svgRect.height - 5);

  this.leftYAxisLabel
    .attr("x", -(this.options.margins.top + this.chartAreaHeight / 2));
    
  this.rightYAxisLabel
    .attr("x", this.options.margins.top + this.chartAreaHeight / 2)
    .attr("y", -(svgRect.width - 15));
  
  // Update efficiency line
  this.updateEfficiencyLine();

  // Update FWHM line
  this.updateFwhmLine();

  // Reflow the per-angle response curves onto the resized scales
  this.updateAngleSeries();

  this.updateDataPoints();
  this.updateDataRangeShading();
};

// Examine all rendered left Y-axis tick labels, find the minimum number of
// significant figures that makes every label string unique, reformat the
// labels in place, and return the maximum rendered text width.
DrfChart.prototype.reformatLeftYAxisLabels = function() {
  const tickNodes = this.leftYAxisGroup.selectAll("text");
  if (tickNodes.empty()) return 0;

  // Collect the numeric values D3 bound to each tick element.
  const values = [];
  tickNodes.each(function(d) { values.push(d); });

  // Find minimum sigFigs (1-6) that produces all-unique label strings.
  let sigFigs = 1;
  for (; sigFigs <= 6; sigFigs++) {
    const labels = values.map(v => drfChartFormatSigFigs(v, sigFigs));
    const unique = new Set(labels);
    if (unique.size === labels.length) break;
  }

  // Apply the chosen formatting and measure the widest result.
  let maxWidth = 0;
  tickNodes.each(function(d) {
    const text = drfChartFormatSigFigs(d, sigFigs);
    d3.select(this).text(text);
    const w = this.getBBox().width;
    if (w > maxWidth) maxWidth = w;
  });

  return maxWidth;
};

// Measure the widest left Y-axis tick label and adjust the left margin so
// labels never overlap the axis line or the "Efficiency" title.  Repositions
// everything that depends on the left margin.
DrfChart.prototype.adjustLeftMargin = function() {
  // Reformat labels with the minimum sig figs needed to keep them distinct,
  // and get back the widest rendered label width.
  const maxLabelWidth = Math.max(this.reformatLeftYAxisLabels(), (this.pullHeight > 0) ? this.pullLabelWidth : 0);

  // Measure the rendered height of the rotated "Efficiency" title; for a
  // rotated text element getBBox().height gives the font cap-height in px.
  // Fall back to 14 if the element isn't in the DOM yet.
  const titleNode = this.leftYAxisLabel.node();
  const titleHeight = titleNode ? Math.ceil(titleNode.getBBox().height) : 14;

  // Space needed from SVG left edge to the chart-area origin:
  //   margins.left – user-set gap from SVG left edge to title text
  //   titleHeight  – rendered height of the rotated "Efficiency" title
  //   maxLabelWidth – widest tick label
  //   tick length (6px) + inner gap (1px) = 1px
  const titleSlot = this.options.margins.left + titleHeight;
  const desiredLeft = titleSlot + Math.ceil(maxLabelWidth) + 7;

  if (desiredLeft === this.options.margins.computedLeft) return; // Nothing changed.

  this.options.margins.computedLeft = desiredLeft;

  // Recalculate chart area width and height.
  this.updateDimensions();

  // Move the chart area group.
  this.chartArea.attr("transform",
    `translate(${this.options.margins.computedLeft}, ${this.options.margins.top})`);

  // Update scales and dependent elements.
  this.xScale.range([0, this.chartAreaWidth]);

  this.chartAreaBg
    .attr("width", this.chartAreaWidth)
    .attr("height", this.chartAreaHeight);

  this.chartArea.select("#drfchart-clip-" + this.chart.id + " rect")
    .attr("width", this.chartAreaWidth)
    .attr("height", this.chartAreaHeight);
  this.applyMainLanes();

  this.chartArea.select(".mouse-capture")
    .attr("width", this.chartAreaWidth)
    .attr("height", this.xAxisY());

  this.xAxisGroup
    .attr("transform", `translate(0, ${this.xAxisY()})`)
    .call(this.xAxis);

  this.rightYAxisGroup
    .attr("transform", `translate(${this.chartAreaWidth}, 0)`)
    .call(this.rightYAxis);

  // Place the rotated title centre at margins.left + half its font height,
  // so the text is fully within the SVG and clear of the left edge.
  const svgRect = this.svg.node().getBoundingClientRect();
  this.xAxisLabel
    .attr("x", this.options.margins.computedLeft + this.chartAreaWidth / 2);

  this.leftYAxisLabel
    .attr("x", -(this.options.margins.top + this.chartAreaHeight / 2))
    .attr("y", this.options.margins.left + Math.round(titleHeight / 2));

  this.rightYAxisLabel
    .attr("x", this.options.margins.top + this.chartAreaHeight / 2)
    .attr("y", -(svgRect.width - 15));

  this.updateDataPoints();
  this.updateDataRangeShading();
};

// Method to set x-axis range from C++
DrfChart.prototype.setXRange = function(minEnergy, maxEnergy) {
  this.setXAxisRange(minEnergy, maxEnergy);
};

// Enables/disables drawing the FWHM curve and its right-hand axis.
DrfChart.prototype.setShowFwhm = function(show) {
  if (this.showFwhm === !!show) return;
  this.showFwhm = !!show;
  this.handleResize();  // the right margin depends on it; redraws everything
};

// Enables/disables drawing the efficiency; without it, the FWHM is drawn on the left-hand axis.
DrfChart.prototype.setShowEfficiency = function(show) {
  if (this.showEff === !!show) return;
  this.showEff = !!show;
  this.leftYAxis
    .scale(this.showEff ? this.efficiencyScale : this.fwhmScale)
    .tickFormat(this.showEff ? (d => drfChartFormatSigFigs(d, 2)) : this.rightYAxis.tickFormat());
  this.leftYAxisLabel.text(this.showEff ? "Efficiency" : "FWHM (keV)");
  this.handleResize();
};

// Sets (or, with null, clears) a second detector to draw dashed for comparison: its efficiency,
//  and its FWHM, but no uncertainty band, angle curves or tooltip values.
DrfChart.prototype.setReferenceData = function(detectorData, label) {
  this.refDetector = detectorData ? new DetectorPeakResponseJS(detectorData) : null;
  this.refLabel = (detectorData && label) ? label : null;

  // A labelled curve is compared with the main one, which it may lie right on: drawn over it (its
  //  dashes then show on the main line), rather than hidden under it.
  const refNode = this.refEffPath.node(), mainNode = this.efficiencyPath.node();
  if (refNode && mainNode && mainNode.parentNode) {
    if (this.refLabel)
      mainNode.parentNode.insertBefore(refNode, mainNode.nextSibling);
    else
      mainNode.parentNode.insertBefore(refNode, mainNode);
  }

  // The reference curve joins the efficiency axis range, so the points must be redrawn on it too
  this.updateEfficiencyLine();
  this.updateFwhmLine();
  this.updateDataPoints();
};

// A legend entry for the dashed reference curve, when it is drawn and has a label: at the top right
//  of the plot (where the angle legend goes, which is only shown when the reference is not).
DrfChart.prototype.updateRefLegend = function(shown) {
  if (!this.refLegend)
    this.refLegend = this.plotGroup.append("g").attr("class", "drf-ref-legend");
  this.refLegend.selectAll("*").remove();
  if (!shown || !this.refLabel)
    return;

  const g = this.refLegend.append("g").attr("transform", `translate(${this.chartAreaWidth - 6},6)`);
  const text = g.append("text").attr("x", 0).attr("y", 8).attr("text-anchor", "end")
    .attr("class", "drf-angle-legend-text").text(this.refLabel);
  let width = 100;
  try { width = text.node().getComputedTextLength(); } catch (e) {}
  g.append("line").attr("x1", -width - 24).attr("x2", -width - 6).attr("y1", 4).attr("y2", 4)
    .attr("class", "efficiency-line drf-ref-line drf-ref-labelled").style("stroke-width", "2px");
};

// Method to get current x-axis range
DrfChart.prototype.getXRange = function() {
  return this.xScale.domain();
};


// --- measured data points ----------------------------------------------------

// Points: [{e, eff, effSig, fwhm, fwhmSig, label, color, fit, res, resSig, pull}], or null/[] to
//  clear.  `fit` is 0 for a point the curve was not fit to (drawn hollow); `res` (data/fit - 1),
//  `resSig` and `pull` are computed by the server.  `residualsPending`: a fit is under way, so a
//  shown residual strip keeps its room until the new residuals arrive, rather than collapsing.
DrfChart.prototype.setDataPoints = function(points, residualsPending) {
  const hadStrip = this.pullHeight > 0;
  this.allDataPoints = (points && points.length) ? points : null;
  const shown = (this.allDataPoints && !this.showUnused) ? this.allDataPoints.filter(p => p.fit !== 0)
                                                         : this.allDataPoints;
  this.dataPoints = (shown && shown.length) ? shown : null;
  this.pullPending = !!residualsPending;
  if (this.pullStripFits() !== hadStrip)
    this.handleResize();  //the efficiency plot's height changes
  this.updateYAxisRanges();
  this.updateEfficiencyLine();
  this.updateFwhmLine();
  this.updateDataPoints();
};

// Whether the points the curve was not fit to (fit:0) are drawn.
DrfChart.prototype.setShowUnusedPoints = function(show) {
  if (this.showUnused === !!show) return;
  this.showUnused = !!show;
  this.setDataPoints(this.allDataPoints, this.pullPending);
};

DrfChart.prototype.setShowEffPoints = function(show) {
  this.showEffPoints = !!show;
  if (this.pullStripFits() !== (this.pullHeight > 0))
    this.handleResize();  //the residual strip comes or goes with the points
  this.updateEfficiencyLine();
  this.updateDataPoints();
};

DrfChart.prototype.setShowFwhmPoints = function(show) {
  this.showFwhmPts = !!show;
  this.updateFwhmLine();
  this.updateDataPoints();
};

DrfChart.prototype.setKeepZoom = function(keep) {
  this.keepZoom = !!keep;
};

// While the server computes new data for the chart (on a worker thread, for a Monte-Carlo-backed
//  detector), the current curves dim under a spinner - after a short delay, so a quick computation
//  does not flicker.  Cleared by the server once the data has been sent.
DrfChart.prototype.setPending = function(pending) {
  const self = this;
  if (this.pendingTimer) {
    clearTimeout(this.pendingTimer);
    this.pendingTimer = null;
  }

  if (!pending) {
    this.svg.classed("drf-pending", false);
    this.svg.selectAll("g.drf-pending-spinner").remove();
    return;
  }

  this.pendingTimer = setTimeout(function() {
    self.pendingTimer = null;
    self.svg.selectAll("g.drf-pending-spinner").remove();
    self.svg.classed("drf-pending", true);

    const r = 12;
    const cx = self.options.margins.computedLeft + 0.5*self.chartAreaWidth;
    const cy = self.options.margins.top + 0.5*self.chartAreaHeight;
    self.svg.append("g")
      .attr("class", "drf-pending-spinner")
      .attr("transform", "translate(" + cx + "," + cy + ")")
      .append("path")
      .attr("d", "M 0 " + (-r) + " A " + r + " " + r + " 0 1 1 " + (-r) + " 0")
      .append("animateTransform")
      .attr("attributeName", "transform")
      .attr("type", "rotate")
      .attr("from", "0 0 0")
      .attr("to", "360 0 0")
      .attr("dur", "0.9s")
      .attr("repeatCount", "indefinite");
  }, 150);
};

// [min,max] energy of the points, or null.
DrfChart.prototype.pointEnergyExtent = function() {
  if (!this.dataPoints) return null;
  return d3.extent(this.dataPoints, d => d.e);
};

// [min,max] energy of the points the efficiency curve was fit to (all points if none are flagged
//  as fit), or null.
DrfChart.prototype.pointsFitEnergyExtent = function() {
  if (!this.dataPoints || !this.dataPoints.length) return null;
  const fitPts = this.dataPoints.filter(p => p.fit !== 0);
  return d3.extent(fitPts.length ? fitPts : this.dataPoints, d => d.e);
};

// [min,max] of the visible points' "eff" or "fwhm" values (error bars included), or null.
DrfChart.prototype.pointValueExtent = function(which) {
  if (!this.dataPoints) return null;
  const show = (which === "eff") ? this.showEffPoints : this.showFwhmPts;
  if (!show) return null;
  const xDomain = this.xScale.domain();
  const sigKey = (which === "eff") ? "effSig" : "fwhmSig";
  let lo = Infinity, hi = -Infinity;
  for (const p of this.dataPoints) {
    if (p.e < xDomain[0] || p.e > xDomain[1]) continue;
    const v = p[which], s = p[sigKey] > 0 ? p[sigKey] : 0;
    if (!(v > 0)) continue;
    if ((which === "eff") && (p.fit === 0)) continue;  // a point not fit to never stretches the axis
    lo = Math.min(lo, v - s);
    hi = Math.max(hi, v + Math.min(s, 2 * v));  // a huge error bar shouldnt set the scale
  }
  return (lo <= hi) ? [Math.max(0, lo), hi] : null;
};

// The point within `maxPx` of the mouse (efficiency or FWHM marker), or null.
DrfChart.prototype.nearestDataPoint = function(mouse, maxPx) {
  if (!this.dataPoints) return null;
  let best = null, bestD2 = maxPx * maxPx;
  const fwhmVisible = (this.showFwhm !== false) && this.showFwhmPts;
  const effDomain = this.efficiencyScale.domain();
  for (const p of this.dataPoints) {
    const x = this.xScale(p.e);
    const cands = [];
    if (this.showEffPoints && p.eff > 0) {
      // An off-scale point is drawn at the edge of the plot
      const v = Math.max(effDomain[0], Math.min(effDomain[1], p.eff));
      cands.push(this.efficiencyScale(v) + ((p.eff > effDomain[1]) ? 6 : ((p.eff < effDomain[0]) ? -6 : 0)));
    }
    if (fwhmVisible && p.fwhm > 0) cands.push(this.fwhmScale(p.fwhm));
    if ((this.pullHeight > 0) && this.pullScale && drfChartHasResidual(p))
      cands.push(this.chartAreaHeight + this.pullGap + this.pullY(p.res));
    for (const y of cands) {
      const d2 = (x - mouse[0]) * (x - mouse[0]) + (y - mouse[1]) * (y - mouse[1]);
      if (d2 < bestD2) { bestD2 = d2; best = p; }
    }
  }
  return best;
};

// (Re)draws the efficiency markers with error bars and the FWHM markers.
DrfChart.prototype.updateDataPoints = function() {
  const pts = this.dataPoints || [];
  const xDomain = this.xScale.domain();
  const inRange = p => (p.e >= xDomain[0] && p.e <= xDomain[1]);

  // Efficiency markers + error bars
  const effPts = (this.showEffPoints && this.showEff !== false) ? pts.filter(p => inRange(p) && p.eff > 0) : [];
  // A point the curve was not fit to never sets the axis; off it, it goes at the plot's edge
  const effDomain = this.efficiencyScale.domain();
  const offScale = p => (p.fit === 0) && ((p.eff > effDomain[1]) || (p.eff < effDomain[0]));
  const effSel = this.effPointsGroup.selectAll("g.drf-eff-point").data(effPts.filter(p => !offScale(p)), (p, i) => i);
  const effEnter = effSel.enter().append("g").attr("class", "drf-eff-point");
  effEnter.append("line").attr("class", "drf-eff-errbar");
  effEnter.append("circle").attr("class", "drf-eff-marker").attr("r", 4);
  effSel.exit().remove();
  const self = this;
  effSel.each(function(p) {
    const g = d3.select(this);
    const x = self.xScale(p.e);
    const y = self.efficiencyScale(p.eff);
    const sig = p.effSig > 0 ? p.effSig : 0;
    g.select("line.drf-eff-errbar")
      .attr("x1", x).attr("x2", x)
      .attr("y1", self.efficiencyScale(p.eff + sig))
      .attr("y2", self.efficiencyScale(Math.max(0, p.eff - sig)))
      .style("display", sig > 0 ? null : "none");
    g.select("circle.drf-eff-marker")
      .classed("unused", p.fit === 0)
      .attr("cx", x).attr("cy", y)
      .style("fill", (p.color && p.fit !== 0) ? p.color : null)
      .style("stroke", (p.color && p.fit === 0) ? p.color : null);
  });

  const offPts = effPts.filter(offScale);
  this.mainOffScale = (offPts.length > 0);
  this.drawOffScale(this.mainOffScaleGroup, offPts, 0, this.chartAreaHeight,
                    p => (p.eff > effDomain[1]), p => drfChartFormatSigFigs(p.eff, 3));

  // FWHM markers: an "x" on the right axis scale
  const fwhmVisible = (this.showFwhm !== false) && this.showFwhmPts;
  const fwhmPts = fwhmVisible ? pts.filter(p => inRange(p) && p.fwhm > 0) : [];
  const fwhmSel = this.fwhmPointsGroup.selectAll("path.drf-fwhm-point").data(fwhmPts, (p, i) => i);
  fwhmSel.enter().append("path").attr("class", "drf-fwhm-point");
  fwhmSel.exit().remove();
  fwhmSel.attr("d", p => {
    const x = self.xScale(p.e), y = self.fwhmScale(p.fwhm), r = 3.5;
    return `M${x - r},${y - r}L${x + r},${y + r}M${x - r},${y + r}L${x + r},${y - r}`;
  }).style("stroke", p => p.color ? p.color : null);

  this.updatePullStrip();
};


// The visible efficiency points the curve was not fit to.
DrfChart.prototype.unusedEffPoints = function() {
  if (!this.dataPoints || !this.showEffPoints || (this.showEff === false))
    return [];
  const x = this.xScale.domain();
  return this.dataPoints.filter(p => (p.fit === 0) && (p.eff > 0) && (p.e >= x[0]) && (p.e <= x[1]));
};


// Sets the efficiency axis' domain, which the curve and the points it was fit to decide.  A point
//  the curve was not fit to never stretches it: below it, the axis just goes down to zero (an
//  efficiency is never negative); above it, the point goes in a lane over the plot (applyMainLanes).
DrfChart.prototype.setEfficiencyDomain = function(domain) {
  const below = this.unusedEffPoints().some(p => p.eff < domain[0]);
  this.efficiencyScale.domain(below ? [0, domain[1]] : domain);
  this.applyMainLanes();
};


// When a point the curve was not fit to is above the efficiency axis, the plot's scales (and the
//  clip of its curves) end a lane short of the top: the lane, and the axis break at its edge, then
//  really are off the scale.
DrfChart.prototype.applyMainLanes = function() {
  const d = this.efficiencyScale.domain();
  this.mainLaneTop = this.unusedEffPoints().some(p => p.eff > d[1]) ? 11 : 0;
  this.efficiencyScale.range([this.chartAreaHeight, this.mainLaneTop]);
  this.fwhmScale.range([this.chartAreaHeight, this.mainLaneTop]);
  this.chartArea.select("#drfchart-clip-" + this.chart.id + " rect")
    .attr("y", this.mainLaneTop)
    .attr("height", Math.max(0, this.chartAreaHeight - this.mainLaneTop));
};


// Whether the residual strip is wanted, and there is room for it.
DrfChart.prototype.pullStripFits = function() {
  const total = this.chart.clientHeight - this.options.margins.top - this.options.margins.bottom;
  return this.wantPullStrip() && (total >= 150);
};


// The y of the bottom of the residual strip (where the energy axis is), in chart-area coordinates.
DrfChart.prototype.xAxisY = function() {
  return this.chartAreaHeight + this.pullGap + this.pullHeight;
};


// Whether the residual strip is wanted: some point has a residual - or one is on its way, while
//  the strip is already shown.
DrfChart.prototype.wantPullStrip = function() {
  if (!this.dataPoints || (this.showEff === false) || !this.showEffPoints || this.responseSeries)
    return false;
  if (this.dataPoints.some(drfChartHasResidual))
    return true;
  return !!(this.pullPending && (this.pullHeight > 0));
};


// Pixel y of `v` on `scale`, limited to a few chart-heights outside the plot.  A poorly constrained
//  fit extrapolated past the data (e.g., a high-order polynomial near 0 keV) can reach 1E14 px or
//  more, and browsers then drop the whole path rather than clip it; clamped this far out, the
//  off-chart segments still leave the plot essentially vertically, so nothing visible changes.
DrfChart.prototype.clampedY = function(scale, v) {
  const y = scale(v), h = this.chartAreaHeight, lim = 10 * h;
  return isFinite(y) ? Math.max(-lim, Math.min(h + lim, y)) : (y > 0 ? h + lim : -lim);
};


// The strip's y (strip coordinates) of a residual, clamped to the scale.
DrfChart.prototype.pullY = function(res) {
  const d = this.pullScale.domain();
  return this.pullScale(Math.max(d[0], Math.min(d[1], res)));
};


// Draws off-scale points into `g`: a triangle pointing out of the panel [top, bottom] (chart-area
//  y), at the edge, with the value beside it; and the axis-break marks.
DrfChart.prototype.drawOffScale = function(g, pts, top, bottom, isAbove, labelFcn) {
  g.selectAll("*").remove();
  if (!pts.length) return;

  const self = this;
  let anyAbove = false, anyBelow = false;
  pts.forEach(function(p) {
    const above = isAbove(p);
    anyAbove = anyAbove || above;
    anyBelow = anyBelow || !above;
    const x = self.xScale(p.e);
    const tipY = above ? (top + 1) : (bottom - 1);
    g.append("path")
      .attr("class", "drf-offscale-marker" + ((p.fit === 0) ? " unused" : ""))
      .attr("d", drfChartTriangle(x, tipY, above, 8))
      .style("stroke", p.color ? p.color : null)
      .style("fill", (p.color && p.fit !== 0) ? p.color : null);
    g.append("text")
      .attr("class", "drf-offscale-label")
      .attr("x", x + 6)
      .attr("y", above ? (top + 9) : (bottom - 2))
      .text(labelFcn(p));
  });

  // The axis break: two short slanted strokes across the left axis, where the lane starts
  const lane = 11;
  const addBreak = function(y) {
    const b = g.append("g").attr("class", "drf-axis-break").attr("transform", `translate(0,${y})`);
    b.append("rect").attr("x", -4).attr("y", -2).attr("width", 8).attr("height", 4);
    b.append("line").attr("x1", -4).attr("y1", 1).attr("x2", 4).attr("y2", -3);
    b.append("line").attr("x1", -4).attr("y1", 3).attr("x2", 4).attr("y2", -1);
  };
  if (anyAbove) addBreak(top + lane);
  if (anyBelow) addBreak(bottom - lane);
};


// (Re)draws the residual strip under the efficiency plot, and the key to the markers.
DrfChart.prototype.updatePullStrip = function() {
  if (this.inPullUpdate) return;  // adjustLeftMargin (below) redraws the points, which come back here
  this.inPullUpdate = true;
  const left = this.options.margins.computedLeft;
  try {
    // Again while the strip's tick labels move the left margin (which moves everything)
    for (let pass = 0; (pass < 3) && this.drawPullStrip(); ++pass) {}
  } finally {
    this.inPullUpdate = false;
  }

  // The curves were drawn before the strip, on the x scale the margin has since moved
  if (left !== this.options.margins.computedLeft) {
    this.updateEfficiencyLine();
    this.updateFwhmLine();
    this.updateAngleSeries();
  }
};


// Returns true if it moved the left margin, so needs drawing again (it is drawn in full either way).
DrfChart.prototype.drawPullStrip = function() {
  const g = this.pullGroup;
  const w = this.chartAreaWidth, h = this.pullHeight;
  const pts = this.dataPoints || [];
  const anyUnused = (this.showEffPoints && (this.showEff !== false)) && pts.some(p => (p.fit === 0) && (p.eff > 0 || drfChartHasResidual(p)));
  let stripOffScale = false;

  if (!(h > 0)) {
    g.style("display", "none");
    this.pullAxisLabel.style("display", "none");
    this.pullScale = null;
    this.drawMarkerKey(anyUnused, this.mainOffScale, this.mainLaneTop || 0, null);  // top right of the plot
    return false;
  }

  g.style("display", null).attr("transform", `translate(0, ${this.chartAreaHeight + this.pullGap})`);
  this.pullBg.attr("x", 0).attr("y", 0).attr("width", w).attr("height", h);
  g.select("#drfchart-pull-clip-" + this.chart.id + " rect").attr("width", w).attr("height", h);
  this.pullBaseline.attr("x1", 0).attr("x2", w).attr("y1", -this.pullGap).attr("y2", -this.pullGap);

  const xDomain = this.xScale.domain();
  const inX = p => (p.e >= xDomain[0]) && (p.e <= xDomain[1]);
  const resPts = pts.filter(p => drfChartHasResidual(p) && inX(p));

  // The fit's own band (the same numbers as the band around the curve above), over the view
  const band = [];
  if (this.detector && this.detector.hasEffUncert()) {
    const n = Math.max(50, Math.min(300, Math.floor(w / 3)));
    for (let i = 0; i < n; i++) {
      const energy = xDomain[0] + (i / (n - 1)) * (xDomain[1] - xDomain[0]);
      const f = this.detector.dataFracUncert(energy);
      if (f !== null && isFinite(f) && f > 0)
        band.push({ energy: energy, f: f });
    }
  }

  // The scale: symmetric about zero, set by the points the curve was fit to and by the band over
  //  the measured energies; a point not fit to never stretches it - it goes in a lane instead.
  //  An error bar adds at most the point's own distance from zero: a weak peak's huge bar would
  //  otherwise flatten everything else (longer bars run off the edge).
  let span = 0;
  resPts.forEach(function(p) {
    if (p.fit !== 0)
      span = Math.max(span, Math.abs(p.res) + Math.min((p.resSig > 0) ? p.resSig : 0, Math.abs(p.res)));
  });
  const range = this.dataRange;
  band.forEach(function(b) {
    if (range && (b.energy >= range[0]) && (b.energy <= range[1]))
      span = Math.max(span, b.f);
  });
  span = (span > 0) ? Math.max(0.02, drfChartNiceCeil(1.05 * span)) : 0.02;
  const low = -Math.min(span, 1.0);  // data/fit - 1 is never below -100%

  const lane = 11;
  const laneTop = resPts.some(p => p.res > span);
  const laneBottom = resPts.some(p => p.res < low);
  this.pullScale = d3.scale.linear()
    .domain([low, span])
    .range([h - (laneBottom ? lane : 0), laneTop ? lane : 0]);

  // Shading of the energies outside those measured, continuing the plot's above
  const shade = this.pullShadeGroup;
  shade.selectAll("rect").remove();
  if (range) {
    const addRect = (a, b) => {
      const x0 = this.xScale(Math.max(a, xDomain[0]));
      const x1 = this.xScale(Math.min(b, xDomain[1]));
      if (x1 > x0)
        shade.append("rect").attr("class", "drf-data-range-shade")
          .attr("x", x0).attr("y", 0).attr("width", x1 - x0).attr("height", h);
    };
    if (range[0] > xDomain[0]) addRect(xDomain[0], range[0]);
    if (range[1] < xDomain[1]) addRect(range[1], xDomain[1]);
  }

  const self = this;
  if (band.length > 1) {
    const area = d3.svg.area()
      .x(d => self.xScale(d.energy))
      .y0(d => self.pullY(-d.f))
      .y1(d => self.pullY(d.f));
    this.pullBandPath.datum(band).attr("d", area).style("display", null);
  } else {
    this.pullBandPath.style("display", "none");
  }

  this.pullZeroLine.attr("x1", 0).attr("x2", w).attr("y1", this.pullScale(0)).attr("y2", this.pullScale(0));

  // Points on the scale: error bars and markers (hollow when not fit to)
  const onPts = resPts.filter(p => (p.res <= span) && (p.res >= low));
  const sel = this.pullPointsGroup.selectAll("g.drf-pull-point").data(onPts, (p, i) => i);
  const enter = sel.enter().append("g").attr("class", "drf-pull-point");
  enter.append("line").attr("class", "drf-eff-errbar");
  enter.append("circle").attr("class", "drf-eff-marker").attr("r", 3.5);
  sel.exit().remove();
  sel.each(function(p) {
    const pg = d3.select(this);
    const x = self.xScale(p.e);
    const sig = (p.resSig > 0) ? p.resSig : 0;
    pg.select("line.drf-eff-errbar")
      .attr("x1", x).attr("x2", x)
      .attr("y1", self.pullY(p.res + sig))
      .attr("y2", self.pullY(p.res - sig))
      .style("display", sig > 0 ? null : "none");
    pg.select("circle.drf-eff-marker")
      .classed("unused", p.fit === 0)
      .attr("cx", x).attr("cy", self.pullScale(p.res))
      .style("fill", (p.color && p.fit !== 0) ? p.color : null)
      .style("stroke", (p.color && p.fit === 0) ? p.color : null);
  });

  // Points off the scale: in the lanes, with their value
  const offPts = resPts.filter(p => (p.res > span) || (p.res < low));
  stripOffScale = (offPts.length > 0);
  this.drawOffScale(this.pullOffScaleGroup, offPts, 0, h, p => (p.res > span), p => drfChartPercent(p.res));

  // The strip's own axis: three ticks, in percent
  const axis = d3.svg.axis()
    .scale(this.pullScale)
    .orient("left")
    .tickValues([low, 0, span])
    .tickFormat(drfChartPercent);
  this.pullAxisGroup.call(axis);

  let labelWidth = 0;
  this.pullAxisGroup.selectAll("text").each(function() {
    labelWidth = Math.max(labelWidth, this.getBBox().width);
  });
  let moved = false;
  if (Math.ceil(labelWidth) !== Math.ceil(this.pullLabelWidth)) {
    this.pullLabelWidth = labelWidth;
    const left = this.options.margins.computedLeft;
    this.adjustLeftMargin();
    moved = (left !== this.options.margins.computedLeft);
  }

  this.pullAxisLabel
    .style("display", null)
    .attr("x", -(this.options.margins.top + this.chartAreaHeight + this.pullGap + h / 2))
    .attr("y", this.leftYAxisLabel.attr("y"));

  this.drawMarkerKey(anyUnused, this.mainOffScale || stripOffScale, this.chartAreaHeight + this.pullGap, null);
  return moved;
};


// Draws the key to the point markers - "used in fit", "not used in fit", "not used, off scale" - at the top
//  right of the strip (`top`, chart-area y), or above `bottom` without one; only when there are
//  hollow or off-scale markers to explain.
DrfChart.prototype.drawMarkerKey = function(anyUnused, anyOffScale, top, bottom) {
  const g = this.keyGroup;
  g.selectAll("*").remove();
  if (!anyUnused && !anyOffScale) return;

  const entries = [{ kind: "used", text: "used in fit" }];
  if (anyUnused) entries.push({ kind: "unused", text: "not used in fit" });
  if (anyOffScale) entries.push({ kind: "offscale", text: "not used, off scale (value shown)" });

  const box = g.append("rect").attr("class", "drf-marker-key-bg");
  const row = g.append("g");
  let x = 4;
  entries.forEach(function(e) {
    if (e.kind === "offscale")
      row.append("path").attr("class", "drf-offscale-marker unused").attr("d", drfChartTriangle(x + 5, 3, true, 8));
    else
      row.append("circle").attr("class", "drf-eff-marker drf-key-marker" + ((e.kind === "unused") ? " unused" : ""))
        .attr("cx", x + 5).attr("cy", 7).attr("r", 3.5);
    const t = row.append("text").attr("class", "drf-marker-key-text").attr("x", x + 13).attr("y", 11).text(e.text);
    x += 13 + t.node().getBBox().width + 10;
  });

  const kw = x - 6, kh = 15;
  const kx = Math.max(0, this.chartAreaWidth - kw - 3);
  const ky = (bottom !== null) ? (bottom - kh) : (top + 2);
  box.attr("x", 0).attr("y", 0).attr("width", kw).attr("height", kh);
  g.attr("transform", `translate(${kx},${ky})`);
};

// Shades the energy regions outside [low, high]; high <= low clears it.
DrfChart.prototype.setDataRange = function(low, high) {
  this.dataRange = (high > low) ? [low, high] : null;
  this.updateDataRangeShading();
};

DrfChart.prototype.updateDataRangeShading = function() {
  const g = this.dataRangeGroup;
  g.selectAll("rect").remove();
  if (!this.dataRange) {
    this.updatePullStrip();
    return;
  }
  const xDomain = this.xScale.domain();
  const h = this.chartAreaHeight;
  const addRect = (a, b) => {
    const x0 = this.xScale(Math.max(a, xDomain[0]));
    const x1 = this.xScale(Math.min(b, xDomain[1]));
    if (x1 > x0)
      g.append("rect").attr("class", "drf-data-range-shade")
        .attr("x", x0).attr("y", 0).attr("width", x1 - x0).attr("height", h);
  };
  if (this.dataRange[0] > xDomain[0]) addRect(xDomain[0], this.dataRange[0]);
  if (this.dataRange[1] < xDomain[1]) addRect(this.dataRange[1], xDomain[1]);
  this.updatePullStrip();
};
