ShieldingSourceFitPlot = function (elem, options) {
  this.chart = typeof elem === "string" ? document.getElementById(elem) : elem;

  this.options = options ? options : {};
  if( !this.options.margins )
    this.options.margins = {};
  if( typeof this.options.margins.top !== "number" )
    this.options.margins.top = 5;
  if( typeof this.options.margins.right !== "number" )
    this.options.margins.right = 5;
  if( typeof this.options.margins.bottom !== "number" )
    this.options.margins.bottom = 5;
  if( typeof this.options.margins.left !== "number" )
    this.options.margins.left = 5;
  if( typeof this.options.titleToAxisPadding !== "number" )
    this.options.titleToAxisPadding = 0;

  // Initialize display mode
  this.showChi = (typeof this.options.showChi === "boolean") ? this.options.showChi : true;

  // Whether clicking a data point emits 'dataPointClicked' (to toggle use of its peak in the fit)
  this.clickToToggle = (this.options.clickToToggle === true);

  // Initialize localized display strings with English defaults
  const o = this.options;
  this.displayStrings = {
    xAxisTitle:            (typeof o.xAxisTitle === "string") ? o.xAxisTitle : "Energy (keV)",
    yAxisTitleChi:         (typeof o.yAxisTitleChi === "string") ? o.yAxisTitleChi : "(observed-model)/uncert",
    yAxisTitleMult:        (typeof o.yAxisTitleMult === "string") ? o.yAxisTitleMult : "Mult. of Model",
    tooltipChi:            (typeof o.tooltipChi === "string") ? o.tooltipChi : "Chi-squared residual",
    tooltipMult:           (typeof o.tooltipMult === "string") ? o.tooltipMult : "Multiple of model",
    ttNumObserved:         (typeof o.ttNumObserved === "string") ? o.ttNumObserved : "Num Observed:",
    ttNumExpected:         (typeof o.ttNumExpected === "string") ? o.ttNumExpected : "Num Expected:",
    ttNumSigmaOff:         (typeof o.ttNumSigmaOff === "string") ? o.ttNumSigmaOff : "Num Sigma Off:",
    ttObsOverExp:          (typeof o.ttObsOverExp === "string") ? o.ttObsOverExp : "Obs/Exp:",
    ttNumForeground:       (typeof o.ttNumForeground === "string") ? o.ttNumForeground : "Num Foreground:",
    ttNumBackground:       (typeof o.ttNumBackground === "string") ? o.ttNumBackground : "Num Background:",
    ttSourcesContributing: (typeof o.ttSourcesContributing === "string") ? o.ttSourcesContributing : "Sources contributing:",
    ttCountsAbbrev:        (typeof o.ttCountsAbbrev === "string") ? o.ttCountsAbbrev : "cnts",
    ttBrAbbrev:            (typeof o.ttBrAbbrev === "string") ? o.ttBrAbbrev : "br",
    ttNotUsed:             (typeof o.ttNotUsed === "string") ? o.ttNotUsed : "Not used in the fit",
    ttClickToUse:          (typeof o.ttClickToUse === "string") ? o.ttClickToUse : "Click to use this peak in the fit",
    ttClickToRemove:       (typeof o.ttClickToRemove === "string") ? o.ttClickToRemove : "Click to not use this peak in the fit",
    devLabel:              (typeof o.devLabel === "string") ? o.devLabel : "<dev>",
    effCorrNote:           (typeof o.effCorrNote === "string") ? o.effCorrNote : "Det. eff. correlations bias residuals ~{1}σ from zero — see Help for why."
  };

  // Set the dimensions of the canvas / graph
  const parentWidth = this.chart.clientWidth;
  const parentHeight = this.chart.clientHeight;
  const chartAreaWidth = parentWidth - this.options.margins.left - this.options.margins.right;
  const chartAreaHeight = Math.max(1, parentHeight - this.options.margins.top - this.options.margins.bottom);

  // Setup the tooltip
  this.tooltip = d3.select(this.chart).append("div")
    .attr("class", "ShieldingSourceFitPlotTooltip")
    .style("opacity", 0);

  // Set the ranges
  this.xScale = d3.scale.linear().range([0, chartAreaWidth]);
  this.yScale = d3.scale.linear().range([chartAreaHeight, 0]);

  // Define the axes
  this.xAxis = d3.svg
    .axis()
    .scale(this.xScale)
    .orient("bottom")
    .tickFormat( x => `${x.toFixed(0)}` )
    .innerTickSize(7)
    .outerTickSize(1)
    .ticks(5);

  // Minor ticks axis - more ticks, no labels, shorter tick marks
  this.xAxisMinor = d3.svg
    .axis()
    .scale(this.xScale)
    .orient("bottom")
    .tickFormat("")
    .innerTickSize(3)
    .outerTickSize(0)
    .ticks(25);

  this.yAxis = d3.svg
    .axis()
    .scale(this.yScale)
    .tickFormat( function(x){
      if( x == 0 )
        return "0";
      if( Math.abs(x) < 0.01 )
        return x.toExponential(1);
      if( Math.abs(x) < 0.1 )
        return x.toFixed(3);
      if( Math.abs(x) <= 1.0 )
        return x.toFixed(2);
      if( Math.abs(x) <= 10.0 )
        return x.toFixed(1);
      if( Math.abs(x) < 1.0e5 )
        return x.toFixed(0);
      // Large values (e.g. Mult.-mode outliers from a degenerate fit) - keep the tick label short
      //  (toFixed(0) yields full 17-digit precision for values >= 1e21).
      return x.toExponential(1);
    } )
    .orient("left")
    .innerTickSize(7)
    .outerTickSize(1)
    .ticks(5);

  // Adds the svg canvas
  this.svg = d3.select(this.chart)
    .append("svg")
    .attr("width", "100%")
    .attr("height", "100%")
    .attr("class", "ShieldingSourceFitPlot");

  this.chartArea = this.svg  //This holds everything except the optional x and y axis titles
    .append("g")
    .attr("transform", "translate(" + this.options.margins.left + "," + this.options.margins.top + ")");

  // Create clipping path to prevent elements from being drawn outside the chart area
  this.chartArea.append("defs")
    .append("clipPath")
    .attr("id", "shieldingfitplot-clip-" + this.chart.id)
    .append("rect")
    .attr("x", 0)
    .attr("y", 0)
    .attr("width", Math.max(0, chartAreaWidth))
    .attr("height", Math.max(0, chartAreaHeight));

  this.xScale.domain([0, 3000]);
  this.yScale.domain([-2, 2]);

  // Create a clipped group for all plot elements (paths, circles, error bars, reference lines)
  this.plotGroup = this.chartArea.append("g")
    .attr("clip-path", "url(#shieldingfitplot-clip-" + this.chart.id + ")");

  // Add the X Axis (major ticks)
  this.chartArea.append("g")
      .attr("class", "xAxis")
      .attr("transform", "translate(0," + chartAreaHeight + ")")
      .call(this.xAxis);

  // Add the X Axis minor ticks
  this.chartArea.append("g")
      .attr("class", "xAxisMinor")
      .attr("transform", "translate(0," + chartAreaHeight + ")")
      .call(this.xAxisMinor);

  // Add the Y Axis
  this.chartArea.append("g")
    .attr("class", "yAxis")
    .call(this.yAxis);

  // Add y-axis clickable area for mode toggling
  const self = this;
  this.yAxisClickArea = this.chartArea.append("rect")
    .attr("class", "yaxisarea")
    .attr("x", -60)
    .attr("y", 0)
    .attr("width", 60)
    .attr("height", chartAreaHeight)
    .style("fill", "transparent")
    .style("cursor", "pointer")
    .on("click", function() {
      self.toggleDisplayMode();
    });

  // Add axis titles if provided
  if( this.displayStrings.xAxisTitle && this.displayStrings.xAxisTitle.length > 0 )
    this.setXAxisTitle( this.displayStrings.xAxisTitle, true );

  const yAxisTitle = this.showChi ? this.displayStrings.yAxisTitleChi : this.displayStrings.yAxisTitleMult;
  if( yAxisTitle && yAxisTitle.length > 0 )
    this.setYAxisTitle( yAxisTitle, true );
};//ShieldingSourceFitPlot constructor


ShieldingSourceFitPlot.prototype.setLocalizations = function( locStrings ) {
  if( !locStrings )
    return;

  const keys = [
    "xAxisTitle", "yAxisTitleChi", "yAxisTitleMult",
    "tooltipChi", "tooltipMult",
    "ttNumObserved", "ttNumExpected", "ttNumSigmaOff", "ttObsOverExp",
    "ttNumForeground", "ttNumBackground",
    "ttSourcesContributing", "ttCountsAbbrev", "ttBrAbbrev",
    "ttNotUsed", "ttClickToUse", "ttClickToRemove",
    "devLabel", "effCorrNote"
  ];

  for( const key of keys ) {
    if( typeof locStrings[key] === "string" )
      this.displayStrings[key] = locStrings[key];
  }

  // Update axis titles
  if( this.xaxistitle )
    this.xaxistitle.text( this.displayStrings.xAxisTitle );

  if( this.yaxistitle ) {
    const yAxisTitle = this.showChi ? this.displayStrings.yAxisTitleChi : this.displayStrings.yAxisTitleMult;
    this.yaxistitle.text( yAxisTitle );
  }
};//ShieldingSourceFitPlot.prototype.setLocalizations


ShieldingSourceFitPlot.prototype.setXAxisTitle = function( title, dontCallResize ){
  if( !title || (title.length === 0) )
  {
    this.displayStrings.xAxisTitle = null;
    if( this.xaxistitle ){
      this.xaxistitle.remove();
      this.xaxistitle = null;
    }
    return;
  }//if( we are getting rid of the title )

  this.displayStrings.xAxisTitle = title;
  if( !this.xaxistitle ){
    this.xaxistitle = this.svg.append("text")
      .attr("class", "xaxistitle")
      .attr("x", 0.5*this.chart.clientWidth ) //roughly position title - will be updated when data set or resized
      .attr("y", this.chart.clientHeight - this.options.margins.bottom )
      .style("text-anchor", "middle")
      .style("dominant-baseline", "text-after-edge");
  }

  this.xaxistitle.text(title);

  if( !dontCallResize )
    this.handleResize();
};//ShieldingSourceFitPlot.prototype.setXAxisTitle


ShieldingSourceFitPlot.prototype.setYAxisTitle = function( title, dontCallResize ){
  if( !title || (title.length === 0) )
  {
    if( this.yaxistitle ){
      this.yaxistitle.remove();
      this.yaxistitle = null;
    }
    return;
  }//if( we are getting rid of the title )

  const self = this;
  if( !this.yaxistitle ){
    this.yaxistitle = this.svg.append("text")
      .attr("class", "yaxistitle")
      .attr("transform", "rotate(-90)")
      .attr("y", -this.options.margins.left )
      .attr("x", -0.5*this.chart.clientHeight )
      .attr("dy", "1em")
      .style("text-anchor", "middle")
      .style("dominant-baseline", "text-after-edge")
      .style("cursor", "pointer")
      .on("click", function() {
        self.toggleDisplayMode();
      });
  }

  this.yaxistitle.text(title);

  if( !dontCallResize )
    this.handleResize();
};//ShieldingSourceFitPlot.prototype.setYAxisTitle


ShieldingSourceFitPlot.prototype.setMargins = function( margins ){
  if( !margins )
    return;

  if( typeof margins.top === "number" )
    this.options.margins.top = margins.top;
  if( typeof margins.right === "number" )
    this.options.margins.right = margins.right;
  if( typeof margins.bottom === "number" )
    this.options.margins.bottom = margins.bottom;
  if( typeof margins.left === "number" )
    this.options.margins.left = margins.left;

  this.handleResize();
};//ShieldingSourceFitPlot.prototype.setMargins


ShieldingSourceFitPlot.prototype.setShowChi = function( showChi ) {
  this.showChi = showChi;

  // Update y-axis title
  const yAxisTitle = this.showChi ? this.displayStrings.yAxisTitleChi : this.displayStrings.yAxisTitleMult;
  this.setYAxisTitle( yAxisTitle, true );

  // Redraw the chart
  if( this.data )
    this.setData( this.data );
};//ShieldingSourceFitPlot.prototype.setShowChi


ShieldingSourceFitPlot.prototype.setClickToToggle = function( enable ) {
  this.clickToToggle = !!enable;
  if( this.data )
    this.setData( this.data );
};//ShieldingSourceFitPlot.prototype.setClickToToggle


ShieldingSourceFitPlot.prototype.toggleDisplayMode = function() {
  this.setShowChi( !this.showChi );

  // Emit signal to C++ if Wt.emit exists
  if( typeof Wt !== 'undefined' && typeof Wt.emit === 'function' )
    Wt.emit( this.chart, 'displayModeChanged', this.showChi );
};//ShieldingSourceFitPlot.prototype.toggleDisplayMode


ShieldingSourceFitPlot.prototype.setData = function( data ) {
  const self = this;

  if( !data || !data.data_points || data.data_points.length === 0 ) {
    // Clear the chart
    this.plotGroup.selectAll("*").remove();
    this.data = null;
    return;
  }

  this.data = data;
  const data_points = data.data_points;

  // Peaks not used in the fit (`used: false`; absent means used) are drawn hollow and faint, never
  //  stretch the y-axis, and are drawn at its edge when off of it.
  const isUsed = d => (d.used !== false);
  const used_points = data_points.filter( isUsed );
  const unused_points = data_points.filter( d => !isUsed(d) );
  const range_points = (used_points.length > 0) ? used_points : data_points;

  const parentWidth = this.chart.clientWidth;
  const parentHeight = this.chart.clientHeight;

  const titlePad = this.options.titleToAxisPadding;
  const xaxistitleBB = this.xaxistitle ? this.xaxistitle.node().getBBox() : null;
  const xtitleh = xaxistitleBB ? xaxistitleBB.height + titlePad : 0;

  const yaxistitleBB = this.yaxistitle ? this.yaxistitle.node().getBBox() : null;
  const ytitleh = yaxistitleBB ? yaxistitleBB.height + titlePad : 0;

  // We will perform an initial estimate of the chart area
  let xticks = this.chartArea.selectAll('.xAxis');
  let xtickh = xticks.empty() ? 24.5 : d3.max(xticks[0], function (t) { return d3.select(t).node().getBBox().height; });

  let yticks = this.chartArea.selectAll('.yAxis');
  let ytickw = yticks.empty() ? 37 : Math.max(37, d3.max(yticks[0], function (t) { return d3.select(t).node().getBBox().width; }));

  let chartAreaWidth = parentWidth - this.options.margins.left - this.options.margins.right - ytitleh - ytickw;
  let chartAreaHeight = parentHeight - this.options.margins.top - this.options.margins.bottom - xtitleh - xtickh;

  // Calculate data ranges
  const min_x = d3.min(data_points, d => d.energy);
  const max_x = d3.max(data_points, d => d.energy);

  let min_y, max_y;

  if( this.showChi ) {
    // Chi mode: include error bars and ensure y=0, y=-1, and y=1 are visible
    min_y = d3.min(range_points, d => d.chi);
    max_y = d3.max(range_points, d => d.chi);

    // Ensure at least [-1, 1] range for Chi mode
    min_y = Math.min(min_y, -1.0);
    max_y = Math.max(max_y, 1.0);

    // Ensure y=0 is visible
    min_y = Math.min(min_y, 0);
    max_y = Math.max(max_y, 0);

    // Include the fitted trend curve(s) in the y-domain (Chi mode only).
    if( data.trend_lines ) {
      data.trend_lines.forEach(function(tl){
        (tl.points || []).forEach(function(p){
          min_y = Math.min(min_y, p.chi);
          max_y = Math.max(max_y, p.chi);
        });
      });
    }
  } else {
    // Mult mode: include error bars and ensure y=0 and y=1 are visible
    min_y = d3.min(range_points, d => d.mult - d.mult_uncert);
    max_y = d3.max(range_points, d => d.mult + d.mult_uncert);

    // Ensure y=1 is visible
    min_y = Math.min(min_y, 1.0);
    max_y = Math.max(max_y, 1.0);

    // Ensure y=0 is visible
    min_y = Math.min(min_y, 0);
    max_y = Math.max(max_y, 0);
  }

  // Add padding
  const x_range = max_x - min_x;
  const y_range = max_y - min_y;

  const x_padding = 0.05 * x_range;
  const y_padding = 0.1 * y_range;

  this.xScale.domain([min_x - x_padding, max_x + x_padding]);
  this.yScale.domain([min_y - y_padding, max_y + y_padding]);

  this.xScale.range([0, chartAreaWidth]);
  this.yScale.range([chartAreaHeight, 0]);

  this.chartArea.selectAll('.xAxis')
    .call(this.xAxis);

  this.chartArea.selectAll('.xAxisMinor')
    .call(this.xAxisMinor);

  this.chartArea.selectAll('.yAxis')
    .call(this.yAxis);

  // Now that we have x and y axis tick values, recompute sizes
  xticks = this.chartArea.selectAll('.xAxis');
  xtickh = xticks.empty() ? 7 : d3.max(xticks[0], function(t){ return d3.select(t).node().getBBox().height; });

  yticks = this.chartArea.selectAll('.yAxis');
  ytickw = yticks.empty() ? 7 : d3.max(yticks[0], function(t){ return d3.select(t).node().getBBox().width; });

  chartAreaWidth = parentWidth - this.options.margins.left - this.options.margins.right - ytitleh - ytickw;
  chartAreaHeight = parentHeight - this.options.margins.top - this.options.margins.bottom - xtitleh - xtickh;

  this.xScale.range([0, chartAreaWidth]);
  this.yScale.range([chartAreaHeight, 0]);

  this.chartArea.selectAll('.xAxis')
    .call(this.xAxis);

  this.chartArea.selectAll('.xAxisMinor')
    .call(this.xAxisMinor);

  this.chartArea.selectAll('.yAxis')
    .call(this.yAxis);

  if( this.xaxistitle )
    this.xaxistitle
      .attr("x", this.options.margins.left + ytitleh + ytickw + 0.5*chartAreaWidth)
      .attr("y", parentHeight - this.options.margins.bottom);

  if( this.yaxistitle )
    this.yaxistitle
      .attr("y", this.options.margins.left)
      .attr("x", this.options.margins.top - 0.5*chartAreaHeight);

  this.chartArea.selectAll('.xAxis')
    .attr("transform", "translate(0," + chartAreaHeight + ")");
  this.chartArea.selectAll('.xAxisMinor')
    .attr("transform", "translate(0," + chartAreaHeight + ")");
  this.chartArea
    .attr("transform", "translate(" + (this.options.margins.left + ytickw + ytitleh)
                       + "," + this.options.margins.top + ")");

  // Update clipping rectangle dimensions
  this.chartArea.select("#shieldingfitplot-clip-" + this.chart.id + " rect")
    .attr("width", chartAreaWidth)
    .attr("height", chartAreaHeight);

  // Update y-axis click area
  if( this.yAxisClickArea )
    this.yAxisClickArea.attr("height", chartAreaHeight);

  // Clear previous plot elements
  this.plotGroup.selectAll("*").remove();

  // Add reference line (at y=0 for Chi mode, y=1 for Mult mode) - behind data points
  const refLineY = this.showChi ? 0.0 : 1.0;
  this.plotGroup.append("line")
    .attr("class", "refline")
    .attr("x1", this.xScale(min_x - x_padding))
    .attr("x2", this.xScale(max_x + x_padding))
    .attr("y1", this.yScale(refLineY))
    .attr("y2", this.yScale(refLineY))
    .style("stroke", "var(--interspec-fainter-text-color, grey)")
    .style("stroke-width", 1)
    .style("stroke-dasharray", "5,5");

  // Add fitted pull-trend curve(s) - Chi mode only, drawn behind the data points.
  if( this.showChi && data.trend_lines ) {
    const lineFcn = d3.svg.line()
      .x(function(p){ return self.xScale(p.energy); })
      .y(function(p){ return self.yScale(p.chi); });
    data.trend_lines.forEach(function(tl){
      if( !tl.points || tl.points.length < 2 )
        return;
      self.plotGroup.append("path")
        .attr("class", "trendline")
        .attr("d", lineFcn(tl.points))
        .style("fill", "none")
        .style("stroke", tl.color && tl.color.length ? tl.color : "steelblue")
        .style("stroke-width", 1.5)
        .style("stroke-dasharray", "6,3")
        .style("opacity", 0.75);
    });
  }

  const yValue = d => (self.showChi ? d.chi : d.mult);
  const yDomain = this.yScale.domain();
  const isOffScale = d => ((yValue(d) < yDomain[0]) || (yValue(d) > yDomain[1]));

  // Add error bars (Mult mode only); a not-used peak's bar is fainter, and omitted when off-scale
  const addErrorBar = function(d, used) {
    if( self.showChi || !(d.mult_uncert > 0) )
      return;
    self.plotGroup.append("line")
      .attr("class", used ? "errorbar" : "errorbar unused")
      .attr("x1", self.xScale(d.energy))
      .attr("x2", self.xScale(d.energy))
      .attr("y1", self.yScale(d.mult + d.mult_uncert))
      .attr("y2", self.yScale(d.mult - d.mult_uncert))
      .style("stroke", d.color);
  };
  unused_points.forEach( function(d){ if( !isOffScale(d) ) addErrorBar(d, false); } );
  used_points.forEach( function(d){ addErrorBar(d, true); } );

  // Tooltip, hover, and click handling, shared by every kind of marker
  const ds = this.displayStrings;
  const tooltipHtml = function(d) {
    let txt = "";
    if( !isUsed(d) )
      txt += "<div><i>" + ds.ttNotUsed + "</i></div>";
    txt += "<div><b>" + d.nuclide + "</b> @ " + d.energy.toFixed(2) + " keV</div>";
    txt += "<div>" + ds.ttNumObserved + " " + d.numObserved.toFixed(1) + " &pm; " + d.numObservedUncert.toFixed(1) + "</div>";
    txt += "<div>" + ds.ttNumExpected + " " + d.numExpected.toFixed(1) + "</div>";
    txt += "<div>" + ds.ttNumSigmaOff + " " + d.chi.toPrecision(5) + " &sigma;</div>";
    txt += "<div>" + ds.ttObsOverExp + " " + d.mult.toPrecision(5) + " &pm; " + d.mult_uncert.toPrecision(5) + "</div>";
    if( d.numBackground > 0 ) {
      txt += "<div>" + ds.ttNumForeground + " " + d.numForeground.toFixed(1) + " &pm; " + d.numForegroundUncert.toFixed(1) + "</div>";
      txt += "<div>" + ds.ttNumBackground + " " + d.numBackground.toFixed(1) + " &pm; " + d.numBackgroundUncert.toFixed(1) + "</div>";
    }
    if( d.sources && d.sources.length > 0 ) {
      txt += "<div><b>" + ds.ttSourcesContributing + "</b></div>";
      txt += "<ul style='margin:2px 0;padding-left:18px;'>";
      for( const src of d.sources ) {
        txt += "<li>" + src.nuclide + ", " + src.energy.toFixed(2) + " keV:";
        txt += " " + ds.ttCountsAbbrev + "=" + (src.counts > 1e5 ? src.counts.toExponential(3) : src.counts.toFixed(1));
        txt += ", " + ds.ttBrAbbrev + "=" + src.br.toExponential(3);
        if( d.sources.length > 1 )
          txt += ", " + (src.fraction * 100).toFixed(1) + "%";
        txt += "</li>";
      }
      txt += "</ul>";
    }
    if( self.clickToToggle )
      txt += "<div style='opacity:0.7;font-size:11px;margin-top:3px;'>"
             + (isUsed(d) ? ds.ttClickToRemove : ds.ttClickToUse) + "</div>";
    return txt;
  };//tooltipHtml

  const addHandlers = function(sel) {
    sel
      .classed("clickable", self.clickToToggle)
      .on("mouseover", function(d) {
        self.tooltip.transition()
          .duration(200)
          .style("opacity", .9);

        const marker = d3.select(this);
        if( this.tagName === "circle" )
          marker.transition().duration('50').attr('opacity', '.85').attr("r", 6);
        else
          marker.style("stroke-width", "2.5px");

        self.tooltip.html( tooltipHtml(d) );

        // Position tooltip
        const svg_location = d3.mouse(self.chartArea.node());
        const svg_bb = self.chartArea.node().getBoundingClientRect();
        const tt_bb = self.tooltip.node().getBoundingClientRect();
        const render_right = ((svg_location[0] + tt_bb.width + 10 + 15) < svg_bb.width);
        const render_top = (svg_location[1] + tt_bb.height + 4 + 15 > svg_bb.height);
        // Use clientX/clientY instead of pageX/pageY since tooltip uses position:fixed (viewport-relative)
        const x_offset = render_right ? d3.event.clientX + 10 : d3.event.clientX - 10 - tt_bb.width;
        const y_offset = render_top ? d3.event.clientY - 10 - tt_bb.height : d3.event.clientY + 4;

        self.tooltip
          .style("left", x_offset + "px")
          .style("top", y_offset + "px");
      })
      .on('mouseout', function(d) {
        const marker = d3.select(this);
        if( this.tagName === "circle" )
          marker.transition().duration('50').attr('opacity', '1').attr("r", 4);
        else
          marker.style("stroke-width", null);
        self.tooltip.transition()
          .duration(500)
          .style("opacity", 0);
      })
      .on('click', function(d) {
        if( !self.clickToToggle || (typeof Wt === 'undefined') || (typeof Wt.emit !== 'function') )
          return;
        // The chart is redrawn once the peak is toggled, so this marker will never get a mouseout
        self.tooltip.transition().duration(0).style("opacity", 0);
        Wt.emit( self.chart, 'dataPointClicked', (typeof d.peak_mean === "number") ? d.peak_mean : d.energy );
      });
  };//addHandlers

  // Not-used peaks first, so they are behind the used ones
  addHandlers( this.plotGroup.selectAll("circle.unused")
    .data( unused_points.filter( d => !isOffScale(d) ) )
    .enter()
    .append("circle")
    .attr("class", "unused")
    .attr("r", 4)
    .attr("cx", d => self.xScale(d.energy))
    .attr("cy", d => self.yScale(yValue(d)))
    .style("stroke", d => d.color) );

  // Not-used peaks off of the y-axis: a triangle at the edge, pointing out, with the value beside it
  const chartHeight = this.yScale.range()[0];
  const chartWidth = this.xScale.range()[1];
  const offscale_points = unused_points.filter( isOffScale );
  const isAbove = d => (yValue(d) > yDomain[1]);
  const triangle = function(x, y, up, size) {
    const dy = up ? size : -size;
    return "M" + x + "," + y + "L" + (x - 0.6*size) + "," + (y + dy) + "L" + (x + 0.6*size) + "," + (y + dy) + "Z";
  };

  addHandlers( this.plotGroup.selectAll("path.offscale-marker")
    .data( offscale_points )
    .enter()
    .append("path")
    .attr("class", "offscale-marker")
    .attr("d", d => triangle( self.xScale(d.energy), isAbove(d) ? 1 : (chartHeight - 1), isAbove(d), 8 ) )
    .style("stroke", d => d.color) );

  offscale_points.forEach( function(d) {
    const x = self.xScale(d.energy);
    const labelRight = ((x + 45) < chartWidth);
    const v = yValue(d);
    const label = self.showChi ? ((v > 0 ? "+" : "") + v.toFixed(1) + "σ") : ("×" + v.toPrecision(3));
    self.plotGroup.append("text")
      .attr("class", "offscale-label")
      .attr("x", labelRight ? (x + 6) : (x - 6))
      .attr("y", isAbove(d) ? 9 : (chartHeight - 2))
      .style("text-anchor", labelRight ? "start" : "end")
      .text( label );
  } );

  // Add the used data points
  addHandlers( this.plotGroup.selectAll("circle.used")
    .data( used_points )
    .enter()
    .append("circle")
    .attr("class", "used")
    .attr("r", 4)
    .attr("cx", d => self.xScale(d.energy))
    .attr("cy", d => self.yScale(yValue(d)))
    .style("fill", d => d.color) );

  // Display the <dev> statistic.  Prefer the server value (single-sourced from the fit chi2 so it
  //  matches the C++ fit-warning), falling back to computing it from the displayed pulls of the
  //  peaks used in the fit.
  let dev;
  if( typeof data.dev === 'number' && isFinite(data.dev) ) {
    dev = data.dev;
  } else {
    let sum_chi_sq = 0;
    for( const d of range_points ) {
      sum_chi_sq += d.chi * d.chi;
    }
    dev = Math.sqrt( sum_chi_sq / range_points.length );
  }

  // Remove old dev text if it exists
  this.svg.selectAll(".devtext").remove();

  // Add dev text in upper right
  this.svg.append("text")
    .attr("class", "devtext")
    .attr("x", parentWidth - 10)
    .attr("y", 15)
    .style("text-anchor", "end")
    .style("font-size", "12px")
    .text(this.displayStrings.devLabel + "=" + dev.toFixed(2) + " σ");

  // In Chi mode, when the correlated detector-efficiency band entered the fit (state 3), the server
  //  sends eff_corr_bias_sigma: the signed mean of the pulls, which for a correlated band is the one
  //  common efficiency-driven offset shared by every peak.  Annotate it (below the <dev> label) so a
  //  user seeing pulls that sit coherently off-zero understands it is that shared shift, not a misfit.
  //  Absent (states None/ErrorPropagation, or the live-edit chart) => no note.
  this.svg.selectAll(".effcorrtext").remove();
  if( this.showChi
      && (typeof data.eff_corr_bias_sigma === 'number')
      && isFinite(data.eff_corr_bias_sigma)
      && (Math.abs(data.eff_corr_bias_sigma) > 0.1) ) {
    const note = this.displayStrings.effCorrNote.replace( "{1}", Math.abs(data.eff_corr_bias_sigma).toFixed(1) );
    this.svg.append("text")
      .attr("class", "effcorrtext")
      .attr("x", parentWidth - 10)
      .attr("y", 31)
      .style("text-anchor", "end")
      .style("font-size", "11px")
      .style("fill", "var(--interspec-fainter-text-color, #a0a0a0)")
      .text( note );
  }

  // Drop off-scale value labels that would overlap the text above, or each other; the marker's
  //  tooltip still gives the value.
  const occupied = [];
  this.svg.selectAll(".devtext, .effcorrtext").each( function(){ occupied.push( this.getBoundingClientRect() ); } );
  this.plotGroup.selectAll("text.offscale-label").each( function(){
    const r = this.getBoundingClientRect();
    const overlaps = occupied.some( o => (r.left < o.right) && (r.right > o.left) && (r.top < o.bottom) && (r.bottom > o.top) );
    if( overlaps )
      d3.select(this).remove();
    else
      occupied.push( r );
  } );
};//ShieldingSourceFitPlot.prototype.setData


ShieldingSourceFitPlot.prototype.handleResize = function() {
  if( this.data )
    this.setData( this.data );
};//ShieldingSourceFitPlot.prototype.handleResize
