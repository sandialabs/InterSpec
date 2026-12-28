// Akima interpolation helper function; the slope at point `i`, which must have two points on each side.
//  Must match calcA(...) in DetectorPeakResponse.cpp.
function calcA(i, xy) {
  const slope = (lhs, rhs) => {
    const dx = rhs.energy - lhs.energy;
    return (dx === 0) ? 0 : (rhs.efficiency - lhs.efficiency) / dx;
  };

  const m0 = slope(xy[i-2], xy[i-1]);
  const m1 = slope(xy[i-1], xy[i]);
  const m2 = slope(xy[i], xy[i+1]);
  const m3 = slope(xy[i+1], xy[i+2]);
  
  const dm1 = Math.abs(m1 - m0);
  const dm3 = Math.abs(m3 - m2);
  
  if (dm1 + dm3 === 0) {
    return (m1 + m2) / 2;
  }
  
  return (dm3 * m1 + dm1 * m2) / (dm1 + dm3);
}

// Akima interpolation function; must match DetectorPeakResponse::akimaInterpolate(...)
function akimaInterpolate(z, xy) {
  if (!xy || xy.length === 0) return 0;
  if (xy.length === 1) return xy[0].efficiency;
  
  // Find the interval
  let i = 0;
  for (i = 0; i < xy.length - 1; i++) {
    if (z <= xy[i + 1].energy) break;
  }
  
  if (i >= xy.length - 1) return xy[xy.length - 1].efficiency;
  if (i === 0 && z < xy[0].energy) return xy[0].efficiency;
  
  const x0 = xy[i].energy;
  const x1 = xy[i + 1].energy;
  const y0 = xy[i].efficiency;
  const y1 = xy[i + 1].efficiency;
  
  const h = x1 - x0;
  if (h === 0) return y0;
  
  const t = (z - x0) / h;
  
  const n = xy.length;
  if (n < 6 || i < 2 || (n - i) <= 3) {
    return y0 + t * (y1 - y0);
  }
  
  const a0 = calcA(i, xy);
  const a1 = calcA(i + 1, xy);
  
  return y0 + t * (a0 * h + t * (3 * (y1 - y0) - (2 * a0 + a1) * h + t * ((a0 + a1) * h - 2 * (y1 - y0))));
}

// Exponential of log power series efficiency calculation
function expOfLogPowerSeriesEfficiency(energy, coefs) {
  if (!coefs || coefs.length === 0) return 0;
  if (energy <= 0) return 0;
  
  const logE = Math.log(energy);
  let sum = 0;
  let logEPower = 1;
  
  for (let i = 0; i < coefs.length; i++) {
    sum += coefs[i] * logEPower;
    logEPower *= logE;
  }
  
  return Math.exp(sum);
}

// FWHM calculation function
function peakResolutionFWHM(energy, form, pars) {
  if (!pars || pars.length === 0) return 0;
  
  switch (form) {
    case 'kGadrasResolutionFcn':
    {
      if (pars.length !== 3) {
        throw new Error('DetectorPeakResponse::peakResolutionFWHM(): pars not defined');
      }
      
      // GADRAS Fortran GetFWHM "form C" - must match the C++ DetectorPeakResponse::peakResolutionFWHM
      const a = pars[0];   // resolution offset ("FWHM @ 0"); its sign selects the low-energy branch
      const b = pars[1];   // resolution @ 661 (percent)
      const c = pars[2];   // resolution power
      energy = Math.max(energy, 10.0);

      if (energy > 661.0) {
        return 6.61 * b * Math.pow(energy / 661.0, c);
      }

      if (a >= 0.0) {
        const zeroLimit = Math.max(0.0, a * (661.0 - energy) / 661.0);
        const fwhm = 6.61 * b * Math.pow(energy / 661.0, c);
        return Math.sqrt(zeroLimit * zeroLimit + fwhm * fwhm);
      }

      const p = Math.pow(c, 1.0 / Math.log(1.0 - a));
      return 6.61 * b * Math.pow(Math.max(30.0, energy) / 661.0, p);
    }

    case 'kSqrtEnergyPlusInverse':
    {
      if (pars.length !== 3) {
        throw new Error('DetectorPeakResponse::peakResolutionFWHM(): pars not defined');
      }
      
      // Convert energy from keV to keV (PhysicalUnits::keV == 1.0 in C++)
      // energy /= PhysicalUnits::keV; // This is a no-op since PhysicalUnits::keV == 1.0
      
      return Math.sqrt(pars[0] + pars[1] * energy + pars[2] / energy);
    }

    case 'kConstantPlusSqrtEnergy':
    {
      if (pars.length !== 2) {
        throw new Error('DetectorPeakResponse::peakResolutionFWHM(): pars not defined');
      }
      
      // Convert energy from keV to keV (PhysicalUnits::keV == 1.0 in C++)
      // energy /= PhysicalUnits::keV; // This is a no-op since PhysicalUnits::keV == 1.0
      
      return pars[0] + pars[1] * Math.sqrt(energy);
    }

    case 'kSqrtPolynomial':
    {
      if (pars.length < 1) {
        throw new Error('DetectorPeakResponse::peakResolutionFWHM(): pars not defined');
      }
      
      // Convert energy from keV to MeV (PhysicalUnits::MeV in C++)
      energy = energy / 1000.0;
      
      // Use Horner's method to evaluate the polynomial - more stable
      let val = pars[pars.length - 1];
      for (let i = pars.length - 2; i >= 0; i--) {
        val = val * energy + pars[i]; // Multiply by x and add the next coefficient
      }
      
      return Math.sqrt(val);
    }

    case 'kNumResolutionFnctForm':
      throw new Error('DetectorPeakResponse::peakResolutionFWHM(): Resolution not defined');

    default:
      throw new Error('DetectorPeakResponse::peakResolutionFWHM(): Unknown FWHM form: ' + form);
  }
}

// DetectorPeakResponseJS class for handling efficiency and FWHM calculations
class DetectorPeakResponseJS {
  constructor(data) {
    this.data = data;
    
    // Validate JavaScript calculations against C++ values if validation data is present
    if (data && data.validation) {
      this.validateCalculations();
    }
  }
  
  validateCalculations() {
    const validation = this.data.validation;
    if (!validation.energies || !validation.efficiencies || !validation.fwhms) {
      console.warn('DetectorPeakResponseJS: Incomplete validation data');
      return;
    }
    
    if (validation.energies.length !== validation.efficiencies.length || 
        validation.energies.length !== validation.fwhms.length) {
      console.warn('DetectorPeakResponseJS: Validation data arrays have mismatched lengths');
      return;
    }
    
    // We will let the tollerances be very generous on account of the C++ using floats everywhere...
    const eff_tolerance = 1e-3; // Relative tolerance for floating point comparison
    const fwhm_tolerance = 1e-3; // Relative tolerance for floating point comparison
    
    // Test efficiency calculations
    for (let i = 0; i < validation.energies.length; i++) {
      const energy = validation.energies[i];
      const expectedEfficiency = validation.efficiencies[i];
      
      if (expectedEfficiency !== null && this.hasEfficiency()) {
        const calculatedEfficiency = this.efficiency(energy);
        
        if (calculatedEfficiency === null) {
          console.assert(false, `DetectorPeakResponseJS: efficiency(${energy}) returned null, expected ${expectedEfficiency}`);
        } else {
          const relativeError = Math.abs(calculatedEfficiency - expectedEfficiency) / Math.abs(expectedEfficiency);
          console.assert(relativeError < eff_tolerance || expectedEfficiency < 1e-8, 
            `DetectorPeakResponseJS: efficiency(${energy}) = ${calculatedEfficiency}, expected ${expectedEfficiency}, relative error = ${relativeError}`);
        }
      }
    }
    
    // Test FWHM calculations
    for (let i = 0; i < validation.energies.length; i++) {
      const energy = validation.energies[i];
      const expectedFwhm = validation.fwhms[i];
      
      if (expectedFwhm !== null && this.hasFwhm()) {
        const calculatedFwhm = this.fwhm(energy);
        
        if (calculatedFwhm === null) {
          console.assert(false, `DetectorPeakResponseJS: fwhm(${energy}) returned null, expected ${expectedFwhm}`);
        } else {
          const relativeError = Math.abs(calculatedFwhm - expectedFwhm) / Math.abs(expectedFwhm);
          console.assert(relativeError < fwhm_tolerance, 
            `DetectorPeakResponseJS: fwhm(${energy}) = ${calculatedFwhm}, expected ${expectedFwhm}, relative error = ${relativeError}`);
        }
      }
    }
  }
  
  // Check if efficiency data is available
  hasEfficiency() {
    return this.data && this.data.efficiency && this.data.efficiency.form;
  }
  
  // Check if FWHM data is available
  hasFwhm() {
    return this.data && this.data.fwhm && this.data.fwhm.form;
  }
  
  // Get energy extent
  getEnergyExtent() {
    if (this.data && this.data.extent) {
      return this.data.extent;
    }
    return [50, 3000]; // Default fallback
  }

  // The part of the extent a chart opens on (the detector's valid range, at most 8 MeV); zooming
  //  out still goes to the whole extent.
  getInitialEnergyRange() {
    if (this.data && this.data.initialRange) {
      return this.data.initialRange;
    }
    return this.getEnergyExtent();
  }
  
  // The absolute-to-intrinsic conversion factor at an energy, or 1 when the curve is already
  // intrinsic.  A FarFieldAbsolute curve stores absolute efficiency at its reference distance; the
  // factor is 1/(solid-angle fraction), times an air-attenuation correction when the detector asks
  // for one (which is what makes it energy dependent).  Sampled by C++ and interpolated here, which
  // mirrors DetectorPeakResponse::intrinsicEfficiency()'s own product.
  absToIntrinsic(energy) {
    const f = this.data && this.data.absToIntrinsic;
    if (!f || !f.energies || !f.factors || f.energies.length < 1)
      return 1.0;

    const es = f.energies, fs = f.factors;
    if (energy <= es[0]) return fs[0];
    if (energy >= es[es.length - 1]) return fs[es.length - 1];

    for (let i = 1; i < es.length; ++i) {
      if (energy <= es[i]) {
        const t = (energy - es[i-1]) / (es[i] - es[i-1]);
        return fs[i-1] + t * (fs[i] - fs[i-1]);
      }
    }
    return fs[fs.length - 1];
  }

  // Calculate efficiency at given energy.  Always the INTRINSIC efficiency (per gamma striking the
  // detector face), whatever the stored curve happens to hold - see absToIntrinsic().
  efficiency(energy) {
    if (!this.hasEfficiency()) {
      return null;
    }
    
    const effData = this.data.efficiency;
    
    const energyInUnits = energy / effData.energyUnits;
    let eff = null;
    if (effData.form === 'kEnergyEfficiencyPairs') {
      eff = akimaInterpolate(energyInUnits, effData.pairs);
    } else if (effData.form === 'kExpOfLogPowerSeries') {
      eff = expOfLogPowerSeriesEfficiency(energyInUnits, effData.coefficients);
    }

    if (eff === null)
      return null;

    // The stored curve is one element's; the detector is `efficiencyMultiple` of them (absent = 1;
    // a formula curve is sampled with it already applied).
    const multiple = (typeof this.data.efficiencyMultiple === 'number') ? this.data.efficiencyMultiple : 1.0;

    return eff * multiple * this.absToIntrinsic(energy);
  }
  
  // Whether a fractional efficiency uncertainty envelope was provided.
  hasEffUncert() {
    const u = this.data && this.data.effUncertFrac;
    return !!(u && u.energies && u.fracUncerts && u.energies.length > 1);
  }

  // Fractional (1-sigma) efficiency uncertainty at the given energy, linearly
  // interpolated (constant extrapolation) over the exported sample points, or
  // null when no envelope is available.  This is the TOTAL - what the activity
  // fit propagates.
  fracUncert(energy) {
    return this.interpUncert(energy, 'fracUncerts');
  }

  // The part of fracUncert(energy) that is an ad hoc model envelope (a transfer
  // model's off-axis allowance, a regime floor - things no measurement of this
  // detector constrains) rather than something its own data supports.  0 for a
  // plain curve DRF, whose uncertainty is all data-derived.
  modelFracUncert(energy) {
    const val = this.interpUncert(energy, 'modelFracUncerts');
    return (val === null) ? 0 : val;
  }

  // The data-derived part: what is left of the total once the model envelope is
  // taken out (they add in quadrature).
  dataFracUncert(energy) {
    const total = this.fracUncert(energy);
    if (total === null)
      return null;
    const model = Math.min(this.modelFracUncert(energy), total);
    return Math.sqrt(Math.max(0, total*total - model*model));
  }

  // Whether the data-derived part above is a measurement of this detector at all, or a default
  // standing in for one (see DetectorPeakResponse::toJSON).
  uncertDataIsAssumed() {
    const u = this.data && this.data.effUncertFrac;
    return !!(u && u.dataIsAssumed);
  }

  interpUncert(energy, field) {
    if (!this.hasEffUncert())
      return null;

    const es = this.data.effUncertFrac.energies;
    const fs = this.data.effUncertFrac[field];
    if (!fs || fs.length !== es.length)
      return null;
    if (energy <= es[0]) return fs[0];
    if (energy >= es[es.length - 1]) return fs[es.length - 1];

    for (let i = 1; i < es.length; ++i) {
      if (energy <= es[i]) {
        const t = (energy - es[i-1]) / (es[i] - es[i-1]);
        return fs[i-1] + t * (fs[i] - fs[i-1]);
      }
    }
    return fs[fs.length - 1];
  }

  // Calculate FWHM at given energy
  fwhm(energy) {
    if (!this.hasFwhm()) {
      return null;
    }
    
    try {
      return peakResolutionFWHM(energy, this.data.fwhm.form, this.data.fwhm.coefficients);
    } catch (error) {
      return null;
    }
  }
}

// Make the class available globally
if (typeof window !== 'undefined') {
  window.DetectorPeakResponseJS = DetectorPeakResponseJS;
}

// For Node.js environments
if (typeof module !== 'undefined' && module.exports) {
  module.exports = DetectorPeakResponseJS;
}
