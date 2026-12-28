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

#include <map>
#include <set>
#include <cmath>
#include <deque>
#include <regex>
#include <atomic>
#include <cfloat>
#include <chrono>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <cassert>
#include <iostream>
#include <iterator>
#include <optional>
#include <algorithm>
#include <stdexcept>

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay/SandiaDecay.h"

#include "io/DetectorResponse.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MakeDrfFit.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/MakeDrfCalc.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/PhysicalUnitsLocalized.h"

using namespace std;

namespace
{
  /** The energy a peak's gammas are attributed at: its assigned gamma's, or with none (e.g., a peak
   of a source the user gave a branching ratio for) its mean. */
  double peak_gamma_energy( const PeakDef &peak )
  {
    if( peak.parentNuclide() || peak.xrayElement() || peak.reaction() )
    {
      try
      {
        return peak.gammaParticleEnergy();
      }catch( std::exception & )
      {
        //A source without the gamma resolved; use the mean
      }
    }//if( the peak has a source )

    return peak.mean();
  }//peak_gamma_energy(...)


  /** Writes `s` as a CSV field: quoted if it has a comma, tab, quote, or line ending, with quotes doubled. */
  void output_csv_field( std::ostream &out, std::string s )
  {
    if( s.find('"') != std::string::npos ) //Escape double-quotes
    {
      std::string::size_type pos = 0;
      while( 1 )
      {
        pos = s.find( '"', pos );
        if( pos == std::string::npos )
          break;
        s.replace(pos,1,"\"\"");
        pos += 2; //Need to skip over those two quotes, to avoid an infinite loop!
      }

      out << '"' << s << '"';
    }else if( s.find(',') != std::string::npos
             || s.find('\t') != std::string::npos
             || s.find('\n') != std::string::npos
             || s.find('\r') != std::string::npos )  //Need to surround with "..."
    {
      out << '"' << s << '"';
    }else
      out << s;
  }//output_csv_field


  /** Uncertainty of the efficiency equation at `energy` (in the equation's units); negative if it
   can not be computed.  With the coefficient covariance (row-major) this is linear propagation;
   without it, only the individual uncertainties are combined - which greatly overstates it, since
   the coefficients are strongly correlated. */
  float effEqnUncert( const float energy, vector<float> coefs, const vector<float> &uncerts,
                      const vector<double> &cov, const double cov_energy )
  {
    assert( coefs.size() == uncerts.size() );

    const float eff = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, coefs );

    if( cov.size() == coefs.size()*coefs.size() )
    {
      const double uncert = DetectorPeakResponse::expOfLogPowerSeriesEfficiencyUncert( energy, coefs, cov, cov_energy );
      return (uncert >= 0.0) ? static_cast<float>( uncert ) : -999.9f;
    }

    double neguncert = 0.0, posuncert = 0.0;

    for( size_t i = 0; i < uncerts.size(); ++i )
    {
      const float orig = coefs[i];
      coefs[i] = orig + uncerts[i];
      const double plus = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, coefs ) - eff;
      coefs[i] = orig - uncerts[i];
      const double minus = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, coefs ) - eff;
      coefs[i] = orig;
      if( plus > 0.0 )
        posuncert += plus*plus;
      else
        neguncert += plus*plus;
      if( minus > 0.0 )
        posuncert += minus*minus;
      else
        neguncert += minus*minus;
    }//for( size_t i = 0; i < uncerts.size(); ++i )

    posuncert = sqrt(posuncert);
    neguncert = sqrt(neguncert);

    if( std::isnan(posuncert) || std::isinf(posuncert)
       || std::isnan(neguncert) || std::isinf(neguncert) )
      return -999.9f;

    return 0.5f*(posuncert + neguncert);
  }//float effEqnUncert(...)
}//namespace


namespace MakeDrfCalc
{

std::vector<MakeDrfFit::EffFitPoint> intrinsicFitPoints( const MeasuredDrfPoints &points,
                                                         const GeometryChoice &geom,
                                                         const bool inMeV )
{
  const bool use_kernel = (!geom.fixedGeometry && geom.geometry);
  if( !geom.fixedGeometry && !use_kernel && (geom.diameter <= 0.0) )
    throw runtime_error( "A detector diameter is needed to interpret the measured points." );

  // The kernel quotes the far field against the diameter the fitted curve will be stored with, so
  //  the DRF's flat-disk evaluation reads the points back (for Make Detector Response's geometry
  //  mode that is the active crystal face; for a re-fit of an existing DRF, whatever diameter it
  //  states).
  std::unique_ptr<CeeLoUtils::GeometryKernel> kernel;
  if( use_kernel )
    kernel.reset( new CeeLoUtils::GeometryKernel( *geom.geometry, 2048, geom.diameter / PhysicalUnits::cm ) );

  // Flat disk: geometric factor and its distance slope (per cm), central difference
  auto flat_factor = [&geom]( const double dist ) -> double {
    return DetectorPeakResponse::fractionalSolidAngle( geom.diameter, dist + geom.setback );
  };

  vector<MakeDrfFit::EffFitPoint> answer;
  for( const MeasuredEffPoint &p : points.points() )
  {
    if( (p.energy <= 0.0f) || (p.efficiency <= 0.0f) )
      continue;

    double g = 1.0, slope_per_cm = 0.0;
    if( !geom.fixedGeometry )
    {
      if( p.distance < 0.0f )
        continue;  //no geometry to divide out

      if( use_kernel )
      {
        const double d_cm = p.distance / PhysicalUnits::cm;
        g = kernel->intrinsicFactor( p.energy, d_cm );
        if( p.distanceUncert > 0.0f )
          slope_per_cm = kernel->intrinsicFactorDistanceSlope( p.energy, d_cm );
      }else
      {
        g = flat_factor( p.distance );
        if( p.distanceUncert > 0.0f )
        {
          const double delta = std::max( 0.05*PhysicalUnits::cm, 1.0E-3*p.distance );
          const double lo = flat_factor( std::max( 0.0, p.distance - delta ) );
          const double hi = flat_factor( p.distance + delta );
          if( (lo > 0.0) && (hi > 0.0) )
            slope_per_cm = log( hi / lo ) / ((2.0*delta) / PhysicalUnits::cm);
        }
      }//if( use_kernel ) / else
    }//if( !geom.fixedGeometry )

    if( (g <= 0.0) || std::isnan(g) || std::isinf(g) )
      continue;

    MakeDrfFit::EffFitPoint fp;
    fp.energy = inMeV ? (p.energy / 1000.0f) : p.energy;
    fp.efficiency = static_cast<float>( p.efficiency / (g * geom.efficiencyMultiple) );
    fp.fracStatUncert = p.fracStatUncert;
    fp.fracCertUncert = p.fracCertUncert;
    fp.fracDistUncert = static_cast<float>( fabs(slope_per_cm) * (p.distanceUncert / PhysicalUnits::cm) );
    fp.sourceKey = p.sourceKey;
    answer.push_back( std::move(fp) );
  }//for( const MeasuredEffPoint &p : points.points() )

  return answer;
}//intrinsicFitPoints(...)


std::shared_ptr<DetectorPeakResponse> assembleDrf( const std::string &name,
                                                   const std::string &description,
                                                   const MeasuredDrfPoints &points,
                                                   const GeometryChoice &geom,
                                                   const FitResults &fit,
                                                   std::shared_ptr<ceelo::DetectorResponse> mcResponse )
{
  if( fit.eff.coefs.empty() )
    throw runtime_error( "Equation coefficients are empty." );

  if( !(geom.efficiencyMultiple > 0.0) || !std::isfinite(geom.efficiencyMultiple) )
    throw runtime_error( "The efficiency multiple must be greater than zero." );

  for( const float val : fit.eff.coefs )
  {
    if( std::isnan(val) || std::isinf(val) )
      throw runtime_error( "An equation coefficient is invalid." );
  }

  const bool far_field = ((fit.geometryType == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
                          || (fit.geometryType == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute));
  if( far_field && ((geom.diameter <= 0.0) || std::isnan(geom.diameter) || std::isinf(geom.diameter)) )
    throw runtime_error( "Detector diameter entered is not a valid distance." );

  auto drf = make_shared<DetectorPeakResponse>( name, description );

  const float eqnEnergyUnits = fit.effInMeV ? 1000.0f : 1.0f;
  drf->fromExpOfLogPowerSeries( fit.eff.coefs, fit.eff.uncerts, 0.0,
                                far_field ? static_cast<float>(geom.diameter) : 0.0f,
                                eqnEnergyUnits, fit.lowerEnergy, fit.upperEnergy, fit.geometryType );
  drf->setDrfSource( DetectorPeakResponse::DrfSource::UserCreatedDrf );

  // Before any response is made: they are given it (the fitted equation is one element's).
  drf->setEfficiencyMultiple( geom.efficiencyMultiple );

  // The flat-disk setback: entered directly, or implied by the geometry - its front layers and front
  //  dead layer, to the active crystal face the diameter is (see CeeLoUtils::activeFaceSetback)
  double setback = geom.setback;
  if( far_field && geom.geometry )
    setback = CeeLoUtils::activeFaceSetback( *geom.geometry ) * PhysicalUnits::cm;
  if( far_field && (setback > 0.0) )
    drf->setDetectorSetback( setback );

  if( !fit.fwhm.coefs.empty() && (fit.fwhmForm != DetectorPeakResponse::kNumResolutionFnctForm) )
    drf->setFwhmCoefficients( fit.fwhm.coefs, fit.fwhmForm, fit.fwhm.uncerts );

  if( fit.peakFitPrefs )
    drf->setPeakFitDetPrefs( fit.peakFitPrefs );

  if( fit.pileupResolvingTime )
    drf->setPileupResolvingTime( fit.pileupResolvingTime );

  // Raw points (+ source table) for provenance and re-grounding, and the efficiency uncertainty:
  //  the fit's coefficient covariance (what the curve's uncertainty actually is), with the points'
  //  own block covariance kept alongside as the fallback for other representations.
  shared_ptr<DetectorEfficiencyUncert> uncert;
  if( !points.empty() )
  {
    auto pts = make_shared<MeasuredDrfPoints>( points );
    drf->setMeasuredPoints( pts );

    // The points' covariance is the fallback: without it there is still the fit's, below
    try
    {
      uncert = pts->toEfficiencyUncert();
    }catch( std::exception &e )
    {
      cerr << "MakeDrfCalc::assembleDrf: not storing the points' covariance: " << e.what() << endl;
    }
  }
  if( !uncert )
    uncert = make_shared<DetectorEfficiencyUncert>();

  const size_t ncoef = fit.eff.coefs.size();
  if( fit.eff.covRowMajor.size() == ncoef*ncoef )
  {
    // A covariance the setter refuses (not a possible set of errors) must not take the whole DRF
    //  down with it - the points' own block covariance is still a usable statement.
    try
    {
      const double units = fit.effInMeV ? PhysicalUnits::MeV : PhysicalUnits::keV;
      uncert->setCoefficientCovariance( fit.eff.covRowMajor, fit.eff.covEnergy*units );
    }catch( std::exception &e )
    {
      cerr << "MakeDrfCalc::assembleDrf: not storing the fit covariance: " << e.what() << endl;
    }
  }//if( the fit produced a coefficient covariance )

  if( !uncert->isEmpty() )
    drf->setEfficiencyUncert( uncert );

  if( geom.geometry && far_field )
    drf->setGeometry( geom.geometry );

  // The CeeLo response: a generated (MC) one grounded to the raw points, else the instant
  //  curve-transfer anchored on the fitted curve with its covariance.  Never both - the MC
  //  grounding carries the raw-point covariance, the transfer carries the fit covariance.
  // Only a response for the geometry being recorded: one generated for an earlier geometry, or
  //  before switching to the diameter-only flat disk, describes some other detector.
  if( mcResponse && geom.geometry && far_field )
  {
    // Re-ground only a response that ARRIVED grounded: the MC tool grounds (or deliberately does
    //  not, per its "correct to this detector's measured efficiency" checkbox) before handing the
    //  response over, and re-grounding an ungrounded one would override that choice.  We still
    //  redo it, because the measured points may have changed since.
    const bool was_grounded = !mcResponse->grounding.empty();

    // The multiple may have been changed since the Monte Carlo ran; k(E) is fit with the scale in
    //  the model, so the response has to carry the DRF's before grounding (and before attaching,
    //  either way - the DRF already holds the multiple, and attaching a response adopts its scale).
    const bool rescale = (mcResponse->efficiency_scale != geom.efficiencyMultiple);

    // Ground/rescale a COPY: the caller's response is attached to every DRF stored or exported from
    //  it, so changing it in place would change DRFs already in use (and race threads evaluating
    //  them).  DetectorResponse is not copyable, so copy through its codec (as
    //  CeeLoUtils::withoutGrounding does) - only when there is something to change, as that is a
    //  full serialize and parse.
    shared_ptr<ceelo::DetectorResponse> response;
    if( was_grounded || rescale )
    {
      try
      {
        response = ceelo::DetectorResponse::from_xml_string( mcResponse->to_xml_string() );
      }catch( std::exception &e )
      {
        cerr << "MakeDrfCalc::assembleDrf: failed to copy MC response: " << e.what() << endl;
      }

      if( response )
        response->efficiency_scale = geom.efficiencyMultiple;
    }//if( was_grounded || rescale )

    if( !response )
    {
      // As handed over, unmodified - unless it carries another multiple, which would make every
      //  efficiency off by their ratio; then the DRF goes without a response (the curve stands).
      if( !rescale )
        drf->setCeeloResponse( mcResponse );
      else
        cerr << "MakeDrfCalc::assembleDrf: not attaching the MC response, as it could not be given"
                " the efficiency multiple." << endl;
    }else if( was_grounded )
    {
      try
      {
        // k(E) is the ratio of measurement to the UNGROUNDED model, so the old grounding has to go
        //  before any model efficiency is evaluated - `ground_to_points` clears it too, but only
        //  after honoring a pre-filled `model_eff`, which would otherwise already carry exp(ln_k)
        //  and drive the new k(E) to 1 (silently cancelling the grounding).
        response->grounding = ceelo::GroundingBlock();

        const vector<ceelo::GroundingPoint> ground_pts = CeeLoUtils::groundingPoints( points.points() );

        if( !ground_pts.empty() )
          CeeLoUtils::groundResponseToFacePoints( *response, ground_pts, /*curve_derived=*/false,
                                                  CeeLoUtils::measuredPointGroundingOptions() );
      }catch( std::exception &e )
      {
        cerr << "MakeDrfCalc::assembleDrf: failed to ground MC response: " << e.what() << endl;
        response->grounding = ceelo::GroundingBlock();  //attach ungrounded
      }

      drf->setCeeloResponse( response );
    }else
    {
      drf->setCeeloResponse( response );  //only rescaled
    }//if( could not copy the response ) / else if( re-ground ) / else
  }else if( geom.geometry && far_field )
  {
    try
    {
      drf->setCeeloResponse( curveTransferResponse( drf, *geom.geometry ) );
    }catch( std::exception &e )
    {
      cerr << "MakeDrfCalc::assembleDrf: could not build the curve-transfer response: " << e.what() << endl;
    }
  }//if( mcResponse ) / else if( geometry )

  // Make Detector Response states the active crystal face for a geometry it fits, so this is a no-op
  //  from there; any other caller's diameter is re-quoted onto it, keeping the response and every
  //  far-field efficiency as they are.
  CeeLoUtils::restateOnActiveFace( *drf );

  if( !drf->isValid() )
    throw runtime_error( "DRF wasnt valid after creation" );

  return drf;
}//assembleDrf(...)


GeometryChoice geometryChoiceForDrf( const DetectorPeakResponse &drf )
{
  GeometryChoice answer;
  answer.fixedGeometry = drf.isFixedGeometry();
  if( answer.fixedGeometry )
    return answer;

  answer.geometry = drf.geometry();
  answer.diameter = drf.detectorDiameter();
  answer.setback = drf.detectorSetback();
  answer.efficiencyMultiple = drf.efficiencyMultiple();

  return answer;
}//geometryChoiceForDrf(...)


std::shared_ptr<ceelo::DetectorResponse> curveTransferResponse( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                                                const ceelo::GeometryDescriptor &geometry )
{
  if( !drf )
    throw runtime_error( "curveTransferResponse: no DRF" );

  const CeeLoUtils::TransferAnchor anchor = CeeLoUtils::curveAnchorWithCovarianceForDrf( drf, geometry, -1.0 );
  const ceelo::AnchorCurve tot_curve = CeeLoUtils::totalTransferAnchorForDrf( drf, anchor );
  const shared_ptr<ceelo::DetectorResponse> answer
            = CeeLoUtils::makeTransferResponse( geometry, anchor, tot_curve, drf->name(), drf->efficiencyMultiple() );
  if( !answer )
    throw runtime_error( "the curve-transfer response could not be made" );

  return answer;
}//curveTransferResponse(...)


void refitEfficiencyFromPoints( DetectorPeakResponse &drf,
                                const MeasuredDrfPoints &points,
                                const int nterms,
                                std::string &warnings )
{
  warnings.clear();

  if( points.empty() )
    throw runtime_error( "There are no measured points to fit." );

  // The fit is of the INTRINSIC efficiency (intrinsicFitPoints divides each point's source geometry
  //  out), so installing it on a DRF whose curve is read as absolute efficiency would be wrong by a
  //  solid angle.  Such a detector has to be re-characterized, not re-fit in place.
  if( drf.geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute )
    throw runtime_error( "This detector states ABSOLUTE efficiency at a fixed distance, which a"
                         " re-fit of intrinsic efficiency cannot express." );

  const shared_ptr<const DetectorEfficiencyCurve> curve = drf.efficiencyCurve();

  // The equation keeps the units it was written in, so its coefficients stay comparable with the
  //  ones the user (or a previous fit) can see.
  const float units = (curve && curve->isValid() && (curve->energyUnits() > 0.0f))
                      ? curve->energyUnits() : static_cast<float>(PhysicalUnits::keV);
  const bool inMeV = (units > 10.0f);

  int order = nterms;
  if( order <= 0 )
    order = curve ? static_cast<int>( curve->expOfLogPowerSeriesCoeffs().size() ) : 0;
  if( order <= 0 )
    order = 4;  //a DRF that was not an equation before (a pairs curve being re-fit) gets the default

  const GeometryChoice geom = geometryChoiceForDrf( drf );
  const vector<MakeDrfFit::EffFitPoint> effpts = intrinsicFitPoints( points, geom, inMeV );

  if( static_cast<int>(effpts.size()) < 2 )
    throw runtime_error( "At least two usable measured points are needed to fit an efficiency"
                         " equation (points need a positive energy, efficiency, and - for a"
                         " far-field detector - a source distance)." );

  // More terms than points would be an under-determined fit; fall back rather than refuse, since the
  //  term count is not something the user chose here.
  if( static_cast<int>(effpts.size()) < order )
    order = static_cast<int>( effpts.size() );

  const MakeDrfFit::EffFitResult fit = MakeDrfFit::performEfficiencyFit( effpts, order, PhysicalUnits::MeV/units );
  warnings = fit.warnings;

  if( fit.coefs.empty() )
    throw runtime_error( "The efficiency fit returned no coefficients." );

  for( const float val : fit.coefs )
  {
    if( std::isnan(val) || std::isinf(val) )
      throw runtime_error( "The efficiency fit returned an invalid coefficient." );
  }

  // The energy range the points actually cover (they are sorted by energy).
  const float lower = points.points().front().energy;
  const float upper = points.points().back().energy;

  // Build the whole new state before touching `drf`, so a throw leaves it as it was.
  auto new_curve = make_shared<DetectorEfficiencyCurve>();
  new_curve->setFromExpOfLogPowerSeries( fit.coefs, fit.uncerts, units );

  auto pts = make_shared<MeasuredDrfPoints>( points );

  // The two uncertainty stores this DRF ends up with, from this one fit: the coefficient covariance
  //  (what an equation curve's uncertainty IS - see DetectorEfficiencyCurve::fracCovariance), and
  //  the points' own block covariance beside it as the fallback for other representations.
  shared_ptr<DetectorEfficiencyUncert> uncert = pts->toEfficiencyUncert();
  if( !uncert )
    uncert = make_shared<DetectorEfficiencyUncert>();

  const size_t ncoef = fit.coefs.size();
  bool have_coef_cov = (fit.covRowMajor.size() == (ncoef*ncoef));
  if( have_coef_cov )
  {
    try
    {
      uncert->setCoefficientCovariance( fit.covRowMajor, fit.covEnergy*units );
    }catch( std::exception & )
    {
      have_coef_cov = false;  //not a possible set of errors; the points' covariance still stands
    }
  }//if( the fit produced a coefficient covariance )

  if( !have_coef_cov )
  {
    warnings += (warnings.empty() ? "" : "  ");
    warnings += "The fit did not produce a usable coefficient covariance, so the equation carries"
                " only the uncertainty the measured points imply.";
  }

  new_curve->setUncertainty( uncert->isEmpty() ? nullptr : uncert );

  drf.replaceEfficiencyCurve( new_curve );
  drf.setMeasuredPoints( pts );
  if( upper > lower )
    drf.setEnergyRange( lower, upper );

  // A point the fitted curve cannot get near is almost always a mis-typed cell rather than a bad
  //  fit, and it drags the whole curve with it - so name it.  A fit does not pass through its
  //  points, hence the generous factor before anything is said.
  {
    double worst_ratio = 1.0;
    float worst_energy = 0.0f;
    for( const MakeDrfFit::EffFitPoint &fitpt : effpts )
    {
      if( (fitpt.efficiency <= 0.0f) || (fitpt.energy <= 0.0f) )
        continue;

      const float energy_kev = inMeV ? (1000.0f*fitpt.energy) : fitpt.energy;
      const double curve_eff = new_curve->efficiency( energy_kev );
      if( curve_eff <= 0.0 )
        continue;

      const double ratio = curve_eff / static_cast<double>( fitpt.efficiency );
      const double off_by = (ratio > 1.0) ? ratio : (1.0/ratio);
      if( off_by > worst_ratio )
      {
        worst_ratio = off_by;
        worst_energy = energy_kev;
      }
    }//for( const MakeDrfFit::EffFitPoint &fitpt : effpts )

    if( worst_ratio > 2.0 )
    {
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "the fitted curve is a factor of %.3g from the point at"
                " %.1f keV - check that value", worst_ratio, worst_energy );
      warnings += (warnings.empty() ? "" : "  ");
      warnings += buffer;
    }
  }
}//refitEfficiencyFromPoints(...)


SampleResult samplePoints( const SampleInput &sample,
                           const std::vector<BackgroundPeak> &background,
                           const bool airAttenuation )
{
  typedef GammaInteractionCalc::ShieldingSourceChi2Fcn Chi2Fcn;

  const vector<CalSource> &sources = sample.sources;
  const size_t nsources = sources.size();

  SampleResult answer;
  vector<bool> usable( nsources, false );
  for( size_t i = 0; i < nsources; ++i )
    usable[i] = sources[i].usable;

  // Each gamma line counts toward the nearest of all the spectrum's peaks, used or not.  As
  //  Chi2Fcn::observedPeakEnergyWidths, but a peak without a source assigned is kept, at its mean.
  vector<pair<double,double>> energy_widths;
  for( const SamplePeak &p : sample.peaks )
  {
    if( p.peak )
      energy_widths.emplace_back( peak_gamma_energy( *p.peak ),
                                  p.peak->gausPeak() ? p.peak->sigma() : 0.25*p.peak->roiWidth() );
  }
  std::sort( begin(energy_widths), end(energy_widths) );

  // Per source with a nuclide: the gammas per second (before any attenuation) it puts in each
  //  peak, keyed by the peak's gamma energy (as `energy_widths` is)
  vector<map<double,double>> rates( nsources );
  for( size_t i = 0; i < nsources; ++i )
  {
    const CalSource &src = sources[i];
    if( !usable[i] || !src.nuclide )
      continue;

    try
    {
      const bool decay_during_meas = (sample.realTime > sm_decayDuringMeasFraction*src.nuclide->halfLife);
      SandiaDecay::NuclideMixture mix;
      mix.addNuclideByActivity( src.nuclide, Chi2Fcn::sm_activityUnits );
      Chi2Fcn::cluster_peak_activities( rates[i], energy_widths, mix, src.activity, src.age,
                                        sm_photopeakClusterSigma, -1.0, decay_during_meas,
                                        sample.realTime, nullptr );
    }catch( std::exception &e )
    {
      usable[i] = false;
      answer.sourceErrors.emplace_back( i, e.what() );
    }//try / catch
  }//for( size_t i = 0; i < nsources; ++i )

  // The lines of the unusable sources (at unit activity, and the default age, as theirs may be
  //  what is wrong), and the strongest of each - a peak they add more than a trace to is left out
  vector<vector<SandiaDecay::EnergyRatePair>> unusable_lines( nsources );
  vector<double> unusable_max_rate( nsources, 0.0 );
  for( size_t i = 0; i < nsources; ++i )
  {
    const SandiaDecay::Nuclide * const nuc = sources[i].nuclide;
    if( usable[i] || !nuc )
      continue;

    SandiaDecay::NuclideMixture mix;
    mix.addAgedNuclideByActivity( nuc, 1.0, PeakDef::defaultDecayTime( nuc, nullptr ) );
    unusable_lines[i] = mix.photons( 0.0, SandiaDecay::NuclideMixture::HowToOrder::OrderByEnergy );
    for( const SandiaDecay::EnergyRatePair &line : unusable_lines[i] )
      unusable_max_rate[i] = std::max( unusable_max_rate[i], line.numPerSecond );
  }//for( size_t i = 0; i < nsources; ++i )

  // The fraction of a source's gammas at `energy` that get through its shielding and the air
  auto transmission = [airAttenuation]( const CalSource &src, const double energy ) -> double {
    double trans = 1.0;
    if( airAttenuation && (src.distance > 0.0) )
      trans *= exp( -GammaInteractionCalc::transmission_length_coefficient_air( energy ) * src.distance );

    if( src.shieldMaterial )
    {
      // A named material attenuates by its actual composition (an effective atomic number misses,
      //  e.g., hydrogen's extra electrons per gram - ~10% of mu for water)
      trans *= exp( -GammaInteractionCalc::transmition_coefficient_material( src.shieldMaterial.get(),
                                                                             energy, src.shieldThickness ) );
    }else if( (src.shieldAtomicNumber >= 1.0) && (src.shieldArealDensity > 0.0) )
    {
      const double mu = MassAttenuation::massAttenuationCoefficientFracAN( src.shieldAtomicNumber, energy );
      trans *= exp( -mu * src.shieldArealDensity );
    }
    return trans;
  };//transmission lambda

  for( size_t peak_index = 0; peak_index < sample.peaks.size(); ++peak_index )
  {
    const SamplePeak &sp = sample.peaks[peak_index];
    if( !sp.peak || (sp.source < 0) )
      continue;

    assert( static_cast<size_t>(sp.source) < nsources );
    if( (static_cast<size_t>(sp.source) >= nsources) || !usable[sp.source] )
      continue;  //the source's own problems say why

    const PeakDef &peak = *sp.peak;
    const CalSource &src = sources[sp.source];

    PeakPoint point;
    point.peak = peak_index;
    point.energy = peak_gamma_energy( peak );  //also the key `energy_widths` (so `rates`) use

    // A peak with no nuclide uses the branching ratio the user entered for it
    if( !src.nuclide && (sp.userBr < 0.0) )
    {
      point.status = PeakPoint::Status::NoUserBranchRatio;
      answer.points.push_back( point );
      continue;
    }

    // A data-defined peak has no sigma; a quarter of its ROI stands in, as in `energy_widths`
    const double peak_sigma = peak.gausPeak() ? peak.sigma() : 0.25*peak.roiWidth();

    // Leave out peaks an unusable source would add more than a trace to
    const double match_width = sm_photopeakClusterSigma * peak_sigma;
    for( size_t i = 0; (i < nsources) && (point.interferer < 0); ++i )
    {
      for( const SandiaDecay::EnergyRatePair &line : unusable_lines[i] )
      {
        if( (fabs(line.energy - point.energy) < match_width)
            && (line.numPerSecond > 1.0E-3*unusable_max_rate[i]) )
        {
          point.interferer = static_cast<int>( i );
          break;
        }
      }
    }//for( loop over unusable sources )

    if( point.interferer >= 0 )
    {
      point.status = PeakPoint::Status::NeedsUnusableSource;
      answer.points.push_back( point );
      continue;
    }

    // The background rate is the matching peaks' summed area over the summed live time of the
    //  background spectra they are in - each spectrum counted once, even when two of its peaks
    //  match (e.g., a doublet).
    double bkg_area = 0.0, bkg_area_uncert_sq = 0.0, bkg_lt = 0.0;
    set<size_t> bkg_spectra_used;
    for( const BackgroundPeak &b : background )
    {
      if( !b.peak )
        continue;

      const PeakDef &bpeak = *b.peak;
      if( (fabs(bpeak.mean() - peak.mean()) < 1.5*peak_sigma)
         || (bpeak.parentNuclide() && peak.parentNuclide()
             && (fabs(peak_gamma_energy(bpeak) - point.energy) < 1.0)) )
      {
        bkg_area += bpeak.peakArea();
        bkg_area_uncert_sq += bpeak.peakAreaUncert() * bpeak.peakAreaUncert();
        if( bkg_spectra_used.insert( b.spectrum ).second )
          bkg_lt += b.liveTime;
      }
    }//for( const BackgroundPeak &b : background )

    point.peakArea = peak.peakArea();
    point.peakAreaUncert = peak.peakAreaUncert();

    const bool sub_back = ((bkg_area > DBL_EPSILON) && (bkg_lt > DBL_EPSILON));
    double scaled_back = -1.0, scaled_back_uncert = 0.0;
    if( sub_back )
    {
      point.bkgArea = bkg_area;
      point.bkgLiveTime = bkg_lt;

      scaled_back = sample.liveTime * bkg_area / bkg_lt;
      scaled_back_uncert = scaled_back * sqrt( bkg_area_uncert_sq ) / bkg_area;
      point.peakArea -= scaled_back;
      point.peakAreaUncert = sqrt( point.peakAreaUncert*point.peakAreaUncert
                                   + scaled_back_uncert*scaled_back_uncert );
    }//if( sub_back )

    // Annihilation photons are Doppler broadened, whatever made the positron, so a 511 keV peak is
    //  wider than the detector resolution
    const bool is_annihilation = (peak.sourceGammaType() == PeakDef::SourceGammaType::AnnihilationGamma)
                                 || (peak.gausPeak() && (fabs(peak.mean() - 510.9989) < 0.5*peak.fwhm()));
    point.useForFwhm = (peak.gausPeak() && !is_annihilation);

    // The gammas per second that land in this peak, from each of the spectrum's sources, after
    //  their shielding and the air; their activity uncertainties add in quadrature.
    double rate_sq_uncert = 0.0;
    for( size_t i = 0; i < nsources; ++i )
    {
      if( !usable[i] )
        continue;

      const CalSource &s = sources[i];
      double rate = 0.0;
      if( s.nuclide )
      {
        const auto pos = rates[i].find( point.energy );
        if( pos != end(rates[i]) )
          rate = pos->second;
      }else if( i == static_cast<size_t>(sp.source) )
      {
        rate = sp.userBr * s.activity;
      }

      if( rate <= 0.0 )
        continue;

      rate *= transmission( s, point.energy );
      point.sourceRate += rate;
      rate_sq_uncert += pow( rate * s.fracActivityUncert, 2.0 );
    }//for( size_t i = 0; i < nsources; ++i )

    point.fracSourceUncert = (point.sourceRate > 0.0) ? (sqrt(rate_sq_uncert) / point.sourceRate) : 0.0;

    // Absolute efficiency at this source's own distance
    const double expected = point.sourceRate * sample.liveTime;
    const double eff = point.peakArea / expected;

    if( !(expected > 0.0) || std::isnan(eff) || std::isinf(eff) )
    {
      point.status = PeakPoint::Status::NoSourceGammas;
    }else if( !(point.peakArea > 0.0) )
    {
      point.status = PeakPoint::Status::NoNetArea;
    }else
    {
      // The statistical (peak area) and certificate (source activity) parts are kept separate, plus
      //  the provenance - the fit, a Monte-Carlo grounding, and a later re-fit from the DRF alone all
      //  start from exactly this.
      MeasuredEffPoint &raw = point.measured;
      raw.energy = static_cast<float>( point.energy );
      raw.efficiency = static_cast<float>( eff );
      raw.fracStatUncert = static_cast<float>( point.peakAreaUncert / point.peakArea );
      raw.fracCertUncert = static_cast<float>( point.fracSourceUncert );
      raw.distance = static_cast<float>( src.distance );
      raw.distanceUncert = (src.distance > 0.0) ? static_cast<float>( src.distanceUncert ) : 0.0f;
      raw.peakArea = static_cast<float>( point.peakArea );
      raw.peakAreaUncert = static_cast<float>( point.peakAreaUncert );
      raw.liveTime = static_cast<float>( sample.liveTime );
      if( sub_back )
      {
        raw.bkgPeakArea = static_cast<float>( scaled_back );
        raw.bkgPeakAreaUncert = static_cast<float>( scaled_back_uncert );
      }
    }//if( no gammas ) / else if( no net area ) / else

    answer.points.push_back( point );
  }//for( loop over peaks )

  return answer;
}//samplePoints(...)


int defaultEquationTerms( const int npoints, const int maxTerms )
{
  if( (npoints < 1) || (maxTerms < 1) )
    return 0;
  return std::min( maxTerms, std::max( std::min(npoints, 2), npoints - 2 ) );
}//defaultEquationTerms(...)


int defaultEfficiencyTerms( const vector<MakeDrfFit::EffFitPoint> &points, const int maxTerms )
{
  vector<double> energies;
  for( const MakeDrfFit::EffFitPoint &p : points )
    energies.push_back( p.energy );
  std::sort( begin(energies), end(energies) );

  int num_energies = 0;
  double last_energy = 0.0;
  for( const double energy : energies )
  {
    // The energy of a peak without a nuclide is its mean, which is not exactly the same in each spectrum
    if( energy > 1.002*last_energy )
    {
      num_energies += 1;
      last_energy = energy;
    }
  }//for( const double energy : energies )

  const int limit = num_energies - ((num_energies > 4) ? 2 : ((num_energies > 2) ? 1 : 0));
  return std::min( limit, defaultEquationTerms( static_cast<int>(points.size()), maxTerms ) );
}//defaultEfficiencyTerms(...)


double efficiencyFracUncert( const double energy, const MakeDrfFit::EffFitResult &fit )
{
  if( fit.coefs.empty() || !(energy > 0.0) || !std::isfinite(energy) )
    return -1.0;

  const float x = static_cast<float>( energy );
  const double eff = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( x, fit.coefs );
  const double sigma = DetectorPeakResponse::expOfLogPowerSeriesEfficiencyUncert( x, fit.coefs,
                                                                                   fit.covRowMajor, fit.covEnergy );
  if( !(eff > 0.0) || !std::isfinite(eff) || !(sigma >= 0.0) || !std::isfinite(sigma) )
    return -1.0;

  return sigma / eff;
}//efficiencyFracUncert(...)


vector<EffResidual> efficiencyResiduals( const vector<MakeDrfFit::EffFitPoint> &points,
                                         const MakeDrfFit::EffFitResult &fit,
                                         const vector<bool> &usedInFit )
{
  assert( usedInFit.empty() || (usedInFit.size() == points.size()) );

  vector<EffResidual> answer( points.size() );
  for( size_t i = 0; i < points.size(); ++i )
    answer[i].usedInFit = (usedInFit.size() != points.size()) || usedInFit[i];

  if( fit.coefs.empty() )
    return answer;

  // The stored covariance is inflated by the Birge scale; the fit itself weighted the points by
  //  their stated uncertainties, which is what a fitted point's residual variance follows.
  const double birge = (std::isfinite(fit.birgeScale) && (fit.birgeScale > 1.0)) ? fit.birgeScale : 1.0;

  for( size_t i = 0; i < points.size(); ++i )
  {
    const MakeDrfFit::EffFitPoint &p = points[i];
    EffResidual &r = answer[i];

    const double m = p.efficiency;
    const double f = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( p.energy, fit.coefs );
    if( !(p.energy > 0.0f) || !(m > 0.0) || !std::isfinite(m) || !(f > 0.0) || !std::isfinite(f) )
      continue;

    const double fm = std::sqrt( double(p.fracStatUncert)*p.fracStatUncert
                                 + double(p.fracCertUncert)*p.fracCertUncert
                                 + double(p.fracDistUncert)*p.fracDistUncert );
    const double ff = efficiencyFracUncert( p.energy, fit );

    r.measured = m;
    r.fit = f;
    r.measFracUncert = fm;
    r.fitFracUncert = (ff >= 0.0) ? ff : std::numeric_limits<double>::quiet_NaN();
    r.relative = m/f - 1.0;
    r.relativeUncert = (m/f) * fm;

    const double meas_var = (m*fm) * (m*fm);
    const double fit_var = (ff >= 0.0) ? (f*ff) * (f*ff) : 0.0;
    double var = meas_var + fit_var;
    if( r.usedInFit )
    {
      // The small floor keeps float rounding of a covariance that (nearly) uses up a point's
      //  variance - a curve with about as many terms as points - from giving a huge pull.
      const double reduced = meas_var - fit_var/birge;
      if( reduced > 1.0E-4*meas_var )
        var = reduced;
    }//if( r.usedInFit )

    if( (var > 0.0) && std::isfinite(var) )
      r.pull = (m - f) / std::sqrt( var );
  }//for( size_t i = 0; i < points.size(); ++i )

  return answer;
}//efficiencyResiduals(...)


double peakGammaEnergy( const PeakDef &peak )
{
  return peak_gamma_energy( peak );
}//peakGammaEnergy(...)


double typicalAgeAtAssay( const SandiaDecay::Nuclide * const nuclide )
{
  if( !nuclide )
    return 0.0;

  double age = 5.0 * nuclide->halfLife;
  if( nuclide->canObtainPromptEquilibrium() )
    age = std::log(10000.0)/std::log(2.0) * nuclide->promptEquilibriumHalfLife();

  return std::min( age, 20.0*PhysicalUnits::year );
}//typicalAgeAtAssay(...)


SampleTimes sampleTimes( const SpecUtils::SpecFile &file, const set<int> &samples,
                         const vector<string> &detectors )
{
  SampleTimes answer;

  for( const int sample : samples )
  {
    double sample_realtime = 0.0;
    for( const string &detname : detectors )
    {
      const shared_ptr<const SpecUtils::Measurement> m = file.measurement( sample, detname );
      if( m && (m->num_gamma_channels() > 5) )
      {
        answer.liveTime += m->live_time();
        sample_realtime = std::max( sample_realtime, static_cast<double>(m->real_time()) );
      }
    }//for( const string &detname : detectors )

    answer.realTime += sample_realtime;
  }//for( const int sample : samples )

  return answer;
}//sampleTimes(...)


double decayedActivity( const SandiaDecay::Nuclide * const nuclide, const double activity,
                        const double elapsedSeconds )
{
  if( !nuclide )
    throw std::invalid_argument( "decayedActivity: no nuclide" );

  SandiaDecay::NuclideMixture mix;
  mix.addNuclideByActivity( nuclide, activity );

  return mix.activity( elapsedSeconds, nuclide );
}//decayedActivity(...)


double SourceSpec::fracActivityUncert() const
{
  if( !(activityUncert > 0.0) || !(activity > 0.0) )
    return 0.0;

  const double k = (coverageFactor > 0.0) ? coverageFactor : 1.0;
  const double stated_frac = activityUncertIsFraction ? activityUncert : (activityUncert / activity);
  return stated_frac / k;
}//fracActivityUncert()


namespace
{
/** Where the last of two lengths starts, like the "2 cm" of "1 m 2 cm", or the "3in" of "5ft3in", if it is the thickness of a shield, and not part
 of the distance; i.e., if `after`, the text after them, starts with a material ("Pb", "of lead", "(mild steel)"), or a word like "shield" or
 "thick".  Zero if it is part of the distance, or there are not two lengths.

 This is a fixed list, and not the names of the material database, as that also has the materials of detectors and sources (in "1 m 50 cm
 NaI" the distance is 1.5 m), and what the user added to it.
 */
size_t shield_thickness_pos( const string &lengths, const string &after )
{
  // The same lengths as in distanceInText(...), that may have something in parentheses between them
  static const string paren = "\\([^)]*\\)", number = "(?:[\\s\\d.,+]|" + paren + ")*(?:E[+\\-]?\\d+)?\\s*", between = "(?:\\s|" + paren + ")*";
  static const std::regex lengths_expr( "(" + number + "m(?:et(?:er|re)s?)?" + between + ")[\\d.+]" + number + "cms?\\s*"
                                        "|(" + number + "(?:ft|feet|')" + between + ")[\\d.+]" + number + "(?:in|ins|inch|inchs|inches|\")\\s*",
                                        std::regex::icase );
  std::smatch lengths_mtch;
  if( !std::regex_match( lengths, lengths_mtch, lengths_expr ) )
    return 0;
  const size_t thickness_pos = static_cast<size_t>( lengths_mtch.length(1) + lengths_mtch.length(2) );  //only one of them is matched

  // What may be before the material, like in "of lead", "(mild steel)", "low-carbon steel", "304 stainless", or "5% borated poly"
  static const std::regex start_expr( "(?:\\s*\\(|\\s+|[\\-_])?(?:of\\s+)?"
                                        "(?:(?:3\\d\\d[LH]?|A36|6061(?:-T6)?)[\\s\\-]+(?=(?:stainless|steel|SS|alumini?um|Al)(?![a-z0-9])))?"
                                        "(?:(?:mild|carbon|alloy|tool|structural|galvani[sz]ed|cast|(?:hot|cold)[\\s\\-]*rolled|(?:low|high)[\\s\\-]*(?:carbon|density|alloy)"
                                        "|(?:[\\d.]+\\s*%\\s*)?bor(?:on(?:ated)?|ated)|reinforced|heavy|solid|pure|leaded|dry|wet)[\\s\\-_]+){0,2}", std::regex::icase );
  std::smatch mtch;
  std::regex_search( after, mtch, start_expr, std::regex_constants::match_continuous );
  const string name = mtch.suffix();

  // Capital letters matter for the symbols: "in" and "IN" are a unit, or a word; and "SN" is a serial number
  static const std::regex symbol_expr( "(Pb|PB|Fe|FE|Al|AL|Cu|CU|W(?!/)|Sn|Cd|CD|Ti|TI|Ta|TA|Ni|NI|Zn|ZN|Bi|BI|Be|BE|SS(?:[\\s\\-]*3\\d\\d[LH]?)?)(?![A-Za-z0-9])" );
  static const std::regex name_expr( "(lead|iron|(?:stainless[\\s\\-_]*)?steel|stainless|alumini?um|copper|tungsten|tin|cadmium|titanium|tantalum|nickel"
                                       "|zinc|bismuth|beryllium|brass|bronze|concrete|cement|brick|graphite|water|soil|sand|glass|wood|plywood"
                                       "|poly(?:ethylene)?|HDPE|LDPE|PVC|PMMA|acrylic|lucite|plexiglass?|plastic(?!\\s+(?:scint|det)))(?![a-z0-9])", std::regex::icase );
  static const std::regex shield_expr( "(?:shield(?:s|ing)?|absorbers?|attenuators?|thick(?:ness)?)(?![a-z0-9])", std::regex::icase );

  const auto starts_with = [&name]( const std::regex &expr, std::smatch &mtch ) -> bool {
    return std::regex_search( name, mtch, expr, std::regex_constants::match_continuous );
  };//starts_with lambda

  if( starts_with( shield_expr, mtch ) )
    return thickness_pos;
  if( !starts_with( symbol_expr, mtch ) && !starts_with( name_expr, mtch ) )
    return 0;

  // "Pb-210" and "Fe 55" are nuclides, and not materials; but the numbers of "Fe 60 s" and "Pb 210 uCi" are other values
  static const std::regex mass_number_expr( "[\\s\\-_]*(\\d{1,3}m?)(?![a-z0-9.]|\\s+(?:s|secs?|seconds?|m|mins?|minutes?|h|hrs?|hours?|[cm]m|[a-z]{0,2}(?:ci|bq))(?![a-z]))",
                                            std::regex::icase );
  const string material = mtch.str(1), rest = mtch.suffix();
  const bool is_nuclide = std::regex_search( rest, mtch, mass_number_expr, std::regex_constants::match_continuous )
                          && MakeDrfCalc::nuclideWithName( material + "-" + mtch.str(1) );
  return is_nuclide ? size_t(0) : thickness_pos;
}//shield_thickness_pos(...)


/** Reads the value `text` starts with; see #keyedValue.  Returns the length of its text, or zero if there is none. */
size_t read_leading_value( const string &text, const std::function<double(const string &)> &convert, double &value )
{
  const auto in_word = []( const char c ) -> bool {
    return isalnum( static_cast<unsigned char>(c) ) || (static_cast<unsigned char>(c) >= 0x80);
  };
  const auto is_digit = []( const char c ) -> bool { return (c >= '0') && (c <= '9'); };

  // The longest start of the text that is a value; none is longer than this
  const size_t max_length = 48;
  for( size_t length = std::min( text.size(), max_length ); length > 0; --length )
  {
    const char last = text[length - 1], next = (length < text.size()) ? text[length] : ' ';
    const char after_next = ((length + 1) < text.size()) ? text[length + 1] : ' ';
    if( (last == ' ')
       || (in_word(last) && in_word(next))
       || (((last == '.') || (last == ',')) && is_digit(next))                          //the "0." of "0.5"
       || (is_digit(last) && ((next == '.') || (next == ',')) && is_digit(after_next)) ) //the "0" of "0.5"
    {
      continue;
    }

    try
    {
      const double trial_value = convert( PhysicalUnits::removeThousandsCommas( text.substr( 0, length ) ) );
      if( std::isfinite( trial_value ) )
      {
        // The distance ends before the thickness of a shield, also if there is no space between them, as in "1m2cm Pb"
        const size_t shield_pos = shield_thickness_pos( text.substr( 0, length ), text.substr( length, max_length ) );
        if( shield_pos )
          return read_leading_value( text.substr( 0, shield_pos ), convert, value );

        value = trial_value;
        return length;
      }
    }catch( std::exception & )
    {
    }
  }//for( loop over lengths of text )

  return 0;
}//read_leading_value(...)


/** Finds the next distance given after an "@" in a spectrum title.

 \param pos Where to start looking; set to where the "@" is.
 \param length Set to the length of the text from the "@" to the end of the distance.
 \returns False if there is none.
 */
bool find_title_distance( const string &title, size_t &pos, size_t &length, double &distance )
{
  // A title is whatever a file has in it, so only a reasonable amount of it is looked at, and none of it more than once: a
  //  distance ends before the next '@'
  const size_t max_pos = 1024;
  for( pos = title.find( '@', pos ); pos < max_pos; pos = title.find( '@', pos + 1 ) )
  {
    const size_t end_pos = std::min( title.find( '@', pos + 1 ), title.size() );
    const size_t value_pos = std::min( title.find_first_not_of( " \t\r\n", pos + 1 ), end_pos );
    const size_t value_length = read_leading_value( title.substr( value_pos, end_pos - value_pos ),
                                                    MakeDrfCalc::distanceInText, distance );

    // A zero needs no unit, but that of "0 deg" is not a distance; it is in "0 H=100 cm"
    static const std::regex other_unit( "\\s*[a-z]+(?![a-z]|\\s*=)", std::regex::icase );
    const size_t after_pos = value_pos + value_length;
    const bool is_other_value = value_length && (distance == 0.0) && isdigit( static_cast<unsigned char>(title[after_pos-1]) )
                                && std::regex_search( title.substr( after_pos, std::min( end_pos - after_pos, size_t(48) ) ), other_unit,
                                                      std::regex_constants::match_continuous );

    if( value_length && !is_other_value )
    {
      length = value_pos + value_length - pos;
      return true;
    }
  }//for( loop over the '@' of the title )

  return false;
}//find_title_distance(...)


/** The nuclides a text names, like the "Eu152" of "Eu152 at 1 m, on the bench", in the order they are in it.

 SandiaDecay takes the whole of a text to be the name of one nuclide, so in this one it would take "at" as astatine, and "m" as a
 metastable state.  So it is only given the numbers with letters next to them, one at a time.

 \param name_ends If given, set to where the last name of each nuclide ends.
 */
vector<const SandiaDecay::Nuclide *> nuclides_named_in( const string &text,
                                                        map<const SandiaDecay::Nuclide *,size_t> * const name_ends = nullptr )
{
  // E.g., "Eu152", "Ba-133", "Am_241", "cesium 137", or "137Cs"; with "Ho166m", "Ho 166 m", "99mTc", "166Hom", and "Hf178m2" being
  //  metastable states, but not "Eu152 1 m"
  static const string meta = "m(?:eta(?:st[a-z]*)?)?\\d?";
  static const string symbol_first = "[a-z]+([\\s\\-_]*)(\\d{1,3})";
  static const string name_start = "(?:meta(?:st[a-z]*)?[\\s\\-]+)?(?:", name_end = ")(?:[\\s\\-(]*" + meta + ")?(?![a-z0-9])";
  static const std::regex any_expr( name_start + symbol_first + "|\\d{1,3}[\\s\\-]*(?:(" + meta + ")[\\s\\-]*)?[a-z]+" + name_end,
                                    std::regex::icase );
  static const std::regex symbol_first_expr( name_start + symbol_first + name_end, std::regex::icase );

  const auto nuclide_at = [&text]( const size_t pos, const std::regex &expr, std::smatch &mtch ) -> const SandiaDecay::Nuclide * {
    const bool found = std::regex_search( begin(text) + pos, end(text), mtch, expr, std::regex_constants::match_continuous );
    return found ? MakeDrfCalc::nuclideWithName( mtch.str() ) : nullptr;
  };//nuclide_at lambda

  const auto is_alnum = [&text]( const size_t pos ) -> bool { return isalnum( static_cast<unsigned char>(text[pos]) ); };
  const char * const digits = "0123456789";

  // If the number from `begin_pos` to `end_pos` is the last one of a date or time, like the "24" of "2022-08-24", "25-Aug-24", or "10:24"
  const auto ends_date = [&text]( const size_t begin_pos, const size_t end_pos ) -> bool {
    static const std::regex date_expr( "\\d(?::|([\\-_/.])(?:\\d{1,2}|[a-z]{3,9})\\1)$", std::regex::icase );
    const size_t max_length = 12;
    const size_t length = std::min( begin_pos, max_length );
    return ((end_pos - begin_pos) <= 2) && std::regex_search( text.substr( begin_pos - length, length ), date_expr );
  };//ends_date lambda

  vector<const SandiaDecay::Nuclide *> answer;
  try
  {
    for( size_t pos = 0; pos < text.size(); )
    {
      // A name starts a word, or is after an underscore, as in "Cal_Eu152"
      std::smatch mtch;
      const SandiaDecay::Nuclide *nuc = nullptr;
      if( is_alnum(pos) && (!pos || !is_alnum(pos - 1)) )
        nuc = nuclide_at( pos, any_expr, mtch );

      if( mtch.empty() )
      {
        pos += 1;
        continue;
      }

      // If there is no such nuclide, the "m" may be of a distance, with another name after it, as in "1 m Co-60"; but the numbers of
      //  "1 m h 3 cm", "1 m at 211 V", and "1 m Fe 55 mm" are other values
      size_t end_pos = pos + mtch.length();
      if( !nuc && mtch[3].matched )
      {
        static const std::regex value_expr( "(?:[hH]|at|in)\\s+\\d|[A-Za-z]+\\s+\\d+(?:\\.\\d{1,3})?\\s*(?:[cCmM][mM]|ft|FT)(?![A-Za-z0-9])" );
        std::smatch next;
        const size_t distance_end = pos + mtch.position(3) + mtch.length(3);
        const size_t name_pos = text.find_first_not_of( " \t\r\n-", distance_end );
        if( nuclide_at( name_pos, symbol_first_expr, next )
           && !std::regex_search( begin(text) + name_pos, end(text), value_expr, std::regex_constants::match_continuous ) )
          end_pos = distance_end;
      }//if( there may be a distance )

      // The number may be of the letters after it, and not of the word before it, as in "with 60-Co", or "with 166m Ho"; but not if they
      //  are a unit, or the start of another value, as in "live 35 s", "LIVE 35 S", "room 14 C", or "run 3 H=100 cm"
      const size_t number_pos = text.find_first_of( digits, pos );
      if( !nuc && (number_pos > pos) && (number_pos < end_pos) && !is_alnum(number_pos - 1) )
      {
        std::smatch next;
        const size_t next_pos = text.find_first_not_of( " \t\r\n-", std::min( text.find_first_not_of( digits, number_pos ), text.size() ) );
        static const std::regex unit_expr( "(?:s|h|c|y|cm|in)(?![a-z0-9])", std::regex::icase );
        static const std::regex meta_expr( "\\d+m\\d?[\\s\\-]*[A-Z]" );
        const bool is_meta = std::regex_search( begin(text) + number_pos, end(text), meta_expr, std::regex_constants::match_continuous );
        if( (next_pos != string::npos)
           && (is_meta
               || (isupper( static_cast<unsigned char>(text[next_pos]) )
                   && ((text[next_pos-1] == '-')
                       || !std::regex_search( begin(text) + next_pos, end(text), unit_expr, std::regex_constants::match_continuous ))))
           && nuclide_at( number_pos, any_expr, next ) )
        {
          pos = number_pos;
          continue;
        }
      }//if( the number is not of the word before it )

      // The number may be of something else, and the letters have their own, as in "2022-08-25 Cs-137", or "2022-08-24 Na-22".  With a
      //  space between them, as in "24 Na 22", the first number is taken, unless it is the end of a date, or of a name like "A1_24"
      const size_t after_number = text.find_first_not_of( digits, pos );
      if( (after_number > pos) && !is_alnum(after_number) )
      {
        const size_t letters_pos = text.find_first_not_of( " \t\r\n-", after_number );
        std::smatch other, next;
        const SandiaDecay::Nuclide * const other_nuc = nuclide_at( letters_pos, symbol_first_expr, other );
        const bool is_closer = other_nuc && (other.str(1).find_first_of( " \t\r\n" ) == string::npos)
                               && !nuclide_at( letters_pos + other.position(2), any_expr, next );  //e.g., "57 Co-60 Co"
        const bool is_date = ends_date( pos, after_number );
        const bool after_underscore = (pos && (text[pos-1] == '_'));
        if( other_nuc && (!nuc || is_closer || is_date || after_underscore) )
        {
          nuc = other_nuc;
          end_pos = letters_pos + other.length();
        }else if( is_date && after_underscore )  //e.g., "2022_08_26 Al box, Cs137"
        {
          nuc = nullptr;
          end_pos = after_number;
        }
      }//if( a number that is not directly followed by letters )

      // A distance after the nuclide, like "at 200 cm", "in 125 mm", "h 3 cm", "250 cm", or "250-cm", is not astatine, indium, tritium,
      //  or curium; but "In 113 m" is taken to be the metastable state, and "In 111 in pig" is not 111 inches
      if( nuc && !answer.empty() )
      {
        const string before = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy( text.substr( pos, number_pos - pos ) ) );
        double distance = 0.0;
        size_t length = 0;
        const bool is_word = (before == "at") || (before == "in") || ((before == "h") && !isalpha( static_cast<unsigned char>(text[number_pos-1]) ));
        const bool after_word = is_word && isdigit( static_cast<unsigned char>(text[end_pos-1]) );
        if( before.empty() && (text.compare( end_pos - 3, 3, "-cm" ) == 0) )
          length = end_pos - number_pos;
        else if( after_word || (before.empty() && (text.compare( end_pos - 2, 2, "cm" ) == 0)) )
          length = read_leading_value( text.substr( number_pos ), MakeDrfCalc::distanceInText, distance );
        if( length && ((before == "at") || !SpecUtils::iends_with( text.substr( number_pos, length ), "in" )) )
        {
          nuc = nullptr;
          end_pos = number_pos + length;
        }
      }//if( nuc && !answer.empty() )

      if( nuc && (std::find( begin(answer), end(answer), nuc ) == end(answer)) )
        answer.push_back( nuc );
      if( nuc && name_ends )
        (*name_ends)[nuc] = end_pos;
      pos = end_pos;
    }//for( loop over text )
  }catch( std::exception & )
  {
    //The match gives up on some odd texts
  }

  return answer;
}//nuclides_named_in(...)


/** Where the last name of `nuclide` in a text ends, or zero if the text does not name it.  For a name with something else in it, like
 "Cs source 137" or "Cs (137)", which only the whole of a text gives, it is where the mass number ends.
 */
size_t nuclide_name_end( const string &text, const SandiaDecay::Nuclide * const nuclide )
{
  map<const SandiaDecay::Nuclide *,size_t> name_ends;
  const bool names_any = !nuclides_named_in( text, &name_ends ).empty();
  if( name_ends.count(nuclide) )
    return name_ends[nuclide];

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( names_any || !db || (db->nuclide( text ) != nuclide) )
    return 0;

  const std::regex mass_expr( "(?:^|\\D)0*" + std::to_string( nuclide->massNumber ) + "(?!\\d)(?:m\\d?(?![a-z0-9]))?", std::regex::icase );
  std::smatch mtch;
  return std::regex_search( text, mtch, mass_expr ) ? static_cast<size_t>( mtch.position() + mtch.length() ) : size_t(0);
}//nuclide_name_end(...)


/** If a text names a nuclide that may be a source besides `nuclide`.  Serial numbers, labels, and times can look like nuclides too, like
 those of "SN 123", "room B12", and "30 s".
 */
bool names_other_source( const string &text, const SandiaDecay::Nuclide * const nuclide )
{
  // The number of "in 60Co holder", or "in 60-Co holder", is not one of these, but the mass number of the nuclide after it; in
  //  "at 14 C" it is of a unit
  static const std::regex not_nuclide_expr( "(?:\\b|_)(?:SN[\\s\\-_]*\\d+"
                                              "|(?:sn|at|in)\\s+\\d+(?!-[A-Z]|\\s(?!(?:S|H|C|Y|CM|IN)(?![A-Za-z0-9]))[A-Z]))"
                                              "(?:\\s*[shy])?(?![A-Za-z0-9])"
                                            "|(\\d+)(?:\\s*|-)[shy](?![A-Za-z0-9])" );

  // If the number from `begin_pos` to `end_pos` is of a name before it, like that of "Co-60 s/n 12", "Co 60 h=10 cm", or "Co60s"
  const auto ends_name = [&text]( const size_t begin_pos, const size_t end_pos ) -> bool {
    const string before = text.substr( 0, begin_pos );
    const auto is_letter = [&before]( const size_t pos ) -> bool { return isalpha( static_cast<unsigned char>(before[pos]) ); };
    if( !before.empty() && is_letter(before.size() - 1) )
      return true;

    const size_t letters_end = before.find_last_not_of( " \t\r\n-_" ) + 1;  //zero if there is nothing else
    size_t name_pos = letters_end;
    while( name_pos && is_letter(name_pos - 1) )
      name_pos -= 1;

    return (name_pos < letters_end) && (!name_pos || !isdigit( static_cast<unsigned char>(before[name_pos-1]) ))
           && MakeDrfCalc::nuclideWithName( text.substr( name_pos, end_pos - name_pos ) );
  };//ends_name lambda

  string other_text = nuclide->symbol + ", ";
  size_t pos = 0;
  for( std::sregex_iterator iter( begin(text), end(text), not_nuclide_expr ), last; iter != last; ++iter )
  {
    const size_t match_pos = static_cast<size_t>( iter->position() );
    const size_t number_end = match_pos + static_cast<size_t>( iter->length(1) );
    const bool keep_number = (*iter)[1].matched && ends_name( match_pos, number_end );
    other_text += text.substr( pos, (keep_number ? number_end : match_pos) - pos ) + ",";
    pos = match_pos + static_cast<size_t>( iter->length() );
  }//for( loop over what looks like a nuclide )
  other_text += text.substr( pos );

  // What is stable, or gone within an hour, is not a source that is used to characterize a detector
  for( const SandiaDecay::Nuclide * const other : nuclides_named_in( other_text ) )
  {
    if( (other != nuclide) && !other->isStable() && (other->halfLife > 3600.0*SandiaDecay::second) )
      return true;
  }

  return false;
}//names_other_source(...)


/** The units, in lower case, that a number in a title may have, besides those of activity. */
const string sm_unit_pattern = "(?:[cmk]?m|(?:centi|milli)?met(?:er|re)s?|in(?:s|ch(?:s|es)?)?|f(?:oo|ee)?t|['\"%]"
                               "|(?:\xC2\xB0|deg(?:rees?)?)(?:\\s*[cf])?|[cf]"
                               "|s(?:ec(?:ond)?s?)?|min(?:ute)?s?|h(?:(?:ou)?rs?)?|d(?:ays?)?|w(?:(?:ee)?ks?)?|mo(?:nth)?s?|y(?:(?:ea)?rs?)?|[ap]m"
                               "|[km]?ev|[km]?g|cp[sm]|c(?:oun)?ts?)";


/** The units, in lower case, that a value before a dash may have, like in "5 uR/h-125,5 kBq". */
const string sm_value_unit_pattern = "(?:(?:[a-z]+/)?" + sm_unit_pattern + "|[km]?g/c?m\\^?[23]|[a-z]?(?:bq|ci)|[mu]r(?:em)?|[mnu]sv|lbs?|k?v(?:olts?)?)";


/** Those, and more units; there are others, so a word that is not one of these may still be a unit. */
const string sm_any_unit_pattern = "(?:" + sm_value_unit_pattern + "|(?:\xC2\xB5|\xCE\xBC)[a-z/]+|vdc|psi[ag]?|m?bar|torr|[hkm]?pa|[km]?hz|k?ohms?"
                                   "|[mu]?l|lit(?:er|re)s?|oz|ounces?|pounds?|grams?|yds?|yards?|um|[mnu]s|msec|[km]cps|kcts?|percent|[mnu]?gy|rem|rpm"
                                   "|chan(?:nel)?s|amps?|watts?)";


/** The names of the months, in lower case. */
const string sm_month_pattern = "(?:jan(?:uary)?|feb(?:ruary)?|mar(?:ch)?|apr(?:il)?|may|june?|july?|aug(?:ust)?|sept?(?:ember)?|oct(?:ober)?"
                                "|nov(?:ember)?|dec(?:ember)?)";


/** The end of a date, in lower case, after its first number, like the "-08-25" of "2022-08-25", or the "-okt-22" of "25-okt-22".  The month may be
 in any language, but is not a unit; and the number after it does not have three digits: "300_sec_12" and "2_disks_125" are not dates.
 */
const string sm_date_end_pattern = "(?:([\\-_/.])(?:\\d{1,2}\\1\\d{1,4}|(?!" + sm_any_unit_pattern + "(?![a-z]))[a-z]{3,9}\\1(?!\\d{3}(?!\\d))\\d{1,4}))";


/** If a text, in lower case, ends with a date or time, like "2022-08-25", "8/25/22 2:05", "20220825_1230", "25 aug 2022", "aug 25", or "12:30".
 A time like "1:10" may be a ratio, and one like "1230" any number, so these need a date before them.

 \param has_unit If there is a unit after the text.  Then only what can not be a value is a date or time: not the last number of "20220825_1200 s",
        "aug 25 cm", "25 aug 2000 v", or "08_25_300 s".
 */
bool ends_with_date( const string &text, const bool has_unit )
{
  static const string number_date = "(?:^|[^\\d\\-_/.])[\\-_/.]*\\d{1,4}" + sm_date_end_pattern + "|(?:^|\\D)(?:19|20)\\d\\d[01]\\d[0-3]\\d";
  static const string month_date = "(?:^|[^a-z])" + sm_month_pattern + "(?![a-z])[\\s\\-_/.,]*(?:[0-3]?\\d(?:st|nd|rd|th)?[\\s\\-_/.,]+)?"
                                     "(?:[0-3]?\\d|(?:19|20)\\d\\d)";
  static const string colon_time = "[\\s,\\-_t]+[0-2]?\\d:[0-5]\\d(?::[0-5]\\d(?:\\.\\d+)?)?";
  static const string only_time = "(?:^|[^\\d:])(?:[0-2]\\d:[0-5]\\d|\\d{1,2}:[0-5]\\d:[0-5]\\d(?:\\.\\d+)?)$";
  static const std::regex expr( "(?:" + number_date + "|" + month_date + ")"
                                "(?:" + colon_time + "|[\\-_t](?:[01]\\d|2[0-3])([\\-_.]?)[0-5]\\d(?:\\2[0-5]\\d)?)?$|" + only_time );
  static const std::regex not_value_expr( "(?:" + number_date + ")(?:" + colon_time + ")?$|" + only_time );
  static const std::regex not_year_expr( "(?:[a-z]|(?:^|[^\\d:])\\d+)[\\-_/.](?!(?:19|20)\\d\\d$)\\d{3,4}$" );
  return has_unit ? (std::regex_search( text, not_value_expr ) && !std::regex_search( text, not_year_expr )) : std::regex_search( text, expr );
}//ends_with_date(...)


/** If the number at `pos` of a text is a value of its own, and not the end of a number, range, product, or uncertainty, like in
 "1 500 uCi", "10 - 20 uCi", "3 x 10 uCi", "10+-1 uCi", or "10 err 1 uCi".  There may be another value, or a name, before it, like in
 "25 cm 10 uCi", "2022-08-25 10 uCi", or "run 12 10 uCi"; but "run 12 500 uCi" may be 12500.

 \param nuclide The one the text is about; its mass number is not a value, as in "Cs-137,10 uCi".
 */
bool is_separate_number( const string &text, const size_t pos, const SandiaDecay::Nuclide * const nuclide )
{
  const char * const digits = "0123456789";
  const size_t prev_end = (pos ? text.find_last_of( digits, pos - 1 ) : string::npos) + 1;  //zero if there is no number before it
  if( !prev_end )
    return true;

  static const std::regex joins_expr( "\\(?(?:[+\\-*~&/\\sxe]|\\.{2,}|\xE2\x80\xA6"  //ellipsis
                                      "|\xC2\xB1|\xC3\x97|\xE2\x80\x93|\xE2\x80\x94|\xE2\x88\x92"  //plus-minus, times, dashes, minus
                                      "|to|of|or|and|by|plus|minus)+" );
  const string between = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy( text.substr( prev_end, pos - prev_end ) ) );
  if( (between != "/") && std::regex_match( between, joins_expr ) )
    return false;

  // The number before it may be complete, like in "(3) 10 uCi" or "3: 10 uCi", have a unit, or be the end of a date or time
  if( !between.empty() && (string(")];:=|").find( between[0] ) != string::npos) )
    return true;

  static const std::regex unit_expr( sm_unit_pattern + "(?![a-z0-9])" );
  static const std::regex date_expr( "\\d(?::\\d\\d|" + sm_date_end_pattern + ")$" );
  const size_t max_length = 48;
  const size_t length = std::min( prev_end, max_length );
  const string before_text = text.substr( prev_end - length, length );
  const string before = SpecUtils::to_lower_ascii_copy( before_text );
  if( std::regex_search( between, unit_expr, std::regex_constants::match_continuous ) || std::regex_search( before, date_expr ) )
    return true;

  // A comma may be a decimal one, as in "25 cm 2,5 uCi" or "about 2,5 uCi", unless one of the numbers has a decimal point, or the one
  //  before it is of a label, a date, a size, or the nuclide, like in "run 12,10 uCi", "B12,10 uCi", "Aug 25,10 uCi", "NaI 3x3,10 uCi",
  //  or "Cs-137,10 uCi".  The words here need a number, while "source 2,5 uCi" may be a source of 2.5 uCi, as may "HPGe det 2,5 uCi", so
  //  a "det" only counts if there is no other word before it; and "2x2,5 uCi" may be two of 2.5 uCi.
  if( between == "," )
  {
    static const std::regex point_expr( "(?!\\d{3}\\.)\\d+\\.\\d" );
    static const std::regex id_expr( "(?:^|[^a-z0-9])(?:sn|s/n|serial|no|nr|num(?:ber)?|id|room|rm|bldg|building|lot|batch|item|file)(?![a-z])"
                                     "[\\s\\-_.:#=/]*[a-z0-9\\-_./:]*$" );
    static const std::regex label_expr( "(?:^|[^a-z0-9])(?:run|shelf|slot|pos(?:ition)?|step|trial)(?![a-z])[\\s\\-_.:#=/]*[a-z0-9\\-_./:]*$"
                                        "|(?:^|[^a-z0-9])" + sm_month_pattern + "\\.?\\s+\\d+$"
                                        "|(?:(?:^|[^a-z0-9])(?:([a-z]+)|#\\s*)|_)\\d+(?:[\\-_./:]\\d+)*$"
                                        "|(?:^|[^a-z\\s]|\\d[\\s\\-]*[a-z]{1,2})\\s*\\bdet(?:ector)?(?![a-z])[\\s\\-_.:#=/]*[a-z0-9\\-_./:]*$"
                                        "|(?:^|[^a-z0-9])(?:nai|csi|labr3?|cebr3?|lacl3?|bgo|czt|hpge|ge|det(?:ector)?|crystal|size)(?:\\([a-z:]+\\))?"
                                        "[\\s\\-_:=]*\\d+(?:\\.\\d+)?\\s*(?:x|\xC3\x97)\\s*\\d+$"
                                        "|(?:^|[^a-z0-9.,])\\d+(?:\\.\\d+)?(?:\\s*(?:x|\xC3\x97)\\s*\\d+(?:\\.\\d+)?){2}$"
                                        "|(?:^|[^\\d.])\\d+\\.(?!\\d{3}$)\\d+$" );
    std::smatch label;
    if( std::regex_search( begin(text) + pos, end(text), point_expr, std::regex_constants::match_continuous )
       || std::regex_search( before, id_expr ) )
      return true;

    const size_t name_end = nuclide_name_end( before_text, nuclide );

    // The word before the dash of "25 cm-125,5 kBq", "pos 25cm-125,5 kBq", "22 deg C-125,5 kBq", or "5 uR/h-125,5 kBq" is a unit, and not
    //  of a label or serial number; but there is no unit after a date, like in "2022-08-25 S-1234,10 uCi"
    static const std::regex value_expr( "\\d[\\s\\-]*" + sm_value_unit_pattern + "-\\d+$" );
    static const std::regex full_date_expr( "(?:^|[^\\d\\-_/.])[\\-_/.]*\\d{1,4}" + sm_date_end_pattern + "$" );
    if( std::regex_search( before, label, value_expr )
       && !std::regex_search( before.substr( 0, static_cast<size_t>(label.position()) + 1 ), full_date_expr ) )
      return (name_end == length);  //e.g., "run 12 H-3,5 uCi"

    const auto is_in_capitals = [&text]( const string &word ) -> bool {
      const auto is_lower = []( const char c ) -> bool { return (c >= 'a') && (c <= 'z'); };
      const auto is_upper = []( const char c ) -> bool { return (c >= 'A') && (c <= 'Z'); };
      return std::any_of( begin(word), end(word), is_upper ) && std::none_of( begin(word), end(word), is_lower )
             && std::any_of( begin(text), end(text), is_lower );
    };//is_in_capitals lambda

    // If the number that ends at `number_end` is the mass number of the nuclide, which may be before its letters, as in "137Cs"
    const auto is_mass_number = [&before,name_end,digits]( const size_t number_end ) -> bool {
      return (name_end >= number_end) && (before.find_first_of( digits, number_end ) >= name_end);
    };//is_mass_number lambda

    // If there is a unit after the number that ends at `number_end`, like in "1200s", "1500_V", or "1500 psi".  Any letters directly after
    //  it are taken to be one, but not what a date or time has, like in "Aug 25th" or "0930am"; and a single capital, other than "V", is
    //  more likely of a serial number, like in "1230_S-1234,10 uCi".
    const auto has_unit = [&before,&before_text,&is_in_capitals]( const size_t number_end ) -> bool {
      static const std::regex time_word_expr( "(?:st|nd|rd|th|[ap]m|z|utc|gmt|[cemp][ds]t|ces?t|hour|day|week|month|year)(?![a-z])" );
      static const std::regex unit_word_expr( sm_any_unit_pattern + "(?![a-z0-9])" );
      const size_t word_pos = before.find_first_not_of( " \t\r\n-_", number_end );
      if( (word_pos == string::npos)
         || std::regex_search( begin(before) + word_pos, end(before), time_word_expr, std::regex_constants::match_continuous ) )
        return false;

      const unsigned char first_char = static_cast<unsigned char>( before[word_pos] );
      if( (word_pos == number_end) && (isalpha( first_char ) || (first_char >= 0x80)) )
        return true;

      std::smatch unit;
      return std::regex_search( begin(before) + word_pos, end(before), unit, unit_word_expr, std::regex_constants::match_continuous )
             && ((unit.length() > 1) || (first_char == 'v') || !is_in_capitals( before_text.substr( word_pos, 1 ) ));
    };//has_unit lambda

    // If the number that ends at `number_end` is of a label, name, or date, or the mass number of the nuclide, and not of a value
    const auto is_name_number = [&before,&is_mass_number,&has_unit]( const size_t number_end ) -> bool {
      static const std::regex label_number_expr( "[a-z]\\d+$|(?:^|[^a-z0-9])(?:run|shelf|slot|pos(?:ition)?|step|trial|det(?:ector)?)(?![a-z])"
                                                 "[\\s\\-_.:#=/]*\\d+$" );
      const string to_number = before.substr( 0, number_end );
      return is_mass_number( number_end ) || ends_with_date( to_number, has_unit( number_end ) )
             || std::regex_search( to_number, id_expr ) || std::regex_search( to_number, label_number_expr );
    };//is_name_number lambda

    // If the word at `word_pos` is after a value and maybe more words, like in "25 cm away" or "3000 V bias"
    const auto is_after_value = [&before,&is_mass_number,&is_name_number,&has_unit,digits]( const size_t word_pos ) -> bool {
      const size_t number_end = before.substr( 0, word_pos ).find_last_of( digits ) + 1;  //zero if there is no number
      const size_t unit_pos = before.find_first_not_of( " \t\r\n,;:/_-#(", number_end );
      return number_end && (unit_pos < word_pos) && !is_mass_number( number_end )
             && ((std::regex_search( begin(before) + unit_pos, end(before), unit_expr, std::regex_constants::match_continuous )
                  && !ends_with_date( before.substr( 0, number_end ), has_unit( number_end ) ))  //the "pm" of "2:05 PM", or "in" of "2022-08-25 in holder"
                 || !is_name_number( number_end ));
    };//is_after_value lambda

    // Any other word between a number and a dash, or an underscore, is likely the unit of that number too, like in "60 Hz-125,5 kBq" or
    //  "25_cm_125,5 kBq"; unless the number is of a label, name, or date, like in "run 12 AB-1234,10 uCi".  Another word after the unit is
    //  likely what the value is of, like in "2 mm Pb-125,5 kBq" or "25_cm_away_125,5 kBq"; there a serial number has to be in capitals, in
    //  a text that is not, like in "25 cm AB-1234,10 uCi".
    static const std::regex word_expr( "([^\\d\\s,;:\\-_]+)[\\-_]+\\d+$" );
    static const std::regex label_word_expr( "run|shelf|slot|pos(?:ition)?|step|trial|det(?:ector)?|" + sm_month_pattern );
    if( std::regex_search( before, label, word_expr ) && !std::regex_match( label.str(1), label_word_expr ) )
    {
      const size_t word_pos = static_cast<size_t>( label.position() );
      const size_t number_end = before.substr( 0, word_pos ).find_last_not_of( " \t\r\n-_" ) + 1;  //if there is one directly before the word
      const bool is_unit = number_end && isdigit( static_cast<unsigned char>(before[number_end-1]) ) && !is_name_number( number_end );
      const string word = before_text.substr( word_pos, static_cast<size_t>(label.length(1)) );
      if( is_unit || (!is_in_capitals( word ) && is_after_value( word_pos )) )
        return (name_end == length);
    }//if( the number is after a word and a dash, or an underscore )

    if( std::regex_search( before, label, label_expr ) && !std::regex_match( label.str(1), joins_expr ) )
      return true;

    // The number of "AB-1234,10 uCi" is a serial number, while the one of "act-1,5 uCi" is not.  So the word has to be in capitals, in a
    //  text that is not, or, if it is not after a value, the number has to have at least three digits
    static const std::regex serial_expr( "((?:^|[\\s,;:/_\\-#(])[A-Za-z]+)-(\\d+)(?:[\\-_./:]\\d+)*$" );
    static const std::regex activity_word_expr( "[^a-z]?(?:act|activity|source|src|total|nominal|about|approx|ca|circa)|[^a-z_]?a", std::regex::icase );
    if( std::regex_search( before_text, label, serial_expr ) && !std::regex_match( label.str(1), activity_word_expr ) )
    {
      const size_t word_pos = before.find_first_not_of( " \t\r\n,;:/_-#(", static_cast<size_t>(label.position(1)) );
      if( is_in_capitals( label.str(1) ) || ((label.length(2) >= 3) && !is_after_value( word_pos )) )
        return true;
    }//if( the number is directly after a word and a dash )

    return (name_end == length);
  }//if( there is only a comma between the numbers )

  // Any other word may make the two one value, as in "10 err 0.5 uCi" or "10 bis 20 uCi"
  const auto in_word = []( const char c ) -> bool {
    return isalpha( static_cast<unsigned char>(c) ) || (static_cast<unsigned char>(c) >= 0x80);
  };
  if( std::any_of( begin(between), end(between), in_word ) )
    return false;

  // Or it may be of a name, but not of a unit, as in "25 cm 12 10 uCi"
  static const std::regex name_expr( "([a-z]+|#)[\\s\\-_#.:/\\d]*\\d$" );
  std::smatch mtch;
  if( !std::regex_search( before, mtch, name_expr ) || std::regex_match( mtch.str(1), joins_expr ) )
    return false;

  const size_t name_pos = static_cast<size_t>( mtch.position() ), name_end = name_pos + static_cast<size_t>( mtch.length(1) );
  const size_t before_name = name_pos ? before.find_last_not_of( " \t\r\n", name_pos - 1 ) : string::npos;
  const auto is_digit = [&before]( const size_t i ) -> bool { return isdigit( static_cast<unsigned char>(before[i]) ); };
  if( (before_name != string::npos) && is_digit( before_name ) && !is_digit( name_end ) && std::regex_match( mtch.str(1), unit_expr ) )
    return false;

  const size_t num_digits = std::min( text.find_first_not_of( digits, pos ), text.size() ) - pos;
  const size_t num_digits_before = length - (before.find_last_not_of( digits ) + 1);
  return !between.empty() || (num_digits != 3) || (num_digits_before > 3);
}//is_separate_number(...)


/** If the commas of a number like the "1,500" of "137Cs, 1,500 uCi" separate thousands for certain, and not a "1" from "500 uCi".

 The number before the comma may be of something else after a word, as in "run 1,500 uCi" or "HPGe det 3,500 uCi", or with a dash, as in
 "Cs137-1,500 uCi".  So there only may be the nuclide, a value with a unit, a comma, or a word like "about" before it; and it must not be a
 part of a range, like in "10 - 1,500 uCi".

 \param pos Where the number starts.
 \param number The text of the number, and its unit.
 */
bool commas_are_thousands( const string &text, const size_t pos, const string &number, const SandiaDecay::Nuclide * const nuclide )
{
  if( PhysicalUnits::removeThousandsCommas( number ).find_first_of( ",'_^" ) != string::npos )
    return false;

  static const std::regex before_expr( "(?:^|[,;|)\\]]|(?:^|\\s)-\\s)[\\s~+(\\[]*$"
                                       "|(?:\\d[\\s\\-]*" + sm_unit_pattern +
                                         "|(?:^|[^a-z])(?:about|approx(?:imately)?\\.?|around|ca\\.?|circa|nominal(?:ly)?|total|act(?:\\.|ivity)?|is|of))"
                                       "[\\s~+(\\[:=]+$" );
  const size_t max_length = 48, length = std::min( pos, max_length );
  const string before = text.substr( pos - length, length );
  const size_t name_size = before.find_last_not_of( " \t\r\n(" ) + 1;
  if( name_size && (name_size < length) && (nuclide_name_end( before.substr( 0, name_size ), nuclide ) == name_size) )
    return true;

  return std::regex_search( SpecUtils::to_lower_ascii_copy(before), before_expr ) && is_separate_number( text, pos, nuclide );
}//commas_are_thousands(...)


struct KeyedValue
{
  double value = 0.0;
  bool read = false;   ///< if false, there was no value after the key
  size_t begin = 0;    ///< where the key starts in the text
  size_t end = 0;      ///< the end of the value; or, if not read, of the text there is instead of it
};//struct KeyedValue


/** Finds the first "key=value" in the text whose value can be read, or else the first whose value can not; see #keyedValue.
 Gives up after ten values that can not be read, as trying to read them takes a while, and the text may be anything a file has in it.
 Returns nothing if the text does not have the key. */
std::optional<KeyedValue> find_keyed_value( const string &text, const vector<string> &keys,
                                            const std::function<double(const string &)> &convert,
                                            const string &separators )
{
  const char * const whitespace = " \t\r\n";
  const string lower_text = SpecUtils::to_lower_ascii_copy( text );
  std::optional<KeyedValue> unread;
  const size_t max_num_unread = 10;
  size_t num_unread = 0;

  for( const string &key : keys )
  {
    for( size_t begin = lower_text.find( key ); begin != string::npos; begin = lower_text.find( key, begin + 1 ) )
    {
      if( begin && (isalnum( static_cast<unsigned char>(text[begin-1]) ) || (text[begin-1] == '_')) )
        continue;

      const size_t separator_pos = text.find_first_not_of( whitespace, begin + key.size() );
      if( (separator_pos == string::npos) || (separators.find( text[separator_pos] ) == string::npos) )
        continue;

      const size_t value_pos = std::min( text.find_first_not_of( whitespace, separator_pos + 1 ), text.size() );

      KeyedValue answer;
      answer.begin = begin;
      const size_t length = read_leading_value( text.substr( value_pos ), convert, answer.value );
      answer.read = (length > 0);
      answer.end = answer.read ? (value_pos + length) : std::min( text.find( ',', value_pos ), text.size() );
      if( answer.read )
        return answer;
      if( !unread )
        unread = answer;

      num_unread += 1;
      if( num_unread >= max_num_unread )
        return unread;
    }//for( loop over places the key is in the text )
  }//for( const string &key : keys )

  return unread;
}//find_keyed_value(...)
}//namespace


double distanceFromSpectrumTitle( const std::string &title )
{
  double distance = 0.0;
  for( size_t pos = 0, length = 0; find_title_distance( title, pos, length, distance ); pos += length )
  {
    if( (distance > 0.0) && std::isfinite(distance) )
      return distance;
  }

  return -1.0;
}//distanceFromSpectrumTitle(...)


std::optional<double> keyedValue( const std::string &text, const std::vector<std::string> &keys,
                                  const std::function<double(const std::string &)> &convert,
                                  const std::string &separators )
{
  const std::optional<KeyedValue> answer = find_keyed_value( text, keys, convert, separators );
  return (answer && answer->read) ? std::optional<double>( answer->value ) : std::nullopt;
}//keyedValue(...)


double activityInText( const std::string &text )
{
  // What follows the number, if not directly after it
  static const std::regex spaced_expr( "\\s*\\+?\\s*[\\d.]+\\s*(?:[Ee][+\\-]?\\d+)?[\\s\\-]+(\\S.*)" );

  // Any prefix is allowed here, as stringToActivity(...) checks it.  Curie abbreviated as "C" or "Cu" has to have one of the usual
  //  prefixes, as, e.g., "GC" may be a lab.
  static const std::regex unit_expr( "[^\\s\\-]*[\\s\\-]*(?:bq|becquerel|ci|curie)s?\\s*", std::regex::icase );
  static const std::regex short_unit_expr( "(?:u|\xC2\xB5|\xCE\xBC|m|n)[Cc][Uu]?\\s*" );

  std::smatch mtch;
  if( std::regex_match( text, mtch, spaced_expr ) )
  {
    const string unit = mtch[1].str();
    if( !std::regex_match( unit, unit_expr ) && !std::regex_match( unit, short_unit_expr ) )
      throw runtime_error( "'" + unit + "' is not a unit of activity" );
  }//if( there is a space after the number )

  return PhysicalUnits::stringToActivity( text );
}//activityInText(...)


double distanceInText( const std::string &text )
{
  const double distance = PhysicalUnits::stringToDistance( text );

  // A number, or something in parentheses, which stringToDistance(...) ignores
  static const string number = "(?:[\\s\\d.+]|\\([^)]*\\))*(?:E[+\\-]?\\d+)?\\s*";
  static const std::regex expr( number + "(?:[a-z]*|'|\")\\s*"
                                "|" + number + "m(?:et(?:er|re)s?)?" + number + "cms?\\s*"
                                "|" + number + "(?:ft|feet|')" + number + "(?:in|ins|inch|inchs|inches|\")\\s*",
                                std::regex::icase );
  if( !std::regex_match( text, expr ) )
    throw runtime_error( "'" + text + "' is more than one length" );

  return distance;
}//distanceInText(...)


EffDataPoint effDataPoint( const PeakPoint &pt, const SampleInput &input )
{
  assert( pt.peak < input.peaks.size() );
  const SamplePeak &sample_peak = input.peaks.at( pt.peak );
  const shared_ptr<const PeakDef> &peak = sample_peak.peak;
  assert( peak );
  assert( (sample_peak.source >= 0) && (static_cast<size_t>(sample_peak.source) < input.sources.size()) );

  EffDataPoint point;
  point.energy = static_cast<float>( pt.energy );
  point.livetime = static_cast<float>( input.liveTime );
  point.peak_area = static_cast<float>( pt.peakArea );
  point.peak_area_uncertainty = static_cast<float>( pt.peakAreaUncert );
  if( peak->type() == PeakDef::GaussianDefined )
  {
    point.peak_fwhm = peak->fwhm();
    point.peak_fwhm_uncertainty = 2.35482*peak->uncertainty(PeakDef::CoefficientType::Sigma);
  }else
  {
    point.peak_fwhm = point.peak_fwhm_uncertainty = 0.0f;
  }
  point.source_count_rate = static_cast<float>( pt.sourceRate );
  point.source_count_rate_uncertainty = static_cast<float>( pt.sourceRate * pt.fracSourceUncert );
  point.distance = static_cast<float>( input.sources.at( static_cast<size_t>(sample_peak.source) ).distance );
  point.peak_color = peak->lineColor().isDefault() ? std::string() : peak->lineColor().cssText( true );
  point.background_peak_area = static_cast<float>( pt.bkgArea );
  point.background_peak_live_time = static_cast<float>( pt.bkgLiveTime );
  point.use_for_fwhm_fit = pt.useForFwhm;

  return point;
}//effDataPoint(...)


MeasuredSourceInfo measuredSourceInfo( const CalSource &cs, const string &sourceKey,
                                       const string &assayInfo )
{
  MeasuredSourceInfo info;
  info.sourceKey = sourceKey;
  info.nuclide = cs.nuclide ? cs.nuclide->symbol : string();
  info.activity = cs.activity;
  info.fracActivityUncert = static_cast<float>( cs.fracActivityUncert );
  if( cs.nuclide )
    info.age = cs.age;
  info.distance = static_cast<float>( cs.distance );
  info.distanceUncert = static_cast<float>( cs.distanceUncert );
  if( cs.shieldMaterial )
  {
    info.shieldMaterial = cs.shieldMaterial->name;
    info.shieldAtomicNumber = static_cast<float>( cs.shieldMaterial->massWeightedAtomicNumber() );
    info.shieldArealDensity = static_cast<float>( cs.shieldMaterial->density * cs.shieldThickness );
  }else
  {
    info.shieldAtomicNumber = static_cast<float>( cs.shieldAtomicNumber );
    info.shieldArealDensity = static_cast<float>( cs.shieldArealDensity );
  }

  info.assayInfo = assayInfo;

  return info;
}//measuredSourceInfo(...)


const SandiaDecay::Nuclide *nuclideWithName( const std::string &name )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  const SandiaDecay::Nuclide * const nuclide = db ? db->nuclide( name ) : nullptr;
  if( !db || nuclide )
    return nuclide;

  // Put the "m" with the mass number ("Ho166m")
  static const std::regex meta_expr( "\\s*(\\d{1,3})([a-z]{1,2})(m\\d?)\\s*", std::regex::icase );
  std::smatch mtch;
  return std::regex_match( name, mtch, meta_expr ) ? db->nuclide( mtch.str(2) + mtch.str(1) + mtch.str(3) ) : nullptr;
}//nuclideWithName(...)


string gadrasLikeSourceString( const SourceRemarkInput &source )
{
  string answer;
  if( source.nuclide )
  {
    //e.g. symbol == 'U235m2'
    const string &symbol = source.nuclide->symbol;
    const size_t numpos = symbol.find_first_of("0123456789");
    assert( numpos != string::npos );
    string numbers = symbol.substr(numpos);  //235m2
    string meta;
    const size_t metapos = numbers.find_first_not_of("0123456789");
    if( metapos != string::npos )
    {
      meta = numbers.substr(metapos);  //m2
      numbers = numbers.substr(0,metapos); //235
    }

    answer = numbers + symbol.substr(0,numpos) + meta;
  }//if( source.nuclide )

  if( !answer.empty() )
    answer += ",";

  answer += PhysicalUnits::printToBestActivityUnits( source.activity, 5, source.useCurie );

  if( source.hasShielding )
  {
    // GADRAS convention, and what Make Detector Response reads back: {atomic number, areal density in g/cm2}
    const double ad_g_cm2 = source.shieldArealDensity / (PhysicalUnits::gram / PhysicalUnits::cm2);
    answer += "{" + std::to_string(source.shieldAtomicNumber) + "," + std::to_string(ad_g_cm2) + "}";
  }//if( source.hasShielding )

  if( !source.ageText.empty() )
    answer += " Age=" + source.ageText;

  if( source.distance > 0.0 )
  {
    answer += " Distance=" + PhysicalUnits::printToBestLengthUnits( source.distance, 6 );
    if( source.distanceUncert > 0.0 )
      answer += " DistanceUncert=" + PhysicalUnits::printToBestLengthUnits( source.distanceUncert, 6 );
  }//if( source.distance > 0.0 )

  return answer;
}//gadrasLikeSourceString(...)


std::optional<SourceSpec> sourceFromGadrasLikeString( const std::string &text )
{
  // The " Key=value" parts that follow the source itself, each running to the next one.  A key
  //  starts a word, so "Distance=" is not found in "DistanceUncert=".
  const auto find_key = [&text]( const string &key, size_t from ) -> size_t {
    while( from < text.size() )
    {
      const size_t rel = SpecUtils::ifind_substr_ascii( text.substr(from), key.c_str() );
      if( rel == string::npos )
        break;
      const size_t pos = from + rel;
      if( (pos == 0) || isspace( static_cast<unsigned char>(text[pos-1]) ) )
        return pos;
      from = pos + 1;
    }
    return string::npos;
  };//find_key lambda

  const vector<string> keys{ "Age=", "Distance=", "DistanceUncert=" };
  size_t head_end = text.size();
  map<string,string> values;
  for( const string &key : keys )
  {
    const size_t pos = find_key( key, 0 );
    if( pos == string::npos )
      continue;

    const size_t value_start = pos + key.size();
    size_t value_end = text.size();
    for( const string &other : keys )
      value_end = std::min( value_end, find_key( other, value_start ) );

    values[key] = PhysicalUnits::removeThousandsCommas( SpecUtils::trim_copy( text.substr( value_start, value_end - value_start ) ) );
    head_end = std::min( head_end, pos );
  }//for( const string &key : keys )

  // What is left: e.g. "137Cs,10.0 uCi{26.000000,10.000000}"
  string head = SpecUtils::trim_copy( text.substr( 0, head_end ) );

  SourceSpec spec;
  const size_t open_pos = head.find( '{' );
  const size_t close_pos = (open_pos == string::npos) ? string::npos : head.find( '}', open_pos );
  if( close_pos != string::npos )
  {
    vector<float> an_ad;
    SpecUtils::split_to_floats( head.substr( open_pos + 1, close_pos - open_pos - 1 ), an_ad );
    if( (an_ad.size() >= 2) && (an_ad[0] >= 1.0f) && (an_ad[0] <= 100.0f) && (an_ad[1] > 0.0f) )
    {
      spec.shieldAtomicNumber = an_ad[0];
      spec.shieldArealDensity = an_ad[1] * PhysicalUnits::gram / PhysicalUnits::cm2;
    }
    head = SpecUtils::trim_copy( head.substr( 0, open_pos ) );
  }//if( shielding )

  const size_t comma_pos = head.find( ',' );
  if( comma_pos == string::npos )
    return std::nullopt;

  spec.nuclide = nuclideWithName( head.substr( 0, comma_pos ) );
  if( !spec.nuclide )
    return std::nullopt;

  try
  {
    spec.activity = PhysicalUnits::stringToActivity( PhysicalUnits::removeThousandsCommas( SpecUtils::trim_copy( head.substr( comma_pos + 1 ) ) ) );
  }catch( std::exception & )
  {
    return std::nullopt;
  }

  if( !(spec.activity > 0.0) )
    return std::nullopt;

  const auto value_of = [&values]( const char * const key ) -> string {
    const map<string,string>::const_iterator pos = values.find( key );
    return (pos == end(values)) ? string() : pos->second;
  };//value_of lambda

  try
  {
    if( !value_of("Age=").empty() )
      spec.ageAtReference = PhysicalUnits::stringToTimeDurationPossibleHalfLife( value_of("Age="),
                                                                                 spec.nuclide->halfLife );
  }catch( std::exception & )
  {
    spec.ageAtReference = -1.0;  //e.g., written with another language's time units
  }

  try
  {
    if( !value_of("Distance=").empty() )
      spec.distance = PhysicalUnits::stringToDistance( value_of("Distance=") );
    if( !value_of("DistanceUncert=").empty() )
      spec.distanceUncert = PhysicalUnits::stringToDistance( value_of("DistanceUncert=") );
  }catch( std::exception & )
  {
  }

  return spec;
}//sourceFromGadrasLikeString(...)


std::optional<TitleSource> sourceFromTitle( const std::string &orig_text, const SandiaDecay::Nuclide *nuclide,
                                            const bool isRemark )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db || !nuclide )
    return std::nullopt;

  // A title is whatever a file has in it, so only a reasonable amount of it is looked at
  string text = orig_text;
  SpecUtils::utf8_limit_str_size( text, 1024 );
  SpecUtils::trim( text );

  TitleSource answer;
  const auto add_unread = [&answer]( string part ){
    SpecUtils::trim( part );
    SpecUtils::utf8_limit_str_size( part, 48 );
    answer.unread.push_back( part );
  };//add_unread lambda

  // The shielding ("{26,10}"), distance, and age are taken out of the text, leaving what is around them
  const size_t open_pos = text.find( '{' );
  const size_t close_pos = (open_pos == string::npos) ? string::npos : text.find( '}', open_pos );
  if( close_pos != string::npos )
  {
    const string an_ad_text = SpecUtils::trim_copy( text.substr( open_pos + 1, close_pos - open_pos - 1 ) );
    vector<float> an_ad;
    SpecUtils::split_to_floats( an_ad_text, an_ad );
    if( (an_ad.size() >= 2) && (an_ad[0] >= 1.0f) && (an_ad[0] <= 100.0f)
       && (an_ad[1] >= 0.0f) && (an_ad[1] <= GammaInteractionCalc::sm_max_areal_density_g_cm2) )
    {
      answer.spec.shieldAtomicNumber = an_ad[0];
      answer.spec.shieldArealDensity = an_ad[1] * PhysicalUnits::gram / PhysicalUnits::cm2;
    }else if( !an_ad_text.empty() && ((an_ad.size() < 2) || (an_ad[1] != 0.0f)) )
    {
      add_unread( text.substr( open_pos, close_pos - open_pos + 1 ) );
    }

    text = SpecUtils::trim_copy( text.substr( 0, open_pos ) + " " + text.substr( close_pos + 1 ) );
  }//if( shielding )

  const auto to_distance = []( const string &value ) -> double {
    const double distance = distanceInText( value );
    if( !(distance > 0.0) )
      throw runtime_error( "Distance is not positive" );
    return distance;
  };//to_distance lambda

  if( const std::optional<KeyedValue> dist = find_keyed_value( text, {"distance", "dist"}, to_distance, "=" ) )
  {
    if( dist->read )
    {
      answer.spec.distance = dist->value;
      text = SpecUtils::trim_copy( text.substr( 0, dist->begin ) + " " + text.substr( dist->end ) );
    }else
    {
      add_unread( text.substr( dist->begin, dist->end - dist->begin ) );
    }
  }//if( the distance is given )

  const auto to_age = [nuclide]( const string &value ) -> double {
    const double age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( value, nuclide->halfLife );
    if( age < 0.0 )
      throw runtime_error( "Negative age" );
    return age;
  };//to_age lambda

  if( const std::optional<KeyedValue> age = find_keyed_value( text, {"age"}, to_age, "=" ) )
  {
    if( age->read )
      answer.spec.ageAtReference = age->value;
    else
      add_unread( text.substr( age->begin, age->end - age->begin ) );
    text = SpecUtils::trim_copy( text.substr( 0, age->begin ) + " " + text.substr( age->end ) );
  }//if( the age is given )

  // In a text in capital letters the units are too, so "CS137 250 CM" is not also of curium, nor "CS137 35 S" of sulfur; but
  //  "CS137 + 244 CM" is.
  const string first_part = text.substr( 0, text.find( ',' ) );
  const bool has_lower = std::any_of( begin(first_part), end(first_part), []( const char c ){ return (c >= 'a') && (c <= 'z'); } );
  static const std::regex capitals_expr( "[A-Z]{2}" );
  if( !has_lower && std::regex_search( first_part, capitals_expr ) )
  {
    static const std::regex unit_expr( "([+&/]\\s*)?\\b\\d+\\s+(CM|[SHY](?!\\s*-?\\d))(?![A-Za-z0-9])" );
    const string capitals = text;
    for( std::sregex_iterator iter( begin(capitals), end(capitals), unit_expr ), last; iter != last; ++iter )
    {
      if( !(*iter)[1].matched )
        text.replace( iter->position(2), iter->length(2), SpecUtils::to_lower_ascii_copy( iter->str(2) ) );
    }
  }//if( the text is in capital letters )

  // The nuclide is before a comma or "@", or is the start of a name like "133BA_<serial number>", or is somewhere in the text.
  //  The least text is tried first, as what is after these may name something else; unless it only has something that looks like a
  //  nuclide, like the serial number of "SN 123, 137Cs, 10 uCi".
  const size_t comma_pos = text.find( ',' );
  const size_t underscore_pos = text.find( '_' );
  vector<size_t> nuclide_ends{ comma_pos, underscore_pos, text.find( '@' ), string::npos };
  std::sort( begin(nuclide_ends), end(nuclide_ends) );
  vector<const SandiaDecay::Nuclide *> nuclides;
  string nuclide_text;
  bool found_source = false;
  for( size_t i = 0; !found_source && (i < nuclide_ends.size()); ++i )
  {
    nuclide_text = text.substr( 0, nuclide_ends[i] );
    nuclides = nuclides_named_in( nuclide_text );
    const SandiaDecay::Nuclide * const nuc = nuclides.empty() ? db->nuclide( nuclide_text ) : nullptr;  //e.g., "Cs source 137"
    if( nuc )
      nuclides.push_back( nuc );

    found_source = (std::find( begin(nuclides), end(nuclides), nuclide ) != end(nuclides))
                   || (!nuclides.empty() && names_other_source( nuclide_text, nuclide ));
  }//for( loop over where the nuclide may end )

  if( std::find( begin(nuclides), end(nuclides), nuclide ) == end(nuclides) )
    return std::nullopt;
  answer.spec.nuclide = nuclide;

  if( (nuclides.size() > 1) && names_other_source( nuclide_text, nuclide ) )
  {
    // For example "Cs137 and Co60 at 1 m, 10 uCi, Age=2 y": which of them the activity and shielding are of is not known
    answer.spec.shieldAtomicNumber = answer.spec.shieldArealDensity = 0.0;
    return answer;
  }//if( there may be several sources )

  if( underscore_pos != string::npos )
    answer.libraryName = text.substr( 0, text.find_first_of( " \t", underscore_pos ) );

  // If another source is between an underscore, or "@", and the comma, as in "Cs137_Co60, 10 uCi", which of them the activity is of is
  //  not known either; but there may still be a source with the name in a Source.lib file.
  string before_comma = text.substr( 0, comma_pos );
  const size_t at_pos = before_comma.find( '@' );
  if( at_pos != string::npos )
  {
    // What is after an "@" is mostly a distance, time, or temperature, so there "250 CM", "35S", "14-c", and "+14 C" are not nuclides;
    //  but the "244Cm" of "Cs137 @ 1 m with 244Cm" is, as are "244-Cm", and the "Co-60" of "Co-60 s/n 12"; while "H 3 cm" is a height.
    static const std::regex value_expr( "(?:[+&]|\\bw/|\\b(?:and|with)\\b)\\s*\\d+\\s*[a-z]+(?![a-z0-9])"
                                        "|(?:\\b|_|@\\s*\\+)(\\d+)(?:\\s*|-)(cm|in|[shycf])(?![a-z0-9])", std::regex::icase );
    const string after_at = before_comma.substr( at_pos );
    before_comma.resize( at_pos );
    size_t pos = 0;
    for( std::sregex_iterator iter( begin(after_at), end(after_at), value_expr ), last; iter != last; ++iter )
    {
      const std::smatch &value = *iter;
      before_comma += after_at.substr( pos, value.position() - pos );
      pos = value.position() + value.length();

      const string unit = value.str(2);
      const bool is_dash_nuclide = (value.str().find( '-' ) != string::npos)
                                   && std::any_of( begin(unit), end(unit), []( const char c ){ return (c >= 'A') && (c <= 'Z'); } );
      if( !value[1].matched || is_dash_nuclide
         || (!SpecUtils::iequals_ascii( unit, "cm" ) && names_other_source( before_comma + value.str(1), nuclide )) )
        before_comma += value.str();
      if( value[1].matched )  //the "166m" of "with 166m Ho" goes on
        before_comma += ",";
    }//for( loop over what looks like a value )
    before_comma += after_at.substr( pos );
  }//if( there is a distance )

  if( (comma_pos != string::npos)
     && ((nuclide_text.size() >= comma_pos) || !names_other_source( before_comma, nuclide )) )
  {
    //We have something like "133Ba,10uCi"
    //ToDo: There may be multiple nuclides specified, for example:
    //      "232U,10uC{26,10}+137Cs,3.2mC{13,5}" - should handle
    // A number with separators, whose end is not the activity: "1,500 uCi" is not "500 uCi", nor is "10^4 Bq" "4 Bq".  The digits on
    //  the two sides of a comma may also be two things, like in "run 12,10 uCi"; so, unless there is no text before them, they are
    //  only taken as one number if they are in groups of three, or start with "0,".
    static const string grouped_number = "(?:\\d{1,3}(?:[,'_]\\d{3})+|0[,_]\\d+|\\d+\\^\\d+)(?!\\d)";
    static const string after_number = "\\s*(?:[Ee][+\\-]?\\d+)?\\s*(?:\xC2\xB5|\xCE\xBC)?[a-zA-Z \\-]+";  //the letters may start with a micro symbol
    static const std::regex grouped_expr( grouped_number );
    static const std::regex activity_expr( "^[^\\dA-Za-z]*(\\d+(?:[,'_^]\\d+)+(?:\\.\\d*)?" + after_number + ")"
                                           "|[^\\d.,'_^](" + grouped_number + "(?:\\.\\d*)?" + after_number + ")"
                                           "|\\+?\\s*(?:\\d+(?:\\.\\d*)?|\\.\\d+)" + after_number );

    const auto is_digit_at = []( const string &str, const size_t pos ) -> bool {
      return (pos < str.size()) && (str[pos] >= '0') && (str[pos] <= '9');
    };//is_digit_at lambda

    // Where the name of the nuclide ends, if it is before the comma; else zero
    const bool nuclide_is_first = (nuclide_text.size() <= comma_pos);
    size_t name_end = nuclide_name_end( text.substr( 0, comma_pos ), nuclide );
    if( !name_end && nuclide_is_first )
      name_end = nuclide_name_end( nuclide_text, nuclide );
    if( !name_end && nuclide_is_first )
      name_end = comma_pos;

    // The comma may also be the one of the number, as in "137Cs (1,500 uCi)", "137Cs 25 cm 2,5 uCi", or "2,5 uCi 137Cs"; but not in
    //  "cesium 137,500 uCi" or "137CS_A12,100 uCi"
    size_t activity_pos = comma_pos + 1;
    const size_t digits_pos = text.substr( 0, comma_pos ).find_last_not_of( "0123456789" ) + 1;  //zero if there are only digits
    const bool ends_library_name = (underscore_pos < digits_pos) && isalpha( static_cast<unsigned char>(text[digits_pos-1]) );
    if( (digits_pos < comma_pos) && (name_end < comma_pos) && !ends_library_name && is_digit_at( text, comma_pos + 1 ) )
    {
      const bool is_grouped = nuclide_is_first && std::regex_search( begin(text) + digits_pos, end(text), grouped_expr, std::regex_constants::match_continuous );
      if( is_grouped || !is_separate_number( text.substr( name_end ), comma_pos + 1 - name_end, nuclide ) )
        activity_pos = text.find_first_not_of( '.', text.substr( 0, comma_pos ).find_last_not_of( "0123456789." ) + 1 );  //e.g., "1.250,5 uCi"
    }//if( the comma is between two digits, and not directly after the nuclide )
    const string activity_text = SpecUtils::trim_copy( text.substr( activity_pos ) );

    // The activity that a match of `activity_expr` is, or zero; and if the separators of its number, or what is before it (see
    //  #is_separate_number), keep it from being read.  If not `c_is_curie`, a "C" without a prefix is taken to be of a temperature.
    const auto activity_of_match = []( const std::smatch &mtch, const bool c_is_curie, const bool is_separate, bool &has_separators ) -> double {
      has_separators = false;

      // The "c" of "100uC" is curie, but that of "100 c/s" is counts
      if( SpecUtils::iends_with( mtch[0].str(), "c" ) && SpecUtils::istarts_with( mtch.suffix().str(), "/s" ) )
        return 0.0;

      const auto to_activity = [c_is_curie]( const string &value ) -> double {
        static const std::regex only_c_expr( "[+\\s\\d.]+cu?", std::regex::icase );
        const double activity = (!c_is_curie && std::regex_match( value, only_c_expr )) ? 0.0 : activityInText( value );
        if( !(activity > 0.0) )
          throw runtime_error( "Activity is not positive" );
        return activity;
      };//to_activity lambda

      const bool is_grouped = (mtch[1].matched || mtch[2].matched);
      string number_text = SpecUtils::trim_copy( is_grouped ? (mtch.str(1) + mtch.str(2)) : mtch.str() );
      if( is_grouped )
        SpecUtils::erase_any_character( number_text, ",'_^" );
      if( !is_separate )  //then it can also be zero, like the end of "1 000 uCi"
        number_text = "1" + number_text.substr( number_text.find_first_of( "0123456789." ) );

      double value = 0.0;
      if( !read_leading_value( number_text, to_activity, value ) )
        return 0.0;

      has_separators = (is_grouped || !is_separate);
      return value;
    };//activity_of_match lambda

    // Look for the activity in each part of the text, up to one that names another nuclide.
    string first_part, unread_part;
    bool is_unclear = false, has_other_activity = false;
    for( size_t begin_pos = 0; (begin_pos < activity_text.size()) && (answer.spec.activity <= 0.0); )
    {
      // Up to the next comma that is not within a number
      size_t end_pos = activity_text.find( ',', begin_pos );
      while( (end_pos != string::npos) && end_pos && is_digit_at( activity_text, end_pos - 1 ) && is_digit_at( activity_text, end_pos + 1 ) )
        end_pos = activity_text.find( ',', end_pos + 1 );
      end_pos = std::min( end_pos, activity_text.size() );

      const bool is_first = (begin_pos == 0);
      const string part = SpecUtils::trim_copy( activity_text.substr( begin_pos, end_pos - begin_pos ) );
      const string part_and_rest = activity_text.substr( begin_pos );
      const string before_part = (is_first && (name_end < activity_pos)) ? text.substr( name_end, activity_pos - name_end ) : string();
      begin_pos = end_pos + 1;
      if( is_first )
        first_part = part;

      // If there may be a source with this name in a Source.lib file, the text after it does not need to have the activity
      if( is_first && isRemark && (comma_pos < underscore_pos) && is_digit_at( part, part.find_first_not_of( "+ ." ) ) )
        unread_part = part;

      try
      {
        // Other numbers may be before that of the activity.  The next one is looked for from the last character of a match on, as
        //  `activity_expr` may need what is before the number.
        std::smatch mtch;
        double activity = 0.0;
        bool has_separators = false, after_other_source = false;
        for( size_t pos = 0; (activity <= 0.0) && !after_other_source
              && std::regex_search( begin(part) + pos, end(part), mtch, activity_expr,
                                    pos ? std::regex_constants::match_not_bol : std::regex_constants::match_default );
             pos += mtch.position() + mtch.length() - 1 )
        {
          const size_t number_pos = part.find_first_of( "0123456789.", pos + mtch.position() );
          const bool has_thousands = (mtch[1].matched || mtch[2].matched)
                                     && commas_are_thousands( before_part + part, before_part.size() + number_pos, mtch.str(1) + mtch.str(2), nuclide );
          activity = activity_of_match( mtch, false, has_thousands || is_separate_number( part, number_pos, nuclide ), has_separators );
          has_separators = (has_separators && !has_thousands);
          after_other_source = (activity > 0.0) && !has_separators && names_other_source( part.substr( 0, number_pos ), nuclide );
        }//for( loop over numbers with letters after them )

        if( has_separators )
        {
          unread_part = part;
          is_unclear = true;
          break;
        }

        answer.spec.activity = after_other_source ? 0.0 : activity;
        if( !after_other_source && ((activity > 0.0) || !names_other_source( part, nuclide )) )
          continue;

        // Which of the nuclides an activity after this is of, as in "137Cs, Co60, 5 uCi", is not known
        for( std::sregex_iterator iter( begin(part_and_rest), end(part_and_rest), activity_expr ), last; iter != last; ++iter )
        {
          if( activity_of_match( *iter, false, true, has_separators ) > 0.0 )
          {
            unread_part = part_and_rest.substr( 0, iter->position() + iter->length() );
            has_other_activity = true;
            break;
          }
        }//for( loop over numbers with letters after them )
        break;
      }catch( std::exception & )
      {
        //The match gives up on some odd texts; there is no activity in them
      }
    }//for( loop over the parts of the text )

    // GADRAS shortens curie to "C", as in "137Cs,1C{26,10}".  It may also be a temperature, so it is only used directly after the nuclide,
    //  and not if there is another activity, as in "137Cs, 22C, 10 uCi"; and after something else, as in "137Cs @ 25 cm, 22C", it is not
    //  known which it is.  Nor is it for "137Cs, 14C, 10 uCi", as "14C" is also a nuclide.
    if( (answer.spec.activity <= 0.0) && !is_unclear && nuclide_is_first )
    {
      try
      {
        std::smatch mtch;
        if( std::regex_search( first_part, mtch, activity_expr ) )
        {
          static const std::regex not_directly_expr( "(?:^|[\\s@=(])\\d|,.*[A-Za-z\\-]" );
          const size_t number_pos = first_part.find_first_of( "0123456789.", mtch.position() );
          const string before = text.substr( name_end, activity_pos - name_end ) + first_part.substr( 0, number_pos );
          const bool is_separate = !std::regex_search( before, not_directly_expr ) && is_separate_number( first_part, number_pos, nuclide );
          const string part_to_c = first_part.substr( 0, mtch.position() + mtch.length() );
          const bool is_other_source = has_other_activity && names_other_source( part_to_c, nuclide );
          const double activity = is_other_source ? 0.0 : activity_of_match( mtch, true, is_separate, is_unclear );
          if( is_unclear )
            unread_part = first_part;
          else
            answer.spec.activity = activity;
        }//if( there is a number with letters after it )
      }catch( std::exception & )
      {
        //The match gives up on some odd texts
      }
    }//if( there may only be an activity in "C" )

    if( (answer.spec.activity <= 0.0) && !unread_part.empty() )
    {
      add_unread( unread_part );
      answer.unreadActivity = answer.unread.back();
    }
  }//if( there may be an activity after a comma )

  return answer;
}//sourceFromTitle(...)


namespace
{
// The names of what a characterization file records of a source, as the characteristics of its
//  N42 item and of that item's state in a spectrum (see MakeDrfCalc::assembleCalFile).
const char * const sm_nuclide_char = "Nuclide";
const char * const sm_ref_date_char = "ActivityReferenceDate";
const char * const sm_uncert_stated_char = "ActivityUncertaintyStated";
const char * const sm_coverage_char = "ActivityUncertaintyCoverageFactor";
const char * const sm_age_char = "AgeAtActivityReference";
const char * const sm_shield_material_char = "ShieldingMaterial";
const char * const sm_shield_thickness_char = "ShieldingThickness";
const char * const sm_shield_an_char = "ShieldingAtomicNumber";
const char * const sm_shield_ad_char = "ShieldingArealDensity";

const char * const sm_dist_uncert_char = "DistanceUncertainty";
const char * const sm_act_at_meas_char = "ActivityAtMeasurementStart";
const char * const sm_air_atten_char = "AirAttenuationCorrected";
const char * const sm_not_fit_char = "PeaksNotFitTo";
const char * const sm_in_fit_char = "SpectrumInEfficiencyFit";

const char * const sm_activity_units = "Bq";
const char * const sm_detector_face_origin = "Front face of the detector, on its axis";


SpecMeas::N42Characteristic characteristic( const char * const name, const string &value,
                                            const char * const units, const char * const dataClass )
{
  SpecMeas::N42Characteristic c;
  c.name = name;
  c.value = value;
  c.units = units;
  c.dataClass = dataClass;
  return c;
}//characteristic(...)


/** What an item of a source with no note is described as. */
string default_item_description( const SandiaDecay::Nuclide * const nuclide )
{
  return nuclide ? (nuclide->symbol + " calibration source") : string("Calibration source");
}


/** The N42 item that records `spec`, but for its id - everything of the source that is the same
 wherever it is measured. */
SpecMeas::RadItemInfo item_for_source( const SourceSpec &spec )
{
  const auto num = []( const double value ){ return SpecMeas::exactDoubleString( value ); };

  // What the source is, in words: its note - a certificate or serial number, say - when it has one.
  //  (Free text is the item's description, which may be any text, rather than a characteristic,
  //  whose value the standard restricts.)
  SpecMeas::RadItemInfo item;
  item.description = SpecUtils::trim_copy( spec.note ).empty() ? default_item_description( spec.nuclide ) : spec.note;
  item.geometryDescription = "Treated as a point source on the detector axis.";
  item.quantity = spec.activity / PhysicalUnits::becquerel;
  if( (spec.activityUncert > 0.0) && (spec.coverageFactor > 0.0) )
  {
    // The standard's uncertainty is one sigma, and absolute
    const double stated = spec.activityUncertIsFraction ? (spec.activityUncert * spec.activity) : spec.activityUncert;
    item.quantityUncert = (stated / spec.coverageFactor) / PhysicalUnits::becquerel;
  }
  item.quantityUnits = sm_activity_units;

  vector<SpecMeas::N42Characteristic> &c = item.characteristics;
  if( spec.nuclide )
    c.push_back( characteristic( sm_nuclide_char, spec.nuclide->symbol, "unit-less", "string" ) );

  if( spec.referenceTime )
  {
    const string when = SpecUtils::to_extended_iso_string( *spec.referenceTime );
    if( spec.referenceHasTimeOfDay )
      c.push_back( characteristic( sm_ref_date_char, when, "unit-less", "dateTime" ) );
    else
      c.push_back( characteristic( sm_ref_date_char, when.substr( 0, 10 ), "unit-less", "date" ) );
  }//if( spec.referenceTime )

  if( spec.activityUncert > 0.0 )
  {
    if( spec.activityUncertIsFraction )
      c.push_back( characteristic( sm_uncert_stated_char, num( 100.0*spec.activityUncert ), "%", "double" ) );
    else
      c.push_back( characteristic( sm_uncert_stated_char, num( spec.activityUncert / PhysicalUnits::becquerel ),
                                   sm_activity_units, "double" ) );
    if( spec.coverageFactor != 1.0 )  //read back as 1 when absent
      c.push_back( characteristic( sm_coverage_char, num( spec.coverageFactor ), "unit-less", "double" ) );
  }//if( spec.activityUncert > 0.0 )

  if( spec.ageAtReference >= 0.0 )
    c.push_back( characteristic( sm_age_char, num( spec.ageAtReference / PhysicalUnits::second ), "s", "double" ) );

  if( !spec.shieldMaterial.empty() )
  {
    c.push_back( characteristic( sm_shield_material_char, spec.shieldMaterial, "unit-less", "string" ) );
    c.push_back( characteristic( sm_shield_thickness_char, num( spec.shieldThickness / PhysicalUnits::cm ), "cm", "double" ) );
    item.geometryDescription += "  Shielded by " + PhysicalUnits::printToBestLengthUnitsCompact( spec.shieldThickness, 5 )
                                + " of " + spec.shieldMaterial + ".";
  }else if( (spec.shieldAtomicNumber >= 1.0) && (spec.shieldArealDensity > 0.0) )
  {
    const double ad = spec.shieldArealDensity / (PhysicalUnits::gram / PhysicalUnits::cm2);
    c.push_back( characteristic( sm_shield_an_char, num( spec.shieldAtomicNumber ), "unit-less", "double" ) );
    c.push_back( characteristic( sm_shield_ad_char, num( ad ), "g/cm2", "double" ) );
    item.geometryDescription += "  Shielded by " + SpecUtils::printCompact( ad, 5 )
                                + " g/cm2 of atomic number " + SpecUtils::printCompact( spec.shieldAtomicNumber, 4 ) + ".";
  }//if( a material ) / else if( generic shielding )

  return item;
}//item_for_source(...)


bool characteristic_value( const std::string * const text, double &value )
{
  return text && SpecMeas::parseExactDouble( *text, value );
}


/** The source an item and its state in a spectrum record (see #item_for_source); false if the item
 is not a source this can read - with why, when it looks like it was meant as one. */
bool source_from_item( const SpecMeas::RadItemInfo &item, const SpecMeas::RadItemState &state,
                       CalFileSource &source, string &problem )
{
  problem.clear();
  if( (item.quantityUnits != sm_activity_units) || !(item.quantity > 0.0) )
    return false;

  SourceSpec &spec = source.spec;
  spec = SourceSpec();
  source.peaksNotFitTo.clear();

  if( const string * const nuc = item.characteristic( sm_nuclide_char ) )
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    spec.nuclide = db ? db->nuclide( *nuc ) : nullptr;
    if( !spec.nuclide )
    {
      problem = "The source nuclide '" + (*nuc) + "' is not one known.";
      return false;
    }
  }//if( it has a nuclide )

  spec.activity = item.quantity * PhysicalUnits::becquerel;

  double value = 0.0;
  if( characteristic_value( item.characteristic( sm_uncert_stated_char ), value ) && (value > 0.0) )
  {
    string units;
    for( const SpecMeas::N42Characteristic &c : item.characteristics )
      units = (c.name == sm_uncert_stated_char) ? c.units : units;

    spec.activityUncertIsFraction = (units == "%");
    spec.activityUncert = spec.activityUncertIsFraction ? (0.01*value) : (value * PhysicalUnits::becquerel);

    double k = 1.0;
    if( characteristic_value( item.characteristic( sm_coverage_char ), k ) && (k > 0.0) )
      spec.coverageFactor = k;
  }else if( item.quantityUncert > 0.0 )
  {
    // An item someone else wrote: the standard's 1-sigma uncertainty is all there is
    spec.activityUncert = item.quantityUncert * PhysicalUnits::becquerel;
  }

  if( const string * const when = item.characteristic( sm_ref_date_char ) )
  {
    const SpecUtils::time_point_t t = SpecUtils::time_from_string( when->c_str() );
    if( SpecUtils::is_special( t ) )
    {
      problem = "The activity reference date '" + (*when) + "' could not be read.";
      return false;
    }
    spec.referenceTime = t;
    spec.referenceHasTimeOfDay = (when->find( 'T' ) != string::npos);
  }//if( a reference date )

  if( characteristic_value( item.characteristic( sm_age_char ), value ) && (value >= 0.0) )
    spec.ageAtReference = value * PhysicalUnits::second;

  if( const string * const material = item.characteristic( sm_shield_material_char ) )
  {
    spec.shieldMaterial = *material;
    if( characteristic_value( item.characteristic( sm_shield_thickness_char ), value ) )
      spec.shieldThickness = value * PhysicalUnits::cm;
  }else if( characteristic_value( item.characteristic( sm_shield_an_char ), value ) )
  {
    spec.shieldAtomicNumber = value;
    if( characteristic_value( item.characteristic( sm_shield_ad_char ), value ) )
      spec.shieldArealDensity = value * PhysicalUnits::gram / PhysicalUnits::cm2;
  }

  if( item.description != default_item_description( spec.nuclide ) )
    spec.note = item.description;

  spec.distance = (state.distance > 0.0) ? state.distance : -1.0;
  if( characteristic_value( state.characteristic( sm_dist_uncert_char ), value ) && (value > 0.0) )
    spec.distanceUncert = value * PhysicalUnits::m;

  if( const string * const energies = state.characteristic( sm_not_fit_char ) )
  {
    vector<float> vals;
    SpecUtils::split_to_floats( *energies, vals );
    source.peaksNotFitTo.assign( begin(vals), end(vals) );
  }

  return true;
}//source_from_item(...)


/** The spectra of a characterization file, without their peaks or the DRF: `measurements` gets each
 spectrum added, with the sample it is of.  With `renumber`, the spectra are given sample numbers
 1, 2, ... in the order given, rather than keeping their own. */
shared_ptr<SpecMeas> cal_file_spectra( const CalFileInput &input, const bool renumber,
                      vector<pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *>> &meas_to_sample )
{
  const shared_ptr<SpecMeas> answer = make_shared<SpecMeas>();
  meas_to_sample.clear();

  for( const CalFileSample &sample : input.samples )
  {
    if( !sample.spectrum )
      continue;

    // The file's own copy: it is given a title, remarks, and maybe a sample number
    const shared_ptr<SpecUtils::Measurement> m = make_shared<SpecUtils::Measurement>( *sample.spectrum );
    if( renumber )
      m->set_sample_number( static_cast<int>( meas_to_sample.size() ) + 1 );

    answer->add_measurement( m, false );

    const SpecUtils::SourceType srctype = sample.isBackground ? SpecUtils::SourceType::Background
                                                               : SpecUtils::SourceType::Foreground;
    answer->set_source_type( srctype, m );

    meas_to_sample.emplace_back( m, &sample );

    //These next values will just end up with whatever the last measurement
    //  used had; usually all files used will have the same info.
    answer->set_manufacturer( sample.manufacturer );
    answer->set_detector_type( sample.detectorType );
    answer->set_instrument_id( sample.instrumentId );
    answer->set_instrument_type( sample.instrumentType );
    answer->set_instrument_model( sample.instrumentModel );

    vector<string> newremarks = sample.sourceRemarks;
    for( const string &remark : m->remarks() )
    {
      if( !SpecUtils::icontains(remark, "Source:") )
        newremarks.push_back( remark );
    }//for( const string &remark : m->remarks() )

    answer->set_remarks( newremarks, m );

    //If we have a distance, put it in the title
    const double distance = input.fixedGeometry ? -1.0 : sample.titleDistance;
    if( distance > 0.0 )
    {
      string title = m->title();
      size_t distpos = 0, distlen = 0;
      double prev_distance = 0.0;
      if( find_title_distance( title, distpos, distlen, prev_distance ) )
      {
        title = SpecUtils::trim_copy( title.substr(0,distpos) )
                + " @ " + PhysicalUnits::printToBestLengthUnits(distance)
                + " " + SpecUtils::trim_copy( title.substr(distpos + distlen) );
        //the last space we added is sometimes a waste, and results in something like 'U232 @ 33.33 cm , H=100 cm'
      }else if( title.find('@') == string::npos )
      {
        //maybe the regex isnt complete; we'll just skip distance if there is a '@' symbol
        //  anywhere in the title

        title = SpecUtils::trim_copy(title)
                + " @ " + PhysicalUnits::printToBestLengthUnits(distance);
      }

      SpecUtils::trim( title );
      answer->set_title( title, m );
    }else if( input.fixedGeometry )
    {
      string title = SpecUtils::trim_copy(m->title());
      if( !SpecUtils::icontains(title, "Fixed") )
        title += " Fixed Geometry";
      answer->set_title( title, m );
    }//if( distance > 0.0 ) / else if( input.fixedGeometry )
  }//for( const CalFileSample &sample : input.samples )

  answer->cleanup_after_load( 0x0 /*SpecUtils::SpecFile::CleanupAfterLoadFlags::DontChangeOrReorderSamples*/ );

  return answer;
}//cal_file_spectra(...)
}//namespace


shared_ptr<SpecMeas> assembleCalFile( const CalFileInput &input )
{
  vector<pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *>> meas_to_sample;
  shared_ptr<SpecMeas> answer = cal_file_spectra( input, false, meas_to_sample );

  // Peaks are kept by sample number, so two spectra left sharing one (e.g., from files with no start
  //  times) would leave one of them without its peaks; number them ourselves then.
  set<int> sample_numbers;
  for( const pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *> &meas_sample : meas_to_sample )
    sample_numbers.insert( meas_sample.first->sample_number() );
  if( sample_numbers.size() != meas_to_sample.size() )
    answer = cal_file_spectra( input, true, meas_to_sample );

  for( const pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *> &meas_sample : meas_to_sample )
  {
    set<int> samples;
    samples.insert( meas_sample.first->sample_number() );

    deque<shared_ptr<const PeakDef>> newpeakdeque;
    for( const pair<shared_ptr<const PeakDef>,bool> &peak_use : meas_sample.second->peaks )
    {
      assert( peak_use.first );
      const shared_ptr<PeakDef> newpeak = make_shared<PeakDef>( *peak_use.first );
      newpeak->setUseForDrfIntrinsicEffFit( peak_use.second );
      newpeakdeque.push_back( newpeak );
    }//for( loop over the sample's peaks )

    answer->setPeaks( newpeakdeque, samples );
  }//for( loop over the spectra added )

  // The sources, as measured items: an item per source, and its state in each spectrum it is in
  vector<SpecMeas::RadItemInfo> items;
  map<int,vector<SpecMeas::RadItemState>> states;
  for( const pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *> &meas_sample : meas_to_sample )
  {
    const CalFileSample &sample = *meas_sample.second;

    // The sample number its background was given
    int background_sample = -1;
    bool has_background = false;
    if( (sample.background >= 0) && (static_cast<size_t>(sample.background) < input.samples.size()) )
    {
      for( const pair<shared_ptr<SpecUtils::Measurement>,const CalFileSample *> &other : meas_to_sample )
      {
        if( other.second == &(input.samples[sample.background]) )
        {
          has_background = true;
          background_sample = other.first->sample_number();
        }
      }
    }//if( the sample has a background )

    for( const CalFileSource &source : sample.sources )
    {
      const SourceSpec &spec = source.spec;
      SpecMeas::RadItemInfo item = item_for_source( spec );

      // A source measured in several spectra is one item
      const vector<SpecMeas::RadItemInfo>::const_iterator pos = std::find_if( begin(items), end(items),
        [&item]( SpecMeas::RadItemInfo other ){
          other.id = item.id;
          return other == item;
        } );

      if( pos == end(items) )
      {
        item.id = "Source" + std::to_string( items.size() + 1 )
                  + (spec.nuclide ? ("_" + spec.nuclide->symbol) : string());
        items.push_back( item );
      }else
      {
        item.id = pos->id;
      }

      SpecMeas::RadItemState state;
      state.itemId = item.id;
      vector<SpecMeas::N42Characteristic> &c = state.characteristics;
      if( !input.fixedGeometry && (spec.distance > 0.0) )
      {
        state.distance = spec.distance;
        state.originDescription = sm_detector_face_origin;
        if( spec.distanceUncert > 0.0 )
          c.push_back( characteristic( sm_dist_uncert_char,
                         SpecMeas::exactDoubleString( spec.distanceUncert / PhysicalUnits::m ), "m", "double" ) );
      }//if( the source has a distance )

      if( source.activityAtMeasurement > 0.0 )
        c.push_back( characteristic( sm_act_at_meas_char,
                       SpecMeas::exactDoubleString( source.activityAtMeasurement / PhysicalUnits::becquerel ),
                       sm_activity_units, "double" ) );

      if( !input.fixedGeometry && !input.airAttenuation )  //read back as corrected when absent
        c.push_back( characteristic( sm_air_atten_char, "false", "unit-less", "boolean" ) );

      if( has_background )
        state.backgroundSample = background_sample;

      if( !sample.inFit )
        c.push_back( characteristic( sm_in_fit_char, "false", "unit-less", "boolean" ) );

      if( !source.peaksNotFitTo.empty() )
      {
        // Separated by commas, not spaces: the standard does not allow a characteristic's value
        //  punctuation (a decimal point) in more than one of its words.
        string energies;
        for( const double energy : source.peaksNotFitTo )
          energies += (energies.empty() ? "" : ",") + SpecUtils::printCompact( energy, 8 );
        c.push_back( characteristic( sm_not_fit_char, energies, "keV", "string" ) );
      }

      states[meas_sample.first->sample_number()].push_back( std::move(state) );
    }//for( const CalFileSource &source : sample.sources )
  }//for( loop over the spectra added )

  answer->setRadItems( std::move(items), std::move(states) );

  // The DRF itself - equation, covariance, measured points with their sources, geometry and
  //  response - so the N42 file is the complete record of the characterization.
  if( input.drf )
    answer->setDetector( input.drf );

  if( answer->measurements().empty() )
    return nullptr;

  return answer;
}//assembleCalFile(...)


vector<CalFileSource> calFileSources( const SpecMeas &file, const set<int> &samples )
{
  vector<CalFileSource> answer;
  for( const int sample : samples )
  {
    for( const SpecMeas::RadItemState &state : file.radItemStates( sample ) )
    {
      const SpecMeas::RadItemInfo * const item = file.radItem( state.itemId );
      CalFileSource source;
      string problem;
      if( item && source_from_item( *item, state, source, problem ) )
        answer.push_back( std::move(source) );
    }//for( loop over the sample's item states )
  }//for( const int sample : samples )

  return answer;
}//calFileSources(...)


CalFileContents parseCalFile( const SpecMeas &file )
{
  CalFileContents answer;
  answer.drf = file.detectorFromFile();
  answer.manufacturer = file.manufacturer();
  answer.instrumentId = file.instrument_id();
  answer.instrumentType = file.instrument_type();
  answer.instrumentModel = file.instrument_model();
  answer.detectorType = file.detector_type();

  const vector<string> &detectors = file.detector_names();
  map<int,size_t> sample_to_index;
  vector<int> background_samples;  //parallel to answer.samples; negative for none recorded

  for( const int sample_number : file.sample_numbers() )
  {
    CalFileContents::Sample sample;
    sample.sampleNumber = sample_number;

    vector<shared_ptr<const SpecUtils::Measurement>> spectra;
    for( const shared_ptr<const SpecUtils::Measurement> &m : file.sample_measurements( sample_number ) )
    {
      if( m && (m->num_gamma_channels() > 5) )
        spectra.push_back( m );
    }

    if( spectra.empty() )
      continue;

    sample.spectrum = (spectra.size() == 1) ? spectra.front()
                                            : file.sum_measurements( {sample_number}, detectors, nullptr );
    if( !sample.spectrum )
      continue;

    sample.isBackground = std::all_of( begin(spectra), end(spectra),
      []( const shared_ptr<const SpecUtils::Measurement> &m ){
        return m->source_type() == SpecUtils::SourceType::Background;
      } );

    const shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = file.peaks( {sample_number} );
    if( peaks )
      sample.peaks.assign( begin(*peaks), end(*peaks) );

    int background_sample = -1;
    for( const SpecMeas::RadItemState &state : file.radItemStates( sample_number ) )
    {
      const SpecMeas::RadItemInfo * const item = file.radItem( state.itemId );
      CalFileSource source;
      string problem;
      if( item && source_from_item( *item, state, source, problem ) )
      {
        sample.sources.push_back( std::move(source) );
        answer.sourcesFromItems = true;

        if( const string * const air = state.characteristic( sm_air_atten_char ) )
          answer.airAttenuation = SpecUtils::iequals_ascii( *air, "true" ) || ((*air) == "1");

        if( state.backgroundSample >= 0 )
          background_sample = state.backgroundSample;

        if( const string * const in_fit = state.characteristic( sm_in_fit_char ) )
          sample.inFit = !(SpecUtils::iequals_ascii( *in_fit, "false" ) || ((*in_fit) == "0"));
      }else if( !problem.empty() )
      {
        answer.warnings.push_back( "Sample " + std::to_string(sample_number) + ": " + problem );
      }
    }//for( loop over the sample's item states )

    sample_to_index[sample_number] = answer.samples.size();
    background_samples.push_back( background_sample );
    answer.samples.push_back( std::move(sample) );
  }//for( const int sample_number : file.sample_numbers() )

  for( size_t i = 0; i < answer.samples.size(); ++i )
  {
    if( background_samples[i] < 0 )
      continue;

    const map<int,size_t>::const_iterator pos = sample_to_index.find( background_samples[i] );
    if( (pos != end(sample_to_index)) && answer.samples[pos->second].isBackground )
      answer.samples[i].background = static_cast<int>( pos->second );
    else
      answer.warnings.push_back( "Sample " + std::to_string(answer.samples[i].sampleNumber)
                                 + " says its background is sample " + std::to_string(background_samples[i])
                                 + ", which is not a background spectrum of the file." );
  }//for( loop over the samples, to find their backgrounds )

  if( answer.sourcesFromItems )
    return answer;

  // A file of before the sources were recorded as items: what its "Source: ..." remarks, and the
  //  distance in a spectrum's title, say.
  for( CalFileContents::Sample &sample : answer.samples )
  {
    if( sample.isBackground )
      continue;

    const double title_distance = distanceFromSpectrumTitle( sample.spectrum->title() );
    for( const string &remark : sample.spectrum->remarks() )
    {
      if( !SpecUtils::istarts_with( remark, "Source:" ) )
        continue;

      std::optional<SourceSpec> spec = sourceFromGadrasLikeString( SpecUtils::trim_copy( remark.substr(7) ) );
      if( !spec )
      {
        answer.warnings.push_back( "Sample " + std::to_string(sample.sampleNumber) + ": the remark '"
                                   + remark + "' could not be read as a source." );
        continue;
      }

      if( !(spec->distance > 0.0) )
        spec->distance = title_distance;

      CalFileSource source;
      source.spec = std::move( *spec );
      sample.sources.push_back( std::move(source) );
    }//for( loop over the spectrum's remarks )
  }//for( loop over the samples )

  return answer;
}//parseCalFile(...)


void writeCsvSummary( std::ostream &out, const CsvSummaryInput &input )
{
  const char * const endline = "\r\n";

  //ToDo: implement proper reading in of escaped fields, including new lines in
  //      DrfSelect, then get rid of the below.
  string drfname = input.name, drfdescription = input.description;
  SpecUtils::ireplace_all( drfname, "\r", " ");
  SpecUtils::ireplace_all( drfname, "\n", " ");
  SpecUtils::ireplace_all( drfdescription, "\r", " ");
  SpecUtils::ireplace_all( drfdescription, "\n", " ");

  const double efficiencyMultiple = input.efficiencyMultiple;
  const double effChi2 = input.fit.eff.chi2;
  const double fwhmChi2 = input.fit.fwhm.chi2;
  const vector<float> &fwhmCoefs = input.fit.fwhm.coefs;
  const vector<float> &fwhmCoefUncert = input.fit.fwhm.uncerts;
  // This CSV has no field for an efficiency multiple, so the equation is written for the whole
  //  detector - the multiple folded into the constant term - for the file to read back correctly.
  vector<float> effEqnCoefs = input.fit.eff.coefs;
  if( !effEqnCoefs.empty() && (efficiencyMultiple != 1.0) )
    effEqnCoefs[0] += static_cast<float>( std::log( efficiencyMultiple ) );
  const vector<float> &effEqnCoefsUncerts = input.fit.eff.uncerts;
  const vector<double> effEqnCov  //of the coefficients that are written
     = DetectorEfficiencyUncert::coefCovarianceInUnits( input.fit.eff.covRowMajor, input.fit.eff.covEnergy, 1.0 );

  const vector<EffDataPoint> &data = input.dataPoints;

  const int effDof = input.fit.eff.dof;
  const int numFwhmPoints = static_cast<int>( std::count_if( begin(data), end(data),
                                      []( const EffDataPoint &d ){ return d.use_for_fwhm_fit; } ) );
  const int fwhmDof = numFwhmPoints - static_cast<int>(fwhmCoefs.size());

  const bool effInMeV = input.fit.effInMeV;
  const DetectorPeakResponse::ResolutionFnctForm resFcnForm = input.fit.fwhmForm;
  const DetectorPeakResponse::EffGeometryType geom_type = input.fit.geometryType;

  const double diam = input.diameter;
  const double setback = input.setback;
  if( input.diameterError && (geom_type == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic) )
  {
    out << "Invalid detector diameter: " << (*input.diameterError) << endline;
    return;
  }

  if( effEqnCoefs.empty() )
  {
    out << "Detector response function not valid" << endline;

    for( const string &problem : input.problems )
      out << problem << endline;
    return;
  }//if( effEqnCoefs.empty() )

  //Okay, we've got all the variables we need for this function I think, lets
  //  write stuff

  // The "Relative Eff" column: IEEE 325, of the DRF being saved (so a full geometry's response is
  //  used), with its uncertainty; empty where it has no meaning (fixed geometry, or a fit not
  //  reaching 1332 keV).
  string rel_eff_field, rel_eff_uncert_field;
  bool rel_eff_flat_disk = false;
  try
  {
    const shared_ptr<const DetectorPeakResponse> &drf = input.drf;
    const double rel_eff = drf ? drf->relativeEfficiencyIeee325() : -1.0;
    if( rel_eff > 0.0 )
    {
      rel_eff_flat_disk = !drf->ceeloResponse();
      rel_eff_field = SpecUtils::printCompact( rel_eff, 4 ) + "%";
      const DetectorPeakResponse::EffEval eval = drf->efficiencyEval( 1332.49f, 25.0*PhysicalUnits::cm );
      if( (eval.value > 0.0) && (eval.sigma > 0.0) )
        rel_eff_uncert_field = SpecUtils::printCompact( rel_eff * eval.sigma / eval.value, 3 ) + "%";
    }
  }catch( std::exception & )
  {
  }

  const std::chrono::minutes tzOffset = input.tzOffset;
  const std::chrono::system_clock::time_point now = input.now ? *input.now : std::chrono::system_clock::now();
  auto localtime = chrono::time_point_cast<chrono::microseconds>( now );
  localtime += tzOffset;

  out << "# Detector Response Function generated by InterSpec "
  << SpecUtils::to_iso_string( localtime ) << (tzOffset.count() ? "" : " UTC")
  << endline << endline;

  out << "# Name,";
  output_csv_field( out, drfname );
  out << endline;
  out << "# Description,";
  output_csv_field( out, drfdescription );

  // The coefficients are floats: nine significant digits read back as the same float, where six
  //  could move a many-term keV equation by tenths of a percent, and leave the covariance matrix
  //  not positive definite.
  const std::streamsize prev_precision = out.precision( std::numeric_limits<float>::max_digits10 );

  out << endline << endline;
  if( efficiencyMultiple != 1.0 )
    out << "# Efficiency scalar multiple " << SpecUtils::printCompact( efficiencyMultiple, 6 )
        << " (identical detector elements summed) is folded into c0 below: these equations are the whole detector's."
        << endline;
  out << "# Intrinsic Efficiency Coefficients for equation of form"
  " Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in "
  << (effInMeV ? "MeV" : "keV") << endline
  << "#  i.e. equation for probability of gamma that hits the face of the detector being detected in the full energy photopeak." << endline
  << "#  Relative Eff is by IEEE 325: Co-60 1332 keV FEP efficiency 25 cm from the face, relative to 1.2E-3 for a 3x3 NaI"
  << (rel_eff_flat_disk ? " (estimated with the flat-disk model, which ignores the interaction depth)." : ".") << endline
  << "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor,GeometryType" << endline;
  output_csv_field( out, drfname + " Intrinsic" );
  out << "," << rel_eff_field << ",";
  for( size_t i = 0; i < effEqnCoefs.size(); ++i )
    out << "," << effEqnCoefs[i];
  for( size_t i = effEqnCoefs.size(); i < 12; ++i )
    out << ",";
  out << "0.0," << (0.5*diam/PhysicalUnits::cm) << ",0.5,";
  switch( geom_type )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
      out << "FarField";
      break;

    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
      out << "FarFieldAbsolute";
      break;

    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      out << "FixedTotalAct";
      break;

    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      out << "FixedPerCm2";
      break;

    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      out << "FixedPerM2";
      break;

    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      out << "FixedPerGram";
      break;
  }//switch( geom_type )
  out << endline;

  out << "# 1 sigma Uncertainties," << rel_eff_uncert_field << ",";
  for( size_t i = 0; i < effEqnCoefsUncerts.size(); ++i )
    out << "," << effEqnCoefsUncerts[i];
  if( effChi2 > 0 )
    out << endline << "# Chi2 / DOF = " << effChi2 << " / " << effDof
        << " = " << (effDof >= 1 ? (effChi2/effDof) : 0.0);
  out << endline;

  // The full coefficient covariance (the diagonal above is its square root)
  const size_t ncoef = effEqnCoefs.size();
  if( effEqnCov.size() == ncoef*ncoef )
  {
    out << "# Coefficient covariance matrix (row-major, c0..c" << (ncoef-1) << ")";
    if( input.fit.eff.birgeScale > 1.0 )
      out << ", inflated by chi2/dof = " << input.fit.eff.birgeScale;
    out << endline;

    // In keV, the terms of the variance almost entirely cancel, so all digits are needed
    const std::streamsize float_precision = out.precision( std::numeric_limits<double>::max_digits10 );
    for( size_t i = 0; i < ncoef; ++i )
    {
      out << "# Cov row " << i;
      for( size_t j = 0; j < ncoef; ++j )
        out << "," << effEqnCov[i*ncoef + j];
      out << endline;
    }
    out.precision( float_precision );
  }//if( have covariance )
  out << endline;

  if( (geom_type != DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic)
     && (geom_type != DetectorPeakResponse::EffGeometryType::FarFieldAbsolute) )
  {
    out << "# This is a DRF for a fixed geometry." << endline << endline;
  }else
  {
    //Convert equation into an absolute efficiency at 25 cm, and output those equations
    const double solidAngleAt25cm = DetectorPeakResponse::fractionalSolidAngle( diam, 25*PhysicalUnits::cm + setback );
    out << "# Absolute Efficiency Coefficients (i.e. probability of gamma emitted from source at 25cm being detected in the full energy photopeak) for equation of form"
    " Eff(x) = exp( C_0 + C_1*log(x) + C_2*log(x)^2 + ...) where x is energy in "
    << (effInMeV ? "MeV" : "keV") << " and at distance of 25 cm" << endline
    << "#  i.e. equation for probability of gamma emitted from source at 25cm being detected in the full energy photopeak." << endline
    << "# Name,Relative Eff,eff.c name,c0,c1,c2,c3,c4,c5,c6,c7,p0,p1,p2,Calib Distance,Radius (cm),G factor" << endline;
    output_csv_field( out, drfname + " Absolute" );
    out << "," << rel_eff_field << ",";
    for( size_t i = 0; i < effEqnCoefs.size(); ++i )
      out << "," << ( (i==0 ? log(solidAngleAt25cm) : 0.0) + effEqnCoefs[i]);  //todo: make sure its not
    for( size_t i = effEqnCoefs.size(); i < 12; ++i )
      out << ",";
    out << "25," << (0.5*diam/PhysicalUnits::cm) << "," << solidAngleAt25cm << endline;
    out << "# 1 sigma Uncertainties," << rel_eff_uncert_field << ",";
    for( size_t i = 0; i < effEqnCoefsUncerts.size(); ++i )
      out << "," << effEqnCoefsUncerts[i];
    if( effChi2 > 0 )
      out << endline << "# Chi2 / DOF = " << effChi2 << " / " << effDof
      << " = " << (effDof >= 1 ? (effChi2/effDof) : 0.0);
    out << endline << endline;
  }//if( !is_fixed_geometry )


  //Then need to give FWHM equation form and coefficient, if available.
  if( fwhmCoefs.size() )
  {
    out << "# Full width half maximum (FWHM) follows equation: ";
    switch( resFcnForm )
    {
      case DetectorPeakResponse::kGadrasResolutionFcn:
      {
        out << "GadrasEqn" << endline
            << "# P6 -> resolution offset: FWHM @ E=0 (keV) when positive; when negative, bends the low-energy power law" << endline
            << "# P7 -> % FWHM @ 661 keV" << endline
            << "# P8 -> resolution power" << endline
            << "# if( energy > 661 or P6 = 0 ) FWHM = 6.61*P7*(energy/661)^P8" << endline
            << "# else if( P6 > 0 ) FWHM = sqrt( (P6*(661 - energy)/661)^2 + (6.61*P7*(energy/661)^P8)^2 )" << endline
            << "# else FWHM = 6.61*P7*(max(energy,30)/661)^(P8^(1/ln(1 - P6)))" << endline
            << "# Energy in keV"<< endline
            << "# ,P6,P7,P8" << endline;
        break;
      }//case DetectorPeakResponse::kGadrasResolutionFcn:

      case DetectorPeakResponse::kSqrtPolynomial:
      {
        out << "FWHM = sqrt( A0 + A1*(energy/1000) + A2*(energy/1000)^2 + A3*(energy/1000)^3 + ...)" << endline
            << "# Energy in keV" << endline
            << "# ";
        for( size_t i = 0; i < fwhmCoefs.size(); ++i )
          out << ",A" << i;
        out << endline;
        break;
      }//case DetectorPeakResponse::kSqrtPolynomial:

      case DetectorPeakResponse::kSqrtEnergyPlusInverse:
      {
        out << "FWHM = sqrt( A0 + A1*energy + A2/energy )" << endline
        << "# Energy in keV" << endline
        << "# ";
        for( size_t i = 0; i < fwhmCoefs.size(); ++i )
          out << ",A" << i;
        out << endline;

        break;
      }//case DetectorPeakResponse::kSqrtEnergyPlusInverse:

      case DetectorPeakResponse::kConstantPlusSqrtEnergy:
      {
        out << "FWHM = A0 + A1*sqrt( energy )" << endline
        << "# Energy in keV" << endline
        << "# ";
        for( size_t i = 0; i < fwhmCoefs.size(); ++i )
          out << ",A" << i;
        out << endline;

        break;
      }//case DetectorPeakResponse::kConstantPlusSqrtEnergy:

      case DetectorPeakResponse::kNumResolutionFnctForm:
        assert( 0 );
        break;
    }//switch( resFcnForm )

    out << "Values";
    for( size_t i = 0; i < fwhmCoefs.size(); ++i )
      out << "," << fwhmCoefs[i];
    out << endline;
    if( fwhmCoefUncert.size() == fwhmCoefs.size() )
    {
      out << "Uncertainties";
      for( size_t i = 0; i < fwhmCoefUncert.size(); ++i )
        out << "," << fwhmCoefUncert[i];
    }
    if( fwhmChi2 > 0 )
      out << endline << "# Chi2 / DOF = " << fwhmChi2 << " / " << fwhmDof
          << " = " << (fwhmDof >= 1 ? (fwhmChi2/fwhmDof) : 0.0);
  }//if( fwhmCoefs.size() )

  out.precision( prev_precision );

  // The energy range of the points the efficiency was fit to - what the DRF itself stores (`data`
  //  also holds peaks that gave no efficiency).
  const float lowerEnergy = input.fit.lowerEnergy, upperEnergy = input.fit.upperEnergy;

  out << endline << endline;
  switch( geom_type )
  {
    case DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic:
    case DetectorPeakResponse::EffGeometryType::FarFieldAbsolute:
    {
      out << "Detector diameter = " << (diam/PhysicalUnits::cm) << " cm." << endline;
      if( setback > 0.0 )
        out << "Detector setback = " << (setback/PhysicalUnits::cm) << " cm." << endline;
      if( input.geometry )
      {
        try
        {
          string xml = input.geometry->to_xml_string();
          SpecUtils::ireplace_all( xml, "\r", "" );
          SpecUtils::ireplace_all( xml, "\n", "" );
          out << "# Detector geometry (CeeLo XML): " << xml << endline;
        }catch( std::exception & )
        {
        }
      }//if( input.geometry )
      break;
    }

    case DetectorPeakResponse::EffGeometryType::FixedGeomTotalAct:
      out << "Fixed Geometry DRF - total activity, # No detector dimensions or source distances recorded." << endline;
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerCm2:
      out << "Fixed Geometry DRF - activity per cm2, # No detector dimensions or source distances recorded." << endline;
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerM2:
      out << "Fixed Geometry DRF - activity per m2, # No detector dimensions or source distances recorded." << endline;
      break;
    case DetectorPeakResponse::EffGeometryType::FixedGeomActPerGram:
      out << "Fixed Geometry DRF - activity per gram, # No detector dimensions or source distances recorded." << endline;
      break;
  }//switch( geom_type )

  out << "Valid energy range: " << lowerEnergy
      << " keV to " << upperEnergy << " keV." << endline;

  // The coincidence-summing correction of the points, and the resolving time it used
  const bool summing_corrected = std::any_of( begin(input.measured.points()), end(input.measured.points()),
                                              []( const MeasuredEffPoint &p ){ return p.summingCorrected(); } );
  if( summing_corrected )
    out << "# The efficiency was fit to the points corrected for coincidence (cascade and random) summing:"
           " each DetectionEfficiency below (as measured) divided by its SummingFactor" << endline;
  if( input.drf && input.drf->pileupResolvingTime() )
  {
    const DetectorPeakResponse::PileupResolvingTime &tau = *input.drf->pileupResolvingTime();
    const double us = 1.0E-6 * PhysicalUnits::second;
    out << "Pile-up resolving time = " << SpecUtils::printCompact( tau.value / us, 5 ) << " us";
    if( tau.uncert > 0.0 )
      out << " +- " << SpecUtils::printCompact( tau.uncert / us, 3 ) << " us";
    out << (tau.fromSumPeaks ? " (fit to sum peaks)" : " (entered)");
    if( !tau.fromSumPeaks && (tau.fitValue > 0.0) )
      out << "; the sum peaks gave " << SpecUtils::printCompact( tau.fitValue / us, 5 ) << " +- "
          << SpecUtils::printCompact( tau.fitUncert / us, 3 ) << " us";
    out << "." << endline;
  }
  out << endline;

  //Give infomation on the peaks and sources used to do the fit
  out << "# Peaks used to create DRF" << endline;

  out << "# Energy (keV),LiveTime (s),PeakArea,PeakArea Uncert,FWHM (keV),FWHM Uncert (keV),"
         "Source CPS,Source CPS Uncert,Distance (cm),SourceInfo,BackgroundPeakCounts,BackgroundLiveTime"
         ",DetectionEfficiency,DetectionEfficiencyUncert,FlatDiskGeometryFactor"
         ",DistanceUncert (cm),SourceKey,StatUncert (frac),CertUncert (frac),File,Samples"
         ",SummingFactor,CascadeSummingFactor,PileupLoss" << endline;
  const vector<MeasuredEffPoint> &meas_pts = input.measured.points();
  for( EffDataPoint d: data )
  {
    SpecUtils::ireplace_all( d.source_information, ",", " ");

    const double peakCps = d.peak_area / d.livetime;
    const double deteff = peakCps / d.source_count_rate;
    const double deteffUncert = deteff * sqrt( pow(d.peak_area_uncertainty/d.peak_area,2)
                                               + pow(d.source_count_rate_uncertainty/d.source_count_rate,2) );
    const double geomFactor = (d.distance < 0.0) ? 1.0 : DetectorPeakResponse::fractionalSolidAngle( diam, d.distance + setback );

    // The raw point this row came from (same energy and peak area)
    const MeasuredEffPoint *raw = nullptr;
    for( const MeasuredEffPoint &p : meas_pts )
    {
      if( (fabs(p.energy - d.energy) < 0.01f) && (fabs(p.peakArea - d.peak_area) < 0.01f*fabs(d.peak_area) + 1.0E-3f) )
      {
        raw = &p;
        break;
      }
    }

    out << d.energy << "," << d.livetime
        << "," << d.peak_area << "," << d.peak_area_uncertainty
        << "," << d.peak_fwhm << "," << d.peak_fwhm_uncertainty
        << "," << d.source_count_rate << "," << d.source_count_rate_uncertainty
        << "," << ((d.distance < 0.0) ? 0.0 : (d.distance / PhysicalUnits::cm))
        << "," << d.source_information
        << "," << (d.background_peak_area > 0.0 ? std::to_string(d.background_peak_area) : string("") )
        << "," << (d.background_peak_live_time > 0.0 ? std::to_string(d.background_peak_live_time) : string("") )
        << "," << deteff
        << "," << deteffUncert
        << "," << geomFactor
        << "," << (raw ? (raw->distanceUncert / PhysicalUnits::cm) : 0.0)
        << ",";
    if( raw )
      output_csv_field( out, raw->sourceKey );
    out << "," << (raw ? raw->fracStatUncert : 0.0f)
        << "," << (raw ? raw->fracCertUncert : 0.0f)
        << ",";
    if( raw )
      output_csv_field( out, raw->fileName );
    out << ",";
    if( raw )
      output_csv_field( out, raw->sampleNumbers );  //e.g. "1-3,5"
    // The measured efficiency over that of the line alone (DetectionEfficiency is as measured)
    out << "," << d.summing_factor << "," << d.cascade_factor << "," << d.pileup_loss;
    out << endline;
  }//for( EffDataPoint d: data )

  out << endline << endline;

  // The calibration sources the points came from
  if( !input.measured.sources().empty() )
  {
    out << "# Sources used to create DRF" << endline;
    out << "# SourceKey,Nuclide,Activity (Bq),ActivityUncert (%),Age (s),Distance (cm),DistanceUncert (cm)"
           ",ShieldAtomicNumber,ShieldArealDensity (g/cm2),ShieldMaterial,AssayInfo" << endline;
    for( const MeasuredSourceInfo &s : input.measured.sources() )
    {
      out << s.sourceKey << "," << s.nuclide
          << "," << (s.activity / PhysicalUnits::bq)
          << "," << (100.0f * s.fracActivityUncert)
          << "," << ((s.age >= 0.0) ? std::to_string( s.age / PhysicalUnits::second ) : string())
          << "," << ((s.distance >= 0.0f) ? std::to_string( s.distance / PhysicalUnits::cm ) : string())
          << "," << ((s.distanceUncert > 0.0f) ? std::to_string( s.distanceUncert / PhysicalUnits::cm ) : string())
          << "," << s.shieldAtomicNumber
          << "," << (s.shieldArealDensity / (PhysicalUnits::g/PhysicalUnits::cm2))
          << ",";
      output_csv_field( out, s.shieldMaterial );
      out << ",";
      output_csv_field( out, s.assayInfo );
      out << endline;
    }//for( const MeasuredSourceInfo &s : input.measured.sources() )
    out << endline << endline;
  }//if( !input.measured.sources().empty() )

  //Then should give GADRAS Efficiency.csv style efficiecny and FWHM every 50 keV
  out << "# Energy (keV),IntrinsicEfficiency,IntrinsicEfficiency Uncert,FWHM" << endline;
  for( int i = 25; i <= 3000; i += 25 )
  {
    const float energy = i / (effInMeV ? 1000.0f : 1.0f);
    const float eff = DetectorPeakResponse::expOfLogPowerSeriesEfficiency( energy, effEqnCoefs );
    const float effUncert = (effEqnCoefs.size() == effEqnCoefsUncerts.size())
                            ? effEqnUncert( energy, effEqnCoefs, effEqnCoefsUncerts,
                                            input.fit.eff.covRowMajor, input.fit.eff.covEnergy )
                            : -1.0f;

    out << i << "," << 100.0*eff << ",";

    if( effUncert >= 0.0f )
      out << 100.0*effUncert;
    out << ",";

    if( !fwhmCoefs.empty() )
      out << DetectorPeakResponse::peakResolutionFWHM( i, resFcnForm, fwhmCoefs );
    out << endline;
  }//for( int i = 25; i <= 3000; i += 25 )
}//void writeCsvSummary(...)

namespace
{
/** The mean, over the ROIs of `peaks`, of the chi2 per channel of each ROI's peaks against
 `spectrum`; added to `sum`, and the number of ROIs to `num_rois`. */
void add_roi_chi2( const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
                   const std::vector<std::shared_ptr<const PeakDef>> &peaks,
                   double &sum, size_t &num_rois )
{
  std::map<std::shared_ptr<const PeakContinuum>,std::vector<PeakDef>> rois;
  for( const std::shared_ptr<const PeakDef> &peak : peaks )
  {
    if( peak && peak->continuum() && peak->continuum()->energyRangeDefined() )
      rois[peak->continuum()].push_back( *peak );
  }

  for( const std::pair<const std::shared_ptr<const PeakContinuum>,std::vector<PeakDef>> &roi : rois )
  {
    sum += evaluate_chi2dof_for_range( roi.second, spectrum, roi.first->lowerEnergy(), roi.first->upperEnergy() );
    num_rois += 1;
  }
}//add_roi_chi2(...)
}//namespace


SkewFit fitSharedSkew( const std::vector<SkewFitSpectrum> &spectra,
                       const PeakDef::SkewType skewType,
                       const std::shared_ptr<const PeakFitDetPrefs> &startPrefs,
                       const SkewFitOptions &options,
                       const std::shared_ptr<const std::atomic<bool>> &cancel )
{
  SkewFit answer;

  // A ROI fit `direct` replaces the peaks `before` (same peaks, same order) if it is of the same
  //  peaks and describes the data at least as well.  A new shape changes an area by a few percent -
  //  and that of a small peak on the tail of a large one by more, as the tail is what changed - but
  //  does not halve or double it, beyond a few of its uncertainties: that is a small peak the fit let
  //  collapse, or take up its neighbour's tail.  With `max_change` (> 0) no area may move by more
  //  than that fraction, or three of its uncertainties: a ROI fitting values of its own must not make
  //  a long tail of the continuum below it.
  const auto is_better_fit = []( const std::vector<std::shared_ptr<const PeakDef>> &before,
                                 const std::vector<std::shared_ptr<const PeakDef>> &direct,
                                 const std::shared_ptr<const SpecUtils::Measurement> &spectrum,
                                 const double lower, const double upper, const double max_change ) -> bool {
    if( direct.size() != before.size() )
      return false;

    std::vector<PeakDef> as_they_are, as_fit;
    for( size_t i = 0; i < direct.size(); ++i )
    {
      const std::shared_ptr<const PeakDef> &peak = direct[i];
      if( !peak || !before[i] || !std::isfinite( peak->amplitude() ) || (peak->amplitude() <= 0.0) )
        return false;

      const double was = before[i]->amplitude();
      const double uncert = std::max( before[i]->amplitudeUncert(), sqrt( std::max( was, 1.0 ) ) );
      const double change = fabs( peak->amplitude() - was );
      if( (max_change > 0.0) ? (change > std::max( 3.0*uncert, max_change*was ))
                             : ((change > 5.0*uncert) && ((peak->amplitude() < 0.5*was) || (peak->amplitude() > 2.0*was))) )
        return false;

      as_they_are.push_back( *before[i] );
      as_fit.push_back( *peak );
    }

    return (evaluate_chi2dof_for_range( as_fit, spectrum, lower, upper )
            <= evaluate_chi2dof_for_range( as_they_are, spectrum, lower, upper ));
  };//is_better_fit lambda

  try
  {
    const size_t num_params = PeakDef::num_skew_parameters( skewType );

    // Which skew values are fit: those fit by default (the GADRAS powers too, when the peaks span
    //  enough energy to show how the tails change with it), or all
    {
      std::vector<std::shared_ptr<const PeakDef>> fit_peaks;
      for( const SkewFitSpectrum &input : spectra )
        fit_peaks.insert( end(fit_peaks), begin(input.fitPeaks), end(input.fitPeaks) );

      for( size_t p = 0; p < num_params; ++p )
        answer.parametersFit.push_back( options.fitAllParameters
             || PeakDef::skew_parameter_fit_by_default( skewType, PeakDef::CoefficientType( PeakDef::SkewPar0 + p ), fit_peaks ) );
    }

    // The spectra the skew is fit to, their peaks given the skew type and where each value starts
    std::vector<PeakFitLM::SpectrumPeaks> to_fit;
    std::vector<std::shared_ptr<PeakDef>> all_fit_peaks;
    std::shared_ptr<const SpecUtils::Measurement> first_spectrum;
    double chi2_before = 0.0, chi2_after = 0.0;
    size_t num_rois_before = 0, num_rois_after = 0;
    for( const SkewFitSpectrum &input : spectra )
    {
      if( !input.spectrum || (input.spectrum->num_gamma_channels() < 2) )
      {
        if( input.refit || !input.fitPeaks.empty() )
          throw std::runtime_error( "A spectrum to fit the peak shape of has no gamma channels." );
        continue;
      }

      if( std::any_of( begin(input.peaks), end(input.peaks),
                       []( const std::shared_ptr<const PeakDef> &peak ){ return !peak; } ) )
        throw std::runtime_error( "A spectrum to fit the peak shape of has a peak that is not defined." );

      if( input.fitPeaks.empty() )
        continue;

      if( !first_spectrum )
        first_spectrum = input.spectrum;

      PeakFitLM::SpectrumPeaks spectrum;
      spectrum.data = input.spectrum;
      for( const std::shared_ptr<const PeakDef> &orig : input.fitPeaks )
      {
        if( !orig )
          continue;

        const std::shared_ptr<PeakDef> peak = std::make_shared<PeakDef>( *orig );
        peak->setSkewType( skewType );
        for( size_t p = 0; p < num_params; ++p )
        {
          const PeakDef::CoefficientType coef = PeakDef::CoefficientType( PeakDef::SkewPar0 + p );
          peak->set_coefficient( skew_starting_value( skewType, coef, startPrefs.get(), nullptr ), coef );
        }

        // A shape of this type already there is where the fit starts: it refines it
        if( startPrefs && (startPrefs->m_peak_skew_type == skewType) )
          apply_prefs_skew_to_peak( *peak, *startPrefs, input.spectrum, nullptr );

        for( size_t p = 0; p < num_params; ++p )
          peak->setFitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + p ), answer.parametersFit[p] );
        PeakFitLM::keep_half_max_location( *peak, *orig );
        spectrum.peaks.push_back( peak );
        all_fit_peaks.push_back( peak );
      }//for( loop over the peaks to fit the skew to )

      add_roi_chi2( input.spectrum, input.fitPeaks, chi2_before, num_rois_before );

      if( !spectrum.peaks.empty() )
        to_fit.push_back( std::move(spectrum) );
    }//for( loop over spectra )

    if( !first_spectrum || all_fit_peaks.empty() || (first_spectrum->num_gamma_channels() < 2) )
      throw std::runtime_error( "There are no peaks to fit the peak shape to." );

    // A fit could never leave both GADRAS tail amplitudes at zero.  (Only GADRAS: for Double Bortel's single
    //  tail, the other such start, the shared fit itself sees to it.)
    if( (skewType == PeakDef::SkewType::GadrasGeneric) || (skewType == PeakDef::SkewType::GadrasCZT) )
    {
      for( const std::shared_ptr<PeakDef> &peak : all_fit_peaks )
        PeakDef::avoid_stationary_skew_start( *peak );
    }

    // Without a known detector type the fit classifies it from the peaks
    std::optional<PeakFitUtils::CoarseResolutionType> res_type;
    if( startPrefs && (startPrefs->m_det_type != PeakFitUtils::CoarseResolutionType::Unknown) )
      res_type = startPrefs->m_det_type;

    // The skew, as the preferences have it: its values at the lowest and highest energies of the
    //  spectrum, between which those that depend on energy are linear.
    const double lower_energy = first_spectrum->gamma_channel_lower( 0 );
    const double upper_energy = first_spectrum->gamma_channel_upper( first_spectrum->num_gamma_channels() - 1 );

    for( const SkewFitSpectrum &input : spectra )
    {
      if( !input.spectrum || (input.spectrum->num_gamma_channels() < 2) || (!input.refit && input.fitPeaks.empty()) )
        continue;

      const double tolerance = 0.005 * fabs( upper_energy - lower_energy );
      const double lower = input.spectrum->gamma_channel_lower( 0 );
      const double upper = input.spectrum->gamma_channel_upper( input.spectrum->num_gamma_channels() - 1 );
      if( (fabs( lower - lower_energy ) > tolerance) || (fabs( upper - upper_energy ) > tolerance) )
        answer.energyRangesDiffer = true;
    }//for( loop over spectra )

    // (With no skew there is nothing to fit: the peaks are just refit as plain Gaussians, below.)
    std::vector<std::optional<std::pair<double,double>>> values;
    if( num_params )
    {
      const PeakFitLM::SharedSkewFitResults results
             = PeakFitLM::fit_shared_skew_LM( to_fit, res_type, skewType, lower_energy, upper_energy, cancel );

      if( cancel && cancel->load() )
        throw std::runtime_error( "The peak shape fit was cancelled." );

      if( (results.fit.status != PeakFitLM::FitPeaksResults::FitPeaksResultsStatus::Success)
          || (results.fit.spectra.size() != to_fit.size()) )
      {
        throw std::runtime_error( "The peak shape could not be fit"
                          + (results.fit.error_message.empty() ? std::string(".") : (": " + results.fit.error_message)) );
      }

      values = results.skew_values;
      answer.converged = results.converged;
    }//if( num_params )

    const std::shared_ptr<PeakFitDetPrefs> prefs = startPrefs ? std::make_shared<PeakFitDetPrefs>( *startPrefs )
                                                              : std::make_shared<PeakFitDetPrefs>();
    prefs->m_peak_skew_type = skewType;
    prefs->m_roi_independent_skew = false;
    prefs->m_source = PeakFitDetPrefs::LoadingSource::UserInputInGui;  //set on purpose: not to be replaced by a default
    for( size_t p = 0; p < std::size( prefs->m_lower_energy_skew ); ++p )
    {
      prefs->m_lower_energy_skew[p].reset();
      prefs->m_upper_energy_skew[p].reset();
    }

    for( size_t p = 0; p < num_params; ++p )
    {
      if( !values[p].has_value() )
        continue;

      prefs->m_lower_energy_skew[p] = values[p]->first;
      if( PeakDef::is_energy_dependent( skewType, PeakDef::CoefficientType( PeakDef::SkewPar0 + p ) ) )
        prefs->m_upper_energy_skew[p] = values[p]->second;
    }//for( loop over the skew parameters )

    answer.prefs = prefs;

    // Every peak of every spectrum, refit with the skew held - so only its area, position, width,
    //  and continuum adjust.
    for( size_t spectrum_index = 0; spectrum_index < spectra.size(); ++spectrum_index )
    {
      const SkewFitSpectrum &input = spectra[spectrum_index];
      if( !input.refit )
      {
        add_roi_chi2( input.spectrum, input.fitPeaks, chi2_after, num_rois_after );
        answer.peaks.push_back( input.peaks );
        continue;
      }

      const PeakFitUtils::CoarseResolutionType det_type
                                       = PeakFitUtils::effective_det_type( prefs, input.spectrum, nullptr );
      NewSkewRefit new_skew = refitPeaksWithNewSkew( input.spectrum, nullptr, input.peaks,
              [&prefs,&input]( PeakDef &peak ){ apply_prefs_skew_to_peak( peak, *prefs, input.spectrum, nullptr ); },
              det_type );

      // The peaks with the new skew, and those refit (nullptr where the ROI could not be)
      const std::vector<std::shared_ptr<const PeakDef>> &with_skew = new_skew.start;
      std::vector<std::shared_ptr<const PeakDef>> &refit = new_skew.refit;
      std::vector<std::shared_ptr<const PeakDef>> fit_peaks_after;

      // Fits the peaks `roi_peaks` of a ROI (those at `indices` of `refit`, by mean) directly, and
      //  keeps the fit in `refit` if it describes the data better than the peaks `before` did, no
      //  area moving more than `max_change` (see is_better_fit).
      const auto fit_roi_directly = [&]( const std::vector<size_t> &indices,
                                         const std::vector<std::shared_ptr<const PeakDef>> &roi_peaks,
                                         const std::vector<std::shared_ptr<const PeakDef>> &before,
                                         const std::shared_ptr<const PeakContinuum> &roi,
                                         const double max_change ) -> bool {
        try
        {
          std::vector<std::shared_ptr<const PeakDef>> direct = PeakFitLM::fit_peaks_in_roi_LM( roi_peaks,
                                     input.spectrum, det_type, PeakFitLM::SmallRefinementOnly, cancel );
          if( std::find( begin(direct), end(direct), nullptr ) != end(direct) )
            return false;
          std::sort( begin(direct), end(direct), &PeakDef::lessThanByMeanShrdPtr );

          if( !is_better_fit( before, direct, input.spectrum, roi->lowerEnergy(), roi->upperEnergy(), max_change ) )
            return false;
          for( size_t i = 0; i < indices.size(); ++i )
            refit[indices[i]] = direct[i];
          return true;
        }catch( std::exception & )
        {
          return false;  //(the ROI stays as it was)
        }
      };//fit_roi_directly lambda

      // That refit gives a ROI up if any peak in it is weak against the counts under it - a small
      //  peak on the side of a large one - leaving the large one with the new shape and its old
      //  area.  Such a ROI is fit directly, and the fit kept if it describes the data better.
      std::map<std::shared_ptr<const PeakContinuum>,std::vector<size_t>> rois_left;
      for( size_t i = 0; i < with_skew.size(); ++i )
      {
        if( !refit[i] && with_skew[i]->continuum() && with_skew[i]->continuum()->energyRangeDefined() )
          rois_left[with_skew[i]->continuum()].push_back( i );
      }

      for( std::pair<const std::shared_ptr<const PeakContinuum>,std::vector<size_t>> &roi : rois_left )
      {
        std::vector<size_t> &indices = roi.second;
        std::sort( begin(indices), end(indices), [&with_skew]( const size_t lhs, const size_t rhs ){
          return with_skew[lhs]->mean() < with_skew[rhs]->mean();
        } );

        std::vector<std::shared_ptr<const PeakDef>> roi_peaks;
        for( const size_t index : indices )
          roi_peaks.push_back( with_skew[index] );

        fit_roi_directly( indices, roi_peaks, roi_peaks, roi.first, 0.0 );
      }//for( loop over the ROIs that were not refit )

      // The values fit for each ROI: a ROI with a strong peak has them fit again, from the shared
      //  values, with the rest of the shape held.
      if( std::any_of( begin(options.fitForEachRoi), end(options.fitForEachRoi), []( const bool b ){ return b; } ) )
      {
        std::map<std::shared_ptr<const PeakContinuum>,std::vector<size_t>> refit_rois;
        for( size_t i = 0; i < refit.size(); ++i )
        {
          if( refit[i] && refit[i]->continuum() && refit[i]->continuum()->energyRangeDefined() )
            refit_rois[refit[i]->continuum()].push_back( i );
        }

        for( std::pair<const std::shared_ptr<const PeakContinuum>,std::vector<size_t>> &roi : refit_rois )
        {
          std::vector<size_t> &indices = roi.second;
          std::sort( begin(indices), end(indices), [&refit]( const size_t lhs, const size_t rhs ){
            return refit[lhs]->mean() < refit[rhs]->mean();
          } );

          double significance = 0.0;
          std::vector<std::shared_ptr<const PeakDef>> held, roi_peaks;
          for( const size_t index : indices )
          {
            const std::shared_ptr<const PeakDef> &peak = refit[index];
            const double uncert = std::max( peak->amplitudeUncert(), sqrt( std::max( peak->amplitude(), 1.0 ) ) );
            significance = std::max( significance, peak->amplitude() / uncert );

            const std::shared_ptr<PeakDef> to_fit = std::make_shared<PeakDef>( *peak );
            for( size_t p = 0; p < num_params; ++p )
              to_fit->setFitFor( PeakDef::CoefficientType( PeakDef::SkewPar0 + p ),
                                 (p < options.fitForEachRoi.size()) && options.fitForEachRoi[p] );
            held.push_back( peak );
            roi_peaks.push_back( to_fit );
          }//for( loop over the ROI's peaks )

          if( !(significance >= options.eachRoiMinSignificance) )
            continue;

          if( fit_roi_directly( indices, roi_peaks, held, roi.first, options.eachRoiMaxAreaChange ) )
            answer.numRoisWithOwnValues += 1;
        }//for( loop over the refit ROIs )
      }//if( some values are fit for each ROI )

      std::vector<std::shared_ptr<const PeakDef>> final_peaks( with_skew.size() );
      for( size_t i = 0; i < with_skew.size(); ++i )
      {
        const bool was_refit = ((i < refit.size()) && refit[i]);
        final_peaks[i] = was_refit ? refit[i] : with_skew[i];
        if( !was_refit )
          answer.notRefit.emplace_back( spectrum_index, i );

        const bool was_fit_to = (std::find( begin(input.fitPeaks), end(input.fitPeaks), input.peaks[i] ) != end(input.fitPeaks));
        if( was_fit_to )
          fit_peaks_after.push_back( final_peaks[i] );
      }//for( loop over the spectrum's peaks )

      add_roi_chi2( input.spectrum, fit_peaks_after, chi2_after, num_rois_after );
      answer.peaks.push_back( std::move(final_peaks) );

      if( cancel && cancel->load() )
        throw std::runtime_error( "The peak shape fit was cancelled." );
    }//for( loop over spectra )

    answer.numSpectraFit = to_fit.size();
    answer.numPeaksFit = all_fit_peaks.size();
    answer.numRoisFit = num_rois_before;
    answer.chi2DofBefore = num_rois_before ? (chi2_before / num_rois_before) : 0.0;
    answer.chi2DofAfter = num_rois_after ? (chi2_after / num_rois_after) : 0.0;
  }catch( std::exception &e )
  {
    answer = SkewFit();
    answer.error = e.what();
  }//try / catch

  return answer;
}//fitSharedSkew(...)


}//namespace MakeDrfCalc
