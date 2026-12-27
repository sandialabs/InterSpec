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
#include <array>
#include <cmath>
#include <mutex>
#include <cctype>
#include <cstdio>
#include <limits>
#include <string>
#include <thread>
#include <vector>
#include <cassert>
#include <cstring>
#include <sstream>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include <Eigen/Core>

#include "io/SolidAngle.h"
#include "io/ResponseKernel.h"
#include "io/ResponseGenerator.h"
#include "geometry/Geometry.h"
#include "cross_sections/CrossSectionData.h"

#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"

#include "SandiaDecay.h"

#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/AngleOutxImport.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/DetectorEfficiency.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/GadrasDetectorDat.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/MassAttenuationTool.h"

using namespace std;


namespace CeeLoUtils
{

namespace
{
  /** Uranium: the last element with a standard atomic weight. */
  constexpr int sm_last_standard_weight_z = 92;

  /** Atomic mass (g/mol) that turns a formula's atom counts into mass fractions.
   Through uranium this is SandiaDecay's natural atomic mass.  Above it there is
   no standard atomic weight, and SandiaDecay's convention differs from CeeLo's
   (Pu 244 vs 239.1, Bk 247 vs 249); CeeLo's is used there, because CeeLo turns
   the mass fractions back into atom densities with it - with SandiaDecay's, a
   PuO2 formula would reach the transport as PuO(1.96).  Not CeeLo's below
   uranium: those are xraylib's two-decimal weights (H 1.01), which would move
   a water formula's hydrogen mass fraction by 0.2%.
   */
  double formula_atomic_mass( const SandiaDecay::Element &el )
  {
    if( (el.atomicNumber > sm_last_standard_weight_z) && (el.atomicNumber <= ceelo::kMaxZ) )
      return ceelo::CrossSectionData::instance().atomic_weight( el.atomicNumber );
    return el.atomicMass();
  }//formula_atomic_mass(...)
}//namespace


ceelo::MaterialSpec to_ceelo_material( const Material &mat )
{
  ceelo::MaterialSpec spec;
  spec.name = mat.name;
  spec.density_g_per_cm3 = mat.density * PhysicalUnits::cm3 / PhysicalUnits::g;

  map<int,double> frac_by_z;
  for( const Material::ElementFractionPair &efp : mat.elements )
    frac_by_z[efp.first->atomicNumber] += efp.second;
  for( const Material::NuclideFractionPair &nfp : mat.nuclides )
    frac_by_z[nfp.first->atomicNumber] += nfp.second;

  double sum = 0.0;
  for( const auto &zf : frac_by_z )
    sum += zf.second;
  if( sum <= 0.0 )
    throw runtime_error( "Material '" + mat.name + "' has no composition." );

  for( const auto &zf : frac_by_z )
  {
    if( (zf.first < 1) || (zf.first > ceelo::kMaxZ) )
      throw runtime_error( "Material '" + mat.name + "' contains an element"
                           " (Z=" + std::to_string(zf.first) + ") the Monte"
                           " Carlo has no cross-section data for." );
    ceelo::MaterialComponent c;
    c.Z = static_cast<uint8_t>( zf.first );
    c.mass_fraction = zf.second / sum;
    spec.composition.push_back( c );
  }

  return spec;
}//to_ceelo_material(...)


ceelo::MaterialSpec toCeeloMaterial( const AngleMaterial &mat,
                                     const SandiaDecay::SandiaDecayDataBase *db )
{
  if( !db )
    throw runtime_error( "toCeeloMaterial: no nuclide database." );

  if( mat.density_g_cm3 <= 0.0 )
    throw runtime_error( "Material '" + mat.name + "' has no density." );

  // Accumulate mass fractions by Z.  <elements> gives them directly; a
  //  <compound> gives atom counts, which become masses through the natural
  //  atomic mass; <compounds> are those, merged by their own mass fractions.
  map<int,double> frac_by_z;

  auto add = [&]( const string &symbol, const double mass ) {
    const SandiaDecay::Element * const el = db->element( symbol );
    if( !el )
      throw runtime_error( "Material '" + mat.name + "': '" + symbol
                           + "' is not an element." );
    frac_by_z[el->atomicNumber] += mass;
  };//add lambda

  for( const AngleElementFraction &ef : mat.elements )
    add( ef.symbol, ef.massFraction );

  for( const AngleCompound &cmp : mat.compounds )
  {
    map<int,double> cmp_mass;
    double cmp_total = 0.0;
    for( const AngleCompoundElement &ce : cmp.elements )
    {
      const SandiaDecay::Element * const el = db->element( ce.symbol );
      if( !el )
        throw runtime_error( "Material '" + mat.name + "': '" + ce.symbol
                             + "' is not an element." );
      const double mass = ce.atoms * formula_atomic_mass( *el );
      cmp_mass[el->atomicNumber] += mass;
      cmp_total += mass;
    }//for( const AngleCompoundElement &ce : cmp.elements )

    if( cmp_total <= 0.0 )
      continue;

    for( const auto &zm : cmp_mass )
      frac_by_z[zm.first] += cmp.massFraction * (zm.second / cmp_total);
  }//for( const AngleCompound &cmp : mat.compounds )

  double sum = 0.0;
  for( const auto &zf : frac_by_z )
    sum += zf.second;
  if( sum <= 0.0 )
    throw runtime_error( "Material '" + mat.name + "' has no composition." );

  ceelo::MaterialSpec spec;
  spec.name = mat.name;
  spec.density_g_per_cm3 = mat.density_g_cm3;
  for( const auto &zf : frac_by_z )
  {
    if( (zf.first < 1) || (zf.first > ceelo::kMaxZ) )
      throw runtime_error( "Material '" + mat.name + "' contains an element"
                           " (Z=" + std::to_string(zf.first) + ") the Monte"
                           " Carlo has no cross-section data for." );
    ceelo::MaterialComponent c;
    c.Z = static_cast<uint8_t>( zf.first );
    c.mass_fraction = zf.second / sum;
    spec.composition.push_back( c );
  }

  return spec;
}//toCeeloMaterial(...)


TransferAnchor transferAnchorForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ceelo::GeometryDescriptor &geom,
                      const double override_ref_distance_cm )
{
  if( !drf || !drf->isValid() )
    throw runtime_error( "transferAnchorForDrf: invalid detector response." );

  if( drf->isFixedGeometry() )
    throw runtime_error( "transferAnchorForDrf: a fixed-geometry efficiency"
                         " has no source-detector geometry to transfer." );

  if( drf->hasImportedGrid() )
    return gridTransferAnchor( *drf->ceeloResponse(), override_ref_distance_cm );

  TransferAnchor answer;

  // Preferred: the raw measured points, when they were all taken at one
  //  distance - they are the data the curve was fit to (design doc: anchor on
  //  raw points, not a pre-fit curve, when possible).
  const shared_ptr<const MeasuredDrfPoints> raw = drf->measuredPoints();
  if( raw && !raw->empty() )
  {
    vector<MeasuredEffPoint> pts;
    for( const MeasuredEffPoint &p : raw->points() )
    {
      if( (p.distance > 0.0f) && (p.efficiency > 0.0f) && (p.energy > 0.0f) )
        pts.push_back( p );
    }

    if( pts.size() >= 2 )
    {
      // Reference distance: the user's override, else the distance most points were taken at
      //  (so most of them transfer with a ratio of exactly one).
      double d_ref_cm = override_ref_distance_cm;
      if( d_ref_cm <= 0.0 )
      {
        map<long,size_t> counts;  //keyed on 0.1 mm to merge float noise
        for( const MeasuredEffPoint &p : pts )
          counts[ std::lround( 100.0 * p.distance / PhysicalUnits::cm ) ] += 1;
        size_t best = 0;
        for( const auto &c : counts )
        {
          if( c.second > best )
          {
            best = c.second;
            d_ref_cm = 0.01 * c.first;
          }
        }
      }//if( d_ref_cm <= 0.0 )

      // Points at other distances are transferred to the reference distance through the geometry
      //  kernel ratio - the same physics the response applies at query time.
      {
        std::unique_ptr<GeometryKernel> kernel;
        for( MeasuredEffPoint &p : pts )
        {
          const double d_cm = p.distance / PhysicalUnits::cm;
          if( fabs(d_cm - d_ref_cm) <= 0.01*d_ref_cm )
            continue;
          if( !kernel )
            kernel.reset( new GeometryKernel( geom ) );
          const double k_i = kernel->kernel( p.energy, d_cm );
          const double k_ref = kernel->kernel( p.energy, d_ref_cm );
          if( (k_i > 0.0) && (k_ref > 0.0) )
            p.efficiency = static_cast<float>( p.efficiency * k_ref / k_i );
        }//for( MeasuredEffPoint &p : pts )
      }

      sort( begin(pts), end(pts),
            []( const MeasuredEffPoint &a, const MeasuredEffPoint &b ){
              return a.energy < b.energy;
            } );

      // Merge points at (nearly) the same energy - the anchor needs strictly
      //  ascending energies.  Inverse-variance weight when uncertainties are
      //  available, plain average otherwise.
      for( size_t i = 0; i < pts.size(); /* advanced inside */ )
      {
        size_t j = i + 1;
        while( (j < pts.size()) && (pts[j].energy < pts[i].energy + 0.01f) )
          ++j;

        double sum_w = 0.0, sum_weff = 0.0, num_zero_sig = 0.0, sum_eff = 0.0;
        for( size_t k = i; k < j; ++k )
        {
          const double fs = std::sqrt( pts[k].fracStatUncert*pts[k].fracStatUncert
                                       + pts[k].fracCertUncert*pts[k].fracCertUncert );
          const double sigma = fs * pts[k].efficiency;
          sum_eff += pts[k].efficiency;
          if( sigma > 0.0 )
          {
            sum_w += 1.0 / (sigma*sigma);
            sum_weff += pts[k].efficiency / (sigma*sigma);
          }else
          {
            num_zero_sig += 1.0;
          }
        }//for( size_t k = i; k < j; ++k )

        double eff, frac_sigma;
        if( num_zero_sig > 0.0 )
        {
          // Any zero-uncertainty point dominates an inverse-variance average.
          eff = sum_eff / double(j - i);
          frac_sigma = 0.0;
        }else
        {
          eff = sum_weff / sum_w;
          frac_sigma = 1.0 / ( std::sqrt(sum_w) * eff );
        }

        answer.curve.energies_keV.push_back( pts[i].energy );
        answer.curve.eff.push_back( eff );
        answer.curve.frac_sigma.push_back( frac_sigma );

        i = j;
      }//for( size_t i = 0; i < pts.size(); )

      if( answer.curve.energies_keV.size() >= 2 )
      {
        answer.ref_distance_cm = d_ref_cm;
        answer.curve_derived = false;
        return answer;
      }

      answer.curve = ceelo::AnchorCurve{};
    }//if( >= 2 points )
  }//if( raw && !raw->empty() )

  // Fallback: sample the fitted intrinsic curve and convert it to absolute
  //  efficiency at a single reference distance (MakeMcResponseForDrf::groundingPointsForDrf
  //  grounds a Monte-Carlo response on this same anchor -
  //  farFieldIntrinsicEfficiency() already backs any air attenuation out, so the
  //  reconstructed absolute efficiencies are in-vacuum, consistent with the
  //  transfer kernel).
  answer.curve_derived = true;

  // The anchor handed to the transfer must be a TRUE absolute efficiency at `d_ref_cm`:
  //  make_transfer_response forms eta(E) = anchor_eff(E) / K(E, q_ref) from the ray-traced
  //  kernel at that position, and every later query is eta(E) * K(E, q_target).  Any error in
  //  the anchor is therefore carried to every distance.
  //
  //  Below we reconstruct the anchor as (intrinsic curve) x (flat-disk solid angle at d_ref).
  //  That product is the absolute efficiency only in the FAR FIELD - "intrinsic" means per
  //  photon crossing the face, and close in the detection probability per crossing photon
  //  changes with the incidence-angle distribution, which is exactly what K models.  So the
  //  reference distance has to be a far field one; anchoring nearer bakes the near-field
  //  correction in backwards and leaves a constant offset everywhere else.  Anchoring a 3x3
  //  NaI at 50 cm made its absolute efficiency read ~11% high at any large distance, and the
  //  flat-disk model it came from is at its most trustworthy there.
  //
  //  The same far field DetectorPeakResponse::intrinsicEfficiencyEval and
  //  setLegacyEfficiencyFromResponse use - through the one shared definition below, so all
  //  three agree about what "intrinsic" means and cannot drift apart.
  double d_ref_cm = farFieldDistanceCm( geom );
  if( override_ref_distance_cm > 0.0 )
    d_ref_cm = override_ref_distance_cm;
  else if( (drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute)
           && (drf->absoluteEfficiencyDistance() > 0.0) )
  {
    // An absolute curve is a real measurement at a real distance - anchor there, not at
    //  infinity, since that value already includes whatever near-field behaviour it had.
    d_ref_cm = drf->absoluteEfficiencyDistance() / PhysicalUnits::cm;
  }

  double e_lo = drf->lowerEnergy(), e_hi = drf->upperEnergy();
  if( (e_lo <= 0.0) || (e_hi <= e_lo) )
  {
    e_lo = 59.0;
    e_hi = 2614.0;
  }
  e_lo = std::max( e_lo, 20.0 );

  // 16 log-spaced samples, plus flanking samples just either side of each
  //  crystal K-edge: eta(E) = eff/K jumps at an edge even for a smooth
  //  curve (K does), and the transfer segments - but does not add nodes at -
  //  the edges, so un-flanked edges would leave 0/1-node segments.
  const int n_samples = 16;
  vector<double> energies;
  for( int i = 0; i < n_samples; ++i )
    energies.push_back( e_lo * std::pow( e_hi/e_lo, double(i)/(n_samples-1) ) );

  for( const double edge : geom.crystal_k_edges( e_lo, e_hi ) )
  {
    const double below = edge * (1.0 - 1.0e-3), above = edge * (1.0 + 1.0e-3);
    if( (below > e_lo) && (above < e_hi) )
    {
      energies.push_back( below );
      energies.push_back( above );
    }
  }

  sort( begin(energies), end(energies) );
  energies.erase( unique( begin(energies), end(energies) ), end(energies) );

  const vector<double> cov = drf->efficiencyFracCovariance( energies );
  const size_t ne = energies.size();

  const double diam = drf->detectorDiameter();
  const double dist = d_ref_cm * PhysicalUnits::cm;
  const double frac_solid_angle = DetectorPeakResponse::fractionalSolidAngle(
                                      diam, dist + drf->detectorSetback() );

  for( size_t i = 0; i < ne; ++i )
  {
    const double intrinsic = drf->farFieldIntrinsicEfficiency( static_cast<float>(energies[i]) );
    if( intrinsic <= 0.0 )
      continue;

    double frac_sigma = sm_default_anchor_frac_sigma;
    if( cov.size() == ne*ne )
      frac_sigma = std::max( sm_min_anchor_frac_sigma, std::sqrt( std::max( 0.0, cov[i*ne + i] ) ) );

    answer.curve.energies_keV.push_back( energies[i] );
    answer.curve.eff.push_back( intrinsic * frac_solid_angle );
    answer.curve.frac_sigma.push_back( frac_sigma );
  }//for( size_t i = 0; i < ne; ++i )

  if( answer.curve.energies_keV.size() < 2 )
    throw runtime_error( "transferAnchorForDrf: fewer than two usable"
                         " efficiency points could be constructed." );

  answer.ref_distance_cm = d_ref_cm;

  return answer;
}//transferAnchorForDrf(...)


TransferAnchor gridTransferAnchor( const ceelo::DetectorResponse &grid, const double ref_distance_cm )
{
  TransferAnchor answer;
  answer.curve_derived = true;
  answer.ref_distance_cm = (ref_distance_cm > 0.0) ? ref_distance_cm
                                                   : DetEffG2kPar::gridReferenceDistanceCm( grid.descriptor );

  for( const ceelo::GroundingPoint &p : DetEffG2kPar::groundingPoints( grid, answer.ref_distance_cm ) )
  {
    answer.curve.energies_keV.push_back( p.energy_keV );
    answer.curve.eff.push_back( p.measured_eff );
    answer.curve.frac_sigma.push_back( p.frac_stat_sigma );
  }

  if( answer.curve.energies_keV.size() < 2 )
    throw runtime_error( "gridTransferAnchor: fewer than two usable efficiency points." );

  return answer;
}//gridTransferAnchor(...)


ceelo::AnchorCurve totalTransferAnchorForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const TransferAnchor &anchor )
{
  ceelo::AnchorCurve tot_curve;

  if( !drf || !drf->isValid() )
    return tot_curve;

  if( !drf->totalEfficiencyCurve() )
  {
    // A total the response characterizes, at the anchor's own position.  Without this an EFFTRAN
    //  rebuilt from such a DRF (e.g., in Act/Shield) would silently have no total at all, while
    //  the DRF itself says it has one.
    const shared_ptr<const ceelo::DetectorResponse> resp = drf->ceeloResponse();
    if( !resp || !resp->tot_eff.characterized() )
      return tot_curve;

    const double dist = anchor.ref_distance_cm * PhysicalUnits::cm;
    for( const double energy : anchor.curve.energies_keV )
    {
      const DetectorPeakResponse::EffEval tot
                        = drf->totalEfficiencyEval( static_cast<float>(energy), 0.0, 0.0, dist );
      if( tot.value > 0.0 )
      {
        tot_curve.energies_keV.push_back( energy );
        tot_curve.eff.push_back( tot.value );
      }
    }
    return tot_curve;
  }//if( !drf->totalEfficiencyCurve() )

  const double diam = drf->detectorDiameter();
  const double dist = anchor.ref_distance_cm * PhysicalUnits::cm;
  const double frac_solid_angle = DetectorPeakResponse::fractionalSolidAngle(
                                      diam, dist + drf->detectorSetback() );
  for( const double energy : anchor.curve.energies_keV )
  {
    const float tot = drf->totalIntrinsicEfficiency( static_cast<float>(energy) );
    if( tot > 0.0f )
    {
      tot_curve.energies_keV.push_back( energy );
      tot_curve.eff.push_back( tot * frac_solid_angle );
    }
  }

  return tot_curve;
}//totalTransferAnchorForDrf(...)


bool attachCurveTransferResponse( DetectorPeakResponse &drf )
{
  if( drf.ceeloResponse() )
    return false;   //already has support; a generated response is better than this one

  const shared_ptr<const ceelo::GeometryDescriptor> geom = drf.geometry();
  if( !geom || !drf.isValid() || drf.isFixedGeometry() )
    return false;

  try
  {
    // `transferAnchorForDrf` takes a shared_ptr; alias one that does not own `drf` - it only reads
    //  it, and does not outlive this call.
    const shared_ptr<const DetectorPeakResponse> drf_ptr( shared_ptr<const void>(), &drf );

    const TransferAnchor anchor = transferAnchorForDrf( drf_ptr, *geom, -1.0 );
    const ceelo::AnchorCurve tot_curve = totalTransferAnchorForDrf( drf_ptr, anchor );
    const shared_ptr<ceelo::DetectorResponse> resp
                    = makeTransferResponse( *geom, anchor, tot_curve, drf.name(),
                                            drf.efficiencyMultiple() );
    if( !resp )
      return false;

    drf.setCeeloResponse( resp );

    // The anchor was formed on the DRF's stated disk, whatever it is (a GADRAS Efficiency.csv's
    //  equal-area width, an imported diameter); put the stored curve on the active crystal face the
    //  response quotes its intrinsic against, which leaves the response and every far-field
    //  efficiency as they are.
    restateOnActiveFace( drf );

    return true;
  }catch( std::exception & )
  {
    // No usable anchor (too few points, a geometry the ray-tracer rejects, ...).  The detector is
    //  still perfectly good; it just keeps the flat-disk treatment it would have had anyway.
    return false;
  }
}//attachCurveTransferResponse(...)


std::shared_ptr<const DetectorPeakResponse> geometryModeledDrf(
                                        const std::shared_ptr<const DetectorPeakResponse> &drf )
{
  if( !drf || drf->ceeloResponse() || !drf->geometry() || !drf->isValid() || drf->isFixedGeometry() )
    return drf;

  // The hash covers the geometry and everything the transfer is anchored on.  A detector no transfer
  //  can be made for is remembered too (as null), so it is not retried on every call.
  typedef pair<uint64_t,shared_ptr<const DetectorPeakResponse>> Entry;
  static std::mutex s_mutex;
  static vector<Entry> s_cache;
  const size_t max_cached = 8;

  const uint64_t key = drf->hashValue();
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    for( const Entry &entry : s_cache )
    {
      if( entry.first == key )
        return entry.second ? entry.second : drf;
    }
  }

  shared_ptr<const DetectorPeakResponse> modeled;
  try
  {
    const shared_ptr<DetectorPeakResponse> copy = make_shared<DetectorPeakResponse>( *drf );
    if( attachCurveTransferResponse( *copy ) )
      modeled = copy;
  }catch( std::exception & )
  {
    modeled.reset();
  }

  // Another thread may have built this detector meanwhile: hand out its copy, so every caller
  //  shares one response.
  std::lock_guard<std::mutex> lock( s_mutex );
  for( const Entry &entry : s_cache )
  {
    if( entry.first == key )
      return entry.second ? entry.second : drf;
  }

  if( s_cache.size() >= max_cached )
    s_cache.erase( begin(s_cache) );
  s_cache.emplace_back( key, modeled );

  return modeled ? modeled : drf;
}//geometryModeledDrf(...)


std::shared_ptr<ceelo::DetectorResponse> makeTransferResponse(
                      const ceelo::GeometryDescriptor &geom,
                      const TransferAnchor &anchor,
                      const ceelo::AnchorCurve &tot_curve,
                      const std::string &detector_name,
                      const double efficiency_scale )
{
  if( anchor.curve.energies_keV.size() < 2 )
    throw runtime_error( "makeTransferResponse: need at least two anchor points." );
  if( !(efficiency_scale > 0.0) || !std::isfinite(efficiency_scale) )
    throw runtime_error( "makeTransferResponse: the efficiency scale must be finite and > 0." );

  // The kernel positions are in the crystal-face frame (z = 0 at the crystal face, source in front
  //  at negative z); the anchor distance is from the DETECTOR FACE, as every InterSpec distance is
  //  (see sourcePositionFromFace - the descriptor's reference_point is not consulted).
  const Eigen::Vector3d ref_pos = sourcePositionFromFace( geom, 0.0, 0.0, anchor.ref_distance_cm );

  ceelo::TransferResponseOptions opts;
  opts.detector_name = detector_name;
  opts.efficiency_scale = efficiency_scale;

  const ceelo::AnchorCurve * const tot_anchor
                       = (tot_curve.energies_keV.size() >= 2) ? &tot_curve : nullptr;

  return ceelo::make_transfer_response( geom, anchor.curve, ref_pos, tot_anchor, opts );
}//makeTransferResponse(...)


struct GeometryKernel::Impl
{
  ceelo::GeometryDescriptor geom;
  std::vector<std::unique_ptr<ceelo::Material>> owned;  //must outlive `geometry`
  std::unique_ptr<ceelo::Geometry> geometry;
  int n_rays;
  double a_cm;          //transverse half-extent: sets the far-field distance
  double footing_a_cm;  //radius of the disk the far-field intrinsic is quoted against
  std::map<long,ceelo::ApertureQuadrature> quads;  //keyed on micrometres of face distance

  const ceelo::ApertureQuadrature &quadrature( const double face_dist_cm )
  {
    const long key = std::lround( 1.0E4 * face_dist_cm );
    auto pos = quads.find( key );
    if( pos == end(quads) )
    {
      const Eigen::Vector3d src = sourcePositionFromFace( geom, 0.0, 0.0, face_dist_cm );
      pos = quads.emplace( key, ceelo::make_aperture_quadrature( *geometry, src, n_rays ) ).first;
    }
    return pos->second;
  }
};//struct GeometryKernel::Impl


GeometryKernel::GeometryKernel( const ceelo::GeometryDescriptor &geom, const int n_rays,
                                const double footing_diameter_cm )
  : m_impl( new Impl() )
{
  if( !geom.problems().empty() )
    throw runtime_error( "GeometryKernel: geometry has problems: "
                         + string(ceelo::to_string(geom.problems().front())) );
  m_impl->geom = geom;
  m_impl->geometry.reset( new ceelo::Geometry( geom.build_geometry( m_impl->owned ) ) );
  m_impl->n_rays = std::max( 64, n_rays );
  m_impl->a_cm = geom.transverse_half_extent();
  m_impl->footing_a_cm = (footing_diameter_cm > 0.0) ? (0.5 * footing_diameter_cm) : activeFaceRadius( geom );
}//GeometryKernel(...)


GeometryKernel::~GeometryKernel()
{
}


double GeometryKernel::kernel( const double energy_keV, const double face_dist_cm )
{
  if( (energy_keV <= 0.0) || (face_dist_cm < 0.0) )
    throw runtime_error( "GeometryKernel::kernel: invalid energy or distance" );
  return m_impl->quadrature( face_dist_cm ).interaction_omega( energy_keV, ceelo::MuChoice::Total );
}//kernel(...)


double GeometryKernel::farFieldDistanceCm() const
{
  return std::max( 1000.0 * m_impl->a_cm, 100.0 );
}


double GeometryKernel::intrinsicFactor( const double energy_keV, const double face_dist_cm )
{
  const double d_far = farFieldDistanceCm();
  const double k_far = kernel( energy_keV, d_far );
  if( k_far <= 0.0 )
    throw runtime_error( "GeometryKernel::intrinsicFactor: zero far-field kernel" );
  const double omega_far = ceelo::disk_solid_angle_fraction( d_far, m_impl->footing_a_cm );
  return kernel( energy_keV, face_dist_cm ) * omega_far / k_far;
}//intrinsicFactor(...)


double GeometryKernel::intrinsicFactorDistanceSlope( const double energy_keV, const double face_dist_cm )
{
  const double delta = std::max( 0.05, 1.0E-3 * face_dist_cm );  //cm
  const double lo = std::max( 0.0, face_dist_cm - delta );
  const double hi = face_dist_cm + delta;
  const double g_lo = intrinsicFactor( energy_keV, lo );
  const double g_hi = intrinsicFactor( energy_keV, hi );
  if( (g_lo <= 0.0) || (g_hi <= 0.0) )
    return 0.0;
  return log( g_hi / g_lo ) / (hi - lo);
}//intrinsicFactorDistanceSlope(...)


std::vector<double> farFieldIntrinsicFactors( const ceelo::GeometryDescriptor &geom,
                                              const std::vector<double> &energies_keV,
                                              const std::vector<double> &face_dist_cm,
                                              const int n_rays )
{
  if( energies_keV.size() != face_dist_cm.size() )
    throw runtime_error( "farFieldIntrinsicFactors: energies and distances must be parallel" );
  GeometryKernel kernel( geom, n_rays );
  vector<double> answer( energies_keV.size() );
  for( size_t i = 0; i < energies_keV.size(); ++i )
    answer[i] = kernel.intrinsicFactor( energies_keV[i], face_dist_cm[i] );
  return answer;
}//farFieldIntrinsicFactors(...)


std::vector<double> farFieldIntrinsicFactorDistanceSlopes( const ceelo::GeometryDescriptor &geom,
                                              const std::vector<double> &energies_keV,
                                              const std::vector<double> &face_dist_cm,
                                              const int n_rays )
{
  if( energies_keV.size() != face_dist_cm.size() )
    throw runtime_error( "farFieldIntrinsicFactorDistanceSlopes: energies and distances must be parallel" );
  GeometryKernel kernel( geom, n_rays );
  vector<double> answer( energies_keV.size() );
  for( size_t i = 0; i < energies_keV.size(); ++i )
    answer[i] = kernel.intrinsicFactorDistanceSlope( energies_keV[i], face_dist_cm[i] );
  return answer;
}//farFieldIntrinsicFactorDistanceSlopes(...)


TransferAnchor curveAnchorWithCovarianceForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ceelo::GeometryDescriptor &geom,
                      const double ref_distance_cm )
{
  if( !drf || !drf->isValid() )
    throw runtime_error( "curveAnchorWithCovarianceForDrf: invalid detector response." );

  if( drf->isFixedGeometry() )
    throw runtime_error( "curveAnchorWithCovarianceForDrf: a fixed-geometry efficiency"
                         " has no source-detector geometry to transfer." );

  if( drf->hasImportedGrid() )
    return gridTransferAnchor( *drf->ceeloResponse(), ref_distance_cm );

  double e_lo = drf->lowerEnergy(), e_hi = drf->upperEnergy();
  if( (e_lo <= 0.0) || (e_hi <= e_lo) )
  {
    e_lo = 59.0;
    e_hi = 2614.0;
  }
  e_lo = std::max( e_lo, 20.0 );

  // Dense log-spaced samples plus flanks either side of each crystal K-edge (the transfer's eta
  //  interpolant is segmented at the edges but gets nodes only at anchor energies).
  const int n_samples = 24;
  vector<double> energies;
  for( int i = 0; i < n_samples; ++i )
    energies.push_back( e_lo * std::pow( e_hi/e_lo, double(i)/(n_samples-1) ) );

  for( const double edge : geom.crystal_k_edges( e_lo, e_hi ) )
  {
    const double below = edge * (1.0 - 1.0e-3), above = edge * (1.0 + 1.0e-3);
    if( (below > e_lo) && (above < e_hi) )
    {
      energies.push_back( below );
      energies.push_back( above );
    }
  }

  sort( begin(energies), end(energies) );
  energies.erase( unique( begin(energies), end(energies) ), end(energies) );

  // Absolute efficiency at the reference distance, through the kernel: eta(E)*K(E,d_ref) with
  //  eta pinned so the far-field intrinsic efficiency is the DRF's curve (see GeometryKernel) -
  //  quoted against the disk the curve is: the DRF's own stated diameter, which is what its
  //  flat-disk evaluation multiplies back in.
  const double footing_diam_cm = drf->detectorDiameter() / PhysicalUnits::cm;
  GeometryKernel kernel( geom, 2048, footing_diam_cm );
  const double d_far = kernel.farFieldDistanceCm();
  double d_ref = (ref_distance_cm > 0.0) ? ref_distance_cm : d_far;

  // An absolute curve is a real measurement at a real distance: anchor there, on the flat-disk
  //  value that reproduces it exactly, as #transferAnchorForDrf does - not on a far-field
  //  reconstruction carried back in through the kernel.
  const bool at_abs_distance = (ref_distance_cm <= 0.0)
                    && (drf->geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldAbsolute)
                    && (drf->absoluteEfficiencyDistance() > 0.0);
  if( at_abs_distance )
    d_ref = drf->absoluteEfficiencyDistance() / PhysicalUnits::cm;
  const double abs_solid_angle = at_abs_distance
               ? DetectorPeakResponse::fractionalSolidAngle( drf->detectorDiameter(),
                                    drf->absoluteEfficiencyDistance() + drf->detectorSetback() )
               : 0.0;

  TransferAnchor answer;
  answer.curve_derived = true;
  answer.ref_distance_cm = d_ref;

  vector<size_t> kept;  //indices into `energies` that made it into the anchor
  for( size_t i = 0; i < energies.size(); ++i )
  {
    const double intrinsic = drf->farFieldIntrinsicEfficiency( static_cast<float>(energies[i]) );
    if( (intrinsic <= 0.0) || std::isnan(intrinsic) || std::isinf(intrinsic) )
      continue;
    const double g = at_abs_distance ? abs_solid_angle : kernel.intrinsicFactor( energies[i], d_ref );
    if( g <= 0.0 )
      continue;
    answer.curve.energies_keV.push_back( energies[i] );
    answer.curve.eff.push_back( intrinsic * g );
    kept.push_back( i );
  }//for( size_t i = 0; i < energies.size(); ++i )

  const size_t ne = kept.size();
  if( ne < 2 )
    throw runtime_error( "curveAnchorWithCovarianceForDrf: fewer than two usable"
                         " efficiency points could be constructed." );

  // The curve's own covariance (coefficient covariance propagated, or node covariance) - read
  //  from the curve, not the DRF, so an already attached response cannot intercept it.
  vector<double> cov;
  const shared_ptr<const DetectorEfficiencyCurve> curve = drf->efficiencyCurve();
  if( curve )
    cov = curve->fracCovariance( answer.curve.energies_keV );

  bool cov_usable = (cov.size() == ne*ne);
  for( size_t i = 0; cov_usable && (i < ne); ++i )
    cov_usable = (cov[i*ne + i] > 0.0) && !std::isnan(cov[i*ne + i]) && !std::isinf(cov[i*ne + i]);

  if( cov_usable )
  {
    answer.curve.frac_cov = cov;
  }else
  {
    // No usable covariance: fall back to per-point sigmas, as transferAnchorForDrf
    answer.curve.frac_sigma.assign( ne, sm_default_anchor_frac_sigma );
    if( cov.size() == ne*ne )
      for( size_t i = 0; i < ne; ++i )
        answer.curve.frac_sigma[i] = std::max( sm_min_anchor_frac_sigma, std::sqrt( std::max( 0.0, cov[i*ne + i] ) ) );
  }

  // Raw points, for provenance / re-grounding
  const shared_ptr<const MeasuredDrfPoints> raw = drf->measuredPoints();
  if( raw )
  {
    for( const MeasuredEffPoint &p : raw->points() )
    {
      if( (p.distance < 0.0f) || (p.efficiency <= 0.0f) )
        continue;
      ceelo::GroundingPoint gp;
      gp.energy_keV = p.energy;
      gp.measured_eff = p.efficiency;
      gp.frac_stat_sigma = p.fracStatUncert;
      gp.frac_cert_sigma = p.fracCertUncert;
      gp.source_key = p.sourceKey;
      gp.distance_cm = p.distance / PhysicalUnits::cm;
      gp.cos_theta = 1.0;
      answer.curve.points.push_back( std::move(gp) );
    }
  }//if( raw )

  return answer;
}//curveAnchorWithCovarianceForDrf(...)


double farFieldDistanceCm( const ceelo::GeometryDescriptor &gd )
{
  return std::max( 1000.0 * gd.transverse_half_extent(), 100.0 );
}//farFieldDistanceCm(...)


unsigned monteCarloThreadCount()
{
  const unsigned num_cores = std::thread::hardware_concurrency();
  if( num_cores >= 8 )
    return num_cores - 2;
  if( num_cores >= 2 )
    return num_cores - 1;
  return 1;
}//monteCarloThreadCount()


std::pair<double,double> monteCarloEnergyRange( const std::vector<double> &point_energies_keV,
                                                const double spectrum_max_keV )
{
  const double floor_keV = 10.0, ceiling_keV = 10000.0;  //ceelo::MuTable::sample's default span

  double low = 20.0, high = 3000.0;
  for( const double energy : point_energies_keV )
  {
    if( !(energy > 0.0) || !std::isfinite(energy) )
      continue;
    low = std::min( low, 0.9*energy );
    high = std::max( high, 1.25*energy );
  }

  if( (spectrum_max_keV > 0.0) && std::isfinite(spectrum_max_keV) )
    high = std::max( high, 1.1*spectrum_max_keV );

  return { std::max( low, floor_keV ), std::min( high, ceiling_keV ) };
}//monteCarloEnergyRange(...)


void setMonteCarloEnergyGrid( ceelo::GenerationOptions &opts, const ceelo::GeometryDescriptor &gd,
                              const double e_min_keV, const double e_max_keV )
{
  if( !(e_min_keV > 0.0) || !(e_max_keV > e_min_keV) || !std::isfinite(e_max_keV) )
    throw runtime_error( "setMonteCarloEnergyGrid: invalid energy range." );

  // The generator's default grids: 40 backbone and 9 shape energies, log-spaced over 35-3000 keV.
  const double default_span = std::log( 3000.0 / 35.0 );
  const double backbone_step = default_span / 39.0;   //ln-E spacing: 8.76 per e-fold
  const double shape_step = default_span / 8.0;       //1.744x apart
  const double coarse_step = 1.0 / 3.0;               //3 per e-fold

  const double fine_hi = std::max( e_min_keV, std::min( e_max_keV, sm_monteCarloCoarseAboveKeV ) );

  // From `lo` to `hi` (both exactly), evenly in ln-E, no more than `step` apart.
  const auto log_grid = []( const double lo, const double hi, const double step, vector<double> &out ){
    const double span = std::log( hi / lo );
    const int n = std::max( 1, static_cast<int>( std::ceil( span / step - 1.0E-9 ) ) );
    for( int i = 0; i <= n; ++i )
      out.push_back( (i == 0) ? lo : ((i == n) ? hi : (lo * std::exp( span * i / n ))) );
  };

  // Sorted, with energies within a part in a million merged.
  const auto sorted_unique = []( vector<double> &v ){
    std::sort( begin(v), end(v) );
    v.erase( std::unique( begin(v), end(v), []( double a, double b ){ return (b - a) < 1.0E-6*a; } ),
             end(v) );
  };

  const vector<double> edges = gd.crystal_k_edges( e_min_keV, e_max_keV );

  vector<double> backbone;
  if( fine_hi > e_min_keV )
    log_grid( e_min_keV, fine_hi, backbone_step, backbone );
  if( e_max_keV > fine_hi )
    log_grid( fine_hi, e_max_keV, coarse_step, backbone );

  // Just above a K-edge eta can change fast: a CZT with a 0.2 mm (CZT) dead layer loses 6x at the
  //  Cd edge, which raises the share of photons scattered in through its bare sides, so eta falls
  //  from 1.5 to 1.08 within 5% of the edge - 14% off at +1% with no points there, 4.6% with them
  //  at 1, 2.5 and 5%.  These on-axis points take seconds each.
  for( const double edge : edges )
  {
    for( const double f : { 1.003, 1.006, 1.01, 1.017, 1.025, 1.035, 1.05 } )
    {
      if( (edge * f) < e_max_keV )
        backbone.push_back( edge * f );
    }
  }
  sorted_unique( backbone );

  vector<double> shapes;
  if( fine_hi > e_min_keV )
    log_grid( e_min_keV, fine_hi, shape_step, shapes );
  else
    shapes.push_back( e_min_keV );
  for( const double edge : edges )
  {
    if( (edge * 1.003) < fine_hi )
      shapes.push_back( edge * 1.003 );  //the generator snaps it to the edge's upper flank
  }
  sorted_unique( shapes );

  opts.e_min_keV = e_min_keV;
  opts.e_max_keV = e_max_keV;
  opts.backbone_energies_keV = backbone;
  opts.shape_energy_targets_keV = shapes;
  opts.n_energy_scan = static_cast<int>( backbone.size() );
  opts.n_shape_energies = static_cast<int>( shapes.size() );
  // A cap only: the interpolation tolerance decides how many are kept (the edge flanks count too).
  opts.n_energy_nodes = static_cast<int>( backbone.size() + 2 * edges.size() );

  // 8 knots over the default span, the coarse part counting half.
  const double knot_span = std::log( fine_hi / e_min_keV ) + 0.5 * std::log( e_max_keV / fine_hi );
  opts.n_tot_b_knots = std::max( 2, static_cast<int>( std::lround( 1.0 + 7.0 * knot_span / default_span ) ) );

  opts.coarse_above_keV = (e_max_keV > sm_monteCarloCoarseAboveKeV) ? sm_monteCarloCoarseAboveKeV : 0.0;
  opts.coarse_precision = 0.01;

  opts.skip_transmission_below = 1.0E-3;
  opts.guarded_shape_blend = true;
  opts.mu_edge_flank_rel = 1.0E-5;
}//setMonteCarloEnergyGrid(...)


Eigen::Vector3d farFieldSourcePosition( const ceelo::GeometryDescriptor &gd )
{
  return sourcePositionFromFace( gd, 0.0, 0.0, farFieldDistanceCm( gd ) );
}//farFieldSourcePosition(...)


double farFieldActiveFaceSolidAngle( const ceelo::GeometryDescriptor &gd )
{
  return ceelo::disk_solid_angle_fraction( farFieldDistanceCm( gd ), activeFaceRadius( gd ) );
}//farFieldActiveFaceSolidAngle(...)


Eigen::Vector3d sourcePositionFromFace( const ceelo::GeometryDescriptor &gd,
                                        const double theta_rad, const double phi_rad,
                                        const double dist_from_face_cm )
{
  // The arithmetic DetectorResponse::query_position applies for an EndcapFront descriptor, applied
  //  unconditionally: the face is one endcap offset in front of the crystal face, so a source
  //  `dist` from the face sits `dist + offset` from the crystal-face origin.
  Eigen::Vector3d pos = ceelo::source_position( dist_from_face_cm, std::cos(theta_rad), phi_rad );
  pos.z() -= gd.endcap_front_offset_cm();
  return pos;
}//sourcePositionFromFace(...)


ceelo::GroundingOptions measuredPointGroundingOptions()
{
  ceelo::GroundingOptions options;
  options.estimate_line_scatter = true;
  options.min_line_frac_sigma = 0.0025;
  options.max_line_frac_sigma = 0.025;
  options.outlier_z = 3.0;
  return options;
}//measuredPointGroundingOptions()


std::vector<ceelo::GroundingPoint> groundingPoints( const std::vector<MeasuredEffPoint> &points )
{
  std::vector<ceelo::GroundingPoint> answer;
  for( const MeasuredEffPoint &p : points )
  {
    if( (p.distance < 0.0f) || (p.efficiency <= 0.0f) )
      continue;  //fixed-geometry or invalid points can not ground a geometry model

    ceelo::GroundingPoint gp;
    gp.energy_keV = p.energy;
    gp.measured_eff = p.efficiency;
    gp.frac_stat_sigma = p.fracStatUncert;
    gp.frac_cert_sigma = p.fracCertUncert;
    gp.source_key = p.sourceKey;
    gp.distance_cm = p.distance / PhysicalUnits::cm;  //from the face; see groundResponseToFacePoints
    gp.cos_theta = 1.0;  //Make Detector Response sources are on-axis
    answer.push_back( std::move(gp) );
  }//for( const MeasuredEffPoint &p : points )

  return answer;
}//groundingPoints(...)


void groundResponseToFacePoints( ceelo::DetectorResponse &response,
                                 std::vector<ceelo::GroundingPoint> points,
                                 const bool curve_derived,
                                 const ceelo::GroundingOptions &options )
{
  response.grounding = ceelo::GroundingBlock();

  // A point where nothing reaches the crystal - its kernel underflows to 0 (e.g. ~1 cm of lead at
  //  15 keV) - has a zero model, so says nothing about k = measured / model; k there comes from its
  //  neighbours.
  const ceelo::GeometryDescriptor &gd = response.descriptor;
  vector<ceelo::GroundingPoint> usable;
  for( ceelo::GroundingPoint &p : points )
  {
    const double theta = std::acos( std::min( std::max( p.cos_theta, -1.0 ), 1.0 ) );
    const double phi = p.phi_deg * PhysicalUnits::pi / 180.0;
    const Eigen::Vector3d pos = sourcePositionFromFace( gd, theta, phi, p.distance_cm );
    p.model_eff = response.eps_fep_at( p.energy_keV, pos ).value;
    if( (p.model_eff > 0.0) && std::isfinite( p.model_eff ) )
      usable.push_back( std::move(p) );
  }

  if( usable.empty() )
    throw std::runtime_error( "the Monte-Carlo geometry passes no photons to its crystal at any"
                              " energy it would be grounded at." );

  ceelo::ResponseGenerator::ground_to_points( response, std::move(usable), curve_derived, options );
}//groundResponseToFacePoints(...)


Eigen::Vector3d detectorFacePosition( const ceelo::GeometryDescriptor &gd )
{
  return Eigen::Vector3d( 0.0, 0.0, -gd.endcap_front_offset_cm() );
}//detectorFacePosition(...)


double faceDistanceFromCrystalOrigin( const ceelo::GeometryDescriptor &gd, const double d_crystal_cm )
{
  return std::max( 0.0, d_crystal_cm - gd.endcap_front_offset_cm() );
}//faceDistanceFromCrystalOrigin(...)


const char *geometryProblemMsgId( const ceelo::GeometryProblem problem )
{
  switch( problem )
  {
    case ceelo::GeometryProblem::DimensionsMissing:     return "dgi-err-dims";
    case ceelo::GeometryProblem::CrystalMaterialMissing: return "dgi-err-crystal";
    case ceelo::GeometryProblem::DeadLayerNotFinite:   return "dgi-err-dead-invalid";
    case ceelo::GeometryProblem::DeadLayerTooThick:    return "dgi-err-dead-thick";
    case ceelo::GeometryProblem::BulletOnNonCylinder:  return "dgi-err-bullet-shape";
    case ceelo::GeometryProblem::BulletNotFinite:       return "dgi-err-bullet-invalid";
    case ceelo::GeometryProblem::BulletTooWide:         return "dgi-err-bullet-wide";
    case ceelo::GeometryProblem::BulletTooLong:         return "dgi-err-bullet-long";
    case ceelo::GeometryProblem::BulletNoDeadLayerRoom: return "dgi-err-bullet-dead";
    case ceelo::GeometryProblem::BoreOnNonCylinder:     return "dgi-err-bore-shape";
    case ceelo::GeometryProblem::BoreNotFinite:         return "dgi-err-bore-invalid";
    case ceelo::GeometryProblem::BoreTooWide:           return "dgi-err-bore-size";
    case ceelo::GeometryProblem::BoreTooDeep:           return "dgi-err-bore-size";
    case ceelo::GeometryProblem::BoreTipTooBlunt:       return "dgi-err-bore-round";
    case ceelo::GeometryProblem::BoreOutsideFillet:     return "dgi-err-bore-fillet";
    case ceelo::GeometryProblem::BoreInsideDeadLayer:   return "dgi-err-bore-dead";
    case ceelo::GeometryProblem::LayerInvalid:          return "dgi-err-layer-invalid";
    case ceelo::GeometryProblem::AperturePlateInvalid:  return "dgi-err-aperture-plate";
    case ceelo::GeometryProblem::MaterialInvalid:       return "dgi-err-material-invalid";
  }//switch( problem )

  assert( 0 );  //a GeometryProblem was added without a message for it
  return "dgi-err-bore-size";
}//geometryProblemMsgId(...)


void relaxGeometryFeatures( ceelo::GeometryDescriptor &gd,
                            std::vector<std::string> &warnings )
{
  const std::vector<ceelo::GeometryProblem> problems = gd.problems();

  bool drop_fillet = false, drop_round_tip = false;
  for( const ceelo::GeometryProblem problem : problems )
  {
    switch( problem )
    {
      case ceelo::GeometryProblem::BulletOnNonCylinder:
      case ceelo::GeometryProblem::BulletNotFinite:
      case ceelo::GeometryProblem::BulletTooWide:
      case ceelo::GeometryProblem::BulletTooLong:
      case ceelo::GeometryProblem::BulletNoDeadLayerRoom:
      case ceelo::GeometryProblem::BoreOutsideFillet:
        drop_fillet = true;
        break;

      case ceelo::GeometryProblem::BoreTipTooBlunt:
        drop_round_tip = true;
        break;

      // Everything else is about the crystal, bore, dead layer or layers themselves,
      //  which we won't silently rewrite - left for the caller to report.
      case ceelo::GeometryProblem::DimensionsMissing:
      case ceelo::GeometryProblem::CrystalMaterialMissing:
      case ceelo::GeometryProblem::DeadLayerNotFinite:
      case ceelo::GeometryProblem::DeadLayerTooThick:
      case ceelo::GeometryProblem::BoreOnNonCylinder:
      case ceelo::GeometryProblem::BoreNotFinite:
      case ceelo::GeometryProblem::BoreTooWide:
      case ceelo::GeometryProblem::BoreTooDeep:
      case ceelo::GeometryProblem::BoreInsideDeadLayer:
      case ceelo::GeometryProblem::LayerInvalid:
      case ceelo::GeometryProblem::AperturePlateInvalid:
      case ceelo::GeometryProblem::MaterialInvalid:
        break;
    }//switch( problem )
  }//for( const ceelo::GeometryProblem problem : problems )

  if( drop_fillet && (gd.bullet_radius_cm != 0.0) )
  {
    char msg[256];
    snprintf( msg, sizeof(msg), "The crystal's %.3g cm front-edge bulletizing radius"
              " doesn't fit this crystal, so a sharp front edge was used instead.",
              gd.bullet_radius_cm );
    warnings.push_back( msg );
    gd.bullet_radius_cm = 0.0;
  }//if( drop_fillet && ... )

  if( drop_round_tip && gd.bore && gd.bore->rounded_tip )
  {
    warnings.push_back( "The bore hole is shallower than it is wide, so its rounded"
                        " tip couldn't be modeled; a flat-bottomed bore was used." );
    gd.bore->rounded_tip = false;
  }//if( drop_round_tip && ... )

#if( PERFORM_DEVELOPER_CHECKS )
  // Dropping the fillet can only remove problems, never add one, so one
  //  re-check confirms we're done; anything left is about the crystal, bore or
  //  dead layer, which we deliberately don't rewrite.
  {
    const std::vector<ceelo::GeometryProblem> remaining = gd.problems();
    for( const ceelo::GeometryProblem problem : remaining )
    {
      const bool is_feature = (problem == ceelo::GeometryProblem::BoreTipTooBlunt)
                              || (problem == ceelo::GeometryProblem::BoreOutsideFillet)
                              || (problem == ceelo::GeometryProblem::BulletTooWide)
                              || (problem == ceelo::GeometryProblem::BulletTooLong)
                              || (problem == ceelo::GeometryProblem::BulletNotFinite)
                              || (problem == ceelo::GeometryProblem::BulletOnNonCylinder)
                              || (problem == ceelo::GeometryProblem::BulletNoDeadLayerRoom);
      if( is_feature )
        log_developer_error( __func__, ("relaxGeometryFeatures left a droppable problem: "
                                        + std::string(ceelo::to_string(problem))).c_str() );
    }//for( const ceelo::GeometryProblem problem : remaining )
  }
#endif //PERFORM_DEVELOPER_CHECKS
}//relaxGeometryFeatures(...)


namespace
{
/** Throws, with a message for the user, if the geometry of an imported file can not be used, after what
 #relaxGeometryFeatures can leave out. */
void throwIfUnusable( const ceelo::GeometryDescriptor &gd )
{
  const std::vector<ceelo::GeometryProblem> problems = gd.problems();
  if( !problems.empty() )
    throw runtime_error( "The detector's geometry in the file can not be used: "
                         + string(ceelo::to_string(problems.front())) + "." );
}//throwIfUnusable(...)
}//namespace


ceelo::GeometryDescriptor buildAngleGeometry( const AngleOutxContents &contents,
                                              std::vector<std::string> &warnings )
{
  if( !contents.hasGeometry )
    throw runtime_error( "buildAngleGeometry: ANGLE file has no detector geometry." );

  // Some ANGLE detector types have no CeeLo shape at all (a well cavity, or a
  //  true-coaxial through-bore).  Approximating them as a solid or blind-bored
  //  cylinder is wrong exactly on-axis, where a transfer is anchored, so refuse
  //  and carry the reason - the fixed-geometry curve import still works.
  if( !contents.modeASupported )
    throw runtime_error( contents.modeAObstruction.empty()
                         ? string("buildAngleGeometry: this ANGLE detector cannot be"
                                  " represented as a Monte-Carlo geometry.")
                         : contents.modeAObstruction );

  const double radius_cm = contents.crystalRadius / PhysicalUnits::cm;
  const double length_cm = contents.crystalLength / PhysicalUnits::cm;
  if( (radius_cm <= 0.0) || (length_cm <= 0.0) )
    throw runtime_error( "buildAngleGeometry: non-positive crystal dimensions." );

  const shared_ptr<const MaterialDB> matDb = MaterialDB::initialized()
                                              ? MaterialDB::instance() : nullptr;
  const SandiaDecay::SandiaDecayDataBase * const nucDb = DecayDataBaseServer::database();

  // Resolve an ANGLE material to a CeeLo material spec, in order of authority:
  //
  //   1. an inline definition in the file (density + composition) is used as
  //      given - it needs no MaterialDB at all, and is what a user-defined
  //      ANGLE material always carries;
  //   2. otherwise the name is one of ANGLE's 19 predefined materials, or a
  //      trade name, and is mapped onto a MaterialDB entry;
  //   3. failing that, the name is tried as a chemical formula.
  //
  // The resulting MaterialSpec::name must be something the geometry form can
  //  re-resolve, so step 2/3 keep the resolved MaterialDB name.
  auto resolve_named = [&]( const string &angle_name, ceelo::MaterialSpec &out ) -> bool {
    if( angle_name.empty() || !matDb )
      return false;

    // ANGLE spelling -> MaterialDB name (see data/MaterialDataBase.txt).  ANGLE
    //  ships 19 predefined materials; the ones not listed here already resolve
    //  under their own name (Air, Beryllium, Brass, Copper, Magnesium, Nickel,
    //  Water, and the entries added for this import).
    // `MaterialDB::material()` already matches case-insensitively on the name, on
    //  a "Sym (name)" entry's symbol or parenthesised name, and on the
    //  description - so ANGLE's "Germanium", "Gold", "Air", "Beryllium",
    //  "Copper", "Magnesium", "Nickel" and "Water" all resolve unaided.  Only
    //  the spellings that differ by more than case need mapping.
    static const std::map<string,string> name_map = {
      { "aluminium",         "Aluminum" },      // the British spelling ANGLE uses
      { "aluminium oxide",   "Aluminum oxide" },
      { "carbon fiber",      "CFRP" },
      { "mylar/pet",         "Mylar" },
      { "pet",               "Mylar" },
      { "nai",               "sodium_iodide" },
      { "calcium carbonate", "calcium_carbonate" },
      { "magnesium oxide",   "magnesium_oxide" },
      // ANGLE's two generic trade names.  It does not publish their
      //  compositions, so stand in a common representative and say so; the
      //  user can correct the material in the geometry form.
      { "glass",             "pyrex_glass" },
      { "plastic",           "Polyethylene" },
    };

    const string key = SpecUtils::to_lower_ascii_copy( SpecUtils::trim_copy(angle_name) );
    const auto nit = name_map.find( key );
    const string name = (nit != end(name_map)) ? nit->second : angle_name;

    shared_ptr<const Material> mat;
    try { mat = matDb->material( name ); }catch( std::exception & ){}

    if( !mat )
    {
      // Last-resort chemical-formula fallback (each element an explicit count;
      //  density inline as "d=").
      try { mat = MaterialDB::materialFromChemicalFormula( name, nucDb ); }
      catch( std::exception & ){}
    }//if( !mat )

    if( !mat )
      return false;

    if( (key == "glass") || (key == "plastic") )
      warnings.push_back( "ANGLE does not publish a composition for its '" + angle_name
                          + "' material; '" + name + "' was used instead.  Change the"
                          " material if that is not what the sample was made of." );

    try { out = to_ceelo_material( *mat ); }
    catch( std::exception &e )
    {
      warnings.push_back( "Material '" + angle_name + "': " + string(e.what()) );
      return false;
    }
    return true;
  };//resolve_named lambda

  auto resolve = [&]( const AngleMaterial &material, ceelo::MaterialSpec &out ) -> bool {
    if( !material.isBareReference() )
    {
      try
      {
        out = toCeeloMaterial( material, nucDb );
        return true;
      }catch( std::exception &e )
      {
        warnings.push_back( "Material '" + material.name + "' as defined in the file could"
                            " not be used (" + string(e.what()) + "); falling back to its"
                            " name." );
      }
    }//if( !material.isBareReference() )

    return resolve_named( material.name, out );
  };//resolve lambda

  // A near-transparent spacer (rho ~ 1e-25, single H): preserves a layer's
  //  physical extent (and thus the crystal recess) while contributing ~zero
  //  attenuation.  MaterialDB-independent, so it works even with no DB.
  auto make_transparent = []() -> ceelo::MaterialSpec {
    ceelo::MaterialSpec s;
    s.name = "unresolved-spacer";
    s.density_g_per_cm3 = 1.0e-25;
    s.composition = { ceelo::MaterialComponent{ 1, 1.0 } };
    return s;
  };//make_transparent lambda

  ceelo::GeometryDescriptor gd;
  gd.set_dimensions( ceelo::CylinderDims{ radius_cm, length_cm } );
  gd.symmetry = ceelo::ResponseSymmetry::Axial;
  gd.reference_point = ceelo::ReferencePoint::EndcapFront;

  // Crystal material from the ANGLE detector type, using the same CeeLo built-ins
  //  the geometry form offers (so its Crystal combo matches the seeded name by
  //  `.name`).  ANGLE's eight types are all germanium or NaI; the substring
  //  match is kept only for a `type` string this version does not know, so a
  //  hand-edited CZT / LaBr3 file still lands on the right crystal.
  ceelo::Material crystalMat = ceelo::make_HPGe();
  switch( contents.detTypeEnum )
  {
    case AngleDetectorType::NaI:
    case AngleDetectorType::NaIWell:
      crystalMat = ceelo::make_NaI();
      break;

    case AngleDetectorType::ClosedEndCoaxHPGe:
    case AngleDetectorType::TrueCoaxHPGe:
    case AngleDetectorType::ClosedEndCoaxGeLi:
    case AngleDetectorType::OpenEndCoaxGeLi:
    case AngleDetectorType::PlanarLEPD:
    case AngleDetectorType::Well:
      break;  //HPGe

    case AngleDetectorType::Unknown:
      if( SpecUtils::icontains( contents.detType, "NaI" ) )
        crystalMat = ceelo::make_NaI();
      else if( SpecUtils::icontains( contents.detType, "CZT" )
               || SpecUtils::icontains( contents.detType, "CdZnTe" ) )
        crystalMat = ceelo::make_CZT();
      else if( SpecUtils::icontains( contents.detType, "LaBr" ) )
        crystalMat = ceelo::make_LaBr3();
      break;
  }//switch( contents.detTypeEnum )

  gd.crystal_material_index = static_cast<int>( gd.materials.size() );
  gd.materials.push_back( ceelo::MaterialSpec::from( crystalMat ) );

  // Front-edge bulletization: a quarter-torus fillet rounding off the outer
  //  front edge of the crystal.  Zero is a sharp 90-degree edge.
  gd.bullet_radius_cm = contents.bulletizingRadius / PhysicalUnits::cm;

  // Coaxial bore from the core; `rounded` means a round-tipped drill, so the
  //  closed end is a hemisphere of the bore radius (depth is to the apex).
  if( contents.hasCore && (contents.coreRadius > 0.0) && (contents.coreDepth > 0.0) )
  {
    gd.bore = ceelo::BoreHoleConfig{ contents.coreRadius / PhysicalUnits::cm,
                                     contents.coreDepth / PhysicalUnits::cm,
                                     contents.coreRounded };

    // The contact pin runs down the bore; CeeLo's bore is empty.  Usually a thin
    //  rod whose effect is negligible, but say so when it fills much of the bore.
    if( contents.contactPin.radius > (0.5 * contents.coreRadius) )
      warnings.push_back( "The detector's contact pin fills much of the crystal's bore"
                          " (radius " + SpecUtils::printCompact( contents.contactPin.radius
                                                        / PhysicalUnits::mm, 3 )
                          + " mm of " + SpecUtils::printCompact( contents.coreRadius
                                                        / PhysicalUnits::mm, 3 )
                          + " mm); the bore is modeled as empty, so its attenuation is"
                          " not accounted for." );
  }//if( a bore )

  // Dead layer (inactive Ge).  A thin implanted / Li-diffused contact reads as
  //  dead crystal, so fold it in; a thick contact of some other material is one
  //  of `layers` instead.  The back dead layer is a planar-detector thing.
  {
    double front = contents.deadLayerFront / PhysicalUnits::cm;
    double side = contents.deadLayerSide / PhysicalUnits::cm;
    const double back = contents.deadLayerBack / PhysicalUnits::cm;

    if( contents.contact.readsAsDeadCrystal )
    {
      front += contents.contact.front / PhysicalUnits::cm;
      side += contents.contact.side / PhysicalUnits::cm;
    }

    if( (front > 0.0) || (side > 0.0) || (back > 0.0) )
      gd.dead_layer = ceelo::DeadLayerConfig{ front, side, back };
  }

  // The concentric stack, innermost -> outermost, exactly as the file gives it:
  //  reflecting layer, housing, cryostat gap, antimicrophonic shield, endcap,
  //  window and coatings.  The user reviews / corrects the seeded geometry
  //  before generating a response.
  //
  //  A vacuum gap carries no material: CeeLo has no dedicated gap field, so it
  //  is represented by a near-transparent spacer ("galactic vacuum",
  //  rho ~ 1e-25).  That adds to endcap_front_offset_cm() - correctly recessing
  //  the crystal - while contributing ~zero attenuation.
  //
  //  Pieces behind the crystal (a NaI detector's optical coupling and
  //  photomultiplier tube) are approximated: a plate's axial thickness (coupling,
  //  PMT window) becomes a back plate directly behind the crystal, inside the
  //  housing; the PMT wall, a tube of unstated length, is dropped.  Either way a
  //  warning says so.  They matter for sources behind the detector, and for
  //  backscatter.
  vector<pair<ceelo::LayerSpec,double>> behind_plates;  //(layer, back thickness), crystal outward
  for( const AngleOutxContents::Layer &layer : contents.layers )
  {
    const double front = layer.front / PhysicalUnits::cm;
    const double side = layer.side / PhysicalUnits::cm;
    if( (front <= 0.0) && (side <= 0.0) )
      continue;

    if( layer.behindCrystal && ((front <= 0.0) || (side > 0.0)) )
    {
      warnings.push_back( "The detector's " + string(to_string(layer.role)) + " sits behind the"
                          " crystal, which is not modeled; it affects sources behind the"
                          " detector and backscatter, not the full-energy peak of sources in"
                          " front." );
      continue;
    }//if( a piece behind the crystal that is not a plate )

    const bool is_vacuum = (layer.role == AngleLayerRole::VacuumInner)
                           || (layer.role == AngleLayerRole::VacuumOuter);

    ceelo::MaterialSpec mspec;
    if( is_vacuum )
    {
      mspec = vacuumMaterialSpec();  //the same gap the geometry form makes for a blank material
    }else if( !resolve( layer.material, mspec ) )
    {
      // For an unresolvable material still insert a layer so the physical extent
      //  (and hence the crystal recess / endcap-front offset) is preserved; use a
      //  near-transparent spacer (rho ~ 1e-25) so it contributes ~zero
      //  attenuation.  This is MaterialDB-independent, so it works even when the
      //  named material cannot be resolved.
      warnings.push_back( "Material '" + layer.material.name + "' (the "
                          + to_string(layer.role) + ") unresolved; inserting a transparent"
                          " spacer to preserve its physical extent (its attenuation is NOT"
                          " modeled - please set the material)." );
      mspec = make_transparent();
    }//if( is_vacuum ) / else if( !resolve(...) )

    ceelo::LayerSpec spec;
    spec.material_index = static_cast<int>( gd.materials.size() );
    gd.materials.push_back( mspec );
    spec.z_start_cm = 0.0;
    spec.z_end_cm = length_cm;

    if( layer.behindCrystal )
    {
      // `front` is the plate's thickness along the axis.
      warnings.push_back( "The detector's " + string(to_string(layer.role)) + " sits behind the"
                          " crystal; it is approximated as a plate directly behind it." );
      behind_plates.emplace_back( spec, front );
      continue;
    }//if( layer.behindCrystal )

    spec.front_thickness_cm = front;
    spec.side_thickness_cm = side;
    gd.layers.push_back( spec );
  }//for( const AngleOutxContents::Layer &layer : contents.layers )

  // The plates go innermost, so the housing's side walls run on past them; giving each its back
  //  thickness moves everything outside it back by as much.
  for( size_t i = 0; i < behind_plates.size(); ++i )
    gd.layers.insert( gd.layers.begin() + i, behind_plates[i].first );
  for( size_t i = 0; i < behind_plates.size(); ++i )
    gd.set_layer_back_thickness_cm( i, behind_plates[i].second );

  // The fillet and the rounded bore tip are refinements on top of a plain
  //  cylinder; if this file's values can't be represented, drop them and keep
  //  the import rather than failing it.  Done last, since the fillet check
  //  needs the dead layer.
  relaxGeometryFeatures( gd, warnings );
  throwIfUnusable( gd );

#if( PERFORM_DEVELOPER_CHECKS )
  // Self-consistency check on the assembled endcap-front offset: since every
  //  front-stack element (vacuum gap, each endcap/window layer) is now always
  //  represented (unresolved materials become transparent spacers rather than
  //  being dropped), the descriptor's endcap_front_offset_cm() must equal the
  //  sum of front thicknesses parsed from the file.  A mismatch means a layer
  //  was silently lost - the bug class that collapsed the crystal recess and
  //  produced a flat ~20-30% efficiency error.
  //
  //  The inactive-Ge thickness is NOT part of this sum: it is carved out of the
  //  inside of the crystal, so it moves the active face, not the crystal face.
  //  The cryostat vacuum gap IS part of it, and arrives as one of `layers`.
  {
    double expect_front = 0.0;
    for( const AngleOutxContents::Layer &layer : contents.layers )
    {
      const double f = layer.front / PhysicalUnits::cm;
      if( (f > 0.0) && !layer.behindCrystal )
        expect_front += f;
    }
    const double got = gd.endcap_front_offset_cm();
    if( std::fabs( got - expect_front ) > (1.0e-4 + 1.0e-3*expect_front) )
    {
      char msg[256];
      snprintf( msg, sizeof(msg), "endcap_front_offset (%.4f cm) != sum of parsed"
                " front thicknesses (%.4f cm) - a front-stack layer was dropped.",
                got, expect_front );
      log_developer_error( __func__, msg );
    }
  }
#endif //PERFORM_DEVELOPER_CHECKS

  return gd;
}//buildAngleGeometry(...)


std::shared_ptr<DetectorPeakResponse> buildAngleSeedDrf(
                      const AngleOutxContents &contents )
{
  if( contents.referencePoints.size() < 2 )
    throw runtime_error( "buildAngleSeedDrf: need at least two reference points." );

  const double diameter = 2.0 * contents.crystalRadius;      // PhysicalUnits
  const double dist = contents.referenceDistanceCm * PhysicalUnits::cm;
  if( (diameter <= 0.0) || (dist <= 0.0) )
    throw runtime_error( "buildAngleSeedDrf: non-positive crystal diameter or"
                         " reference distance." );

  vector<DetectorPeakResponse::EnergyEffPoint> effpts;
  vector<MeasuredEffPoint> measpts;
  for( const pair<float,float> &ep : contents.referencePoints )
  {
    if( (ep.first <= 0.0f) || (ep.second <= 0.0f) )
      continue;

    DetectorPeakResponse::EnergyEffPoint e;
    e.energy = ep.first;
    e.efficiency = ep.second;
    effpts.push_back( e );

    MeasuredEffPoint m;
    m.energy = ep.first;
    m.efficiency = ep.second;
    m.distance = static_cast<float>( dist );
    measpts.push_back( m );
  }//for( const pair<float,float> &ep : contents.referencePoints )

  if( effpts.size() < 2 )
    throw runtime_error( "buildAngleSeedDrf: fewer than two positive reference"
                         " points." );

  auto drf = make_shared<DetectorPeakResponse>();
  drf->setEfficiencyPoints( effpts, static_cast<float>(diameter), dist,
                        DetectorPeakResponse::EffGeometryType::FarFieldAbsolute );
  drf->setName( contents.detName.empty() ? string("ANGLE detector") : contents.detName );
  if( !contents.detDescription.empty() )
    drf->setDescription( contents.detDescription );

  auto meas = make_shared<MeasuredDrfPoints>();
  meas->setPoints( measpts );
  drf->setMeasuredPoints( meas );

  return drf;
}//buildAngleSeedDrf(...)


//=========================== GADRAS Detector.dat =============================

namespace
{
  /** Minimum geometric thickness for a synthesized generic attenuator, cm.

   Only reached when GADRAS gives no setback to divide up (4 of the 13 shipped
   generic detectors).  Kept small so it perturbs the solid angle negligibly;
   the cost is that the resulting shell is very dense, and therefore too opaque
   for rays crossing it at a grazing angle.
   */
  const double sm_min_generic_layer_cm = 1.0e-3;

  /** Parses one element symbol + optional atom count out of `text` at `pos`.
   Handles "Cs", "I2", "Cd0.96" and "[H2]" (an isotope, folded onto H).
   Returns false at the end of the string.
   */
  bool next_gadras_term( const string &text, size_t &pos,
                         string &symbol, double &atoms )
  {
    while( (pos < text.size()) && std::isspace( static_cast<unsigned char>(text[pos]) ) )
      pos += 1;

    if( pos >= text.size() )
      return false;

    symbol.clear();
    atoms = 1.0;

    if( text[pos] == '[' )
    {
      // An isotope, e.g. "[H2]" - the element symbol, then a mass number we
      //  drop (the cross sections are per-element).
      const size_t close = text.find( ']', pos );
      if( close == string::npos )
        throw runtime_error( "unmatched '[' in '" + text + "'" );

      const string inside = text.substr( pos + 1, close - pos - 1 );
      size_t i = 0;
      while( (i < inside.size()) && std::isalpha( static_cast<unsigned char>(inside[i]) ) )
        i += 1;
      symbol = inside.substr( 0, i );
      pos = close + 1;
    }else
    {
      if( !std::isupper( static_cast<unsigned char>(text[pos]) ) )
        throw runtime_error( "expected an element symbol at offset "
                             + std::to_string(pos) + " of '" + text + "'" );
      symbol += text[pos];
      pos += 1;
      while( (pos < text.size()) && std::islower( static_cast<unsigned char>(text[pos]) ) )
      {
        symbol += text[pos];
        pos += 1;
      }
    }//if( isotope bracket ) / else

    if( symbol.empty() )
      throw runtime_error( "empty element symbol in '" + text + "'" );

    // Optional atom count; may be fractional ("Cd0.96").  Absent means 1.
    const size_t num_start = pos;
    while( (pos < text.size())
           && (std::isdigit( static_cast<unsigned char>(text[pos]) ) || (text[pos] == '.')) )
      pos += 1;

    if( pos > num_start )
    {
      const string numstr = text.substr( num_start, pos - num_start );
      if( !(stringstream(numstr) >> atoms) || (atoms <= 0.0) )
        throw runtime_error( "'" + numstr + "' is not a valid atom count in '" + text + "'" );
    }

    return true;
  }//next_gadras_term(...)


  /** Packs a Z -> mass fraction map into a MaterialSpec, normalizing and
   rejecting elements the Monte Carlo has no cross sections for. */
  ceelo::MaterialSpec spec_from_mass_by_z( const map<int,double> &mass_by_z,
                                           const double density_g_per_cm3,
                                           const string &name )
  {
    double sum = 0.0;
    for( const auto &zm : mass_by_z )
      sum += zm.second;

    if( sum <= 0.0 )
      throw runtime_error( "Material '" + name + "' has no composition." );

    ceelo::MaterialSpec spec;
    spec.name = name;
    spec.density_g_per_cm3 = density_g_per_cm3;
    for( const auto &zm : mass_by_z )
    {
      if( (zm.first < 1) || (zm.first > ceelo::kMaxZ) )
        throw runtime_error( "Material '" + name + "' contains an element (Z="
                             + std::to_string(zm.first) + ") the Monte Carlo has"
                             " no cross-section data for." );
      ceelo::MaterialComponent c;
      c.Z = static_cast<uint8_t>( zm.first );
      c.mass_fraction = zm.second / sum;
      spec.composition.push_back( c );
    }

    return spec;
  }//spec_from_mass_by_z(...)
}//namespace


ceelo::MaterialSpec materialFromGadrasFormula( const std::string &formula,
                                               const double density_g_per_cm3,
                                               const std::string &name )
{
  if( density_g_per_cm3 <= 0.0 )
    throw runtime_error( "materialFromGadrasFormula: '" + name
                         + "' has a non-positive density." );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "materialFromGadrasFormula: no nuclide database." );

  map<int,double> mass_by_z;
  size_t pos = 0;
  string symbol;
  double atoms = 0.0;

  try
  {
    while( next_gadras_term( formula, pos, symbol, atoms ) )
    {
      const SandiaDecay::Element * const el = db->element( symbol );
      if( !el )
        throw runtime_error( "'" + symbol + "' is not an element" );
      mass_by_z[el->atomicNumber] += atoms * formula_atomic_mass( *el );
    }
  }catch( std::exception &e )
  {
    throw runtime_error( "Could not parse GADRAS formula '" + formula + "' for '"
                         + name + "': " + string(e.what()) );
  }

  return spec_from_mass_by_z( mass_by_z, density_g_per_cm3, name );
}//materialFromGadrasFormula(...)


ceelo::MaterialSpec gadrasCrystalMaterial( const std::string &gadras_material_name )
{
  if( gadras_material_name.empty() )
    throw runtime_error( "gadrasCrystalMaterial: no crystal material given." );

  // The CeeLo built-ins spell their names exactly like the GADRAS table, which
  //  is what lets the geometry form's crystal combo match by `.name`.
  string name = gadras_material_name;
  SpecUtils::trim( name );

  if( SpecUtils::iequals_ascii( name, "NaI" ) )
    return ceelo::MaterialSpec::from( ceelo::make_NaI() );
  if( SpecUtils::iequals_ascii( name, "LaBr3" ) )
    return ceelo::MaterialSpec::from( ceelo::make_LaBr3() );
  if( SpecUtils::iequals_ascii( name, "CeBr3" ) )
    return ceelo::MaterialSpec::from( ceelo::make_CeBr3() );
  if( SpecUtils::iequals_ascii( name, "HPGe" ) )
    return ceelo::MaterialSpec::from( ceelo::make_HPGe() );
  if( SpecUtils::iequals_ascii( name, "CZT" ) )
    return ceelo::MaterialSpec::from( ceelo::make_CZT() );
  if( SpecUtils::istarts_with( name, "CLYC" ) )
    return ceelo::MaterialSpec::from( ceelo::make_CLYC() );

  const GadrasDetectorDat::MaterialInfo * const info
                                    = GadrasDetectorDat::materialByName( name );
  if( !info )
    throw runtime_error( "gadrasCrystalMaterial: '" + gadras_material_name
                         + "' is not a GADRAS detector material." );

  return materialFromGadrasFormula( info->formula, info->density, info->name );
}//gadrasCrystalMaterial(...)


const std::vector<std::string> &crystalMaterialNames()
{
  static const std::vector<std::string> names = []() -> std::vector<std::string> {
    std::vector<std::string> n;
    for( const GadrasDetectorDat::MaterialInfo &info : GadrasDetectorDat::materialTable() )
    {
      // Only what can actually be built; a table entry whose formula does not resolve would throw
      //  the moment it was used.
      try
      {
        gadrasCrystalMaterial( info.name );
        n.push_back( info.name );
      }catch( std::exception & )
      {
      }
    }
    return n;
  }();

  return names;
}//crystalMaterialNames()


std::string crystalNameFromText( const std::string &text )
{
  if( text.empty() )
    return std::string();

  std::string haystack = text;
  SpecUtils::to_lower_ascii( haystack );

  // Longest name first, so a name that contains a shorter one cannot shadow it.
  std::vector<std::string> names = crystalMaterialNames();
  std::stable_sort( begin(names), end(names),
    []( const std::string &lhs, const std::string &rhs ){ return lhs.size() > rhs.size(); } );

  for( const std::string &name : names )
  {
    std::string needle = name;
    SpecUtils::to_lower_ascii( needle );
    if( needle.empty() )
      continue;

    for( size_t pos = haystack.find(needle); pos != std::string::npos; pos = haystack.find(needle, pos + 1) )
    {
      const bool start_ok = (pos == 0) || !std::isalnum( static_cast<unsigned char>(haystack[pos-1]) );
      const size_t after = pos + needle.size();
      const bool end_ok = (after >= haystack.size())
                          || !std::isalnum( static_cast<unsigned char>(haystack[after]) );
      if( start_ok && end_ok )
        return name;
    }//for( each occurrence )
  }//for( const std::string &name : names )

  return std::string();
}//crystalNameFromText(...)


std::string crystalNameFromDrfEvidence( const DetectorPeakResponse &drf )
{
  // 1) A detector model named in the DRF's own name/description.  These are the shipped
  //    relative-efficiency DRFs ("ORTEC Detective EX-100", "GR135"), which carry no FWHM and no
  //    peak-fit preferences - the model name is the only thing that knows what they are, and
  //    SpecUtils already names every type it can parse.  Matched longest-first so "Detective EX"
  //    cannot shadow "Detective EX-100".
  {
    std::string haystack = drf.name() + " " + drf.description();
    SpecUtils::to_lower_ascii( haystack );

    SpecUtils::DetectorType best = SpecUtils::DetectorType::Unknown;
    size_t best_len = 0;
    for( int i = 0; i < static_cast<int>(SpecUtils::DetectorType::Unknown); ++i )
    {
      const SpecUtils::DetectorType type = static_cast<SpecUtils::DetectorType>( i );
      std::string name = SpecUtils::detectorTypeToString( type );
      if( name.size() <= best_len )
        continue;

      SpecUtils::to_lower_ascii( name );
      if( !name.empty() && (haystack.find(name) != std::string::npos) )
      {
        best = type;
        best_len = name.size();
      }
    }//for( each DetectorType )

    const std::string crystal = (best == SpecUtils::DetectorType::Unknown) ? std::string()
                  : crystalNameForResolutionType( PeakFitUtils::coarse_type_for_detector_type(best) );
    if( !crystal.empty() )
      return crystal;
  }

  // 2) The DRF's own FWHM.  At 661 keV an HPGe is 1-2 keV where every scintillator here is
  //    >10 keV (CZT ~2%, LaBr ~3%, NaI ~7%), so the gap is wide and a loose threshold is safe.
  //    A not-HPGe answer only vetoes tier 3 answering HPGe, since a measured resolution outranks a
  //    recorded preference.
  bool fwhm_says_not_hpge = false;
  if( drf.hasResolutionInfo() )
  {
    const float fwhm = drf.peakResolutionFWHM( 661.7f );
    if( (fwhm > 0.0f) && (fwhm < 5.0f) )
      return crystalNameFromText( "HPGe" );

    fwhm_says_not_hpge = (fwhm > 0.0f);
  }//if( drf.hasResolutionInfo() )

  // 3) The DRF's own peak-fit preferences, when it recorded a detector type.  Deliberately NOT a
  //    loaded spectrum: a spectrum describes the detector that recorded it, not whichever response
  //    the user is looking at.
  const std::shared_ptr<const PeakFitDetPrefs> prefs = drf.peakFitDetPrefs();
  if( prefs )
  {
    switch( prefs->m_det_type )
    {
      case PeakFitUtils::CoarseResolutionType::High:
        return fwhm_says_not_hpge ? std::string() : crystalNameFromText( "HPGe" );
      case PeakFitUtils::CoarseResolutionType::LaBr: return crystalNameFromText( "LaBr3" );
      case PeakFitUtils::CoarseResolutionType::CZT:  return crystalNameFromText( "CZT" );

      // Low is NaI *or* CsI, and the Med/LowOrMed cases are explicitly "cannot tell which".
      case PeakFitUtils::CoarseResolutionType::Low:
      case PeakFitUtils::CoarseResolutionType::MedRes:
      case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
      case PeakFitUtils::CoarseResolutionType::Unknown:
        break;
    }//switch( prefs->m_det_type )
  }//if( prefs )

  return std::string();
}//crystalNameFromDrfEvidence(...)


std::string crystalNameForResolutionType( const PeakFitUtils::CoarseResolutionType type )
{
  switch( type )
  {
    case PeakFitUtils::CoarseResolutionType::High: return crystalNameFromText( "HPGe" );
    case PeakFitUtils::CoarseResolutionType::LaBr: return crystalNameFromText( "LaBr3" );
    case PeakFitUtils::CoarseResolutionType::CZT:  return crystalNameFromText( "CZT" );
    case PeakFitUtils::CoarseResolutionType::Low:  return crystalNameFromText( "NaI" );
    case PeakFitUtils::CoarseResolutionType::MedRes:
    case PeakFitUtils::CoarseResolutionType::LowOrMedRes:
    case PeakFitUtils::CoarseResolutionType::Unknown:
      break;
  }//switch( type )

  return std::string();
}//crystalNameForResolutionType(...)


ceelo::MaterialSpec genericAttenuatorMaterial( const double atomic_number,
                                               const double areal_density_g_cm2,
                                               const double thickness_cm )
{
  if( (areal_density_g_cm2 <= 0.0) || (thickness_cm <= 0.0) )
    throw runtime_error( "genericAttenuatorMaterial: areal density and thickness"
                         " must both be positive." );

  if( (atomic_number < 1.0) || (atomic_number > ceelo::kMaxZ) )
    throw runtime_error( "genericAttenuatorMaterial: atomic number "
                         + std::to_string(atomic_number) + " is outside the"
                         " range the Monte Carlo has cross sections for." );

  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  if( !db )
    throw runtime_error( "genericAttenuatorMaterial: no nuclide database." );

  const int z_lo = static_cast<int>( std::floor( atomic_number ) );
  const int z_hi = std::min( ceelo::kMaxZ, z_lo + 1 );
  const double f_hi = atomic_number - z_lo;   //0 when the AN is an integer

  map<int,double> mass_by_z;
  mass_by_z[z_lo] += (1.0 - f_hi);
  if( f_hi > 0.0 )
    mass_by_z[z_hi] += f_hi;

  const string namebuf = genericAttenuatorName( atomic_number, areal_density_g_cm2 );

  // The density is whatever makes this thickness carry the file's areal
  //  density; only their product enters the attenuation.
  const double density = areal_density_g_cm2 / thickness_cm;

  const ceelo::MaterialSpec spec = spec_from_mass_by_z( mass_by_z, density, namebuf );

#if( PERFORM_DEVELOPER_CHECKS )
  // The claim this rests on: a two-element mass mix attenuates like InterSpec's
  //  own fractional-atomic-number model, because a mixture's mu/rho is the
  //  MASS-weighted sum of its components'.  Checked directly against
  //  MassAttenuation - never by building a ceelo::Material, whose mu cache is
  //  keyed on (address, energy, density) and would happily return a previous
  //  material's numbers for a stack temporary at a reused address.
  if( f_hi > 0.0 )
  {
    for( const double energy : { 30.0, 60.0, 122.0, 662.0, 1332.0, 3000.0 } )
    {
      try
      {
        const double lo = MassAttenuation::massAttenuationCoefficientElement( z_lo, energy );
        const double hi = MassAttenuation::massAttenuationCoefficientElement( z_hi, energy );
        const double mix = (1.0 - f_hi)*lo + f_hi*hi;
        const double ref = MassAttenuation::massAttenuationCoefficientFracAN( atomic_number, energy );

        // Skip energies where an absorption edge falls BETWEEN the two
        //  bracketing elements: their mu/rho then differ by a large factor and
        //  no interpolation across atomic number is meaningful there (e.g. 30
        //  keV for AN 50.5, between the Sn and Sb K-edges).  A real mixture
        //  shows both edges, which is what the transport should see; the two
        //  models are simply answering different questions.
        const double ratio = (lo > 0.0 && hi > 0.0) ? std::max(lo/hi, hi/lo) : 1.0;
        if( ratio > 1.5 )
          continue;

        if( (ref > 0.0) && (std::fabs(mix - ref) > 0.05*ref) )
        {
          char msg[256];
          snprintf( msg, sizeof(msg), "Generic attenuator AN=%.3f at %.0f keV:"
                    " two-element mass mix gives mu/rho=%.5g, but"
                    " massAttenuationCoefficientFracAN gives %.5g (%.1f%% off).",
                    atomic_number, energy, mix, ref, 100.0*(mix-ref)/ref );
          log_developer_error( __func__, msg );
        }
      }catch( std::exception & )
      {
        //no cross-section data at this energy/Z - nothing to check against
      }
    }//for( const double energy : ... )
  }//if( f_hi > 0.0 )
#endif //PERFORM_DEVELOPER_CHECKS

  return spec;
}//genericAttenuatorMaterial(...)


ceelo::GeometryDescriptor buildGadrasGeometry( const GadrasDetectorDat &dat,
                                               std::vector<std::string> &warnings )
{
  string crystal_name = dat.materialName();
  if( crystal_name.empty() )
  {
    // Not fatal.  A dropped file is usually just named "Detector.dat", so there
    //  is no directory name to recover the material from, and refusing would
    //  leave the user with nothing - when the geometry form has a crystal
    //  dropdown they can simply set.  So pick a stand-in and say plainly that it
    //  is one.
    //
    //  The resolution the file DOES state at least separates germanium from the
    //  scintillators, which is the difference that matters most here.
    const float fwhm661 = dat.resFWHM661();
    crystal_name = ((fwhm661 > 0.0f) && (fwhm661 < 1.5f)) ? "HPGe" : "NaI";

    warnings.push_back( "Detector.dat does not say what the crystal is made of,"
                        " and there is no detector name to infer it from, so "
                        + crystal_name + " was assumed."
                        + ((fwhm661 > 0.0f)
                            ? (" (Its " + SpecUtils::printCompact(fwhm661,3)
                               + "% resolution at 661 keV is the only clue.)")
                            : string())
                        + "  Set the crystal material in the geometry form - it"
                        " drives the whole efficiency, and the crystal shape with it." );
  }//if( crystal_name.empty() )

  // GADRAS stores an *effective* box (a fitted shape its analytic chord-length
  //  model reproduces the measured efficiency with), not the true crystal; the
  //  material name is what tells inferShape() which solid that box stands for.
  const GadrasDetectorDat::InferredShape shape = dat.inferShape( crystal_name );

  ceelo::GeometryDescriptor gd;
  gd.reference_point = ceelo::ReferencePoint::EndcapFront;

  switch( shape.shape )
  {
    case GadrasDetectorDat::Shape::Cylinder:
    case GadrasDetectorDat::Shape::CoaxialCylinder:
      gd.symmetry = ceelo::ResponseSymmetry::Axial;
      // The radius is the EQUAL-AREA one, not inferShape()'s nominal width/2.
      //  GADRAS stores an effective box and reports efficiency per photon
      //  striking a face of area width*height; the circle that intercepts the
      //  same photons is the equal-area one (which is also the diameter
      //  InterSpec's DRF carries, and what fractionalSolidAngle is evaluated
      //  over).  Using width/2 instead shrinks the face by a factor of pi/4 and
      //  the computed intrinsic efficiency comes out ~21% low across the board -
      //  measured, before this was fixed, as MC/GADRAS ratios clustered at 0.78.
      gd.set_dimensions( ceelo::CylinderDims{ 0.5*dat.equivalentCircularDiameterCm(),
                                              shape.dimB } );
      break;

    case GadrasDetectorDat::Shape::Box:
    case GadrasDetectorDat::Shape::Rectangular:
      gd.symmetry = ceelo::ResponseSymmetry::Quadrant;
      // A box needs no equal-area correction: its face already IS width x
      //  height.  InferredShape gives depth x width x height; CeeLo wants the
      //  two transverse half-widths, then the FULL axial length.
      //  set_dimensions() sets gd.shape too, so the two cannot disagree.
      gd.set_dimensions( ceelo::BoxDims{ 0.5*shape.dimB, 0.5*shape.dimC, shape.dimA } );
      break;

    case GadrasDetectorDat::Shape::Unknown:
      throw runtime_error( "Could not work out the crystal shape from Detector.dat." );
  }//switch( shape.shape )

  for( const double d : gd.dimensions_cm )
  {
    if( (d <= 0.0) || std::isinf(d) || std::isnan(d) )
      throw runtime_error( "Detector.dat gives a non-positive crystal dimension"
                           " (crystal length " + std::to_string(dat.length())
                           + " cm, width " + std::to_string(dat.width())
                           + " cm), so its geometry cannot be modeled." );
  }

  // The crystal's FULL axial length; every layer below spans it.
  const double crystal_len_cm = (gd.shape == ceelo::DetectorShape::Cylinder)
                                  ? gd.cylinder_dims().full_length_cm
                                  : gd.box_dims().full_length_cm;

  gd.crystal_material_index = static_cast<int>( gd.materials.size() );
  gd.materials.push_back( gadrasCrystalMaterial( crystal_name ) );

  // GADRAS gives ONE dead-layer thickness with no direction; apply it to the
  //  front and the sides.  It is carved out of the crystal, so it moves where
  //  the active volume starts - never where the crystal face is.
  const double dead_cm = 0.1 * dat.deadLayerMm();
  if( dead_cm > 0.0 )
  {
    gd.dead_layer = ceelo::DeadLayerConfig{ dead_cm, dead_cm, 0.0 };
    warnings.push_back( "Detector.dat gives a single "
                        + SpecUtils::printCompact(dat.deadLayerMm(), 3)
                        + " mm dead-layer thickness with no direction; it was"
                        " applied to both the front face and the sides of the"
                        " crystal." );
  }//if( dead_cm > 0.0 )

  // GADRAS has no bore geometry at all, so a coaxial HPGe comes through as a
  //  solid cylinder.  This is the single largest accuracy caveat of a
  //  Detector.dat-only import, so say so rather than quietly modeling the
  //  wrong solid.
  if( shape.shape == GadrasDetectorDat::Shape::CoaxialCylinder )
    warnings.push_back( "Detector.dat carries no bore-hole geometry, so this"
                        " coaxial HPGe was modeled as a solid cylinder.  If you"
                        " know the bore diameter and depth, enter them in the"
                        " Geometry form - they matter most above ~200 keV." );

  // --- the attenuator stack ------------------------------------------------
  // GADRAS specifies each attenuator only as an effective atomic number plus an
  //  areal density; there is no thickness in the file and CeeLo has no generic
  //  areal-density layer.  The one length the file DOES give for the front
  //  stack is the setback (the crystal's recess behind the reference point), so
  //  divide that between the layers in proportion to their areal densities: the
  //  areal densities stay exact, endcap_front_offset_cm() reproduces the
  //  setback, and nothing is invented beyond how a known total splits.
  struct GenericLayer { double an; double ad; };
  vector<GenericLayer> generic;

  const GadrasDetectorDat::Attenuator inner = dat.innerAttenuator();
  const GadrasDetectorDat::Attenuator outer = dat.outerAttenuator();
  for( const GadrasDetectorDat::Attenuator *att : { &inner, &outer } )
  {
    if( att->arealDensity <= 0.0f )       //every shipped generic detector has outer AD == 0
      continue;

    if( (att->atomicNumber < 1.0f) || (att->atomicNumber > ceelo::kMaxZ) )
    {
      warnings.push_back( "An attenuator with an effective atomic number of "
                          + SpecUtils::printCompact(att->atomicNumber, 3)
                          + " was dropped; only 1 through "
                          + std::to_string(ceelo::kMaxZ) + " can be modeled." );
      continue;
    }

    if( att->porosityPercent > 0.0f )
      warnings.push_back( "The attenuator porosity ("
                          + SpecUtils::printCompact(att->porosityPercent, 3)
                          + "%) is not modeled; only its areal density is." );

    generic.push_back( GenericLayer{ att->atomicNumber, att->arealDensity } );
  }//for( const GadrasDetectorDat::Attenuator *att : { &inner, &outer } )

  const double setback_cm = dat.setbackCm();

  double total_ad = 0.0;
  for( const GenericLayer &g : generic )
    total_ad += g.ad;

  double used_front = 0.0;
  for( const GenericLayer &g : generic )
  {
    const double share = (total_ad > 0.0) ? (g.ad / total_ad) : 0.0;
    const double t = std::max( sm_min_generic_layer_cm, setback_cm * share );

    ceelo::LayerSpec spec;
    spec.material_index = static_cast<int>( gd.materials.size() );
    gd.materials.push_back( genericAttenuatorMaterial( g.an, g.ad, t ) );
    spec.front_thickness_cm = t;
    spec.side_thickness_cm = t;
    spec.z_start_cm = 0.0;
    spec.z_end_cm = crystal_len_cm;
    gd.layers.push_back( spec );

    used_front += t;
  }//for( const GenericLayer &g : generic )

  // --- the side shield -----------------------------------------------------
  // CeeLo attenuators and collimators are concentric, segmented only along the
  //  axis; there is no azimuthal coverage anywhere in Geometry.  So a shield
  //  that wraps the crystal completely can be modeled, and a partial one cannot.
  //  Never average the areal density by the coverage: transmission is
  //  exp(-mu*AD), so a coverage-weighted AD understates the shielded fraction
  //  and overstates the bare one.
  const GadrasDetectorDat::SideShield side = dat.sideShield();
  if( side.arealDensity > 0.0f )
  {
    const bool full = (side.covPlusX >= 99.0f) && (side.covMinusX >= 99.0f)
                      && (side.covPlusY >= 99.0f) && (side.covMinusY >= 99.0f);
    if( full && (side.atomicNumber >= 1.0f) && (side.atomicNumber <= ceelo::kMaxZ) )
    {
      // Unlike the front stack there is no length in the file to divide up - the
      //  setback says nothing about a side wall - so this is a nominal wall
      //  thickness carrying the file's areal density.  It changes only the outer
      //  radius, never the attenuation.
      const double t = 0.1;
      ceelo::LayerSpec spec;
      spec.material_index = static_cast<int>( gd.materials.size() );
      gd.materials.push_back( genericAttenuatorMaterial( side.atomicNumber,
                                                         side.arealDensity, t ) );
      spec.front_thickness_cm = 0.0;   //a side shield, not part of the front stack
      spec.side_thickness_cm = t;
      spec.z_start_cm = 0.0;
      spec.z_end_cm = crystal_len_cm;
      gd.layers.push_back( spec );
    }else
    {
      warnings.push_back( "The side shield covers only part of the detector"
                          " (+X " + SpecUtils::printCompact(side.covPlusX,3)
                          + "%, -X " + SpecUtils::printCompact(side.covMinusX,3)
                          + "%, +Y " + SpecUtils::printCompact(side.covPlusY,3)
                          + "%, -Y " + SpecUtils::printCompact(side.covMinusY,3)
                          + "%), which cannot be modeled - shielding layers wrap"
                          " the crystal completely - so it was left out." );
    }
  }//if( side.arealDensity > 0.0f )

  // --- the back shield -----------------------------------------------------
  const GadrasDetectorDat::BackShield back = dat.backShield();
  if( (back.arealDensity > 0.0f) && (back.coverage > 0.0f) )
    warnings.push_back( "The back shield sits behind the crystal, which is not"
                        " modeled; it affects backscatter, not the full-energy"
                        " peak." );

  // --- pin the crystal recess to the GADRAS setback ------------------------
  // Whatever the attenuators did not account for becomes a near-transparent
  //  spacer, so endcap_front_offset_cm() == setbackCm() and a distance measured
  //  from the endcap face means the same thing to us as it does to GADRAS.
  if( setback_cm > (used_front + 1.0e-6) )
  {
    ceelo::MaterialSpec spacer;
    spacer.name = "endcap-standoff";
    spacer.density_g_per_cm3 = 1.0e-25;
    spacer.composition = { ceelo::MaterialComponent{ 1, 1.0 } };

    ceelo::LayerSpec spec;
    spec.material_index = static_cast<int>( gd.materials.size() );
    gd.materials.push_back( spacer );
    spec.front_thickness_cm = setback_cm - used_front;
    spec.side_thickness_cm = 0.0;
    spec.z_start_cm = 0.0;
    spec.z_end_cm = crystal_len_cm;
    gd.layers.push_back( spec );
  }else if( used_front > (setback_cm + 1.0e-6) )
  {
    // Only when the minimum-thickness floor overran a tiny/absent setback.
    warnings.push_back( "The detector's attenuators had to be given a small"
                        " thickness, which puts the crystal "
                        + SpecUtils::printCompact(used_front - setback_cm, 3)
                        + " cm further back than Detector.dat's setback." );
  }

  // GADRAS scales its own efficiency by this; the DRF carries it as its efficiency multiple
  //  (DetectorPeakResponse::applyGadrasDat), over the one crystal described here.
  if( (dat.effScalar() > 0.0f) && (std::fabs(dat.effScalar() - 1.0f) > 1.0e-3f) )
    warnings.push_back( "Detector.dat multiplies its efficiency by "
                        + SpecUtils::printCompact(dat.effScalar(), 4)
                        + " (several identical crystals summed, or an empirical factor); this"
                        " geometry is one crystal, and the detector response carries the factor"
                        " as its efficiency multiple." );

  relaxGeometryFeatures( gd, warnings );
  throwIfUnusable( gd );

#if( PERFORM_DEVELOPER_CHECKS )
  // The whole distance convention rests on this: GADRAS measures its source
  //  distance from the reference point, and the setback is how far the crystal
  //  sits behind it.  If the front stack does not sum to the setback, every
  //  endcap-referenced distance is silently wrong.
  {
    const double got = gd.endcap_front_offset_cm();
    const double expect = std::max( setback_cm, used_front );
    if( std::fabs( got - expect ) > (1.0e-4 + 1.0e-3*expect) )
    {
      char msg[256];
      snprintf( msg, sizeof(msg), "endcap_front_offset (%.5f cm) != GADRAS setback"
                " (%.5f cm) - the crystal recess is wrong.", got, expect );
      log_developer_error( __func__, msg );
    }
  }
#endif //PERFORM_DEVELOPER_CHECKS

  return gd;
}//buildGadrasGeometry(...)


namespace
{
/** The K and L absorption edges of every element of the response's materials, strictly inside
 (e_lo, e_hi), sorted.  The stored response is segmented at the crystal's, and the kernel's
 attenuation steps at every material's (e.g., the 80.7 keV Au K-edge of a contact layer).
 */
vector<double> responseAbsorptionEdges( const ceelo::DetectorResponse &response,
                                        const double e_lo, const double e_hi )
{
  const ceelo::CrossSectionData &db = ceelo::CrossSectionData::instance();

  vector<double> edges;
  const auto add = [&]( const double edge ){
    if( (edge > e_lo) && (edge < e_hi) )
      edges.push_back( edge );
  };

  for( const ceelo::MaterialSpec &material : response.descriptor.materials )
  {
    for( const ceelo::MaterialComponent &c : material.composition )
    {
      if( !(c.mass_fraction > 0.0) )
        continue;
      if( const ceelo::FluorescenceData * const k = db.fluorescence( c.Z ) )
        add( k->k_edge_keV );
      if( const ceelo::LFluorescenceData * const l = db.l_fluorescence( c.Z ) )
      {
        for( const ceelo::LSubshellFluor &sub : l->sub )
          add( sub.edge_keV );
      }
    }//for( const ceelo::MaterialComponent &c : material.composition )
  }//for( loop over materials )

  std::sort( begin(edges), end(edges) );
  edges.erase( std::unique( begin(edges), end(edges),
                            []( double a, double b ){ return (b - a) < 1.0E-3*a; } ), end(edges) );
  return edges;
}//responseAbsorptionEdges(...)


/** The points both #setLegacyEfficiencyFromResponse and #flatDiskSnapshotAt store, sampled from
 `eff_at` (the response's full-energy efficiency, and its uncertainty, quoted as the curve is) over
 the response's validated range, so that DetectorPeakResponse::akimaInterpolate reproduces the
 response to 0.2%:
 - a log grid, `num_points` per 35 - 3000 keV;
 - a point 1e-4 either side of each absorption edge - the curve is not refined between them, so it
   steps there as the response does, instead of smoothing the discontinuity away;
 - then, pass by pass, the geometric midpoint of every interval where the curve through the points
   so far misses the response by more than that at its midpoint or quarter points.  Akima on linear
   efficiency needs these where the efficiency rises near-exponentially behind a window, at the kink
   where a response's tables end, and next to edges.
 Energies the response gives no positive efficiency at are left out.  Only the log grid and the
 edge points carry an uncertainty (fewer of the grid's if need be), so the node covariance they
 make stays within DetectorEfficiencyUncert::sm_maxCovarianceNodes.
 */
vector<DetectorPeakResponse::EnergyEffPoint> sampleResponseCurve(
                              const ceelo::DetectorResponse &response, const size_t num_points,
                              const std::function<pair<double,double>(double)> &eff_at )
{
  double e_lo = response.provenance.valid_e_min_keV;
  double e_hi = response.provenance.valid_e_max_keV;
  if( !(e_hi > e_lo) || (e_lo <= 0.0) )
  {
    e_lo = 35.0;      //the generator's own defaults, when provenance is unset
    e_hi = 3000.0;
  }

  const double rel_tol = 0.002;
  const double edge_flank_rel = 1.0E-4;
  const double min_ln_width = 1.0E-4;   //well above DetectorPeakResponse::nearlySameEnergy's 1e-5
  const size_t max_points = 600;
  const int max_passes = 12;

  struct Sample
  {
    double energy, eff, sigma;
    int edge_side;          //-1 / +1: the point just below / above an absorption edge; else 0
    bool carries_sigma;
  };

  vector<Sample> samples;
  const auto add = [&]( const double energy, const int edge_side, const bool carries_sigma ){
    const pair<double,double> r = eff_at( energy );
    if( (r.first > 0.0) && std::isfinite(r.first) )
      samples.push_back( { energy, r.first, (std::isfinite(r.second) ? r.second : 0.0),
                           edge_side, carries_sigma } );
  };

  const vector<double> edges = responseAbsorptionEdges( response, e_lo*(1.0 + 2.0*edge_flank_rel),
                                                        e_hi*(1.0 - 2.0*edge_flank_rel) );

  const double ln_span = std::log( e_hi / e_lo );
  const double per_ln = (std::max<size_t>( num_points, 8 ) - 1) / std::log( 3000.0 / 35.0 );
  const size_t n_seed = std::max<size_t>( 8, 1 + static_cast<size_t>( std::ceil( ln_span*per_ln - 1.0E-9 ) ) );
  for( size_t i = 0; i < n_seed; ++i )
  {
    const double energy = ((i + 1) == n_seed) ? e_hi : (e_lo * std::exp( ln_span * i / (n_seed - 1) ));
    // A grid point right at an edge would split its flank pair.
    const bool at_edge = std::any_of( begin(edges), end(edges), [energy,edge_flank_rel]( double edge ){
      return std::fabs( std::log( energy / edge ) ) < 2.0*edge_flank_rel;
    } );
    if( !at_edge )
      add( energy, 0, true );
  }//for( size_t i = 0; i < n_seed; ++i )

  for( const double edge : edges )
  {
    add( edge * (1.0 - edge_flank_rel), -1, true );
    add( edge * (1.0 + edge_flank_rel), +1, true );
  }

  const auto by_energy = []( const Sample &a, const Sample &b ){ return a.energy < b.energy; };
  std::sort( begin(samples), end(samples), by_energy );
  if( samples.size() < 2 )
    return {};

  double max_eff = 0.0;
  for( const Sample &s : samples )
    max_eff = std::max( max_eff, s.eff );
  const double abs_floor = 1.0E-7 * max_eff;   //far below anything a peak could be measured at

  // The response at each midpoint tried, as an interval left alone in one pass is re-tested in the
  //  next (inserting a neighbour changes Akima's slopes around it).
  std::map<double,pair<double,double>> live_cache;

  for( int pass = 0; (pass < max_passes) && (samples.size() < max_points); ++pass )
  {
    vector<DetectorPeakResponse::EnergyEfficiencyPair> curve( samples.size() );
    for( size_t i = 0; i < samples.size(); ++i )
    {
      curve[i].energy = static_cast<float>( samples[i].energy );
      curve[i].efficiency = static_cast<float>( samples[i].eff );
    }

    vector<pair<double,Sample>> misses;   //{|curve - response| / tolerance, midpoint}
    for( size_t i = 0; (i + 1) < samples.size(); ++i )
    {
      const Sample &a = samples[i], &b = samples[i+1];
      if( ((a.edge_side < 0) && (b.edge_side > 0)) || (std::log( b.energy / a.energy ) < min_ln_width) )
        continue;

      // Tested at the quarter points too: where Akima's slope estimates at both ends are off alike
      //  (an exponential rise, a kink), the midpoint error largely cancels while theirs does not.
      const double mid = std::sqrt( a.energy * b.energy );
      double miss = 0.0;
      for( const double e : { std::sqrt( a.energy * mid ), mid, std::sqrt( mid * b.energy ) } )
      {
        map<double,pair<double,double>>::const_iterator pos = live_cache.find( e );
        if( pos == end(live_cache) )
          pos = live_cache.emplace( e, eff_at( e ) ).first;
        const double live = pos->second.first;
        if( (live > 0.0) && std::isfinite(live) )
        {
          const double interp = DetectorPeakResponse::akimaInterpolate( static_cast<float>( e ), curve );
          miss = std::max( miss, std::fabs( interp - live ) / (rel_tol*live + abs_floor) );
        }
      }//for( the quarter points and midpoint )

      // The midpoint goes in
      const pair<double,double> &live = live_cache.at( mid );
      if( (miss > 1.0) && (live.first > 0.0) && std::isfinite(live.first) )
        misses.push_back( { miss, Sample{ mid, live.first, (std::isfinite(live.second) ? live.second : 0.0),
                                          0, false } } );
    }//for( loop over intervals )

    if( misses.empty() )
      break;

    // The worst misses first, should the point cap be reached.
    std::sort( begin(misses), end(misses), []( const pair<double,Sample> &a, const pair<double,Sample> &b ){
      return a.first > b.first;
    } );
    if( (samples.size() + misses.size()) > max_points )
      misses.resize( max_points - samples.size() );
    for( const pair<double,Sample> &m : misses )
      samples.push_back( m.second );
    std::sort( begin(samples), end(samples), by_energy );
  }//for( refinement passes )

  // Thin the log grid's uncertainties (every other one, keeping its ends) until they fit; should
  //  that not be enough, no point carries one.
  for( bool thinned = true; thinned; )
  {
    size_t n_sigma = 0;
    for( const Sample &s : samples )
      n_sigma += (s.carries_sigma && (s.sigma > 0.0));
    if( n_sigma <= DetectorEfficiencyUncert::sm_maxCovarianceNodes )
      break;

    thinned = false;
    bool drop = false;
    for( size_t i = 1; (i + 1) < samples.size(); ++i )
    {
      Sample &s = samples[i];
      if( s.carries_sigma && (s.edge_side == 0) )
      {
        if( drop )
          s.carries_sigma = false;
        thinned |= drop;
        drop = !drop;
      }
    }//for( loop over interior samples )

    if( !thinned )
    {
      for( Sample &s : samples )
        s.carries_sigma = false;
    }
  }//for( until the uncertainties fit the covariance )

  vector<DetectorPeakResponse::EnergyEffPoint> points;
  points.reserve( samples.size() );
  for( const Sample &s : samples )
  {
    DetectorPeakResponse::EnergyEffPoint p;
    p.energy = static_cast<float>( s.energy );
    p.efficiency = static_cast<float>( s.eff );
    if( s.carries_sigma && (s.sigma > 0.0) )
      p.efficiencyUncert = static_cast<float>( s.sigma );
    points.push_back( p );
  }

  return points;
}//sampleResponseCurve(...)
}//namespace


double activeFaceRadius( const ceelo::GeometryDescriptor &descriptor )
{
  const vector<double> &dims = descriptor.dimensions_cm;
  const double side = descriptor.dead_layer ? std::max( 0.0, descriptor.dead_layer->side ) : 0.0;

  switch( descriptor.shape )
  {
    case ceelo::DetectorShape::Cylinder:
    {
      if( dims.empty() || !(dims[0] > 0.0) )
        break;
      const double radius = dims[0];
      return ((radius - side) > 0.0) ? (radius - side) : radius;
    }//case Cylinder

    case ceelo::DetectorShape::Box:
    {
      if( (dims.size() < 2) || !(dims[0] > 0.0) || !(dims[1] > 0.0) )
        break;
      double half_x = dims[0], half_y = dims[1];
      if( ((half_x - side) > 0.0) && ((half_y - side) > 0.0) )
      {
        half_x -= side;
        half_y -= side;
      }
      // The circle with the face's area: (2*half_x)*(2*half_y) = pi*r^2
      return std::sqrt( 4.0 * half_x * half_y / PhysicalUnits::pi );
    }//case Box
  }//switch( descriptor.shape )

  return descriptor.transverse_half_extent();
}//activeFaceRadius(...)


double activeFaceSetback( const ceelo::GeometryDescriptor &descriptor )
{
  const double front = descriptor.dead_layer ? std::max( 0.0, descriptor.dead_layer->front ) : 0.0;
  return descriptor.endcap_front_offset_cm() + front;
}//activeFaceSetback(...)


bool restateOnActiveFace( DetectorPeakResponse &drf )
{
  // Differences smaller than these move nothing measurable, and leaving them alone keeps a detector
  //  that already agrees (to rounding, or to a GADRAS geometry's 0.01 mm minimum layer) bit-for-bit
  //  what it was.
  const double rel_diam_tolerance = 1.0e-5;
  const double setback_tolerance = 0.002 * PhysicalUnits::cm;

  try
  {
    const shared_ptr<const ceelo::DetectorResponse> resp = drf.ceeloResponse();
    if( !resp || drf.isFixedGeometry() )
      return false;

    const double diameter = 2.0 * activeFaceRadius( resp->descriptor ) * PhysicalUnits::cm;
    const double setback = activeFaceSetback( resp->descriptor ) * PhysicalUnits::cm;
    if( !(diameter > 0.0) || !std::isfinite(diameter) || !(setback >= 0.0) || !std::isfinite(setback) )
      return false;

    const double old_diameter = drf.detectorDiameter();
    const double old_setback = drf.detectorSetback();
    const bool same_diameter = (fabs(old_diameter - diameter) <= rel_diam_tolerance*diameter);
    const bool same_setback = (fabs(old_setback - setback) <= setback_tolerance);
    if( same_diameter && same_setback )
      return false;

    drf.restateReferenceDisk( same_diameter ? old_diameter : diameter,
                              same_setback ? old_setback : setback );
    return true;
  }catch( std::exception & )
  {
    // A curve that cannot be re-quoted (an unparseable formula, say) is still a working detector:
    //  its stated disk and curve agree with each other, and the response answers every query.
  }

  return false;
}//restateOnActiveFace(...)


std::shared_ptr<const DetectorPeakResponse> flatDiskSnapshotAt(
                    const std::shared_ptr<const DetectorPeakResponse> &drf,
                    const double distance,
                    const size_t num_points )
{
  // Nothing to snapshot -> hand back the input, so callers need no branch.  A DRF already on
  //  the flat-disk model is its own snapshot, and a fixed-geometry one ignores distance.
  if( !drf || !drf->isValid() || !drf->ceeloResponse() || drf->isFixedGeometry()
      || !(distance > 0.0) )
    return drf;

  const shared_ptr<const ceelo::DetectorResponse> response = drf->ceeloResponse();

  try
  {
    // The active crystal face, as setLegacyEfficiencyFromResponse below records it: the snapshot
    //  stands in for the response, so it is quoted against the disk the response's intrinsic is,
    //  and `efficiency()` multiplies the curve back by the solid angle of the diameter and setback
    //  recorded here - so what must hold afterwards is
    //  fracSolidAngle(diam, distance + setback) * curve == abs_eff.
    const double face_a_cm = activeFaceRadius( response->descriptor );
    if( !(face_a_cm > 0.0) )
      return drf;

    const double setback = activeFaceSetback( response->descriptor ) * PhysicalUnits::cm;
    const double diameter = 2.0 * face_a_cm * PhysicalUnits::cm;
    const double omega = DetectorPeakResponse::fractionalSolidAngle( diameter, distance + setback );
    if( !(omega > 0.0) )
      return drf;

    // One traced quadrature for the whole sweep - it depends only on the source position, and
    //  tracing it is ~98% of the cost of a query.
    const Eigen::Vector3d src_pos = sourcePositionFromFace( response->descriptor, 0.0, 0.0,
                                                    distance / PhysicalUnits::cm );
    const ceelo::ApertureQuadrature quad = response->make_quadrature( src_pos );

    // The stored curve is the one element's; the snapshot keeps the scale as its multiple (it is
    //  moved there when the response is detached below).
    const double scale = response->efficiency_scale;

    const vector<DetectorPeakResponse::EnergyEffPoint> points = sampleResponseCurve( *response, num_points,
      [&]( const double energy ) -> pair<double,double> {
        const ceelo::EffResult res = response->eps_fep_at( energy, src_pos, quad );
        return { res.value / (omega * scale), res.sigma / (omega * scale) };
    } );

    if( points.size() < 2 )
      return drf;

    auto snapshot = make_shared<DetectorPeakResponse>( *drf );

    // The response must NOT come along: it is what `efficiency()` would dispatch to, and the
    //  whole point is that the curve now answers instead.
    snapshot->setCeeloResponse( nullptr );

    assert( snapshot->efficiencyMultiple() == scale );

    // setEfficiencyPoints resets the setback and the DRF source along with the curve.
    const DetectorPeakResponse::DrfSource source = drf->drfSource();
    snapshot->setEfficiencyPoints( points, static_cast<float>( diameter ), -1.0,
                                  DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    snapshot->setDetectorSetback( setback );
    snapshot->setDrfSource( source );

    // Mark it, so a snapshot that escapes into the UI or the database is recognizable, and so
    //  `efficiency()` can assert on a query at the wrong distance.
    snapshot->setName( drf->name() + " (flat-disk snapshot)" );
    snapshot->setFlatDiskSnapshotDistance( distance );

    return snapshot;
  }catch( std::exception & )
  {
    // Every caller's fallback is the slower exact path, so a failure to sample is not an error.
    return drf;
  }//try / catch
}//flatDiskSnapshotAt(...)


void setLegacyEfficiencyFromResponse( DetectorPeakResponse &drf,
                    const std::shared_ptr<const ceelo::DetectorResponse> &response,
                    const size_t num_points )
{
  if( !response )
    throw runtime_error( "setLegacyEfficiencyFromResponse: null response." );

  const double a_cm = response->transverse_half_extent();
  if( a_cm <= 0.0 )
    throw runtime_error( "setLegacyEfficiencyFromResponse: response has no extent." );

  // Exactly what DetectorPeakResponse::intrinsicEfficiencyEval does for a
  //  CeeLo-backed DRF: on axis, in the response's own far field, over the same
  //  disk solid angle.  Any divergence here would put the stored curve and the
  //  live query at odds.  The far-field DISTANCE is set by the whole object's
  //  extent; the SOLID ANGLE is the active crystal face's - see #activeFaceRadius.
  const double face_a_cm = activeFaceRadius( response->descriptor );
  const double omega = farFieldActiveFaceSolidAngle( response->descriptor );
  if( omega <= 0.0 )
    throw runtime_error( "setLegacyEfficiencyFromResponse: degenerate solid angle." );

  // Every point is sampled at this one position, and tracing the aperture quadrature is essentially
  //  the whole cost of a query (it depends only on the position, not the energy), so trace it once
  //  rather than once per energy - ~30x less work for the same numbers.
  const Eigen::Vector3d src_pos = farFieldSourcePosition( response->descriptor );
  const ceelo::ApertureQuadrature quad = response->make_quadrature( src_pos );

  // Stored curves are the one element's (DetectorPeakResponse::efficiencyMultiple).
  const double scale = response->efficiency_scale;

  const vector<DetectorPeakResponse::EnergyEffPoint> points = sampleResponseCurve( *response, num_points,
    [&]( const double energy ) -> pair<double,double> {
      const ceelo::EffResult res = response->eps_fep_at( energy, src_pos, quad );
      return { res.value / (omega * scale), res.sigma / (omega * scale) };
  } );

  if( points.size() < 2 )
    throw runtime_error( "setLegacyEfficiencyFromResponse: the response gave fewer"
                         " than two positive efficiencies." );

  // A total-efficiency curve the DRF already has (e.g., a GADRAS one) is per photon crossing its
  //  stated disk: put it on the active face too, as the curve below is - else it is read against a
  //  disk it was not quoted for.  (The full-energy curve this re-quotes is replaced just below.)
  if( drf.totalEfficiencyCurve() && (drf.detectorDiameter() > 0.0f)
      && (drf.geometryType() == DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic) )
  {
    try
    {
      drf.restateReferenceDisk( 2.0 * face_a_cm * PhysicalUnits::cm,
                                activeFaceSetback( response->descriptor ) * PhysicalUnits::cm );
    }catch( std::exception & )
    {
      //no valid full-energy curve to re-quote along with it (a DRF from geometry alone): nothing stated
    }
  }//if( the DRF has a total-efficiency curve )

  // setEfficiencyPoints resets the flags and the DRF source along with the curve, so carry the
  //  source across ourselves.
  const DetectorPeakResponse::DrfSource source = drf.drfSource();

  drf.setEfficiencyPoints( points, static_cast<float>( 2.0 * face_a_cm * PhysicalUnits::cm ),
                          -1.0, DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );

  // The curve and the diameter now both come from the response, so the setback does too: the
  //  flat-disk evaluation - used when the response is not attached, or is turned off - then puts
  //  the active crystal face where the response does.  Keeping a setback the DRF had before would
  //  pair this curve with a placement it was never quoted against.
  drf.setDetectorSetback( activeFaceSetback( response->descriptor ) * PhysicalUnits::cm );
  drf.setDrfSource( source );
}//setLegacyEfficiencyFromResponse(...)


bool responseHasMcBackbone( const ceelo::DetectorResponse &resp )
{
  return (resp.provenance.method == ceelo::ProductionMethod::FullMc)
         || (resp.provenance.method == ceelo::ProductionMethod::QuickMcTransfer);
}//responseHasMcBackbone(...)


std::shared_ptr<const ceelo::DetectorResponse> withoutGrounding( const ceelo::DetectorResponse &resp )
{
  // DetectorResponse is not copyable (it owns the built geometry), so copy through its one codec;
  //  `finalize()` (called by from_xml_string) does not read the grounding, so clearing it after is fine.
  const shared_ptr<ceelo::DetectorResponse> copy
                               = ceelo::DetectorResponse::from_xml_string( resp.to_xml_string() );
  if( !copy )
    throw runtime_error( "withoutGrounding: could not copy the response." );

  copy->grounding = ceelo::GroundingBlock();
  return copy;
}//withoutGrounding(...)


bool needsNearFieldTotal( const ceelo::DetectorResponse &resp )
{
  return (ceelo::ResponseGenerator::near_field_total_node_count( resp ) > 0);
}//needsNearFieldTotal(...)


std::shared_ptr<ceelo::DetectorResponse> withNearFieldTotal( const ceelo::DetectorResponse &resp,
                                                             const ceelo::GenerationOptions &options )
{
  if( !needsNearFieldTotal( resp ) )
    throw runtime_error( "withNearFieldTotal: the response has no near-field total to add." );

  const shared_ptr<ceelo::DetectorResponse> copy
                               = ceelo::DetectorResponse::from_xml_string( resp.to_xml_string() );
  if( !copy )
    throw runtime_error( "withNearFieldTotal: could not copy the response." );

  if( !ceelo::ResponseGenerator::add_near_field_total( *copy, options ) )
    throw runtime_error( "withNearFieldTotal: no near-field total was added." );

  return copy;
}//withNearFieldTotal(...)


void McUseNeeds::merge( const McUseNeeds &other )
{
  total_efficiency = (total_efficiency || other.total_efficiency);
  beside_or_behind = (beside_or_behind || other.beside_or_behind);
  if( (other.nearest_distance >= 0.0)
      && ((nearest_distance < 0.0) || (other.nearest_distance < nearest_distance)) )
    nearest_distance = other.nearest_distance;
}//McUseNeeds::merge(...)


McAssessment assessMcForUse( const DetectorPeakResponse &drf, const McUseNeeds &use )
{
  McAssessment answer;

  // A geometry CeeLo models: an attached response's, or a stated one Flat Disk has not switched off.
  const shared_ptr<const ceelo::GeometryDescriptor> geom = drf.geometry();
  if( !drf.isValid() || drf.isFixedGeometry() || !geom )
    return answer;

  const shared_ptr<const ceelo::DetectorResponse> resp = drf.ceeloResponse();
  const bool total_elsewhere = drf.hasTotalEfficiency();   //an explicit total-efficiency curve

  // Distances in units of the detector's transverse half-extent (~ the crystal radius).
  const double a = geom->transverse_half_extent() * PhysicalUnits::cm;
  const bool known = (use.nearest_distance >= 0.0) && (a > 0.0);
  const bool close = known && (use.nearest_distance < 2.0*a);
  const bool close_total = use.total_efficiency && known && (use.nearest_distance < a);
  answer.contact_profile = known && (use.nearest_distance < 0.25*a);
  answer.back_coverage = use.beside_or_behind;

  if( !resp )
  {
    if( close || use.beside_or_behind || (use.total_efficiency && !total_elsewhere) )
      answer.shortfall = McShortfall::NoResponse;
    return answer;
  }//if( no response )

  const bool no_total = use.total_efficiency && !resp->tot_eff.characterized() && !total_elsewhere;

  // The detector's measured characterization: only a total is generated for it, never a new FEP.
  if( drf.hasImportedGrid() )
  {
    if( no_total )
      answer.shortfall = McShortfall::NoTotal;
    return answer;
  }

  const bool has_back = !resp->eta_fep.cos_thetas.empty() && (resp->eta_fep.cos_thetas.front() < 0.0);
  if( use.beside_or_behind && !has_back )
    answer.shortfall = McShortfall::NoBackCoverage;
  else if( no_total )
    answer.shortfall = McShortfall::NoTotal;
  else if( close && resp->near_field.empty() )
    answer.shortfall = McShortfall::NoNearField;
  else if( close_total && needsNearFieldTotal( *resp ) )
    answer.shortfall = McShortfall::NoNearFieldTotal;

  // A full characterization keeps what the response already covers.
  answer.back_coverage = (answer.back_coverage || has_back);
  answer.contact_profile = (answer.contact_profile
                            || (resp->provenance.profile == ceelo::ResponseProfile::Contact));

  return answer;
}//assessMcForUse(...)


std::string mcShortfallDescription( const McShortfall shortfall )
{
  switch( shortfall )
  {
    case McShortfall::None:
      return "";
    case McShortfall::NoBackCoverage:
      return "The detector's response has no side & back coverage, but a source reaches beside or"
             " behind the detector; a Monte-Carlo characterization with side & back coverage"
             " (Detector Response -> Modify) would model it.";
    case McShortfall::NoTotal:
      return "The detector's response has no total efficiency, which cascade summing needs;"
             " generating one (Detector Response -> Modify) would provide it.";
    case McShortfall::NoNearField:
      return "The detector's response has no near-field Monte Carlo, but a source is within about"
             " two crystal radii of the detector, where near-field effects are of order percents; a"
             " full Monte-Carlo characterization (Detector Response -> Modify) would model them.";
    case McShortfall::NoResponse:
      return "The detector has a modeled geometry but no Monte-Carlo characterization, which"
             " this use needs (a close or off-axis source, or cascade summing's total efficiency);"
             " one can be generated in Detector Response -> Modify.";
    case McShortfall::NoNearFieldTotal:
      return "The detector's Monte-Carlo characterization predates near-field total efficiency, so"
             " close to the detector its total efficiency is low by up to a few percent and"
             " cascade-summing corrections under-state summing-out; Detector Response -> Modify can"
             " add it (a few minutes).";
  }//switch( shortfall )

  return "";
}//mcShortfallDescription(...)


std::string genericAttenuatorName( const double atomic_number,
                                   const double areal_density_g_cm2 )
{
  char buf[64] = { '\0' };
  snprintf( buf, sizeof(buf), "AN=%.4g, AD=%.4g g/cm2",
            atomic_number, areal_density_g_cm2 );
  return buf;
}//genericAttenuatorName(...)


bool parseGenericAttenuatorName( const std::string &text, double &atomic_number,
                                 double &areal_density_g_cm2 )
{
  // "AN=13.2, AD=1.35 g/cm2" - tolerant of spacing, case, and a missing unit.
  const string t = SpecUtils::to_lower_ascii_copy( text );
  const char * const spaces = " \t\r\n";

  // Reads the number of the first "`label` = number" at or past `pos`, and moves `pos` to its end
  auto read_value = [&t,spaces]( const char * const label, size_t &pos, double &out ) -> bool {
    for( pos = t.find( label, pos ); pos != string::npos; pos = t.find( label, pos + 1 ) )
    {
      const size_t equal = t.find_first_not_of( spaces, pos + strlen(label) );
      if( (equal == string::npos) || (t[equal] != '=') )
        continue;

      const size_t start = std::min( t.find_first_not_of( spaces, equal + 1 ), t.size() );
      pos = std::min( t.find_first_not_of( "0123456789.e+-", start ), t.size() );
      stringstream strm( t.substr( start, pos - start ) );
      if( !(strm >> out) || !strm.eof() )
        return false;
      // "1,5" may be meant as 1.5
      return ((pos + 1) >= t.size()) || (t[pos] != ',') || !std::isdigit( static_cast<unsigned char>(t[pos+1]) );
    }//for( loop over occurrences of label )

    return false;
  };//read_value lambda

  size_t pos = 0;
  double an = 0.0, ad = 0.0;
  if( !read_value( "an", pos, an ) || !read_value( "ad", pos, ad ) )
    return false;

  string unit = t.substr( pos );
  SpecUtils::erase_any_character( unit, spaces );
  SpecUtils::ireplace_all( unit, "^2", "2" );
  SpecUtils::ireplace_all( unit, "\xC2\xB2", "2" );  //superscript two
  if( unit == "mg/cm2" )
    ad *= 1.0E-3;
  else if( unit == "kg/m2" )
    ad *= 0.1;
  else if( !unit.empty() && (unit != "g/cm2") )
    return false;

  if( (an < 1.0) || (an > ceelo::kMaxZ) || (ad <= 0.0) )
    return false;

  atomic_number = an;
  areal_density_g_cm2 = ad;
  return true;
}//parseGenericAttenuatorName(...)


bool isVacuumMaterialName( const std::string &name )
{
  std::string s = name;
  SpecUtils::trim( s );
  SpecUtils::to_lower_ascii( s );
  return s.empty() || (s == "void") || (s == "vacuum") || (s == "galactic")
         || (s == "galactic vacuum") || (s == "none");
}//isVacuumMaterialName(...)


ceelo::MaterialSpec vacuumMaterialSpec()
{
  ceelo::MaterialSpec spec;
  spec.name = "vacuum";
  spec.density_g_per_cm3 = 1.0e-25;
  spec.composition = { ceelo::MaterialComponent{ 1, 1.0 } };
  return spec;
}//vacuumMaterialSpec()

}//namespace CeeLoUtils
