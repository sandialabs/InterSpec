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

/* GADRAS-scatter effect on cascade corrections (quantification, per plan).
 Net summing factor C_net with vs without the ShieldScatterAugment term, for
 point sources at 10 cm from the Detective-X model grounded to the LANL curve
 (test_CascadeSummingFit's `CascadeScatterQuantification` case, analytic + DRF
 curves, no MC):

   Co-60  1173 keV behind Fe 10 mm:  no-scatter 0.9888  with 0.9831  (-0.57%)
   Co-60  1173 keV behind Pb  6 mm:  no-scatter 0.9884  with 0.9858  (-0.26%)
   Ba-133  356 keV behind Fe 10 mm:  ~1.0000          ~1.0000       (<0.01%)
   Ba-133  356 keV behind Pb  6 mm:  ~1.0000          ~1.0000       (<0.01%)

 The scatter continuum keeps the coincident partner's TOTAL efficiency higher
 than pure transmission predicts, so it slightly deepens summing-OUT (C_net a
 few tenths of a percent lower for Co-60).  For Ba-133 behind shielding the
 low-energy coincidence partners are removed by differential transmission, so
 there is little summing left and the scatter term is negligible.  In all cases
 the effect is <~0.6% on C_net: the shielding effect on summing is
 transmission-dominated and the scatter augmentation is a second-order restore
 (see mc_det_eff_plan/studies/cascade/cascade_shield_gadras_benchmark.md,
 Result 2).  The full shielded correction (transmission + this augmentation) is
 validated end-to-end by the shielded-point truth gates in
 test_CascadeSummingFit (Co-60/Ba-133 behind Al/Fe/Pb pass).
 */

#include "InterSpec_config.h"

#include <map>
#include <set>
#include <cmath>
#include <mutex>
#include <string>
#include <memory>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <stdexcept>

#include "SandiaDecay.h"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"

#include "io/DetectorResponse.h"
#include "cascade/CascadeTypes.h"
#include "cascade/AnalyticCascade.h"
#include "cascade/SandiaDecayCascade.h"

#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/MakeFixedGeomResponse.h"

using namespace std;

namespace GammaInteractionCalc
{

// ============================ ShieldScatterAugment ==========================

ShieldScatterAugment::ShieldScatterAugment()
{
}


void ShieldScatterAugment::build( const std::vector<double> &energies,
                                  const std::function<double(double)> &eps_totint,
                                  const double fracH,
                                  const std::string &data_directory )
{
  m_energies.clear();
  m_table.clear();

  if( energies.empty() )
    return;

  const string db_path = SpecUtils::append_path( data_directory,
                                                 "sandia.shieldscatter.db" );
  const GadrasShieldScatter scatter( db_path );  //throws on failure

  // Grid axes.  AD includes a zero anchor (no shield => no scatter); AN spans
  //  the tabulated range and clamps outside (see evaluate()).
  m_an_grid = { 4.0, 13.0, 26.0, 42.0, 60.0, 82.0,
                scatter.maxAtomicNumber() };
  m_ad_grid = { 0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0,
                scatter.maxArealDensity() };

  m_energies = energies;
  std::sort( begin(m_energies), end(m_energies) );

  const double frac_h = std::max( 0.0, std::min( 1.0, fracH ) );

  m_table.assign( m_energies.size() * m_an_grid.size() * m_ad_grid.size(), 0.0 );

  vector<double> bounds, scatter_per_leak;
  for( size_t ei = 0; ei < m_energies.size(); ++ei )
  {
    const double energy = m_energies[ei];
    if( energy < 20.0 )
      continue;  //nothing meaningfully scatters through a shield at these energies

    const double eps_primary = eps_totint( energy );
    if( eps_primary <= 1.0E-8 )
      continue;

    scatter.groupBounds( energy, bounds );

    // Intrinsic total efficiency at the scatter-group centers; contributions
    //  below 15 keV are dropped (they do not reach the crystal, and the DRF
    //  curve is typically not defined there).
    vector<double> eps_at_center( scatter.groupCount(), 0.0 );
    for( int k = 0; k < scatter.groupCount(); ++k )
    {
      const double center = 0.5*(bounds[k] + bounds[k+1]);
      if( center >= 15.0 )
        eps_at_center[k] = eps_totint( center );
    }

    for( size_t ai = 0; ai < m_an_grid.size(); ++ai )
    {
      for( size_t di = 0; di < m_ad_grid.size(); ++di )
      {
        const double ad = m_ad_grid[di];
        if( ad <= 0.0 )
          continue;  //A(AD = 0) = 0 anchor

        // Per-uncollided-LEAKAGE-photon scatter groups; the augment term in
        //  eps_tot_shielded = eps_tot_bare*( T + A ) needs per-SOURCE-photon
        //  scatter, i.e. T * S_leak - so scale by GADRAS's own transmission.
        scatter.computeShieldScatter( energy, m_an_grid[ai], ad, frac_h,
                                      0.0 /*point-in-sphere*/, scatter_per_leak );

        vector<float> answer;
        vector<float> binning( bounds.size() - 1 );
        for( size_t k = 0; (k + 1) < bounds.size(); ++k )
          binning[k] = static_cast<float>( bounds[k] );
        const float transmitted = scatter.getContinuum( answer, static_cast<float>(energy),
                                        1.0f, static_cast<float>(m_an_grid[ai]),
                                        static_cast<float>(ad),
                                        static_cast<float>(frac_h), binning, 0.0f );
        (void)transmitted;  //getContinuum already scales `answer` per source photon

        double aug = 0.0;
        for( size_t k = 0; (k < answer.size()) && (k < eps_at_center.size()); ++k )
          aug += static_cast<double>(answer[k]) * eps_at_center[k] / eps_primary;

        m_table[ (ei*m_an_grid.size() + ai)*m_ad_grid.size() + di ] = aug;
      }//for( AD grid )
    }//for( AN grid )
  }//for( energies )
}//ShieldScatterAugment::build(...)


void ShieldScatterAugment::buildFrom( const ShieldScatterAugment &other, const std::vector<double> &energies )
{
  m_energies.clear();
  m_table.clear();
  m_an_grid = other.m_an_grid;
  m_ad_grid = other.m_ad_grid;

  if( energies.empty() || other.m_energies.empty() )
    return;

  m_energies = energies;
  std::sort( begin(m_energies), end(m_energies) );

  const size_t per_energy = m_an_grid.size() * m_ad_grid.size();
  m_table.assign( m_energies.size() * per_energy, 0.0 );

  const vector<double> &from = other.m_energies;
  for( size_t ei = 0; ei < m_energies.size(); ++ei )
  {
    const double energy = m_energies[ei];
    if( energy < from.front() )
      continue;  //below what `other` covers: no scatter, as below build()'s own floor

    const size_t upper = static_cast<size_t>( std::upper_bound( begin(from), end(from), energy ) - begin(from) );
    const size_t lo = (upper > 0) ? (upper - 1) : size_t(0);
    const size_t hi = std::min( upper, from.size() - 1 );
    const double frac = (hi > lo) ? (std::log( energy/from[lo] ) / std::log( from[hi]/from[lo] )) : 0.0;

    for( size_t i = 0; i < per_energy; ++i )
      m_table[ei*per_energy + i] = (1.0 - frac)*other.m_table[lo*per_energy + i] + frac*other.m_table[hi*per_energy + i];
  }//for( loop over energies )
}//ShieldScatterAugment::buildFrom(...)


// ============================ CascadeSummingCalc ============================

namespace
{
  /** Age bucket: ~2% steps in log-age, so fitting the age does not force a
   cascade re-enumeration every iteration.
   */
  int age_bucket( const double age )
  {
    const double age_s = age / PhysicalUnits::second;
    if( age_s <= 1.0 )
      return -1;
    return static_cast<int>( std::floor( 115.0 * std::log10(age_s) ) );
  }
}//namespace


namespace
{
  /** Every emission energy (keV, sorted) a cascade evaluation of these cascades can query the
   efficiencies at: cascade members, the daughters' K/L x-ray lines, and 511.
   */
  vector<double> partner_energies_of( const vector<shared_ptr<const vector<ceelo::DecayCascade>>> &all )
  {
    set<double> energies;
    set<int> daughter_zs;
    for( const shared_ptr<const vector<ceelo::DecayCascade>> &casc : all )
    {
      for( const ceelo::DecayCascade &dc : *casc )
      {
        for( const ceelo::CascadeMember &m : dc.members )
        {
          if( m.energy_keV >= 5.0 )
            energies.insert( m.energy_keV );
        }
        const int z = dc.daughter_Z ? dc.daughter_Z : dc.level_scheme.daughter_Z;
        if( z > 0 )
          daughter_zs.insert( z );
      }//for( branches )
    }//for( nuclides )

    for( const int z : daughter_zs )
    {
      for( const ceelo::detail::XrayLine &ln : ceelo::detail::k_lines(z) )
        if( ln.energy >= 5.0 )
          energies.insert( ln.energy );
      for( int s = 0; s < 3; ++s )
        for( const ceelo::detail::XrayLine &ln : ceelo::detail::l_lines(z, s) )
          if( ln.energy >= 5.0 )
            energies.insert( ln.energy );
    }//for( daughter Zs )

    energies.insert( 510.998950 );  //annihilation

    return vector<double>( begin(energies), end(energies) );
  }//partner_energies_of(...)
}//namespace


namespace
{
  /** Cascade sets whose members together cover every emission any evaluation of `nuc` can query, at
   ANY age: each member of the decay chain enumerated on its own (pure parent, age zero), so every
   branch of the chain appears once.  The corrections age a chain from a pure parent, which has no
   progeny at all at age zero; and SandiaDecay's activities of deep, slow-growing progeny underflow
   to zero at small ages - so enumerating at the source age (or any one age) is not a superset over
   the ages an age fit may move through.
   */
  vector<shared_ptr<const vector<ceelo::DecayCascade>>> chain_cascades(
                                                          const SandiaDecay::Nuclide *nuc )
  {
    vector<shared_ptr<const vector<ceelo::DecayCascade>>> answer;
    for( const SandiaDecay::Nuclide * const member : nuc->descendants() )
    {
      ceelo::cascade_adapter::CascadeOptions opts;
      opts.age_seconds = 0.0;
      opts.prompt_equilibrium = false;
      answer.push_back( make_shared<const vector<ceelo::DecayCascade>>(
                                      ceelo::cascade_adapter::build_cascades( member, opts ) ) );
    }
    return answer;
  }//chain_cascades(...)
}//namespace


std::vector<double> CascadeSummingCalc::partnerEnergies(
              const std::vector<std::pair<const SandiaDecay::Nuclide *,double>> &nuclide_ages )
{
  vector<shared_ptr<const vector<ceelo::DecayCascade>>> all;
  for( const pair<const SandiaDecay::Nuclide *,double> &na : nuclide_ages )
  {
    if( !na.first )
      continue;
    const vector<shared_ptr<const vector<ceelo::DecayCascade>>> sets = chain_cascades( na.first );
    all.insert( end(all), begin(sets), end(sets) );
  }

  return partner_energies_of( all );
}//partnerEnergies(...)


int CascadeSummingCalc::ageCacheBucket( const double age )
{
  return age_bucket( age );
}//ageCacheBucket(...)


CascadeSummingCalc::CascadeSummingCalc(
              const std::vector<std::pair<const SandiaDecay::Nuclide *,double>> &nuclide_initial_ages,
              const std::vector<std::pair<double,double>> &peak_energy_widths,
              const double photopeak_cluster_sigma,
              const std::shared_ptr<const DetectorPeakResponse> &drf,
              const double shield_fracH,
              const bool shields_present,
              const std::string &data_directory,
              const std::vector<const SandiaDecay::Nuclide *> &age_fit_nuclides,
              const bool angular_correlation,
              const std::vector<double> &extra_partner_energies )
  : m_angular_correlation( angular_correlation )
{
  if( !drfHasNeededInfo(drf) )
    throw runtime_error( "Cascade summing correction requires the detector"
        " response to have total-efficiency information; add it via the"
        " detector editor (Detector Response Select -> Modify), e.g. by"
        " attaching a Monte-Carlo characterization." );

  // The fit's peak windows: clustering matches lines within
  //  photopeak_cluster_sigma * sigma of the peak's gamma energy.
  for( const pair<double,double> &ew : peak_energy_widths )
  {
    ceelo::PeakWindow win;
    win.energy_keV = ew.first;
    win.tolerance_keV = std::max( 0.25, photopeak_cluster_sigma * ew.second );
    m_windows.push_back( win );
  }

  // Pre-enumerate cascades at the starting ages, and collect every emission
  //  energy an evaluation can query (gammas, vacancy K/L x-ray lines, 511) - at any age, for a
  //  nuclide whose age may be fit (see chain_cascades()).
  vector<shared_ptr<const vector<ceelo::DecayCascade>>> all_cascades;
  for( const pair<const SandiaDecay::Nuclide *,double> &na : nuclide_initial_ages )
  {
    all_cascades.push_back( cascades( na.first, na.second ) );
    const bool age_may_change = (std::find( begin(age_fit_nuclides), end(age_fit_nuclides), na.first )
                                  != end(age_fit_nuclides));
    if( age_may_change )
    {
      const vector<shared_ptr<const vector<ceelo::DecayCascade>>> sets = chain_cascades( na.first );
      all_cascades.insert( end(all_cascades), begin(sets), end(sets) );
    }
  }

  m_partner_energies = partner_energies_of( all_cascades );

  // Energies the caller will query beyond the cascades' own (kept sorted).  One within 0.25 keV of
  //  an entry is already served by it - and ShieldScatterAugment::evaluate takes the FIRST entry
  //  within 0.25 keV, so a near-duplicate would be shadowed there anyway.
  for( const double energy : extra_partner_energies )
  {
    if( !(energy > 0.0) || (nearestEnergyIndex( m_partner_energies, energy ) >= 0) )
      continue;
    m_partner_energies.insert( std::upper_bound( begin(m_partner_energies), end(m_partner_energies), energy ),
                               energy );
  }

  // The detector-side constants of every partner energy; see #partnerFepIntrinsic.
  for( const double energy : m_partner_energies )
  {
    double fep_int = 0.0, tot_int = 0.0;
    try
    {
      fep_int = drf->farFieldIntrinsicEfficiency( static_cast<float>(energy) );
      // CeeLo-aware, and returns 0 (rather than throwing) when the DRF has no total-efficiency
      //  info - the CeeLo-response case, where the total lives in the response, not a separate curve.
      tot_int = drf->totalIntrinsicEfficiencyAny( static_cast<float>(energy) );
    }catch( std::exception & )
    {
    }
    m_partner_fep_int.push_back( std::max( 0.0, fep_int ) );
    m_partner_tot_int.push_back( std::max( 0.0, tot_int ) );
  }//for( partner energies )

  if( shields_present )
  {
    const std::function<double(double)> eps_totint = [drf]( double energy ) -> double {
      try
      {
        // Only the energy SHAPE matters (the table uses ratios); a fixed-geometry DRF has no
        //  diameter or distance to divide out, so use its curve as is.
        if( drf->isFixedGeometry() )
          return drf->totalIntrinsicEfficiency( static_cast<float>(energy) );

        return drf->totalEfficiencyEval( static_cast<float>(energy), 0.0, 0.0,
                                         1.0E6*PhysicalUnits::cm ).value
               / DetectorPeakResponse::fractionalSolidAngle(
                          drf->detectorDiameter(),
                          1.0E6*PhysicalUnits::cm + drf->detectorSetback() );
      }catch( std::exception & )
      {
        return 0.0;
      }
    };

    m_scatter.build( m_partner_energies, eps_totint, shield_fracH, data_directory );

#if( PERFORM_DEVELOPER_CHECKS )
    // The scatter term must demonstrably engage for a real shield.
    if( m_scatter.valid() && !m_partner_energies.empty() )
    {
      double test_e = 661.0;
      for( const double e : m_partner_energies )
        if( (e > 300.0) && (e < 1500.0) ){ test_e = e; break; }
      const double a = m_scatter.evaluate( test_e, 26.0, 8.0 );
      assert( (a > 0.0) || (eps_totint(test_e) <= 1.0E-8) );
    }
#endif
  }//if( shields_present )
}//CascadeSummingCalc constructor


CascadeSummingCalc::CascadeSummingCalc( const CascadeSummingCalc &other,
                    const std::vector<std::pair<double,double>> &peak_energy_widths,
                    const double photopeak_cluster_sigma )
  : m_angular_correlation( other.m_angular_correlation ),
    m_partner_energies( other.m_partner_energies ),
    m_partner_fep_int( other.m_partner_fep_int ),
    m_partner_tot_int( other.m_partner_tot_int ),
    m_scatter( other.m_scatter )
{
  // Windows are the only peak-dependent state; rebuild just those.
  for( const pair<double,double> &ew : peak_energy_widths )
  {
    ceelo::PeakWindow win;
    win.energy_keV = ew.first;
    win.tolerance_keV = std::max( 0.25, photopeak_cluster_sigma * ew.second );
    m_windows.push_back( win );
  }

  // Carry over the memoized cascades, so the (expensive) per-nuclide enumeration is not redone.
  std::lock_guard<std::mutex> lock( other.m_cascade_mutex );
  m_cascades = other.m_cascades;
}//CascadeSummingCalc re-windowing constructor


bool CascadeSummingCalc::drfHasNeededInfo( const std::shared_ptr<const DetectorPeakResponse> &drf )
{
  if( !drf || !drf->isValid() )
    return false;

  // A fixed-geometry DRF's efficiencies are the curves themselves: it needs a total curve (a total
  //  only inside a CeeLo response is read as 0 on that path), and a FEP curve whose per-decay
  //  normalization is known - a per-gram / per-area curve of unknown scale would mis-scale the
  //  sum-in term.
  if( drf->isFixedGeometry() )
    return drf->hasTotalEfficiency() && (MakeFixedGeomResponse::perDecayFepScale( *drf ) > 0.0);

  return drf->hasAnyTotalEfficiencyInfo();
}


std::shared_ptr<const DetectorPeakResponse> CascadeSummingCalc::exampleDetector()
{
  static std::mutex s_mutex;
  static std::shared_ptr<const DetectorPeakResponse> s_det;
  static std::string s_tried_dir;
  static bool s_tried = false;

  // A failure is only remembered for the data directory it was for: a call made before the directory is
  //  set must not disable the response for the rest of the process.
  const string data_dir = InterSpec::staticDataDirectory();

  std::lock_guard<std::mutex> lock( s_mutex );
  if( s_det || (s_tried && (s_tried_dir == data_dir)) )
    return s_det;
  s_tried = true;
  s_tried_dir = data_dir;

  try
  {
    const string path = SpecUtils::append_path( data_dir, "cascade_summing_example_response.xml" );
#ifdef _WIN32
    std::ifstream input( SpecUtils::convert_from_utf8_to_utf16(path).c_str(), std::ios::in | std::ios::binary );
#else
    std::ifstream input( path.c_str(), std::ios::in | std::ios::binary );
#endif
    if( !input.is_open() )
      throw std::runtime_error( "could not open '" + path + "'" );

    std::stringstream strm;
    strm << input.rdbuf();

    shared_ptr<DetectorPeakResponse> drf = make_shared<DetectorPeakResponse>( "CascadeSummingExample",
                                                                 "cascade summing example detector" );
    drf->setIntrinsicEfficiencyFormula( "1.0", 5.0*PhysicalUnits::cm, PhysicalUnits::keV,
                                        0.0f, 0.0f,
                                        DetectorPeakResponse::EffGeometryType::FarFieldIntrinsic );
    drf->setCeeloResponse( ceelo::DetectorResponse::from_xml_string( strm.str() ) );
    s_det = drf;
  }catch( std::exception &e )
  {
    cerr << "Failed to load cascade-summing example detector: " << e.what() << endl;
    s_det = nullptr;
  }//try / catch

  return s_det;
}//exampleDetector()


double CascadeSummingCalc::estimateMaxSummingMagnitude(
                              const std::shared_ptr<const DetectorPeakResponse> &input_drf,
                              const double distance )
{
  if( !drfHasNeededInfo(input_drf) )
    return 0.0;

  // A stated geometry with no response through its curve transfer, as the fit's default (Auto) model has it.
  const std::shared_ptr<const DetectorPeakResponse> drf = CeeLoUtils::geometryModeledDrf( input_drf );

  double max_tot = 0.0;
  for( const double energy : { 150.0, 300.0, 600.0, 1000.0, 1500.0 } )
  {
    try
    {
      if( drf->isFixedGeometry() )
      {
        max_tot = std::max( max_tot,
            static_cast<double>( drf->totalIntrinsicEfficiency( static_cast<float>(energy) ) ) );
      }else
      {
        const DetectorPeakResponse::EffEval eval
              = drf->totalEfficiencyEval( static_cast<float>(energy), 0.0, 0.0, distance );
        max_tot = std::max( max_tot, eval.value );
      }
    }catch( std::exception & )
    {
    }
  }//for( sample energies )

  return max_tot;
}//estimateMaxSummingMagnitude(...)


double CascadeSummingCalc::detectorFepEffAbs( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                              const double energy, const double theta,
                                              const double phi, const double distance )
{
  if( !drf || !drf->isValid() )
    return 0.0;

  try
  {
    if( drf->isFixedGeometry() )
    {
      // The curve per unit mass/area (FixedGeomActPerGram etc.) - summing wants it per decay.
      const double scale = MakeFixedGeomResponse::perDecayFepScale( *drf );
      return (scale > 0.0) ? (drf->farFieldIntrinsicEfficiency( static_cast<float>(energy) ) / scale) : 0.0;
    }

    const DetectorPeakResponse::EffEval eval
          = drf->fepEfficiencyEval( static_cast<float>(energy), theta, phi, distance );
    return std::max( 0.0, eval.value );
  }catch( std::exception & )
  {
    return 0.0;
  }
}//detectorFepEffAbs(...)


double CascadeSummingCalc::detectorTotEffAbs( const std::shared_ptr<const DetectorPeakResponse> &drf,
                                              const double energy, const double theta,
                                              const double phi, const double distance )
{
  if( !drf || !drf->isValid() )
    return 0.0;

  try
  {
    if( drf->isFixedGeometry() )
      return drf->totalIntrinsicEfficiency( static_cast<float>(energy) );

    const DetectorPeakResponse::EffEval eval
          = drf->totalEfficiencyEval( static_cast<float>(energy), theta, phi, distance );
    return std::max( 0.0, eval.value );
  }catch( std::exception & )
  {
    return 0.0;
  }
}//detectorTotEffAbs(...)


bool CascadeSummingCalc::responseDirectionMoments( const ceelo::DetectorResponse &response,
                                                   const ceelo::ApertureQuadrature &quadrature,
                                                   const double energy, const bool fep,
                                                   ceelo::DirectionMoments &moments )
{
  std::vector<double> weights;
  std::vector<Eigen::Vector3d> dirs;
  if( fep || !response.tot_eff.characterized() )
    response.fep_ray_weights( energy, quadrature, weights, dirs );
  else
    response.total_ray_weights( energy, quadrature, weights, dirs );

  ceelo::DirectionMomentAccumulator acc;
  for( size_t i = 0; i < weights.size(); ++i )
    acc.add( weights[i], dirs[i].x(), dirs[i].y(), dirs[i].z() );

  bool ok = false;
  moments = acc.result( &ok );
  return ok;
}//responseDirectionMoments(...)


CascadeSummingCalc::DirectionMomentsFcn CascadeSummingCalc::detectorDirectionMoments(
                                          const std::shared_ptr<const DetectorPeakResponse> &drf,
                                          const double theta, const double phi,
                                          const double distance )
{
  if( !drf || !drf->isValid() || drf->isFixedGeometry() )
    return DirectionMomentsFcn();

  const shared_ptr<const ceelo::DetectorResponse> response = drf->ceeloResponse();
  if( !response )
  {
    // The flat-disk model: one cone for every energy.
    const double radius = 0.5 * drf->detectorDiameter();
    const ceelo::DirectionMoments cone = ceelo::DirectionMoments::flat_disk( radius,
                                                            distance + drf->detectorSetback() );
    return [cone]( double, bool, ceelo::DirectionMoments &moments ) -> bool {
      moments = cone;
      return true;
    };
  }//if( no response )

  // The same source position #detectorFepEffAbs queries, traced once here.
  const Eigen::Vector3d pos = CeeLoUtils::sourcePositionFromFace( response->descriptor, theta, phi,
                                                                  distance / PhysicalUnits::cm );
  shared_ptr<const ceelo::ApertureQuadrature> quadrature;
  try
  {
    quadrature = make_shared<const ceelo::ApertureQuadrature>( response->make_quadrature( pos ) );
  }catch( std::exception & )
  {
    return DirectionMomentsFcn();
  }

  struct Memo
  {
    std::mutex mutex;
    std::map<std::pair<double,bool>,std::pair<bool,ceelo::DirectionMoments>> values;
  };
  const shared_ptr<Memo> memo = make_shared<Memo>();

  return [response, quadrature, memo]( const double energy, const bool fep,
                                       ceelo::DirectionMoments &moments ) -> bool {
    const pair<double,bool> key( energy, fep );
    {
      std::lock_guard<std::mutex> lock( memo->mutex );
      const auto pos = memo->values.find( key );
      if( pos != end(memo->values) )
      {
        moments = pos->second.second;
        return pos->second.first;
      }
    }

    bool ok = false;
    try
    {
      ok = responseDirectionMoments( *response, *quadrature, energy, fep, moments );
    }catch( std::exception & )
    {
      ok = false;
    }

    std::lock_guard<std::mutex> lock( memo->mutex );
    memo->values.emplace( key, make_pair( ok, moments ) );
    return ok;
  };
}//detectorDirectionMoments(...)


namespace
{
  /** Lazily-filled log-spaced interpolation of one efficiency function.
   See CascadeSummingCalc::interpolatedEff for why this exists.
   */
  class EffTable
  {
  public:
    EffTable( std::function<double(double)> fcn )
    : m_fcn( std::move(fcn) )
    {
      m_energies.resize( sm_num_points );
      for( size_t i = 0; i < sm_num_points; ++i )
        m_energies[i] = sm_min_energy * std::pow( sm_max_energy/sm_min_energy,
                                                  double(i)/double(sm_num_points - 1) );
      m_values.assign( sm_num_points, -1.0 );   //-1 -> not yet evaluated
    }

    double value( const double energy ) const
    {
      if( !m_fcn )
        return 0.0;

      if( (energy < sm_min_energy) || (energy > sm_max_energy) )
        return std::max( 0.0, m_fcn(energy) );

      std::lock_guard<std::mutex> lock( m_mutex );

      const std::vector<double>::const_iterator pos
            = std::lower_bound( begin(m_energies), end(m_energies), energy );
      if( pos == begin(m_energies) )
        return evaluate( 0 );

      //The last grid point can land a hair below sm_max_energy after rounding.
      if( pos == end(m_energies) )
        return evaluate( m_energies.size() - 1 );

      const size_t hi = static_cast<size_t>( pos - begin(m_energies) );
      const double e0 = m_energies[hi-1], e1 = m_energies[hi];
      const double v0 = evaluate( hi-1 ), v1 = evaluate( hi );

      //Efficiency is close to a power law in energy, so interpolate in log-log
      //  where both ends are positive; fall back to linear across a zero.
      const double f = (std::log(energy) - std::log(e0)) / (std::log(e1) - std::log(e0));
      if( (v0 > 0.0) && (v1 > 0.0) )
        return std::exp( std::log(v0) + f*(std::log(v1) - std::log(v0)) );
      return v0 + f*(v1 - v0);
    }//value(...)

  private:
    double evaluate( const size_t i ) const
    {
      if( m_values[i] < 0.0 )
        m_values[i] = std::max( 0.0, m_fcn( m_energies[i] ) );
      return m_values[i];
    }

    static const size_t sm_num_points = 256;
    static constexpr double sm_min_energy = 5.0;     //keV
    static constexpr double sm_max_energy = 3500.0;  //keV

    const std::function<double(double)> m_fcn;
    std::vector<double> m_energies;
    mutable std::mutex m_mutex;
    mutable std::vector<double> m_values;
  };//class EffTable
}//namespace


std::function<double(double)> CascadeSummingCalc::interpolatedEff(
                                          const std::string &key,
                                          std::function<double(double)> fcn )
{
  if( !fcn )
    return fcn;

  static std::mutex s_mutex;
  static std::vector<std::pair<std::string,std::shared_ptr<const EffTable>>> s_cache;

  std::shared_ptr<const EffTable> table;

  {
    std::lock_guard<std::mutex> lock( s_mutex );
    for( const std::pair<std::string,std::shared_ptr<const EffTable>> &kv : s_cache )
    {
      if( kv.first == key )
        table = kv.second;
    }

    if( !table )
    {
      table = std::make_shared<const EffTable>( std::move(fcn) );
      s_cache.emplace_back( key, table );
      if( s_cache.size() > 8 )   //a handful of detector/distance combinations
        s_cache.erase( begin(s_cache) );
    }
  }

  return [table]( double energy ) -> double { return table->value( energy ); };
}//interpolatedEff(...)


CascadeSummingCalc::CachedCascades CascadeSummingCalc::cachedCascades(
                            const SandiaDecay::Nuclide *nuc, const double age ) const
{
  if( !nuc )
    throw runtime_error( "CascadeSummingCalc::cascades: null nuclide" );

  const pair<const SandiaDecay::Nuclide *,int> key( nuc, age_bucket(age) );

  {
    std::lock_guard<std::mutex> lock( m_cascade_mutex );
    const auto pos = m_cascades.find( key );
    if( pos != end(m_cascades) )
      return pos->second;
  }

  // Age the chain from a pure parent, exactly as the fit ages its own lines
  //  (NuclideMixture::addNuclideByActivity, then the source age) - not with SandiaDecay's prompt
  //  equilibrium, which would give e.g. U-234 its whole Ra-226 chain, and young Th-232 its full
  //  chain.  Other defaults: include_xrays, vacancy_xray_model, include_annihilation and
  //  angular_correlations all on.
  ceelo::cascade_adapter::CascadeOptions opts;
  opts.age_seconds = age / PhysicalUnits::second;
  opts.prompt_equilibrium = false;

  CachedCascades entry;
  entry.age = age;
  entry.cascades = make_shared<const vector<ceelo::DecayCascade>>(
                          ceelo::cascade_adapter::build_cascades( nuc, opts ) );
  entry.model = make_shared<const ceelo::AnalyticCascadeModel>( entry.cascades );

  // If another thread filled this bucket meanwhile, use its entry, so every evaluation in a bucket
  //  sees the same cascades (callers memoise per bucket - see #ageCacheBucket).
  std::lock_guard<std::mutex> lock( m_cascade_mutex );
  return m_cascades.emplace( key, entry ).first->second;
}//cachedCascades(...)


std::shared_ptr<const std::vector<ceelo::DecayCascade>> CascadeSummingCalc::cascades(
                            const SandiaDecay::Nuclide *nuc, const double age ) const
{
  return cachedCascades( nuc, age ).cascades;
}//cascades(...)


double CascadeSummingCalc::enumerationAge( const SandiaDecay::Nuclide *nuc, const double age ) const
{
  return cachedCascades( nuc, age ).age;
}//enumerationAge(...)


std::shared_ptr<const ceelo::AnalyticCascadeModel> CascadeSummingCalc::cascadeModel(
                            const SandiaDecay::Nuclide *nuc, const double age ) const
{
  return cachedCascades( nuc, age ).model;
}//cascadeModel(...)

}//namespace GammaInteractionCalc
