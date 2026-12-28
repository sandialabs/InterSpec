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

#include <set>
#include <cmath>
#include <string>
#include <vector>
#include <memory>
#include <cctype>
#include <limits>
#include <istream>
#include <fstream>
#include <sstream>
#include <utility>
#include <sstream>
#include <algorithm>
#include <stdexcept>

#include <rapidxml/rapidxml.hpp>

#include <boost/bind.hpp>
#include <boost/function.hpp>
#include <boost/asio/deadline_timer.hpp>

#include <Wt/WServer.h>
#include <Wt/WIOService.h>


#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/DateTime.h"
#include "SpecUtils/SpecFile.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"

#include "InterSpec/DrfSelect.h"
#include "io/ResponseKernel.h"

#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/InterSpec.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/CascadeScatterModel.h"
#include "InterSpec/DetectorEffG2kPar.h"
#include "InterSpec/MakeFixedGeomResponse.h"
#include "InterSpec/WarningWidget.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
// For the shared templated helpers used by this double-only legacy mirror so it stays consistent
//  with the templated Ceres path: one_minus_exp_neg_over_x, sphere_exp_norm_factor,
//  cyl_side_exp_norm_factor (variant-2 trace-source normalization) and sphere_exit_distance_scaled,
//  cylinder_source_exit_scaled (zero-thickness-safe ray tracing).  Self-contained for double use
//  (dummy ceres namespace fallback inside).
#include "InterSpec/GammaInteractionCalc_imp.hpp"

using namespace std;

#if( DEBUG_RAYTRACE_CALCS )
#include <map>
#include <mutex>
// The stdout lock now lives with the tracing, in GammaInteractionCalc_imp.hpp
//  (#raytrace_debug_mutex), so the templated/Ceres path traces through the same lock.

#  ifdef NDEBUG
static_assert( 0, "Disable DEBUG_RAYTRACE_CALCS for release builds" );
#  else
#    ifndef _MSC_VER
#      warning "DEBUG_RAYTRACE_CALCS is enabled"
#    else
#      pragma message("Warning: DEBUG_RAYTRACE_CALCS is enabled")
#    endif //_MSC_VER / else
#  endif //NDEBUG / else
#endif //DEBUG_RAYTRACE_CALCS

namespace GammaInteractionCalc
{

namespace
{
  /** The shield stack's AD-weighted hydrogen mass fraction at the shieldings' STARTING dimensions (a
   fixed, second-order input of the shield-scatter table), and whether any shielding has mass. */
  double shield_stack_hydrogen_fraction( const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                         bool &shields_present )
  {
    double h_mass = 0.0, total_mass = 0.0;
    shields_present = false;
    for( const ShieldingSourceFitCalc::ShieldingInfo &shield : shieldings )
    {
      if( shield.m_isGenericMaterial )
      {
        const double ad = shield.m_dimensions[1] * PhysicalUnits::cm2 / PhysicalUnits::g;
        shields_present = (shields_present || (ad > 0.0));
        total_mass += std::max( 0.0, ad );
      }else if( shield.m_material )
      {
        const double thick = shield.m_dimensions[0];
        const double ad = shield.m_material->density * thick
                          * PhysicalUnits::cm2 / PhysicalUnits::g;
        shields_present = (shields_present || (ad > 0.0));
        total_mass += std::max( 0.0, ad );
        h_mass += std::max( 0.0, ad ) * material_hydrogen_mass_fraction( *shield.m_material );
      }
    }//for( shieldings )
    return (total_mass > 0.0) ? (h_mass / total_mass) : 0.0;
  }//shield_stack_hydrogen_fraction(...)


  /** When the peaks used stop distinguishing ages past some age, the fit's upper age bound is set to
   this multiple of that age, giving the optimizer room to settle in the flat region. */
  const double ns_effective_max_age_bound_factor = 2.0;

  template<typename Dest, typename Src>
  void copySourceFitBase( Dest &dst, const Src &src )
  {
    dst.nuclide = src.nuclide;
    dst.activity = src.activity;
    dst.fitActivity = src.fitActivity;
    dst.age = src.age;
    dst.fitAge = src.fitAge;
    dst.ageDefiningNuc = src.ageDefiningNuc;
    dst.sourceType = src.sourceType;
    dst.activityUncertainty = src.activityUncertainty;
    dst.ageUncertainty = src.ageUncertainty;
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    dst.truthActivity = src.truthActivity;
    dst.truthActivityTolerance = src.truthActivityTolerance;
    dst.truthAge = src.truthAge;
    dst.truthAgeTolerance = src.truthAgeTolerance;
#endif
  }


  /** Returns the materials composition by mass fraction, largest first, ex. "N 75.5%, O 23.2%". */
  string material_composition_str( const Material &mat )
  {
    vector<pair<string,double>> components;
    for( const Material::NuclideFractionPair &nuc_frac : mat.nuclides )
    {
      if( nuc_frac.first && (nuc_frac.second > 0.0f) )
        components.emplace_back( nuc_frac.first->symbol, nuc_frac.second );
    }

    for( const Material::ElementFractionPair &el_frac : mat.elements )
    {
      if( el_frac.first && (el_frac.second > 0.0f) )
        components.emplace_back( el_frac.first->symbol, el_frac.second );
    }

    std::stable_sort( begin(components), end(components),
      []( const pair<string,double> &lhs, const pair<string,double> &rhs ){
        return lhs.second > rhs.second;
    } );

    string answer;
    for( const pair<string,double> &comp : components )
      answer += (answer.empty() ? "" : ", ") + comp.first + " "
                + SpecUtils::printCompact( 100.0*comp.second, 3 ) + "%";

    return answer;
  }//string material_composition_str( const Material &mat )
}//unnamed namespace

rapidxml::xml_node<char> *ShieldSourceConfig::serialize( rapidxml::xml_node<char> *base_node ) const
{
  if( !base_node )
    throw runtime_error( "ShieldSourceConfig::serialize: invalid parent node" );
  rapidxml::xml_document<char> *doc = base_node->document();
  if( !doc )
    throw runtime_error( "ShieldSourceConfig::serialize: parent node missing document" );

  if( geometry != GeometryType::NumGeometryType )
  {
    const char *geom_str = GammaInteractionCalc::to_str( geometry );
    char *value = doc->allocate_string( geom_str );
    rapidxml::xml_node<char> *geom_node = doc->allocate_node( rapidxml::node_element, "Geometry", value );
    base_node->append_node( geom_node );
  }

  options.serialize( base_node );

  // The distance can be negative - a source centre behind the detector-face plane, beside it.
  std::string dist_value = PhysicalUnits::printToBestLengthUnits( distance, 6 );
  char *dist_cstr = doc->allocate_string( dist_value.c_str() );
  rapidxml::xml_node<char> *dist_node = doc->allocate_node( rapidxml::node_element, "Distance", dist_cstr );
  base_node->append_node( dist_node );

  if( (source_offsets[0] != 0.0) || (source_offsets[1] != 0.0) )
  {
    rapidxml::xml_node<char> *offsets_node = doc->allocate_node( rapidxml::node_element, "SourceOffsets" );
    base_node->append_node( offsets_node );

    //Offsets may be negative, so serialize as raw PhysicalUnits values (like
    //  ShieldingInfo dimensions), not display-formatted lengths.
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.9g", source_offsets[0] );
    rapidxml::xml_attribute<char> *dx_attrib = doc->allocate_attribute( "dx",
                                                  doc->allocate_string( buffer ) );
    offsets_node->append_attribute( dx_attrib );

    snprintf( buffer, sizeof(buffer), "%.9g", source_offsets[1] );
    rapidxml::xml_attribute<char> *dy_attrib = doc->allocate_attribute( "dy",
                                                  doc->allocate_string( buffer ) );
    offsets_node->append_attribute( dy_attrib );
  }//if( either offset is non-zero )

  rapidxml::xml_node<char> *shieldings_node = doc->allocate_node( rapidxml::node_element, "Shieldings" );
  base_node->append_node( shieldings_node );
  for( const auto &info : shieldings )
    info.serialize( shieldings_node );

  rapidxml::xml_node<char> *nuclides_node = doc->allocate_node( rapidxml::node_element, "Nuclides" );
  base_node->append_node( nuclides_node );
  for( const auto &row : sources )
    row.serialize( nuclides_node );

  return base_node;
}

void ShieldSourceConfig::deSerialize( const rapidxml::xml_node<char> *base_node )
{
  if( !base_node )
    throw runtime_error( "ShieldSourceConfig::deSerialize: null node" );

  const rapidxml::xml_node<char> *geom_node = base_node->first_node( "Geometry", 8 );
  geometry = GeometryType::Spherical;
  if( geom_node && geom_node->value() )
  {
    const std::string val( geom_node->value(), geom_node->value() + geom_node->value_size() );
    bool found = false;
    for( GeometryType i = GeometryType(0);
        !found && (i != GeometryType::NumGeometryType);
        i = GeometryType(static_cast<int>(i) + 1) )
    {
      found = ( val == GammaInteractionCalc::to_str(i) );
      if( found )
        geometry = i;
    }
    if( !found )
      throw runtime_error( "ShieldSourceConfig::deSerialize: invalid Geometry value '" + val + "'" );
  }

  options.deSerialize( base_node );

  const rapidxml::xml_node<char> *dist_node = base_node->first_node( "Distance", 8 );
  if( !dist_node || !dist_node->value() )
    throw runtime_error( "ShieldSourceConfig::deSerialize: missing Distance node" );
  const std::string dist_str( dist_node->value(), dist_node->value() + dist_node->value_size() );
  distance = PhysicalUnits::stringToSignedDistance( PhysicalUnits::savedDistanceText( dist_str ) );

  source_offsets[0] = source_offsets[1] = 0.0;
  const rapidxml::xml_node<char> *offsets_node = base_node->first_node( "SourceOffsets", 13 );
  if( offsets_node )
  {
    const rapidxml::xml_attribute<char> *dx_attrib = offsets_node->first_attribute( "dx", 2 );
    const rapidxml::xml_attribute<char> *dy_attrib = offsets_node->first_attribute( "dy", 2 );
    if( dx_attrib && dx_attrib->value() )
    {
      const std::string val( dx_attrib->value(), dx_attrib->value() + dx_attrib->value_size() );
      if( !(std::stringstream(val) >> source_offsets[0]) )
        throw runtime_error( "ShieldSourceConfig::deSerialize: invalid SourceOffsets dx" );
    }
    if( dy_attrib && dy_attrib->value() )
    {
      const std::string val( dy_attrib->value(), dy_attrib->value() + dy_attrib->value_size() );
      if( !(std::stringstream(val) >> source_offsets[1]) )
        throw runtime_error( "ShieldSourceConfig::deSerialize: invalid SourceOffsets dy" );
    }
  }//if( offsets_node )

  const rapidxml::xml_node<char> *shieldings_node = base_node->first_node( "Shieldings", 10 );
  if( !shieldings_node )
    throw runtime_error( "ShieldSourceConfig::deSerialize: missing Shieldings node" );
  shieldings.clear();
  std::map<const SandiaDecay::Nuclide *,double> scaled_nuclides;  //by how much old mass fractions had to be scaled down
  for( const rapidxml::xml_node<char> *shield_node = shieldings_node->first_node( "Shielding", 9 );
      shield_node; shield_node = shield_node->next_sibling( "Shielding", 9 ) )
  {
    ShieldingSourceFitCalc::ShieldingInfo info;
    info.deSerialize( shield_node, &scaled_nuclides );
    shieldings.push_back( std::move(info) );
  }

  const rapidxml::xml_node<char> *nuclides_node = base_node->first_node( "Nuclides", 8 );
  if( !nuclides_node )
    throw runtime_error( "ShieldSourceConfig::deSerialize: missing Nuclides node" );
  sources.clear();
  for( const rapidxml::xml_node<char> *src_node = nuclides_node->first_node( "Nuclide", 7 );
      src_node; src_node = src_node->next_sibling( "Nuclide", 7 ) )
  {
    ShieldingSourceFitCalc::SourceFitDef info;
    info.deSerialize( src_node );
    
    // The saved activity of a self-attenuating source is what its saved mass fraction gave.
    const auto scale_pos = scaled_nuclides.find( info.nuclide );
    if( (scale_pos != end(scaled_nuclides))
       && (info.sourceType == ShieldingSourceFitCalc::ModelSourceType::Intrinsic) )
    {
      info.activity *= scale_pos->second;
      if( info.activityUncertainty )
        info.activityUncertainty = scale_pos->second * info.activityUncertainty.value();
    }
    
    // From 20240415 to 20261224 the option was saved as off, unless the user changed it, although the ages were tied
    //  together.  Turning it off unties them, so if any are, it was on.
    options.same_age_isotopes |= (ShieldingSourceFitCalc::age_definer(info) != info.nuclide);
    
    sources.push_back( std::move(info) );
  }
}


const char *to_str( const TraceActivityType type )
{
  switch( type )
  {
    case TraceActivityType::TotalActivity:
      return "TotalActivity";
      
    case TraceActivityType::ActivityPerCm3:
      return "ActivityPerCm3";
      
    case TraceActivityType::ActivityPerGram:
      return "ActivityPerGram";
      
    case TraceActivityType::ExponentialDistribution:
      return "ExponentialDistribution";
      
    case TraceActivityType::NumTraceActivityType:
      return "NumTraceActivityType";
  }//switch( type )
  
  return "InvalidTraceActivityType";
}//to_str( TraceActivityType )


const char *to_str( const GeometryType type )
{
  switch( type )
  {
    case GeometryType::Spherical:       return "Spherical";
    case GeometryType::CylinderEndOn:   return "CylinderEndOn";
    case GeometryType::CylinderSideOn:  return "CylinderSideOn";
    case GeometryType::Rectangular:     return "Rectangular";
    case GeometryType::NumGeometryType: return "NumGeometryType";
  }//switch( type )
  
  return "InvalidGeometryType";
}//to_str( GeometryType )



const double ShieldingSourceChi2Fcn::sm_activityUnits = SandiaDecay::MBq;

  
//Returned in units of 1.0/[Length], so that
//  exp( -transmition_length_coefficient(...) * thickness)
//  gives you the probability a gamma of given energy will go through the
//  material of given thickness.
double transmition_length_coefficient( const Material *material, const double energy )
{
  double mu = 0.0;
  
  for( const Material::ElementFractionPair &p : material->elements )
  {
    const SandiaDecay::Element *el = p.first;
    const int atomicNumber = el->atomicNumber;
    if( atomicNumber > MassAttenuation::sm_max_xs_atomic_number )
      throw std::runtime_error( "transmition_length_coefficient(...): invalid "
                                "atomic number" );
    const double density = p.second * material->density;
    const double xs_per_mass = MassAttenuation::massAttenuationCoefficientElement( atomicNumber, energy );
    
    mu += (density*xs_per_mass);
  }//for( const Material::ElementFractionPair &p : material->elements )

  for( const Material::NuclideFractionPair &p : material->nuclides )
  {
    const int atomicNumber = p.first->atomicNumber;

    if( atomicNumber > MassAttenuation::sm_max_xs_atomic_number )
      throw std::runtime_error( "transmition_length_coefficient(...): invalid "
                                "atomic number" );
    double density = p.second * material->density;
    const double xs_per_mass = MassAttenuation::massAttenuationCoefficientElement( atomicNumber, energy );
    
    mu += (density*xs_per_mass);
  }//for( const Material::ElementFractionPair &p : material->elements )

  return mu;
}//double transmition_length_coefficient(...)


double fep_survival_removal_coefficient( const Material *material, const double energy,
                                         const double window_keV, const double normal_thickness )
{
  const double mu_total = transmition_length_coefficient( material, energy );

  const bool want_window = (window_keV > 0.0);
  const bool want_rayleigh = (normal_thickness > 0.0);
  if( !material || (mu_total <= 0.0) || (!want_window && !want_rayleigh) )
    return mu_total;

  // Memoise the per-(material, energy, window) pieces: the in-window fraction is a quadrature
  //  over Klein-Nishina weighted by the material's incoherent scattering function, and the CeeLo
  //  material conversion walks the composition; neither depends on anything the fit varies.  The
  //  THICKNESS is deliberately not in the key - it changes every iteration - so the Rayleigh term
  //  below is evaluated per call from the cached material (a ~100-exp sum, cheap).
  //
  //  The key holds the material's ADDRESS, because this is called per shielding, per energy, per
  //  chi2 evaluation, and a pointer compare is the cheapest thing there is.  Callers pass materials
  //  owned by the problem definition (ShieldingSourceChi2Fcn::m_initial_shieldings holds
  //  shared_ptr<const Material>), which outlive the fit - but a freed material's address can later
  //  be reused by a different material (the GUI mints a fresh copy every time the user edits a
  //  density, for example), so each entry also records the composition it was computed for, and a
  //  hit whose composition differs from the caller's is treated as a miss and overwritten.  The
  //  density is part of the key as well, since the Rayleigh term depends on it.
  struct Key
  {
    const Material *mat; double energy; double window; double density;
    bool operator<( const Key &o ) const
    {
      if( mat != o.mat ) return mat < o.mat;
      if( energy != o.energy ) return energy < o.energy;
      if( window != o.window ) return window < o.window;
      return density < o.density;
    }
  };

  struct Cached
  {
    double f_win = 0.0;                          ///< in-window Compton fraction (0 if no window)
    std::shared_ptr<const ceelo::Material> mat;  ///< null if CeeLo cannot represent the material

    /// The composition the entry was computed for; guards against address reuse (see above).
    std::string name;
    std::vector<Material::ElementFractionPair> elements;
    std::vector<Material::NuclideFractionPair> nuclides;

    bool isFor( const Material &m ) const
    {
      return (name == m.name) && (elements == m.elements) && (nuclides == m.nuclides);
    }
  };

  static std::mutex s_mutex;
  static std::map<Key,Cached> s_cache;

  const Key key{ material, energy, want_window ? window_keV : 0.0, material->density };

  double f_win = 0.0;
  std::shared_ptr<const ceelo::Material> ceelo_mat;
  bool have_cached = false;
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    const std::map<Key,Cached>::const_iterator pos = s_cache.find( key );
    if( (pos != s_cache.end()) && pos->second.isFor( *material ) )
    {
      f_win = pos->second.f_win;
      ceelo_mat = pos->second.mat;
      have_cached = true;
    }
  }

  if( !have_cached )
  {
    Cached cached;
    cached.name = material->name;
    cached.elements = material->elements;
    cached.nuclides = material->nuclides;

    try
    {
      cached.mat = std::make_shared<ceelo::Material>(
                                    CeeLoUtils::to_ceelo_material( *material ).to_material() );
      if( want_window )
        cached.f_win = ceelo::kn_in_window_fraction( energy, window_keV, *cached.mat );
    }catch( std::exception & )
    {
      // A material CeeLo cannot represent simply gets no credit and no loss - never a wrong one.
      cached.mat.reset();
      cached.f_win = 0.0;
    }

    cached.f_win = std::max( 0.0, std::min( 1.0, cached.f_win ) );

    f_win = cached.f_win;
    ceelo_mat = cached.mat;

    std::lock_guard<std::mutex> lock( s_mutex );
    s_cache[key] = std::move( cached );
  }//if( not cached )

  // A sub-process coefficient, summed exactly as transmition_length_coefficient sums.
  const auto process_mu = [material,energy]( const MassAttenuation::GammaEmProcces process ) -> double {
    double mu = 0.0;
    for( const Material::ElementFractionPair &p : material->elements )
      mu += p.second * material->density
            * MassAttenuation::massAttenuationCoefficientElement( p.first->atomicNumber, energy, process );
    for( const Material::NuclideFractionPair &p : material->nuclides )
      mu += p.second * material->density
            * MassAttenuation::massAttenuationCoefficientElement( p.first->atomicNumber, energy, process );
    return mu;
  };

  const double mu_compton = (f_win > 0.0)
                              ? process_mu( MassAttenuation::GammaEmProcces::ComptonScatter ) : 0.0;

  // Rayleigh DEFLECTION loss: the fraction h of this layer's coherent scatters that are absorbed
  //  because the deflection lengthened their remaining path, evaluated at the layer's normal
  //  non-Rayleigh depth.  Zero for a thin layer; 0.25 behind 0.5 cm of Fe at 60 keV.
  double mu_rayleigh = 0.0, h_loss = 0.0;
  if( want_rayleigh && ceelo_mat )
  {
    mu_rayleigh = process_mu( MassAttenuation::GammaEmProcces::RayleighScatter );
    if( mu_rayleigh > 0.0 )
      h_loss = ceelo::rayleigh_deflection_loss_fraction( energy, mu_total * normal_thickness,
                                                         *ceelo_mat );
    h_loss = std::max( 0.0, std::min( 1.0, h_loss ) );
  }

  const double mu_rem = mu_total - f_win*mu_compton + h_loss*mu_rayleigh;

  // The credit is a partial one against mu_total and the loss a partial one of mu_Rayleigh;
  //  anything outside [mu_total - mu_Compton, mu_total + mu_Rayleigh] means the sub-coefficients
  //  and the total came from inconsistent tables.
  assert( (mu_rem > 0.0) && (mu_rem <= (mu_total + mu_rayleigh)*1.0000001) );

  return std::max( 0.0, std::min( mu_total + mu_rayleigh, mu_rem ) );
}//double fep_survival_removal_coefficient(...)


double transmition_coefficient_material( const Material *material, const double energy,
                                const double length )
{
  return length * transmition_length_coefficient( material, energy );
}


double transmission_length_coefficient_air( const double energy )
{
  double mu = 0.0;
  
  // Instead of using the components, we could use the mass-weighted atomic number
  //const float air_an = 7.3737f;  //Gadras uses 7.2
  //const float air_density = static_cast<float>( 0.00129 * PhysicalUnits::g / PhysicalUnits::cm3 );
  //const double mu = MassAttenuation::massAttenuationCoefficientFracAN( air_an, energy );
  //return mu * air_density;
  
  //Air (taken from definition used in InterSpec v1.0.8 20211017):
  //  AN=7, Density=6.08133411407 (0.000974337052716 g/cm3)
  //  AN=8, density=1.86634886265 (0.000299022026427 g/cm3)
  //  AN=18, density=0.103864975274 (1.66410021206e-05 g/cm3)
  const pair<int,double> air_def[] = {{7,6.08133411407}, {8,1.86634886265}, {18,0.103864975274}};
  
  for( const auto &i : air_def )
  {
    const int atomicNumber = i.first;
    const double density = i.second;
    const double xs_per_mass = MassAttenuation::massAttenuationCoefficientElement( atomicNumber, energy );
    
    mu += (density*xs_per_mass);
  }//for( const Material::ElementFractionPair &p : material->elements )
  
  return mu;
}//transmission_length_coefficient_air(...)


double transmission_coefficient_air( const double energy, const double length )
{
  return length * transmission_length_coefficient_air( energy );
}


double background_peak_scale( const double user_scale_factor, const double fore_live_time,
                              const double back_live_time )
{
  return ((user_scale_factor <= 0.0) || IsInf(user_scale_factor) || IsNan(user_scale_factor))
           ? (fore_live_time / back_live_time)
           : user_scale_factor;
}//background_peak_scale(...)


vector<PeakDef> scale_background_peaks( const vector<PeakDef> &peaks, const double scale,
                                        vector<double> *skipped_non_gaus_energies )
{
  vector<PeakDef> answer;
  for( PeakDef p : peaks )
  {
    if( p.gausPeak() )
    {
      p.setPeakArea( scale * p.peakArea() );
      p.setPeakAreaUncert( scale * p.peakAreaUncert() );
      answer.push_back( p );
    }else if( skipped_non_gaus_energies )
    {
      skipped_non_gaus_energies->push_back( p.mean() );
    }
  }//for( PeakDef p : peaks )

  return answer;
}//scale_background_peaks(...)


BackgroundOverlap overlapping_background( const PeakDef &fore, const vector<PeakDef> &scaled_back_peaks )
{
  BackgroundOverlap answer;

  //XXX - this linear search is bad, and should be fixed
  for( const PeakDef &backPeak : scaled_back_peaks )
  {
    const double sigma = fore.gausPeak() ? fore.sigma() : 0.25*fore.roiWidth();
    if( fabs(backPeak.mean() - fore.mean()) < (sm_background_peak_nsigma_near*sigma) )
    {
      answer.counts += backPeak.peakArea();
      answer.uncert2 += backPeak.peakAreaUncert()*backPeak.peakAreaUncert();
    }
  }//for( const PeakDef &backPeak : scaled_back_peaks )

  return answer;
}//overlapping_background(...)


//Returned in units of [Length]^2/[mass], so that
//  exp( -mass_attenuation_coef * areal_density )
//  gives you the probability a gamma of given energy will go through the
//  material with given atomic number and areal_density.
//  The quantity retuned by this function is commonly labeled μ
double mass_attenuation_coef( const double atomic_number, const double energy )
{
  const double xs_per_mass = MassAttenuation::massAttenuationCoefficientFracAN( atomic_number, energy );
  
  return xs_per_mass;
}

double transmition_coefficient_generic( const double atomic_number, const double areal_density,
                                const double energy )
{
  return areal_density * mass_attenuation_coef( atomic_number, energy );
}
  
  
vector<SandiaDecay::EnergyRatePair> decay_during_meas_corrected_gammas(
                                                      const SandiaDecay::NuclideMixture &mixture,
                                                      const double age,
                                                      const double measDuration )
{
  // TODO: SandiaDecay had `SandiaDecay::NuclideMixture::decayPhotonsInInterval(...)` added 20241124
  //       so we could use that code, however, not doing that now because it is single threaded.
  // This section of code takes up a good amount of CPU time, and is really begging for optimizations
  //
  // TODO: if nuclide decays to stable children, then just use standard formula to correct for decay (see below developer check for this)
  //
  // We want to get the activity at the beginning of the measurement, but we want
  //  to account for decay (or build up!) throughout the measurement; rather than
  //  being intelligent about it, we'll just average throughout the dwell time
  //
  // TODO: figure out how many time slices are needed for reasonable accuracy.
  //       A first quick go at this, for In110 (hl=4.9h), over a 2.8 hour measurement,
  //       gave corrections of
  //            For 250: 0.826922  (which matches analytical answer of 0.826922)
  //            For 50:  0.82692
  //            For 25:  0.826913
  //            For 10:  0.826869
  //
  //  A spot check using Mn56 (hl=9283.8s), and a meas duration of 86423.86s, with 50 timeslices
  //    gives a correction factor of 0.15473519892011101, vs analytical answer of 0.1547364350135815
  
  const size_t characteristic_time_slices = 50; // Maybe at least ~5 sig figs
  
  if( mixture.numInitialNuclides() != 1 )
    throw runtime_error( "ShieldingSourceChi2Fcn::decayCorrectedGammas():"
                        " passed in mixture must have exactly one parent nuclide" );
  const SandiaDecay::Nuclide *nuclide = mixture.initialNuclide(0);
  assert( nuclide );
  if( !nuclide )
    throw std::logic_error( "decayCorrectedGammas: nullptr nuc" );
  
  
  // TODO: the parent half-life may not be the relevant one; should check down the chain
  const double halflife = std::max( nuclide->halfLife, 0.01*PhysicalUnits::second );
  const double characteristicTime = std::min( measDuration, halflife );
  const double dt = characteristicTime / characteristic_time_slices;
  
  const int num_time_slices = std::max( 50, static_cast<int>( std::ceil( measDuration / dt ) ) );
  const int nthread = SpecUtilsAsync::num_logical_cpu_cores();

  
  vector<SandiaDecay::EnergyRatePair> gammas
                             = mixture.photons( age, SandiaDecay::NuclideMixture::OrderByEnergy );
  
  assert( std::is_sorted(begin(gammas), end(gammas),
         []( const SandiaDecay::EnergyRatePair &lhs, const SandiaDecay::EnergyRatePair &rhs ){
    return lhs.energy < rhs.energy;
  }) );
  
  vector<vector<SandiaDecay::EnergyRatePair>> energy_rate_pairs( nthread,
                                                                vector<SandiaDecay::EnergyRatePair>(gammas.size(), {0.0,0.0}) );
  
  
  SpecUtilsAsync::ThreadPool pool;
  
  for( int threadnum = 0; threadnum < nthread; ++threadnum )
  {
    pool.post( [threadnum, nthread, &energy_rate_pairs, num_time_slices, measDuration, age, &mixture](){
      
      vector<SandiaDecay::EnergyRatePair> &result = energy_rate_pairs[threadnum];
      
      // TODO: right now using simple midpoint integration; should boost::math::quadrature::trapezoidal, or boost::math::quadrature::gauss::integrate, or something, but then evaluating things becomes a little tricky (I think we need to decay to the set number of points beforehand, and then make a function to retireve these inside the boost integration routine
      for( int timeslice = threadnum; timeslice < num_time_slices; timeslice += nthread )
      {
        const double this_age = age + measDuration*(2.0*timeslice + 1.0)/(2.0*num_time_slices);
        vector<SandiaDecay::EnergyRatePair> these_gammas
        = mixture.photons( this_age, SandiaDecay::NuclideMixture::OrderByEnergy );
        
        assert( these_gammas.size() == result.size() );
        if( these_gammas.size() != result.size() )
          throw std::logic_error( "gamma result size doesnt match expected." );
        
        for( size_t i = 0; i < these_gammas.size(); ++i )
          result[i].numPerSecond += these_gammas[i].numPerSecond;
      }//for( loop over timeslices )
      
      for( size_t i = 0; i < result.size(); ++i )
        result[i].numPerSecond /= num_time_slices;
    } );
  }//for( int threadnum = 0; threadnum < nthread; ++threadnum )
  
  pool.join();
  
  vector<SandiaDecay::EnergyRatePair> corrected_gammas = gammas;
  for( size_t i = 0; i < corrected_gammas.size(); ++i )
  {
    corrected_gammas[i].numPerSecond = 0.0;
    for( size_t threadnum = 0; threadnum < nthread; ++threadnum )
    {
      assert( corrected_gammas.size() == energy_rate_pairs[threadnum].size() );
      corrected_gammas[i].numPerSecond += energy_rate_pairs[threadnum][i].numPerSecond;
    }
  }//for( size_t i = 0; i < corrected_gammas.size(); ++i )
  
  //cout << "For " << nuclide->symbol << " the time corrections are:" << endl;
  //for( size_t i = 0; i < corrected_gammas.size(); ++i )
  //  cout << std::setw(15) << corrected_gammas[i].energy << ": "
  //       << corrected_gammas[i].numPerSecond/gammas[i].numPerSecond
  //       << " (" << corrected_gammas[i].numPerSecond << " vs orig "
  //       << gammas[i].numPerSecond << ")" << endl;
  
#if( PERFORM_DEVELOPER_CHECKS )
  {// begin check against SandiaDecay calc
    const vector<SandiaDecay::EnergyCountPair> sdanswer
            = mixture.decayPhotonsInInterval( age, measDuration,
                                             SandiaDecay::NuclideMixture::OrderByEnergy,
                                            characteristic_time_slices );
    assert( corrected_gammas.size() == sdanswer.size() );
    for( size_t i = 0; i < corrected_gammas.size(); ++i )
    {
      const double sdRate = sdanswer[i].count / measDuration;
      const double localRate = corrected_gammas[i].numPerSecond;
      assert( sdanswer[i].energy == corrected_gammas[i].energy );
      //assert( (fabs(sdRate - localRate) < 1.0E-10*std::max(sdRate, localRate))
      //       || (fabs(sdRate - localRate) < 1.0E-14) );
    }
  }// end check against SandiaDecay calc
  
  if( nuclide->decaysToStableChildren() )
  {
    const double lambda = nuclide->decayConstant();
    const double corr_factor = (1.0 - exp(-1.0*lambda*measDuration)) / (lambda * measDuration);
    
    //cout << "corr_factor=" << corr_factor << endl;
    assert( gammas.size() == corrected_gammas.size() );
    for( size_t i = 0; i < corrected_gammas.size(); ++i )
    {
      const double numerical_answer = corrected_gammas[i].numPerSecond;
      const double uncorrected_answer = gammas[i].numPerSecond;
      if( (uncorrected_answer > DBL_EPSILON) && (uncorrected_answer > DBL_EPSILON) )
      {
        const double numerical_corr_factor = numerical_answer / uncorrected_answer;
        if( fabs(numerical_corr_factor - corr_factor) > 0.001 )
        {
          string msg = "Found decay correction value of "
          + std::to_string(numerical_corr_factor) + ", when a true value of "
          + std::to_string(corr_factor) + " was expected for " + nuclide->symbol
          + " with half life "
          + PhysicalUnits::printToBestTimeUnits(nuclide->halfLife,6)
          + " and a measurement time "
          + PhysicalUnits::printToBestTimeUnits(measDuration,6)
          + " (at energy " + std::to_string(corrected_gammas[i].energy) + " keV)";
          log_developer_error( __func__, msg.c_str() );
        }//if( error is larger than expected )
      }//if( not a zero BR gamma )
    }//for( loop over gammas )
  }//if( we can use standard formula to correct )
#endif //#if( PERFORM_DEVELOPER_CHECKS )
  //cout << endl << endl << endl;
  
  assert( std::is_sorted(begin(corrected_gammas), end(corrected_gammas),
         []( const SandiaDecay::EnergyRatePair &lhs, const SandiaDecay::EnergyRatePair &rhs ){
    return lhs.energy < rhs.energy;
  }) );
  
  return corrected_gammas;
}//decay_during_meas_corrected_gammas(...)
  


double exit_point_of_sphere_z( const double source_point[3],
                               double exit_point[3],
                               double sphere_rad,
                               double observation_dist,
                               bool postiveSolution )
{
  // Thin forwarder to the shared templated implementation, so the double (Minuit) path and the
  //  Ceres autodiff path cannot drift apart.  The templated form factors the radius out of the
  //  intersection discriminant (see #sphere_exit_distance_scaled), which is what keeps the
  //  ceres::Jet derivative finite as the radius -> 0; it also carries the offending values in its
  //  exception message rather than printing them to cerr.
  //
  // It is NOT more accurate than the hand-expanded closed form that used to live here: near the
  //  shell surface the two trade wins, and both land within ~1e-13 of the sphere radius.  See the
  //  measured comparison and the explanation in test_GeometryLegacyParity.cpp
  //  (SphereExitNearSurfaceAccuracy), which also notes the one-line change that would make the
  //  templated form strictly better if that ever matters.
  //
  // The pre-refactor body is frozen in target/testing/LegacyGeometryRef.h, and
  //  test_GeometryLegacyParity.cpp checks the two against an independent reference.
  return exit_point_of_sphere_z_imp<double>( source_point, exit_point, sphere_rad,
                                             observation_dist, postiveSolution );
}//exit_point_of_sphere_z


double distance( const double a[3], const double b[3] )
{
  return distance_imp<double>( a, b );
}//double distance( const double a[3], b[3] )


double detector_face_clearance( const GeometryType geometry, const double outer_dims[3],
                                const double distance, const double offset_x, const double offset_y )
{
  // The face centre in assembly coordinates - the same placement every integrand uses.
  const DetectorGeomT<double> det = detector_geom_from_config<double>( geometry, distance, 0.0, 0.0,
                                                                       offset_x, offset_y );
  const double * const p = det.position;

  switch( geometry )
  {
    case GeometryType::Spherical:
      return sqrt( p[0]*p[0] + p[1]*p[1] + p[2]*p[2] ) - outer_dims[0];

    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      // Both orientations keep the cylinder axis along z; only the detector moves (to +x side-on).
      const double over_r = sqrt( p[0]*p[0] + p[1]*p[1] ) - outer_dims[0];
      const double over_z = fabs( p[2] ) - outer_dims[1];
      if( (over_r <= 0.0) && (over_z <= 0.0) )
        return std::max( over_r, over_z );
      const double out_r = std::max( over_r, 0.0 ), out_z = std::max( over_z, 0.0 );
      return sqrt( out_r*out_r + out_z*out_z );
    }

    case GeometryType::Rectangular:
    {
      double outside2 = 0.0, inside = -std::numeric_limits<double>::infinity();
      for( int i = 0; i < 3; ++i )
      {
        const double over = fabs( p[i] ) - outer_dims[i];
        inside = std::max( inside, over );
        outside2 += std::max( over, 0.0 ) * std::max( over, 0.0 );
      }
      return (inside <= 0.0) ? inside : sqrt( outside2 );
    }

    case GeometryType::NumGeometryType:
      break;
  }//switch( geometry )

  throw std::runtime_error( "detector_face_clearance: invalid geometry" );
}//detector_face_clearance(...)


double detector_face_plane_clearance( const GeometryType geometry, const double outer_dims[3],
                                      const double distance )
{
  // The extent along the detector axis: sphere and side-on cylinder radius, end-on cylinder
  //  half-length, box half-depth (detector_geom_from_config's axis for each geometry).
  switch( geometry )
  {
    case GeometryType::Spherical:
    case GeometryType::CylinderSideOn:
      return distance - outer_dims[0];

    case GeometryType::CylinderEndOn:
      return distance - outer_dims[1];

    case GeometryType::Rectangular:
      return distance - outer_dims[2];

    case GeometryType::NumGeometryType:
      break;
  }//switch( geometry )

  throw std::runtime_error( "detector_face_plane_clearance: invalid geometry" );
}//detector_face_plane_clearance(...)


CeeLoUtils::McUseNeeds detector_use_needs( const GeometryType geometry, const double outer_dims[3],
                                           const double distance, const double offset_x,
                                           const double offset_y, const bool total_efficiency )
{
  CeeLoUtils::McUseNeeds needs;
  needs.total_efficiency = total_efficiency;
  needs.nearest_distance = std::max( 0.0, detector_face_clearance( geometry, outer_dims, distance,
                                                                   offset_x, offset_y ) );
  needs.beside_or_behind = (detector_face_plane_clearance( geometry, outer_dims, distance ) < 0.0);
  return needs;
}//detector_use_needs(...)


ceelo::ConvexSolid assembly_outer_solid( const GeometryType geometry, const double outer_dims[3] )
{
  const double cm = PhysicalUnits::cm;
  const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
  switch( geometry )
  {
    case GeometryType::Spherical:
      return ceelo::ConvexSolid::sphere( origin, outer_dims[0]/cm );

    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
      return ceelo::ConvexSolid::cylinder( origin, Eigen::Vector3d::UnitZ(), outer_dims[0]/cm,
                                           outer_dims[1]/cm );

    case GeometryType::Rectangular:
      return ceelo::ConvexSolid::box( origin, Eigen::Vector3d( outer_dims[0]/cm, outer_dims[1]/cm,
                                                               outer_dims[2]/cm ) );

    case GeometryType::NumGeometryType:
      break;
  }//switch( geometry )

  throw std::runtime_error( "assembly_outer_solid: invalid geometry" );
}//assembly_outer_solid(...)


ceelo::ConvexSolid detector_enclosure_solid( const ceelo::GeometryDescriptor &gd,
                                             const GeometryType geometry, const double distance,
                                             const double offset_x, const double offset_y )
{
  const double cm = PhysicalUnits::cm;
  const DetectorGeomT<double> det = detector_geom_from_config<double>( geometry, distance, 0.0, 0.0,
                                                                       offset_x, offset_y );
  double M[3][3];
  detector_frame_rotation( det.axis, 0.0, M );
  Eigen::Matrix3d rot;
  for( int i = 0; i < 3; ++i )
    for( int j = 0; j < 3; ++j )
      rot(i,j) = M[i][j];

  // Crystal frame: the crystal face at z = 0, +z into the detector, the endcap front - the point
  //  the fit's distance is measured to - at z = -endcap_front_offset_cm.  Move the envelope so
  //  that point lands on the fit's detector-face position.
  const Eigen::Vector3d face_c( 0.0, 0.0, -gd.endcap_front_offset_cm() );
  const Eigen::Vector3d face_a( det.position[0]/cm, det.position[1]/cm, det.position[2]/cm );
  return gd.outer_envelope().solid().transformed( rot, face_a - rot * face_c );
}//detector_enclosure_solid(...)


double detector_enclosure_clearance( const ceelo::GeometryDescriptor &gd, const GeometryType geometry,
                                     const double *outer_dims, const double distance,
                                     const double offset_x, const double offset_y )
{
  const ceelo::ConvexSolid source = outer_dims
                        ? assembly_outer_solid( geometry, outer_dims )
                        : ceelo::ConvexSolid::point( Eigen::Vector3d::Zero() );
  const ceelo::ConvexSolid detector = detector_enclosure_solid( gd, geometry, distance,
                                                                offset_x, offset_y );
  return ceelo::convex_separation( source, detector ) * PhysicalUnits::cm;
}//detector_enclosure_clearance(...)
  













// TODO: define/use a proper simple 3-point vector struct
//struct ThreeVec : public std::array<double,3>
//{
//  ThreeVec() : std::array<double,3>( { 0.0, 0.0, 0.0 } ){}
//  double x() const { return this->operator[](0); }
//  double y() const { return this->operator[](1); }
//  double z() const { return this->operator[](2); }
//};//struct ThreeVec



double cylinder_line_intersection( const double radius, const double half_length,
                              const double source[3],
                              const double detector[3],
                              const CylExitDir direction,
                              double exit_point[3] ) noexcept
{
  // See #exit_point_of_sphere_z for why these are forwarders.  #cylinder_line_intersection_imp is a
  //  line-for-line match of the body that used to be here - the contract asserts and the
  //  DEBUG_RAYTRACE_CALCS tracing moved with it - so this is bit-identical for T=double.  Outside
  //  that tracing it is pure arithmetic with no throw expressions, so the noexcept contract holds (a
  //  noexcept function may call a non-noexcept callee; the only consequence would be terminate() if
  //  one ever threw).  A DEBUG_RAYTRACE_CALCS build is the exception: it locks a mutex and writes to
  //  cout in there, either of which can in principle throw - acceptable, since that switch
  //  static_asserts against NDEBUG and is developer-only.
  return cylinder_line_intersection_imp<double>( radius, half_length, source, detector,
                                                 direction, exit_point );
}//double cylinder_line_intersection(...)





double rectangle_exit_location( const double half_width, const double half_height,
                               const double half_depth,
                               const double source[3],
                               const double detector[3],
                               double exit_point[3] ) noexcept
{
  // See #exit_point_of_sphere_z for why these are forwarders.  Note this is a behavior *change*, not
  //  just a de-duplication: #rectangle_exit_location_imp short-circuits a ray-parallel face to
  //  +DBL_MAX instead of forming (intersect-source)*(1/norm), which fixes the two cases where the
  //  old body evaluated 0*DBL_MAX == 0 and returned a spurious zero chord - a zero half-extent, and
  //  a source sitting exactly on a face the ray runs parallel to.  Both are pinned in
  //  test_GeometryLegacyParity.cpp.  Note it is also one rounding different from the retired body
  //  everywhere else - `(intersect - source)/norm` rather than `(intersect - source)*(1/norm)` -
  //  which moves every rectangular chord by at most 1 ulp.  Throw-free, so the noexcept contract
  //  still holds.
  return rectangle_exit_location_imp<double>( half_width, half_height, half_depth,
                                              source, detector, exit_point );
}//rectangle_exit_location(...)



bool rectangle_intersections( const double half_width, const double half_height,
                             const double half_depth,
                             const double source[3],
                             const double detector[3],
                             double enter_point[3],
                             double exit_point[3] ) noexcept
{
  // See #exit_point_of_sphere_z for why these are forwarders.  #rectangle_intersections_imp is an
  //  algorithmically identical transcription of the body that used to be here (it did NOT receive
  //  the zero-extent fix its sibling did - see the TODO on it), so this is bit-identical for
  //  T=double.  Pure arithmetic, so the noexcept contract still holds.
  return rectangle_intersections_imp<double>( half_width, half_height, half_depth,
                                              source, detector, enter_point, exit_point );
}//rectangle_intersections( ... )


ShieldingSourceFitCalc::VolumetricEffMethod ShieldingSourceChi2Fcn::resolveVolumetricEffMethodForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ShieldingSourceFitCalc::VolumetricEffMethod requested )
{
  using ShieldingSourceFitCalc::VolumetricEffMethod;

  if( !drf || !drf->isValid() || drf->isFixedGeometry() )
    return VolumetricEffMethod::FlatDisk;

  if( requested == VolumetricEffMethod::FlatDisk )
    return VolumetricEffMethod::FlatDisk;

  const std::shared_ptr<const ceelo::DetectorResponse> ceeloResp = drf->ceeloResponse();

  // EFFTRAN needs a physical geometry to transfer through, which a DRF can carry without ever having
  //  been Monte-Carlo characterized (GADRAS Detector.dat, ANGLE model).  MC transfer needs an actual
  //  response to evaluate.
  const bool has_geometry = !!drf->geometry();
  const bool has_grid = DetEffG2kPar::isGridResponse( ceeloResp );
  const bool attached_is_transfer = ceeloResp && !has_grid
                    && (ceeloResp->provenance.method == ceelo::ProductionMethod::CurveTransfer);

  switch( requested )
  {
    case VolumetricEffMethod::MCTransfer:
      // A .par grid is the only characterization such a DRF has, so it is what "MC" would evaluate.
      if( has_grid )
        return VolumetricEffMethod::ImportedGrid;
      return ceeloResp ? VolumetricEffMethod::MCTransfer : VolumetricEffMethod::FlatDisk;

    case VolumetricEffMethod::EffTran:
      return has_geometry ? VolumetricEffMethod::EffTran : VolumetricEffMethod::FlatDisk;

    case VolumetricEffMethod::Auto:
    case VolumetricEffMethod::ImportedGrid:  //without a grid, falls back to what Auto picks
      // One model per fit, at any distance: whatever response the DRF carries (an attached curve
      //  transfer IS an EFFTRAN transfer, and is labelled as one), else a transfer through its
      //  geometry, else flat-disk.  See the header for why there is no far-field step-down.
      if( has_grid )
        return VolumetricEffMethod::ImportedGrid;
      if( ceeloResp )
        return attached_is_transfer ? VolumetricEffMethod::EffTran : VolumetricEffMethod::MCTransfer;
      return has_geometry ? VolumetricEffMethod::EffTran : VolumetricEffMethod::FlatDisk;

    case VolumetricEffMethod::FlatDisk:
      break;
  }//switch( requested )

  return VolumetricEffMethod::FlatDisk;
}//resolveVolumetricEffMethodForDrf(...)


void ShieldingSourceChi2Fcn::resolveVolumetricEffMethod()
{
  using ShieldingSourceFitCalc::VolumetricEffMethod;

  // Default: legacy flat-disk (solid angle * intrinsic efficiency).
  m_resolvedVolEffMethod = VolumetricEffMethod::FlatDisk;
  m_volEffResponse.reset();
  m_volEffResolveNote.clear();
  m_volEffResolveError.clear();
  clearDetectorSideRays();

  const VolumetricEffMethod requested = m_options.volumetric_eff_method;

  // NOT gated on there being a volumetric source: the resolved response serves the POINT sources
  //  too (pointSourceFepEff) - one model per fit - and the flat-disk fallback is theta-blind.
  // An explicitly-requested near-field method that cannot be honored is reported rather than
  //  silently downgraded: a quietly less-accurate answer is worse than a visible complaint.  Only
  //  `Auto` is allowed to fall back, since it is by definition best-effort.
  const bool explicitly_requested = ((requested == VolumetricEffMethod::MCTransfer)
                                     || (requested == VolumetricEffMethod::EffTran)
                                     || (requested == VolumetricEffMethod::ImportedGrid));

  if( !m_detector || !m_detector->isValid() || m_detector->isFixedGeometry() )
  {
    if( explicitly_requested )
      m_volEffResolveError = "A near-field volumetric-source efficiency was requested, but the"
                             " detector response is missing, invalid, or fixed-geometry; the"
                             " far-field flat-disk approximation was used instead.";
    return;
  }//if( no usable DRF )

  if( requested == VolumetricEffMethod::FlatDisk )
    return;

  const std::shared_ptr<const ceelo::DetectorResponse> ceeloResp = m_detector->ceeloResponse();

  // The physical geometry is carried by the DRF itself, and is NOT conditional on a Monte-Carlo
  //  response having been generated: a GADRAS Detector.dat or an ANGLE model states the shape while
  //  the efficiency arrives separately.  That is the ordinary EFFTRAN case - measured curve plus a
  //  known detector - so anchoring the transfer on `geometry()` (rather than on a CeeLo response's
  //  descriptor) is what makes "EffTran" reachable at all for most DRFs.  When a CeeLo response IS
  //  attached, `geometry()` returns its descriptor, which is authoritative.
  //  An imported grid's descriptor is the imported geometry, kept for the grid; a transfer goes
  //  through the user's fuller description of the detector, if edited (see monteCarloGeometry).
  const bool has_grid = DetEffG2kPar::isGridResponse( ceeloResp );
  const std::shared_ptr<const ceelo::GeometryDescriptor> geom
                  = has_grid ? m_detector->monteCarloGeometry() : m_detector->geometry();

  const bool has_near_model = ceeloResp
                    && (ceeloResp->provenance.profile != ceelo::ResponseProfile::FarField);

  // Builds an EFFTRAN transfer response from the DRF (measured points / fitted curve), anchored at
  //  the DRF's pinned reference distance.  Returns null (recording why) on failure.
  const std::function<std::shared_ptr<const ceelo::DetectorResponse>()> build_efftran
      = [this,&geom]() -> std::shared_ptr<const ceelo::DetectorResponse>
  {
    if( !geom )
    {
      m_volEffResolveNote = "EFFTRAN transfer unavailable (the detector response does not carry a"
                            " physical geometry)";
      return nullptr;
    }

    // A detector with no response of its own gets the transfer every other tool models it with
    //  (the same anchor and geometry as below), so the fit and e.g. the isotopics agree - and it is
    //  then built once per detector, rather than on every create().
    if( !m_detector->ceeloResponse() )
    {
      const std::shared_ptr<const DetectorPeakResponse> modeled = CeeLoUtils::geometryModeledDrf( m_detector );
      if( modeled && modeled->ceeloResponse() )
        return modeled->ceeloResponse();
    }//if( no response of its own )

    try
    {
      const CeeLoUtils::TransferAnchor anchor = CeeLoUtils::transferAnchorForDrf( m_detector, *geom, 0.0 );
      const ceelo::AnchorCurve tot_curve = CeeLoUtils::totalTransferAnchorForDrf( m_detector, anchor );
      return CeeLoUtils::makeTransferResponse( *geom, anchor, tot_curve,
                                               m_detector->name() + " (EFFTRAN transfer)",
                                               m_detector->efficiencyMultiple() );
    }catch( std::exception &e )
    {
      m_volEffResolveNote = std::string("EFFTRAN transfer unavailable (") + e.what() + ")";
      return nullptr;
    }
  };//build_efftran

  // What the DRF can actually offer (shared with the GUI's status text, so the two cannot disagree).
  const VolumetricEffMethod resolved = resolveVolumetricEffMethodForDrf( m_detector, requested );

  switch( resolved )
  {
    case VolumetricEffMethod::MCTransfer:
      m_resolvedVolEffMethod = VolumetricEffMethod::MCTransfer;
      m_volEffResponse = ceeloResp;
      if( requested == VolumetricEffMethod::Auto )
        m_volEffResolveNote = has_near_model ? "Auto -> MC transfer"
                                             : "Auto -> MC transfer (far-field; no geometry to transfer through)";
      else if( !has_near_model )
        m_volEffResolveNote = "MC response is far-field-only; near-field elements will be flagged";
      break;

    case VolumetricEffMethod::EffTran:
    {
      // A curve-transfer response may already be attached to the DRF - InterSpec builds one when a
      //  geometry-bearing DRF is imported (CeeLoUtils::attachCurveTransferResponse).  Rebuilding an
      //  equivalent one here would repeat that work on every create(), i.e. on every interactive
      //  chart update.  Reuse it - unless it is an imported .par grid, which is not a transfer of
      //  the DRF's curve (asking for EFFTRAN on such a DRF means wanting a real one).
      const std::shared_ptr<const ceelo::DetectorResponse> transfer
            = (ceeloResp && !has_grid
               && (ceeloResp->provenance.method == ceelo::ProductionMethod::CurveTransfer))
                  ? ceeloResp : build_efftran();
      if( transfer )
      {
        m_resolvedVolEffMethod = VolumetricEffMethod::EffTran;
        m_volEffResponse = transfer;
        if( requested == VolumetricEffMethod::Auto )
          m_volEffResolveNote = (transfer == ceeloResp)
                  ? "Auto -> EFFTRAN transfer (the one attached to the detector response)"
                  : "Auto -> EFFTRAN transfer (built from the detector response's efficiency and geometry)";
      }else if( ceeloResp )
      {
        // A response the DRF already carries still beats flat-disk, so it is the fallback for BOTH
        //  request kinds: a method asked for by name and refused must never leave the fit on a
        //  WORSE model than `Auto` would have picked for the same DRF.  Only the reporting differs.
        m_resolvedVolEffMethod = has_grid ? VolumetricEffMethod::ImportedGrid
                                          : VolumetricEffMethod::MCTransfer;
        m_volEffResponse = ceeloResp;
        if( requested == VolumetricEffMethod::Auto )
        {
          m_volEffResolveNote = "Auto -> MC transfer (far-field; EFFTRAN unavailable)";
        }else
        {
          // Asked for by name and not delivered - that is an error, not a footnote.
          m_volEffResolveError = "An EFFTRAN volumetric-source efficiency was requested, but could"
                                 " not be built (" + m_volEffResolveNote + "); the detector"
                                 " response's own characterization was used instead.";
          m_volEffResolveNote.clear();
        }
      }else if( requested == VolumetricEffMethod::Auto )
      {
        m_volEffResolveNote = "Auto -> flat-disk (" + m_volEffResolveNote + ")";
      }else
      {
        m_volEffResolveError = "An EFFTRAN volumetric-source efficiency was requested, but could not"
                               " be built (" + m_volEffResolveNote + "); the far-field flat-disk"
                               " approximation was used instead.";
        m_volEffResolveNote.clear();
      }
      break;
    }//case EffTran

    case VolumetricEffMethod::ImportedGrid:
      m_resolvedVolEffMethod = VolumetricEffMethod::ImportedGrid;
      m_volEffResponse = ceeloResp;
      if( requested == VolumetricEffMethod::Auto )
        m_volEffResolveNote = ceeloResp->tot_eff.characterized()
                      ? "Auto -> imported efficiency grid (with Monte-Carlo total efficiency)"
                      : "Auto -> imported efficiency grid (full-energy peak only)";
      else if( requested == VolumetricEffMethod::MCTransfer )
        m_volEffResolveError = "A Monte-Carlo detector efficiency was requested, but this detector"
                               " response has no Monte-Carlo characterization; its imported"
                               " efficiency grid was used instead.";
      break;

    case VolumetricEffMethod::FlatDisk:
      if( explicitly_requested )
        m_volEffResolveError = "A near-field volumetric-source efficiency was requested, but this"
                               " detector response carries neither a Monte-Carlo characterization"
                               " nor a physical geometry to transfer through; the far-field"
                               " flat-disk approximation was used instead.";
      break;

    case VolumetricEffMethod::Auto:
      assert( 0 );  //resolveVolumetricEffMethodForDrf never returns Auto
      break;
  }//switch( resolved )

  if( (requested == VolumetricEffMethod::ImportedGrid)
      && (m_resolvedVolEffMethod != VolumetricEffMethod::ImportedGrid) )
  {
    m_volEffResolveError = "An imported efficiency grid was requested, but this detector response was"
                           " not imported from a .par efficiency grid; the model \"Auto\" picks was"
                           " used instead.";
    m_volEffResolveNote.clear();
  }

  // The integration branches on #m_volEffResponse alone (see DistributedSrcCalcT::eff_response_factor),
  //  so the two must never disagree - a non-FlatDisk
  //  method with a null response would skip the post-integration intrinsic efficiency and be wrong
  //  by exactly that factor.
  assert( (m_resolvedVolEffMethod == VolumetricEffMethod::FlatDisk) == !m_volEffResponse );
}//resolveVolumetricEffMethod()


std::pair<std::shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> ShieldingSourceChi2Fcn::create(
                                const ShieldSourceInput &input )
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  const ShieldSourceConfig &config = input.config;
  const double distance = config.distance;
  const GeometryType geom = config.geometry;
  const auto &shieldings = config.shieldings;
  std::vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions = config.sources;
  const auto &options = config.options;
  const auto &foreground_peaks = input.foreground_peaks;
  const auto &background_peaks = input.background_peaks;
  const double background_sf = input.background_sf;
  const auto &detector = input.detector;
  const auto &foreground = input.foreground;
  const auto &background = input.background;
    
  ShieldingSourceFitCalc::FitParameters inputPrams;
  
  double liveTime = foreground ? foreground->live_time() : 1.0f;
  double realTime = foreground ? foreground->real_time() : 0.0f;
  
  if( liveTime <= 0.0 )
  {
    passMessage( "There was no defined detector live time, so assuming 300 seconds",
                WarningWidget::WarningMsgHigh );
    realTime = liveTime = 300.0 * PhysicalUnits::second;
  }//if( liveTime <= 0.0 )

  //Get the peaks we'll be using in the fit: the peaks of the source nuclides, and - when correcting
  //  for random summing - the sum peaks marked for the fit (see `random_sum_peak_status` below).
  std::set<const SandiaDecay::Nuclide *> nuclides;
  for( const shared_ptr<const PeakDef> &peak : foreground_peaks )
  {
    if( peak && peak->useForShieldingSourceFit() )
      nuclides.insert( peak->parentNuclide() );
  }//for(...)

  // The peaks a sum peak can be made of: every real foreground peak (synthetic ones are not real).
  vector<shared_ptr<const PeakDef>> real_foreground_peaks;
  for( const shared_ptr<const PeakDef> &peak : foreground_peaks )
  {
    if( peak && (std::find( begin(input.synthetic_peaks), end(input.synthetic_peaks), peak ) == end(input.synthetic_peaks)) )
      real_foreground_peaks.push_back( peak );
  }

  const bool random_sum = options.random_sum.enabled;
  const double tau_upper_bound = [&]() -> double {
    const double max_tau = 50.0E-6 * PhysicalUnits::second;
    const std::optional<double> ub = foreground
            ? SumPeakUtils::tau_upper_bound( liveTime, realTime, foreground->gamma_count_sum() ) : std::nullopt;
    return ub ? std::min( *ub, max_tau ) : max_tau;
  }();

  // Whether a sum peak marked for the fit can be used, and if not, why: it can, unless its expected
  //  counts can not be computed (it is not a fitted peak, or the peaks it sums from are not there).
  //  `cautions` gets why one that is used may not be modelled well: it is not smaller than the peaks
  //  it sums from, its two lines are a decay cascade whose cascade summing is not computed, or random
  //  summing would need too long a resolving time.  The cascade part of a sum peak is computed
  //  only when correcting for cascade summing, with a detector response that has total efficiency
  //  and is not fixed-geometry - as for the lines.
  const double recorded_rate = (foreground && (liveTime > 0.0)) ? (foreground->gamma_count_sum() / liveTime) : 0.0;
  map<const SandiaDecay::Nuclide *,SumPeakUtils::NuclideCascades> fit_nuc_cascades;
  bool any_cascade_sum_peak = false;
  set<double> cascade_sum_energies;   //gammaParticleEnergy() of the sum peaks with a cascade part
  const auto random_sum_peak_status = [&]( const shared_ptr<const PeakDef> &peak_ptr, string &why,
                                           vector<string> &cautions ) -> bool {
    const PeakDef &peak = *peak_ptr;
    if( std::find( begin(input.synthetic_peaks), end(input.synthetic_peaks), peak_ptr ) != end(input.synthetic_peaks) )
    {
      why = "it is not a fitted peak";
      return false;
    }

    const std::optional<SumPeakUtils::Constituents> cons
                    = SumPeakUtils::resolve_constituents( peak, real_foreground_peaks, liveTime, &why );
    if( !cons )
      return false;

    const std::array<float,2> energies = peak.sumPeakEnergies();
    char desc[128];
    snprintf( desc, sizeof(desc), "The sum peak at %.2f keV (%.2f + %.2f keV)",
              peak.mean(), energies[0], energies[1] );

    if( (peak.peakArea() >= cons->first->peakArea()) || (peak.peakArea() >= cons->second->peakArea()) )
      cautions.push_back( string(desc) + " is not smaller than both peaks it would be the sum of, so it"
                          " may be a real line rather than a sum peak." );

    // Is the pair a cascade of a fit nuclide, or of the nuclide the peak is labelled with?
    const double tol_a = std::max( 1.0, 0.5*(cons->first->gausPeak() ? cons->first->fwhm() : 0.0) );
    const double tol_b = std::max( 1.0, 0.5*(cons->second->gausPeak() ? cons->second->fwhm() : 0.0) );
    vector<const SandiaDecay::Nuclide *> cascade_candidates( begin(nuclides), end(nuclides) );
    const SandiaDecay::Nuclide * const label_nuc = peak.sumPeakNuclide();
    if( label_nuc && !nuclides.count( label_nuc ) )
      cascade_candidates.push_back( label_nuc );

    for( const SandiaDecay::Nuclide *nuc : cascade_candidates )
    {
      if( !nuc )
        continue;
      if( !fit_nuc_cascades.count( nuc ) )
        fit_nuc_cascades[nuc] = SumPeakUtils::nuclide_cascades( nuc );
      const double pair_prob = SumPeakUtils::cascade_pair_probability( fit_nuc_cascades[nuc], energies[0],
                                                                       tol_a, energies[1], tol_b );
      if( !(pair_prob > 0.0) )
        continue;

      // A rough estimate of the cascade counts, to tell if they matter (e.g., Co-60 far from the
      //  detector at a high count rate, where 2505 keV is nearly all random summing): the decays
      //  line a implies (its counts over its yield), times the pair's probability per decay, times
      //  the partner's full-energy efficiency at the source distance; the larger of the two ways round.
      std::optional<double> est_counts;
      if( detector && detector->isValid() && !detector->isFixedGeometry() && (distance > 0.0) )
      {
        double yield_a = 0.0, yield_b = 0.0;
        const auto src_age = std::find_if( begin(src_definitions), end(src_definitions),
                [nuc]( const ShieldingSourceFitCalc::SourceFitDef &src ){ return src.nuclide == nuc; } );
        const double age = (src_age != end(src_definitions)) ? src_age->age : PeakDef::defaultDecayTime( nuc );
        SandiaDecay::NuclideMixture mix;
        mix.addAgedNuclideByActivity( nuc, 1.0*SandiaDecay::Bq, std::max( 0.0, age ) / PhysicalUnits::second );
        for( const SandiaDecay::EnergyRatePair &erp : mix.photons( 0.0 ) )
        {
          const double y = erp.numPerSecond / (1.0*SandiaDecay::Bq);
          yield_a += (fabs( erp.energy - energies[0] ) <= tol_a) ? y : 0.0;
          yield_b += (fabs( erp.energy - energies[1] ) <= tol_b) ? y : 0.0;
        }

        const double eff_a = detector->efficiency( energies[0], distance );
        const double eff_b = detector->efficiency( energies[1], distance );
        est_counts = pair_prob * std::max(
                         (yield_a > 0.0) ? (cons->first->peakArea() / yield_a * eff_b) : 0.0,
                         (yield_b > 0.0) ? (cons->second->peakArea() / yield_b * eff_a) : 0.0 );
        if( *est_counts < 0.02*peak.peakArea() )
          continue;  //negligible: the peak counts as a random sum
      }//if( we can estimate the cascade counts )

      // (Point and volumetric sources alike: a volumetric source integrates its pure sums over the
      //  source - see DistributedSrcCalcT::m_cascadePureSumTol.)
      string not_modelled;
      if( !nuclides.count( nuc ) )
        not_modelled = nuc->symbol + " is not a source in the fit";
      else if( !options.correct_for_cascade_summing )
        not_modelled = "cascade summing correction is off";
      else if( !CascadeSummingCalc::drfHasNeededInfo( detector ) )
        not_modelled = "the detector response has no total-efficiency information";
      else if( detector && detector->isFixedGeometry() )
        not_modelled = "it is not computed for a fixed-geometry detector response";

      if( not_modelled.empty() )
      {
        any_cascade_sum_peak = true;
        cascade_sum_energies.insert( peak.gammaParticleEnergy() );
        return true;
      }

      char share[96];
      if( est_counts )
        snprintf( share, sizeof(share), "roughly %.3g counts (%.0f%% of it)", *est_counts,
                  100.0 * (*est_counts) / std::max( peak.peakArea(), 1.0 ) );
      else
        snprintf( share, sizeof(share), "some of it" );
      cautions.push_back( string(desc) + " is also a decay cascade of " + nuc->symbol + ", which gives "
                          + share + " by cascade summing; that is not modelled, as " + not_modelled
                          + ", so random summing will be fit to more counts than it gave." );
      return true;
    }//for( const SandiaDecay::Nuclide *nuc : cascade_candidates )

    // A random sum only: a resolving time past the limit means it is likely something else
    const double implied_tau = SumPeakUtils::pileup_tau_from_first_order( peak.peakArea() / cons->k,
                                                                          recorded_rate );
    if( implied_tau > tau_upper_bound )
    {
      char buffer[256];
      snprintf( buffer, sizeof(buffer), ": random summing would need a resolving time of %.3g us to give"
                " it, more than the %.3g us upper limit, so it may not be a sum peak.",
                implied_tau / (1.0E-6*PhysicalUnits::second), tau_upper_bound / (1.0E-6*PhysicalUnits::second) );
      cautions.push_back( string(desc) + buffer );
    }

    return true;
  };//random_sum_peak_status

  vector<PeakDef> peaks;
  vector<bool> input_peak_used( foreground_peaks.size(), false );
  vector<string> random_sum_notes;
  for( size_t i = 0; i < foreground_peaks.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = foreground_peaks[i];
    if( !peak )
      continue;

    bool use = peak->useForShieldingSourceFit();
    if( random_sum && peak->useForShieldingSourceFitAsSumPeak() )
    {
      string why;
      use = random_sum_peak_status( peak, why, random_sum_notes );
      if( !use )
      {
        char buffer[64];
        snprintf( buffer, sizeof(buffer), "%.2f keV", peak->mean() );
        random_sum_notes.push_back( string("Sum peak at ") + buffer + " not used: " + why + "." );
      }
    }//if( a sum peak )

    if( use )
    {
      peaks.push_back( *peak );
      input_peak_used[i] = true;
    }
  }//for( size_t i = 0; i < foreground_peaks.size(); ++i )
  
  if( peaks.empty() )
    throw runtime_error( "There are no peaks selected for the fit" );
  
  shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> answer;
  answer.reset( new GammaInteractionCalc::ShieldingSourceChi2Fcn( distance, liveTime, realTime,
                                                    peaks, detector, shieldings, geom, options ) );

  answer->m_inputPeakUsed = input_peak_used;
  answer->m_randomSum = random_sum;

  // Make the requested age fits consistent with the peaks used (before anything below uses them)
  {
    vector<const PeakDef *> peak_ptrs;
    for( const PeakDef &peak : answer->m_peaks )
      peak_ptrs.push_back( &peak );
    answer->m_ageFitNotes = ShieldingSourceFitCalc::sanitize_age_fits( src_definitions, peak_ptrs,
                                                                     options.photopeak_cluster_sigma );
  }
  if( random_sum )
  {
    answer->m_randomSumNotes = random_sum_notes;
    answer->m_randomSumTimeUpper = tau_upper_bound;
    answer->m_randomSumTotalRate = recorded_rate;

    // The random sums of every pair of foreground peaks that land in each fit peak; for a sum peak
    //  this includes its own pair, which is added if its energies happen to sum just outside the
    //  matching tolerance.
    for( const PeakDef &peak : answer->m_peaks )
    {
      const double fwhm = peak.gausPeak() ? peak.fwhm() : 0.5*peak.roiWidth();
      const double tol = SumPeakUtils::sum_match_tolerance( fwhm );
      double k = SumPeakUtils::random_sum_k( peak.mean(), tol, real_foreground_peaks, liveTime );

      if( peak.isSumPeak() )
      {
        const std::optional<SumPeakUtils::Constituents> cons
                    = SumPeakUtils::resolve_constituents( peak, real_foreground_peaks, liveTime );
        assert( cons );
        if( cons && (fabs( cons->first->mean() + cons->second->mean() - peak.mean() ) > tol) )
          k += cons->k;
      }//if( peak.isSumPeak() )

      answer->m_randomSumK.push_back( k );
    }//for( const PeakDef &peak : answer->m_peaks )
  }//if( random_sum )

  answer->m_sourceOffsets[0] = config.source_offsets[0];
  answer->m_sourceOffsets[1] = config.source_offsets[1];

  if( ((config.source_offsets[0] != 0.0) || (config.source_offsets[1] != 0.0))
      && detector && detector->isFixedGeometry() )
    throw runtime_error( "Off-axis source offsets are not allowed for fixed-geometry"
                         " detector response functions." );

  // A fixed-geometry DRF computed for a specific scene (MakeFixedGeomResponse) already contains
  //  that scene's source, shielding and air in its curves, so any layer passed here would be
  //  applied a second time.  The GUI shows such a scene read-only and passes no layers.
  if( detector && detector->isFixedGeometry() && !detector->fixedGeometrySetupXml().empty()
      && !shieldings.empty() )
    throw runtime_error( "The detector response was computed for a specific source/shielding"
                         " setup, which it already includes; shieldings can not be added on top"
                         " of it." );

  // The cascade calculator corrects the lines for cascade summing, and gives the cascade part of
  //  sum peaks whose two lines are a cascade of a fit nuclide (see `random_sum_peak_status`).
  assert( !any_cascade_sum_peak || options.correct_for_cascade_summing );
  if( options.correct_for_cascade_summing )
  {
    // The API contract: requesting the correction without the needed DRF info
    //  is an error (the GUI checks first and prompts the user instead).
    if( !CascadeSummingCalc::drfHasNeededInfo( detector ) )
      throw runtime_error( "Cascade summing correction requires the detector"
          " response to have total-efficiency information; add it via the"
          " detector editor (Detector Response Select -> Modify), e.g. by"
          " attaching a Monte-Carlo characterization." );

    // Which peaks get a cascade window.  `evaluate()` returns one result per *stored* window, so
    //  a calculator that has no window for a peak silently applies no correction to it.  When the
    //  post-fit supplemental pass is enabled (always, for the GUI) it evaluates this model against
    //  the peaks the fit did *not* use as well - so give the calculator windows for every
    //  foreground peak up front, not just the fitted ones.
    //  Extra windows cannot perturb the fit: `applyCascadeToClusterMap` looks each result up by
    //  energy in the fit's own cluster map and skips the ones that do not match.
    vector<pair<double,double>> cascade_windows;
    {
      vector<PeakDef> cascade_window_peaks;
      if( input.supplemental_options.compute )
      {
        for( const shared_ptr<const PeakDef> &peak : foreground_peaks )
        {
          if( !peak )
            continue;

          // Match `compute_supplemental_peak_info(...)`, which only evaluates a not-used peak when
          //  its nuclide is already one of the fitted sources (a new nuclide would change the
          //  parameter layout).  A peak with no source, or a source not being fit, will never be
          //  asked about - so it needs no window.
          const SandiaDecay::Nuclide * const nuc = peak->parentNuclide();
          if( !nuc || !nuclides.count(nuc) )
            continue;

          // `observedPeakEnergyWidths` throws (and logs to cerr) for a peak with no assigned gamma.
          try
          {
            peak->gammaParticleEnergy();
          }catch( std::exception & )
          {
            continue;
          }

          cascade_window_peaks.push_back( *peak );
        }
      }else
      {
        cascade_window_peaks = peaks;
      }

      // Sum peaks have no nuclide, so the loop above skipped them.
      if( input.supplemental_options.compute )
      {
        for( const PeakDef &peak : peaks )
        {
          if( peak.isSumPeak() )
            cascade_window_peaks.push_back( peak );
        }
      }//if( input.supplemental_options.compute )

      cascade_windows = observedPeakEnergyWidths( cascade_window_peaks );

      // Collapse windows that share a gamma energy.  `evaluate()` returns one result per stored
      //  window and `applyCascadeToClusterMap` multiplies the matching cluster entry by each, so
      //  two peaks assigned the same gamma would apply c_net twice.  Keep the widest tolerance.
      //  (`observedPeakEnergyWidths` returns them sorted by energy.)
      vector<pair<double,double>> deduped;
      for( const pair<double,double> &ew : cascade_windows )
      {
        if( !deduped.empty() && (deduped.back().first == ew.first) )
          deduped.back().second = std::max( deduped.back().second, ew.second );
        else
          deduped.push_back( ew );
      }
      cascade_windows.swap( deduped );
    }

    // The windows the cascade sums are computed into, {energy, tolerance}: those of the sum peaks,
    //  with the calculator's own tolerance rule (CascadeSummingCalc's constructor) - see
    //  #applyCascadeToClusterMap - and the caller's explicit ones.  One window per energy (keeping
    //  the widest), as for the line windows above: two sum peaks of the same two lines would
    //  otherwise each get the cascade sums.
    vector<pair<double,double>> sum_windows;
    if( any_cascade_sum_peak )
    {
      for( const pair<double,double> &ew : observedPeakEnergyWidths( peaks ) )
      {
        if( cascade_sum_energies.count( ew.first ) )
          sum_windows.emplace_back( ew.first, std::max( 0.25, options.photopeak_cluster_sigma * ew.second ) );
      }
    }//if( any_cascade_sum_peak )

    if( !input.cascade_sum_windows.empty() && detector && detector->isFixedGeometry() )
      throw runtime_error( "Cascade-sum windows are not supported for a fixed-geometry detector response." );
    for( const pair<double,double> &window : input.cascade_sum_windows )
    {
      if( !(window.first > 0.0) || !(window.second > 0.0) )
        throw runtime_error( "Invalid cascade-sum window (energy and half-width must be positive)." );
      sum_windows.push_back( window );
    }

    std::sort( begin(sum_windows), end(sum_windows) );
    for( const pair<double,double> &window : sum_windows )
    {
      if( !answer->m_sumPeakWindows.empty() && (answer->m_sumPeakWindows.back().first == window.first) )
        answer->m_sumPeakWindows.back().second = std::max( answer->m_sumPeakWindows.back().second, window.second );
      else
        answer->m_sumPeakWindows.push_back( window );
    }

    // A volumetric source's pure sums are integrated at their window's energy, so the per-partner
    //  tables must cover it (DistributedSrcCalcT::cascade_correction_factor); a point source's
    //  functors work at any energy, so a point-only fit leaves the partner set as it was.
    const bool any_volumetric = std::any_of( begin(src_definitions), end(src_definitions),
              []( const ShieldingSourceFitCalc::SourceFitDef &src ){
                return src.sourceType != ShieldingSourceFitCalc::ModelSourceType::Point;
              } );
    vector<double> extra_partner_energies;
    if( any_volumetric )
    {
      for( const pair<double,double> &window : answer->m_sumPeakWindows )
        extra_partner_energies.push_back( window.first );
    }

    // Re-window an existing calculator when the caller has one for the same scene: the cascade
    //  enumeration and the shield-scatter table are the expensive part, and neither depends on
    //  the peak list.  See `ShieldSourceInput::reuse_cascade_calc`.  (It keeps its partner
    //  energies, so must have been built for the same sum windows when a source is volumetric.)
    if( input.reuse_cascade_calc )
    {
      answer->m_cascadeCalc = make_shared<const CascadeSummingCalc>( *input.reuse_cascade_calc,
                                        cascade_windows, options.photopeak_cluster_sigma );
    }else
    {

    vector<pair<const SandiaDecay::Nuclide *,double>> nuc_ages;
    vector<const SandiaDecay::Nuclide *> age_fit_nuclides;  //ages that may move during the fit
    for( const ShieldingSourceFitCalc::SourceFitDef &src : src_definitions )
    {
      if( src.nuclide )
        nuc_ages.emplace_back( src.nuclide, src.age );
      if( src.nuclide && (src.fitAge || src.ageDefiningNuc) )
        age_fit_nuclides.push_back( src.nuclide );
    }

    bool shields_present = false;
    const double shield_frac_h = shield_stack_hydrogen_fraction( shieldings, shields_present );

    answer->m_cascadeCalc = make_shared<const CascadeSummingCalc>( nuc_ages,
                    cascade_windows, options.photopeak_cluster_sigma,
                    detector, shield_frac_h, (shields_present && input.cascade_model.shield_scatter),
                    InterSpec::staticDataDirectory(), age_fit_nuclides,
                    input.cascade_model.angular_correlation, extra_partner_energies );
    }//if( input.reuse_cascade_calc ) / else

    // drfHasNeededInfo() guarantees this is known (> 0) for a fixed-geometry DRF.
    answer->m_cascadeFepScale = detector ? MakeFixedGeomResponse::perDecayFepScale( *detector ) : 1.0;
    assert( answer->m_cascadeFepScale > 0.0 );

    // Air attenuation at every partner energy, tabulated once (the detector-side constants are
    //  tabulated by the calculator itself - see CascadeSummingCalc::partnerFepIntrinsic).
    for( const double energy : answer->m_cascadeCalc->allPartnerEnergies() )
      answer->m_cascadePartnerAirMu.push_back( transmission_length_coefficient_air( energy ) );

    if( !answer->m_sumPeakWindows.empty() )
      assert( answer->m_cascadeFepScale == 1.0 );  //fixed-geometry DRFs are excluded above
  }//if( options.correct_for_cascade_summing )

  // Hold onto the input verbatim, so the per-peak supplemental information can be computed after
  //  the fit; see `ShieldingSourceChi2Fcn::SupplementalInfoOptions`.
  answer->m_create_input = input;

  // Resolve the volumetric-source efficiency method (Auto -> a concrete method) and build the
  //  transfer response if needed - once here, single-threaded, before any integration.
  answer->resolveVolumetricEffMethod();

  // Does the scene reach beside or behind the detector?  The old rule - every shell in front of
  //  the detector-face plane, and a bare point source in front of it - is the only thing a
  //  flat-disk model can integrate; anything past it needs the response's geometry, and must stay
  //  clear of the detector itself.
  double outer_start[3] = { 0.0, 0.0, 0.0 };
  bool have_material_shell = false;
  for( const ShieldingSourceFitCalc::ShieldingInfo &s : shieldings )
  {
    if( s.m_isGenericMaterial || !s.m_material )
      continue;
    have_material_shell = true;
    for( int i = 0; i < 3; ++i )
      outer_start[i] += std::max( 0.0, s.m_dimensions[i] );
  }
  const bool in_front = (distance > 0.0)
              && (!have_material_shell || (detector_face_plane_clearance( geom, outer_start, distance ) >= 0.0));
  answer->m_extendedScene = !in_front && !(detector && detector->isFixedGeometry());
  if( answer->m_extendedScene )
  {
    if( !answer->m_volEffResponse )
      throw runtime_error( "The source reaches beside or behind the detector face.  Only a detector"
                           " response with a modelled detector geometry can be used there - the"
                           " flat-disk efficiency describes the detector face-on only." );

    const double clearance = detector_enclosure_clearance( answer->m_volEffResponse->descriptor, geom,
                                    (have_material_shell ? outer_start : nullptr), distance,
                                    config.source_offsets[0], config.source_offsets[1] );
    if( !(clearance > 0.0) )
      throw runtime_error( "The source or its shielding overlaps the detector." );

  }//if( answer->m_extendedScene )

  // Drops to the flat-disk model if the response's rays cannot be built - a quiet fallback in front
  //  of the face; beside the detector, where there is no flat-disk answer, it throws instead.
  answer->buildDetectorSideRays();
  assert( !answer->m_extendedScene || answer->m_volEffResponse );

  // (That synthetic peaks are never fit to is checked by `ShieldingSourceFitCalc::fit_model(...)`:
  //  a model that is only evaluated may use them, to predict their counts.)

  //I think num_fit_params will end up same as inputPrams.numVariable()
  size_t num_fit_params = 0;
  
  // TODO: need to check that if we are fitting a shielding thickness we have an
  //  isotope that has more than one peak in the fit, and if it is also fitting
  //  age should have more than two peaks.  There are probably a few more things
  //  to check here...
  
  //Setup the parameters from the sources
  num_fit_params += answer->setInitialSourceDefinitions( src_definitions, shieldings, inputPrams );


  // Physical cap for a *fitted* shielding thickness along the center->detector axis (Spherical /
  //  CylinderSideOn: radius; CylinderEndOn: half-length; Rectangular: half-depth): the source's outer
  //  extent along that axis must stay inside the detector distance - beyond it the geometry is invalid
  //  (expected_peak_counts_imp throws "radius > distance"), which fails the fit.  Cap each such fitted
  //  thickness at the distance minus the fixed (non-fit) thicknesses of the other shells on that axis.
  //  This is a per-layer box bound: it does not exactly express the cumulative constraint when several
  //  axis layers are fit at once (a future manifold would), but it keeps the optimizer out of the
  //  invalid region.  The limit is the detector-face plane (detector_face_plane_clearance), so the
  //  on-axis distance is right whatever the source offsets.
  const int det_dim = (geom == GeometryType::CylinderEndOn) ? 1
                      : ((geom == GeometryType::Rectangular) ? 2 : 0);
  double fixed_axis_extent = 0.0;
  for( const ShieldingSourceFitCalc::ShieldingInfo &s : shieldings )
  {
    if( !s.m_isGenericMaterial && s.m_material && !s.m_fitDimensions[det_dim] )
      fixed_axis_extent += s.m_dimensions[det_dim];
  }
  double dim_fit_upper = distance - fixed_axis_extent;
  if( !(dim_fit_upper > 0.0) )     // fixed shells already reach the detector: keep the loose sanity bound
    dim_fit_upper = 1000.0*PhysicalUnits::m;
  dim_fit_upper = std::min( dim_fit_upper, 1000.0*PhysicalUnits::m );

  // An extended scene is limited by the detector's outside, which a shell can run into growing in
  //  any direction - so EVERY fitted dimension gets a cap: the largest value that stays clear of
  //  the detector, with the other fitted dimensions at their lower bound and the fixed ones as they
  //  are.  The clear region shrinks monotonically as any dimension grows, so bisection finds it.
  const auto fit_upper = [&]( const size_t shell_index, const int dim, const double front_upper ) -> double {
    if( !answer->m_extendedScene )
      return front_upper;

    const ceelo::GeometryDescriptor &gd = answer->m_volEffResponse->descriptor;
    const auto clearance_with = [&]( const double value ) -> double {
      double outer[3] = { 0.0, 0.0, 0.0 };
      for( size_t k = 0; k < shieldings.size(); ++k )
      {
        const ShieldingSourceFitCalc::ShieldingInfo &s = shieldings[k];
        if( s.m_isGenericMaterial || !s.m_material )
          continue;
        for( int d = 0; d < 3; ++d )
        {
          double v = s.m_fitDimensions[d] ? 0.0 : std::max( 0.0, s.m_dimensions[d] );
          if( (k == shell_index) && (d == dim) )
            v = value;
          outer[d] += v;
        }
      }
      return detector_enclosure_clearance( gd, geom, outer, distance,
                                           config.source_offsets[0], config.source_offsets[1] );
    };//clearance_with

    double lo = 0.0, hi = 1000.0*PhysicalUnits::m;
    if( clearance_with( hi ) > 0.0 )
      return hi;
    for( int iter = 0; (iter < 200) && ((hi - lo) > 1.0E-4*PhysicalUnits::mm); ++iter )
    {
      const double mid = 0.5*(lo + hi);
      if( clearance_with( mid ) > 0.0 )
        lo = mid;
      else
        hi = mid;
    }
    return lo;
  };//fit_upper


  //setup the parameters for the shieldings
  for( size_t i = 0; i < shieldings.size(); ++i )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &info = shieldings[i];
    
    if( info.m_isGenericMaterial )
    {
      const double an = info.m_dimensions[0]; //select->atomicNumber();
      const double ad = info.m_dimensions[1]; //select->arealDensity();
      const bool fitAn = info.m_fitDimensions[0];
      const bool fitAD = info.m_fitDimensions[1];
      
      const string name = "Generic_" + std::to_string(i);
      const double adUnits = PhysicalUnits::g/PhysicalUnits::cm2;
      
      num_fit_params += fitAn + fitAD;
      
      if( fitAn )
        inputPrams.add( name + "_AN", an, std::max(0.1*an,2.5),
                       1.0*MassAttenuation::sm_min_xs_atomic_number,
                       1.0*MassAttenuation::sm_max_xs_atomic_number );
      else
        inputPrams.add( name + "_AN_FIXED", an );
      
      if( fitAD )
        inputPrams.add( name + "_AD", ad, std::max(5.0*adUnits, 0.1*ad), 0.0, 400.0*adUnits );  //400g/cm2 is about 35cm Pb
      else
        inputPrams.add( name + "_AD", ad );
      
      inputPrams.add( name + "_dummyshielding2", 0.0 );
    }else
    {
      std::shared_ptr<const Material> mat = info.m_material;
      string name;
      if( mat )
        name = mat->name + std::to_string(i);
      else
        name = "unspecifiedmat_" + std::to_string(i);

      // Variant-2 volumetric trace sources (TotalActivity / in-situ exponential) fold 1/vol into the
      //  integrand.  If the fit drives such a source shell's thickness to *exactly* 0 while it wraps a
      //  non-source inner core (the shell collapsing onto the core), that exact point is singular
      //  (NaN/discontinuous) - though every positive thickness is fine, and a single innermost source
      //  shell is already continuous through 0.  So give only these shells' fitted dimensions a
      //  negligible lower bound (0.1 nm), which keeps the optimizer a hair off the singular point: it
      //  returns the correct concentrated-source limit and preserves the gradient (it is NOT a volume
      //  floor - other shells, shields, and self-attenuating sources keep a 0 lower bound, and fixed
      //  dimensions are unbounded, so e.g. equal-length nested cylinders still model a true 0-thickness
      //  endcap).
      double dimLowerBound = 0.0;
      for( const ShieldingSourceFitCalc::TraceSourceInfo &ts : info.m_traceSources )
      {
        if( (ts.m_type == TraceActivityType::TotalActivity)
            || (ts.m_type == TraceActivityType::ExponentialDistribution) )
          dimLowerBound = 1.0E-8 * PhysicalUnits::cm;
      }

      switch( geom )
      {
        case GeometryType::Spherical:
        {
          const double thickness = info.m_dimensions[0];
          const bool fitThickness = mat ? info.m_fitDimensions[0] : false;
          
          num_fit_params += fitThickness;
          
          if( fitThickness )
            inputPrams.add( name + "_thickness", thickness, std::max(10.0*PhysicalUnits::mm,0.25*thickness), dimLowerBound, fit_upper( i, 0, dim_fit_upper ) );
          else
            inputPrams.add( name + "_thickness", thickness );
          
          inputPrams.add( name + "_dummyshielding1", 0.0 );
          inputPrams.add( name + "_dummyshielding2", 0.0 );
          
          break;
        }//case GeometryType::Spherical:
          
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
        {
          const double rad = info.m_dimensions[0];
          const double len = info.m_dimensions[1];
          
          const bool fitRad = mat ? info.m_fitDimensions[0] : false;
          const bool fitLen = mat ? info.m_fitDimensions[1] : false;
          
          num_fit_params += fitRad;
          num_fit_params += fitLen;
          
          if( fitRad )
            inputPrams.add( name + "_dr", rad, std::max(2.5*PhysicalUnits::mm,0.25*rad), dimLowerBound, fit_upper( i, 0, ((det_dim == 0) ? dim_fit_upper : 1000.0*PhysicalUnits::m) ) );
          else
            inputPrams.add( name + "_dr", rad );
          
          if( fitLen )
            inputPrams.add( name + "_dz", len, std::max(2.5*PhysicalUnits::mm,0.25*len), dimLowerBound, fit_upper( i, 1, ((det_dim == 1) ? dim_fit_upper : 1000.0*PhysicalUnits::m) ) );
          else
            inputPrams.add( name + "_dz", len );
          
          inputPrams.add( name + "_dummyshielding2", 0.0 );
          
          break;
        }//case GeometryType::CylinderEndOn and CylinderSideOn:
          
          
        case GeometryType::Rectangular:
        {
          const double width = info.m_dimensions[0];
          const double height = info.m_dimensions[1];
          const double depth = info.m_dimensions[2];
          
          const bool fitWidth = mat ? info.m_fitDimensions[0] : false;
          const bool fitHeight = mat ? info.m_fitDimensions[1] : false;
          const bool fitDepth = mat ? info.m_fitDimensions[2] : false;
          
          num_fit_params += fitWidth;
          num_fit_params += fitHeight;
          num_fit_params += fitDepth;
          
          if( fitWidth )
            inputPrams.add( name + "_dx", width, std::max(2.5*PhysicalUnits::mm,0.25*width), dimLowerBound, fit_upper( i, 0, 1000.0*PhysicalUnits::m ) );
          else
            inputPrams.add( name + "_dx", width );
          
          if( fitHeight )
            inputPrams.add( name + "_dy", height, std::max(2.5*PhysicalUnits::mm,0.25*height), dimLowerBound, fit_upper( i, 1, 1000.0*PhysicalUnits::m ) );
          else
            inputPrams.add( name + "_dy", height );
          
          if( fitDepth )
            inputPrams.add( name + "_dz", depth, std::max(2.5*PhysicalUnits::mm,0.25*depth), dimLowerBound, fit_upper( i, 2, dim_fit_upper ) );
          else
            inputPrams.add( name + "_dz", depth );
          
          break;
        }//case GeometryType::Rectangular:
          
        case GeometryType::NumGeometryType:
        {
          assert( 0 );
          break;
        }//case GeometryType::NumGeometryType:
      }//switch( geometry() )
    }//if( generic material ) / else
  }//for( size_t i = 0; i < shieldings.size(); ++i )
  
  //  if( num_fit_params < 1 )
  //    throw runtime_error( "There is nothing being fit for" );
  
  if( background && background_peaks && !background_peaks->empty() )
  {
    if( options.background_peak_subtract )
    {
      vector<PeakDef> backgroundpeaks;
      for( const auto &p : *background_peaks )
        backgroundpeaks.push_back( *p );
      answer->setBackgroundPeaks( backgroundpeaks, background->live_time(), background_sf );
    }else
    {
      cerr << __FUNCTION__ << ": background peaks were passed in, but options said background peak subtraction was not wanted!" << endl;
      // In principle, this is fine - I just want to make sure things were being treated consistently before
      //  the check for `options.background_peak_subtract` was added 20240917
      assert( 0 );
    }
  }//if( background && background_peaks && !background_peaks->empty() )
  
  
  for( size_t shielding_index = 0; shielding_index < shieldings.size(); ++shielding_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = shieldings[shielding_index];
    
    for( const auto &el_nucs : shield.m_nuclideFractions_ )
    {
      const SandiaDecay::Element * const el = el_nucs.first;
      const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &nuc_frac_fits = el_nucs.second;
      
      assert( el );
      
      // If we arent fitting any mass fractions, we wont need add any parameters for this element
      bool is_fitting_any_el = false;
      
      //Get the isotopes to fit mass fractions of, for this element, and their initial values
      double fracmaterial_fit = 0.0;
      vector<pair<const SandiaDecay::Nuclide *,double>> massfracs;
      for( const auto &i : nuc_frac_fits )
      {
        if( std::get<2>(i) )
        {
          is_fitting_any_el = true;
          fracmaterial_fit += std::get<1>(i);
          massfracs.emplace_back( std::get<0>(i), std::get<1>(i) );
        }
      }//for( const auto &i : nuc_frac_fits )
      
      if( !is_fitting_any_el )
        continue; //just keep in mind may still be a self-atten source, that isnt being fit
      
      shared_ptr<const Material> mat = shield.m_material;
      if( !mat )
        throw runtime_error( "ShieldingSourceDisplay::shieldingFitnessFcn(...)"
                            " serious logic error when fitting for mass frac - invalid material");
      
      if( massfracs.size() == 1 )
      {
        string msg = "Only a single nuclide of " + (el ? el->symbol : "nullptr") + " is selected"
        " to vary (" + (massfracs[0].first ? massfracs[0].first->symbol : string("other nuclides"))
        + ") - you need to select either multiple nuclides for each element, or one nuclide"
        " and vary the non-source nuclides.";
        
        passMessage( msg, WarningWidget::WarningMsgHigh );
        throw runtime_error( "Error fitting mass fraction - " + msg );
      }//if( massfracs.size() == 1 )
      
      if( fracmaterial_fit <= 0.0 )
      {
        passMessage( "When fitting for mass fractions of source nuclides, the "
                    "sum of the fit for mass fractions equal the sum of the "
                    "initial values, therefore the initial sum of mass "
                    "fractions must be greater than 0.0",
                    WarningWidget::WarningMsgHigh );
        throw runtime_error( "Error fitting mass fraction - sum fit fractions zero or less." );
      }//if( fracmaterial <= 0.0 )
      
      double usedmassfrac = 0.0;
      const size_t num_frac_fit_pars = (massfracs.empty() ? 0 : massfracs.size()-1);
      for( size_t frac_index = 0; frac_index < num_frac_fit_pars; ++frac_index )
      {
        const pair<const SandiaDecay::Nuclide *,double> &nmf = massfracs[frac_index];
        
        string name = mat->name + "_" + (nmf.first ? nmf.first->symbol : (el->symbol + "_other"))
                      + "_" + std::to_string(shielding_index);
        double val = 0.0;
        const double remaining_frac = (fracmaterial_fit - usedmassfrac);
        if( remaining_frac > nmf.second )
          val = nmf.second / remaining_frac;
        
        usedmassfrac += nmf.second;
        inputPrams.add( name, val, max(0.1*val,0.01), 0, 1.0 );
        ++num_fit_params;
      }//for( size_t j = 0; i < nmassfrac; ++j )
    }//for( const auto &el_nucs : shield.m_nuclideFractions_ )
  }//for( size_t shielding_index = 0; shielding_index < shieldings.size(); ++shielding_index )
  
  
  // The random-summing resolving time is the last parameter, in microseconds; fit only when there
  //  are sum peaks to determine it.
  if( random_sum )
  {
    const double us = 1.0E-6 * PhysicalUnits::second;
    const double upper_us = answer->m_randomSumTimeUpper / us;
    double value_us = options.random_sum.resolving_time / us;
    if( !(value_us >= 0.0) || IsInf(value_us) )
      value_us = 0.0;

    // None entered: the detector's own, if it carries one (e.g., from Make Detector Response)
    if( !(value_us > 0.0) && detector && detector->pileupResolvingTime() )
    {
      value_us = detector->pileupResolvingTime()->value / us;
      char buffer[160];
      snprintf( buffer, sizeof(buffer), "No resolving time was entered, so the detector response's,"
                " %.4g us, was used%s.", value_us,
                (options.random_sum.fit_time && answer->numSumPeaks()) ? " to start the fit from" : "" );
      answer->m_randomSumNotes.push_back( buffer );
    }

    // A resolving time longer than the dead time per count, or than the recorded rate allows, is
    //  impossible (most likely a unit mix-up), and would wipe out every peak; use the limit, and say so.
    if( value_us > upper_us )
    {
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "The resolving time entered, %.4g us, is longer than the %.3g us"
               " the dead time and count rate allow, which is impossible; %.3g us was used instead.",
               value_us, upper_us, upper_us );
      answer->m_randomSumNotes.push_back( buffer );
      value_us = upper_us;
    }

    // Every sum peak used sets the resolving time; see the post-fit notes on how much of each is a
    //  cascade sum, and on peaks that disagree with the rest.
    answer->m_randomSumTimeFit = (options.random_sum.fit_time && (answer->numSumPeaks() > 0));
    if( answer->m_randomSumTimeFit )
    {
      if( !(value_us > 0.0) )
        value_us = 1.0;
      value_us = std::min( value_us, 0.5*upper_us );
      inputPrams.add( "RandomSumTime", value_us, std::max( 0.01, 0.1*value_us ), 0.0, upper_us );
      ++num_fit_params;
    }else
    {
      inputPrams.add( "RandomSumTime", value_us );
    }
  }//if( random_sum )

  if( num_fit_params != inputPrams.numVariable() )
    throw runtime_error( "ShieldingSourceDisplay::shieldingFitnessFcn(...): "
                        "there is a serious logic error in this function, "
                        "please let wcjohns@sandia.gov know about this." );
  
  const size_t num_expected = answer->numExpectedFitParameters();
  const size_t num_input_pars = inputPrams.parameters().size();
  assert( num_expected == num_input_pars );
  if( num_expected != num_input_pars )
    throw logic_error( "ShieldingSourceDisplay::shieldingFitnessFcn(...): "
                      "mismatch between num expected fit parameters, and number actual fit pars." );
  // The held single-scatter correction of the cascade partner totals, at the starting parameters
  //  (a fit refreshes it at its answer - ShieldingSourceFitCalc::fit_model).
  answer->m_cascadeScatter = answer->computeCascadeScatterCorrection( inputPrams.values() );

  return {answer, inputPrams};
}//pair<shared_ptr<ShieldingSourceChi2Fcn>,ShieldingSourceFitCalc::FitParameters> create(...)


shared_ptr<const CascadeScatterModel::Correction> ShieldingSourceChi2Fcn::cascadeScatterCorrection() const
{
  std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
  return m_cascadeScatter;
}


std::string ShieldingSourceChi2Fcn::cascadeScatterError() const
{
  std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
  return m_cascadeScatterError;
}


double ShieldingSourceChi2Fcn::refreshCascadeScatterCorrection( const std::vector<double> &params )
{
  const shared_ptr<const CascadeScatterModel::Correction> previous = cascadeScatterCorrection();
  const shared_ptr<const CascadeScatterModel::Correction> fresh = computeCascadeScatterCorrection( params );
  if( !fresh && !previous )
    return 0.0;

  const double change = (fresh && previous) ? fresh->maxRelativeChange( *previous )
                                            : std::numeric_limits<double>::infinity();
  adoptCascadeScatterCorrection( fresh );
  return change;
}//refreshCascadeScatterCorrection(...)


void ShieldingSourceChi2Fcn::adoptCascadeScatterCorrection(
                                 const shared_ptr<const CascadeScatterModel::Correction> &correction )
{
  {
    std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
    if( m_cascadeScatter == correction )
      return;
    m_cascadeScatter = correction;
  }
  {
    // The point-source cascade memos hold corrections made with the previous ratios.
    std::lock_guard<std::mutex> lock( m_cascadeCorrMutex );
    m_cascadeCorrCache.clear();
    m_sumWindowCache.clear();
  }
}//adoptCascadeScatterCorrection(...)


bool ShieldingSourceChi2Fcn::cascadeActiveForNuclide( const SandiaDecay::Nuclide *src,
                                                      const double src_age ) const
{
  if( !src || !m_cascadeCalc || !m_detector )
    return false;

  // Upper-bound geometry: closest possible element, no attenuation, on the flat disk the partner
  //  legs use.  The closest element is the assembly's outer surface nearest the detector face,
  //  which for anything but an on-axis sphere is not the distance less one dimension.
  double outer[3] = { 0.0, 0.0, 0.0 };
  for( const ShieldingSourceFitCalc::ShieldingInfo &sh : m_initial_shieldings )
  {
    if( sh.m_isGenericMaterial || !sh.m_material )
      continue;
    for( int i = 0; i < 3; ++i )
      outer[i] += std::max( 0.0, sh.m_dimensions[i] );
  }
  // Beside or behind the detector: how near the source comes to the detector's outside.
  const double clearance = (m_extendedScene && m_volEffResponse)
              ? detector_enclosure_clearance( m_volEffResponse->descriptor, m_geometry, outer, m_distance,
                                              m_sourceOffsets[0], m_sourceOffsets[1] )
              : detector_face_clearance( m_geometry, outer, m_distance, m_sourceOffsets[0], m_sourceOffsets[1] );
  const double closest = std::max( 0.1*PhysicalUnits::cm, clearance );
  const double det_diam = m_detector->detectorDiameter();
  const double omega = DetectorPeakResponse::fractionalSolidAngle( det_diam,
                                  closest + m_detector->detectorSetback() );

  const std::vector<double> &energies = m_cascadeCalc->allPartnerEnergies();
  const std::vector<double> &feps = m_cascadeCalc->partnerFepIntrinsic();
  const std::vector<double> &tots = m_cascadeCalc->partnerTotIntrinsic();
  const auto find_idx = [&energies]( const double energy ) -> int {
    return CascadeSummingCalc::nearestEnergyIndex( energies, energy );
  };
  const std::function<double(double)> fep_f = [&]( double energy ) -> double {
    const int j = find_idx(energy);
    return ((j >= 0) && (static_cast<size_t>(j) < feps.size())) ? omega * feps[j] : 0.0;
  };
  const std::function<double(double)> tot_f = [&]( double energy ) -> double {
    const int j = find_idx(energy);
    return ((j >= 0) && (static_cast<size_t>(j) < tots.size())) ? omega * tots[j] : 0.0;
  };

  bool active = false;
  try
  {
    const std::vector<ceelo::AnalyticPeakResult> est
              = m_cascadeCalc->evaluate<double>( src, src_age, fep_f, tot_f );
    for( const ceelo::AnalyticPeakResult &r : est )
      active = (active || (r.found && (std::fabs(1.0 - r.c_net) >= 1.0E-4)));
  }catch( std::exception & )
  {
    active = true;  //be safe: apply the correction if the estimate failed
  }

  return active;
}//cascadeActiveForNuclide(...)


bool ShieldingSourceChi2Fcn::hasPureCascadeSums( const SandiaDecay::Nuclide *src, const double src_age ) const
{
  if( !src || !m_cascadeCalc || m_sumPeakWindows.empty() )
    return false;

  std::vector<ceelo::PeakWindow> windows;
  for( const std::pair<double,double> &ew : m_sumPeakWindows )
  {
    ceelo::PeakWindow window;
    window.energy_keV = ew.first;
    window.tolerance_keV = ew.second;
    windows.push_back( window );
  }

  // Any efficiencies will do: the question is whether some coincidence lands in a window.
  const std::function<double(double)> eff = []( double ) -> double { return 0.01; };
  try
  {
    const std::vector<ceelo::AnalyticPeakResult> est
              = m_cascadeCalc->evaluateWindows<double>( src, src_age, windows, eff, eff, true );
    for( const ceelo::AnalyticPeakResult &r : est )
    {
      if( !r.found && (r.pure_sum_rate > 0.0) )
        return true;
    }
  }catch( std::exception & )
  {
    return true;  //be safe, as #cascadeActiveForNuclide
  }

  return false;
}//hasPureCascadeSums(...)


shared_ptr<const CascadeScatterModel::Correction>
             ShieldingSourceChi2Fcn::computeCascadeScatterCorrection( const vector<double> &params ) const
{
  {
    // Only a failure of this compute is reported; one before it (e.g., at `create()`) is not.
    std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
    m_cascadeScatterError.clear();
  }

  // (With the shield-scatter continuum turned off by the caller - ShieldSourceInput::cascade_model -
  //  there is nothing to correct: the model's ratio would put the scatter back.)
  if( !sm_cascade_single_scatter || !m_create_input.cascade_model.shield_scatter
     || !m_cascadeCalc || !m_options.correct_for_cascade_summing
     || !m_detector || !m_detector->isValid() || m_detector->isFixedGeometry() )
    return nullptr;

  const vector<double> &partners = m_cascadeCalc->allPartnerEnergies();
  if( partners.empty() )
    return nullptr;

  // The scene, as the fit's own shells describe it at `params`.
  CascadeScatterModel::Scene scene;
  scene.geometry = m_geometry;
  scene.distance = m_distance;
  scene.source_offset[0] = m_sourceOffsets[0];
  scene.source_offset[1] = m_sourceOffsets[1];

  // Whether a nuclide's summing reads the correction: its lines' (#cascadeActiveForNuclide), or its
  //  pure cascade sums into the sum windows, which are computed whether or not its lines can sum.
  const auto reads_scatter = [&]( const SandiaDecay::Nuclide * const nuc ) -> bool {
    const double nuc_age = age_imp<double>( nuc, params );
    return cascadeActiveForNuclide( nuc, nuc_age ) || hasPureCascadeSums( nuc, nuc_age );
  };

  bool any_mass = false;
  for( size_t i = 0; i < m_initial_shieldings.size(); ++i )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[i];
    CascadeScatterModel::Layer layer;
    if( isGenericMaterial( i ) )
    {
      layer.generic_an = atomicNumber_imp<double>( i, params );
      layer.generic_ad = arealDensity_imp<double>( i, params );
      any_mass = (any_mass || (layer.generic_ad > 0.0));
    }else
    {
      if( !shield.m_material )
        return nullptr;
      layer.material = shield.m_material;
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          layer.thickness[0] = sphericalThickness_imp<double>( i, params );
          break;
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          layer.thickness[0] = cylindricalRadiusThickness_imp<double>( i, params );
          layer.thickness[1] = cylindricalLengthThickness_imp<double>( i, params );
          break;
        case GeometryType::Rectangular:
          layer.thickness[0] = rectangularWidthThickness_imp<double>( i, params );
          layer.thickness[1] = rectangularHeightThickness_imp<double>( i, params );
          layer.thickness[2] = rectangularDepthThickness_imp<double>( i, params );
          break;
        case GeometryType::NumGeometryType:
          return nullptr;
      }//switch( m_geometry )
      any_mass = (any_mass || ((shield.m_material->density > 0.0) && (layer.thickness[0] > 0.0)));
    }//if( generic ) / else

    // A layer is a source layer when it holds a self-attenuating or trace source that
    //  #build_volumetric_calculators corrects for cascade summing, or computes the pure cascade
    //  sums of: no calculator reads the field of any other.
    bool is_source = false;
    if( shield.m_material && !isGenericMaterial( i ) )
    {
      vector<const SandiaDecay::Nuclide *> srcs;
      for( const ShieldingSourceFitCalc::TraceSourceInfo &p : shield.m_traceSources )
        srcs.push_back( p.m_nuclide );
      for( const auto &el_nucs : shield.m_nuclideFractions_ )
      {
        for( const std::tuple<const SandiaDecay::Nuclide *,double,bool> &nuc : el_nucs.second )
          srcs.push_back( std::get<0>(nuc) );
      }
      for( size_t j = 0; !is_source && (j < srcs.size()); ++j )
        is_source = (srcs[j] && reads_scatter( srcs[j] ));
    }//if( a material layer )
    if( is_source )
      scene.source_layers.push_back( i );

    scene.layers.push_back( layer );
  }//for( shieldings )

  if( !any_mass )
    return nullptr;

  // The centre point, for a point source that can sum (the point path reads R only when there is
  //  one: Correction::hasCentre).
  scene.centre_point = false;
  for( size_t i = 0; !scene.centre_point && (i < numNuclides()); ++i )
  {
    const SandiaDecay::Nuclide * const nuc = nuclide( static_cast<int>(i) );
    scene.centre_point = (nuc && !isVolumetricSource( nuc ) && reads_scatter( nuc ));
  }
  if( !scene.centre_point && scene.source_layers.empty() )
    return nullptr;

  // The denominator mirrors production's partner total: the fan's transmission beside or behind the
  //  detector, else the central ray's - to the face centre for point sources, and for volumetric
  //  ones to the crystal centre when their legs are the response's (build_cascade_fields).
  scene.production_fan_transmission = usePointFan();
  scene.production_scatter_table = m_cascadeCalc->scatterAugment().valid();
  bool shields_present = false;
  scene.production_frac_h = shield_stack_hydrogen_fraction( m_initial_shieldings, shields_present );

  CascadeScatterModel::Detector det;
  det.crystal_radius = 0.5 * m_detector->modeledCrystalDiameter();
  det.crystal_setback = m_detector->modeledCrystalSetback();
  const shared_ptr<const ceelo::DetectorResponse> response = m_detector->ceeloResponse();
  det.crystal_length = response ? (response->geometry().detector_length() * PhysicalUnits::cm)
                                : m_detector->modeledCrystalDiameter();
  if( !(det.crystal_radius > 0.0) || !(det.crystal_length > 0.0) )
    return nullptr;

  scene.point_ray_depth = 0.0;
  scene.volume_ray_depth = (m_volEffResponse && (sm_cascade_response_legs_front || m_extendedScene))
                           ? (det.crystal_setback + 0.5*det.crystal_length) : 0.0;

  // The far-field, normal-incidence intrinsic total - as CascadeSummingCalc's scatter table takes it.
  const shared_ptr<const DetectorPeakResponse> drf = m_detector;
  det.intrinsic_total = [drf]( const double energy ) -> double {
    try
    {
      const double far_dist = 1.0E6 * PhysicalUnits::cm;
      return drf->totalEfficiencyEval( static_cast<float>(energy), 0.0, 0.0, far_dist ).value
             / DetectorPeakResponse::fractionalSolidAngle( drf->detectorDiameter(), far_dist + drf->detectorSetback() );
    }catch( std::exception & )
    {
      return 0.0;
    }
  };

  try
  {
    shared_ptr<const CascadeScatterModel::Correction> answer
                    = CascadeScatterModel::computeCached( scene, det, partners, InterSpec::staticDataDirectory() );
    std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
    m_cascadeScatterError.clear();
    return answer;
  }catch( std::exception &e )
  {
    // Production's own partner totals stand; the fit's warnings say so (#cascadeScatterError).
    cerr << "ShieldingSourceChi2Fcn: single-scatter cascade correction not computed: " << e.what() << endl;
    std::lock_guard<std::mutex> lock( m_cascadeScatterMutex );
    m_cascadeScatterError = e.what();
    if( m_cascadeScatterError.empty() )
      m_cascadeScatterError = "unknown error";
    return nullptr;
  }
}//computeCascadeScatterCorrection(...)
  

//This class evaluated the chi2 of a given hypothesis, where it is assumed the
//  radioactive source is a point source located at the center of concentric
//  spherical shells consisting of non-radioactive materials, that may either
//  be defined via the 'Material' class, or be a generic material defined by
//  atomic number and areal density which is indicated by a NULL pointer.
//
//paramaters:
//-Activity nuclide 0, where nuclides are sorted alphebaetically by name
//-Age of nuclide 0
//-Activity nuclide 1
//-Age of nuclide 1
// ...
//if material 0 normal material (if Material* is non-NULL pointer)
//    -Material Thinckness
//else if generic material (if Material* is NULL)
//    -atomic number
//    -areal density
//if material 0 normal material (if Material* is non-NULL pointer)
//    -Material Thinckness
//else if generic material (if Material* is NULL)
//    -atomic number
//    -areal density
// ...

ShieldingSourceChi2Fcn::ShieldingSourceChi2Fcn(
                                 const double distance, const double liveTime, const double realTime,
                                 const std::vector<PeakDef> &peaks,
                                 std::shared_ptr<const DetectorPeakResponse> detector,
                                 const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                 const GeometryType geometry,
                                 const ShieldingSourceFitCalc::ShieldingSourceFitOptions &options )
  : m_cancel( make_shared<std::atomic<CalcStatus>>( CalcStatus::NotCanceled ) ),
    m_isFitting( false ),
    m_distance( distance ),
    m_liveTime( liveTime ),
    m_peaks( peaks ),
    m_backgroundPeakScale( -1.0 ),
    m_detector( detector ),
    m_initial_shieldings( shieldings ),
    m_nuclides( 0, (const SandiaDecay::Nuclide *)NULL ),
    m_geometry( geometry ),
    m_options( options ),
    m_realTime( realTime )
{
  set<const SandiaDecay::Nuclide *> nucs;
  for( const PeakDef &p : m_peaks )
  {
    if( p.parentNuclide() )
      nucs.insert( p.parentNuclide() );
  }
      
  for( const SandiaDecay::Nuclide *n : nucs )
    m_nuclides.push_back( n );
  
  std::sort( m_nuclides.begin(), m_nuclides.end(),
            []( const SandiaDecay::Nuclide *lhs, const SandiaDecay::Nuclide *rhs ) -> bool {
              if( !lhs ) return false;
              if( !rhs ) return true;
              return (lhs->symbol < rhs->symbol);
  } );
    
  // Go through and sanity-check self attenuating and trace sources
  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    const shared_ptr<const Material> &material = info.m_material;
    
    const map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,bool>>> &nuclideFractions
                                                                        = info.m_nuclideFractions_;
    size_t num_self_atten = 0;
    for( const auto &el_nucs : nuclideFractions )
      num_self_atten += el_nucs.second.size();
    
    if( !material && (num_self_atten || !info.m_traceSources.empty()) )
    {
      throw runtime_error( "ShieldingSourceChi2Fcn: Self attenuating and trace sources must"
                          " be empty for a generic shielding" );
    }
    
    // Check trace sources.
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : info.m_traceSources )
    {
      const SandiaDecay::Nuclide *nuc = trace.m_nuclide;
      if( !nuc )
        throw runtime_error( "ShieldingSourceChi2Fcn: null trace source" );
      
      if( !nucs.count(nuc) )
        throw runtime_error( "ShieldingSourceChi2Fcn: self attenuating nuclide "
                            + nuc->symbol + " doesnt have a peak with that as an assigned nuclide" );
    }//for( loop over trace sources )
    
    // Check self-attenuating sources
    std::map<short,double> self_atten_mass_fracs;
    for( const auto &el_nucs : nuclideFractions )
    {
      const SandiaDecay::Element * const el = el_nucs.first;
      const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &els_nucs = el_nucs.second;
      assert( el );
      assert( !els_nucs.empty() );
      if( nucs.empty() )
        continue;
      
      if( !el )
        throw std::logic_error( "ShieldingSourceChi2Fcn: got a nullptr element for self-atten nuclide list" );
      
      size_t num_fit = 0;
      set<const SandiaDecay::Nuclide *> nucs_seen;
      for( const auto &nuc_frac_fit : els_nucs )
      {
        assert( material );
        
        const SandiaDecay::Nuclide * const nuc = std::get<0>(nuc_frac_fit);
        assert( !nuc || (nuc->atomicNumber == el->atomicNumber) );
        
        const double mass_frac = std::get<1>(nuc_frac_fit);
        const bool fit = std::get<2>(nuc_frac_fit);
        
        if( nucs_seen.count(nuc) )
          throw runtime_error( "ShieldingSourceChi2Fcn: duplicate self-atten nuclide, "
                              + (nuc ? nuc->symbol : string("other fraction")) + ", seen." );
        
        nucs_seen.insert(nuc);
        num_fit += fit;
        
        if( nuc && !nucs.count(nuc) )
          throw runtime_error( "ShieldingSourceChi2Fcn: self attenuating nuclide "
                              + nuc->symbol + " doesnt have a peak with that as an assigned nuclide" );
        
        if( !self_atten_mass_fracs.count(el->atomicNumber) )
          self_atten_mass_fracs[el->atomicNumber] = 0.0;
        self_atten_mass_fracs[el->atomicNumber] += mass_frac;
        
        int hasElement = 0;
        for( const auto &p : material->elements )
          hasElement += (p.first->atomicNumber == el->atomicNumber);
        
        for( const auto &p : material->nuclides )
          hasElement += nuc ? (p.first == nuc) : (p.first->atomicNumber == el->atomicNumber);
        
        if( !hasElement )
          throw runtime_error( "ShieldingSourceChi2Fcn: self attenuating nuclide "
                              + (nuc ? nuc->symbol : "other nuclides") + " not in shielding " + material->name );
      }//for( const auto &nuc_frac_fit : nucs )
      
      if( num_fit == 1 )
      {
        throw runtime_error( "ShieldingSourceChi2Fcn: element " + el->name + " is fitting for a"
                            " single nuclide fraction. You must fit for either no nuclides in an"
                            " element, or more than one." );
      }
    }//for( const auto &el_nucs : nuclideFractions )
  }//for( const ShieldingSourceFitCalc::ShieldingInfo &info : shieldings )
}//ShieldingSourceChi2Fcn


ShieldingSourceChi2Fcn::~ShieldingSourceChi2Fcn()
{
  {//begin lock on m_zombieCheckTimerMutex
    std::lock_guard<std::mutex> scoped_lock( m_zombieCheckTimerMutex );
    
    if( m_zombieCheckTimer )
    {
      boost::system::error_code ec;
      m_zombieCheckTimer->cancel( ec );
      if( ec )
        cerr << "ShieldingSourceChi2Fcn::fittingIsFinished(): Got error cancelling m_zombieCheckTimer: "
        << ec.message() << endl;
      m_zombieCheckTimer.reset();
    }//if( m_zombieCheckTimer )
  }//end lock on m_zombieCheckTimerMutex
}


const GeometryType ShieldingSourceChi2Fcn::geometry() const
{
  return m_geometry;
}


void ShieldingSourceChi2Fcn::cancelFit()
{
  *m_cancel = CalcStatus::UserCanceled;
}
  
  
void ShieldingSourceChi2Fcn::cancelFitWithNoUpdate()
{
  *m_cancel = CalcStatus::CanceledNoUpdate;
}
  


void ShieldingSourceChi2Fcn::setGuiProgressUpdater( std::shared_ptr<GuiProgressUpdateInfo> updateInfo )
{
  m_guiUpdateInfo = updateInfo;
}//void setGuiUpdater(...)
  
  
void ShieldingSourceChi2Fcn::fittingIsStarting( const size_t deadlineMs )
{
  m_isFitting = true;
  
  Wt::WServer *server = Wt::WServer::instance();
  if( deadlineMs && server )
  {
    std::lock_guard<std::mutex> scoped_lock( m_zombieCheckTimerMutex );
    m_zombieCheckTimer = make_shared<boost::asio::deadline_timer>( server->ioService() );
    m_zombieCheckTimer->expires_from_now( boost::posix_time::milliseconds(deadlineMs) );
    // If the time runs out just as the fit ends, it is too late to cancel the timer, so it must not use `this`
    m_zombieCheckTimer->async_wait( [cancel = m_cancel]( const boost::system::error_code &ec ){
      if( ec )  //timer was cancelled
        return;
      
      *cancel = CalcStatus::Timeout;
      
      cerr << "In Zombie callback!" << endl;
    } );
  }//if( deadlineMs )

  if( m_guiUpdateInfo )
    m_guiUpdateInfo->fitting_starting();
}//void fittingIsStarting()

  
void ShieldingSourceChi2Fcn::fittingIsFinished()
{
  {//begin lock on m_zombieCheckTimerMutex
    std::lock_guard<std::mutex> scoped_lock( m_zombieCheckTimerMutex );
  
    if( m_zombieCheckTimer )
    {
      boost::system::error_code ec;
      m_zombieCheckTimer->cancel( ec );
      if( ec )
        cerr << "ShieldingSourceChi2Fcn::fittingIsFinished(): Got error cancelling m_zombieCheckTimer: "
             << ec.message() << endl;
      m_zombieCheckTimer.reset();
    }//if( m_zombieCheckTimer )
  }//end lock on m_zombieCheckTimerMutex
  
  m_isFitting = false;
}//void fittingIsFinished()
  

void ShieldingSourceChi2Fcn::setSelfAttMultiThread( const bool do_multithread )
{
  m_options.multithread_self_atten = do_multithread;
}
  
  
size_t ShieldingSourceChi2Fcn::setInitialSourceDefinitions(
                        const std::vector<ShieldingSourceFitCalc::SourceFitDef> &src_definitions,
                        const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                        ShieldingSourceFitCalc::FitParameters &inputPrams )
{
  assert( m_initialSrcDefinitions.empty() );
  if( !m_initialSrcDefinitions.empty() )
    throw runtime_error( "ShieldingSourceChi2Fcn::setInitialSourceDefinitions: already called." );
 
  const size_t niso = src_definitions.size();
  if( niso < 1 )
    throw runtime_error( "There are no isotopes being fit for" );
  
  
  set<const SandiaDecay::Nuclide *> unique_nucs;
  for( const auto &i : src_definitions )
  {
    if( !i.nuclide || i.nuclide->isStable() )
      throw runtime_error( "Invalid input nuclide set as source" );
    unique_nucs.insert( i.nuclide );
  }
  
  // We _could_ support having a nuclide as a point source + volumetric source, or
  //  even as a volumetric source in multiple shieldings, but we wont for now.
  if( unique_nucs.size() != src_definitions.size() )
    throw runtime_error( "Source nuclide specified more than once as source" );
  
  
  if( src_definitions.size() != numNuclides() )
    throw runtime_error( "In setting initial source definitions, there are not the same number"
                        " of source definitions (" + std::to_string(src_definitions.size())
                        + ") as nuclides (" + std::to_string(numNuclides())
                        + ") in peaks being used." );
  
  
  size_t num_fit_params = 0;
  
  
  for( size_t i = 0; i < src_definitions.size(); ++i )
  {
    const SandiaDecay::Nuclide * const nuclide = this->nuclide(i);
    assert( nuclide );
    if( !nuclide )
      throw std::logic_error( "Invalid nuclide in ShieldingSourceChi2Fcn" );
    
    const ShieldingSourceFitCalc::SourceFitDef *srcdef = nullptr;
    for( const auto &src : src_definitions )
    {
      if( src.nuclide == nuclide )
      {
        srcdef = &src;
        break;
      }
    }//for( const auto &src : src_definitions )
    
    if( !srcdef )
      throw runtime_error( "There was a peak with nuclide " + nuclide->symbol
                          + " but no SourceFitDef for this nuclide" );
    
    double activity = srcdef->activity;
    
    //We could do a lot better here by estimating the activity of the sources
    //  the first time they are fit for
    //XXX - should make better guesses for source activity the first time a fit
    //      is performed
    
    //    cerr << "Initial activity is " << m_sourceModel->activity( ison )/PhysicalUnits::curie
    //         << " which is a minuit value of " << activity << endl;
    //    activity = 10.0*PhysicalUnits::curie*(1.0E-6) / ShieldingSourceChi2Fcn::sm_activityUnits;
    
    assert( !srcdef->fitActivity
           || (srcdef->sourceType != ShieldingSourceFitCalc::ModelSourceType::Intrinsic) );
    
    bool fitAct = srcdef->fitActivity && (srcdef->sourceType != ShieldingSourceFitCalc::ModelSourceType::Intrinsic);
    const bool fitAge = srcdef->fitAge;
    const SandiaDecay::Nuclide *ageDefiningNuc = srcdef->ageDefiningNuc;
    const bool hasOwnAge = (!ageDefiningNuc || (ageDefiningNuc == nuclide));
    
    // `ShieldingSourceFitCalc::sanitize_age_fits(...)` (called by `create(...)`) should have already
    //  turned off age fits that can't work.
    if( fitAge && hasOwnAge && PeakDef::ageFitNotAllowed( nuclide ) )
      throw std::logic_error( "Attempting to fit age for nuclide " + nuclide->symbol
                              + ", whose spectrum does not change with age." );
    
    num_fit_params += fitAct + (fitAge && hasOwnAge);
    
    
    // For trace sources, we actually fit for the trace sources display activity (so total, OR per cm3 OR per m2
    //  OR per gram), so we need to grab these values.
    // TODO: right now when fitting from the GUI, `srcdef->activity` is set to the trace source type activity, but when fitting from file, it is in total activity - need to rectify this ambigutity, or over-specification that leads to inconsistencies
    if( srcdef->sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace )
    {
      // Go through shieldings and get display activity, so we can fit for that.
      int numShieldingsTraceSrcFor = 0;
      for( const ShieldingSourceFitCalc::ShieldingInfo &shield : shieldings )
      {
        const ShieldingSourceFitCalc::TraceSourceInfo *trace_info = nullptr;
        for( size_t i = 0; !trace_info && (i < shield.m_traceSources.size()); ++i )
          trace_info = (shield.m_traceSources[i].m_nuclide == srcdef->nuclide) ? &(shield.m_traceSources[i]) : nullptr;
        
        if( trace_info )
        {
          numShieldingsTraceSrcFor += 1;
          
          /*
           TODO: check consistency of total activity from the trace source to the activity
#if( PERFORM_DEVELOPER_CHECKS )
          double debugTotalActivity = 0.0;
          switch ( trace_info->m_type )
          {
            case TraceActivityType::TotalActivity:
              debugTotalActivity = trace_info->m_activity;
              break;
            case TraceActivityType::ActivityPerCm3:
              debugTotalActivity = trace_info->m_activity * total volume;
              break;
            case TraceActivityType::ExponentialDistribution:
              debugTotalActivity = trace_info->m_activity * total surface area;
              break;
            case TraceActivityType::ActivityPerGram:
              debugTotalActivity = trace_info->m_activity * total mass;
              break;
            case TraceActivityType::NumTraceActivityType:
              <#code#>
              break;
          }//switch ( trace_info->m_type )
          assert( fabs(debugTotalActivity - activity) < (1.0E-4*activity) );
#endif
           */
          
          activity = trace_info->m_activity;
          assert( fitAct == srcdef->fitActivity );
          assert( trace_info->m_fitActivity == srcdef->fitActivity );
          fitAct = trace_info->m_fitActivity;
        }//if( this shielding has the nuclide as a trace source )
      }//for( WWidget *w : m_shieldingSelects->children() )
      
      assert( numShieldingsTraceSrcFor == 1 );
      
      if( numShieldingsTraceSrcFor != 1 )
        throw runtime_error( "Unexpected inconsistent state setting initial source activities"
                            " - couldnt find unique shielding with trace source for " + nuclide->symbol );
    }//if( srcdef->sourceType == ShieldingSourceFitCalc::ModelSourceType::Trace )
    
    
    // Put activity into units of ShieldingSourceChi2Fcn
    activity /= ShieldingSourceChi2Fcn::sm_activityUnits;
    
    if( fitAct )
    {
      //We cant have both a specified lower and upper limit on activity, or
      //  such a large range will make Minuit2 choke and give a completely
      //  in-accurate answer (returns not even the best chi2 it found), if only
      //  one fit parameter.
      //      inputPrams.add( nuclide->symbol + "Strength", activity, activityStep, 0.0,
      //                     10000.0*PhysicalUnits::curie/ShieldingSourceChi2Fcn::sm_activityUnits );
      const string name = nuclide->symbol + "Strength";
      const double activityStep = (activity < 0.0001 ? 0.0001 : 0.1*activity);
      inputPrams.add( name, activity, activityStep );
      inputPrams.setLowerLimit( name, 0.0 );
    }else
    {
      inputPrams.add( nuclide->symbol + "Strength", activity );
    }
    
    
    if( fitAge && hasOwnAge )
    {
      //We could do a lot better on creating the age range - there must be some way to easily
      //  determine how old an isotope has to get before it essentially doesn't change any more
      //  (prompt HL, etc.).  I guess we could look at the peaks being used to fit for and age them
      //  until their ratios don't change within the available statistical precision.
      //  But for the moment, we'll do something much simpler and use the maximum of either the
      //  longest progenies half-life, or the sum half life of all progeny
      //  \TODO: improve this max decay time estimate; some possibilities are:
      //    - Could probably ignore the parents half-life, or only partially take into account
      //    - For common nuclides could define reasonable fixed values
      //    - Could look at gamma spectrum produced over time, and pick the time when the selected
      //      photopeak ratios change little enough as to not be statistically significant to the
      //      observed data (or even just hard-coded limits).
      auto maxNuclideDecayHL = []( const SandiaDecay::Nuclide * const nuc ) -> double {
        double maxhl = 0.0, sumhlfs = 0.0;
        
        for( auto n : nuc->descendants() )
        {
          if( !n->isStable() )
          {
            sumhlfs += n->halfLife;
            maxhl = std::max( maxhl, n->halfLife );
          }
        }//for( auto n : nuc->descendants() )
        
        //cout << "For nuc=" << nuc->symbol << " maxhl=" << PhysicalUnits::printToBestTimeUnits(maxhl)
        //     << ", sumhlfs=" << PhysicalUnits::printToBestTimeUnits(sumhlfs)
        //     << " - will set max age to " << PhysicalUnits::printToBestTimeUnits(std::max( 7*maxhl, 4*sumhlfs ))
        //     << endl;
        
        //return 100.0*nuc->halfLife;
        return std::max( 7*maxhl, 4*sumhlfs );
      };//maxNuclideDecayHL
      
      // Use the largest maximum age of the nuclides sharing this age (this nuclide defines it for them)
      double maxAge = maxNuclideDecayHL( nuclide );
      for( const ShieldingSourceFitCalc::SourceFitDef &other : src_definitions )
      {
        if( other.nuclide && (other.ageDefiningNuc == nuclide) )
          maxAge = std::max( maxAge, maxNuclideDecayHL( other.nuclide ) );
      }
      assert( maxAge > 0.0 );
      
      double age = srcdef->age;
      double ageStep = 0.25 * nuclide->halfLife;
      
      // Limit the maximum age to be the larger of ten times the current age, or 200 years.  This
      //  is both to be reasonable in terms of answers we get, and because for really long-lived
      //  isotopes, we could have a max age at this point so large it will cause Minuit to give
      //  NaNs for age, even on first iteration.
      maxAge = std::min( maxAge, std::max(10.0*age, 200.0*PhysicalUnits::year) );
      
      // If the age is currently over 10000 years, it is just really getting unreasonable, so
      //  larger than Minuit can handle, so will impose a tougher 100k year limit, but let grow past
      //  this, but require the user to hit "fit" over and over again.
      if( maxAge > 10000.0*PhysicalUnits::year )
        maxAge = std::max(2.0*age, 10000.0*PhysicalUnits::year);
      
      // But no matter what we'll limit to the age of earth, which at least for a few select
      //  examples tried, Minuit was okay with (it wasnt okay with like 1.2E20 years that some of
      //  the uraniums would give)
      age = std::min( age, 4.543e+9 * PhysicalUnits::year );
      maxAge = std::min( maxAge, 4.543e+9 * PhysicalUnits::year );
      
      // Past where the peaks used stop distinguishing ages, the chi2 is flat in age; limit the
      //  search to a bit past that, but always keep the starting age inside the bound.
      {
        vector<const PeakDef *> peak_ptrs;
        for( const PeakDef &peak : m_peaks )
          peak_ptrs.push_back( &peak );

        AgeFitInfo info;
        info.constraint = make_shared<const AgeSensitivity::AgeConstraint>(
                              ShieldingSourceFitCalc::shared_age_constraint( nuclide, src_definitions,
                                                peak_ptrs, m_options.photopeak_cluster_sigma, maxAge ) );
        if( info.constraint->effective_max_age )
        {
          const double data_max_age = std::max( ns_effective_max_age_bound_factor * (*info.constraint->effective_max_age),
                                                1.1*age );
          if( data_max_age < maxAge )
          {
            maxAge = data_max_age;
            info.max_age_from_data = true;
          }
        }//if( effective_max_age )
        info.max_age = maxAge;
        m_ageFitInfo[nuclide] = info;
      }

      ageStep = std::min( ageStep, 0.1*maxAge );
      if( age > 0 )
        ageStep = std::min( 0.1*age, ageStep );
      
      //cout << "For nuclide " << nuclide->symbol << " adding age=" << age << ", with step " << ageStep << " and max age " << maxAge << endl;
      
      inputPrams.add( nuclide->symbol + "Age", age, ageStep, 0, maxAge  );
    }else if( hasOwnAge )
    {
      const double age = srcdef->age;
      //cout << nuclide->symbol << " has own non-fitting age going in as param " << inputPrams.parameters().size() << endl;
      inputPrams.add( nuclide->symbol + "Age", age );
    }else  //see if defining nuclide age is fixed, if so use it, else put in negative integer of index of age...
    {
      assert( ageDefiningNuc );
      
      // Previous to 20210825, we were doing the next commented-out line, which is not correct; we
      //  want the relative nuclide index to be for the order nuclides are added into 'inputPrams',
      //  which may be different m_sourceModel->m_nuclides.
      //const int age_defining_index = m_sourceModel->nuclideIndex( ageDefiningNuc );
      
      int age_defining_index = -1;
      for( size_t ansnucn = 0; ansnucn < this->numNuclides(); ++ansnucn )
      {
        const SandiaDecay::Nuclide *answnuclide = this->nuclide( static_cast<int>(ansnucn) );
        if( answnuclide == ageDefiningNuc )
        {
          age_defining_index = static_cast<int>(ansnucn);
          break;
        }
      }//for( size_t ansnucn = 0; ansnucn < answer->numNuclides(); ++ansnucn )
      
      //assert( age_defining_index >= 0 );
      if( age_defining_index < 0 )  //shouldnt ever happen, but JIC
        throw runtime_error( "Error finding age defining nuclide for " + nuclide->symbol
                            + " (should have been " + ageDefiningNuc->symbol + ")" );
      
      const double ageIndexVal = -1.0*(age_defining_index + 1);
      //cout << nuclide->symbol << ": ageIndexVal=" << ageIndexVal
      //<< " going in as param " << inputPrams.parameters().size() << endl;
      inputPrams.add( nuclide->symbol + "Age", ageIndexVal );
    }
  }//for( size_t src_index = 0; src_index < src_definitions.size(); ++src_index )
  
  m_initialSrcDefinitions = src_definitions;
  
  return num_fit_params;
}//size_t setInitialSourceDefinitions(...)
  
  
const std::vector<ShieldingSourceFitCalc::SourceFitDef> &ShieldingSourceChi2Fcn::initialSourceDefinitions() const
{
  return m_initialSrcDefinitions;
}
  
  
const SandiaDecay::Nuclide *ShieldingSourceChi2Fcn::nuclide( const size_t nuc_index ) const
{
  if( nuc_index >= m_nuclides.size() )
    throw std::runtime_error( "ShieldingSourceChi2Fcn::nuclide(int): invalid index" );
  return m_nuclides[nuc_index];
}//const Nuclide *nuclide( const int nucN ) const


double ShieldingSourceChi2Fcn::oneSigmaChi2Increase() const
{
  return 1.0;
}//double oneSigmaChi2Increase();

  
bool ShieldingSourceChi2Fcn::isVariableMassFraction( const size_t material_index,
                                        const SandiaDecay::Nuclide *nuc ) const 
{
  if( material_index >= m_initial_shieldings.size() )
    throw std::logic_error( "ShieldingSourceChi2Fcn::isVariableMassFraction: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
  
  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  
  if( !nuc )
    return false;
  
  const SandiaDecay::Element * const el = db->element( nuc->atomicNumber );
  const auto pos = shield.m_nuclideFractions_.find( el );
  if( pos == end(shield.m_nuclideFractions_) )
    return false;
  
  const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &fracs = pos->second;
  for( const auto &n : fracs )
  {
    if( std::get<0>(n) == nuc )
      return std::get<2>(n);
  }
  
  return false;
}//isVariableMassFraction(...)
  
  
bool ShieldingSourceChi2Fcn::isVariableOtherMassFraction( const size_t material_index,
                               const SandiaDecay::Element *el ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw std::logic_error( "ShieldingSourceChi2Fcn::isVariableOtherMassFraction: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
  
  const auto pos = shield.m_nuclideFractions_.find( el );
  if( pos == end(shield.m_nuclideFractions_) )
    return false;
  
  const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &fracs = pos->second;
  for( const auto &n : fracs )
  {
    if( !std::get<0>(n) ) //Look for nullptr nuclide, and return its value
      return std::get<2>(n);
  }
  
  return false;
}//isVariableOtherMassFraction(...)
  
  
bool ShieldingSourceChi2Fcn::hasVariableMassFraction( const size_t material_index ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw std::logic_error( "ShieldingSourceChi2Fcn::hasVariableMassFraction: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
  
  for( const auto &el_nucs : shield.m_nuclideFractions_ )
  {
    for( const auto &nucs : el_nucs.second )
    {
      assert( el_nucs.first );
      assert( !get<0>(nucs) || (get<0>(nucs)->atomicNumber == el_nucs.first->atomicNumber) );
      if( get<2>(nucs) )
        return true;
    }//for( const auto &nucs : el_nucs.second )
  }//for( const auto &el_nucs : shield.m_nuclideFractions_ )

  return false;
}//bool hasVariableMassFraction( const Material *material ) const

  
vector<shared_ptr<const Material>> ShieldingSourceChi2Fcn::materialsFittingMassFracsFor() const
{
  vector<shared_ptr<const Material>> answer;

  for( const ShieldingSourceFitCalc::ShieldingInfo &ms : m_initial_shieldings )
  {
    bool isFittingAny = false;
    for( const auto &el_nucs : ms.m_nuclideFractions_ )
    {
      for( const auto &nuc_info : el_nucs.second )
        isFittingAny |= get<2>(nuc_info);
    }

    if( isFittingAny )
      answer.push_back( ms.m_material );
  }//for( ShieldLayerInfo &ms : m_initial_shieldings )

  return answer;
}//vector<shared_ptr<const Material>> materialsFittingMassFracsFor() const
  

vector<const SandiaDecay::Nuclide *> ShieldingSourceChi2Fcn::selfAttenuatingNuclides( const size_t material_index ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor: invalid material index" );

  const ShieldingSourceFitCalc::ShieldingInfo &ms = m_initial_shieldings[material_index];
  
  if( !ms.m_material ) // JIC
    throw logic_error( "ShieldingSourceChi2Fcn::selfAttenuatingNuclides():"
                        " material index points to generic shielding" );
  
  vector<const SandiaDecay::Nuclide *> answer;
  for( const auto &el_nucs : ms.m_nuclideFractions_ )
  {
    for( const auto &nuc_info : el_nucs.second )
    {
      const SandiaDecay::Nuclide * const nuc = get<0>(nuc_info);
      if( nuc ) //"other" fraction of element is nullptr
        answer.push_back( nuc );
    }//for( const auto &nuc_info : el_nucs.second )
  }//for( const auto &el_nucs : ms.m_nuclideFractions_ )
  
  return answer;
}//vector<const SandiaDecay::Nuclide *> selfAttenuatingNuclides( const size_t material_index ) const
  
  
vector<const SandiaDecay::Nuclide *> ShieldingSourceChi2Fcn::traceNuclidesForMaterial( const size_t material_index ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor: invalid material index" );

  const ShieldingSourceFitCalc::ShieldingInfo &ms = m_initial_shieldings[material_index];
  
  if( !ms.m_material ) // JIC
    throw logic_error( "ShieldingSourceChi2Fcn::traceNuclidesForMaterial():"
                        " material index points to generic shielding" );
  
  vector<const SandiaDecay::Nuclide *> answer;
  for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : ms.m_traceSources )
  {
    assert( trace.m_nuclide );
    if( trace.m_nuclide )
      answer.push_back( trace.m_nuclide );
  }
  
  return answer;
}//std::vector<const SandiaDecay::Nuclide *> ShieldingSourceChi2Fcn::traceNuclidesForMaterial( const size_t material_index ) const


std::map<const SandiaDecay::Element *,std::vector<const SandiaDecay::Nuclide *>>
        ShieldingSourceChi2Fcn::nuclideFittingMassFracFor( const size_t material_index ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &ms = m_initial_shieldings[material_index];
  
  if( !ms.m_material ) // JIC
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor():"
                        " material index points to generic shielding" );

  const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
  assert( db );
  
  map<const SandiaDecay::Element *,vector<const SandiaDecay::Nuclide *>> answer;
  for( const auto &el_nucs : ms.m_nuclideFractions_ )
  {
    for( const auto &nuc_info : el_nucs.second )
    {
      const SandiaDecay::Nuclide * const nuc = get<0>(nuc_info);
      const bool fit = get<2>(nuc_info);
      
      if( nuc && fit ) //"other" fraction of element is nullptr
        answer[el_nucs.first].push_back( nuc );
    }//for( const auto &nuc_info : el_nucs.second )
  }//for( const auto &el_nucs : ms.m_nuclideFractions_ )
  
  return answer;
}//nuclideFittingMassFracFor(...)

  
vector<const SandiaDecay::Element *> ShieldingSourceChi2Fcn::elementsFittingOtherFracFor(
                                                              const size_t material_index ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &ms = m_initial_shieldings[material_index];
  
  if( !ms.m_material ) // JIC
    throw logic_error( "ShieldingSourceChi2Fcn::nuclideFittingMassFracFor():"
                        " material index points to generic shielding" );

  vector<const SandiaDecay::Element *> answer;
  for( const auto &el_nucs : ms.m_nuclideFractions_ )
  {
    const SandiaDecay::Element * const el = el_nucs.first;
    assert( el );
    
    for( const auto &nuc_info : el_nucs.second )
    {
      const SandiaDecay::Nuclide * const nuc = get<0>(nuc_info);
      const bool fit = get<2>(nuc_info);
      
      if( el && !nuc && fit ) //"other" fraction of element is nullptr
      {
        assert( std::count(begin(answer), end(answer), el) == 0 );
        answer.push_back( el );
#ifdef NDEBUG
        break; //on debug builds we'll keep looping to make sure only one entry with nullptr for nuclide
#endif
      }
    }//for( const auto &nuc_info : el_nucs.second )
  }//for( const auto &el_nucs : ms.m_nuclideFractions_ )
  
  return answer;
}//elementsFittingOtherFracFor(...)
  
  
map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,double,bool>>> 
                  ShieldingSourceChi2Fcn::selfAttenSrcInfo( const size_t material_index,
                                                          const vector<double> &pars,
                                                          const vector<double> &error ) const
{
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::selfAttenSrcInfo: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &ms = m_initial_shieldings[material_index];
  
  map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,double,bool>>> answer;
  
  assert( ms.m_material );
  if( !ms.m_material )
    return answer;
  
  for( const auto &el_nucs : ms.m_nuclideFractions_ )
  {
    const SandiaDecay::Element * const el = el_nucs.first;
    assert( el );
    
    for( const auto &nuc_inf : el_nucs.second )
    {
      const SandiaDecay::Nuclide * const nuc = get<0>(nuc_inf);
      double frac = get<1>(nuc_inf), uncert = 0.0;
      const bool fit_frac = get<2>(nuc_inf);
      if( fit_frac )
        massFractionOfElement( frac, uncert, material_index, nuc, el, pars, error );
      answer[el].emplace_back( nuc, frac, uncert, fit_frac );
    }//for( const auto &nuc_inf : el_nucs.second )
  }//for( const auto &el_nucs : ms.m_nuclideFractions_ )
  
  return answer;
}//selfAttenSrcInfo(...)
  
  
double ShieldingSourceChi2Fcn::massFractionOfElement( const size_t material_index,
                      const SandiaDecay::Nuclide *nuc,
                      const std::vector<double> &pars ) const
{
  assert( nuc );
  if( !nuc )
    throw runtime_error( "ShieldingSourceChi2Fcn::massFraction(): nullptr nuc" );
  double massfrac = 0.0, uncert = 0.0;
  massFractionOfElement( massfrac, uncert, material_index, nuc, nullptr, pars, vector<double>() );
  return massfrac;
}
  
  
void ShieldingSourceChi2Fcn::massFractionOfElement( double &massFrac, double &uncert,
                                          const size_t material_index, 
                                          const SandiaDecay::Nuclide *nuc,
                                          const SandiaDecay::Element *el,
                                          const vector<double> &pars,
                                          const vector<double> &errors ) const
{
  massFrac = uncert = 0.0;
  
  if( material_index >= m_initial_shieldings.size() )
    throw logic_error( "ShieldingSourceChi2Fcn::massFraction: invalid material index" );
  
  const ShieldingSourceFitCalc::ShieldingInfo &shielding = m_initial_shieldings[material_index];
  
  assert( nuc || el );
  assert( !nuc || !el || (nuc->atomicNumber == el->atomicNumber) );
  
  if( !shielding.m_material || (!el && !nuc) )
    throw runtime_error( "ShieldingSourceChi2Fcn::massFraction(): invalid input" );
  
  if( nuc && el && (nuc->atomicNumber != el->atomicNumber) )
    throw runtime_error( "ShieldingSourceChi2Fcn::massFraction(): invalid element for nuclide" );
  
  //We may not be fitting for this mass fraction; lets check this, and if we arent, return its
  //  initial mass fraction
  const short int atomic_num = nuc ? nuc->atomicNumber : el->atomicNumber;
  for( const auto &el_nucs : shielding.m_nuclideFractions_ )
  {
    const auto * const this_el = el_nucs.first;
    assert( this_el );
    if( !this_el || (this_el->atomicNumber != atomic_num) )
      continue;
    
    for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_nucs.second )
    {
      const SandiaDecay::Nuclide * const this_nuc = get<0>(nuc_info);
      if( this_nuc == nuc )
      {
        const bool fit_frac = get<2>(nuc_info);
        if( !fit_frac )
        {
          uncert = 0.0;
          massFrac = get<1>(nuc_info);
          return;
        }//
        
        break; // We found the nuclide, no need to continue
      }//if( we found the nuclide of interest )
    }//for( loop over nuclide information for this Element )
  }//for( loop over to check if we are actually fitting this mass fraction )
  
  
  // We need to know how many mass fraction parameters there are for shieldings before the
  //  shielding we are interested in and how many parameters in the shielding of interest
  //  come before the element of the nuclide we care about, in the shielding we care about.
  size_t num_pre_el_coefs = 0;
  
  //Get how many mass fraction coefficients are for materials that come before this one
  for( size_t pre_mat_index = 0; pre_mat_index < material_index; ++pre_mat_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &pre_shield = m_initial_shieldings[pre_mat_index];
    assert( !!pre_shield.m_material || pre_shield.m_nuclideFractions_.empty() );
    if( !pre_shield.m_material ) //skip if generic material
      continue;
    
    for( const auto &el_nucs : pre_shield.m_nuclideFractions_ )
    {
      size_t num_fit_this_el = 0;
      for( const auto &nuc : el_nucs.second )
        num_fit_this_el += get<2>(nuc);
      
      assert( num_fit_this_el != 1 );
      if( num_fit_this_el > 1 )
        num_pre_el_coefs += (num_fit_this_el - 1);
    }//for( loop over nuclide fractions )
  }//for( loop over materials before current one to count number mass fraction parameters )
  
  
  const map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,bool>>>
  &self_atten_nucs = shielding.m_nuclideFractions_;
  
  const tuple<const SandiaDecay::Nuclide *,double,bool> *initial_nuc_info = nullptr;
  const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> *initial_el_info = nullptr;
  
  // We also need to know what index the nuclide of interest is in, in its element.
  size_t nuc_index_in_el = 0, num_variable_nucs_in_el = 0;
  
  for( const auto &el_nucs : self_atten_nucs )
  {
    const SandiaDecay::Element * const this_el = el_nucs.first;
    assert( this_el );
    if( !this_el )
      throw std::logic_error( "massFraction: nullptr element" );
    
    if( (nuc && (this_el->atomicNumber == nuc->atomicNumber)) 
       || (el && (el->atomicNumber == this_el->atomicNumber)) )
    {
      assert( !el || (el == this_el) );
      if( !el )
        el = this_el;
      initial_el_info = &el_nucs.second;
    }else
    {
      size_t num_fit_fracs = 0;
      for( const auto &nuc_info : el_nucs.second )
        num_fit_fracs += get<2>(nuc_info);
      
      assert( num_fit_fracs != 1 );
      
      if( num_fit_fracs > 0 )
        num_pre_el_coefs += (num_fit_fracs - 1);
      
      continue;
    }//if( this is the correct
    
    for( const auto &nuc_info : el_nucs.second )
    {
      num_variable_nucs_in_el += get<2>(nuc_info);
      
      if( !initial_nuc_info )
      {
        if( get<0>(nuc_info) == nuc )
          initial_nuc_info = &nuc_info;
        else
          nuc_index_in_el += get<2>(nuc_info);
      }//if( !initial_nuc_info )
    }//for( const auto &nuc_info : el_nucs.second )
    
    assert( el );
    assert( nuc_index_in_el < el_nucs.second.size() );
    assert( !nuc || (this_el->atomicNumber == nuc->atomicNumber) );
      
    if( (nuc && (this_el->atomicNumber == nuc->atomicNumber))
       || (el && (this_el->atomicNumber == el->atomicNumber)) )
    {
      assert( initial_el_info );
      assert( !nuc || initial_nuc_info );
      
      break;
    }
  }//for( const auto &el_nucs : self_atten_nucs )
  
  assert( initial_el_info );
  assert( initial_nuc_info || !nuc );
  
  if( !initial_el_info )
    throw logic_error( "Failed to find element in shielding???" );
  
  assert( num_variable_nucs_in_el > 1 );
  if( num_variable_nucs_in_el <= 1 )
    throw logic_error( "Found invalid number of variable nucs for an element" );
  
  // If we want the other non-source fraction for this element, it _may_ not be explicitly
  //  included in the material, in that case we know we arent fitting for it, so we'll just
  //  return 1.0 minus all the other source components.
  if( !nuc && !initial_nuc_info )
  {
    uncert = 0.0;
    double other_frac = 0.0;
    for( const auto &nuc_info : *initial_el_info )
    {
      assert( get<0>(nuc_info) );
      if( get<0>(nuc_info) )
        other_frac += get<1>(nuc_info);
    }
      
    massFrac = std::max( 1.0 - other_frac, 0.0 );
    return;
  }//if( we wanted other nuc info, but that wasnt explicitly included )
  
  if( !initial_nuc_info || !initial_el_info )
    throw runtime_error( "ShieldingSourceChi2Fcn::massFraction(): "
                         + nuc->symbol + " was not a self-attenuating nuclide in "
                         + shielding.m_material->name );
  
  // If we arent fitting mass-fraction, we can return here.
  if( !get<2>(*initial_nuc_info) )
  {
    massFrac = get<1>(*initial_nuc_info);
    uncert = 0.0;
    return;
  }//if( we are not fitting this mass fraction )
  
  double totalfrac = 0.0;//The total mass fraction of elements being fit, for this nuclide
  for( const tuple<const SandiaDecay::Nuclide *,double,bool> &i : *initial_el_info )
  {
    const double frac = get<1>(i);
    const bool fit = get<2>(i);
    if( fit )
      totalfrac += frac;
  }//for( loop over nuclides of this element )

  
  size_t matmassfracstart = 0;
  matmassfracstart += 2 * m_nuclides.size();
  matmassfracstart += 3 * m_initial_shieldings.size();
  matmassfracstart += num_pre_el_coefs;
  
  
  const size_t numfraccoefs = num_variable_nucs_in_el - 1;
  const size_t thismatmassfrac = matmassfracstart + nuc_index_in_el;
  
  double frac = 1.0;
  for( size_t index = matmassfracstart; index < thismatmassfrac; ++index )
    frac *= (1.0 - pars.at(index));
  double prefrac = frac;
  
  if( nuc_index_in_el != numfraccoefs )
    frac *= pars.at(thismatmassfrac);
  
  massFrac = totalfrac * frac;
  
  if( IsNan(massFrac) || IsInf(massFrac) )
  {
    cerr << "Got invalid mass frac:" << endl;
    cerr << "\ttotalfrac=" << totalfrac << endl;
    cerr << "\tprefrac=" << prefrac << endl;
    if( nuc_index_in_el != numfraccoefs )
      cerr << "\tpars.at(thismatmassfrac)=" << pars.at(thismatmassfrac) << endl;
//    cerr << "\tPars: ";
//    for( size_t index = matmassfracstart; index < thismatmassfrac; ++index )
//      cerr << "{" << index << "," << pars.at(index) << "},";
//    cerr << endl;
    throw runtime_error( "ShieldingSourceChi2Fcn::massFraction(...): invalid parameters" );
  }
  
  if( !errors.empty() )
  {
    if( errors.size() != pars.size() )
      throw runtime_error( "ShieldingSourceChi2Fcn::massFraction():"
                           " invalid error parameter vector size" );
    double fracuncert = 0.0;
    if( nuc_index_in_el != numfraccoefs )
      fracuncert = errors.at(thismatmassfrac) / pars.at(thismatmassfrac);
    else
      fracuncert = errors.at(thismatmassfrac-1) / pars.at(thismatmassfrac-1);
    uncert = fracuncert * massFrac;
  }//if( !errors.empty() )
}//double massFraction(...) const

  
double ShieldingSourceChi2Fcn::massFractionOfElementUncertainty( const size_t material_index,
                            const SandiaDecay::Nuclide *nuc,
                            const std::vector<double> &pars,
                            const std::vector<double> &error ) const
{
  const SandiaDecay::Element * const el = nullptr; //`massFraction(...)` should pick this up
  double massfrac = 0.0, uncert = 0.0;
  massFractionOfElement( massfrac, uncert, material_index, nuc, el, pars, error );
  return uncert;
}//massFractionUncert(...)


double ShieldingSourceChi2Fcn::elementFractionOfShielding( const size_t material_index,
                                                           const SandiaDecay::Nuclide *nuc ) const
{
  const shared_ptr<const Material> &mat = m_initial_shieldings.at(material_index).m_material;
  assert( mat && nuc );
  if( !mat || !nuc )
    throw runtime_error( "ShieldingSourceChi2Fcn::elementFractionOfShielding: invalid input" );
  
  for( const auto &el_nucs : m_initial_shieldings[material_index].m_nuclideFractions_ )
  {
    if( el_nucs.first && (el_nucs.first->atomicNumber == nuc->atomicNumber) )
      return mat->massFractionOfElementInMaterial( el_nucs.first );
  }
  
  throw runtime_error( "ShieldingSourceChi2Fcn::elementFractionOfShielding: " + nuc->symbol
                       + " is not a self-attenuating source of " + mat->name );
}//double elementFractionOfShielding(...)
  

size_t ShieldingSourceChi2Fcn::numExpectedFitParameters() const
{
  size_t npar = 2 * m_nuclides.size();
  
  npar += 3 * m_initial_shieldings.size();
  
  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    for( const auto &el_nucs : info.m_nuclideFractions_ )
    {
      size_t num_nucs_this_el = 0;
      for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_nucs.second )
        num_nucs_this_el += get<2>(nuc_info);
      
      assert( num_nucs_this_el != 1 );
      
      if( num_nucs_this_el > 1 )
        npar += (num_nucs_this_el - 1);
    }//for( const auto &el_nucs : info.m_nuclideFractions_ )
  }//for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )

  // The random-summing resolving time is always last
  if( m_randomSum )
    npar += 1;
  
  return npar;
}//int numExpectedFitParameters() const


bool ShieldingSourceChi2Fcn::isVolumetricSource( const SandiaDecay::Nuclide *nuc ) const
{
  return isSelfAttenSource(nuc) || isTraceSource(nuc);
}


bool ShieldingSourceChi2Fcn::isSelfAttenSource( const SandiaDecay::Nuclide *nuclide ) const
{
  if( !nuclide )
    return false;

  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    for( const auto &el_nucs : info.m_nuclideFractions_ )
    {
      const SandiaDecay::Element * const el = el_nucs.first;
      assert( el );
      if( !el || (el->atomicNumber != nuclide->atomicNumber) )
        continue;
      
      for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_nucs.second )
      {
        const SandiaDecay::Nuclide * const nuc = get<0>(nuc_info);
        if( nuc == nuclide )
          return true;
      }//for( loop over self-atten nucs in this element )
    }//for( loop over self-atten elements )
  }//for( loop over shieldings )
  
  return false;
}//bool isSelfAttenSource(...) const;


bool ShieldingSourceChi2Fcn::isTraceSource( const SandiaDecay::Nuclide *nuclide ) const
{
  if( !nuclide )
    return false;
  
  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : info.m_traceSources )
    {
      if( trace.m_nuclide == nuclide )
        return true;
    }//for( loop over trace sources )
  }//for( loop over shieldings )
   
  return false;
}//bool isTraceSource(...) const;


TraceActivityType ShieldingSourceChi2Fcn::traceSourceActivityType(
                                                          const SandiaDecay::Nuclide *nuc ) const
{
  if( !nuc )
    throw runtime_error( "ShieldingSourceChi2Fcn::traceSourceActivityType: null nuclide" );
  
  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : info.m_traceSources )
    {
      if( trace.m_nuclide == nuc )
        return trace.m_type;
    }//for( loop over trace sources )
  }//for( loop over shieldings )
  
  throw runtime_error( "ShieldingSourceChi2Fcn::traceSourceActivityType: " + nuc->symbol
                       + " not a trace source" );
  
  return TraceActivityType::NumTraceActivityType;
}//traceSourceActivityType(...)


double ShieldingSourceChi2Fcn::relaxationLength( const SandiaDecay::Nuclide *nuc ) const
{
  if( !nuc )
    throw runtime_error( "ShieldingSourceChi2Fcn::traceSourceActivityType: null nuclide" );
  
  for( const ShieldingSourceFitCalc::ShieldingInfo &info : m_initial_shieldings )
  {
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : info.m_traceSources )
    {
      if( trace.m_nuclide == nuc )
      {
        if( trace.m_type != TraceActivityType::ExponentialDistribution )
          throw runtime_error( "ShieldingSourceChi2Fcn::relaxationLength: " + nuc->symbol
                               + " is not an exponential distribution trace source." );
        return trace.m_relaxationDistance;
      }
    }//for( loop over trace sources )
  }//for( loop over shieldings )
  
  throw runtime_error( "ShieldingSourceChi2Fcn::relaxationLength: " + nuc->symbol
                      + " not a trace source" );
  
  return -1.0;
}//double relaxationLength( const SandiaDecay::Nuclide *nuc ) const;


double ShieldingSourceChi2Fcn::volumeOfMaterial( const size_t matn, const vector<double> &params ) const
{
  if( matn >= m_initial_shieldings.size() )
    throw runtime_error( "volumeOfMaterial: invalid material index" );
  
  if( !m_initial_shieldings[matn].m_material )
    throw runtime_error( "volumeOfMaterial: cant be called for generic material" );
  
  double inner_dim_1 = 0.0, inner_dim_2 = 0.0, inner_dim_3 = 0.0;
  double outer_dim_1 = 0.0, outer_dim_2 = 0.0, outer_dim_3 = 0.0;
  
  for( int index = 0; index <= matn; ++index )
  {
    if( !m_initial_shieldings[index].m_material )  //if a generic shielding
      continue;
    
    inner_dim_1 = outer_dim_1;
    inner_dim_2 = outer_dim_2;
    inner_dim_3 = outer_dim_3;
    
    switch( m_geometry )
    {
      case GeometryType::Spherical:
        outer_dim_1 += sphericalThickness( index, params );
        break;
        
      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        outer_dim_1 += cylindricalRadiusThickness( index, params );
        outer_dim_2 += cylindricalLengthThickness( index, params );
        break;
        
      case GeometryType::Rectangular:
        outer_dim_1 += rectangularWidthThickness( index, params );
        outer_dim_2 += rectangularHeightThickness( index, params );
        outer_dim_3 += rectangularDepthThickness( index, params );
        break;
        
      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( m_geometry )
  }//for( int index = 0; index < matn; ++index )
  
  switch( m_geometry )
  {
    case GeometryType::Spherical:
    {
      return (4.0/3.0)*PhysicalUnits::pi*( pow(outer_dim_1,3.0) - pow(inner_dim_1,3.0));
    }
      
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      const double inner_vol = PhysicalUnits::pi * inner_dim_1 * inner_dim_1 * 2.0 * inner_dim_2;
      const double outer_vol = PhysicalUnits::pi * outer_dim_1 * outer_dim_1 * 2.0 * outer_dim_2;
      
      return outer_vol - inner_vol;
    }
      
    case GeometryType::Rectangular:
    {
      const double inner_vol = 8.0 * inner_dim_1 * inner_dim_2 * inner_dim_3;
      const double outer_vol = 8.0 * outer_dim_1 * outer_dim_2 * outer_dim_3;
      
      return outer_vol - inner_vol;
    }
      
    case GeometryType::NumGeometryType:
      assert( 0 );
      break;
  }//switch( m_geometry )
  
  assert( 0 );
  return 0.0;
}//double volumeOfMaterial(...)


double ShieldingSourceChi2Fcn::volumeUncertaintyOfMaterial( const int matn,
                                  const vector<double> &params, const vector<double> &errors ) const
{
  // We will take into account the uncertainties of the inner layers to our current shell, the
  //  uncertainty of the thickness, and the uncertainty of the mass fractions.
  if( (matn < 0) || (matn >= m_initial_shieldings.size()) )
    throw runtime_error( "volumeUncertaintyOfMaterial: invalid material index" );
  
  if( !m_initial_shieldings[matn].m_material )
    throw runtime_error( "volumeUncertaintyOfMaterial: cant be called for generic material" );
  
  // TODO: clean this up to be a little neater/shorter, after testing
  double dim_1 = 0.0, dim_2 = 0.0, dim_3 = 0.0;
  double dim_1_uncert_sq = 0.0, dim_2_uncert_sq = 0.0, dim_3_uncert_sq = 0.0;
  
  for( int mat_index = 0; mat_index <= matn; ++mat_index )
  {
    if( !m_initial_shieldings[mat_index].m_material )  //if a generic shielding
      continue;
    
    switch( m_geometry )
    {
      case GeometryType::Spherical:
      {
        const double thick = sphericalThickness( mat_index, params );
        const double thickUncert = sphericalThickness( mat_index, errors );
        
        if( mat_index == matn )
        {
          const double outerRad = dim_1 + thick;
          
          const double volumeUncertDueToInnerRad = 4.0 * PhysicalUnits::pi * pow(dim_1,2.0) * sqrt(dim_1_uncert_sq);
          // We take the uncertainty in volume due to the thickness uncertainty to be independent of
          //  the inner-radius uncertainty - which is approximately, probably, about right to kinda
          //  fairly cover all the uncertainties - maybe
          const double volumeUncertDueToThickness = 4.0 * PhysicalUnits::pi * pow(outerRad,2.0) * thickUncert;
          
          // Take the volume uncert to be the sqrt of sum of inner and outer volumes
          const double volUncertSquared = pow(volumeUncertDueToInnerRad,2.0) + pow(volumeUncertDueToThickness,2.0);
          
          return sqrt( volUncertSquared );
        }//if( mat_index == matn )
        
        // For the layer of shielding we are concerned with, we will assume the uncertainty on the
        //  inner radius is the squared sum of all inner layer uncertainties - this is actually a bit
        //  over the top - these thickness uncertainties are likely very correlated - so much so we
        //  could probably use just the thickness uncertainty on just the previous layer, but we'll be
        //  conservative, or something.
        dim_1_uncert_sq += thickUncert*thickUncert;
        dim_1 += thick;
        
        break;
      }//case GeometryType::Spherical:
        
      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
      {
        const double dr = cylindricalRadiusThickness( mat_index, params );
        const double dr_uncert = cylindricalRadiusThickness( mat_index, errors );
        
        const double dz = cylindricalLengthThickness( mat_index, params );
        const double dz_uncert = cylindricalLengthThickness( mat_index, errors );
        
        if( mat_index == matn )
        {
          const double outerRad = dim_1 + dr;
          const double outerZ = dim_2 + dz;
          
          const double volUncertInnerRad = 2.0 * PhysicalUnits::pi * dim_1 * 2.0 * dim_2 * sqrt(dim_1_uncert_sq);
          const double volUncertOuterRad = 2.0 * PhysicalUnits::pi * outerRad *  2.0 * outerZ * dr_uncert;
          
          const double volUncertInnerZ = PhysicalUnits::pi * dim_1 * dim_1 * 2.0 * sqrt(dim_2_uncert_sq);
          const double volUncertOuterZ = PhysicalUnits::pi * dim_1 * dim_1 * 2.0 * dz_uncert;
        
          const double volUncertSquared = pow(volUncertInnerRad,2.0) + pow(volUncertOuterRad,2.0)
                                          + pow(volUncertInnerZ,2.0) + pow(volUncertOuterZ,2.0);
          
          return sqrt( volUncertSquared );
        }//if( mat_index == matn )
        
        dim_1_uncert_sq += dr_uncert * dr_uncert;
        dim_2_uncert_sq += dz_uncert * dz_uncert;
        
        dim_1 += dr;
        dim_2 += dz;
        
        break;
      }//case GeometryType::CylinderEndOn or CylinderSideOn
        
      case GeometryType::Rectangular:
      {
        const double dw = rectangularWidthThickness( mat_index, params );
        const double dw_uncert = 2.0 * rectangularWidthThickness( mat_index, errors );
        
        const double dh = rectangularHeightThickness( mat_index, params );
        const double dh_uncert = 2.0 * rectangularHeightThickness( mat_index, errors );
        
        const double dd = rectangularDepthThickness( mat_index, params );
        const double dd_uncert = 2.0 * rectangularDepthThickness( mat_index, errors );
        
        if( mat_index == matn )
        {
          const double inner_w = 2.0 * dim_1;
          const double inner_h = 2.0 * dim_2;
          const double inner_d = 2.0 * dim_3;
          
          const double outer_w = 2.0 * (dim_1 + dw);
          const double outer_h = 2.0 * (dim_2 + dh);
          const double outer_d = 2.0 * (dim_3 + dd);
          
          
          const double vol_uncert_inner_1 = inner_h * inner_d * sqrt(dim_1_uncert_sq);
          const double vol_uncert_inner_2 = inner_w * inner_d * sqrt(dim_2_uncert_sq);
          const double vol_uncert_inner_3 = inner_w * inner_h * sqrt(dim_3_uncert_sq);
          
          const double vol_uncert_outer_1 = outer_h * outer_d * dw_uncert;
          const double vol_uncert_outer_2 = outer_w * outer_d * dh_uncert;
          const double vol_uncert_outer_3 = outer_w * outer_h * dd_uncert;
          
          const double inner_vol_uncert_sq = vol_uncert_inner_1*vol_uncert_inner_1 + vol_uncert_inner_2*vol_uncert_inner_2 + vol_uncert_inner_3*vol_uncert_inner_3;
          const double outer_vol_uncert_sq = vol_uncert_outer_1*vol_uncert_outer_1 + vol_uncert_outer_2*vol_uncert_outer_2 + vol_uncert_outer_3*vol_uncert_outer_3;
          
          return sqrt( inner_vol_uncert_sq + outer_vol_uncert_sq);
        }//if( mat_index == matn )
        
        dim_1_uncert_sq += dw_uncert * dw_uncert;
        dim_2_uncert_sq += dh_uncert * dh_uncert;
        dim_3_uncert_sq += dd_uncert * dd_uncert;
        
        dim_1 += dw;
        dim_2 += dh;
        dim_3 += dd;
        
        break;
      }
        
      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }//switch( m_geometry )
  }//for( int index = 0; index < matn; ++index )
  
  assert( 0 );
  return 0.0;
}//volumeUncertaintyOfMaterial(...)


double ShieldingSourceChi2Fcn::activityOfSelfAttenSource(
                                       const SandiaDecay::Nuclide *nuclide,
                                       const std::vector<double> &params ) const
{
  assert( nuclide );
  if( !nuclide )
    throw runtime_error( "ShieldingSourceChi2Fcn::activityOfSelfAttenSource: called with null nuclide" );
  
  assert( isSelfAttenSource(nuclide) );
  
  bool foundSrc = false;
  double activity = 0.0;

  const size_t num_mataterials = m_initial_shieldings.size();
  for( size_t material_index = 0; material_index < num_mataterials; ++material_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
    
    const shared_ptr<const Material> &mat = shield.m_material;
    if( !mat )  //if a generic shielding
      continue;
    
    // Determine if nuclide is a self-attenuating source of this shielding
    const tuple<const SandiaDecay::Nuclide *,double,bool> *self_att_pos = nullptr;
    for( const auto &el_nucs : shield.m_nuclideFractions_ )
    {
      assert( el_nucs.first );
      if( el_nucs.first->atomicNumber != nuclide->atomicNumber )
        continue;
      
      for( const auto &nuc_info : el_nucs.second )
      {
        if( get<0>(nuc_info) == nuclide )
        {
          self_att_pos = &(nuc_info);
          break;
        }//if( get<0>(nuc_info) == nuclide )
      }//for( const auto &nuc_info : el_nucs.second )
    }//for( const auto &el_nucs : shield.m_nuclideFractions_ )
    
    // Check that nuclide is a self-atten source of this shielding, if not lets keep looking.
    if( !self_att_pos )
      continue;
    
    const SandiaDecay::Nuclide *src = get<0>(*self_att_pos);
    const double initial_frac = get<1>(*self_att_pos);
    const bool fit = get<2>(*self_att_pos);
    
    foundSrc = true;
    
    double massFrac = 0.0;
    
    if( fit )
      massFrac = ShieldingSourceChi2Fcn::massFractionOfElement( material_index, nuclide, params );
    else
      massFrac = initial_frac;
    
    const double vol = volumeOfMaterial( material_index, params );
    const double element_frac = elementFractionOfShielding( material_index, nuclide );
    const double mass_grams = massFrac * element_frac * mat->density * vol / PhysicalUnits::gram;
    const double activity_per_gram = nuclide->activityPerGram();
    activity += mass_grams * activity_per_gram;
    
    //        cerr << "activityOfSelfAttenSource: " << nuclide->symbol << " (material_index=" << material_index
    //         << "), mat=" << mat->name
    //        << ", thick=" << thick/PhysicalUnits::cm
    //            << " cm, inner_rad=" << (radius-thick)/PhysicalUnits::cm
    //        << " cm, vol=" << vol/(PhysicalUnits::cm*PhysicalUnits::cm*PhysicalUnits::cm)
    //        << " cm3, density=" << mat->density*(PhysicalUnits::cm*PhysicalUnits::cm*PhysicalUnits::cm)/PhysicalUnits::g
    //        << " g/cm3, mass=" << mass_grams << " g, activity_per_gram=" << activity_per_gram/PhysicalUnits::ci
    //        << " ci, mass_grams * activity_per_gram=" << mass_grams * activity_per_gram/PhysicalUnits::ci << " ci" << endl;
    
    // We could probably break the loop here, but I guess JIC there are multiple objects using this
    //  nuclide as a self-attenuating source we will keep going.
  }//for( int material_index = 0; material_index < num_mataterials; ++material_index )
  
  if( !foundSrc )
    throw runtime_error( "ShieldingSourceChi2Fcn::activityOfSelfAttenSource: "
                        + nuclide->symbol + " is not a self-attenuating source" );
  
//  cerr << "activityOfSelfAttenSource: " << nuclide->symbol << " activity=" << activity/PhysicalUnits::ci << endl;
  
  return activity;
}//double activityOfSelfAttenSource(...) const;


double ShieldingSourceChi2Fcn::totalActivity( const SandiaDecay::Nuclide *nuclide,
                                  const std::vector<double> &params ) const
{
  assert( nuclide );
  if( !nuclide )
    throw runtime_error( "ShieldingSourceChi2Fcn::totalActivity: called with null nuclide" );
  
  const bool isTrace = isTraceSource(nuclide);
  const bool isSelfAtten = !isTrace && isSelfAttenSource(nuclide);
  
  if( isSelfAtten )
    return activityOfSelfAttenSource( nuclide, params );
  
  const size_t ind = nuclideIndex( nuclide );
  const double activity = params[2*ind] * sm_activityUnits;

  if( !isTrace )
    return activity;
  
  bool foundSrc = false;
  
  for( size_t matn = 0; matn < m_initial_shieldings.size(); ++matn )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[matn];
    
    const shared_ptr<const Material> &mat = shield.m_material;
    if( !mat )  //if a generic shielding
      continue;
    
    const double vol = volumeOfMaterial( matn, params );
    
    // Determine if nuclide is a trace source of this shielding
    TraceActivityType type = TraceActivityType::NumTraceActivityType;
    const std::vector<ShieldingSourceFitCalc::TraceSourceInfo> &trace_srcs = shield.m_traceSources;
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : trace_srcs )
    {
      if( trace.m_nuclide == nuclide )
      {
        type = trace.m_type;
        break;
      }
    }//for( const auto &trace : trace_srcs )
    
    if( type == TraceActivityType::NumTraceActivityType )
      continue;  //we didnt find it
    
    foundSrc = true;
    
    switch( type )
    {
      case TraceActivityType::TotalActivity:
        return activity;
        
      case TraceActivityType::ActivityPerCm3:
        return activity * vol / PhysicalUnits::cm3;
        break;
        
      case TraceActivityType::ActivityPerGram:
        return activity * mat->density * vol / PhysicalUnits::gram;
        break;
        
      case TraceActivityType::ExponentialDistribution:
        return activity * inSituEmittingArea( matn, params ) / PhysicalUnits::m2;
        
      case TraceActivityType::NumTraceActivityType:
        assert( 0 );
        break;
    }//switch( type )
  }//for( int matn = 0; matn < nmat; ++matn )
  
  throw runtime_error( "ShieldingSourceChi2Fcn::totalActivity: "
                        + nuclide->symbol + " is not a self-attenuating source" );
  
  return activity;
}//double totalActivity(...)



double ShieldingSourceChi2Fcn::totalActivityUncertainty( const SandiaDecay::Nuclide *nuclide,
                                const std::vector<double> &params,
                                const std::vector<double> &errors ) const
{
  assert( nuclide );
  if( !nuclide )
    throw runtime_error( "ShieldingSourceChi2Fcn::totalActivityUncertainty: called with null nuclide" );
  
  assert( params.size() == errors.size() );
  
  const bool isTrace = isTraceSource(nuclide);
  
  double uncert = activityUncertainty( nuclide, params, errors );
  
  if( !isTrace )
    return uncert;
  
  const double display_activity = activity( nuclide, params );
  const double total_activity = totalActivity( nuclide, params );
  
  if( (display_activity > FLT_EPSILON) && (total_activity > FLT_EPSILON) )
    uncert *= (total_activity / display_activity);
  
  return uncert;
}//double totalActivityUncertainty(...)



double ShieldingSourceChi2Fcn::activity( const SandiaDecay::Nuclide *nuclide,
                                      const std::vector<double> &params ) const
{
  if( params.size() != numExpectedFitParameters() )
  {
    cerr << "params.size()=" << params.size()
         << ", numExpectedFitParameters()=" << numExpectedFitParameters()
         << endl;
    throw runtime_error( "ShieldingSourceChi2Fcn::activity(...) invalid params size" );
  }//if( params.size() != numExpectedFitParameters() )

  if( isSelfAttenSource(nuclide) )
    return activityOfSelfAttenSource( nuclide, params );
  
  return params[activityParameterIndex(nuclide)] * sm_activityUnits;
}//double activity(...)



double ShieldingSourceChi2Fcn::activityUncertainty( const SandiaDecay::Nuclide *nuclide,
                                                       const std::vector<double> &params,
                                                        const std::vector<double> &errors ) const
{
  if( params.size() != numExpectedFitParameters() )
  {
    cerr << "params.size()=" << params.size()
    << ", numExpectedFitParameters()=" << numExpectedFitParameters()
    << endl;
    throw runtime_error( "ShieldingSourceChi2Fcn::activityUncertainty(...) invalid params size" );
  }//if( params.size() != numExpectedFitParameters() )
  
  if( params.size() != errors.size() )
    throw runtime_error( "ShieldingSourceChi2Fcn::activityUncertainty: size(params) != size(errors)" );
  
  // If it is a simple point source, we can get the uncertainty by just passing in the
  //  parameter uncertainties and calculating activity from those.  However, if its a
  //  self-attenuating source, or trace source we have to do a little more propagation and such.
  const bool isTrace = isTraceSource(nuclide);
  const bool isSelfAtten = !isTrace && isSelfAttenSource(nuclide);
  
  const double niaveActUncert = activity( nuclide, errors );
  
  if( !isTrace && !isSelfAtten )
  {
    return niaveActUncert;
  }//
    
  
  // We'll track activity just as a runtime check we are computing things consistent with
  //  #ShieldingSourceChi2Fcn::totalActivity.
  double activity = 0.0;
  
  // We will take into account the uncertainties of the inner layers to our current shell, the
  //  uncertainty of the thickness, and the uncertainty of the mass fractions.
  double activityUncertSquared = 0.0;
  
  const size_t num_materials = m_initial_shieldings.size();
  for( size_t material_index = 0; material_index < num_materials; ++material_index )
  {
    if( isGenericMaterial(material_index) )
      continue;
    
    const ShieldingSourceFitCalc::ShieldingInfo &shield = m_initial_shieldings[material_index];
    const shared_ptr<const Material> &mat = shield.m_material;
    assert( mat );
    
    const double vol = volumeOfMaterial(material_index, params);
    const double volUncert = volumeUncertaintyOfMaterial(static_cast<int>(material_index), params, errors);
  
    // Add in uncertainty contributions if this is a self attenuating source
    for( const auto el_nucs : shield.m_nuclideFractions_ )
    {
      const SandiaDecay::Element * const el = el_nucs.first;
      assert( el && el_nucs.second.size() );
      
      for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_nucs.second )
      {
        const SandiaDecay::Nuclide *src = get<0>(nuc_info);
        const double initial_frac = get<1>(nuc_info);
        const bool fit = get<2>(nuc_info);
        
        if( src != nuclide )
          continue;
        
        double massFrac = 0.0, massFracUncert = 0.0;
        if( fit )
          massFractionOfElement( massFrac, massFracUncert, material_index, src, el, params, errors );
        else
          massFrac = initial_frac;
        
        
        const double element_frac = elementFractionOfShielding( material_index, nuclide );
        const double iso_density = massFrac * element_frac * mat->density / PhysicalUnits::gram;
        const double activity_per_gram = nuclide->activityPerGram();
        // A zero-thickness (zero-volume) self-attenuating shell yields zero mass -> zero activity
        //  by design; no division by volume here, so nothing to guard.
        const double mass_grams = iso_density * vol;
        const double massUncertainty_grams = iso_density * volUncert;
        const double thisActivity = mass_grams * activity_per_gram;
        const double thisActivityUncertaintySquared = std::pow( massUncertainty_grams * activity_per_gram, 2.0 );
        
        //cout << src->symbol << ": sqrt(thisActivityUncertaintySquared)=" << sqrt(thisActivityUncertaintySquared) << endl
        //<< "\tvolumeUncertDueToInnerRad=" << volumeUncertDueToInnerRad
        //<< " (radUncert=" << sqrt(radiusUncertSquared)/PhysicalUnits::cm << " cm)" << endl
        //<< "\tvolumeUncertDueToThickness=" << volumeUncertDueToThickness
        //<< " (thickUncert=" << sqrt(thickUncert)/PhysicalUnits::cm << " cm)" << endl
        //<< "\tmassFrac=" << massFrac << ", massFracUncert=" << massFracUncert
        //<< endl;
        
        activityUncertSquared += thisActivityUncertaintySquared;
        if( !IsNan(massFrac) && !IsInf(massFrac) && (massFrac > FLT_EPSILON) )
          activityUncertSquared += std::pow( thisActivity * massFracUncert / massFrac, 2.0 );
        
        activity += thisActivity;
      }//for( const SandiaDecay::Nuclide *src : srcs )
    }//for( const auto el_nucs : shield.m_nuclideFractions_ )
    
  
    // Add in uncertainty contributions if this is a trace source
    for( const ShieldingSourceFitCalc::TraceSourceInfo &trace : shield.m_traceSources )
    {
      if( trace.m_nuclide != nuclide )
        continue;
      
      const TraceActivityType trace_type = trace.m_type;
      
      // Trace activity may be total, per cc, or per gram - but what the user really cares about
      //  is the uncertainty on the total (e.g., they dont care if it comes from trace activity
      //  or from dimension uncertainties), so we'll be a bit conservative here and just throw in
      //  all uncertainties, even if we are returning an uncertainty per cc or gram, this way when
      //  the the per cc or per gram gets multiplied by the volume, the expected uncertainty will
      //  be given.
      const double thisActivity = ShieldingSourceChi2Fcn::activity( nuclide, params );
      
      double thisActUncertSquared = niaveActUncert * niaveActUncert;
      switch( trace_type )
      {
        case TraceActivityType::TotalActivity:
        {
          // I *guess* we can ignore effects of volume uncertainty; this isnt strictly true due to
          //  1/r2 effects, but actually the activity uncertainty parameter should already take this
          //  into account - so I think we are good.
          activity += thisActivity;
          break;
        }//case TraceActivityType::TotalActivity:
          
          
        case TraceActivityType::ActivityPerCm3:
        case TraceActivityType::ActivityPerGram:
        {
          // Again, we are probably over-estimating the statistical error here, but since
          //  statistical errors probably always pale in comparison to systematic, I dont think this
          //  is an issue (or usually would people would just say this is being conservative, which
          //  no one ever questions).
          // Guard against a zero-volume (zero-thickness) shell.
          const double volFracUncert = (vol > 0.0) ? (volUncert / vol) : 0.0;

          if( trace_type == TraceActivityType::ActivityPerCm3 )
            activity += thisActivity * (vol/PhysicalUnits::cm3);
          else
            activity += thisActivity * vol * mat->density / PhysicalUnits::gram;
          
          thisActUncertSquared += volFracUncert*volFracUncert*thisActivity*thisActivity;
          break;
        }//case TraceActivityType::ActivityPerCm3 or ActivityPerGram
          
          
        case TraceActivityType::ExponentialDistribution:
          // Same emitting area totalActivity uses; the assert below pins the two together.
          activity += thisActivity * inSituEmittingArea( material_index, params ) / PhysicalUnits::m2;
          break;
          
        case TraceActivityType::NumTraceActivityType:
          assert( 0 );
          throw runtime_error( "ShieldingSourceChi2Fcn::activityUncertainty: unexpected TraceActivityType" );
          break;
      }//switch( trace.second )
      
      
      activityUncertSquared += thisActUncertSquared;
    }//for( loop over trace sources )
  }//for( size_t material_index = 0; material_index < num_materials; ++material_index )
  
  if( activityUncertSquared < 0.0 || IsNan(activityUncertSquared) || IsInf(activityUncertSquared) )
    throw runtime_error( "error calculating activity uncertainty for "
                        + string(isTrace ? "trace" : (isSelfAtten ? "self-attenuating" : "uncertain!?!"))
                        + " source; squared value calculated is " + std::to_string(activityUncertSquared) );
  
  const double normalCalcAct = ShieldingSourceChi2Fcn::totalActivity( nuclide, params );
  assert( fabs(normalCalcAct - activity) < std::max(1.0E-6*PhysicalUnits::bq, 0.001*std::max(normalCalcAct,activity)) );
  
  return sqrt( activityUncertSquared );
}//double activityUncertainty(...)



double ShieldingSourceChi2Fcn::age( const SandiaDecay::Nuclide *nuclide,
                                      const std::vector<double> &params ) const
{
  if( params.size() != numExpectedFitParameters() )
    throw runtime_error( "ShieldingSourceChi2Fcn::age(...) invalid params size" );

  const size_t ind = nuclideIndex( nuclide );

  //If parameter is zero or positive, we will use this age.
  if( params[2*ind+1] >= -0.00001 )
    return std::max( params[2*ind+1], 0.0 );
  
  //Else the parameter value indicates the "defining" nuclide whose age should be
  // specified.  To get defining index add one to value, and take negative
  const double findex = -1.0*params[2*ind+1];
  const int nearFIndex = static_cast<int>( std::round(findex) );
  
  if( fabs(findex - nearFIndex) > 0.01 || nearFIndex < 1 )
    throw runtime_error( "Got a negative age value that is not indicating a"
                         " defining nuclide age: " + std::to_string(params[2*ind+1]) );
  
  const int defining_nuclide_index = nearFIndex - 1;
  const int defining_nuc_age_index = 2*defining_nuclide_index + 1;
  
  if( static_cast<size_t>(defining_nuc_age_index) >= params.size() )
    throw runtime_error( "Got a negative age value that is larger than could be"
                         " for indicating a defining nuclide age: " + std::to_string(params[2*ind+1]) );
  
  const double defining_age = params[defining_nuc_age_index];
  if( defining_age < -0.00001 )
    throw runtime_error( "Defining age is also less than zero (shouldnt happen)" );
  
  return std::max( defining_age, 0.0 );
}//double age(...)


size_t ShieldingSourceChi2Fcn::nuclideIndex( const SandiaDecay::Nuclide *nuclide ) const
{
  vector<const SandiaDecay::Nuclide *>::const_iterator pos;
  pos = find( m_nuclides.begin(), m_nuclides.end(), nuclide );
  if( pos == m_nuclides.end() )
    throw std::runtime_error( "ShieldingSourceChi2Fcn::nuclideIndex(...): invalid nuclide" );

  return (pos - m_nuclides.begin());
}//size_t index( const SandiaDecay::Nuclide *nuclide ) const


size_t ShieldingSourceChi2Fcn::activityParameterIndex( const SandiaDecay::Nuclide *nuclide ) const
{
  // Each nuclide has an (activity, age) pair of parameters, at the start of the parameter list
  return 2*nuclideIndex( nuclide );
}//size_t activityParameterIndex( const SandiaDecay::Nuclide *nuclide ) const

  
size_t ShieldingSourceChi2Fcn::numNuclides() const
{
  return m_nuclides.size();
}
  
size_t ShieldingSourceChi2Fcn::numMaterials() const
{
  return m_initial_shieldings.size();
}//int numMaterials() const


shared_ptr<const Material> ShieldingSourceChi2Fcn::material( const size_t materialNum ) const
{
  return m_initial_shieldings.at(materialNum).m_material;
}

bool ShieldingSourceChi2Fcn::isSpecificMaterial( const size_t materialNum ) const
{
  return (m_initial_shieldings.at(materialNum).m_material != nullptr );
}//bool isSpecificMaterial( int materialNum ) const


bool ShieldingSourceChi2Fcn::isGenericMaterial( const size_t materialNum ) const
{
  return (m_initial_shieldings.at(materialNum).m_material == nullptr );
}//bool isGenericMaterial( int materialNum ) const
  

double ShieldingSourceChi2Fcn::sphericalThickness( const size_t materialNum, const vector<double> &params ) const
{
  if( isGenericMaterial( materialNum ) )
    throw std::runtime_error( "ShieldingSourceChi2Fcn::sphericalThickness(...): "
                              "You should not call this function for generic "
                              "materials" );

  return params.at( 2*m_nuclides.size() + 3*materialNum );
}//double sphericalThickness(...)


double ShieldingSourceChi2Fcn::cylindricalRadiusThickness( const size_t materialNum, const std::vector<double> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum );
}//double cylindricalRadiusThickness(...)


double ShieldingSourceChi2Fcn::cylindricalLengthThickness( const size_t materialNum, const std::vector<double> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}//double cylindricalLengthThickness(...)


double ShieldingSourceChi2Fcn::rectangularWidthThickness( const size_t materialNum, const std::vector<double> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum );
}//double rectangularWidthThickness(...)


double ShieldingSourceChi2Fcn::rectangularHeightThickness( const size_t materialNum, const std::vector<double> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}//double rectangularHeightThickness(...)


double ShieldingSourceChi2Fcn::rectangularDepthThickness( const size_t materialNum, const std::vector<double> &params ) const
{
  assert( !isGenericMaterial( materialNum ) );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum + 2 );
}//double rectangularDepthThickness(...)


//arealDensity(...): will throw std::runtime_exception if material is a
//  specific material
double ShieldingSourceChi2Fcn::arealDensity( const size_t materialNum,
                       const std::vector<double> &params ) const
{
  if( !isGenericMaterial( materialNum ) )
    throw std::runtime_error( "ShieldingSourceChi2Fcn::arealDensity(...): "
                              "You can only call this function for generic materials" );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum + 1 );
}//double arealDensity(...)


//atomicNumber(...): will throw std::runtime_exception if material is a
//  specific material
double ShieldingSourceChi2Fcn::atomicNumber( const size_t materialNum,
                       const std::vector<double> &params ) const
{
  if( !isGenericMaterial( materialNum ) )
    throw std::runtime_error( "ShieldingSourceChi2Fcn::atomicNumber(...): "
                              "You can only call this function for generic materials" );
  
  return params.at( 2*m_nuclides.size() + 3*materialNum );
}//double atomicNumber(...)


const std::vector<PeakDef> &ShieldingSourceChi2Fcn::peaks() const
{
  return m_peaks;
}


const std::vector<PeakDef> &ShieldingSourceChi2Fcn::backgroundPeaks() const
{
  return m_backgroundPeaks;
}


std::vector<double> ShieldingSourceChi2Fcn::includedPeakEnergies() const
{
  // Same inclusion rule and ordering as the residual assembly (see
  //  `fit_model` in ShieldingSourceFitCalc.cpp and
  //  #expected_observed_chis), so per-peak quantities line up one-to-one
  //  with the fit residuals.
  std::vector<double> energies;
  for( const PeakDef &peak : m_peaks )
  {
    if( !peakHasModelEntry( peak ) )
      continue;
    energies.push_back( peak.gammaParticleEnergy() );
  }

  return energies;
}//includedPeakEnergies()




std::vector<double> ShieldingSourceChi2Fcn::peakEffFracCovariance( std::vector<double> *model_part ) const
{
  if( model_part )
    model_part->clear();

  if( !m_detector || !m_detector->isValid() )
    return {};

  const std::vector<double> energies = includedPeakEnergies();
  if( energies.empty() )
    return {};

  // Through the SAME model and geometry pointSourceFepEff evaluates the point sources with, so
  //  the covariance diagonal is that evaluation's (sigma/value)^2 - one budget, not two.  The
  //  response's model envelopes (regime floor, transfer envelope, near-field penalty - see
  //  ceelo::model_sigma) enter as fully correlated common modes: a bias shared by every peak at
  //  this geometry must not average down as 1/sqrt(N) over the fit's peaks.  (Before 2026-09
  //  `frac_covariance` lacked those terms and this function patched them onto the DIAGONAL only;
  //  measured on the ANGLE GEM35-70 the per-query sigma at contact was 11.4% against a 2.3%
  //  covariance floor.)  The WARNING half lives in `peakDrfEffFlags()` and ShieldingSourceFitCalc's
  //  per-flag messages - do not add a second warning path here.
  using ShieldingSourceFitCalc::PointEffModel;

  // The model part is always needed: it is all that is used when the assumed part is dropped.
  std::vector<double> local_model;
  if( !model_part )
    model_part = &local_model;

  std::vector<double> cov;
  switch( pointSourceEffModel() )
  {
    case PointEffModel::NoDetector:
      return {};

    case PointEffModel::FixedGeomIntrinsic:
    case PointEffModel::FlatDisk:
    {
      // Both take their sigma from intrinsicEfficiencyEval - the far-field on-axis view of
      //  whatever the DRF carries - so the covariance is that same far-field query.  Asked at the
      //  energies rounded through `float` exactly as that evaluation rounds them, so the diagonal
      //  matches it exactly rather than to within a tolerance (an equation DRF's covariance is a
      //  cancelling quadratic form in ln(E), which can amplify a float rounding well past 1e-6).
      std::vector<double> float_energies( energies.size() );
      for( size_t i = 0; i < energies.size(); ++i )
        float_energies[i] = static_cast<double>( static_cast<float>( energies[i] ) );
      cov = m_detector->efficiencyFracCovariance( float_energies, model_part );
      break;
    }

    case PointEffModel::Response:
      assert( m_pointRays && (m_pointRays->response == m_volEffResponse) );
      cov = m_volEffResponse->frac_covariance( energies, m_pointRays->position_cm,
                                               m_pointRays->quadrature, model_part );
      break;
  }//switch( pointSourceEffModel() )

  assert( cov.empty() || (cov.size() == (energies.size() * energies.size())) );
  assert( model_part->size() == cov.size() );

  // A DRF that states no uncertainty of its own reports an assumed anchor sigma alongside the
  //  geometry-model envelope; unless asked for, only the envelope is used (see
  //  ShieldingSourceFitOptions::drf_uncert_include_assumed).
  const bool drop_assumed = dropsAssumedEffUncert();
  if( drop_assumed )
    cov = *model_part;

  // Sum peaks are mostly random sums (tau*K, from the observed areas of other peaks), so they carry
  //  no efficiency uncertainty: zero their rows and columns.  This also leaves them out of the
  //  ErrorPropagation re-solves, which perturb the efficiencies.
  std::vector<bool> is_sum;
  for( const PeakDef &peak : m_peaks )
  {
    if( peakHasModelEntry( peak ) )
      is_sum.push_back( peak.isSumPeak() );
  }
  assert( is_sum.size() == energies.size() );
  if( std::any_of( begin(is_sum), end(is_sum), []( const bool b ){ return b; } ) )
  {
    const size_t n = energies.size();
    for( std::vector<double> *mat : { &cov, model_part } )
    {
      if( mat->size() != n*n )
        continue;
      for( size_t i = 0; i < n; ++i )
      {
        for( size_t j = 0; j < n; ++j )
        {
          if( is_sum[i] || is_sum[j] )
            (*mat)[i*n + j] = 0.0;
        }
      }
    }//for( loop over cov and model_part )
  }//if( any sum peaks )

#if( PERFORM_DEVELOPER_CHECKS && !defined(NDEBUG) )
  // The invariant this function rests on: diagonal == per-query sigma (its model part, when the
  //  assumed part is dropped).  The non-Response models evaluate at float energy, which the
  //  covariance query above reproduces exactly.
  {
    const size_t n = energies.size();
    const double tol = 1.0e-9;
    for( size_t i = 0; (i < n) && (cov.size() == n*n); ++i )
    {
      if( is_sum[i] )
        continue;
      const DetectorPeakResponse::EffEval ev = pointSourceFepEff( energies[i] );
      if( ev.value <= 0.0 )
        continue;
      const double sigma = drop_assumed ? ev.sigmaModel : ev.sigma;
      const double frac2 = (sigma / ev.value) * (sigma / ev.value);
      assert( std::fabs( cov[i*n + i] - frac2 ) <= tol * std::max( frac2, 1.0e-12 ) );
    }
  }
#endif

  // An all-zero covariance claims perfect knowledge and propagates nothing - report it as none, so
  //  the "uncertainty requested but none available" warning and the fit's empty() checks agree.
  if( std::all_of( begin(cov), end(cov), []( const double v ){ return v == 0.0; } ) )
  {
    model_part->clear();
    return {};
  }

  return cov;
}//peakEffFracCovariance()


bool ShieldingSourceChi2Fcn::dropsAssumedEffUncert() const
{
  return !m_options.drf_uncert_include_assumed && m_detector && m_detector->isValid()
         && !m_detector->statesOwnEfficiencyUncert();
}//dropsAssumedEffUncert()


std::vector<double> ShieldingSourceChi2Fcn::peakEffFracUncerts( std::vector<double> *model_uncerts ) const
{
  std::vector<double> model_cov;
  const std::vector<double> cov = peakEffFracCovariance( model_uncerts ? &model_cov : nullptr );
  if( cov.empty() )
  {
    if( model_uncerts )
      model_uncerts->clear();
    return {};
  }

  const size_t n = static_cast<size_t>( std::lround( std::sqrt( static_cast<double>(cov.size()) ) ) );
  std::vector<double> uncerts( n, 0.0 );
  for( size_t i = 0; i < n; ++i )
    uncerts[i] = std::sqrt( std::max( 0.0, cov[i*n + i] ) );

  if( model_uncerts )
  {
    model_uncerts->assign( n, 0.0 );
    for( size_t i = 0; (i < n) && (model_cov.size() == n*n); ++i )
      (*model_uncerts)[i] = std::sqrt( std::max( 0.0, model_cov[i*n + i] ) );
  }

  return uncerts;
}


std::vector<std::pair<double,DetectorPeakResponse::EffFlag>>
                                 ShieldingSourceChi2Fcn::peakDrfEffFlags() const
{
  if( !m_detector || !m_detector->isValid() || m_detector->isFixedGeometry() )
    return {};

  std::vector<std::pair<double,DetectorPeakResponse::EffFlag>> answer;
  for( const PeakDef &peak : m_peaks )
  {
    if( !peakHasModelEntry( peak ) )
      continue;

    const double energy = peak.gammaParticleEnergy();
    if( peak.isSumPeak() )   //See peakEffFracCovariance()
    {
      answer.emplace_back( energy, DetectorPeakResponse::EffFlag::Ok );
      continue;
    }

    // The same query, model and geometry the forward model evaluates each peak at.
    DetectorPeakResponse::EffFlag flag = pointSourceFepEff( energy ).flag;

    // A volumetric source extends away from the point that query stands at.  The line sets built
    //  for it know the worst flag anywhere along their chords - a collimated detector's shadow, the
    //  near-field floor, energy clamping - so fold that in; the point query alone would say Ok for a
    //  source whose centre is on axis and whose rim is in the shadow.
    {
      std::lock_guard<std::mutex> lock( m_lineCacheMutex );
      for( const std::pair<const size_t,std::shared_ptr<const VolumetricLineCache>> &lc : m_lineCaches )
      {
        if( !lc.second )
          continue;
        const DetectorPeakResponse::EffFlag vol_flag
                      = DetectorPeakResponse::effFlagFromCeelo( lc.second->worst_flag( energy ) );
        if( static_cast<int>(vol_flag) > static_cast<int>(flag) )
          flag = vol_flag;
      }
    }

    answer.emplace_back( energy, flag );
  }

  return answer;
}//peakDrfEffFlags()

double ShieldingSourceChi2Fcn::backgroundNormalizationFactor() const
{
  return m_backgroundPeakScale;
}


double ShieldingSourceChi2Fcn::distance() const
{
  return m_distance;
}


double ShieldingSourceChi2Fcn::liveTime() const
{
  return m_liveTime;
}


double ShieldingSourceChi2Fcn::realTime() const
{
  return m_realTime;
}


const ShieldingSourceChi2Fcn::ShieldSourceInput &ShieldingSourceChi2Fcn::createInput() const
{
  return m_create_input;
}


const std::shared_ptr<const CascadeSummingCalc> &ShieldingSourceChi2Fcn::cascadeCalc() const
{
  return m_cascadeCalc;
}


double ShieldingSourceChi2Fcn::decayDuringMeasurementFactor( const SandiaDecay::Nuclide *nuc,
                                                            const double real_time )
{
  if( !nuc || !(real_time > 0.0) )
    return 1.0;
  const double x = nuc->decayConstant() * (real_time / PhysicalUnits::second);
  return (x > 1.0E-9) ? (-std::expm1( -x ) / x) : 1.0;
}//decayDuringMeasurementFactor(...)


double ShieldingSourceChi2Fcn::pureSumPerParent( const SandiaDecay::Nuclide *nuc, const double age ) const
{
  if( !m_cascadeCalc || !nuc )
    return 0.0;

  const double enum_age = m_cascadeCalc->enumerationAge( nuc, age );
  const double parent_frac = std::exp( -nuc->decayConstant() * enum_age / PhysicalUnits::second );
  return ((parent_frac > 0.0) && !IsInf(parent_frac)) ? (1.0 / parent_frac) : 0.0;
}//pureSumPerParent(...)


bool ShieldingSourceChi2Fcn::peakHasModelEntry( const PeakDef &peak )
{
  return peak.decayParticle() || (peak.sourceGammaType() == PeakDef::AnnihilationGamma) || peak.isSumPeak();
}


bool ShieldingSourceChi2Fcn::randomSumEnabled() const
{
  return m_randomSum;
}


size_t ShieldingSourceChi2Fcn::randomSumParIndex() const
{
  if( !m_randomSum )
    throw logic_error( "randomSumParIndex: random summing is not being corrected for" );
  return numExpectedFitParameters() - 1;
}


double ShieldingSourceChi2Fcn::randomSumTime( const std::vector<double> &params ) const
{
  if( !m_randomSum )
    return 0.0;
  const size_t index = randomSumParIndex();
  if( index >= params.size() )
    throw runtime_error( "randomSumTime: too few parameters" );
  return params[index] * 1.0E-6 * PhysicalUnits::second;
}


bool ShieldingSourceChi2Fcn::randomSumTimeIsFit() const
{
  return m_randomSumTimeFit;
}


double ShieldingSourceChi2Fcn::randomSumTotalRate() const
{
  return m_randomSumTotalRate;
}


double ShieldingSourceChi2Fcn::randomSumTimeUpper() const
{
  return m_randomSumTimeUpper;
}


const std::vector<double> &ShieldingSourceChi2Fcn::randomSumK() const
{
  return m_randomSumK;
}


const std::vector<std::string> &ShieldingSourceChi2Fcn::randomSumNotes() const
{
  return m_randomSumNotes;
}


const std::vector<std::string> &ShieldingSourceChi2Fcn::ageFitNotes() const
{
  return m_ageFitNotes;
}


const ShieldingSourceChi2Fcn::AgeFitInfo *ShieldingSourceChi2Fcn::ageFitInfo( const SandiaDecay::Nuclide *definer ) const
{
  const auto pos = m_ageFitInfo.find( definer );
  return (pos == end(m_ageFitInfo)) ? nullptr : &(pos->second);
}


size_t ShieldingSourceChi2Fcn::numSumPeaks() const
{
  return static_cast<size_t>( std::count_if( begin(m_peaks), end(m_peaks),
                                             []( const PeakDef &p ){ return p.isSumPeak(); } ) );
}


const std::vector<bool> &ShieldingSourceChi2Fcn::inputPeakUsed() const
{
  return m_inputPeakUsed;
}


bool ShieldingSourceChi2Fcn::sumPeakHasCascadePart( const PeakDef &peak ) const
{
  if( !peak.isSumPeak() || m_sumPeakWindows.empty() )
    return false;

  const double energy = peak.gammaParticleEnergy();
  return std::any_of( begin(m_sumPeakWindows), end(m_sumPeakWindows),
                      [energy]( const std::pair<double,double> &w ){ return w.first == energy; } );
}


const std::shared_ptr<const DetectorPeakResponse> &ShieldingSourceChi2Fcn::detector() const
{
  return m_detector;
}
  
const ShieldingSourceFitCalc::ShieldingSourceFitOptions &ShieldingSourceChi2Fcn::options() const
{
  return m_options;
}

ShieldingSourceFitCalc::VolumetricEffMethod ShieldingSourceChi2Fcn::resolvedVolumetricEffMethod() const
{
  return m_resolvedVolEffMethod;
}

const std::string &ShieldingSourceChi2Fcn::volumetricEffResolveNote() const
{
  return m_volEffResolveNote;
}


const std::string &ShieldingSourceChi2Fcn::volumetricEffResolveError() const
{
  return m_volEffResolveError;
}

const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &ShieldingSourceChi2Fcn::initialShieldings() const
{
  return m_initial_shieldings;
}//const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &initialShieldings() const
  

ShieldingSourceChi2Fcn::CancelException::CancelException( const ShieldingSourceChi2Fcn::CalcStatus cancel_code )
 : std::exception(),
  m_code( cancel_code )
{
}


ShieldingSourceChi2Fcn::CalcStatus ShieldingSourceChi2Fcn::currentCancelStatus() const
{
  return m_cancel->load();
}


bool ShieldingSourceChi2Fcn::extendedScene() const
{
  return m_extendedScene;
}


bool ShieldingSourceChi2Fcn::usePointFan() const
{
  return m_extendedScene && m_volEffResponse && m_pointRays && !m_pointRays->dirs_assembly.empty();
}


bool ShieldingSourceChi2Fcn::outerShellDims( const std::vector<double> &params, double outer[3] ) const
{
  outer[0] = outer[1] = outer[2] = 0.0;
  bool have_material_shell = false;
  for( size_t i = 0; i < m_initial_shieldings.size(); ++i )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &s = m_initial_shieldings[i];
    if( s.m_isGenericMaterial || !s.m_material )
      continue;
    have_material_shell = true;
    switch( m_geometry )
    {
      case GeometryType::Spherical:
        outer[0] += sphericalThickness_imp( i, params );
        break;
      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        outer[0] += cylindricalRadiusThickness_imp( i, params );
        outer[1] += cylindricalLengthThickness_imp( i, params );
        break;
      case GeometryType::Rectangular:
        outer[0] += rectangularWidthThickness_imp( i, params );
        outer[1] += rectangularHeightThickness_imp( i, params );
        outer[2] += rectangularDepthThickness_imp( i, params );
        break;
      case GeometryType::NumGeometryType:
        assert( 0 );
        break;
    }
  }//for( shells )

  return have_material_shell;
}//outerShellDims(...)


void ShieldingSourceChi2Fcn::checkExtendedSceneClearance( const std::vector<double> &params ) const
{
  if( !m_extendedScene || !m_volEffResponse )
    return;

  double outer[3];
  const bool have_material_shell = outerShellDims( params, outer );
  const double clearance = detector_enclosure_clearance( m_volEffResponse->descriptor, m_geometry,
                                          (have_material_shell ? outer : nullptr), m_distance,
                                          m_sourceOffsets[0], m_sourceOffsets[1] );
  if( !(clearance > 0.0) )
    throw std::runtime_error( "The source or its shielding overlaps the detector." );
}//checkExtendedSceneClearance(...)


bool ShieldingSourceChi2Fcn::reachesBehindCrystal( const std::vector<double> &params ) const
{
  if( !m_extendedScene || !m_volEffResponse || m_volEffResponse->descriptor.dimensions_cm.empty() )
    return false;

  // Past the plane of the crystal's back face: the face plane, plus the crystal's recess behind it
  //  and its length.
  const ceelo::GeometryDescriptor &gd = m_volEffResponse->descriptor;
  const double back_plane = m_distance
                            + (gd.endcap_front_offset_cm() + gd.dimensions_cm.back()) * PhysicalUnits::cm;
  double outer[3];
  const bool have_material_shell = outerShellDims( params, outer );
  if( !have_material_shell )
    return (back_plane < 0.0);
  return (detector_face_plane_clearance( m_geometry, outer, back_plane ) < 0.0);
}//reachesBehindCrystal(...)


double ShieldingSourceChi2Fcn::sourceOffsetX() const
{
  return m_sourceOffsets[0];
}


double ShieldingSourceChi2Fcn::sourceOffsetY() const
{
  return m_sourceOffsets[1];
}


void ShieldingSourceChi2Fcn::modelCrystalPlacement( double &diameter, double &setback ) const
{
  diameter = setback = 0.0;
  if( !m_detector || m_detector->isFixedGeometry() )
    return;

  if( (pointSourceEffModel() == ShieldingSourceFitCalc::PointEffModel::Response) && m_volEffResponse )
  {
    diameter = 2.0 * CeeLoUtils::activeFaceRadius( m_volEffResponse->descriptor ) * PhysicalUnits::cm;
    setback = CeeLoUtils::activeFaceSetback( m_volEffResponse->descriptor ) * PhysicalUnits::cm;
    return;
  }

  diameter = m_detector->detectorDiameter();
  setback = m_detector->detectorSetback();
}//modelCrystalPlacement(...)


double ShieldingSourceChi2Fcn::trueSourceToDetectorDistance() const
{
  return sqrt( m_distance*m_distance + m_sourceOffsets[0]*m_sourceOffsets[0]
               + m_sourceOffsets[1]*m_sourceOffsets[1] );
}


double ShieldingSourceChi2Fcn::inSituEmittingArea( const size_t matn,
                                                  const std::vector<double> &params ) const
{
  // The table at GammaInteractionCalc::TraceActivityType, and the only copy of it: totalActivity,
  //  activityUncertainty and the per-peak diagnostics all come here, so they cannot drift apart.
  switch( m_geometry )
  {
    case GeometryType::Spherical:
    {
      const double r = sphericalThickness( matn, params );
      return 4.0 * PhysicalUnits::pi * r * r;
    }

    case GeometryType::CylinderEndOn:
    {
      const double r = cylindricalRadiusThickness( matn, params );
      return PhysicalUnits::pi * r * r;
    }

    case GeometryType::CylinderSideOn:
    {
      // The curved side: 2*pi*r*(2*z), z being the HALF-length.
      const double r = cylindricalRadiusThickness( matn, params );
      const double z = cylindricalLengthThickness( matn, params );
      return PhysicalUnits::pi * 4.0 * r * z;
    }

    case GeometryType::Rectangular:
    {
      const double w = 2.0 * rectangularWidthThickness( matn, params );
      const double h = 2.0 * rectangularHeightThickness( matn, params );
      return w * h;
    }

    case GeometryType::NumGeometryType:
      break;
  }//switch( m_geometry )

  assert( 0 );
  return 0.0;
}//inSituEmittingArea(...)


std::shared_ptr<const VolumetricLineCache> ShieldingSourceChi2Fcn::volumetricLineCache(
                                            const size_t material_index,
                                            const std::array<double,3> &source_outer_dims ) const
{
  if( !m_volEffResponse )
    return nullptr;
  if( m_volumetricNumLines <= 0 )
    throw std::runtime_error( "the volumetric line count must be positive, not "
                              + std::to_string(m_volumetricNumLines) );

  // Scalar detector placement: the same construction the calculators use (with T = double).
  const double det_radius = (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm);
  const double det_setback = (m_detector ? m_detector->detectorSetback() : 0.0);
  const DetectorGeomT<double> det = detector_geom_from_config<double>( m_geometry, m_distance,
                                        det_radius, det_setback, m_sourceOffsets[0], m_sourceOffsets[1] );
  const std::array<double,3> det_pos = { det.position[0], det.position[1], det.position[2] };
  const std::array<double,3> det_axis = { det.axis[0], det.axis[1], det.axis[2] };
  const double azimuth = 0.0;

  std::lock_guard<std::mutex> lock( m_lineCacheMutex );
  const auto pos = m_lineCaches.find( material_index );
  if( (pos != end(m_lineCaches)) && pos->second
      && pos->second->matches( m_volEffResponse.get(), m_geometry, material_index,
                               det_pos, det_axis, azimuth, m_volumetricNumLines,
                               sm_default_volumetric_line_pad,
                               sm_default_volumetric_line_surface_frac, m_volumetricLineSample,
                               sm_volumetric_line_hemi_frac, m_extendedScene ) )
    return pos->second;

  // The dims are a build-time hint only: the set's aim points follow the fitted dimensions at
  //  every evaluation (VolumetricLineIntegration_imp.hpp), so this is reached once per source
  //  shell per fit.
  std::shared_ptr<const VolumetricLineCache> cache
        = build_volumetric_line_cache( m_volEffResponse, m_geometry, material_index, source_outer_dims,
                                       det_pos, det_axis, azimuth, m_volumetricNumLines,
                                       sm_default_volumetric_line_pad,
                                       sm_default_volumetric_line_surface_frac, m_volumetricLineSample,
                                       sm_volumetric_line_hemi_frac, m_extendedScene );
  m_lineCaches[material_index] = cache;
  return cache;
}//volumetricLineCache(...)


VolumetricLineSample ShieldingSourceChi2Fcn::sampleVolumetricLines( const std::vector<double> &params,
                                                                   const double energy,
                                                                   const size_t max_lines ) const
{
  NucMixtureCache mixturecache;
  const std::vector<std::pair<double,double>> energie_widths = observedPeakEnergyWidths( m_peaks );
  const std::vector<std::unique_ptr<DistributedSrcCalcT<double>>> calculators
                              = build_volumetric_calculators<double>( params, mixturecache, energie_widths );
  const VolumetricPartitionT<double> part = partition_volumetric_calculators( calculators );
  const bool multithread = m_options.multithread_self_atten;

  VolumetricLineSample answer;
  for( const std::vector<DistributedSrcCalcT<double>*> &group : part.line_groups )
  {
    for( const DistributedSrcCalcT<double> *calc : group )
      answer.energies.push_back( calc->m_energy );
  }
  std::sort( begin(answer.energies), end(answer.energies) );
  answer.energies.erase( std::unique( begin(answer.energies), end(answer.energies) ), end(answer.energies) );
  if( answer.energies.empty() )
    return answer;

  // The gamma to draw: the one nearest the energy asked for, or by default the one giving the most
  //  counts, over all the sources emitting it.
  answer.energy = answer.energies.front();
  if( energy > 0.0 )
  {
    for( const double e : answer.energies )
    {
      if( std::fabs( e - energy ) < std::fabs( answer.energy - energy ) )
        answer.energy = e;
    }
  }else
  {
    std::map<double,double> counts;
    for( const std::vector<DistributedSrcCalcT<double>*> &group : part.line_groups )
    {
      line_source_integration_imp( group, multithread );
      for( const DistributedSrcCalcT<double> *calc : group )
        counts[calc->m_energy] += calc->integral * calc->m_srcVolumetricActivity;
    }

    double most = -1.0;
    for( const std::pair<const double,double> &energy_counts : counts )
    {
      if( energy_counts.second > most )
      {
        most = energy_counts.second;
        answer.energy = energy_counts.first;
      }
    }
  }//if( energy asked for ) / else

  // The counts each line contributes at that energy, summed over the sources emitting it.  Sources in
  //  one shell share its line set, so they are summed line by line, and the lines are drawn with the
  //  source stretches of the one giving the most counts.
  struct SetCounts
  {
    const DistributedSrcCalcT<double> *calc;   //whose stretches are drawn
    double calc_counts;
    std::vector<double> weights;               //per line of the set
  };
  std::vector<SetCounts> line_counts;
  for( const std::vector<DistributedSrcCalcT<double>*> &group : part.line_groups )
  {
    for( DistributedSrcCalcT<double> *calc : group )
    {
      if( calc->m_energy != answer.energy )
        continue;

      std::vector<std::vector<double>> terms;
      line_source_integration_imp( std::vector<DistributedSrcCalcT<double>*>{ calc }, multithread,
                                   nullptr, &terms );
      std::vector<double> &weights = terms.front();
      double calc_counts = 0.0;
      for( double &w : weights )
      {
        w = std::max( 0.0, w * calc->m_srcVolumetricActivity );   //NaN -> 0
        calc_counts += w;
      }

      SetCounts *set = nullptr;
      for( SetCounts &s : line_counts )
        set = (s.calc->m_lineCache == calc->m_lineCache) ? &s : set;
      if( !set )
      {
        line_counts.push_back( SetCounts{ calc, calc_counts, std::move(weights) } );
        continue;
      }

      assert( set->weights.size() == weights.size() );
      for( size_t j = 0; (j < weights.size()) && (j < set->weights.size()); ++j )
        set->weights[j] += weights[j];
      if( calc_counts > set->calc_counts )
      {
        set->calc = calc;
        set->calc_counts = calc_counts;
      }
    }//for( calculators of the group )
  }//for( line groups )

  double total = 0.0;
  for( const SetCounts &set : line_counts )
  {
    answer.num_lines_in_set += set.weights.size();
    for( const double w : set.weights )
    {
      total += w;
      answer.num_contributing += (w > 0.0);
    }
  }

  // Systematic resampling in the sets' own (low-discrepancy) order: `max_lines` equally spaced draws
  //  through the cumulative counts, so the drawn density follows the contribution.  A total so small
  //  its step underflows to zero draws nothing (and cannot stall the loop).
  const double step = (max_lines > 0) ? (total / static_cast<double>( max_lines )) : 0.0;
  if( !(step > 0.0) || !std::isfinite( step ) )
    return answer;

  double next = 0.5*step, cumulative = 0.0;
  for( const SetCounts &set : line_counts )
  {
    for( size_t j = 0; j < set.weights.size(); ++j )
    {
      cumulative += set.weights[j];
      if( next >= cumulative )
        continue;
      while( next < cumulative )
        next += step;

      VolumetricLineSample::Line line;
      if( line_display_geometry( *set.calc, j, line ) )
        answer.lines.push_back( std::move(line) );
    }//for( lines of the set )
  }//for( line sets emitting at the energy )

  return answer;
}//sampleVolumetricLines(...)


void ShieldingSourceChi2Fcn::setVolumetricLineCount( const int num_lines, const std::vector<double> *params )
{
  if( num_lines <= 0 )
    throw std::runtime_error( "setVolumetricLineCount: the line count must be positive" );
  if( (num_lines == m_volumetricNumLines) && !params )
    return;
  m_volumetricNumLines = num_lines;
  clearDetectorSideRays();
  buildDetectorSideRays( params );
}//setVolumetricLineCount(...)


void ShieldingSourceChi2Fcn::setVolumetricLineSample( const LineSampleParams &sample )
{
  if( sample == m_volumetricLineSample )
    return;
  m_volumetricLineSample = sample;
  clearDetectorSideRays();
  buildDetectorSideRays();
}//setVolumetricLineSample(...)


void ShieldingSourceChi2Fcn::adoptVolumetricLineSets( const ShieldingSourceChi2Fcn &other )
{
  if( this == &other )
    return;

  // Match the line count and replica so the per-evaluation `matches(...)` query lines up with the
  //  adopted cache entries and nothing rebuilds; then share the immutable line sets themselves.
  m_volumetricNumLines = other.m_volumetricNumLines;
  m_volumetricLineSample = other.m_volumetricLineSample;

  std::scoped_lock<std::mutex,std::mutex> lock( m_lineCacheMutex, other.m_lineCacheMutex );
  m_lineCaches = other.m_lineCaches;   //shared_ptr<const VolumetricLineCache> - safe to share
}//adoptVolumetricLineSets(...)


void ShieldingSourceChi2Fcn::clearDetectorSideRays()
{
  {
    std::lock_guard<std::mutex> lock( m_lineCacheMutex );
    m_lineCaches.clear();
  }
  m_pointRays.reset();
  {
    std::lock_guard<std::mutex> lock( m_cascadeCorrMutex );
    m_cascadeCorrCache.clear();   //keyed on chords/AD only - a new detector or distance invalidates it
  }
  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    m_pointFepEffMemo.clear();
    m_pointTotEffMemo.clear();
    m_pointDirMomentsMemo.clear();
  }
}//clearDetectorSideRays()


void ShieldingSourceChi2Fcn::buildDetectorSideRays( const std::vector<double> *params )
{
  clearDetectorSideRays();

  if( !m_volEffResponse )
    return;

  const int ndims = (m_geometry == GeometryType::Spherical) ? 1
                    : ((m_geometry == GeometryType::Rectangular) ? 3 : 2);

  try
  {
    // One line set per volumetric source shell.  Cumulative outer dims of each shell - from the
    //  initial thicknesses, or from `params` (the post-convergence polish rebuilds the sets at the
    //  CONVERGED dimensions, so the hint the proposal is shaped by is the answer, not the start) -
    //  as build_volumetric_calculators accumulates them; generic shieldings have no extent.
    std::array<double,3> outer = { 0.0, 0.0, 0.0 };
    for( size_t i = 0; i < m_initial_shieldings.size(); ++i )
    {
      const ShieldingSourceFitCalc::ShieldingInfo &info = m_initial_shieldings[i];
      if( info.m_isGenericMaterial )
        continue;
      if( params )
      {
        switch( m_geometry )
        {
          case GeometryType::Spherical:
            outer[0] += std::max( 0.0, sphericalThickness_imp<double>( i, *params ) );
            break;
          case GeometryType::CylinderEndOn:
          case GeometryType::CylinderSideOn:
            outer[0] += std::max( 0.0, cylindricalRadiusThickness_imp<double>( i, *params ) );
            outer[1] += std::max( 0.0, cylindricalLengthThickness_imp<double>( i, *params ) );
            break;
          case GeometryType::Rectangular:
            outer[0] += std::max( 0.0, rectangularWidthThickness_imp<double>( i, *params ) );
            outer[1] += std::max( 0.0, rectangularHeightThickness_imp<double>( i, *params ) );
            outer[2] += std::max( 0.0, rectangularDepthThickness_imp<double>( i, *params ) );
            break;
          case GeometryType::NumGeometryType:
            break;
        }
      }else
      {
        for( int d = 0; d < ndims; ++d )
          outer[d] += std::max( 0.0, info.m_dimensions[d] );
      }

      const bool is_source = !traceNuclidesForMaterial(i).empty() || !selfAttenuatingNuclides(i).empty();
      if( is_source )
        volumetricLineCache( i, outer );
    }

    // One ray fan for the point sources: they all sit at the assembly centre (offset by the source
    //  offsets), and the position never moves during a fit, so the SAME rays eps_fep would trace on
    //  every call are traced once here and reused by every energy and evaluation.
    double theta = 0.0, phi = 0.0, true_dist = 0.0;
    pointSourceEvalGeometry( theta, phi, true_dist );

    auto rays = std::make_shared<PointSourceRays>();
    rays->response = m_volEffResponse;
    rays->theta = theta;
    rays->phi = phi;
    rays->dist_from_face_cm = true_dist / PhysicalUnits::cm;
    rays->position_cm = CeeLoUtils::sourcePositionFromFace( m_volEffResponse->descriptor,
                                                            theta, phi, rays->dist_from_face_cm );
    rays->quadrature = m_volEffResponse->make_quadrature( rays->position_cm );
    if( rays->quadrature.rays.empty() )
      throw std::runtime_error( "no ray from the source position reaches the active crystal" );

    // A source beside or behind the detector is attenuated ray by ray (pointFanFepEfficiencies):
    //  each ray's direction in the assembly frame - where the source is the origin - and how far
    //  along it the detector's outside is.
    if( m_extendedScene )
    {
      const DetectorGeomT<double> det = detector_geom_from_config<double>( m_geometry, m_distance,
                                                    0.0, 0.0, m_sourceOffsets[0], m_sourceOffsets[1] );
      double M[3][3];
      detector_frame_rotation( det.axis, 0.0, M );
      const ceelo::ConvexSolid enclosure = detector_enclosure_solid( m_volEffResponse->descriptor,
                                      m_geometry, m_distance, m_sourceOffsets[0], m_sourceOffsets[1] );
      Eigen::Vector3d mean_dir = Eigen::Vector3d::Zero();
      for( const ceelo::KernelRay &kr : rays->quadrature.rays )
      {
        const Eigen::Vector3d dc = kr.dir.cast<double>();
        Eigen::Vector3d da;
        for( int i = 0; i < 3; ++i )
          da[i] = M[i][0]*dc[0] + M[i][1]*dc[1] + M[i][2]*dc[2];
        da.normalize();
        rays->dirs_assembly.push_back( da );
        rays->entry_cm.push_back( ceelo::convex_entry_distance( enclosure, Eigen::Vector3d::Zero(), da ) );
        mean_dir += kr.omega_w * da;
      }
      if( mean_dir.norm() > 0.0 )
        rays->mean_dir_assembly = mean_dir.normalized();
      for( int i = 0; i < 3; ++i )
        for( int j = 0; j < 3; ++j )
          rays->rotation(i,j) = M[i][j];
      rays->enclosure = enclosure;
    }//if( m_extendedScene )

    m_pointRays = rays;
  }catch( std::exception &e )
  {
    // Beside or behind the detector there is no flat-disk answer to fall back to - not at create(),
    //  and not on a later rebuild (the post-fit polish, a new line sample) either.
    if( m_extendedScene )
      throw std::runtime_error( std::string("The detector response could not be traced for a source"
                                            " beside or behind the detector: ") + e.what() );

    // One model per fit: an unbuildable ray set takes BOTH source kinds to flat-disk.
    const bool explicit_request
        = (m_options.volumetric_eff_method != ShieldingSourceFitCalc::VolumetricEffMethod::Auto);
    const std::string why = std::string("the detector-side line sets / point-source ray fan could not"
                                        " be built: ") + e.what();

    clearDetectorSideRays();
    m_volEffResponse.reset();
    m_resolvedVolEffMethod = ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk;

    if( explicit_request )
    {
      m_volEffResolveError = "A near-field detector-efficiency model was requested, but " + why
                             + "; the far-field flat-disk approximation was used instead.";
      m_volEffResolveNote.clear();
    }else
    {
      m_volEffResolveNote = "Auto -> flat-disk (" + why + ")";
    }
  }//try / catch

  assert( (m_resolvedVolEffMethod == ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk) == !m_volEffResponse );
  assert( !m_volEffResponse || m_pointRays );
}//buildDetectorSideRays()


CeeLoUtils::McUseNeeds ShieldingSourceChi2Fcn::detectorUseNeeds( const std::vector<double> &params ) const
{
  double outer[3] = { 0.0, 0.0, 0.0 };
  if( !outerShellDims( params, outer ) )
    outer[0] = outer[1] = outer[2] = 0.0;   //a bare point source
  return detector_use_needs( m_geometry, outer, m_distance, m_sourceOffsets[0], m_sourceOffsets[1],
                             static_cast<bool>( m_cascadeCalc ) );
}//detectorUseNeeds(...)


void ShieldingSourceChi2Fcn::pointSourceEvalGeometry( double &theta, double &phi, double &true_dist ) const
{
  const double offset_r = std::sqrt( m_sourceOffsets[0]*m_sourceOffsets[0]
                                     + m_sourceOffsets[1]*m_sourceOffsets[1] );
  // On the axis this is 0 in front of the face and pi behind it (exactly +0 for D > 0).
  theta = std::atan2( offset_r, m_distance );
  phi = (offset_r > 0.0) ? std::atan2( m_sourceOffsets[1], m_sourceOffsets[0] ) : 0.0;
  true_dist = trueSourceToDetectorDistance();
}//pointSourceEvalGeometry(...)


ShieldingSourceFitCalc::PointEffModel ShieldingSourceChi2Fcn::pointSourceEffModel() const
{
  using ShieldingSourceFitCalc::PointEffModel;

  if( !m_detector || !m_detector->isValid() )
    return PointEffModel::NoDetector;
  if( m_detector->isFixedGeometry() )
    return PointEffModel::FixedGeomIntrinsic;

  // #m_volEffResponse is the single predicate for which model is in play - the same one the
  //  volumetric integrand branches on (DistributedSrcCalcT::eff_response_factor).  An explicit
  //  FlatDisk request, or a DRF nothing better could be built for, leaves it null.
  return m_volEffResponse ? PointEffModel::Response : PointEffModel::FlatDisk;
}//pointSourceEffModel()


const char *ShieldingSourceChi2Fcn::pointEffModelName( const ShieldingSourceFitCalc::PointEffModel model )
{
  using ShieldingSourceFitCalc::PointEffModel;

  switch( model )
  {
    case PointEffModel::NoDetector:          return "none (solid angle of a 1 cm disk)";
    case PointEffModel::FixedGeomIntrinsic:  return "fixed-geometry intrinsic efficiency";
    case PointEffModel::Response:            return "detector response at the source position (near-field & off-axis correct)";
    case PointEffModel::FlatDisk:            return "flat-disk (solid angle x intrinsic efficiency)";
  }//switch( model )

  return "";
}//pointEffModelName(...)


DetectorPeakResponse::EffEval ShieldingSourceChi2Fcn::pointSourceFepEff( const double energy ) const
{
  using ShieldingSourceFitCalc::PointEffModel;
  typedef DetectorPeakResponse::EffEval EffEval;

  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    const auto pos = m_pointFepEffMemo.find( energy );
    if( pos != std::end(m_pointFepEffMemo) )
      return pos->second;
  }

  double theta = 0.0, phi = 0.0, true_dist = 0.0;
  pointSourceEvalGeometry( theta, phi, true_dist );
  const float energy_f = static_cast<float>( energy );

  EffEval answer;
  switch( pointSourceEffModel() )
  {
    case PointEffModel::NoDetector:
      assert( 0 );  //callers keep the no-detector fallback themselves
      answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;
      break;

    case PointEffModel::FixedGeomIntrinsic:
    {
      // The curve IS the answer for a fixed geometry; only its fractional sigma and flag are
      //  borrowed from the Eval.
      answer.value = m_detector->farFieldIntrinsicEfficiency( energy_f );
      const EffEval ev = m_detector->intrinsicEfficiencyEval( energy_f );
      if( ev.value > 0.0 )
      {
        answer.sigma = answer.value * (ev.sigma / ev.value);
        answer.sigmaModel = answer.value * (ev.sigmaModel / ev.value);
      }
      answer.flag = ev.flag;
      break;
    }

    case PointEffModel::Response:
    {
      // Through the fan traced once for this fit (buildDetectorSideRays); the energy is passed as
      //  the double it is, as the fit path always did.
      assert( m_pointRays && (m_pointRays->response == m_volEffResponse) );
      const ceelo::EffResult res = m_volEffResponse->eps_fep_at( energy, m_pointRays->position_cm,
                                                                 m_pointRays->quadrature );
      answer.value = res.value;
      answer.sigma = res.sigma;
      answer.sigmaModel = res.sigma_model;
      answer.flag = DetectorPeakResponse::effFlagFromCeelo( res.flag );

#if( PERFORM_DEVELOPER_CHECKS && !defined(NDEBUG) )
      // The fan traced at creation must give exactly what a fresh query at the position gives.
      //  NDEBUG-gated as well as PERFORM_DEVELOPER_CHECKS-gated: the bare query re-traces the whole
      //  aperture, which is the cost this memo exists to remove, and with `assert` compiled out the
      //  result would be discarded.
      {
        const ceelo::EffResult bare = m_volEffResponse->eps_fep_at( energy, m_pointRays->position_cm );
        assert( std::fabs(bare.value - res.value) <= 1.0e-12*std::max(std::fabs(bare.value), 1.0e-300) );
      }
#endif
      break;
    }

    case PointEffModel::FlatDisk:
    {
      // Intrinsic curve x flat-disk solid angle - the legacy, theta-blind model.  A response the
      //  DRF may carry is deliberately NOT consulted: the model was chosen by name, or nothing
      //  better could be built, and the volumetric sources are on flat-disk for the same reason.
      //  Hence `flatDiskEfficiency` and not `efficiency`, which dispatches to the response.
      //
      // TODO: the flat-disk model has NO uncertainty of its own for being used outside the regime
      //  it can represent, though it is measured badly wrong there: against CeeLo MC truth for a
      //  3"x3" NaI it is 11.5% off on average (19.5% worst) at 15 cm, and 5.8%/14.1% at 30 degrees
      //  off axis (numbers pinned in target/testing/test_MakeDrfEndToEnd.cpp's header).  The sigma
      //  below is only the intrinsic CURVE's own uncertainty; there is a near-field fit warning
      //  (ShieldingSourceFitCalc::check_for_fit_warnings) and a >5-degree NeedsMc flag, but no
      //  uncertainty behind either.  The response path was given exactly this treatment - a
      //  near-field penalty plus a flag, ceelo::model_sigma::near_unmodeled - and the flat-disk
      //  path needs the same before its uncertainties can be called honest.  Deferred 2026-09-13;
      //  it needs an envelope calibrated on a corpus, not a guessed constant.
      answer.value = m_detector->flatDiskEfficiency( energy_f, true_dist );
      const EffEval intr = m_detector->intrinsicEfficiencyEval( energy_f );
      if( intr.value > 0.0 )
      {
        answer.sigma = answer.value * (intr.sigma / intr.value);
        answer.sigmaModel = answer.value * (intr.sigmaModel / intr.value);
      }
      answer.flag = intr.flag;
      if( std::fabs(theta) > 0.087 )   //~5 degrees: the model cannot represent an off-axis source
        answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;
      break;
    }
  }//switch( pointSourceEffModel() )

  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    if( m_pointFepEffMemo.size() >= sm_point_eff_memo_max_entries )
      m_pointFepEffMemo.clear();
    m_pointFepEffMemo.emplace( energy, answer );
  }

  return answer;
}//pointSourceFepEff(...)


DetectorPeakResponse::EffEval ShieldingSourceChi2Fcn::pointSourceTotEff( const double energy ) const
{
  using ShieldingSourceFitCalc::PointEffModel;
  typedef DetectorPeakResponse::EffEval EffEval;

  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    const auto pos = m_pointTotEffMemo.find( energy );
    if( pos != std::end(m_pointTotEffMemo) )
      return pos->second;
  }

  double theta = 0.0, phi = 0.0, true_dist = 0.0;
  pointSourceEvalGeometry( theta, phi, true_dist );
  const float energy_f = static_cast<float>( energy );

  EffEval answer;
  switch( pointSourceEffModel() )
  {
    case PointEffModel::NoDetector:
      assert( 0 );
      answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;
      break;

    case PointEffModel::FixedGeomIntrinsic:
      try
      {
        answer.value = m_detector->totalIntrinsicEfficiency( energy_f );
      }catch( std::exception & )
      {
        answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;  //no total-efficiency information
      }
      break;

    case PointEffModel::Response:
    {
      // The resolved response's own total efficiency - anchored on the DRF's total curve when one
      //  was available to the transfer (CeeLoUtils::totalTransferAnchorForDrf).  With no such curve
      //  a curve-transfer response is `TotEffTier::NotCharacterized` and refuses here (0, NeedsMc):
      //  a measured FEP curve says nothing about peak-to-total, so there is no total to report.
      //  Cascade summing is gated upstream on DetectorPeakResponse::hasAnyTotalEfficiencyInfo(),
      //  which is false for exactly those responses, so a fit does not reach this refusal.
      //  The exception is a response that characterizes no total while the DRF still has one (an
      //  imported grid on a DRF that also carries a legacy total curve): the response's own
      //  full-energy efficiency here times the curves' peak-to-total (as
      //  DetectorPeakResponse::totalEfficiencyEval does), not a silent zero that would turn the
      //  requested cascade correction into a no-op.
      if( !m_volEffResponse->tot_eff.characterized() )
      {
        const double ratio = m_detector->curveTotalToPeak( energy_f );
        const EffEval fep = pointSourceFepEff( energy );
        answer.value = ratio * fep.value;
        answer.sigma = ratio * fep.sigma;
        answer.sigmaModel = ratio * fep.sigmaModel;
        answer.flag = (ratio > 0.0) ? fep.flag : DetectorPeakResponse::EffFlag::NeedsMc;
        break;
      }

      assert( m_pointRays && (m_pointRays->response == m_volEffResponse) );
      const ceelo::EffResult res = m_volEffResponse->eps_total_at( energy, m_pointRays->position_cm,
                                                                   m_pointRays->quadrature );
      answer.value = res.value;
      answer.sigma = res.sigma;
      answer.flag = DetectorPeakResponse::effFlagFromCeelo( res.flag );
      break;
    }

    case PointEffModel::FlatDisk:
    {
      // Flat-disk must be a COARSER model here, never NO model.  `hasTotalEfficiency()` is the
      //  legacy curve alone, while `CascadeSummingCalc::drfHasNeededInfo` admits a DRF whose total
      //  efficiency lives only in its CeeLo response - so gating on the former returned zero for an
      //  MC-characterized DRF, and a zero total efficiency turns a cascade correction the user
      //  asked for into a silent no-op (c_net collapses to 1).  `totalIntrinsicEfficiencyAny`
      //  returns the legacy curve when there is one, so legacy DRFs are unchanged.
      const float tot_intrinsic = m_detector->totalIntrinsicEfficiencyAny( energy_f );
      if( tot_intrinsic > 0.0f )
      {
        const double frac_solid_angle = DetectorPeakResponse::fractionalSolidAngle(
                        m_detector->detectorDiameter(), true_dist + m_detector->detectorSetback() );
        answer.value = frac_solid_angle * tot_intrinsic;
        if( std::fabs(theta) > 0.087 )
          answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;
      }else
      {
        answer.flag = DetectorPeakResponse::EffFlag::NeedsMc;
      }
      break;
    }
  }//switch( pointSourceEffModel() )

  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    if( m_pointTotEffMemo.size() >= sm_point_eff_memo_max_entries )
      m_pointTotEffMemo.clear();
    m_pointTotEffMemo.emplace( energy, answer );
  }

  return answer;
}//pointSourceTotEff(...)


bool ShieldingSourceChi2Fcn::pointSourceDirectionMoments( const double energy, const bool fep,
                                                          ceelo::DirectionMoments &moments ) const
{
  using ShieldingSourceFitCalc::PointEffModel;

  switch( pointSourceEffModel() )
  {
    case PointEffModel::NoDetector:
    case PointEffModel::FixedGeomIntrinsic:
      return false;

    case PointEffModel::FlatDisk:
    {
      // The cone the flat-disk solid angle is (pointSourceFepEff's theta-blind model).
      double theta = 0.0, phi = 0.0, true_dist = 0.0;
      pointSourceEvalGeometry( theta, phi, true_dist );
      moments = ceelo::DirectionMoments::flat_disk( 0.5*m_detector->detectorDiameter(),
                                                    true_dist + m_detector->detectorSetback() );
      return true;
    }

    case PointEffModel::Response:
      break;
  }//switch( pointSourceEffModel() )

  const std::pair<double,bool> key( energy, fep );
  {
    std::lock_guard<std::mutex> lock( m_pointEffMutex );
    const auto pos = m_pointDirMomentsMemo.find( key );
    if( pos != std::end(m_pointDirMomentsMemo) )
    {
      moments = pos->second;
      return true;
    }
  }

  // The ray fan pointSourceFepEff/pointSourceTotEff evaluate with.
  assert( m_pointRays && (m_pointRays->response == m_volEffResponse) );
  if( !m_pointRays || !m_pointRays->response
      || !CascadeSummingCalc::responseDirectionMoments( *m_pointRays->response, m_pointRays->quadrature,
                                                        energy, fep, moments ) )
    return false;

  std::lock_guard<std::mutex> lock( m_pointEffMutex );
  if( m_pointDirMomentsMemo.size() >= sm_point_eff_memo_max_entries )
    m_pointDirMomentsMemo.clear();
  m_pointDirMomentsMemo.emplace( key, moments );
  return true;
}//pointSourceDirectionMoments(...)


void ShieldingSourceChi2Fcn::reportCompletedEval( const double chi2, const std::vector<double> &params ) const
{
  if( m_isFitting && m_guiUpdateInfo )
    m_guiUpdateInfo->completed_eval( chi2, params );
}


double ShieldingSourceChi2Fcn::DoEval( const std::vector<double> &x ) const
{
  const CalcStatus cancelCode = m_cancel->load();
  switch( cancelCode )
  {
    case ShieldingSourceChi2Fcn::CalcStatus::NotCanceled:
      // Keep going
      break;
      
    case ShieldingSourceChi2Fcn::CalcStatus::UserCanceled:
    case ShieldingSourceChi2Fcn::CalcStatus::Timeout:
    case ShieldingSourceChi2Fcn::CalcStatus::CanceledNoUpdate:
      throw CancelException( cancelCode );
      break;
  }//switch( cancelCode )

  try
  {
    // Check we're not being passed total non-sense here
    for( size_t i = 0; i < x.size(); ++i )
    {
      if( IsNan(x[i]) || IsInf(x[i]) )
      {
        throw runtime_error( "Invalid parameter (" + std::to_string(i) + ", "
                            + std::to_string(x[i]) + ") passed to chi2 fit fcn" );
      }
    }//for( size_t i = 0; i < x.size(); ++i )
    
    if( m_mixtureCache.size() > sm_maxMixtureCacheSize )
      m_mixtureCache.clear();
    
    const vector<PeakResultPlotInfo> chi2s
                          = energy_chi_contributions( x, {}, m_mixtureCache );
    double chi2 = 0.0;
    
    const size_t npoints = chi2s.size();
    for( size_t i = 0; i < npoints; ++i )
      chi2 += pow( chi2s[i].numSigmaOff, 2.0 );
    
    if( m_isFitting && m_guiUpdateInfo )
      m_guiUpdateInfo->completed_eval( chi2, x );
    
    //cout << "Returning chi2=" << chi2 << " for {" ;
    //for( size_t i = 0; i < x.size(); ++i )
    //  cout << (i ? "," : "") << x[i];
    //cout << "}" << endl;
    
    return chi2;
  }catch(...)
  {
  }

  return std::numeric_limits<double>::max();
}//double DoEval( const std::vector<double> &x ) const


namespace
{
//Would c++11 lambdas be awesome?
bool first_lessthan( const pair<double,double> &lhs, const pair<double,double> &rhs )
{
  return lhs.first < rhs.first;
}

}


std::vector<std::pair<double,double>>::const_iterator ShieldingSourceChi2Fcn::nearestClusterWindow(
                                        const double energy,
                                        const std::vector<std::pair<double,double>> &energie_widths,
                                        const double cluster_sigma )
{
  if( energie_widths.empty() )
    return energie_widths.end();

  const pair<double,double> epair( energy, 0.0 );
  vector< pair<double,double> >::const_iterator epos
                  = lower_bound( energie_widths.begin(), energie_widths.end(), epair, &first_lessthan );

  if( (cluster_sigma <= 0.0) && ((epos == energie_widths.end()) || (epos->first != energy)) )  //queezy double compare
    return energie_widths.end();

  if( epos == energie_widths.end() )
  {
    //energy is larger than the largest window energy
    if( (energy - energie_widths.back().first) > (energie_widths.back().second*cluster_sigma) )
      return energie_widths.end();
    --epos;
  }else if( (epos == energie_widths.begin()) && (epos->first != energy) ) //queezy double compare
  {
    //energy is less than the smallest window energy
    if( (epos->first - energy) > (epos->second*cluster_sigma) )
      return energie_widths.end();
  }else if( epos->first != energy )
  {
    //see if the nearest windows are close enough; if so, assign to the closest (in its own sigmas)
    const double next_width = epos->second;
    const double next_energy = epos->first;
    const double prev_width = (epos-1)->second;
    const double prev_energy = (epos-1)->first;

    const double prev_sigma = (energy - prev_energy) / prev_width;
    const double next_sigma = (next_energy - energy) / next_width;

    if( (prev_sigma < next_sigma) && (prev_sigma < cluster_sigma) )
      --epos;
    else if( !(next_sigma < cluster_sigma) )
      return energie_widths.end();
  }//if / else

  return epos;
}//nearestClusterWindow(...)


//ToDo: add ability to give summary about 
void ShieldingSourceChi2Fcn::cluster_peak_activities( std::map<double,double> &energy_count_map,
                                                           const std::vector< pair<double,double> > &energie_widths,
                                                           SandiaDecay::NuclideMixture &mixture,
                                                           const double act,
                                                           const double age,
                                                           const double photopeakClusterSigma,
                                                           const double energyToCluster,
                                                           const bool accountForDecayDuringMeas,
                                                           const double measDuration,
                                                           vector<PeakDetail> *log_info )
{
  typedef pair<double,double> DoublePair;

  if( energie_widths.empty() )
    return;
  
  if( energy_count_map.empty() )
  {
    for( const DoublePair &dp : energie_widths )
      energy_count_map[dp.first] = 0.0;
  }//if( energy_count_map.empty() )

  if( mixture.numInitialNuclides() != 1 )
    throw runtime_error( "ShieldingSourceChi2Fcn::cluster_peak_activities():"
                         " passed in mixture must have exactly one parent nuclide" );
  const SandiaDecay::Nuclide *nuclide = mixture.initialNuclide(0);
  assert( nuclide );
  if( !nuclide )
    throw std::logic_error( "nullptr nuc" );
  
  // We'll calculate our gammas differently if we are correcting for decays during the measurement 
  //  or not.
  //  We will only fill the `non_decay_cor_gammas` if we are correcting for decays during
  //  measurement, and we are creating log info (we only use non-corrected gammas to record
  //  the correction factor in the log).
  vector<SandiaDecay::EnergyRatePair> gammas, non_decay_cor_gammas;
  
  assert( !accountForDecayDuringMeas || (measDuration > 0.0) );  //This could happen, I guess if foreground real-time is zero, but it shouldnt, so I'll leave this assert in to check for things.
  
  if( accountForDecayDuringMeas && (measDuration > 0.0) && !IsNan(measDuration) && !IsInf(measDuration) )
  {
    gammas = decay_during_meas_corrected_gammas( mixture, age, measDuration );
    
    // We will only use non-decay-corrected gammas if we are logging information
    if( log_info )
      non_decay_cor_gammas = mixture.photons( age, SandiaDecay::NuclideMixture::OrderByEnergy );
  }else
  {
    gammas = mixture.photons( age, SandiaDecay::NuclideMixture::OrderByEnergy );
  }//if( accountForDecayDuringMeas ) / else
  
  
  //The problem we have is that 'gammas' have the activity of the original
  //  parent ('nuclide') decreased by agining by 'age', however we want the
  //  parent to have 'sm_activityUnits' activity at 'age', so we we'll add a
  //  correction factor.
  const double age_sf = sm_activityUnits / mixture.activity(age, nuclide);
  
#if( PERFORM_DEVELOPER_CHECKS )
  double old_way_age_sf = 1.0;
  const vector<SandiaDecay::NuclideActivityPair> aged_activities
                                                      = mixture.activity( age );

  for( const SandiaDecay::NuclideActivityPair &red : aged_activities )
  {
    if( red.nuclide == nuclide )
    {
      assert( fabs(mixture.activity(age, nuclide) - red.activity) < 0.001*red.activity );
      
      old_way_age_sf = 1.0*sm_activityUnits / red.activity;
      break;
    }
  }//for( size_t i = 0; i < aged_activities.size(); ++i )
  
  assert( fabs(old_way_age_sf - age_sf) < 0.0001*old_way_age_sf );
#endif //#if( PERFORM_DEVELOPER_CHECKS )
  
  for( const SandiaDecay::EnergyRatePair &aep : gammas )
  {
    const vector< pair<double,double> >::const_iterator epos
                = nearestClusterWindow( aep.energy, energie_widths, photopeakClusterSigma );
    if( epos == energie_widths.end() )
      continue;

    if( energyToCluster > 0.0 )
    {
      const double dist = fabs((energyToCluster - epos->first) / epos->second);
      if( dist > photopeakClusterSigma )
        continue;
    }//if( energyToCluster > 0.0 )

    
    const double energy = epos->first;

    if( energy_count_map.count( energy ) == 0 )
    {
      stringstream msg;
      msg << "There is a programming logic error in "
             "ShieldingSourceChi2Fcn::cluster_peak_activities(...)"
             " which is keeping this activity/shielding fit from happening "
             "(place a) - please complain to Will Johnson about this";
      passMessage( msg.str(), WarningWidget::WarningMsgHigh );
      throw std::runtime_error( msg.str() );
    }//if( energy_count_map.count( energy ) == 0 )

//    cerr << "Letting " << mixture.initialNuclide(0)->symbol << " contribute "
//         << (aep.numPerSecond * act * age_sf / sm_activityUnits) << " counts to "
//         << energy << " keV" << endl;
    
    const double contribution = aep.numPerSecond * act * age_sf / sm_activityUnits;
    energy_count_map[energy] += contribution;
    
    if( log_info )
    {
      assert( mixture.numInitialNuclides() == 1 );
      const SandiaDecay::Nuclide * const nuc = mixture.initialNuclide(0);
      assert( nuc );
      
      auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const PeakDetail &p ) {
        return (p.decayParticleEnergy == energy);
      });
      
      assert( pos != end(*log_info) );
      if( pos != end(*log_info) )
      {
        PeakDetailSrc src;
        src.nuclide = nuc;
        src.energy = aep.energy;
        src.br = age_sf * aep.numPerSecond / sm_activityUnits;
        src.cpsAtSource = contribution*PhysicalUnits::second;
        src.age = age;
        src.calcActivity = act;
        src.decayCorrection = 0.0;
          
        if( !non_decay_cor_gammas.empty() )
        {
          //Find same-energy gamma, and get correction factor
          const auto non_corr_pos = std::find_if( begin(non_decay_cor_gammas), end(non_decay_cor_gammas),
                                                 [&aep]( const SandiaDecay::EnergyRatePair &v ) {
            return fabs(v.energy - aep.energy) < 0.00001;
          });
          
          assert( non_corr_pos != end(non_decay_cor_gammas) );
          if( non_corr_pos != end(non_decay_cor_gammas) )
            src.decayCorrection = aep.numPerSecond / non_corr_pos->numPerSecond;
        }//if( we are correcting for decays during measurement )
        
        // Note: we are only partually filling out the `PeakDetailSrc` object here; we will pick up the rest
        //       later, but this means we have to be careful to not rely on any of the member variables, notably:
        /*
        src.isTraceSource = false;
        src.traceSourceType = TraceActivityType::NumTraceActivityType;
        src.isSelfAttenSource = false;
        src.countsAtSource = 0.0;
        src.ageUncert = 0.0;
        src.activity = 0.0;
        src.activityUncert = 0.0;
        src.displayActivity = 0.0;
        src.displayActivityUncert = 0.0;
        src.massFraction = 0.0;
        src.massFractionUncert = 0.0;
        src.isFittingMassFraction = false;
        */
        
        pos->m_sources.push_back( src );
      }//if( pos != end(*log_info) )
    }//if( log_info )
    
  }//for( const SandiaDecay::AbundanceEnergyPair &aep : gammas )
/*
  cout << "For " << nuclide->symbol << " unshielded " << endl;
  for( EnergyCountMap::value_type &energy_count : energy_count_map )
    cout << "\t" << energy_count.first << "kev br="
         << energy_count.second/act
         << " rate=" << energy_count.second*PhysicalUnits::second << "/s"
         << endl;
*/
}//cluster_peak_activities(...)


vector<PeakResultPlotInfo> ShieldingSourceChi2Fcn::expected_observed_chis(
                                           const std::vector<PeakDef> &peaks,
                                           const std::vector<PeakDef> &backPeaks,
                                           const std::map<double,double> &energy_count_map,
                                           vector<GammaInteractionCalc::PeakDetail> *log_info,
                                           const std::vector<double> *eff_frac_uncerts,
                                           const std::vector<std::pair<double,DetectorPeakResponse::EffFlag>> *eff_flags,
                                           const std::vector<double> *eff_frac_uncerts_model,
                                           const std::vector<double> *random_sum_in_counts )
{
  size_t included_peak_index = 0;  //parallels #includedPeakEnergies ordering
  assert( !random_sum_in_counts || (random_sum_in_counts->size() == peaks.size()) );

  typedef map<double,double> EnergyCountMap;

  //Go through and match the predicted number of counts to the observed number
  //  of counts and get the chi2.
  //Note that matching between expected and observed peaks is done via energy
  //  which make me a bit queasy for some reason
  vector<PeakResultPlotInfo> answer;

  for( size_t peak_index = 0; peak_index < peaks.size(); ++peak_index )
  {
    const PeakDef &peak = peaks[peak_index];
    if( !peakHasModelEntry( peak ) )
      continue;
    
    const double energy = peak.gammaParticleEnergy();
    
    double observed_counts = peak.peakArea();
    double observed_uncertainty = peak.peakAreaUncert();
    const BackgroundOverlap back_overlap = overlapping_background( peak, backPeaks );
    const double backCounts = back_overlap.counts, backUncert2 = back_overlap.uncert2;

    if( energy_count_map.count(energy) == 0 )
    {
      stringstream msg;
      msg << "There is a programming logic error in "
             "ShieldingSourceChi2Fcn::expected_observed_chis(...)"
             " which is keeping this activity/shielding fit from happening "
             "(place b) - please complain to Will Johnson about this";
      passMessage( msg.str(), WarningWidget::WarningMsgHigh );
      throw std::runtime_error( msg.str() );
    }//if( energy_count_map.count( energy ) == 0 )

    // Sum the contributions the caller accumulated into `energy_count_map`.  Since the volumetric
    //  contributions now come from the same templated model the fit minimizes, this IS the fit's
    //  prediction - there is no second forward model to reconcile against.
    double expected_counts = 0.0;
    for( const EnergyCountMap::value_type &energy_count : energy_count_map )
    {
      const double sigma = peak.gausPeak() ? peak.sigma() : 0.25*peak.roiWidth();
      if( fabs(energy_count.first-energy) < (0.1*sigma) )  //XXX - in principle we have already clustered phootpopeaks, and could just quicly access the energies
        expected_counts += energy_count.second;
    }

    // The counts the source nuclides give (what is apportioned among them below), and the random
    //  sums from other peaks' photons.
    const double source_counts = expected_counts;
    const double sum_in_counts = (random_sum_in_counts && (peak_index < random_sum_in_counts->size()))
                                 ? (*random_sum_in_counts)[peak_index] : 0.0;
    expected_counts += sum_in_counts;


    if( backCounts > 0.0 )
    {
      // Background peak area and uncertainty have already been live-time normalized to foreground
      //  when set in `setBackgroundPeaks(...)`.
      observed_counts -= backCounts;
      observed_uncertainty = sqrt( observed_uncertainty*observed_uncertainty + backUncert2 );
    }

    // Detector-efficiency uncertainty (see the header comment): inflate the
    //  denominator so the displayed chi matches the GLS-whitened fit.
    double eff_frac_uncert = 0.0, eff_frac_uncert_model = 0.0;
    if( eff_frac_uncerts && (included_peak_index < eff_frac_uncerts->size()) )
      eff_frac_uncert = (*eff_frac_uncerts)[included_peak_index];
    if( eff_frac_uncerts_model && (included_peak_index < eff_frac_uncerts_model->size()) )
      eff_frac_uncert_model = (*eff_frac_uncerts_model)[included_peak_index];

    DetectorPeakResponse::EffFlag eff_flag = DetectorPeakResponse::EffFlag::Ok;
    if( eff_flags && (included_peak_index < eff_flags->size()) )
      eff_flag = (*eff_flags)[included_peak_index].second;

    ++included_peak_index;
    
    // Marginal pull: the per-peak denominator is sqrt(Sigma_ii) of the SAME covariance the
    //  (correlated) fit minimizes - Sigma = diag(stat^2) + diag(exp).C_efffrac.diag(exp), see
    //  `compute_efficiency_whitening`.  The correlated efficiency term is a normalization uncertainty
    //  on the MODEL prediction, so it scales with the expected counts, not the observed: scaling it
    //  by the measured data is Peelle's Pertinent Puzzle and biases the pull (and the fit)
    //  systematically low.  This is still a genuine per-peak (marginal) sigma - unlike a GLS whitened
    //  residual, which mixes peaks in Cholesky order and so cannot be read as "how far off is THIS
    //  peak" (nor fed to ShieldSourcePullTrend's pull-vs-energy diagnostic).
    if( eff_frac_uncert > 0.0 )
    {
      const double eff_uncert = expected_counts * eff_frac_uncert;
      observed_uncertainty = sqrt( observed_uncertainty*observed_uncertainty
                                   + eff_uncert*eff_uncert );
    }
    
    const double chi = (observed_counts - expected_counts) / observed_uncertainty;
    const double scale = observed_counts / expected_counts;
    const double scale_uncert = observed_uncertainty / expected_counts;
    
    PeakResultPlotInfo peak_info;
    peak_info.energy = energy;
    peak_info.numSigmaOff = chi;
    peak_info.observedOverExpected = scale;
    peak_info.peakColor = peak.lineColor();
    peak_info.observedOverExpectedUncert = scale_uncert;
    peak_info.foregroundCounts = peak.peakArea();
    peak_info.foregroundUncert = peak.peakAreaUncert();
    peak_info.observedCounts = observed_counts;
    peak_info.observedUncert = observed_uncertainty;
    peak_info.expectedCounts = expected_counts;
    peak_info.backgroundCounts = backCounts;
    peak_info.backgroundUncert = sqrt( backUncert2 );
    peak_info.randomSumInCounts = sum_in_counts;
    peak_info.isSumPeak = peak.isSumPeak();
    answer.push_back( peak_info );

    if( log_info )
    {
      try
      {
        const double energy = peak.gammaParticleEnergy();
        const double peak_mean = peak.mean();

        auto pos = std::find_if( begin(*log_info), end(*log_info),
                                [energy,peak_mean]( const GammaInteractionCalc::PeakDetail &val ) {
          //return energy == val.decayParticleEnergy;
          return peak_mean == val.energy;
        });
        
        assert( pos != end(*log_info) );
        
        if( pos != end(*log_info) )
        {
          GammaInteractionCalc::PeakDetail &log_peak = *pos;

          assert( log_peak.energy == peak.mean() );  //This will not be strictly true if the same particle is assigned to multiple peaks
          assert( log_peak.decayParticleEnergy == peak.gammaParticleEnergy() );
          assert( (peak.type() != PeakDef::GaussianDefined) || (log_peak.fwhm == peak.fwhm()) );
          assert( log_peak.counts == peak.peakArea() );
          assert( log_peak.countsUncert == peak.peakAreaUncert() );
          
          log_peak.expectedCounts = expected_counts;
          log_peak.observedCounts = observed_counts;
          log_peak.observedUncert = observed_uncertainty;
          log_peak.drfEffFracUncert = eff_frac_uncert;
          log_peak.drfEffFracUncertModel = eff_frac_uncert_model;
          log_peak.drfEffFlag = eff_flag;
          
          log_peak.numSigmaOff = chi;
          log_peak.observedOverExpected = scale;
          log_peak.observedOverExpectedUncert = scale_uncert;
          log_peak.randomSumInCounts = sum_in_counts;
          if( log_peak.isSumPeak )
            log_peak.sumLineCounts = std::max( 0.0, source_counts - log_peak.sumCascadeCounts );
          
          //log_peak.modelInto4Pi = ;
          //log_peak.modelInto4PiCps = ;
          
          if( backCounts > 0 )
          {
            log_peak.backgroundCounts = backCounts;
            log_peak.backgroundCountsUncert = sqrt( backUncert2 );
          }
          
          double totalAtSourceCounts = 0.0;
          for( const PeakDetailSrc &psrc : log_peak.m_sources )
            totalAtSourceCounts += psrc.countsAtSource;
          
          for( PeakDetailSrc &psrc : log_peak.m_sources )
          {
            const double src_counts = source_counts * psrc.countsAtSource / totalAtSourceCounts;
            psrc.modelContribToPeak = src_counts;
          }
        }//if( pos != end(*log_info) )
      }catch( std::exception & )
      {
        assert( 0 );
      }
    }//if( log_info )
  }//for( const PeakDef &peak : m_peaks )


  return answer;
}//expected_observed_chis(...)


vector< pair<double,double> > ShieldingSourceChi2Fcn::observedPeakEnergyWidths( const std::vector<PeakDef> &peaks )
{
  //Populate energy_count_map keys for the energies of interest (so we dont have
  //  to compute quantites for all photopeak energies, which would be really
  //  inefficint)
  vector< pair<double,double> > energie_widths;
  for( const PeakDef &peak : peaks )
  {
    try
    {
      const double energy = peak.gammaParticleEnergy();
      const double sigma = peak.gausPeak() ? peak.sigma() : 0.25*peak.roiWidth();
      energie_widths.push_back( make_pair( energy, sigma ) );
    }catch( std::exception & )
    {
      cerr << "ShieldingSourceChi2Fcn::observedPeakEnergyWidths(...)\n\tIssue here" << endl;
    }
  }//for( const PeakDef &peak : peaks )

  sort( energie_widths.begin(), energie_widths.end(), &first_lessthan );

  return energie_widths;
}//observedPeakEnergyWidths()



  
void ShieldingSourceChi2Fcn::setBackgroundPeaks( const std::vector<PeakDef> &peaks,
                                                const double liveTime,
                                                const double scale_factor )
{
  const double scale = background_peak_scale( scale_factor, m_liveTime, liveTime );
  m_backgroundPeakScale = scale;

  vector<double> skipped_energies;
  m_backgroundPeaks = scale_background_peaks( peaks, scale, &skipped_energies );

  for( const double energy : skipped_energies )
  {
    stringstream msg;
    msg << "The non-gaussian background peak at " << energy << " keV "
        << " will not be used for background peak area subtraction;"
        << " non-gaussian peaks may be supported for this in the future";
    passMessage( msg.str(), WarningWidget::WarningMsgHigh );
  }//for( const double energy : skipped_energies )
}//void setBackgroundPeaks(...)
  
  
vector<PeakResultPlotInfo>
       ShieldingSourceChi2Fcn::energy_chi_contributions( const std::vector<double> &x,
                                                        const std::vector<double> &error_params,
                                         ShieldingSourceChi2Fcn::NucMixtureCache &mixturecache,
                                         std::vector<GammaInteractionCalc::PeakDetail> *log_info ) const
{
  //XXX - this function compares a lot of doubles, and this always makes me
  //      queezy - this should be checked on!
  typedef map<double,double> EnergyCountMap;

  // Make sure attenuate_for_air isnt set for fixed geometry DRFs
  assert( !m_options.attenuate_for_air || !m_detector || !m_detector->isFixedGeometry() );

  // Empty error_params is a supported caller state (no uncertainties available yet - every use of
  //  them below is guarded on it); a WRONG-SIZED one is not.
  assert( !log_info || error_params.empty() || (x.size() == error_params.size()) );
  
//  cerr << "energy_chi_contributions: vals={ ";
//  for( size_t i = 0; i < x.size(); ++i )
//    cerr << x[i] << ", ";
//  cerr << "}; size=" << x.size() << endl;
  
  if( log_info )
  {
    log_info->resize( m_peaks.size() );
    
    for( size_t i = 0; i < m_peaks.size(); ++i )
    {
      const PeakDef &peak = m_peaks[i];
      
      try
      {
        GammaInteractionCalc::PeakDetail &log_peak = (*log_info)[i];
        
        log_peak.energy = peak.mean();
        log_peak.decayParticleEnergy = peak.gammaParticleEnergy();
        if( peak.type() == PeakDef::GaussianDefined )
        {
          log_peak.fwhm = peak.fwhm();
        }
        
        log_peak.counts = peak.peakArea();
        log_peak.countsUncert = peak.peakAreaUncert();
        
        log_peak.liveTime = m_liveTime / PhysicalUnits::second;
        log_peak.cps = log_peak.counts / m_liveTime;
        log_peak.cpsUncert = log_peak.countsUncert / m_liveTime;
        
        if( peak.parentNuclide() )
          log_peak.assignedNuclide = peak.m_parentNuclide->symbol;
        else if( peak.xrayElement() )
          log_peak.assignedNuclide = peak.xrayElement()->name;
        else if( peak.reaction() )
          log_peak.assignedNuclide = peak.reaction()->name();
        else if( peak.isSumPeak() )
        {
          const std::array<float,2> energies = peak.sumPeakEnergies();
          log_peak.isSumPeak = true;
          log_peak.sumEnergies[0] = energies[0];
          log_peak.sumEnergies[1] = energies[1];
          log_peak.assignedNuclide = peak.sourceName().empty() ? string("Sum")
                                                                : (peak.sourceName() + " sum");
        }else
        {
          assert( 0 );
          log_peak.assignedNuclide = "null";
        }
      }catch( std::exception & )
      {
        assert( 0 );
      }
    }//for( const PeakDef &peak : m_peaks )
  }//if( log_info )
  
  
  EnergyCountMap energy_count_map;
  const vector<pair<double,double> > energie_widths = observedPeakEnergyWidths( m_peaks );

  // Seed a zero-count entry for every fit-peak energy so peak coverage is
  //  independent of which source types contribute.  The point-source path seeds
  //  these implicitly (cluster_peak_activities does so while the map is empty),
  //  but a fit whose only sources are volumetric (trace/self-attenuating) can
  //  produce no calculators - and hence no keys - when their activity is zero at
  //  an evaluation point (e.g. a trace source started at zero activity).  Without
  //  this, energy_count_map would be empty and expected_observed_chis() would
  //  throw its "place b" logic error, aborting the fit.
  for( const pair<double,double> &ew : energie_widths )
    energy_count_map[ew.first] = 0.0;

  // Cascade-summing: per-nuclide local cluster maps, corrected then merged
  //  (see the templated path in expected_peak_counts_imp for the details).
  const PointSrcAttenContext<double> cascade_atten_ctx = m_cascadeCalc
                  ? pointSourceAttenContext<double>( x ) : PointSrcAttenContext<double>{};

  // Detected rates of the cascade sums into the sum peaks; see expected_peak_counts_imp.
  EnergyCountMap cascade_sum_rates;
  std::set<const SandiaDecay::Nuclide *> cascade_sums_done;

  // For the log: per line (energy_count_map key), its sources' contributions with and without the
  //  cascade-summing correction, so the log reports the multiplier the line's counts carry - each
  //  source's multiplier weighted by its uncorrected contribution, an uncorrected source counting as
  //  1.  Point sources accumulate as source rates and are converted to detected rates (one factor per
  //  line) once their efficiency is applied; volumetric sources then add detected rates.
  //  The total-to-peak efficiency ratio (PeakDetail::cascadeTotalToPeak) is weighted the same way.
  struct CascadeLogSums
  {
    double corrected = 0.0;
    double uncorrected = 0.0;
    double summing_in = 0.0;   //the summing-in part of `corrected`
    bool applied = false;      //some source of the line was corrected
    double tp_weighted = 0.0;  //sum of `uncorrected` x total-to-peak
    bool tp_unknown = false;   //a source of the line has no total-to-peak
  };
  map<double,CascadeLogSums> cascade_log_sums;

  // The point sources' total-to-peak, for the log: the cascade engine's own efficiency functors.
  std::unique_ptr<PointCascadeFunctors<double>> log_point_functors;
  const auto point_total_to_peak = [&]( const double energy ) -> double {
    if( !m_detector || !m_detector->isValid() )
      return 0.0;
    if( !log_point_functors )
      log_point_functors = std::make_unique<PointCascadeFunctors<double>>( pointCascadeFunctors( cascade_atten_ctx ) );
    const double fep = log_point_functors->fep( energy );
    return (fep > 0.0) ? (log_point_functors->tot( energy ) / fep) : 0.0;
  };
  
  auto cluster_one_nuclide = [&]( const SandiaDecay::Nuclide *nuclide, const double act,
                                  const double thisage, const double energyToCluster,
                                  ShieldingSourceChi2Fcn::NucMixtureCache &mixcache ){
    if( !m_cascadeCalc )
    {
      cluster_peak_activities( energy_count_map, energie_widths,
                               mixcache[nuclide], act, thisage,
                               m_options.photopeak_cluster_sigma, energyToCluster,
                               m_options.account_for_decay_during_meas, m_realTime,
                               log_info );
      return;
    }

    const bool want_sums = !m_sumPeakWindows.empty() && cascade_sums_done.insert( nuclide ).second;

    EnergyCountMap nuc_map, nuc_sums;
    cluster_peak_activities( nuc_map, energie_widths,
                             mixcache[nuclide], act, thisage,
                             m_options.photopeak_cluster_sigma, energyToCluster,
                             m_options.account_for_decay_during_meas, m_realTime,
                             log_info );
    const EnergyCountMap nuc_uncorrected = log_info ? nuc_map : EnergyCountMap{};
    map<double,double> corrected_lines;  //line -> the summing-in part of its multiplier
    applyCascadeToClusterMap( nuc_map, nuclide, thisage, cascade_atten_ctx,
                              log_info ? &corrected_lines : nullptr, want_sums ? &nuc_sums : nullptr );
    for( const EnergyCountMap::value_type &ec : nuc_map )
      energy_count_map[ec.first] += ec.second;

    for( const EnergyCountMap::value_type &ec : nuc_uncorrected )
    {
      CascadeLogSums &sums = cascade_log_sums[ec.first];
      sums.uncorrected += ec.second;
      sums.corrected += nuc_map[ec.first];
      const map<double,double>::const_iterator line_pos = corrected_lines.find( ec.first );
      if( line_pos != end(corrected_lines) )
      {
        sums.applied = true;
        sums.summing_in += ec.second * line_pos->second;
      }

      if( ec.second > 0.0 )
      {
        const double tp = point_total_to_peak( ec.first );
        sums.tp_weighted += ec.second * tp;
        sums.tp_unknown = (sums.tp_unknown || !(tp > 0.0));
      }
    }//for( const EnergyCountMap::value_type &ec : nuc_uncorrected )
    const double meas_avg = m_options.account_for_decay_during_meas
                              ? decayDuringMeasurementFactor( nuclide, m_realTime ) : 1.0;
    for( const EnergyCountMap::value_type &ec : nuc_sums )
      cascade_sum_rates[ec.first] += act * ec.second * meas_avg;
  };//cluster_one_nuclide
  
  if( m_options.multiple_nucs_contribute_to_peaks )
  {
    //Get the number of source gammas from each nuclide
    for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
    {
      if( isVolumetricSource(nuclide) )
        continue;
      
      const double act = activity( nuclide, x );
      const double thisage = age( nuclide, x );
      
      //{
      //  static std::mutex s_debug_mutex;
      //  std::lock_guard<std::mutex> lock( s_debug_mutex );
      //  cout << "\tActivity of " << nuclide->symbol << " is "
      //       << PhysicalUnits::printToBestActivityUnits(act)
      //       << " with age " << PhysicalUnits::printToBestTimeUnits(thisage) << endl;
      //}
      
      
      if( mixturecache.find(nuclide) == mixturecache.end() )
        mixturecache[nuclide].addNuclideByActivity( nuclide, sm_activityUnits );
      
      cluster_one_nuclide( nuclide, act, thisage, -1.0, mixturecache );
    }//for( const SandiaDecay::Nuclide *nuclide : m_nuclides )
  }else
  {
    for( const PeakDef &peak : m_peaks )
    {
      const SandiaDecay::Nuclide *nuclide = peak.parentNuclide();
      const SandiaDecay::RadParticle *particle = peak.decayParticle();
      
      if( !nuclide
          || (!particle && (peak.sourceGammaType() != PeakDef::AnnihilationGamma))
          || isVolumetricSource(nuclide) )
        continue;
      
      const double act = activity( nuclide, x );
      const double thisage = age( nuclide, x );
      
      if( mixturecache.find(nuclide) == mixturecache.end() )
        mixturecache[nuclide].addNuclideByActivity( nuclide, sm_activityUnits );
      
      const float energy = peak.gammaParticleEnergy();
      cluster_one_nuclide( nuclide, act, thisage, energy, mixturecache );
    }//for( const PeakDef &peak : m_peaks )
  }//if( m_options.multiple_nucs_contribute_to_peaks )

  //Propagate the gammas through each material - note we are using the fit peak
  //  mean here, and not the (pre-cluster) photopeak energy.
  //The attenuation is along the ray from the assembly center to the (possibly
  //  off-axis) detector; on-axis the per-layer chord is exactly the layer thickness.
  const double trueDist = trueSourceToDetectorDistance();

  // Same detector placement and same chord helper the templated driver uses
  //  (#expected_peak_counts_imp, and the double instantiation in #compute_effective_shielding), so
  //  the Minuit and Ceres paths cannot drift.  detector_geom_from_config reproduces exactly the
  //  {-offset_x,-offset_y,distance} (side-on: {distance,-offset_x,-offset_y}) position this used to
  //  build by hand.  The radius/setback are unused by #center_ray_exit_distance - passed only so the
  //  call sites read identically.
  const double det_radius_pt = (m_detector ? 0.5*m_detector->detectorDiameter() : 0.5*PhysicalUnits::cm);
  const double det_setback_pt = (m_detector ? m_detector->detectorSetback() : 0.0);
  const DetectorGeomT<double> det_geom_pt = detector_geom_from_config<double>( m_geometry, m_distance,
                                      det_radius_pt, det_setback_pt,
                                      m_sourceOffsets[0], m_sourceOffsets[1] );

  std::array<double,3> cumulative_dims_pt = { 0.0, 0.0, 0.0 };
  double shield_outer_rad = 0.0;  //distance along the ray to the outer shielding surface
  const bool use_point_fan = usePointFan();
  const size_t nMaterials = m_initial_shieldings.size();
  
  for( size_t materialN = 0; materialN < nMaterials; ++materialN )
  {
    std::function<double(double)> att_coef_fcn;
    const ShieldingSourceFitCalc::ShieldingInfo &shielding = m_initial_shieldings[materialN];
    const shared_ptr<const Material> &material = shielding.m_material;

    if( !material )
    {
      // Generic material here.
      
      double atomic_number = atomicNumber( materialN, x );
      double areal_density = arealDensity( materialN, x );
      
      // Even though we always set AD and AN limits on the parameters when creating them in
      //  ShieldingSourceDisplay::shieldingFitnessFcn(...), sometimes Minuit will go (way!) outside
      //  those bounds, and then everything becomes wack - so we'll clamp the values of AN/AD.
      if( atomic_number < MassAttenuation::sm_min_xs_atomic_number )
        atomic_number = MassAttenuation::sm_min_xs_atomic_number;
      if( atomic_number > MassAttenuation::sm_max_xs_atomic_number )
        atomic_number = MassAttenuation::sm_max_xs_atomic_number;
      
      const double ad_in_gcm2 = areal_density * PhysicalUnits::cm2 / PhysicalUnits::g;
      if( ad_in_gcm2 < 0.0 )
        areal_density = 0.0;
      if( ad_in_gcm2 > sm_max_areal_density_g_cm2 )
        areal_density = sm_max_areal_density_g_cm2*PhysicalUnits::g/PhysicalUnits::cm2;
  
      att_coef_fcn = [atomic_number, areal_density]( const double energy ){
        return transmition_coefficient_generic( atomic_number, areal_density, energy );
      };
    }else
    {
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          cumulative_dims_pt[0] += sphericalThickness(materialN,x);
          break;

        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          cumulative_dims_pt[0] += cylindricalRadiusThickness(materialN,x);
          cumulative_dims_pt[1] += cylindricalLengthThickness(materialN,x);
          break;

        case GeometryType::Rectangular:
          cumulative_dims_pt[0] += rectangularWidthThickness(materialN,x);
          cumulative_dims_pt[1] += rectangularHeightThickness(materialN,x);
          cumulative_dims_pt[2] += rectangularDepthThickness(materialN,x);
          break;

        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )

      // #center_ray_exit_distance handles the degenerate cases exactly, so no dimension nudging is
      //  needed here: a zero transverse dimension leaves the along-ray dimension setting the chord,
      //  where the old inline switch had to fake a 1e-6 mm box for the rectangular case and got a
      //  spurious *zero* chord from the cylinder intersector when either cylinder dimension vanished.
      double exit_dist = center_ray_exit_distance( m_geometry, cumulative_dims_pt, det_geom_pt );

      // A shielding layer can't attenuate past where the detector sits; cap a degenerate
      //  over-thick layer at the detector (keeps the chord and the air gap physical).
      if( !(m_detector && m_detector->isFixedGeometry()) && (exit_dist > trueDist) )  //no distance for fixed geometry
        exit_dist = trueDist;
      const double thickness = exit_dist - shield_outer_rad;  //chord through this layer
      shield_outer_rad = exit_dist;

      // The fit's coefficient (see pointLayerOpticalDepth), not plain mu, so the reported expected
      //  counts and per-shield factors are what the fit minimised.
      att_coef_fcn = [this, mat = material.get(), thickness, &energie_widths]( const double energy ){
        return pointLayerOpticalDepth( mat, energy, thickness, energie_widths );
      };
    }//if( generic material ) / else

/*
    //Uncomment out this section if you want to print out the transmission
    //  coefficients
    cout << "On material " << materialN << endl;
    for( EnergyCountMap::value_type &energy_count : energy_count_map )
    {
      //adxs is in
      double adxs = transmition_length_coefficient( material, energy_count.first );
      adxs /= material->density;
      adxs *= PhysicalUnits::gram / PhysicalUnits::cm2;
      cout << energy_count.first << ", " << adxs << endl;
    }//for( EnergyCountMap::value_type &energy_count : energy_count_map )
*/

    assert( att_coef_fcn );

    if( log_info )
    {
      for( EnergyCountMap::value_type &energy_count : energy_count_map )
      {
        if( energy_count.second <= 0.0 )
          continue;
       
        const double energy = energy_count.first;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        
        assert( pos != end(*log_info) );
        
        if( pos != end(*log_info) )
        {
          const double f = exp( -1.0 * att_coef_fcn( energy_count.first ) );
          pos->m_attenuations.resize( nMaterials, 0.0 );
          pos->m_attenuations[materialN] = f;
          pos->m_totalAttenFactor *= f;
          pos->m_totalShieldAttenFactor *= f;
        }
      }//for( EnergyCountMap::value_type &energy_count : energy_count_map )
    }//if( log_info )
    
    // Note: only non-volumetric sources are included in `energy_count_map`.  A source beside or
    //  behind the detector is attenuated ray by ray instead (pointFanFepEfficiencies, below); the
    //  central-ray factors logged above then only describe the shells.
    if( !use_point_fan )
    {
      for( EnergyCountMap::value_type &energy_count : energy_count_map )
      {
        const double energy = energy_count.first;
        const double frac = exp( -1.0 * att_coef_fcn( energy ) );

        energy_count.second *= frac;
      }
    }
  }//for( int materialN = 0; materialN < nMaterials; ++materialN )

  const double air_dist = std::max( 0.0, trueDist - shield_outer_rad );
  if( m_options.attenuate_for_air && (!m_detector || !m_detector->isFixedGeometry()) && !use_point_fan )
  {
    for( EnergyCountMap::value_type &energy_count : energy_count_map )
    {
      const double coef = transmission_length_coefficient_air( energy_count.first );
      const double atten = exp( -1.0 * coef * air_dist );
      energy_count.second *= atten;
      
      if( log_info )
      {
        const double energy = energy_count.first;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        assert( pos != end(*log_info) );
        if( pos != end(*log_info) )
        {
          pos->m_airAttenFactor = atten;
          pos->m_totalAttenFactor *= atten;
        }
      }//if( log_info )
    }//for( EnergyCountMap::value_type &energy_count : energy_count_map )
  }//if( m_options.attenuate_for_air )
  
  
  //Fold in the detector response
  if( use_point_fan )
  {
    // Beside or behind the detector: shields, air and detector together, ray by ray - the same
    //  function the fit uses.  The logged detector efficiency is the unshielded one at the source
    //  position, and the total attenuation what the shields and air take off it.
    vector<double> energies;
    for( const EnergyCountMap::value_type &energy_count : energy_count_map )
      energies.push_back( energy_count.first );
    const vector<double> effs = pointFanFepEfficiencies( x, energies, energie_widths );
    size_t index = 0;
    for( EnergyCountMap::value_type &energy_count : energy_count_map )
    {
      const double eff = effs[index++];
      if( log_info )
      {
        const double energy = energy_count.first;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        assert( pos != end(*log_info) );
        if( pos != end(*log_info) )
        {
          const double bare = pointSourceFepEff( energy ).value;
          pos->detEff = bare;
          pos->detSolidAngle = 1.0;
          pos->detIntrinsicEff = bare;
          pos->m_airAttenFactor = 1.0;
          pos->m_totalShieldAttenFactor = (bare > 0.0) ? (eff / bare) : 0.0;
          pos->m_totalAttenFactor = pos->m_totalShieldAttenFactor;
        }
      }//if( log_info )
      energy_count.second *= eff;
    }
  }else if( m_detector && m_detector->isValid() )
  {
    for( EnergyCountMap::value_type &energy_count : energy_count_map )
    {
      // The one rule for a point source's efficiency - the same call, model and geometry the fit
      //  path uses (see pointSourceFepEff), so the displayed prediction cannot drift from the fit.
      const double eff = pointSourceFepEff( energy_count.first ).value;

      if( log_info )
      {
        const double energy = energy_count.first;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        
        assert( pos != end(*log_info) );
        
        if( pos != end(*log_info) )
        {
          // The solid angle of the crystal the model placed, and the intrinsic efficiency that
          //  leaves - so the two multiply to `eff` (for the flat-disk model, the curve exactly).
          double crys_diam = 0.0, crys_setback = 0.0;
          modelCrystalPlacement( crys_diam, crys_setback );
          const double solid_angle = m_detector->isFixedGeometry() ? 1.0
                         : DetectorPeakResponse::fractionalSolidAngle( crys_diam, trueDist + crys_setback );
          pos->detEff = eff;
          pos->detSolidAngle = solid_angle;
          pos->detIntrinsicEff = (solid_angle > 0.0) ? (eff / solid_angle) : 0.0;
        }
      }//if( log_info )
      
      energy_count.second *= eff;
    }//for( EnergyCountMap::value_type &energy_count : energy_count_map )
  }else 
  {
    const double detDiam = 1.0 * PhysicalUnits::cm;
    const double r = 0.5 * detDiam;
    const double D = trueDist;
    const double fracAngle = 0.5*(1.0 - (D/sqrt(D*D+r*r)));
    for( EnergyCountMap::value_type &energy_count : energy_count_map )
      energy_count.second *= fracAngle;

    if( log_info )
    {
      for( EnergyCountMap::value_type &energy_count : energy_count_map )
      {
        const double energy = energy_count.first;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        
        assert( pos != end(*log_info) );
        
        if( pos != end(*log_info) )
        {
          pos->detEff = 1.0;
          pos->detIntrinsicEff = 1.0;
          pos->detSolidAngle = 1.0;
        }
      }//for( EnergyCountMap::value_type &energy_count : energy_count_map )
    }//if( log_info )
  }//if( m_detector && m_detector->isValid() ) / else


  //This is where contributions from self-attenuating and trace sources are calculated.
  //
  // Built by the SAME templated builder the fit uses (`build_volumetric_calculators`), rather than a
  //  second, double-only model.  There used to be a hand-maintained duplicate here; it had drifted -
  //  most visibly, it had no cascade-summing support at all, so a cascade-corrected volumetric fit
  //  disagreed with its own displayed prediction.  One model cannot drift from itself.
  std::vector<std::unique_ptr<DistributedSrcCalcT<double>>> calculators
                     = build_volumetric_calculators<double>( x, mixturecache, energie_widths, log_info,
                                                             VolumetricCalcSet::LinesAndPureSums );

  // energy_count_map holds just the point sources' detected rates so far: bring their cascade-log
  //  sums from source rates to those.
  for( pair<const double,CascadeLogSums> &line : cascade_log_sums )
  {
    CascadeLogSums &sums = line.second;
    const EnergyCountMap::const_iterator pos = energy_count_map.find( line.first );
    const double detected = (pos != end(energy_count_map)) ? pos->second : 0.0;
    const double to_detected = (sums.corrected > 0.0) ? (detected / sums.corrected) : 0.0;
    sums.corrected *= to_detected;
    sums.uncorrected *= to_detected;
    sums.summing_in *= to_detected;
    sums.tp_weighted *= to_detected;
  }//for( pair<const double,CascadeLogSums> &line : cascade_log_sums )


  if( calculators.size() )
  {
    // For the log, also the cascade-summing correction each calculator applied - accumulated in the
    //  same integration.
    vector<VolumetricCascadeLog> cascade_logs;
    integrate_volumetric_calculators<double>( calculators, m_options.multithread_self_atten,
                                              log_info ? &cascade_logs : nullptr );

    for( size_t calc_index = 0; calc_index < calculators.size(); ++calc_index )
    {
      const unique_ptr<DistributedSrcCalcT<double>> &calculator = calculators[calc_index];
      const double contrib = volumetricCalculatorRate( *calculator );

      // A source's pure cascade sums into a sum window: not a line, so nothing for the log.
      if( calculator->m_cascadePureSumTol > 0.0 )
      {
        cascade_sum_rates[calculator->m_energy] += contrib;
        continue;
      }

      if( energy_count_map.find( calculator->m_energy ) != energy_count_map.end() )
      {
//        cerr << "Adding " << contrib << " to energy " << calculator->m_energy
//             << ", calculator->integral=" << calculator->integral
//             << ", calculator->m_srcVolumetricActivity=" << calculator->m_srcVolumetricActivity
//             << endl;
        energy_count_map[calculator->m_energy] += contrib;
      }else
      {
//        cerr << "Setting " << contrib*m_liveTime << " counts to energy " << calculator->energy
//             << " for thickness=" << calculator->m_dimensionsTransLenAndType[calculator->m_materialIndex].first[0] / PhysicalUnits::cm
//             << " cm" << endl;
        energy_count_map[calculator->m_energy] = contrib;
      }

      if( log_info )
      {
        // This source's share of its line's cascade-log sums (its multiplier is the mean over its volume).
        CascadeLogSums &sums = cascade_log_sums[calculator->m_energy];
        const VolumetricCascadeLog &cascade = cascade_logs[calc_index];
        double uncorrected = contrib;
        if( cascade.applied && (cascade.net_mult > 0.0) )
        {
          uncorrected = contrib / cascade.net_mult;
          sums.applied = true;
          sums.summing_in += uncorrected * cascade.summing_in;
        }
        sums.corrected += contrib;
        sums.uncorrected += uncorrected;
        if( uncorrected > 0.0 )
        {
          sums.tp_weighted += uncorrected * cascade.total_to_peak;
          sums.tp_unknown = (sums.tp_unknown || !(cascade.total_to_peak > 0.0));
        }
      }//if( log_info )
      
      if( log_info )
      {
        const double energy = calculator->m_energy;
        auto pos = std::find_if( begin(*log_info), end(*log_info), [energy]( const GammaInteractionCalc::PeakDetail &val ) {
          return energy == val.decayParticleEnergy;
        });
        
        assert( pos != end(*log_info) );

        if( pos != end(*log_info) )
        {
          GammaInteractionCalc::PeakDetail &peak = *pos;
         
          // If a volumetric source, we need to update the CPS of the source, to be from per volume, to total
          //  The trick is here we only want to correct each quantity once... which should be the case.
          const double volume = volumeOfMaterial(calculator->m_materialIndex, x);
          for( PeakDetailSrc &src : peak.m_sources )
          {
            const bool isTrace = isTraceSource(src.nuclide);         //note: `src.isTraceSource` is not filled out yet
            const bool isSelfAtten = isSelfAttenSource(src.nuclide);// note: `src.isSelfAttenSource` is not filled out yet
            
            if( (isTrace || isSelfAtten) && (src.nuclide == calculator->m_nuclide) )
            {
              if( !calculator->m_isInSituExponential )
              {
                // Variant 2 (m_normalizeByVolume) already carries the total activity in
                //  cpsAtSource (actPerVol = act), so don't multiply by the volume again.
                if( !calculator->m_normalizeByVolume )
                {
                  src.cpsAtSource *= volume;
                  src.countsAtSource *= volume;
                }
              }else
              {
                // The activity is per unit EMITTING AREA (the table at TraceActivityType), and
                //  cpsAtSource carries it un-multiplied, so each geometry supplies its own area to
                //  make a total emission rate.  Under variant 2 the depth normalisation is already
                //  in the integrand, so only the area is needed.
                const size_t mat_index = calculator->m_materialIndex;
                const double L = relaxationLength(src.nuclide);
                const double sa = inSituEmittingArea( mat_index, x );

                // Variant 2 folds 1/norm into the integrand, so cpsAtSource is already per-area
                //  (un-divided by norm); only the emitting area is needed.  Variants 0/1 still
                //  need the depth integral.
                double norm = 1.0;
                if( !calculator->m_normalizeByVolume )
                {
                  switch( m_geometry )
                  {
                    case GeometryType::Spherical:
                    {
                      const double R = sphericalThickness(mat_index, x);
                      norm = 4*PhysicalUnits::pi * L * (L*L*(2 - 2*exp(-R/L)) - 2*L*R + R*R);
                      break;
                    }
                    case GeometryType::CylinderSideOn:
                    {
                      const double R = cylindricalRadiusThickness(mat_index, x);
                      norm = 2 * L * PhysicalUnits::pi * (L*(exp(-R/L) - 1) + R);
                      break;
                    }
                    case GeometryType::CylinderEndOn:
                    {
                      const double R = 2.0 * cylindricalLengthThickness(mat_index, x);
                      norm = L * (1.0 - exp(-R / L) );
                      break;
                    }
                    case GeometryType::Rectangular:
                    {
                      const double R = 2.0 * rectangularDepthThickness(mat_index, x);
                      norm = L * (1.0 - exp(-R / L) );
                      break;
                    }
                    case GeometryType::NumGeometryType:
                      assert( 0 );
                      break;
                  }//switch( m_geometry )
                }//if( !m_normalizeByVolume )

                src.cpsAtSource *= (sa * norm);
                src.countsAtSource *= (sa * norm);
              }//if( !calculator->m_isInSituExponential ) / else
            }//if( (src.isTraceSource || src.isSelfAttenSource) && (src.nuclide == calculator->m_nuclide) )
          }//for( PeakDetailSrc &src : peak.m_sources )
          
          PeakDetail::VolumeSrc src;
          src.trace = isTraceSource( calculator->m_nuclide );
          // Variant 2 normalizes the integral by vol and carries the total activity; un-normalize
          //  the reported integral and recover the per-volume activity so the report (and
          //  averageEfficiencyPerSourceGamma) matches variants 0/1.  (Exponential keeps its own
          //  per-area diagnostic above.)
          const bool unnormVol = (calculator->m_normalizeByVolume && !calculator->m_isInSituExponential);
          src.integral = unnormVol ? (calculator->integral * volume) : calculator->integral;
          src.volume = volume;
          // Counts per gamma EMITTED.  A uniform source emits per unit volume, so the integral is
          //  divided by the volume; an in-situ exponential source emits per unit EMITTING AREA (the
          //  contract at TraceActivityType) and its integral carries that area, so it is divided by
          //  the area instead.  Dividing by the volume there under-reports the efficiency by
          //  area/volume and drives m_totalAttenFactor above 1, which silently disables the
          //  shielding pull-trend diagnosis downstream.
          src.averageEfficiencyPerSourceGamma = calculator->m_isInSituExponential
                          ? (src.integral / inSituEmittingArea( calculator->m_materialIndex, x ))
                          : (src.integral / src.volume);
          src.srcVolumetricActivity = unnormVol ? (calculator->m_srcVolumetricActivity / volume)
                                                : calculator->m_srcVolumetricActivity;
          src.inSituExponential = calculator->m_isInSituExponential;
          src.inSituRelaxationLength = calculator->m_inSituRelaxationLength;
          src.detIntrinsicEff = 1.0;
          if( m_detector && m_detector->isValid() )
            src.detIntrinsicEff = m_detector->farFieldIntrinsicEfficiency( calculator->m_energy );
          src.sourceName = calculator->m_nuclide ? calculator->m_nuclide->symbol : string("null");
          
          
          peak.m_airAttenFactor = 1.0;
          if( m_options.attenuate_for_air )
          {
            const double coef = transmission_length_coefficient_air( peak.energy );
            peak.m_airAttenFactor = exp( -1.0 * coef * air_dist );
          }
              
          // The absolute efficiency the integration folded in, from the SAME model it used: with a
          //  response, the integrand carried the absolute per-element efficiency, so the reference is
          //  that response at the assembly centre; on flat-disk the integrand carried the solid angle
          //  only (intrinsic folded in afterwards).  Dividing the integral by its own model's
          //  efficiency is what leaves a pure attenuation factor either way - dividing an absolute
          //  integral by a bare solid angle used to leave an intrinsic-efficiency factor behind.
          //  Both at the true (offset-aware) distance from the assembly centre, as the point sources
          //  are evaluated.
          double det_intrinsic = 1.0, det_total_eff = 1.0, det_solid_angle = 1.0;
          if( m_detector && m_detector->isValid() )
          {
            const double true_dist = trueSourceToDetectorDistance();
            det_intrinsic = m_detector->farFieldIntrinsicEfficiency( peak.energy );
            if( calculator->m_effResponse )
            {
              det_total_eff = pointSourceFepEff( peak.energy ).value;

              // The response's own crystal, so `detSolidAngle` is a solid angle and the intrinsic
              //  is what is left of the response's efficiency at this distance.
              double crys_diam = 0.0, crys_setback = 0.0;
              modelCrystalPlacement( crys_diam, crys_setback );
              det_solid_angle = DetectorPeakResponse::fractionalSolidAngle( crys_diam, true_dist + crys_setback );
              det_intrinsic = (det_solid_angle > 0.0) ? (det_total_eff / det_solid_angle) : 0.0;
            }else
            {
              // `flatDiskEfficiency`, not `efficiency`: `detSolidAngle` below is this divided by
              //  the intrinsic efficiency, so it is only a solid angle while both come from the
              //  flat-disk model - which is the model this branch's integrand used.
              det_total_eff = m_detector->isFixedGeometry() ? det_intrinsic
                                                            : m_detector->flatDiskEfficiency( peak.energy, true_dist );
              det_solid_angle = det_total_eff / det_intrinsic;
            }
          }//if( m_detector && m_detector->isValid() )
          const double model_eff = calculator->m_effResponse ? det_total_eff : det_solid_angle;
          peak.detIntrinsicEff = det_intrinsic;
          peak.detEff = det_total_eff;
          peak.detSolidAngle = det_solid_angle;
          peak.m_totalAttenFactor = src.averageEfficiencyPerSourceGamma / model_eff;
          peak.m_totalShieldAttenFactor = peak.m_totalAttenFactor / peak.m_airAttenFactor;
          
          peak.m_volumetric_srcs.push_back( std::move(src) );
        }//if( pos != end(*log_info) )
      }//if( log_info )
    }//for( loop over calculators )
  }//if( calculators.size() )

  
  // The log's cascade-summing fields: the multiplier each line's counts carry, over all its sources.
  if( log_info )
  {
    for( const pair<const double,CascadeLogSums> &line : cascade_log_sums )
    {
      const CascadeLogSums &sums = line.second;
      if( !(sums.uncorrected > 0.0) )
        continue;

      for( GammaInteractionCalc::PeakDetail &log_peak : *log_info )
      {
        if( log_peak.decayParticleEnergy != line.first )
          continue;
        if( !sums.tp_unknown )
          log_peak.cascadeTotalToPeak = sums.tp_weighted / sums.uncorrected;
        if( !sums.applied )
          continue;
        log_peak.cascadeCorrApplied = true;
        log_peak.cascadeNetMult = sums.corrected / sums.uncorrected;
        log_peak.cascadeSummingIn = sums.summing_in / sums.uncorrected;
        log_peak.cascadeSummingOut = log_peak.cascadeNetMult - log_peak.cascadeSummingIn;
      }//for( GammaInteractionCalc::PeakDetail &log_peak : *log_info )
    }//for( const pair<const double,CascadeLogSums> &line : cascade_log_sums )
  }//if( log_info )

  //Account for live time
  for( EnergyCountMap::value_type &energy_count : energy_count_map )
    energy_count.second *= m_liveTime;

  // The cascade sums into the sum peaks (not the extra `cascade_sum_windows`, which have no peak),
  //  and the random-summing loss of every peak - exactly as in #expected_peak_counts_imp.
  for( const EnergyCountMap::value_type &ec : cascade_sum_rates )
  {
    const EnergyCountMap::iterator pos = energy_count_map.find( ec.first );
    if( pos != end(energy_count_map) )
      pos->second += ec.second * m_liveTime;
  }

  const double tau = randomSumTime( x );
  const double tau_n = m_randomSum ? SumPeakUtils::pileup_tau_true_rate( tau * m_randomSumTotalRate ) : 0.0;
  const double loss_mult = std::exp( -2.0 * tau_n );
  for( EnergyCountMap::value_type &energy_count : energy_count_map )
    energy_count.second *= loss_mult;

  vector<double> random_sum_in_counts;
  if( m_randomSum )
  {
    const double sum_in_factor = SumPeakUtils::pileup_sum_in_factor( tau_n );
    for( const double k : m_randomSumK )
      random_sum_in_counts.push_back( tau * sum_in_factor * k );
  }

  if( log_info )
  {
    for( size_t i = 0; i < m_peaks.size(); ++i )
    {
      GammaInteractionCalc::PeakDetail &log_peak = (*log_info)[i];
      if( m_randomSum )
      {
        log_peak.randomSumCorrApplied = true;
        log_peak.randomSumLossMult = loss_mult;
      }

      const auto pos = cascade_sum_rates.find( m_peaks[i].gammaParticleEnergy() );
      if( log_peak.isSumPeak && (pos != end(cascade_sum_rates)) )
        log_peak.sumCascadeCounts = pos->second * m_liveTime * loss_mult;
    }//for( size_t i = 0; i < m_peaks.size(); ++i )
  }//if( log_info )

  if( log_info )
  {
    const size_t nnucs = numNuclides();
    for( size_t i = 0; i < nnucs; ++i )
    {
      const SandiaDecay::Nuclide * const nuc = nuclide(i);
      assert( nuc );
      if( !nuc )
        continue;
      
      const double activityVal = activity(nuc, x);
      double activityUncertVal = 0.0, massFractionVal = 0.0, massFractionUncertVal = 0.0;
      double ageUncert = 0.0;
      
      if( !error_params.empty() )
      {
        ageUncert = age(nuc, error_params);
        activityUncertVal = activityUncertainty(nuc, x, error_params);
      }
      
      if( isSelfAttenSource(nuc) )
      {
        for( size_t shielding_index = 0; shielding_index < numMaterials(); ++shielding_index )
        {
          const shared_ptr<const Material> mat = material(shielding_index);
          if( !mat )
            continue;

          const vector<const SandiaDecay::Nuclide *> nucs = selfAttenuatingNuclides(shielding_index);
          const auto pos = std::find( begin(nucs), end(nucs), nuc );
          if( pos != end(nucs) )
          {
            massFractionVal = massFractionOfElement(shielding_index, nuc, x);
            if( !error_params.empty() )
              massFractionUncertVal = massFractionOfElementUncertainty(shielding_index, nuc, x, error_params);
          }
        }//for( loop over shielding_index )
      }//if( isSelfAtten )
        
      
      bool foundNuc = false;
      for( GammaInteractionCalc::PeakDetail &p : *log_info )
      {
        for( PeakDetailSrc &psrc : p.m_sources )
        {
          if( psrc.nuclide == nuc )
          {
            foundNuc = true;
            
            psrc.isTraceSource = isTraceSource(nuc);
            if( psrc.isTraceSource )
              psrc.traceSourceType = traceSourceActivityType(nuc);
            psrc.isSelfAttenSource = isSelfAttenSource(nuc);
            //double ShieldingSourceChi2Fcn::relaxationLength(nuc);
            for( size_t i = 0; i < numMaterials(); ++i )
              psrc.isFittingMassFraction |= isVariableMassFraction( i, nuc );
            
            psrc.countsAtSource = psrc.cpsAtSource * m_liveTime;
            //psrc.countsUncert = countsUncert
            psrc.ageUncert = ageUncert;
            //psrc.ageIsFit = ageIsFit
            //psrc.canFitAge = canFitAge
            psrc.activity = activityVal;
            psrc.activityUncert = activityUncertVal;
            psrc.displayActivity = psrc.isTraceSource ? totalActivity(nuc,x) : activityVal;
            psrc.displayActivityUncert = (psrc.isTraceSource && !error_params.empty())
                                          ? totalActivityUncertainty(nuc,x,error_params)
                                          : activityUncertVal;
            psrc.massFraction = massFractionVal;
            psrc.massFractionUncert = massFractionUncertVal;
          }//if( psrc.nuclide == nuc )
        }//for( PeakDetailSrc &psrc : p.m_sources )
      }//for( GammaInteractionCalc::PeakDetail &p : *log_info )
      
      assert( foundNuc );
    }//for( size_t i = 0; i < nnucs; ++i )
  }//if( log_info )
  
  
  // Only state 3 (Likelihood) feeds the efficiency uncertainty into the residuals, so the per-peak
  //  pulls (numSigmaOff) reflect the correlated band and sit coherently off-zero.  States None and
  //  ErrorPropagation leave the pulls statistics-only (straddling zero) - ErrorPropagation widens
  //  only the reported parameter uncertainties, post-fit.
  //  `eff_frac_uncerts_model` is the ad hoc model-envelope part of that same band, so it is
  //  filled on the same terms - reporting a model part of a band the peaks are not carrying
  //  would not be readable (and BatchInfoLog only emits it when the total is non-zero).
  vector<double> eff_frac_uncerts, eff_frac_uncerts_model;
  if( m_options.drf_uncert_method == ShieldingSourceFitCalc::DrfUncertaintyMethod::Likelihood )
    eff_frac_uncerts = peakEffFracUncerts( log_info ? &eff_frac_uncerts_model : nullptr );

  vector<pair<double,DetectorPeakResponse::EffFlag>> eff_flags;
  if( log_info )
    eff_flags = peakDrfEffFlags();


  return expected_observed_chis( m_peaks, m_backgroundPeaks, energy_count_map,
                          log_info,
                          eff_frac_uncerts.empty() ? nullptr : &eff_frac_uncerts,
                          eff_flags.empty() ? nullptr : &eff_flags,
                          eff_frac_uncerts_model.empty() ? nullptr : &eff_frac_uncerts_model,
                          random_sum_in_counts.empty() ? nullptr : &random_sum_in_counts );
}//vector<PeakResultPlotInfo> energy_chi_contributions(...) const


vector<ShieldingSourceChi2Fcn::PointCascadeWindowResult>
      ShieldingSourceChi2Fcn::pointSourceCascadeResults( const std::vector<double> &params,
                                        const SandiaDecay::Nuclide *nuclide,
                                        const std::vector<std::pair<double,double>> &windows,
                                        const bool report_pure_sums ) const
{
  if( !m_cascadeCalc )
    throw runtime_error( "pointSourceCascadeResults: not correcting for cascade summing." );
  if( !m_detector || !m_detector->isValid() )
    throw runtime_error( "pointSourceCascadeResults: no valid detector response." );
  if( !nuclide )
    throw runtime_error( "pointSourceCascadeResults: no nuclide." );

  // The functors #applyCascadeToClusterMap gives the engine (the context must outlive them).
  const PointSrcAttenContext<double> atten_ctx = pointSourceAttenContext<double>( params );
  const PointCascadeFunctors<double> functors = pointCascadeFunctors( atten_ctx );

  vector<ceelo::PeakWindow> engine_windows;
  for( const pair<double,double> &window : windows )
  {
    ceelo::PeakWindow win;
    win.energy_keV = window.first;
    win.tolerance_keV = window.second;
    engine_windows.push_back( win );
  }

  const double nuc_age = age( nuclide, params );
  const vector<ceelo::AnalyticPeakResultT<double>> results
                = m_cascadeCalc->evaluateWindows<double>( nuclide, nuc_age, engine_windows, functors.fep,
                                                          functors.tot, report_pure_sums, functors.moments );
  assert( results.size() == windows.size() );

  const double per_parent = report_pure_sums ? pureSumPerParent( nuclide, nuc_age ) : 0.0;

  vector<PointCascadeWindowResult> answer;
  for( const ceelo::AnalyticPeakResultT<double> &res : results )
  {
    PointCascadeWindowResult result;
    result.energy_keV = res.energy_keV;
    result.found = res.found;
    result.c_out = res.c_out;
    result.c_in = res.c_in;
    result.c_net = res.c_net;
    result.eff_no_summing = res.eff_no_summing;
    result.summing_factor_unc = res.summing_factor_unc;
    result.summing_model_complete = res.summing_model_complete;
    if( report_pure_sums && !res.found )
    {
      result.pure_sum_rate = res.pure_sum_rate * per_parent;
      result.pure_sum_energy_keV = res.pure_sum_energy_keV;
    }

    const double fep = functors.fep( res.energy_keV );
    result.total_to_peak = (fep > 0.0) ? (functors.tot( res.energy_keV ) / fep) : 0.0;

    answer.push_back( result );
  }//for( const ceelo::AnalyticPeakResultT<double> &res : results )

  return answer;
}//pointSourceCascadeResults(...)


vector<ShieldingSourceChi2Fcn::CascadeSumWindowRate>
      ShieldingSourceChi2Fcn::cascadeSumWindowRates( const std::vector<double> &params ) const
{
  if( !m_cascadeCalc || m_sumPeakWindows.empty() || !m_detector || !m_detector->isValid() )
    return {};

  // Summed per (nuclide, window): a self-attenuating nuclide may be in more than one shell.
  map<const SandiaDecay::Nuclide *,map<double,double>> rates;

  // The point sources, exactly as #energy_chi_contributions / #expected_peak_counts_imp.
  const PointSrcAttenContext<double> atten_ctx = pointSourceAttenContext<double>( params );
  for( const SandiaDecay::Nuclide * const nuc : m_nuclides )
  {
    if( isVolumetricSource( nuc ) )
      continue;

    map<double,double> no_lines, sums;
    applyCascadeToClusterMap( no_lines, nuc, age( nuc, params ), atten_ctx, nullptr, &sums );

    const double act = activity( nuc, params );
    const double meas_avg = m_options.account_for_decay_during_meas
                              ? decayDuringMeasurementFactor( nuc, m_realTime ) : 1.0;
    for( const pair<const double,double> &sum : sums )
      rates[nuc][sum.first] += act * sum.second * meas_avg;
  }//for( const SandiaDecay::Nuclide * const nuc : m_nuclides )

  // The volumetric sources: their pure-sum calculators (see DistributedSrcCalcT::m_cascadePureSumTol).
  NucMixtureCache mixturecache;
  const vector<pair<double,double>> energie_widths = observedPeakEnergyWidths( m_peaks );
  const vector<unique_ptr<DistributedSrcCalcT<double>>> calculators
              = build_volumetric_calculators<double>( params, mixturecache, energie_widths, nullptr,
                                                      VolumetricCalcSet::PureSums );
  integrate_volumetric_calculators<double>( calculators, m_options.multithread_self_atten );
  for( const unique_ptr<DistributedSrcCalcT<double>> &calculator : calculators )
  {
    assert( calculator->m_cascadePureSumTol > 0.0 );
    rates[calculator->m_nuclide][calculator->m_energy] += volumetricCalculatorRate( *calculator );
  }

  vector<CascadeSumWindowRate> answer;
  for( const SandiaDecay::Nuclide * const nuc : m_nuclides )
  {
    const auto pos = rates.find( nuc );
    if( pos == end(rates) )
      continue;

    for( const pair<const double,double> &rate : pos->second )
    {
      CascadeSumWindowRate entry;
      entry.nuclide = nuc;
      entry.window_energy = rate.first;
      entry.rate = rate.second;
      answer.push_back( entry );
    }
  }//for( const SandiaDecay::Nuclide * const nuc : m_nuclides )

  return answer;
}//cascadeSumWindowRates(...)

  
void ShieldingSourceChi2Fcn::log_shield_info( const vector<double> &params,
                                              const vector<double> &errors,
                              const vector<ShieldingSourceFitCalc::SourceFitDef> &fit_src_info,
                              vector<ShieldingDetails> &shielding_details ) const
{
  const ShieldingSourceChi2Fcn * const chi2Fcn = this;
  
  try
  {
    double shield_outer_rad = 0.0;
    double outer_dims[3] = { 0.0, 0.0, 0.0 };  //Only filled out `if( log_info != nullptr )`
    
    const GammaInteractionCalc::GeometryType geometry = chi2Fcn->geometry();
    const size_t nMaterials = chi2Fcn->numMaterials();
    
    for( size_t shielding_index = 0; shielding_index < chi2Fcn->numMaterials(); ++shielding_index )
    {
      ShieldingDetails shieldInfo;
      shieldInfo.m_geometry = geometry;
      shieldInfo.m_inner_rad = shield_outer_rad;
      shieldInfo.m_is_generic = chi2Fcn->isGenericMaterial(shielding_index);
      
      if( shieldInfo.m_is_generic )
      {
        const double atomic_number = chi2Fcn->atomicNumber( shielding_index, params );
        const double areal_density = chi2Fcn->arealDensity( shielding_index, params );
        const double ad_in_gcm2 = areal_density * PhysicalUnits::cm2 / PhysicalUnits::g;
        //auto att_coef_fcn = boost::bind( &transmition_coefficient_generic, atomic_number, areal_density, boost::placeholders::_1 );
        
        shieldInfo.m_name = "Generic (an=" + SpecUtils::printCompact(atomic_number,3)
                      + ", ad=" + SpecUtils::printCompact(ad_in_gcm2,4) + ")";
        shieldInfo.m_ad = areal_density;
        shieldInfo.m_an = atomic_number;
        
        shieldInfo.m_thickness = 0.0;
        shieldInfo.m_volume = 0.0;
        shieldInfo.m_volume_uncert = 0.0;
        shieldInfo.m_num_dimensions = 0;
        for( size_t i = 0; i < 3; ++i )
        {
          shieldInfo.m_inner_dimensions[i] = outer_dims[i];
          shieldInfo.m_outer_dimensions[i] = outer_dims[i];
        }
      }else
      {
        const shared_ptr<const Material> material = chi2Fcn->material( shielding_index );
        assert( material );
        if( !material )
          throw std::logic_error( "Unexpected null material" );
        
        double thickness = 0.0;
        double dim_thickness[3] = { 0.0, 0.0, 0.0 }; //Only filled out `if( log_info != nullptr )`
        switch( geometry )
        {
          case GammaInteractionCalc::GeometryType::Spherical:
            thickness = chi2Fcn->sphericalThickness(shielding_index, params);
            dim_thickness[0] = thickness;
            shieldInfo.m_num_dimensions = 1;
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderEndOn:
            thickness = chi2Fcn->cylindricalLengthThickness(shielding_index, params);
            dim_thickness[0] = chi2Fcn->cylindricalRadiusThickness(shielding_index, params);
            dim_thickness[1] = thickness;
            shieldInfo.m_num_dimensions = 2;
            break;
            
          case GammaInteractionCalc::GeometryType::CylinderSideOn:
            thickness = chi2Fcn->cylindricalRadiusThickness(shielding_index, params);
            dim_thickness[0] = thickness;
            dim_thickness[1] = chi2Fcn->cylindricalLengthThickness(shielding_index, params);
            shieldInfo.m_num_dimensions = 2;
            break;
            
          case GammaInteractionCalc::GeometryType::Rectangular:
            thickness = chi2Fcn->rectangularDepthThickness(shielding_index, params);
            dim_thickness[0] = chi2Fcn->rectangularWidthThickness(shielding_index, params);
            dim_thickness[1] = chi2Fcn->rectangularHeightThickness(shielding_index, params);
            dim_thickness[2] = thickness;
            shieldInfo.m_num_dimensions = 3;
            break;
            
          case GammaInteractionCalc::GeometryType::NumGeometryType:
            assert( 0 );
            break;
        }//switch( m_geometry )
        
        
        shieldInfo.m_name = material ? material->name : string("null");
        shieldInfo.m_chemical_formula = material ? material->chemicalFormula() : string("null");
        shieldInfo.m_composition = material ? material_composition_str( *material ) : string();
        shieldInfo.m_density = material ? material->density : 0.0f;
        
        shieldInfo.m_ad = (shieldInfo.m_density * thickness);
        shieldInfo.m_an = material ? material->massWeightedAtomicNumber() : 0.0f;
        shieldInfo.m_thickness = thickness;
        
        for( size_t i = 0; i < 3; ++i )
        {
          shieldInfo.m_inner_dimensions[i] = outer_dims[i];
          outer_dims[i] += dim_thickness[i];
          shieldInfo.m_outer_dimensions[i] = outer_dims[i];
        }
        
        shield_outer_rad += thickness;
        shieldInfo.m_volume = chi2Fcn->volumeOfMaterial( shielding_index, params );
        shieldInfo.m_volume_uncert = chi2Fcn->volumeUncertaintyOfMaterial( static_cast<int>(shielding_index), params, errors );
        
        const vector<const SandiaDecay::Nuclide *> self_atten_nucs = chi2Fcn->selfAttenuatingNuclides( shielding_index );
        
        map<const SandiaDecay::Element *,vector<const SandiaDecay::Nuclide *>> fit_frac_el_to_nucs
            = chi2Fcn->nuclideFittingMassFracFor( shielding_index );
        vector<const SandiaDecay::Nuclide *> fit_frac_nucs;
        for( const auto &el_nucs : fit_frac_el_to_nucs )
        {
          for( const SandiaDecay::Nuclide *nuc : el_nucs.second )
          {
            if( !nuc )
              continue;
            
            fit_frac_nucs.push_back( nuc );
            assert( std::find(begin(self_atten_nucs), end(self_atten_nucs), nuc) != end(self_atten_nucs) );
          }//for( const const SandiaDecay::Nuclide *nuc : el_nucs.second )
        }//for( const auto &el_nucs : fit_frac_el_to_nucs )
        
        
        for( const SandiaDecay::Nuclide *nuc : self_atten_nucs )
        {
          assert( chi2Fcn->isVolumetricSource(nuc) );
          assert( chi2Fcn->isSelfAttenSource(nuc) );
          assert( !chi2Fcn->isTraceSource(nuc) );
          
          ShieldingDetails::SelfAttenComponent comp;
          comp.m_nuclide = nuc;

#ifndef NDEBUG
          const auto src_pos = find_if( begin(fit_src_info), end(fit_src_info),
                  [nuc]( const ShieldingSourceFitCalc::SourceFitDef &info ){
            return info.nuclide == nuc;
          });
          assert( src_pos != end(fit_src_info) );
#endif
          
          const auto fit_pos = std::find(begin(fit_frac_nucs), end(fit_frac_nucs), nuc);
          comp.m_is_fit = (fit_pos != end(fit_frac_nucs));
          
          comp.m_mass_frac = chi2Fcn->massFractionOfElement(shielding_index, nuc, params);
          comp.m_mass_frac_uncert = chi2Fcn->massFractionOfElementUncertainty(shielding_index, nuc, params, errors );
          
          //chi2Fcn->activityOfSelfAttenSource( nuc, params );
          
          shieldInfo.m_mass_fractions.push_back( comp );
        }//for( const SandiaDecay::Nuclide *nuc : self_atten_nucs )
        
        const vector<const SandiaDecay::Nuclide *> trace_srcs = chi2Fcn->traceNuclidesForMaterial( shielding_index );
        
        for( const SandiaDecay::Nuclide *nuc : trace_srcs )
        {
          assert( chi2Fcn->isVolumetricSource(nuc) );
          assert( chi2Fcn->isTraceSource(nuc) );
          assert( !chi2Fcn->isSelfAttenSource(nuc) );
        
          ShieldingDetails::TraceSrcDetail src;
          src.m_nuclide = nuc;
          //src.m_age = chi2Fcn->age( nuc, params );
          src.m_trace_type = chi2Fcn->traceSourceActivityType( nuc );
          src.m_is_exp_dist = (src.m_trace_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution);
          
#ifndef NDEBUG
          const auto src_pos = find_if( begin(fit_src_info), end(fit_src_info),
                  [nuc]( const ShieldingSourceFitCalc::SourceFitDef &info ){
            return info.nuclide == nuc;
          });
          assert( src_pos != end(fit_src_info) );
#endif
          
          if( src.m_is_exp_dist )
            src.m_relaxation_length = chi2Fcn->relaxationLength( nuc );
          
          shieldInfo.m_trace_sources.push_back( src );
        }//for( const SandiaDecay::Nuclide *nuc : trace_srcs )
      }//if( shieldInfo.m_is_generic ) / else
      
      shielding_details.push_back( std::move(shieldInfo) );
    }//for( size_t shielding_index = 0; shielding_index < chi2Fcn->numMaterials(); ++shielding_index )
  
  }catch( std::exception &e )
  {
    throw std::runtime_error( "There was an error and log info about shielding is not be complete: "
                         + string(e.what()) );
  }
}//log_shield_info(...)
  
  
void ShieldingSourceChi2Fcn::log_source_info( const std::vector<double> &params,
                        const std::vector<double> &errors,
                        const vector<ShieldingSourceFitCalc::SourceFitDef> &fit_src_info,
                        std::vector<SourceDetails> &info ) const
{
  const ShieldingSourceChi2Fcn * const chi2Fcn = this;
  
  try
  {
    info.clear();
    
    const size_t nnuc = chi2Fcn->numNuclides();
    for( size_t nucn = 0; nucn < nnuc; ++nucn )
    {
      const SandiaDecay::Nuclide *nuc = chi2Fcn->nuclide( nucn );
      assert( nuc );
      if( !nuc )
        continue;
      
      const auto pos = std::find_if( begin(fit_src_info), end(fit_src_info), [nuc]( const ShieldingSourceFitCalc::SourceFitDef &iso ) {
        return iso.nuclide == nuc;
      });
      
      assert( pos != end(fit_src_info) );
      if( pos == end(fit_src_info) )
        throw runtime_error( "Missing ShieldingSourceFitCalc::SourceFitDef for " + nuc->symbol );
      
      const ShieldingSourceFitCalc::SourceFitDef &fit_info = *pos;
      
      SourceDetails src;
      src.nuclide = nuc;
      src.activity = chi2Fcn->totalActivity( nuc, params );  //Note for trace-sources
      src.activityUncertainty = chi2Fcn->totalActivityUncertainty( nuc, params, errors );
      src.activityIsFit = fit_info.fitActivity;
      src.nuclideMass = (src.activity / nuc->activityPerGram()) * PhysicalUnits::gram;
      src.age = chi2Fcn->age( nuc, params );
      // If isotopes share an age, it is that of one of them that was fit, or not
      const SandiaDecay::Nuclide * const age_nuc = ShieldingSourceFitCalc::age_definer( fit_info );
      const auto age_pos = std::find_if( begin(fit_src_info), end(fit_src_info), [age_nuc]( const ShieldingSourceFitCalc::SourceFitDef &iso ) {
        return iso.nuclide == age_nuc;
      });
      const ShieldingSourceFitCalc::SourceFitDef &age_info = (age_pos != end(fit_src_info)) ? *age_pos : fit_info;
      src.ageUncertainty = chi2Fcn->age( age_info.nuclide, errors );
      src.ageIsSettable = !PeakDef::ageSetNotAllowed( nuc );
      src.ageIsFittable = !PeakDef::ageFitNotAllowed( nuc );
      src.ageIsFit = age_info.fitAge;
      src.ageDefiningNuc = fit_info.ageDefiningNuc;
      src.ageLowerLimit = fit_info.ageLowerLimit;
      src.isTraceSource = chi2Fcn->isTraceSource(nuc);
      if( src.isTraceSource )
      {
        src.traceActivityType = chi2Fcn->traceSourceActivityType(nuc);
        src.traceSrcDisplayAct = chi2Fcn->activity(nuc,params);
        src.traceSrcDisplayActUncertainty = chi2Fcn->activityUncertainty(nuc, params, errors);
        src.traceRelaxationLength = 0.0;

        TraceActivityType traceType = chi2Fcn->traceSourceActivityType(nuc);
        if( traceType == TraceActivityType::ExponentialDistribution )
          src.traceRelaxationLength = chi2Fcn->relaxationLength(nuc);
      }//
      
      src.isSelfAttenSource = chi2Fcn->isSelfAttenSource( nuc );
      if( src.isSelfAttenSource )
      {
        bool found_shield = false;
        for( size_t shielding_index = 0; shielding_index < chi2Fcn->numMaterials(); ++shielding_index )
        {
          const shared_ptr<const Material> mat = chi2Fcn->material(shielding_index);
          if( !mat )
            continue;

          const vector<const SandiaDecay::Nuclide *> nucs = chi2Fcn->selfAttenuatingNuclides(shielding_index);
          const auto pos = std::find( begin(nucs), end(nucs), nuc );
          if( pos != end(nucs) )
          {
            found_shield = true;
            
            src.selfAttenShieldIndex = shielding_index;
            src.selfAttenShieldName = mat->name;
            
            src.isSelfAttenVariableMassFrac = chi2Fcn->isVariableMassFraction(shielding_index, nuc);
            src.selfAttenMassFrac = chi2Fcn->massFractionOfElement(shielding_index, nuc, params);
            src.selfAttenMassFracUncertainty = chi2Fcn->massFractionOfElementUncertainty(shielding_index, nuc, params, errors);
          }
        }//for( loop over shielding_index )
        
        assert( found_shield );
      }//if( src.isSelfAttenSource )
      
      info.push_back( std::move(src) );
    }//for( size_t nucn = 0; nucn < nnuc; ++nucn )
  }catch( std::exception &e )
  {
    throw runtime_error( "There was an error and source information log is not complete: "
                                  + string(e.what()) );
  }//try / catch
}//void log_source_info(...)
  
  
ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::GuiProgressUpdateInfo( const size_t updateFreqMs,
                        std::function<void(size_t, double, double, std::vector<double>)> updater )
  : m_gui_updater( updater ),
  m_update_frequency_ms( updateFreqMs ),
  m_num_fcn_calls( 0 ),
  m_fitStartTime( 0.0 ),
  m_currentTime( 0.0 ),
  m_lastGuiUpdateTime( 0.0 ),
  m_bestChi2( std::numeric_limits<double>::infinity() ),
  m_bestFrozen( false )
{
}


void ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::fitting_starting()
{
  std::lock_guard<std::mutex> scoped_lock( m_mutex );

  m_bestChi2 = std::numeric_limits<double>::max();
  m_num_fcn_calls = 0;
  m_bestParameters.clear();
  m_bestFrozen = false;
  m_lastGuiUpdateTime = SpecUtils::get_wall_time();
  m_fitStartTime = m_lastGuiUpdateTime;
  m_currentTime = m_lastGuiUpdateTime;
}// void GuiProgressUpdateInfo::fitting_starting()


void ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::completed_eval( const double chi2, const std::vector<double> &pars )
{
  size_t num_calls = 0;
  double elapsed_time = 0.0, best_chi2 = 0.0;
  std::vector<double> best_pars;

  {// Begin lock on m_mutex
    std::lock_guard<std::mutex> scoped_lock( m_mutex );

    m_num_fcn_calls += 1;
    if( !m_bestFrozen && (chi2 < m_bestChi2) )
    {
      m_bestChi2 = chi2;
      m_bestParameters = pars;
    }

    m_currentTime = SpecUtils::get_wall_time();
    if( (m_currentTime - m_lastGuiUpdateTime) <= 0.001*m_update_frequency_ms )
      return;

    m_lastGuiUpdateTime = m_currentTime;
    num_calls = m_num_fcn_calls;
    elapsed_time = m_currentTime - m_fitStartTime;
    best_chi2 = m_bestChi2;
    best_pars = m_bestParameters;
  }// End lock on m_mutex

  // Called without the lock, as the updater may evaluate the model (see `fit_model(...)`), and other
  //  threads (e.g., the atomic-number scan) report evaluations through this same object.
  m_gui_updater( num_calls, elapsed_time, best_chi2, std::move(best_pars) );
}//completed_eval(...)


void ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::freeze_best()
{
  std::lock_guard<std::mutex> scoped_lock( m_mutex );
  m_bestFrozen = true;
}//void freeze_best()


size_t ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::numFunctionCallsSoFar()
{
  std::lock_guard<std::mutex> scoped_lock( m_mutex );
  return m_num_fcn_calls;
}

double ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::bestChi2SoFar()
{
  std::lock_guard<std::mutex> scoped_lock( m_mutex );
  return m_bestChi2;
}

std::vector<double> ShieldingSourceChi2Fcn::GuiProgressUpdateInfo::bestParametersSoFar()
{
  std::lock_guard<std::mutex> scoped_lock( m_mutex );
  return m_bestParameters;
}

}//namespace GammaInteractionCalc
