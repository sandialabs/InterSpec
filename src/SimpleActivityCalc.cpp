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
#include <limits>
#include <algorithm>

#include <Wt/Utils.h>
#include <Wt/WMenu.h>
#include <Wt/WText.h>
#include <Wt/WLabel.h>
#include <Wt/WServer.h>
#include <Wt/WCheckBox.h>
#include <Wt/WComboBox.h>
#include <Wt/WLineEdit.h>
#include <Wt/WIOService.h>
#include <Wt/WPushButton.h>
#include <Wt/WContainerWidget.h>
#include <Wt/WRegExpValidator.h>
#include <Wt/WSuggestionPopup.h>

#include "rapidxml/rapidxml.hpp"


#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"

#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/PeakFit_imp.hpp"
#include "InterSpec/AppUtils.h"
#include "InterSpec/DoseCalc.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/AuxWindow.h"
#include "InterSpec/DrfSelect.h"
#include "InterSpec/DrfModifyCalc.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/PeakModel.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/HelpSystem.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/WidgetUtils.h"
#include "InterSpec/InterSpecApp.h"
#include "InterSpec/PeakFitUtils.h"
#include "InterSpec/PeakFitDetPrefs.h"
#include "InterSpec/SimpleDialog.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/PhysicalUnitsLocalized.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/NativeFloatSpinBox.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/ShieldingSelect.h"
#include "InterSpec/SpecMeasManager.h"
#include "InterSpec/UndoRedoManager.h"
#include "InterSpec/UserPreferences.h"
#include "InterSpec/SimpleActivityCalc.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/D3SpectrumDisplayDiv.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/ShieldingSourceFitCalc.h"


#if( USE_QR_CODES )
#include <Wt/Utils.h>
#include "InterSpec/QrCode.h"
#endif

using namespace Wt;
using namespace std;

namespace
{
  /** We will load the scatter table as a static resource; a mechanism is setup to
   to keep the scatter table in memory for a minute after the `SimpleActivityCalc`
   tool destructs, but given it only take 2 or 3 milli-seconds to load on a M1 macbook pro,
   we'll just re-initialize it ever creation of `SimpleActivityCalc`, rather than having the
   asio::timer hanging around - if we ever want to change this, you can enable it with this next #define
   
   Note: the scatter table only takes up about 100 kb of memory.
   */
#define USE_GADRAS_SCATTER_CLEANUP_SCHEDULING 0
  
  std::mutex sm_scatter_mutex;
  bool sm_tried_init_scatter = false;
  shared_ptr<const GadrasShieldScatter> sm_scatter;
#if( USE_GADRAS_SCATTER_CLEANUP_SCHEDULING )
  std::unique_ptr<boost::asio::deadline_timer> sm_cleanup_timer;
#endif

  shared_ptr<const GadrasShieldScatter> get_scatter_table()
  {
    std::lock_guard<std::mutex> lock( sm_scatter_mutex );
    if( sm_tried_init_scatter )
      return sm_scatter;
    
    assert( !sm_scatter );
    
    sm_tried_init_scatter = true;
#if( USE_GADRAS_SCATTER_CLEANUP_SCHEDULING )
    if( sm_cleanup_timer )
    {
      boost::system::error_code ec;
      sm_cleanup_timer->cancel( ec );
      if( ec )
        cerr << "Simple activity calc: error cancelling timer: " << ec.message() << endl;
      sm_cleanup_timer.reset();
    }//if( sm_cleanup_timer )
#endif
    
    try
    {
      const string data = SpecUtils::append_path( InterSpec::staticDataDirectory(), "sandia.shieldscatter.db" );
      sm_scatter = make_shared<GadrasShieldScatter>( data );
    }catch( std::exception &e )
    {
      cerr << "SimpleActivityCalc: Failed to init GADRAS scatter object: " << e.what() << endl;
    }
    return sm_scatter;
  }//shared_ptr<const GadrasShieldScatter> get_scatter_table()
  
  
  void free_scatter_table_worker()
  {
    std::lock_guard<std::mutex> lock( sm_scatter_mutex );
   
#if( USE_GADRAS_SCATTER_CLEANUP_SCHEDULING )
    if( sm_cleanup_timer )
    {
      boost::system::error_code ec;
      sm_cleanup_timer->cancel( ec );
      sm_cleanup_timer.reset();
    }//if( sm_cleanup_timer )
#endif
    
    sm_scatter.reset();
    sm_tried_init_scatter = false;
  }//void free_scatter_table_worker()
  
#if( USE_GADRAS_SCATTER_CLEANUP_SCHEDULING )
  void schedule_scatter_table_free()
  {
    static_assert( 0, "You must implement calling `free_scatter_table_worker()` from the InterSpec class destructor, so the timer wont keep the app from shutting down (I think)" );
    std::lock_guard<std::mutex> lock( sm_scatter_mutex );
    
    if( sm_cleanup_timer )
      return;
    
    WServer * const server = WServer::instance();
    if( !server )
    {
      sm_scatter.reset();
      sm_tried_init_scatter = false;
      return;
    }//if( !server )
    
    WIOService &io = server->ioService();
    sm_cleanup_timer = make_unique<boost::asio::deadline_timer>( io );
    sm_cleanup_timer->expires_from_now( boost::posix_time::seconds(60) );
    sm_cleanup_timer->async_wait( [](const boost::system::error_code &ec){ if(!ec) free_scatter_table_worker(); } );
  }//void schedule_scatter_table_free()
#endif
  
  
  /** The counts in the peak of a self-attenuating sphere, as a function of its radius.
   
   The expected counts go up with the radius, but drop again once the surface gets close to the detector.  So there may be a second,
   meaningless, radius that also gives the counts, which the fit can end up at if it is not started close to the first one.
   */
  class SelfAttenCounts
  {
    const shared_ptr<const GammaInteractionCalc::ShieldingSourceChi2Fcn> m_fcn;
    const double m_distance;
    vector<double> m_parameters;
    size_t m_radius_index;
    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache m_cache;
    
    /** The expected counts, minus the observed ones, and minus `num_sigma` times the uncertainty of these. */
    double excess( const double radius, const double num_sigma )
    {
      m_parameters[m_radius_index] = radius;
      const vector<GammaInteractionCalc::PeakResultPlotInfo> info = m_fcn->energy_chi_contributions( m_parameters, {}, m_cache );
      if( info.size() != 1 )
        throw logic_error( "Unexpected number of peaks for self-attenuating source" );
      return info.front().expectedCounts - info.front().observedCounts - num_sigma*info.front().observedUncert;
    }//excess(...)
    
  public:
    /** @param pars The parameters of `fcn`, of which only the radius is fit. */
    SelfAttenCounts( const shared_ptr<const GammaInteractionCalc::ShieldingSourceChi2Fcn> &fcn,
                     const ShieldingSourceFitCalc::FitParameters &pars, const double distance )
      : m_fcn( fcn ), m_distance( distance ), m_parameters( pars.values() ), m_radius_index( 0 )
    {
      const vector<ShieldingSourceFitCalc::FitParameter> &parameters = pars.parameters();
      const auto radius_pos = std::find_if( begin(parameters), end(parameters),
                                  []( const ShieldingSourceFitCalc::FitParameter &par ){ return !par.is_const; } );
      assert( (radius_pos != end(parameters)) && (pars.numVariable() == 1) );
      if( radius_pos == end(parameters) )
        throw logic_error( "Radius of self-attenuating source is not being fit" );
      m_radius_index = radius_pos - begin(parameters);
    }
    
    /** Two radii, between which the expected counts first get to the observed ones plus `num_sigma` times their uncertainty: the first gives
     less, or is zero, and the second at least as many.  Both are zero if no sphere that fits in front of the detector gives that many.
     */
    pair<double,double> radius_range( const double num_sigma )
    {
      const double max_radius = 0.9999*m_distance;
      
      // Double the radius, and then halve the distance of the surface to the detector, until there are enough counts, or they drop again
      double before_prev = 0.0, prev = 0.0, prev_excess = -std::numeric_limits<double>::infinity(), radius = 0.1*PhysicalUnits::mm;
      for( ; radius < max_radius; radius = ((radius < 0.25*m_distance) ? 2.0*radius : 0.5*(radius + m_distance)) )
      {
        const double value = excess( radius, num_sigma );
        if( value >= 0.0 )
          return { prev, radius };
        if( value < prev_excess )
          break;
        
        before_prev = prev;
        prev = radius;
        prev_excess = value;
      }//for( loop over radii )
      
      // The most counts are for a radius in between
      double lower = before_prev, upper = std::min( radius, max_radius );
      while( (upper - lower) > 1.0E-4*m_distance )
      {
        const double left = lower + (upper - lower)/3.0, right = upper - (upper - lower)/3.0;
        const double left_excess = excess( left, num_sigma ), right_excess = excess( right, num_sigma );
        if( left_excess >= 0.0 )
          return { before_prev, left };
        if( right_excess >= 0.0 )
          return { before_prev, right };
        if( left_excess < right_excess )
          lower = left;
        else
          upper = right;
      }//while( looking for the most counts )
      
      return { 0.0, 0.0 };
    }//radius_range(...)
    
    /** The radius to start the fit at, which is the one that gives the observed counts; it is zero if there is none, and not looked for
     further if it is less than 0.1 mm.
     */
    double start_radius()
    {
      pair<double,double> range = radius_range( 0.0 );
      while( (range.first > 0.0) && ((range.second - range.first) > 1.0E-6*range.second) )
      {
        const double middle = 0.5*(range.first + range.second);
        (excess( middle, 0.0 ) < 0.0 ? range.first : range.second) = middle;
      }
      return range.second;
    }//start_radius()
  };//class SelfAttenCounts
}//namespace



SimpleActivityCalcState::SimpleActivityCalcState()
  : peakEnergy( -1 ),
    nuclideName( "" ),
    nuclideAgeStr( "" ),
    distanceStr( "" ),
    geometryType( SimpleActivityGeometryType::Point ),
    shielding{}, // Empty optional
    backgroundSubtract( false )
{
}

bool SimpleActivityCalcState::operator==( const SimpleActivityCalcState &rhs ) const
{
  if( (peakEnergy != rhs.peakEnergy)
     || (nuclideName != rhs.nuclideName)
     || (nuclideAgeStr != rhs.nuclideAgeStr)
     || (distanceStr != rhs.distanceStr)
     || (geometryType != rhs.geometryType)
     || (backgroundSubtract != rhs.backgroundSubtract) )
  {
    return false;
  }
  
  // Handle optional shielding comparison
  if( shielding.has_value() != rhs.shielding.has_value() )
    return false;
    
  if( shielding.has_value() )
  {
    try
    {
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *shielding, *rhs.shielding );
      return true;
#else
      // For non-test builds, we'll do a simpler comparison since equalEnough throws exceptions
      const std::shared_ptr<const Material> &lhs_mat = shielding->m_material;
      const std::shared_ptr<const Material> &rhs_mat = rhs.shielding->m_material;
      const bool same_material = ((!lhs_mat) == (!rhs_mat))
        && (!lhs_mat || ((lhs_mat->name == rhs_mat->name)
                         && (std::abs(lhs_mat->density - rhs_mat->density)
                             <= 1.0E-6f*std::max(std::abs(lhs_mat->density), std::abs(rhs_mat->density)))));

      return same_material
             && (shielding->m_geometry == rhs.shielding->m_geometry)
             && (shielding->m_isGenericMaterial == rhs.shielding->m_isGenericMaterial)
             && (shielding->m_forFitting == rhs.shielding->m_forFitting)
             && (std::abs(shielding->m_dimensions[0] - rhs.shielding->m_dimensions[0]) < 1e-9)
             && (std::abs(shielding->m_dimensions[1] - rhs.shielding->m_dimensions[1]) < 1e-9)
             && (std::abs(shielding->m_dimensions[2] - rhs.shielding->m_dimensions[2]) < 1e-9);
#endif
    }
    catch( const std::exception & )
    {
      return false;
    }
  }
  
  return true; // Both empty optionals
}

namespace
{
  /** The age of a state, as it is saved: in English, so it can be read whatever the language of the user is. */
  string saved_age( const SimpleActivityCalcState &state )
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    const SandiaDecay::Nuclide * const nuc = db ? db->nuclide( state.nuclideName ) : nullptr;
    return PhysicalUnitsLocalized::toEnglishTimeDuration( state.nuclideAgeStr, nuc ? nuc->halfLife : -1.0 );
  }//saved_age(...)
}//namespace


bool SimpleActivityCalcState::operator!=( const SimpleActivityCalcState &rhs ) const
{
  return !(*this == rhs);
}

std::string SimpleActivityCalcState::encodeToUrl() const
{
  string answer = "V=1";
  
  if( peakEnergy >= 0.0 )
  {
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "&E=%.2f", peakEnergy );
    answer += buffer;
  }
  
  if( !nuclideName.empty() )
  {
    string nuc_name = nuclideName;
    SpecUtils::ireplace_all(nuc_name, "#", "%23");
    SpecUtils::ireplace_all(nuc_name, "&", "%26");
    answer += "&N=" + nuc_name;
  }
  
  if( !nuclideAgeStr.empty() )
  {
    string age_str = saved_age( *this );
    SpecUtils::ireplace_all(age_str, "#", "%23");
    SpecUtils::ireplace_all(age_str, "&", "%26");
    answer += "&AGE=" + age_str;
  }
  
  if( !distanceStr.empty() )
  {
    string dist_str = distanceStr;
    SpecUtils::ireplace_all(dist_str, "#", "%23");
    SpecUtils::ireplace_all(dist_str, "&", "%26");
    answer += "&DIST=" + dist_str;
  }
  
  answer += "&GEOM=" + SimpleActivityCalc::to_str(geometryType);
  
  if( backgroundSubtract )
    answer += "&BG_SUB=1";
  
  if( shielding.has_value() )
  {
    if( shielding->m_isGenericMaterial )
    {
      // Generic shielding: encode atomic number and areal density
      answer += "&AN=" + SpecUtils::printCompact(shielding->m_dimensions[0],5);
      answer += "&AD=" + SpecUtils::printCompact(shielding->m_dimensions[1]/PhysicalUnits::g_per_cm2,6);
    }
    else if( shielding->m_material )
    {
      // Material shielding: encode material name and thickness
      string mat_name = shielding->m_material->name;
      SpecUtils::ireplace_all(mat_name, "#", "%23");
      SpecUtils::ireplace_all(mat_name, "&", "%26");
      answer += "&MAT=" + mat_name;
      answer += "&THICK=" + PhysicalUnits::printToBestLengthUnits(shielding->m_dimensions[0],3);

      // A user-modified density is only written when it differs from the materials default
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      const shared_ptr<const Material> base = MaterialDB::materialFromNameOrFormula( shielding->m_material->name, db );
      const float density = shielding->m_material->density;
      const float base_density = base ? base->density : density;
      if( fabs(density - base_density) > 1.0E-6f*std::max(fabs(density), fabs(base_density)) )
      {
        const double density_g_cm3 = density * PhysicalUnits::cm3 / PhysicalUnits::g;
        answer += "&MATDENS=" + SpecUtils::printCompact( density_g_cm3, 7 );
      }
    }
  }
  
  return answer;
}//std::string SimpleActivityCalcState::encodeToUrl() const


void SimpleActivityCalcState::decodeFromUrl( const std::string &uri )
{
  *this = SimpleActivityCalcState();
  
  try
  {
    const map<string,string> values = AppUtils::query_str_key_values( uri );
    
    const auto ver_iter = values.find( "V" );
    if( (ver_iter == end(values)) || (ver_iter->second != "1") )
      throw runtime_error( "SimpleActivityCalcState: URI not compatible version." );
    
    const auto energy_iter = values.find( "E" );
    if( energy_iter != end(values) )
    {
      if( !XmlUtils::parse_number( energy_iter->second, peakEnergy ) )
        throw runtime_error( "Invalid peak energy '" + energy_iter->second + "'." );
    }
    
    const auto nuc_iter = values.find( "N" );
    if( nuc_iter != end(values) )
    {
      nuclideName = nuc_iter->second;
      SpecUtils::ireplace_all(nuclideName, "%23", "#");
      SpecUtils::ireplace_all(nuclideName, "%26", "&");
    }
    
    const auto age_iter = values.find( "AGE" );
    if( age_iter != end(values) )
    {
      nuclideAgeStr = age_iter->second;
      SpecUtils::ireplace_all(nuclideAgeStr, "%23", "#");
      SpecUtils::ireplace_all(nuclideAgeStr, "%26", "&");
    }
    
    const auto dist_iter = values.find( "DIST" );
    if( dist_iter != end(values) )
    {
      distanceStr = dist_iter->second;
      SpecUtils::ireplace_all(distanceStr, "%23", "#");
      SpecUtils::ireplace_all(distanceStr, "%26", "&");
    }
    
    const auto geom_iter = values.find( "GEOM" );
    if( geom_iter != end(values) )
    {
      geometryType = SimpleActivityCalc::geometryTypeFromString( geom_iter->second );
    }
    
    const auto bg_sub_iter = values.find( "BG_SUB" );
    if( bg_sub_iter != end(values) )
    {
      backgroundSubtract = (bg_sub_iter->second == "1");
    }
    
    // Check for shielding parameters: AN/AD for generic material, MAT/THICK for material
    const auto an_iter = values.find( "AN" );
    const auto ad_iter = values.find( "AD" );
    const auto mat_iter = values.find( "MAT" );
    const auto thick_iter = values.find( "THICK" );
    
    // An activity for less shielding than the URL is for would be wrong, so all problems with it are errors
    if( ((an_iter == end(values)) != (ad_iter == end(values)))
       || ((mat_iter == end(values)) != (thick_iter == end(values))) )
      throw runtime_error( "The shielding is incomplete." );
    
    bool has_generic_shielding = (an_iter != end(values)) && (ad_iter != end(values));
    bool has_material_shielding = (mat_iter != end(values)) && (thick_iter != end(values));
    
    if( has_generic_shielding )
    {
      shielding = ShieldingSourceFitCalc::ShieldingInfo();
      
      double an, ad;
      if( !XmlUtils::parse_number( an_iter->second, an )
         || (an < MassAttenuation::sm_min_xs_atomic_number) || (an > MassAttenuation::sm_max_xs_atomic_number) )
        throw runtime_error( "Invalid shielding atomic number '" + an_iter->second + "'." );
      
      if( !XmlUtils::parse_number( ad_iter->second, ad )
         || (ad < 0.0) || (ad > GammaInteractionCalc::sm_max_areal_density_g_cm2) )
        throw runtime_error( "Invalid shielding areal density '" + ad_iter->second + "'." );
      
      shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shielding->m_isGenericMaterial = true;
      shielding->m_forFitting = false;
      shielding->m_material.reset();
      
      // Set atomic number and areal density
      shielding->m_dimensions[0] = an;
      shielding->m_dimensions[1] = ad * PhysicalUnits::g_per_cm2;
      shielding->m_dimensions[2] = 0.0;
      
      // Initialize fit dimensions to false
      shielding->m_fitDimensions[0] = false;
      shielding->m_fitDimensions[1] = false;
      shielding->m_fitDimensions[2] = false;
    }else if( has_material_shielding )
    {
      shielding = ShieldingSourceFitCalc::ShieldingInfo();
      shielding->m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      shielding->m_isGenericMaterial = false;
      shielding->m_forFitting = false;
      
      // Material name with URL decoding
      string mat_name = mat_iter->second;
      SpecUtils::ireplace_all(mat_name, "%23", "#");
      SpecUtils::ireplace_all(mat_name, "%26", "&");
      
      // Look up material in MaterialDB, or parse it as a chemical formula
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      std::shared_ptr<const Material> material = MaterialDB::materialFromNameOrFormula( mat_name, db );
      if( !material )
        throw std::runtime_error( "Shielding material '" + mat_name + "' is not known." );
      
      // A user-modified density is only present when it differs from the materials default
      const auto dens_iter = values.find( "MATDENS" );
      if( dens_iter != end(values) )
      {
        double density_g_cm3 = 0.0;
        if( !XmlUtils::parse_number( dens_iter->second, density_g_cm3 ) || (density_g_cm3 <= 0.0) )
          throw std::runtime_error( "Invalid material density '" + dens_iter->second + "'" );
        
        auto modified = std::make_shared<Material>( *material );
        modified->density = static_cast<float>( density_g_cm3 * PhysicalUnits::g / PhysicalUnits::cm3 );
        material = modified;
      }//if( a density was specified )
      
      shielding->m_material = material;
      
      // Set thickness
      const double thick = PhysicalUnits::stringToDistance( thick_iter->second );
      shielding->m_dimensions[0] = thick;
      shielding->m_dimensions[1] = 0.0;
      shielding->m_dimensions[2] = 0.0;
      
      // Initialize fit dimensions to false
      shielding->m_fitDimensions[0] = false;
      shielding->m_fitDimensions[1] = false;
      shielding->m_fitDimensions[2] = false;
    }
    else
    {
      shielding.reset();
    }
  }catch( const std::exception & )
  {
    *this = SimpleActivityCalcState();
    throw;
  }
}//void decodeFromUrl( const std::string &uri )


void SimpleActivityCalcState::serialize( rapidxml::xml_node<char> * const parent_node ) const
{
  using namespace rapidxml;
  
  assert( parent_node );
  if( !parent_node || !parent_node->document() )
    throw std::runtime_error( "SimpleActivityCalcState::serialize: invalid parent node" );
    
  xml_document<char> *doc = parent_node->document();
  xml_node<char> *base_node = doc->allocate_node( node_element, "SimpleActivityCalcState" );
  parent_node->append_node( base_node );
  
  XmlUtils::append_version_attrib( base_node, SimpleActivityCalcState::sm_xmlSerializationVersion );
  
  // Serialize basic fields
  XmlUtils::append_float_node( base_node, "PeakEnergy", peakEnergy );
  XmlUtils::append_string_node( base_node, "NuclideName", nuclideName );
  XmlUtils::append_string_node( base_node, "NuclideAgeStr", saved_age( *this ) );
  XmlUtils::append_string_node( base_node, "DistanceStr", distanceStr );
  
  // Serialize geometry type as string
  XmlUtils::append_string_node( base_node, "GeometryType", SimpleActivityCalc::to_str(geometryType) );
  
  // Serialize background subtract flag
  XmlUtils::append_bool_node( base_node, "BackgroundSubtract", backgroundSubtract );
  
  // Serialize shielding info only if present
  if( shielding.has_value() )
    shielding->serialize( base_node );
}//void serialize( rapidxml::xml_node<char> * const parent_node ) const


void SimpleActivityCalcState::deSerialize( const ::rapidxml::xml_node<char> *src_node )
{
  using namespace rapidxml;
  
  try
  {
    if( !src_node )
      throw std::runtime_error( "SimpleActivityCalcState::deSerialize: invalid input node" );
    
    if( !rapidxml::internal::compare( src_node->name(), src_node->name_size(), "SimpleActivityCalcState", 23, false ) )
      throw std::logic_error( "SimpleActivityCalcState::deSerialize: invalid input node name" );
    
    // Check version compatibility
    static_assert( SimpleActivityCalcState::sm_xmlSerializationVersion == 0,
                  "needs to be updated for new serialization version." );
    
    XmlUtils::check_xml_version( src_node, SimpleActivityCalcState::sm_xmlSerializationVersion );
    
    // Deserialize basic fields
    peakEnergy = XmlUtils::get_float_node_value( src_node, "PeakEnergy" );
    
    const rapidxml::xml_node<char> *nuclide_name_node = XML_FIRST_NODE( src_node, "NuclideName" );
    if( nuclide_name_node )
      nuclideName = SpecUtils::xml_value_str( nuclide_name_node );
    
    const rapidxml::xml_node<char> *age_str_node = XML_FIRST_NODE( src_node, "NuclideAgeStr" );
    if( age_str_node )
      nuclideAgeStr = SpecUtils::xml_value_str( age_str_node );
    
    const rapidxml::xml_node<char> *distance_str_node = XML_FIRST_NODE( src_node, "DistanceStr" );
    if( distance_str_node )
      distanceStr = SpecUtils::xml_value_str( distance_str_node );
    
    // Deserialize geometry type from string
    const rapidxml::xml_node<char> *geom_type_node = XML_FIRST_NODE( src_node, "GeometryType" );
    std::string geomTypeStr = "Point"; // Default to Point
    if( geom_type_node )
    {
      geomTypeStr = SpecUtils::xml_value_str( geom_type_node );
    }
    geometryType = SimpleActivityCalc::geometryTypeFromString( geomTypeStr );
    
    // Deserialize background subtract flag
    const rapidxml::xml_node<char> *bg_subtract_node = XML_FIRST_NODE( src_node, "BackgroundSubtract" );
    if( bg_subtract_node )
      backgroundSubtract = XmlUtils::get_bool_node_value( src_node, "BackgroundSubtract" );
    
    // Deserialize shielding info - find the ShieldingInfo node
    const rapidxml::xml_node<char> *shielding_node = XML_FIRST_NODE( src_node, "Shielding" );
    if( shielding_node )
    {
      shielding = ShieldingSourceFitCalc::ShieldingInfo();
      shielding->deSerialize( shielding_node );
    }else
    {
      // If no shielding node found, leave as empty optional
      shielding.reset();
    }
  }catch( const std::exception &e )
  {
    // Reset to default state on any error
    *this = SimpleActivityCalcState();
    throw std::runtime_error( std::string("SimpleActivityCalcState::deSerialize: ") + e.what() );
  }
}//void deSerialize( const ::rapidxml::xml_node<char> *src_node, MaterialDB *materialDB )


#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
void SimpleActivityCalcState::equalEnough( const SimpleActivityCalcState &lhs, const SimpleActivityCalcState &rhs )
{
  // Compare peak energy
  if( std::abs(lhs.peakEnergy - rhs.peakEnergy) > 1e-6 )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: peakEnergy differs - LHS=" 
                             + std::to_string(lhs.peakEnergy) + ", RHS=" + std::to_string(rhs.peakEnergy) );
  }
  
  // Compare nuclide name
  if( lhs.nuclideName != rhs.nuclideName )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: nuclideName differs - LHS='" 
                             + lhs.nuclideName + "', RHS='" + rhs.nuclideName + "'" );
  }
  
  // Compare nuclide age string
  if( lhs.nuclideAgeStr != rhs.nuclideAgeStr )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: nuclideAgeStr differs - LHS='" 
                             + lhs.nuclideAgeStr + "', RHS='" + rhs.nuclideAgeStr + "'" );
  }
  
  // Compare distance string
  if( lhs.distanceStr != rhs.distanceStr )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: distanceStr differs - LHS='" 
                             + lhs.distanceStr + "', RHS='" + rhs.distanceStr + "'" );
  }
  
  // Compare geometry type
  if( lhs.geometryType != rhs.geometryType )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: geometryType differs - LHS=" 
                             + std::to_string(static_cast<int>(lhs.geometryType)) + ", RHS=" + std::to_string(static_cast<int>(rhs.geometryType)) );
  }
  
  // Compare background subtract flag
  if( lhs.backgroundSubtract != rhs.backgroundSubtract )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: backgroundSubtract differs - LHS=" 
                             + std::string(lhs.backgroundSubtract ? "true" : "false") + ", RHS=" + std::string(rhs.backgroundSubtract ? "true" : "false") );
  }
  
  // Compare optional shielding
  if( lhs.shielding.has_value() != rhs.shielding.has_value() )
  {
    throw std::runtime_error( "SimpleActivityCalcState::equalEnough: shielding presence differs - LHS has_value=" 
                             + std::string(lhs.shielding.has_value() ? "true" : "false") + ", RHS has_value=" + std::string(rhs.shielding.has_value() ? "true" : "false") );
  }
  
  // If both have shielding, compare using ShieldingInfo::equalEnough
  if( lhs.shielding.has_value() && rhs.shielding.has_value() )
  {
    try
    {
      ShieldingSourceFitCalc::ShieldingInfo::equalEnough( *lhs.shielding, *rhs.shielding );
    }
    catch( const std::exception &e )
    {
      throw std::runtime_error( "SimpleActivityCalcState::equalEnough: shielding differs - " + std::string(e.what()) );
    }
  }
}//void SimpleActivityCalcState::equalEnough( const SimpleActivityCalcState &lhs, const SimpleActivityCalcState &rhs )
#endif

SimpleActivityCalcWindow::SimpleActivityCalcWindow( InterSpec* viewer )
: AuxWindow( WString::tr("simple-activity-calc-title"),
            (AuxWindowProperties::TabletNotFullScreen
             | AuxWindowProperties::SetCloseable
             | AuxWindowProperties::DisableCollapse) ),
  m_tool( nullptr )
{
  setModal( false );

  m_tool = contents()->addNew<SimpleActivityCalc>( viewer );

  AuxWindow::addHelpInFooter( footer(), "simple-activity-calc" );

#if( USE_QR_CODES )
  auto qr_btn_owner = std::make_unique<WPushButton>();
  WPushButton *qr_btn = qr_btn_owner.get();
  qr_btn->setText( WString::tr("QR Code") );
  qr_btn->setIcon( "InterSpec_resources/images/qr-code.svg" );
  qr_btn->setStyleClass( "LinkBtn DownloadBtn DialogFooterQrBtn" );
  qr_btn->clicked().preventPropagation();
  qr_btn->clicked().connect( this, [this](){
    try
    {
      const string url = "interspec://simple-activity/?" + Wt::Utils::urlEncode(m_tool->encodeStateToUrl());
      QrCode::displayTxtAsQrCode( url, WString::tr("sac-qr-tool-state-title"),
                                 WString::tr("sac-qr-tool-state-txt") );
    }catch( std::exception &e )
    {
      passMessage( WString::tr("app-qr-err").arg(e.what()), WarningWidget::WarningMsgHigh );
    }
  } );
  if( !viewer->isPhone() )
    footer()->addWidget( std::move(qr_btn_owner) );
#endif //USE_QR_CODES

  WPushButton *closeButton = addCloseButtonToFooter( WString::tr("Close") );
  closeButton->clicked().connect( this, &AuxWindow::hide );

#if( USE_QR_CODES )
  if( viewer->isPhone() )
    footer()->addWidget( std::move(qr_btn_owner) );
#endif
  
  centerWindow();
  resizeToFitOnScreen();
  show();
}

SimpleActivityCalcWindow::~SimpleActivityCalcWindow()
{
  // See notes about how we are freeing up scatter table
#if( USE_GADRAS_SCATTER_CLEANUP_SCHEDULING )
  schedule_scatter_table_free();
#else
  free_scatter_table_worker();
#endif
}

SimpleActivityCalc *SimpleActivityCalcWindow::tool()
{
  return m_tool;
}

SimpleActivityCalc::SimpleActivityCalc( InterSpec *specViewer )
: WContainerWidget(),
  m_renderFlags(),
  m_haveRendered( false ),
  m_viewer( specViewer ),
  m_peakSelect( nullptr ),
  m_nuclideInfo( nullptr ),
  m_ageEdit( nullptr ),
  m_distanceEdit( nullptr ),
  m_detectorDisplay( nullptr ),
  m_shieldingSelect( nullptr ),
  m_geometrySelect( nullptr ),
  m_resultText( nullptr ),
  m_errorText( nullptr ),
  m_backgroundSubtractCheck( nullptr ),
//  m_advancedBtn( nullptr ),
  m_ageRow( nullptr ),
  m_distanceRow( nullptr ),
  m_geometryRow( nullptr ),
  m_backgroundSubtractRow( nullptr ),
  m_currentPeak( nullptr ),
  m_ageNuclide( nullptr ),
  m_previous_state{}
{
  if( !MaterialDB::instance() )
    throw logic_error( "SimpleActivityCalc requires a valid MaterialDB." );
 
  // Start loading the scatter table if it isnt already loaded
  boost::asio::post( WServer::instance()->ioService(), [](){
    get_scatter_table();  //Takes about 2 or 3 milliseconds on M1 macbook pro; this beats time until `render()` function is called
  } );
  
  InterSpecApp *app = dynamic_cast<InterSpecApp *>( WApplication::instance() );
  if( app )
  {
    app->useMessageResourceBundle( "SimpleActivityCalc" );
    app->useStyleSheet( "InterSpec_resources/SimpleActivityCalc.css" );
  }

  addStyleClass( "SimpleActivityCalc" );
  
  init();
}

SimpleActivityCalc::~SimpleActivityCalc()
{
}

void SimpleActivityCalc::init()
{
  // Create the main layout using CSS flexbox
  setLayoutSizeAware( true );
  
  // Peak selection row
  WContainerWidget *peakRow = addNew<WContainerWidget>();
  peakRow->addStyleClass( "row" );
  WLabel *peakLabel = peakRow->addNew<WLabel>( WString::tr("sac-peak-label") );
  peakLabel->addStyleClass( "label" );
  m_peakSelect = peakRow->addNew<WComboBox>();
  peakLabel->setBuddy( m_peakSelect );
  m_peakSelect->addStyleClass( "input" );
  m_peakSelect->changed().connect( this, &SimpleActivityCalc::handlePeakChanged );

  // Nuclide info display (shows nuclide, energy, branching ratio, etc.)
  m_nuclideInfo = addNew<WText>();
  m_nuclideInfo->addStyleClass( "row nuclide-info" );
  m_nuclideInfo->addStyleClass( "SelectableTxt" );

  // Age row (hidden if not appropriate for the nuclide)
  m_ageRow = addNew<WContainerWidget>();
  m_ageRow->addStyleClass( "row" );
  WLabel *ageLabel = m_ageRow->addNew<WLabel>( WString::tr("sac-age-label") );
  ageLabel->addStyleClass( "label" );
  m_ageEdit = m_ageRow->addNew<WLineEdit>();
  ageLabel->setBuddy( m_ageEdit );
  m_ageEdit->addStyleClass( "input" );
  auto ageValidator = std::make_shared<WRegExpValidator>( PhysicalUnitsLocalized::timeDurationHalfLiveOptionalRegex() );
  ageValidator->setFlags( Wt::RegExpFlag::MatchCaseInsensitive );
  m_ageEdit->setValidator( ageValidator );
  WidgetUtils::acceptThousandsCommas( m_ageEdit );
  m_ageEdit->changed().connect( this, &SimpleActivityCalc::handleAgeChanged );
  m_ageRow->hide(); // Initially hidden

  // Detector row
  WContainerWidget *detectorRow = addNew<WContainerWidget>();
  detectorRow->addStyleClass( "row" );
  m_detectorDisplay = detectorRow->addNew<DetectorDisplay>( m_viewer );
  m_detectorDisplay->addStyleClass( "input" );

  // Shielding row
  WContainerWidget *shieldingRow = addNew<WContainerWidget>();
  shieldingRow->addStyleClass( "row" );
  WLabel *shieldingLabel = shieldingRow->addNew<WLabel>( WString::tr("sac-shielding-label") );
  shieldingLabel->addStyleClass( "label" );
  m_shieldingSelect = shieldingRow->addNew<ShieldingSelect>();
  //m_shieldingSelect->addStyleClass( "input" );
  m_shieldingSelect->materialChanged().connect( this, &SimpleActivityCalc::handleShieldingChanged );
  m_shieldingSelect->materialModified().connect( this, &SimpleActivityCalc::handleShieldingChanged );

  // Geometry row (hidden if fixed geometry detector)
  m_geometryRow = addNew<WContainerWidget>();
  m_geometryRow->addStyleClass( "row" );
  WLabel *geometryLabel = m_geometryRow->addNew<WLabel>( WString::tr("sac-geometry-label") );
  geometryLabel->addStyleClass( "label" );
  m_geometrySelect = m_geometryRow->addNew<WComboBox>();
  geometryLabel->setBuddy( m_geometrySelect );
  m_geometrySelect->addStyleClass( "input" );
  m_geometrySelect->addItem( WString::tr("sac-geometry-point") );
  m_geometrySelect->changed().connect( this, &SimpleActivityCalc::handleGeometryChanged );
  m_geometryRow->hide(); // Initially hidden, shown if not fixed geometry

  // Distance row (hidden if fixed geometry)
  m_distanceRow = addNew<WContainerWidget>();
  m_distanceRow->addStyleClass( "row" );
  WLabel *distanceLabel = m_distanceRow->addNew<WLabel>( WString::tr("sac-distance-label") );
  distanceLabel->addStyleClass( "label" );
  m_distanceEdit = m_distanceRow->addNew<WLineEdit>();
  distanceLabel->setBuddy( m_distanceEdit );
  m_distanceEdit->addStyleClass( "input" );
  m_distanceEdit->setText( "1 m" );
  m_distanceEdit->setValidator( std::make_shared<WRegExpValidator>( PhysicalUnits::sm_distanceUnitOptionalRegex ) );
  WidgetUtils::acceptThousandsCommas( m_distanceEdit );
  WidgetUtils::addMissingDistanceUnit( m_distanceEdit );
  m_distanceEdit->changed().connect( this, &SimpleActivityCalc::handleDistanceChanged );
  HelpSystem::attachToolTipOn( m_distanceEdit, WString::tr("app-tt-distance-from-face"),
                    UserPreferences::preferenceValue<bool>( "ShowTooltips", m_viewer ) );

  // Background subtract row (hidden if no background spectrum loaded)
  m_backgroundSubtractRow = addNew<WContainerWidget>();
  m_backgroundSubtractRow->addStyleClass( "row backsubrow" );
  m_backgroundSubtractCheck = m_backgroundSubtractRow->addNew<WCheckBox>( WString::tr("sac-background-subtract-label") );
  m_backgroundSubtractCheck->addStyleClass( "CbNoLineBreak input backsub" );
  m_backgroundSubtractCheck->changed().connect( this, &SimpleActivityCalc::handleBackgroundSubtractChanged );
  m_backgroundSubtractRow->hide(); // Initially hidden

  // Result display
  m_resultText = addNew<WText>();
  m_resultText->addStyleClass( "row result" );
  m_resultText->addStyleClass( "SelectableTxt" );

  // Error display
  m_errorText = addNew<WText>();
  m_errorText->addStyleClass( "row error" );
  m_errorText->hide();
  
  // Advanced button
  //m_advancedBtn = new WPushButton( WString::tr("sac-advanced-btn"), this );
  //m_advancedBtn->addStyleClass( "row advanced-btn LinkBtn" );
  //m_advancedBtn->clicked().connect( this, &SimpleActivityCalc::handleOpenAdvancedTool );
  
  // Connect to InterSpec signals for detector and spectrum changes
  if( m_viewer )
  {
    m_viewer->detectorChanged().connect( this, &SimpleActivityCalc::handleDetectorChanged );
    m_viewer->detectorModified().connect( this, &SimpleActivityCalc::handleDetectorChanged );
    
    // Connect to spectrum changes to update background subtract checkbox visibility
    m_viewer->displayedSpectrumChanged().connect( this, &SimpleActivityCalc::handleSpectrumChanged );
    
    // Connect to PeakModel signals to detect peak changes
    const std::shared_ptr<PeakModel> peakModel = m_viewer->peakModel();
    if( peakModel )
    {
      peakModel->dataChanged().connect( this, &SimpleActivityCalc::handlePeaksChanged );
      peakModel->rowsRemoved().connect( this, &SimpleActivityCalc::handlePeaksChanged );
      peakModel->rowsInserted().connect( this, &SimpleActivityCalc::handlePeaksChanged );
      peakModel->layoutChanged().connect( this, &SimpleActivityCalc::handlePeaksChanged );
      peakModel->modelReset().connect( this, &SimpleActivityCalc::handlePeaksChanged );
    }
  }
  
  // Initialize display states
  updatePeakList();
  updateBackgroundSubtractVisibility();
  handleDetectorChanged( m_detectorDisplay->detector() );
  handlePeakChanged();
}//void SimpleActivityCalc::init()


void SimpleActivityCalc::handleAddUndoPoint()
{
  UndoRedoManager *undoRedo = UndoRedoManager::instance();
  if( !undoRedo || undoRedo->isInUndoOrRedo() )
    return;
    
  shared_ptr<const SimpleActivityCalcState> prev_state = m_previous_state;
  shared_ptr<const SimpleActivityCalcState> current_state = currentState();
  m_previous_state = current_state;
  
  if( !prev_state )
    prev_state = make_shared<SimpleActivityCalcState>();
  
  assert( prev_state && current_state );
  
  auto undo = [prev_state](){
    InterSpec *viewer = InterSpec::instance();
    SimpleActivityCalcWindow *window = viewer ? viewer->showSimpleActivityCalcWindow() : nullptr;
    SimpleActivityCalc *calc = window ? window->tool() : nullptr;
    if( calc )
    {
      calc->setState( *prev_state );
      calc->m_renderFlags.clear(AddUndoRedoStep);
    }
  };//undo
      
  auto redo = [current_state](){
    InterSpec *viewer = InterSpec::instance();
    SimpleActivityCalcWindow *window = viewer ? viewer->showSimpleActivityCalcWindow() : nullptr;
    SimpleActivityCalc *calc = window ? window->tool() : nullptr;
    if( calc )
    {
      calc->setState( *current_state );
      calc->m_renderFlags.clear(AddUndoRedoStep);
    }
  };//redo
      
  undoRedo->addUndoRedoStep( undo, redo, "SimpleActivityCalc state change" );
}//void SimpleActivityCalc::handleAddUndoPoint()


void SimpleActivityCalc::render( WFlags<RenderFlag> flags )
{
  WContainerWidget::render( flags );
  
  if( m_haveRendered && m_renderFlags.test(AddUndoRedoStep) )
    handleAddUndoPoint();

  if( m_renderFlags.test(UpdateResult) )
    updateResult();

  m_renderFlags = WFlags<RenderActions>();
  m_peakBeforeChanges.reset();
  
  if( !m_haveRendered )
  {
    m_haveRendered = true;
    m_previous_state = currentState();
  }//if( !m_haveRendered )
}//void render( WFlags<RenderFlag> flags )


bool SimpleActivityCalc::setPeakFromEnergy( const double energy, const SandiaDecay::Nuclide * const nuclide )
{
  // Find the peak with the closest energy
  int best_index = -1;
  bool best_is_nuclide = false;
  double best_diff = 1.0; // within 1 keV
  
  assert( m_peakEnergies.size() == m_peakNuclides.size() );
  for( size_t i = 0; i < m_peakEnergies.size(); ++i )
  {
    const double diff = std::abs( m_peakEnergies[i] - energy );
    const bool is_nuclide = (nuclide && (m_peakNuclides[i] == nuclide));
    const bool is_better = (is_nuclide == best_is_nuclide) ? (diff < best_diff) : is_nuclide;
    if( (diff < 1.0) && is_better )
    {
      best_index = static_cast<int>( i );
      best_is_nuclide = is_nuclide;
      best_diff = diff;
    }
  }//for( size_t i = 0; i < m_peakEnergies.size(); ++i )
  
  if( best_index >= 0 )
  {
    m_peakSelect->setCurrentIndex( best_index );
    handlePeakChanged();
  }
  
  return best_is_nuclide;
}//bool setPeakFromEnergy( const double energy, const SandiaDecay::Nuclide *nuclide )


void SimpleActivityCalc::handleAppUrl( const std::string &query_str )
{
  //The inclomming string might "V=1&E=185.678635&N=U235&AGE=20.00 y&DIST=1 m&GEOM=Point"
  
  try
  {
    SimpleActivityCalcState state;
    state.decodeFromUrl( query_str );
    setState( state );
  }catch( const std::exception &e )
  {
    const string msg = "Error setting Simple Activity Calculator state from URI: " + string(e.what());
    if( m_viewer )
      passMessage( msg, WarningWidget::WarningMsgHigh );
  }
}//void SimpleActivityCalc::handleAppUrl( std::string uri )


std::string SimpleActivityCalc::encodeStateToUrl() const
{
  const shared_ptr<const SimpleActivityCalcState> state = SimpleActivityCalc::currentState();
  if( !state )
    return "";
  
  return state->encodeToUrl();
}//std::string SimpleActivityCalc::encodeStateToUrl() const

std::shared_ptr<SimpleActivityCalcState> SimpleActivityCalc::currentState() const
{
  auto state = make_shared<SimpleActivityCalcState>();
  
  // Get current peak and nuclide information
  auto peak = getCurrentPeak();
  if( peak )
  {
    state->peakEnergy = peak->mean();
    const SandiaDecay::Nuclide *nuc = peak->parentNuclide();
    if( nuc )
      state->nuclideName = nuc->symbol;
  }
  
  state->nuclideAgeStr = m_ageEdit->text().toUTF8();
  state->distanceStr = m_distanceEdit->text().toUTF8();
  
  if( m_geometrySelect && (m_geometrySelect->currentIndex() >= 0) )
  {
    const std::string key = m_geometrySelect->currentText().key();
    state->geometryType = geometryTypeFromString( key );
  }
  
  // Get shielding info only if not "no shielding"
  if( m_shieldingSelect && !m_shieldingSelect->isNoShielding() )
  {
    try
    {
      state->shielding = m_shieldingSelect->toShieldingInfo( true );
      if( thicknessIsRadius() )
        state->shielding->m_dimensions[0] = PhysicalUnits::stringToDistance( m_enteredThickness.toUTF8() );
    }catch( const std::exception &e )
    {
      // If error getting shielding, leave it as empty optional
      state->shielding.reset();
    }
  }
  else
  {
    // No shielding selected
    state->shielding.reset();
  }
  
  // Get background subtract checkbox state
  state->backgroundSubtract = m_backgroundSubtractCheck->isChecked();
  state->fit_background_peak = m_fit_background_peak;
  
  return state;
}


void SimpleActivityCalc::setState( const SimpleActivityCalcState &state )
{
  m_radiusShown = m_enteredThickness = WString();
  updatePeakListAndSelection();
  
  // Set peak based on energy and nuclide name
  bool has_peak = true;
  if( (state.peakEnergy > 0) && !state.nuclideName.empty() )
  {
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
    has_peak = setPeakFromEnergy( state.peakEnergy, db->nuclide( state.nuclideName ) );
    if( !has_peak )
      passMessage( WString::tr("sac-warn-no-such-peak").arg( Wt::Utils::htmlEncode(state.nuclideName) )
                      .arg( SpecUtils::printCompact(state.peakEnergy, 6) ), WarningWidget::WarningMsgHigh );
  }//if( the state has a peak )
  
  // Set age string; an age for another nuclide doesnt make sense
  if( has_peak )
    m_ageEdit->setText( WString::fromUTF8(state.nuclideAgeStr) );
  updateNuclideInfo();
  
  // Set distance string
  if( !state.distanceStr.empty() )
    m_distanceEdit->setText( WString::fromUTF8(state.distanceStr) );
  
  // Set shielding info first (before geometry, so geometry options can be updated appropriately)
  if( state.shielding.has_value() )
  {
    m_shieldingSelect->fromShieldingInfo( state.shielding.value() );
  }else
  {
    // No shielding in state - set to no shielding
    m_shieldingSelect->setToNoShielding();
  }
  
  // Update geometry options based on current detector, peak, and shielding
  updateGeometryOptions();
  
  // Set geometry type selection
  const std::string targetGeometry = geometryTypeToStringKey( state.geometryType );
  for( int i = 0; i < m_geometrySelect->count(); ++i )
  {
    if( m_geometrySelect->itemText(i).key() == targetGeometry )
    {
      m_geometrySelect->setCurrentIndex( i );
      break;
    }
  }
  
  // Set background subtract checkbox state
  m_backgroundSubtractCheck->setChecked( state.backgroundSubtract );
  
  m_fit_background_peak = state.fit_background_peak;
  
  // Update background subtract visibility
  updateBackgroundSubtractVisibility();
  
  // Update display
  scheduleRender( UpdateResult );
}//void setState( const SimpleActivityCalcState &state )


void SimpleActivityCalc::addUndoRedoPoint()
{
  scheduleRender( AddUndoRedoStep );
}

void SimpleActivityCalc::updatePeakList()
{
  m_peakSelect->clear();
  m_peakEnergies.clear();
  m_peakNuclides.clear();
  
  if( !m_viewer )
    return;
    
  std::shared_ptr<const SpecMeas> spec = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = m_viewer->peakModel()->peaks();
  
  if( !spec || !peaks )
    return;
  
  for( const auto &peak : *peaks )
  {
    if( peak && peak->parentNuclide() )
    {
      const SandiaDecay::Nuclide *nuc = peak->parentNuclide();
      char buffer[256];
      snprintf( buffer, sizeof(buffer), "%.1f keV (%s)", peak->mean(), nuc->symbol.c_str() );
      m_peakSelect->addItem( WString::fromUTF8(buffer) );
      
      // Store the peak energy in member vector
      m_peakEnergies.push_back( peak->mean() );
      m_peakNuclides.push_back( nuc );
    }
  }//for( const auto &peak : *peaks )
  
  if( m_peakSelect->count() == 0 )
  {
    m_peakSelect->addItem( "No peaks with assigned nuclides" );
    m_peakSelect->setEnabled( false );
    m_peakEnergies.push_back( -1.0 );
    m_peakNuclides.push_back( nullptr );
    
    // Clear nuclide info and result when no peaks available
    m_nuclideInfo->setText( "" );
    m_resultText->setText( "" );
    m_errorText->setText( WString::tr("sac-error-no-peak") );
    m_errorText->show();
  }else
  {
    m_peakSelect->setEnabled( true );
    m_errorText->hide(); // Hide error message when peaks become available
  }
}


void SimpleActivityCalc::updatePeakListAndSelection()
{
  // Store reference to current peak before updating
  if( !m_peakBeforeChanges && m_currentPeak )
  {
    m_peakBeforeChanges = m_currentPeak;
    m_ageBeforeChanges = m_ageEdit->text();
  }
  const std::shared_ptr<const PeakDef> previousPeak = m_peakBeforeChanges;
  
  // Update the peak list
  updatePeakList();
  
  // Try to find the best replacement peak if we had a selection before
  if( previousPeak && (m_peakSelect->count() > 0) && m_peakSelect->isEnabled() )
  {
    int bestIndex = findBestReplacementPeak( previousPeak );
    if( bestIndex >= 0 )
    {
      m_peakSelect->setCurrentIndex( bestIndex );
    }else if( m_peakSelect->count() > 0 )
    {
      // Fallback to first available peak
      m_peakSelect->setCurrentIndex( 0 );
    }
  }else if( m_peakSelect->count() > 0 && m_peakSelect->isEnabled() )
  {
    // If we didn't have a selection before but now have peaks, select the first one
    m_peakSelect->setCurrentIndex( 0 );
  }
  
  // Update the current peak tracking after selection
  m_currentPeak = getCurrentPeak();
  
  // The age may have been replaced by the one for a peak that was selected in between
  if( previousPeak && m_currentPeak && (previousPeak->parentNuclide() == m_currentPeak->parentNuclide()) )
  {
    m_ageEdit->setText( m_ageBeforeChanges );
    m_ageNuclide = m_currentPeak->parentNuclide();
  }
  
  // Update displays
  updateNuclideInfo();
}//void updatePeakListAndSelection()


void SimpleActivityCalc::handlePeakChanged()
{
  m_fit_background_peak.reset();
  m_peakBeforeChanges.reset();
  
  // Update the current peak tracking
  std::shared_ptr<const PeakDef> old_peak = m_currentPeak;
  m_currentPeak = getCurrentPeak();
  
  if( !old_peak || !m_currentPeak || (old_peak->parentNuclide() != m_currentPeak->parentNuclide()) )
  {
    m_ageEdit->setText( "" );
  }
  
  // Uncheck background subtract when foreground peak changes
  m_backgroundSubtractCheck->setChecked( false );
  
  updateNuclideInfo();
  updateGeometryOptions();
  
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}//void handlePeakChanged()


void SimpleActivityCalc::updateNuclideInfo()
{
  auto peak = getCurrentPeak();
  const SandiaDecay::Nuclide *nuc = peak ? peak->parentNuclide() : nullptr;
  
  if( !nuc || (m_peakSelect->currentIndex() < 0) )
  {
    m_nuclideInfo->setText( "" );
    m_ageRow->hide();
    m_resultText->setText( "" );
    m_errorText->setText( WString::tr("sac-error-no-peak") );
    m_errorText->show();
    return;
  }//if( !nuc || (m_peakSelect->currentIndex() < 0) )
    
  // An age entered for another nuclide doesnt make sense for this one
  if( m_ageNuclide && (m_ageNuclide != nuc) )
    m_ageEdit->setText( "" );
  m_ageNuclide = nuc;
  
  const double energy = peak->mean();
  const double gamma_energy = peak->gammaParticleEnergy();
  
  const SandiaDecay::Transition *trans = peak ? peak->nuclearTransition() : nullptr;
  
  // Show the age row only if the age can be set, and the selected line's intensity (per parent
  //  activity) depends on it - e.g., not for a line from the parent itself, or a daughter in equilibrium.
  //  Annihilation peaks have no transition (the positron may come from any chain member), so for them
  //  only the nuclide decides.
  const bool nuc_ageable = !PeakDef::ageSetNotAllowed( nuc );
  const bool line_ages = nuc_ageable
                         && (!trans || !trans->parent || AgeSensitivity::line_depends_on_age( nuc, trans->parent ));
  if( !line_ages )
  {
    const double fixedAge = nuc_ageable ? PeakDef::defaultDecayTime( nuc ) : AgeSensitivity::fixed_age( nuc );
    m_ageEdit->setText( WString::fromUTF8( PhysicalUnitsLocalized::printToBestTimeUnits(fixedAge) ) );
    m_ageRow->hide();
  }else
  {
    m_ageRow->show();
    if( m_ageEdit->text().empty() )
    {
      const double defaultAge = PeakDef::defaultDecayTime( nuc );
      m_ageEdit->setText( WString::fromUTF8( PhysicalUnitsLocalized::printToBestTimeUnits(defaultAge) ) );
    }
  }
  
  double age = 0.0;
  try
  {
    age = enteredAge( nuc );
  }catch( std::exception & )
  {
    // Leave the text for the user to correct; `updateResult()` will give the error.
    m_nuclideInfo->setText( "" );
    return;
  }
  
  const double activity = 1.0*PhysicalUnits::bq;
  const double real_time = 1.0;
  const bool decay_correct = false;
  const double cluster_num_sigma = 1.25;
  
  SandiaDecay::NuclideMixture mixture;
  mixture.addNuclideByActivity( nuc, GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_activityUnits);
  const vector< pair<double,double> > energy_widths( 1, {gamma_energy, peak->sigma()} );
  
  map<double,double> energy_gammas_map;
  GammaInteractionCalc::ShieldingSourceChi2Fcn::cluster_peak_activities( energy_gammas_map, energy_widths,
                mixture, activity, age, cluster_num_sigma, gamma_energy, decay_correct, real_time, nullptr );
  
  
  assert( energy_gammas_map.size() == 1 );
  double branchingRatio = -1.0;
  if( energy_gammas_map.size() != 1 )
  {
    m_nuclideInfo->setText( "Error determining BR" );
    return;
  }else
  {
    branchingRatio = energy_gammas_map.begin()->second;
  }
  
  
  char buffer[512];
  snprintf( buffer, sizeof(buffer), "%s, %.1f keV (BR: %.2f%%), T½: %s",
           nuc->symbol.c_str(), gamma_energy, branchingRatio*100.0,
           PhysicalUnitsLocalized::printToBestTimeUnits(nuc->halfLife).c_str() );
  m_nuclideInfo->setText( WString::fromUTF8(buffer) );
}//void SimpleActivityCalc::updateNuclideInfo()


std::shared_ptr<const PeakDef> SimpleActivityCalc::getCurrentPeak() const
{
  if( !m_viewer || !m_peakSelect || (m_peakSelect->currentIndex() < 0) )
    return nullptr;
    
  const int index = m_peakSelect->currentIndex();
  if( index >= static_cast<int>(m_peakEnergies.size()) )
    return nullptr;
    
  const double energy = m_peakEnergies[index];
  
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = m_viewer->peakModel()->peaks();
  if( !peaks )
    return nullptr;
    
  // Find the peak with matching energy
  for( const auto &peak : *peaks )
  {
    if( peak && std::abs(peak->mean() - energy) < 0.05 )
      return peak;
  }
  
  return nullptr;
}//std::shared_ptr<const PeakDef> getCurrentPeak() const


double SimpleActivityCalc::enteredAge( const SandiaDecay::Nuclide * const nuclide ) const
{
  double age = -1.0;
  try
  {
    age = PhysicalUnitsLocalized::stringToTimeDurationPossibleHalfLife( m_ageEdit->text().toUTF8(), nuclide->halfLife );
  }catch( std::exception & )
  {
  }
  
  if( !(age >= 0.0) )
    throw runtime_error( WString::tr("sac-error-invalid-age").toUTF8() );
  
  return age;
}//double enteredAge( const SandiaDecay::Nuclide * const nuclide ) const


int SimpleActivityCalc::findBestReplacementPeak( std::shared_ptr<const PeakDef> targetPeak ) const
{
  if( !targetPeak || !m_peakSelect || m_peakEnergies.empty() )
    return -1;
    
  if( !m_viewer )
    return -1;
    
  std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> peaks = m_viewer->peakModel()->peaks();
  if( !peaks )
    return -1;
    
  const double targetEnergy = targetPeak->mean();
  const SandiaDecay::Nuclide* targetNuclide = targetPeak->parentNuclide();
  
  // First priority: Try to find the exact same peak object (pointer comparison)
  for( size_t i = 0; i < m_peakEnergies.size(); ++i )
  {
    // Find the corresponding peak in the full peak list
    for( const auto &peak : *peaks )
    {
      if( peak && std::abs(peak->mean() - m_peakEnergies[i]) < 0.1 )
      {
        if( peak == targetPeak ) // Same peak object
        {
          return static_cast<int>(i);
        }
        break;
      }
    }
  }
  
  // Second priority: Find exact same peak (same energy and nuclide)
  for( size_t i = 0; i < m_peakEnergies.size(); ++i )
  {
    if( std::abs(m_peakEnergies[i] - targetEnergy) < 0.1 ) // within 0.1 keV
    {
      // Find the corresponding peak in the full peak list
      for( const auto &peak : *peaks )
      {
        if( peak && std::abs(peak->mean() - m_peakEnergies[i]) < 0.1 )
        {
          if( peak->parentNuclide() == targetNuclide )
          {
            return static_cast<int>(i);
          }
          break;
        }
      }
    }
  }
  
  // Third priority: Find closest peak with the same nuclide
  if( targetNuclide )
  {
    int bestIndex = -1;
    double bestEnergyDiff = std::numeric_limits<double>::max();
    
    for( size_t i = 0; i < m_peakEnergies.size(); ++i )
    {
      // Find the corresponding peak in the full peak list
      for( const auto &peak : *peaks )
      {
        if( peak && std::abs(peak->mean() - m_peakEnergies[i]) < 0.1 )
        {
          if( peak->parentNuclide() == targetNuclide )
          {
            double energyDiff = std::abs(m_peakEnergies[i] - targetEnergy);
            if( energyDiff < bestEnergyDiff )
            {
              bestEnergyDiff = energyDiff;
              bestIndex = static_cast<int>(i);
            }
          }
          break;
        }
      }
    }
    
    if( bestIndex >= 0 )
      return bestIndex;
  }
  
  // Fourth priority: Find closest peak with any nuclide
  int bestIndex = -1;
  double bestEnergyDiff = std::numeric_limits<double>::max();
  
  for( size_t i = 0; i < m_peakEnergies.size(); ++i )
  {
    double energyDiff = std::abs(m_peakEnergies[i] - targetEnergy);
    if( energyDiff < bestEnergyDiff )
    {
      bestEnergyDiff = energyDiff;
      bestIndex = static_cast<int>(i);
    }
  }
  
  return bestIndex;
}

void SimpleActivityCalc::updateBackgroundSubtractVisibility()
{
  shared_ptr<const SpecUtils::Measurement> background = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Background);
  
  m_backgroundSubtractRow->setHidden( !background );
  if( !background )
  {
    m_fit_background_peak.reset();
    m_backgroundSubtractCheck->setChecked( false );
  }
}//void updateBackgroundSubtractVisibility()


std::shared_ptr<const PeakDef> SimpleActivityCalc::findOverlappingBackgroundPeak() const
{
  if( m_fit_background_peak )
    return m_fit_background_peak;
  
  shared_ptr<const PeakDef> currentPeak = getCurrentPeak();
  if( !currentPeak )
    return nullptr;
  
  // Get background spectrum
  const shared_ptr<const SpecMeas> background = m_viewer->measurment(SpecUtils::SpectrumType::Background);
  if( !background )
    return nullptr;
  
  const set<int> &back_samples = m_viewer->displayedSamples(SpecUtils::SpectrumType::Background);
  if( back_samples.empty() )
    return nullptr;
  
  shared_ptr<const deque<shared_ptr<const PeakDef>>> back_peaks = background->peaks(back_samples);
  if( !back_peaks || back_peaks->empty() )
    return nullptr;
  
  const double mean = currentPeak->mean();
  const double fwhm = currentPeak->fwhm();
  
  // Look for background peaks that overlap with the foreground peak
  for( const shared_ptr<const PeakDef> &peak : *back_peaks )
  {
    assert( peak );
    const double energy_diff = fabs(peak->mean() - mean);
    
    // Consider overlapping if within 1 FWHM
    if( energy_diff <= fwhm )
      return peak;
  }//for( const shared_ptr<const PeakDef> &peak : *back_peaks )
  
  return nullptr;
}//shared_ptr<const PeakDef> findOverlappingBackgroundPeak() const


void SimpleActivityCalc::handleAgeChanged()
{
  m_peakBeforeChanges.reset();
  updateNuclideInfo();  // For the branching ratio at this age, and to fill in the default age if there is none now
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}

void SimpleActivityCalc::handleDistanceChanged()
{
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}

void SimpleActivityCalc::handleDetectorChanged( std::shared_ptr<DetectorPeakResponse> new_drf )
{
  // Check if this is a fixed geometry detector and hide/show distance and geometry rows
  if( new_drf )
  {
    const bool isFixedGeom = new_drf->isFixedGeometry();
          m_distanceRow->setHidden( isFixedGeom );
  }
  
  updateGeometryOptions();
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}

bool SimpleActivityCalc::thicknessIsRadius() const
{
  return !m_radiusShown.empty() && (m_shieldingSelect->thicknessEdit()->text() == m_radiusShown);
}


void SimpleActivityCalc::restoreEnteredThickness()
{
  if( geometryTypeFromString( m_geometrySelect->currentText().key() ) == SimpleActivityGeometryType::SelfAttenuating )
    return;
  
  if( thicknessIsRadius() )
  {
    m_shieldingSelect->thicknessEdit()->setText( m_enteredThickness );
    
    // If the user just made the shielding generic, its areal density is the one of the radius
    const std::shared_ptr<const Material> material = m_shieldingSelect->currentMaterial();
    if( m_shieldingSelect->isGenericMaterial() && material )
    {
      const double ad = material->density * PhysicalUnits::stringToDistance( m_enteredThickness.toUTF8() ) / PhysicalUnits::g_per_cm2;
      m_shieldingSelect->arealDensityEdit()->setValue( static_cast<float>( std::min( ad, GammaInteractionCalc::sm_max_areal_density_g_cm2 ) ) );
    }
  }//if( thicknessIsRadius() )
  
  m_radiusShown = m_enteredThickness = WString();
}//void restoreEnteredThickness()


void SimpleActivityCalc::handleGeometryChanged()
{
  restoreEnteredThickness();
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}

void SimpleActivityCalc::handleShieldingChanged()
{
  updateGeometryOptions();
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}

void SimpleActivityCalc::handleSpectrumChanged()
{
  m_fit_background_peak.reset();
  updatePeakListAndSelection();
  updateBackgroundSubtractVisibility();
  scheduleRender( UpdateResult );
}

void SimpleActivityCalc::handleBackgroundSubtractChanged()
{
  if( m_backgroundSubtractCheck->isChecked() )
  {
    // Check if there's an overlapping background peak
    shared_ptr<const PeakDef> back_peak = findOverlappingBackgroundPeak();
    if( !back_peak )
    {
      shared_ptr<const SpecUtils::Measurement> background = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Background);
      if( !background || (background->num_gamma_channels() < 10) )
      {
        // We dont expect this to happen
        passMessage( "No background spectrum displayed.", WarningWidget::WarningMsgHigh );
        m_backgroundSubtractCheck->setChecked( false );
        return;
      }
      
      shared_ptr<const deque<shared_ptr<const PeakDef>>> peaks = m_viewer->peakModel()->peaks();
      if( !peaks || !m_currentPeak )
      {
        // We never expect this to happen
        passMessage( "No peak currently selected.", WarningWidget::WarningMsgHigh );
        m_backgroundSubtractCheck->setChecked( false );
        return;
      }
        
      vector<shared_ptr<const PeakDef>> roi_peaks;
      
      for( const auto &peak : *peaks )
      {
        if( peak->continuum() == m_currentPeak->continuum() )
          roi_peaks.push_back( peak );
      }
      
      assert( roi_peaks.size() >= 1 );
      if( roi_peaks.empty() )
      {
        // We never expect this to happen
        passMessage( "Unexpected difficulty getting ROI peaks.", WarningWidget::WarningMsgHigh );
        m_backgroundSubtractCheck->setChecked( false );
        return;
      }
      
      shared_ptr<PeakContinuum> back_cont = make_shared<PeakContinuum>( *roi_peaks.front()->continuum() );
      shared_ptr<const SpecUtils::EnergyCalibration> cal = background->energy_calibration();
      
      if( !cal
         || !cal->valid()
         || (back_cont->upperEnergy() > cal->upper_energy())
         || (back_cont->lowerEnergy() < cal->lower_energy()) )
      {
        // We pretty much dont expect this to happen
        passMessage( "ROI is outside of background spectrum range.", WarningWidget::WarningMsgHigh );
        m_backgroundSubtractCheck->setChecked( false );
        return;
      }//
      
      vector<double> means, sigmas;
      vector<PeakDef> background_roi_peaks;
      for( const shared_ptr<const PeakDef> &peak : roi_peaks )
      {
        PeakDef p = *peak;
        p.setContinuum( back_cont );
        means.push_back( p.mean() );
        sigmas.push_back( p.sigma() );
        background_roi_peaks.push_back( p );
      }
      
      try
      {
        // First, we'll re-fit the continuum and peak amplitudes at fixed mean and skews, then we'll do a full re-fit
        const size_t start_channel = background->find_gamma_channel(back_cont->lowerEnergy());
        const size_t end_channel = background->find_gamma_channel(back_cont->upperEnergy());
        assert( end_channel < cal->num_channels() );
        
        const size_t nchannel = (1 + end_channel) - start_channel;
        const float * const energies = cal->channel_energies()->data() + start_channel;
        const float * const data = background->gamma_channel_contents()->data() + start_channel;
        const PeakContinuum::OffsetType cont_type = back_cont->type();
        const double ref_energy = back_cont->referenceEnergy();
        const PeakDef::SkewType skew_type = m_currentPeak->skewType();
        const size_t num_skew = PeakDef::num_skew_parameters( skew_type );
        const double * const skew_pars = m_currentPeak->coefficients() + PeakDef::CoefficientType::SkewPar0;

        const vector<PeakDef> dummy_fixed_amp_peaks;
        vector<double> amplitudes, continuum_coeffs, amplitudes_uncerts, continuum_coeffs_uncerts;

        PeakFit::fit_amp_and_offset_imp( energies, data, static_cast<const float *>( nullptr ),
                           nchannel, cont_type,
                           nullptr, ref_energy,
                           means, sigmas, dummy_fixed_amp_peaks, skew_type, skew_pars,
                           amplitudes, continuum_coeffs, amplitudes_uncerts, continuum_coeffs_uncerts,
                           static_cast<double *>( nullptr ) );

        // fit_amp_and_offset_imp returns only the polynomial terms; setParameters expects the
        //  peak-CDF step coefficients appended (zero here, since none were fit).
        for( size_t k = 0; k < PeakContinuum::num_cdf_step_pars( cont_type ); ++k )
        {
          continuum_coeffs.push_back( 0.0 );
          continuum_coeffs_uncerts.push_back( 0.0 );
        }

        back_cont->setParameters( ref_energy, continuum_coeffs, continuum_coeffs_uncerts );
        
        vector<PeakDef> updated_back_roi_peaks;
        for( size_t i = 0; i < background_roi_peaks.size(); ++i )
        {
          PeakDef p = background_roi_peaks[i];
          if( amplitudes[i] <= 0.0 )
            continue;
          p.setAmplitude( amplitudes[i] );
          p.setAmplitudeUncert( amplitudes_uncerts[i] );
          updated_back_roi_peaks.push_back( p );
        }//for( size_t i = 0; i < background_roi_peaks.size(); ++i )
        
        if( updated_back_roi_peaks.empty() )
        {
          SimpleDialog *dialog = SimpleDialog::make( "", WString::tr("sac-error-no-background-peak") );
          dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
          m_backgroundSubtractCheck->setChecked( false );
          return;
        }
        
        const double lower_x = back_cont->lowerEnergy();
        const double upper_x = back_cont->upperEnergy();
        const double ncausalitysigma = -1.0;
        const double stat_threshold = -1.0;
        const double hypothesis_threshold = -1.0;
        const Wt::WFlags<PeakFitLM::PeakFitLMOptions> fit_options( PeakFitLM::PeakFitLMOptions::SmallRefinementOnly );
        std::shared_ptr<const PeakFitDetPrefs> sacFitPrefs = m_viewer->measurment( SpecUtils::SpectrumType::Foreground )
          ? m_viewer->measurment( SpecUtils::SpectrumType::Foreground )->peakFitDetPrefs() : nullptr;
        assert( sacFitPrefs );
        const PeakFitUtils::CoarseResolutionType sacDetType
          = PeakFitUtils::effective_det_type( sacFitPrefs, background,
                                              m_viewer->measurment( SpecUtils::SpectrumType::Background ) );

        const vector<PeakDef> fit_peaks = fitPeaksInRange( lower_x, upper_x,
                                             ncausalitysigma, stat_threshold, hypothesis_threshold, updated_back_roi_peaks,
                                             background, fit_options, sacDetType );
        
        double min_dist = 9999.9;
        std::shared_ptr<const PeakDef> background_peak;
        for( const PeakDef &p : fit_peaks )
        {
          const double diff = fabs(p.mean() - m_currentPeak->mean());
          if( diff < min_dist )
          {
            min_dist = diff;
            if( diff < m_currentPeak->fwhm() )
              background_peak = make_shared<PeakDef>( p );
          }
        }//
        
        if( !background_peak )
        {
          SimpleDialog *dialog = SimpleDialog::make( "", WString::tr("sac-error-no-background-peak") );
          dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
          m_backgroundSubtractCheck->setChecked( false );
          return;
        }

        SimpleDialog *dialog = SimpleDialog::make( WString::tr("sac-use-fit-background-peak"), "" );
        
        D3SpectrumDisplayDiv *spectrum = dialog->contents()->addNew<D3SpectrumDisplayDiv>();
        spectrum->clicked().preventPropagation();
        spectrum->setThumbnailMode();
        spectrum->resize( 250, 200 );
        spectrum->setData( background, false );
        const std::shared_ptr<PeakModel> pmodel = PeakModel::create();
        pmodel->setNoSpecMeasBacking();
        pmodel->setForeground( background );
        spectrum->setPeakModel( pmodel );
        pmodel->addPeaks( fit_peaks );
        const double dx = upper_x - lower_x;

        // Setting the x-axis range now doesnt seem to work, so we'll "post" it - which seems to work
        spectrum->setXAxisRange( lower_x - 0.5*dx, upper_x + 0.5*dx );
        // Wt4: this dialog (and its `spectrum`) may be dismissed before this 100ms callback fires;
        //  re-resolve via findById() instead of capturing the raw pointer -> avoids use-after-free.
        const string spectrumid = spectrum->id();
        WServer::instance()->schedule( std::chrono::milliseconds(100), wApp->sessionId(), [spectrumid, lower_x, upper_x, dx](){
          D3SpectrumDisplayDiv *spectrum = dynamic_cast<D3SpectrumDisplayDiv *>( wApp->domRoot() ? wApp->domRoot()->findById(spectrumid) : nullptr );
          if( spectrum )
          {
            spectrum->setXAxisRange( lower_x - 0.5*dx, upper_x + 0.5*dx );
            wApp->triggerUpdate();
          }
        } );
        
        WPushButton *okay_btn = dialog->addButton( WString::tr("Yes"), WidgetUtils::ButtonRole::Affirm );
        WPushButton *no_btn = dialog->addButton( WString::tr("No"), WidgetUtils::ButtonRole::Dismiss );
        okay_btn->clicked().connect( this, [this, background_peak](){ setFitBackgroundPeak( background_peak ); } );
        no_btn->clicked().connect( m_backgroundSubtractCheck, &WCheckBox::setUnChecked );
      }catch( std::exception &e )
      {
        SimpleDialog *dialog = SimpleDialog::make( "", WString::tr("sac-error-fitting-background-peak").arg(e.what()) );
        dialog->addButton( WString::tr( "Okay" ), WidgetUtils::ButtonRole::Affirm );
        m_backgroundSubtractCheck->setChecked( false );
        return;
      }
      
      return;
    }//if( !back_peak )
  }//if( m_backgroundSubtractCheck->isChecked() )
  
  scheduleRender( UpdateResult );
  scheduleRender( AddUndoRedoStep );
}//void handleBackgroundSubtractChanged()


void SimpleActivityCalc::setFitBackgroundPeak( const shared_ptr<const PeakDef> peak )
{
  shared_ptr<const SpecUtils::Measurement> background = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Background);
  shared_ptr<SpecMeas> back = m_viewer->measurment(SpecUtils::SpectrumType::Background);
  const std::set<int> &samples = m_viewer->displayedSamples(SpecUtils::SpectrumType::Background);
  if( !background || !back || samples.empty() )
  {
    passMessage( "Error getting background to set peaks.", WarningWidget::WarningMsgHigh );
    m_backgroundSubtractCheck->setUnChecked();
  }else
  {
    m_fit_background_peak = peak;
  }
  
  scheduleRender( AddUndoRedoStep );
  scheduleRender( UpdateResult );
}//void setFitBackgroundPeak( const std::vector<PeakDef> &peaks );


void SimpleActivityCalc::handlePeaksChanged()
{
  m_fit_background_peak.reset();
  
  updatePeakListAndSelection();
  
  scheduleRender( UpdateResult );
}//void handlePeaksChanged()


void SimpleActivityCalc::scheduleRender( RenderActions action )
{
  m_renderFlags |= action;
  WContainerWidget::scheduleRender();
}


void SimpleActivityCalc::updateResult()
{
  // Clear previous results
  m_resultText->setText( "" );
  m_errorText->setText( "" );
  m_errorText->hide();
  
  // Validate inputs
  auto peak = getCurrentPeak();
  if( !peak )
  {
    m_errorText->setText( WString::tr("sac-error-no-peak") );
    m_errorText->show();
    return;
  }
  
  if( !m_detectorDisplay || !m_detectorDisplay->detector() )
  {
    m_errorText->setText( WString::tr("sac-error-no-detector") );
    m_errorText->show();
    return;
  }
  
  // The distance is not shown, or used, for fixed-geometry detectors
  if( !m_detectorDisplay->detector()->isFixedGeometry()
     && m_distanceEdit && (m_distanceEdit->validate() != Wt::ValidationState::Valid) )
  {
    m_errorText->setText( WString::tr("sac-error-invalid-distance") );
    m_errorText->show();
    return;
  }
  
  try
  {
    shared_ptr<const GadrasShieldScatter> scatter = get_scatter_table();
    
    const SimpleActivityCalcInput input = createCalcInput();
    const SimpleActivityCalcResult result = performCalculation( input, scatter.get() );
    
    if( !result.successful )
    {
      m_errorText->setText( WString::fromUTF8("Calculation error: ") + WString::fromUTF8(result.errorMessage) );
      m_errorText->show();
      return;
    }
    
    const bool useBq = UserPreferences::preferenceValue<bool>( "DisplayBecquerel", m_viewer );
    
    if( result.activity > 0.0 )
    {
      string resultStr;
      
      switch( input.geometryType )
      {
        case SimpleActivityGeometryType::Point:
        case SimpleActivityGeometryType::TraceSrc:
        case SimpleActivityGeometryType::SelfAttenuating:
        {
          // For fixed-geometry detectors, the activity may be per area or mass
          const string &postfix = DetectorPeakResponse::det_eff_geom_type_postfix( input.detector->geometryType() );
          resultStr = "<span class=\"Activity\">Activity: " + PhysicalUnits::printToBestActivityUnits(result.activity, 2, !useBq ) + postfix;
          if( result.activityUncertainty > 0.0 )
            resultStr += " ± " + PhysicalUnits::printToBestActivityUnits(result.activityUncertainty, 2, !useBq ) + postfix;
          resultStr += "</span>";
          
          if( input.geometryType == SimpleActivityGeometryType::SelfAttenuating )
          {
            const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
            const SandiaDecay::Nuclide * const nuc = input.peak ? input.peak->parentNuclide() : nullptr;
            const SandiaDecay::Element *el = (db && nuc) ? db->element( nuc->atomicNumber ) : nullptr;
            assert( el );
            if( el )
            {
              //input.shielding.push_back( info );
              double mass_frac = 1.0;
              assert( !input.shielding.empty() );
              if( !input.shielding.empty() )
              {
                auto pos = input.shielding.front().m_nuclideFractions_.find(el);
                
                assert( pos != end(input.shielding.front().m_nuclideFractions_)
                       && !pos->second.empty()
                       && (get<0>(pos->second.front()) == nuc) );
                if( (pos != end(input.shielding.front().m_nuclideFractions_))
                   && !pos->second.empty() )
                {
                  const tuple<const SandiaDecay::Nuclide *,double,bool> &nucinfo = pos->second.front();
                  assert( get<0>(nucinfo) == nuc );
                  if( get<0>(nucinfo) == nuc )
                    mass_frac = get<1>(nucinfo);
                }//
                //input.shielding.front().m_nuclideFractions_[el].fr
              }//if( !input.shielding.empty()
              
              resultStr += "<span class=\"MassFrac\">(" + nuc->symbol + " as " + SpecUtils::printCompact(100.0*mass_frac,3) + "% of "
                           + el->symbol  + ")</span>";
            }
            
            if( result.sourceDimensions > 0.0 )
            {
              const std::string dimStr = PhysicalUnits::printToBestLengthUnits(result.sourceDimensions);
              resultStr += "<span class=\"SrcRad\">Source radius: " + dimStr + "</span>";
              
              if( !thicknessIsRadius() )
                m_enteredThickness = m_shieldingSelect->thicknessEdit()->text();
              m_shieldingSelect->setSphericalThickness( result.sourceDimensions );
              m_radiusShown = m_shieldingSelect->thicknessEdit()->text();
            }
            if( result.nuclideMass > 0.0 )
            {
              const std::string srcMassStr = PhysicalUnits::printToBestMassUnits(result.nuclideMass);
              resultStr += "<span class=\"NucMass\">" + string(nuc ? nuc->symbol : "null") + " mass: " + srcMassStr + "</span>";
            }
          }//if( input.geometryType == SimpleActivityGeometryType::SelfAttenuating )
          
          break;
        }//case SimpleActivityGeometryType::Point, TraceSrc, SelfAttenuating
          
        case SimpleActivityGeometryType::Plane:
        {
          // We will make the activity per cm2.
          assert( (input.shielding.size() == 0) || (input.shielding.size() == 1) );
          
          const double activity_cm2 = result.activity * PhysicalUnits::cm2;
            
          resultStr = "<span class=\"Activity\">Act/cm<sup>2</sup>: " + PhysicalUnits::printToBestActivityUnits(activity_cm2, 2, !useBq );
          if( result.activityUncertainty > 0.0 )
          {
            const double uncert_cm2 = result.activityUncertainty * PhysicalUnits::cm2;
            resultStr += " ± " + PhysicalUnits::printToBestActivityUnits(uncert_cm2, 2, !useBq );
          }
          resultStr += "</span>";
          
          break;
        }//case SimpleActivityGeometryType::Plane:
      }//switch( input.geometryType )
      
      if( result.source_dose.has_value() )
      {
        const string dosestr = PhysicalUnits::printToBestEquivalentDoseRateUnits( *result.source_dose, 2, useBq );
        resultStr += "<span class=\"DoseTxt\">estimated dose: " + dosestr + "</span>";
      }//if( result.source_dose.has_value() )

      // Say whether the uncertainty includes the detector efficiency's, and what kind.
      {
        const auto pct = []( const double frac ) -> string {
          return SpecUtils::printCompact( 100.0*frac, 2 );
        };

        WString note;
        switch( result.drfUncertUsed )
        {
          case ShieldingSourceFitCalc::DrfUncertUsed::None:
            note = WString::tr("sac-drf-uncert-none");
            break;
          case ShieldingSourceFitCalc::DrfUncertUsed::Stated:
            note = WString::tr("sac-drf-uncert-stated").arg( pct(result.drfEffFracUncert) );
            break;
          case ShieldingSourceFitCalc::DrfUncertUsed::GeometryModelOnly:
            note = WString::tr("sac-drf-uncert-model-only").arg( pct(result.drfEffFracUncert) );
            break;
          case ShieldingSourceFitCalc::DrfUncertUsed::IncludesAssumed:  //not requested here
            note = WString::tr("sac-drf-uncert-assumed").arg( pct(result.drfEffFracUncert) );
            break;
        }//switch( result.drfUncertUsed )
        resultStr += "<span class=\"DrfUncertNote\">" + note.toUTF8() + "</span>";
      }

      for( const string &warning : result.warnings )
        resultStr += "<span class=\"FitWarning\">" + Wt::Utils::htmlEncode( warning ) + "</span>";
      
      m_resultText->setText( WString::fromUTF8(resultStr) );
    }else
    {
      m_errorText->setText( "Unable to calculate activity" );
      m_errorText->show();
    }
  }catch( const std::exception &e )
  {
    m_errorText->setText( WString::fromUTF8("Calculation error: ") + WString::fromUTF8(e.what()) );
    m_errorText->show();
  }
}

SimpleActivityCalcInput SimpleActivityCalc::createCalcInput() const
{
  SimpleActivityCalcInput input;
  
  // Get current peak
  const shared_ptr<const PeakDef> spectrum_peak = getCurrentPeak();
  
  if( !spectrum_peak || !spectrum_peak->parentNuclide() )
    throw std::runtime_error( "No valid peak selected" );
  
  // Make a copy of the peak, so we dont mess the original up, and make sure
  //  it is marked to actually be used for act/shield fit
  shared_ptr<PeakDef> peak = make_shared<PeakDef>( *spectrum_peak );
  peak->setContinuum( make_shared<PeakContinuum>( *peak->continuum() ));
  peak->useForShieldingSourceFit( true );
  input.peak = peak;
  
  const SandiaDecay::Nuclide *nuc = input.peak ? input.peak->parentNuclide() : nullptr;
  const SandiaDecay::Transition *trans = input.peak ? input.peak->nuclearTransition() : nullptr;
  
  
  // Get foreground spectrum
  if( !m_viewer )
    throw std::runtime_error( "No InterSpec viewer available" );
    
  shared_ptr<const SpecMeas> foregroundSpecMeas = m_viewer->measurment( SpecUtils::SpectrumType::Foreground );
  if( !foregroundSpecMeas )
    throw std::runtime_error( "No foreground spectrum available" );
  
  // Get the detector
  input.detector = foregroundSpecMeas->detector();
  if( !input.detector )
    throw std::runtime_error( "No detector response available" );
  
  // Get spectra
  input.foreground = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Foreground);
  input.background = m_viewer->displayedHistogram(SpecUtils::SpectrumType::Background);
  
  if( !input.foreground )
    throw std::runtime_error( "Could not get foreground spectrum" );

  if( input.background )
    input.background_sf = m_viewer->displayScaleFactor(SpecUtils::SpectrumType::Background);

  // Set up background peak if background subtract is checked
  if( m_backgroundSubtractCheck->isChecked() )
  {
    input.background_peak = findOverlappingBackgroundPeak();
    if( !input.background_peak )
      throw std::runtime_error( "Background subtract checked but no overlapping background peak found" );
  }
  
  // With both of its inputs blank a generic shielding is no shielding, but with one of them it is not known what gets through it.  The
  //  other geometries do not take a generic shielding.
  const auto check_shielding = [this](){
    if( m_shieldingSelect->isIncompleteGeneric() )
      throw std::runtime_error( WString::tr("sac-error-incomplete-shielding").toUTF8() );
  };//check_shielding lambda
  
  // Set up geometry and distance
  if( input.detector->isFixedGeometry() )
  {
    input.distance = 0.0;
    input.geometryType = SimpleActivityGeometryType::Point;
    
    check_shielding();
    if( !m_shieldingSelect->isNoShielding() )
      input.shielding.push_back( m_shieldingSelect->toShieldingInfo() );
  }else
  {
    try
    {
      input.distance = PhysicalUnits::stringToDistance( m_distanceEdit->text().toUTF8() );
    }catch( const std::exception &e )
    {
      throw std::runtime_error( "Invalid distance: " + std::string(e.what()) );
    }
    
    const std::string geom_key = m_geometrySelect->currentText().key();
    input.geometryType = geometryTypeFromString( geom_key );
    
    switch( input.geometryType )
    {
      case SimpleActivityGeometryType::Point:
      {
        check_shielding();
        if( !m_shieldingSelect->isNoShielding() )
        {
          ShieldingSourceFitCalc::ShieldingInfo info = m_shieldingSelect->toShieldingInfo();
          input.shielding.push_back( info );
        }//if( !m_shieldingSelect->isNoShielding() )
        
        break;
      }//case SimpleActivityGeometryType::Point:
        
      case SimpleActivityGeometryType::Plane:
      {
        check_shielding();
        if( !m_shieldingSelect->isNoShielding() )
        {
          ShieldingSourceFitCalc::ShieldingInfo info = m_shieldingSelect->toShieldingInfo();
          input.shielding.push_back( info );
        }//if( !m_shieldingSelect->isNoShielding() )
        
        break;
      }//case SimpleActivityGeometryType::Plane:
        
        
      case SimpleActivityGeometryType::SelfAttenuating:
      {
        if( m_shieldingSelect->isNoShielding() || m_shieldingSelect->isGenericMaterial() )
          throw runtime_error( "You must have a material shielding defined for self-attenuation." );
          
        ShieldingSourceFitCalc::ShieldingInfo info = m_shieldingSelect->toShieldingInfo();
        assert( info.m_material );
        if( !info.m_material )
          throw runtime_error( "No valid material defined for self-attenuation." );
        
        info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
        info.m_isGenericMaterial = false;
        info.m_dimensions[0] = 1.0*PhysicalUnits::cm; //staring radius
        info.m_fitDimensions[0] = true;
        info.m_fitDimensions[1] = info.m_fitDimensions[2] = false;
        
        const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
        if( !db )
          throw runtime_error( "Invalid SandiaDecayDataBase?!?" );
        
        const SandiaDecay::Element * const el = db->element( nuc->atomicNumber );
        assert( el );
        if( !el )
          throw runtime_error( "Invalid element?!?" );
        
        bool has_element = false;
        double massFraction = 1.0;
        for( const pair<const SandiaDecay::Element *,float> &el_frac : info.m_material->elements )
        {
          if( el_frac.first != el )
            continue;
          
          has_element = true;
          
          // TODO: currently we are just putting the isotope in as 100% of the element... need to give the user an option to set this
          massFraction = 1.0;
          
          break;
        }
        
        for( const pair<const SandiaDecay::Nuclide *,float> &nuc_frac : info.m_material->nuclides )
        {
          if( has_element )
            break;
          has_element = (nuc_frac.first == nuc);
          if( has_element )
          {
            // TODO: currently we are just putting the isotope as given in the material... need to give the user an option to set this
            massFraction = nuc_frac.second / info.m_material->massFractionOfElementInMaterial( el );
            break;
          }
        }//
        
        if( !has_element )
          throw runtime_error( "Shielding material selected does not contain the element for the current source nuclide." );
          
        info.m_nuclideFractions_[el].push_back( {nuc,massFraction,false} );
        
        input.shielding.push_back( info );
        
        break;
      }//case SimpleActivityGeometryType::SelfAttenuating:
        
        
      case SimpleActivityGeometryType::TraceSrc:
      {
        if( m_shieldingSelect->isNoShielding() || m_shieldingSelect->isGenericMaterial() )
          throw runtime_error( "You must have a material shielding defined for trace-source." );
        
        ShieldingSourceFitCalc::ShieldingInfo info = m_shieldingSelect->toShieldingInfo();
        assert( info.m_material );
        if( !info.m_material )
          throw runtime_error( "No valid material defined for trace-source." );
        
        info.m_geometry = GammaInteractionCalc::GeometryType::Spherical;
        info.m_isGenericMaterial = false;
        if( info.m_dimensions[0] <= 1.0*PhysicalUnits::um )
          throw runtime_error( "Shielding for trace source must have non-zero thickness" );
        
        info.m_fitDimensions[0] = info.m_fitDimensions[1] = info.m_fitDimensions[2] = false;
        
        ShieldingSourceFitCalc::TraceSourceInfo trace_info;
        trace_info.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        trace_info.m_fitActivity = true;
        trace_info.m_nuclide = nuc;
        trace_info.m_activity = 1.0E-6*PhysicalUnits::curie;  //starting value only
        trace_info.m_relaxationDistance = 0.0; //not applicable
        
        info.m_traceSources.push_back( trace_info );
        
        input.shielding.push_back( info );
        break;
      }//case SimpleActivityGeometryType::TraceSrc
    }//switch( input.geometryType )
  }//if( !input.detector->isFixedGeometry() ) / else
  
  
  // Use the entered age only if the age can be set, and the selected line depends on it (see updateNuclideInfo)
  const bool nuc_ageable = !PeakDef::ageSetNotAllowed( nuc );
  const bool line_ages = nuc_ageable
                         && (!trans || !trans->parent || AgeSensitivity::line_depends_on_age( nuc, trans->parent ));

  input.age = nuc_ageable ? PeakDef::defaultDecayTime( nuc ) : AgeSensitivity::fixed_age( nuc );
  if( line_ages )
    input.age = enteredAge( nuc );
  
  return input;
}//createCalcInput()


SimpleActivityCalcResult SimpleActivityCalc::performCalculation( const SimpleActivityCalcInput& input,
                                                                const GadrasShieldScatter * const scatter )
{
  SimpleActivityCalcResult result;
  
  try
  {
    if( !input.peak )
      throw runtime_error( "No peak provided." );
      
    if( !input.detector || !input.detector->isValid() )
      throw runtime_error( "No detector efficiency provided." );
    
    const SandiaDecay::Nuclide *nuc = input.peak->parentNuclide();
    if( !nuc )
      throw runtime_error( "No nuclide associated with input peak." );
    
    if( input.background_peak )
    {
      if( fabs(input.background_peak->mean() - input.peak->mean()) > input.peak->fwhm() )
        throw runtime_error( "Background peak mean greater than 1 FWHM away from foreground peak." );
    }
    
    assert( !input.detector->isFixedGeometry() || (input.geometryType == SimpleActivityGeometryType::Point) );
    if( input.detector->isFixedGeometry() && (input.geometryType != SimpleActivityGeometryType::Point) )
      throw runtime_error( "Fixed geometry detector efficiencies must be point geometry" );
    
    // Set up the data structures required by the framework
    ShieldingSourceFitCalc::ShieldingSourceFitOptions fit_options;
    fit_options.multiple_nucs_contribute_to_peaks = true;
    fit_options.attenuate_for_air = (!input.detector || !input.detector->isValid() || !input.detector->isFixedGeometry());
    fit_options.account_for_decay_during_meas = false;
    fit_options.photopeak_cluster_sigma = 1.25;
    fit_options.background_peak_subtract = !!input.background_peak;
    fit_options.same_age_isotopes = false;

    // Propagate the efficiency uncertainty (the stated part, and any geometry-model part - see
    //  ShieldingSourceFitOptions::drf_uncert_include_assumed) - but only ask when the DRF reports one
    //  at the energy of the peak, else the fit warns it was requested and unavailable.
    const double gamma_energy = input.peak->gammaParticleEnergy();
    const DrfModifyCalc::UncertSummary drf_uncert
                = DrfModifyCalc::uncertSummary( *input.detector, static_cast<float>(gamma_energy), input.distance );
    fit_options.drf_uncert_method = (drf_uncert.valid && (drf_uncert.total > 0.0))
                                    ? ShieldingSourceFitCalc::DrfUncertaintyMethod::ErrorPropagation
                                    : ShieldingSourceFitCalc::DrfUncertaintyMethod::None;
    
    // Set up source definition
    ShieldingSourceFitCalc::SourceFitDef source;
    source.nuclide = nuc;
    source.activity = 1.0 * PhysicalUnits::curie; // will be fit
    source.fitActivity = true;
    source.fitAge = false; // Don't fit age, use user-specified value
    source.age = input.age;
    source.ageDefiningNuc = nullptr;
    
    vector<ShieldingSourceFitCalc::ShieldingInfo> shielding = input.shielding;
    GammaInteractionCalc::GeometryType geometry = GammaInteractionCalc::GeometryType::Spherical;
    
    switch( input.geometryType )
    {
      case SimpleActivityGeometryType::Point:
      {
        geometry = GammaInteractionCalc::GeometryType::Spherical;
        source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
        break;
      }//case SimpleActivityGeometryType::Point:
        
      case SimpleActivityGeometryType::Plane:
      {
        if( input.detector->isFixedGeometry() )
          throw std::logic_error( "Infinite plane source not allowed for fixed geometry detector" );
        
        ShieldingSourceFitCalc::TraceSourceInfo trace_info;
        trace_info.m_type = GammaInteractionCalc::TraceActivityType::TotalActivity;
        trace_info.m_fitActivity = true;
        trace_info.m_nuclide = nuc;
        trace_info.m_activity = 1.0E-6*PhysicalUnits::curie; //starting value only
        trace_info.m_relaxationDistance = 0.0; //not applicable
          
        ShieldingSourceFitCalc::ShieldingInfo trace_shield;
        trace_shield.m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
        trace_shield.m_isGenericMaterial = false;
        trace_shield.m_forFitting = true;
        
        const SandiaDecay::SandiaDecayDataBase *db = DecayDataBaseServer::database();
        if( !db )
          throw runtime_error( "Failed to get SandiaDecayDataBase!?!" );
        
        // Use MaterialDB::materialFromChemicalFormula to create the air material
        try
        {
          const std::shared_ptr<const Material> mat
            = MaterialDB::materialFromChemicalFormula( "N0.7553O0.2318Ar0.0129 d=0.00129", db );
          if( !mat )
            throw runtime_error( "Failed to make air." );

#ifndef NDEBUG
          const std::shared_ptr<const MaterialDB> matdb = MaterialDB::instance();
          const std::shared_ptr<const Material> air = matdb ? matdb->material( "Air" ) : nullptr;
          assert( air );
          if( air )
          {
            assert( fabs(air->density - mat->density) < 0.001*std::max(air->density,mat->density) );
            assert( mat->elements.size() == air->elements.size() );

            for( const auto &a : mat->elements )
            {
              bool found = false;
              for( const auto &b : air->elements )
              {
                if( b.first == a.first )
                {
                  assert( fabs(a.second - b.second) < 0.001*std::max(a.second, b.second) );
                  found = true;
                  break;
                }
              }
              assert( found );
            }//for( const auto &a : mat->elements )
          }//if( air )
#endif //#ifndef NDEBUG

          trace_shield.m_material = mat;
        }catch( std::exception & )
        {
          throw logic_error( "Failed to define air." );
        }
          
        trace_shield.m_dimensions[0] = 50.0*PhysicalUnits::meter; //radius
        trace_shield.m_dimensions[1] = 1.0*PhysicalUnits::mm;     //half-length
        trace_shield.m_dimensions[2] = 0.0; //N/A
        trace_shield.m_fitDimensions[0] = trace_shield.m_fitDimensions[1] = trace_shield.m_fitDimensions[2] = false;
        trace_shield.m_traceSources.push_back( trace_info );
          
        shielding.insert( begin(shielding), trace_shield ); //Make sure goes in the front
          
        assert( (shielding.size() == 1) || (shielding.size() == 2) );
        if( shielding.size() > 1 )
        {
          if( shielding.size() != 2 )
            throw runtime_error( "Only a single shielding is allowed" );
          
          ShieldingSourceFitCalc::ShieldingInfo &shield = shielding[1];
          if( shield.m_isGenericMaterial )
          {
            assert( shield.m_geometry == GammaInteractionCalc::GeometryType::NumGeometryType );
          }else
          {
            assert( shield.m_geometry == GammaInteractionCalc::GeometryType::Spherical );
            if( shield.m_geometry != GammaInteractionCalc::GeometryType::Spherical )
              throw runtime_error( "Wrong geometry of shielding for inifinite plain." );
            
            shield.m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
            
            const double thickness = shield.m_dimensions[0];
            shield.m_dimensions[0] = trace_shield.m_dimensions[0]; //radius
            shield.m_dimensions[1] = thickness;
            trace_shield.m_dimensions[2] = 0.0; //N/A
            shield.m_fitDimensions[0] = shield.m_fitDimensions[1] = shield.m_fitDimensions[2] = false;
          }//if( shield.m_isGenericMaterial ) / else
        }//if( shielding.size() > 1 )
        
        geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
        source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
        
        
        if( (shielding.size() != 1) && (shielding.size() != 2) )
          throw runtime_error( "Invalid inifinite plane input - must have 1 or 2 shieldings." );
        
        if( shielding[0].m_traceSources.size() != 1 )
          throw runtime_error( "Invalid inifinite plane input - must have trace-source defined." );
  
        assert( shielding[0].m_geometry == GammaInteractionCalc::GeometryType::CylinderEndOn );
        if( shielding[0].m_geometry != GammaInteractionCalc::GeometryType::CylinderEndOn )
          throw logic_error( "Unexpected trace source geometery" );
        
        break;
      }//case SimpleActivityGeometryType::Plane:
        
      case SimpleActivityGeometryType::SelfAttenuating:
      {
        if( input.detector->isFixedGeometry() )
          throw std::logic_error( "Self attenuating source not allowed for fixed geometry detector" );
        
        source.fitActivity = false;
        geometry = GammaInteractionCalc::GeometryType::Spherical;
        source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
        if( shielding.empty() )
          throw runtime_error( "You must have a shielding defined for a self-attenuating source." );
        
        const ShieldingSourceFitCalc::ShieldingInfo &shield = shielding.front();
        if( !shield.m_material || shield.m_isGenericMaterial )
          throw logic_error( "No material defined for self-attenuating source" );
        
        if( shield.m_geometry != GammaInteractionCalc::GeometryType::Spherical )
          throw logic_error( "Geometry for self-attenuating source not spherical" );
        
        if( (shield.m_nuclideFractions_.size() != 1)
           || (begin(shield.m_nuclideFractions_)->second.size() != 1) )
          throw logic_error( "No source nuclides defined for self attenuation" );
        
        if( get<0>(begin(shield.m_nuclideFractions_)->second.front()) != nuc )
          throw logic_error( "Self-attenuating nuclide doesnt match to peak" );
        
        break;
      }//case SimpleActivityGeometryType::SelfAttenuating:
        
      case SimpleActivityGeometryType::TraceSrc:
      {
        if( input.detector->isFixedGeometry() )
          throw std::logic_error( "Trace source not allowed for fixed geometry detector" );
        
        geometry = GammaInteractionCalc::GeometryType::Spherical;
        source.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
        if( shielding.empty() )
          throw runtime_error( "You must have a shielding defined for a trace source." );
        
        break;
      }//case SimpleActivityGeometryType::TraceSrc:
    }//switch( input.geometryType )
    
    vector<ShieldingSourceFitCalc::SourceFitDef> src_definitions( 1, source );
    
    
    // Create peak collections for the calculation
    deque<std::shared_ptr<const PeakDef>> foreground_peaks( 1, input.peak );
    shared_ptr<const deque<shared_ptr<const PeakDef>>> background_peaks;
    if( input.background_peak )
    {
      auto bg_peaks = make_shared<deque<shared_ptr<const PeakDef>>>();
      bg_peaks->push_back( input.background_peak );
      background_peaks = bg_peaks;
    }
    
      
    // Create the fitting function
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput chi_input;
    chi_input.config.distance = input.distance;
    chi_input.config.geometry = geometry;
    chi_input.config.shieldings = shielding;
    chi_input.config.sources = src_definitions;
    chi_input.config.options = fit_options;
    chi_input.detector = input.detector;
    chi_input.foreground = input.foreground;
    chi_input.background = input.background;
    chi_input.foreground_peaks = foreground_peaks;
    chi_input.background_peaks = background_peaks;
    chi_input.background_sf = input.background_sf;

    pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> fcn_pars =
      GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
    
    // If the source does not give counts in the peak, the fit would just give back the activity it starts with
    const WString no_counts_msg = WString::tr("sac-error-no-counts-expected")
                                    .arg( nuc->symbol ).arg( SpecUtils::printCompact(gamma_energy, 5) );
    SandiaDecay::NuclideMixture mixture;
    mixture.addNuclideByActivity( nuc, GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_activityUnits );
    map<double,double> gamma_yield;
    GammaInteractionCalc::ShieldingSourceChi2Fcn::cluster_peak_activities( gamma_yield,
              GammaInteractionCalc::ShieldingSourceChi2Fcn::observedPeakEnergyWidths( {*input.peak} ),
              mixture, PhysicalUnits::bq, input.age, fit_options.photopeak_cluster_sigma,
              gamma_energy, false, 1.0, nullptr );
    if( !(gamma_yield[gamma_energy] > 0.0) )
      throw std::runtime_error( no_counts_msg.toUTF8() );
    
    const bool self_atten = (input.geometryType == SimpleActivityGeometryType::SelfAttenuating);
    const WString too_many_counts_msg = WString::tr("sac-error-too-many-counts")
                                          .arg( nuc->symbol ).arg( SpecUtils::printCompact(gamma_energy, 5) );
    std::unique_ptr<SelfAttenCounts> self_atten_counts;
    if( self_atten )
    {
      self_atten_counts = make_unique<SelfAttenCounts>( fcn_pars.first, fcn_pars.second, input.distance );
      const double radius = self_atten_counts->start_radius();
      if( radius <= 0.0 )
        throw std::runtime_error( too_many_counts_msg.toUTF8() );
      chi_input.config.shieldings.front().m_dimensions[0] = radius;
      fcn_pars = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( chi_input );
    }//if( self_atten )
    
    const shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams
                    = make_shared<ShieldingSourceFitCalc::FitParameters>( fcn_pars.second );
    
    auto progress = std::make_shared<ShieldingSourceFitCalc::ModelFitProgress>();
    auto fit_results = std::make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    
    auto progress_fcn = [](){
      // No progress updates needed for simple case
    };
    
    bool finished_fit_called = false;
    auto finished_fcn = [&finished_fit_called](){
      finished_fit_called = true;
    };
    
    // Do the fit
    ShieldingSourceFitCalc::fit_model( "", fcn_pars.first, inputPrams, progress, progress_fcn, fit_results, finished_fcn );
    
    if( !finished_fit_called )
      throw std::runtime_error( "Fit was cancelled or did not complete" );
      
    if( fit_results->successful != ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final )
      throw std::runtime_error( "Fit was not successful" );
      
    // Extract the activity result
    if( fit_results->fit_src_info.empty() )
      throw std::runtime_error( "No fit results available" );
      
    const ShieldingSourceFitCalc::SourceFitDef &fitResult = fit_results->fit_src_info[0];
    
    if( fitResult.nuclide != source.nuclide )
      throw std::runtime_error( "Fit result nuclide mismatch" );
    
    // The expected counts are proportional to the activity (or go up with the radius, for self-attenuating sources), so should
    //  now be the observed ones, unless there are so few of them that the fit didnt really change the activity
    const auto &comparisons = fit_results->peak_comparisons;
    if( comparisons && (comparisons->size() == 1) )
    {
      const GammaInteractionCalc::PeakResultPlotInfo &peak_info = comparisons->front();
      if( (peak_info.observedCounts > 0.0) && (fabs(peak_info.numSigmaOff) > 0.1)
         && (fabs(peak_info.expectedCounts - peak_info.observedCounts) > 0.01*peak_info.observedCounts) )
        throw std::runtime_error( (self_atten ? too_many_counts_msg : no_counts_msg).toUTF8() );
    }
    
    result.successful = true;
    result.activity = fitResult.activity;
    result.activityUncertainty = fitResult.activityUncertainty.value_or(-1.0);

    result.warnings = fit_results->warnings;
    result.drfUncertUsed = fit_results->drf_uncert_used;
    if( result.drfUncertUsed != ShieldingSourceFitCalc::DrfUncertUsed::None )
    {
      const vector<double> eff_uncerts = fcn_pars.first->peakEffFracUncerts();
      result.drfEffFracUncert = (eff_uncerts.size() == 1) ? eff_uncerts[0] : 0.0;
    }
    
    if( input.geometryType == SimpleActivityGeometryType::Plane )
    {
      assert( shielding.size() >= 1 );
      const double radius = shielding.at(0).m_dimensions[0];
      const double surface_area = PhysicalUnits::pi * radius * radius;
      
      result.activity /= surface_area;
      if( result.activityUncertainty > 0.0 )
        result.activityUncertainty /= surface_area;
    }//if( input.geometryType == SimpleActivityGeometryType::Plane )
    
    // Calculate nuclide mass
    result.nuclideMass = (result.activity / nuc->activityPerGram()) * PhysicalUnits::gram;
    
    // Check if this is self-attenuating
    result.isSelfAttenuating = self_atten;
    if( self_atten && !fit_results->final_shieldings.empty() )
    {
      result.sourceDimensions = fit_results->final_shieldings.front().m_dimensions[0]; //radius
      
      // Near the most counts that a sphere can give, they hardly depend on the radius, so the uncertainty of the fit gets larger than
      //  possible: the sphere has to fit in front of the detector.
      const double max_activity = result.activity * std::pow( input.distance/result.sourceDimensions, 3.0 );
      result.activityUncertainty = std::min( result.activityUncertainty, max_activity - result.activity );
      
      if( self_atten_counts->radius_range( 1.0 ).second <= 0.0 )
        result.warnings.push_back( WString::tr("sac-warn-nearly-most-counts").toUTF8() );
    }//if( self_atten )
    
    if( (input.geometryType == SimpleActivityGeometryType::Point)
       && !input.detector->isFixedGeometry()
       && (result.activity > 0.0)
       && scatter )
    {
      try
      {
        DoseCalc::ShieldMaterial dose_shield = DoseCalc::ShieldMaterial::generic( 14.0f );
        float shielding_ad = 0.0f;
        
        assert( (input.shielding.size() == 0) || (input.shielding.size() == 1) );
        if( input.shielding.size() )
        {
          const ShieldingSourceFitCalc::ShieldingInfo &shield = input.shielding.front();
          if( shield.m_isGenericMaterial )
          {
            dose_shield = DoseCalc::ShieldMaterial::generic( static_cast<float>( shield.m_dimensions[0] ) );
            shielding_ad = static_cast<float>( shield.m_dimensions[1] );
          }else if( shield.m_material )
          {
            // The material itself, so its attenuation is computed from its elements
            dose_shield = DoseCalc::ShieldMaterial::from_material( *shield.m_material );
            shielding_ad = static_cast<float>( shield.m_material->density * shield.m_dimensions[0] );
            //air_radius = std::max( 0.0f, static_cast<float>(input.distance - shield.m_dimensions[0]) );
          }
        }//if( input.shielding.size() )
        
        const float distance = static_cast<float>( input.distance );
        
        vector<float> energies, intensity;
        SandiaDecay::NuclideMixture mix;
        mix.addAgedNuclideByActivity( nuc, result.activity, input.age );
        const vector<SandiaDecay::EnergyRatePair> photons = mix.photons( 0.0 );
        for( const SandiaDecay::EnergyRatePair &energy_rate : photons )
        {
          energies.push_back( energy_rate.energy );
          intensity.push_back( energy_rate.numPerSecond );
        }
        
        result.source_dose = DoseCalc::gamma_dose_with_shielding( energies, intensity, dose_shield, shielding_ad,
                                                                      distance, *scatter );
      }catch( std::exception &e )
      {
        cerr << "Simple activity calc: Failed to calculate dose: " << e.what() << endl;
      }//try /catch to compute dose
    }//
  }catch( const std::exception &e )
  {
    result.successful = false;
    result.errorMessage = e.what();
  }//try / catch to compute an answer
  
  return result;
}//SimpleActivityCalcResult performCalculation( const SimpleActivityCalcInput& input )


void SimpleActivityCalc::updateGeometryOptions()
{
  // Get current detector
  shared_ptr<DetectorPeakResponse> detector = m_detectorDisplay ? m_detectorDisplay->detector() : nullptr;
  
  // If fixed geometry detector, hide the entire row and set to Point
  if( !detector || detector->isFixedGeometry() )
  {
    m_geometryRow->hide();
    
    m_geometrySelect->clear();
    m_geometrySelect->addItem( WString::tr("sac-geometry-point") );
    m_geometrySelect->setCurrentIndex( 0 );
    restoreEnteredThickness();
    return;
  }
  
  // Show the row for non-fixed geometry detectors
  m_geometryRow->show();
  
  // Get current peak to check nuclide compatibility with shielding
  shared_ptr<const PeakDef> peak = getCurrentPeak();
  const SandiaDecay::Nuclide *nuclide = peak ? peak->parentNuclide() : nullptr;
  
  // Get current shielding info to check for self-attenuation and trace source compatibility
  bool allowTraceSrc = false;
  bool allowSelfAttenuation = false;
  
  if( nuclide && m_shieldingSelect && !m_shieldingSelect->isNoShielding() )
  {
    const ShieldingSourceFitCalc::ShieldingInfo shielding = m_shieldingSelect->toShieldingInfo( true );
    
    // Check if we should allow trace source option
    // Allow TraceSrc if we have non-generic shielding; its thickness (radius) is not zero here, but may not be understood
    //  yet, for which there will be an error, and which should not change the geometry the user selected
    allowTraceSrc = (!shielding.m_isGenericMaterial && shielding.m_material);
    
    // Check if the shielding material contains the same element as the peak nuclide
    if( shielding.m_material  )
    {
      // Check material elements by atomic number
      for( const auto &element : shielding.m_material->elements )
      {
        if( element.first && (element.first->atomicNumber == nuclide->atomicNumber) && (element.second > 0.0) )
        {
          allowSelfAttenuation = true;
          break;
        }
      }//for( const auto &element : shielding.m_material->elements )
      
      // Also check nuclide fractions map for exact nuclide match or same element
      for( const std::pair<const SandiaDecay::Nuclide *,float> &nuc_fracs : shielding.m_material->nuclides )
      {
        if( !allowSelfAttenuation )
          allowSelfAttenuation = (nuc_fracs.first == nuclide);
        
        if( allowSelfAttenuation )
          break;
      }//for( const auto &elementToNucs : shielding.m_nuclideFractions_ )
    }//if( shielding.m_material  )
  }//if( nuclide && m_shieldingSelect && !m_shieldingSelect->isNoShielding() )
  
  // Store current selection before clearing
  const WString currentSelection = m_geometrySelect->currentText();
  
  // Clear and rebuild combo box
  m_geometrySelect->clear();
  
  // Always add point and plane options
  m_geometrySelect->addItem( WString::tr("sac-geometry-point") );
  m_geometrySelect->addItem( WString::tr("sac-geometry-plane") );
  
  // Add self-attenuation option only if compatible
  if( allowSelfAttenuation )
    m_geometrySelect->addItem( WString::tr("sac-geometry-self-atten") );
  
  // Add trace source option only if we have appropriate shielding
  if( allowTraceSrc )
    m_geometrySelect->addItem( WString::tr("sac-geometry-trace-src") );
  
  // Try to restore previous selection if still available
  int newIndex = 0; // If previous selection is no longer available, default to Point
  for( int i = 0; i < m_geometrySelect->count(); ++i )
  {
    if( m_geometrySelect->itemText(i).key() == currentSelection.key() )
    {
      newIndex = i;
      break;
    }
  }
  
  m_geometrySelect->setCurrentIndex( newIndex );
  restoreEnteredThickness();
}//void updateGeometryOptions()


//void SimpleActivityCalc::handleOpenAdvancedTool()
//{
  // TODO: Implement opening ShieldingSourceDisplay with equivalent configuration
  // This will require:
  // 1. Create ShieldingSourceDisplay 
  // 2. Set it to equivalent state based on current SimpleActivityCalc state
  // 3. Add undo/redo point for both tools and peaks
  // 4. Close current dialog
  //
  // However, it would make sense to refactor ShieldingSourceDisplay to save/load its state to/from a struct,
  // rather than just to XML - this will make it easier here, but also for batch and other places
//}

SimpleActivityGeometryType SimpleActivityCalc::geometryTypeFromString( const std::string& key )
{
  if( SpecUtils::icontains(key, "point") )
    return SimpleActivityGeometryType::Point;
  
  if( SpecUtils::icontains(key, "plane") )
    return SimpleActivityGeometryType::Plane;
  
  if( SpecUtils::icontains(key, "self") )
    return SimpleActivityGeometryType::SelfAttenuating;
  
  if( SpecUtils::icontains(key, "trace") )
    return SimpleActivityGeometryType::TraceSrc;
  
  throw std::runtime_error( "Invalid geometry type: '" + key + "'" );
    
  return SimpleActivityGeometryType::Point;
}//SimpleActivityGeometryType geometryTypeFromString( const std::string& key )


std::string SimpleActivityCalc::geometryTypeToStringKey( SimpleActivityGeometryType type )
{
  switch( type )
  {
    case SimpleActivityGeometryType::Point: return "sac-geometry-point";
    case SimpleActivityGeometryType::Plane: return "sac-geometry-plane";
    case SimpleActivityGeometryType::SelfAttenuating: return "sac-geometry-self-atten";
    case SimpleActivityGeometryType::TraceSrc: return "sac-geometry-trace-src";
    default: return "sac-geometry-point";
  }
}

std::string SimpleActivityCalc::to_str( SimpleActivityGeometryType type )
{
  switch( type )
  {
    case SimpleActivityGeometryType::Point:
      return "Point";
    case SimpleActivityGeometryType::Plane:
      return "Plane";
    case SimpleActivityGeometryType::SelfAttenuating:
      return "Self-attenuating";
    case SimpleActivityGeometryType::TraceSrc:
      return "Trace-source";
  }
  return "Point";
}//std::string to_str( SimpleActivityGeometryType type )
