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
#include <limits>
#include <memory>
#include <random>
#include <optional>

#include "rapidxml/rapidxml.hpp"
#include "rapidxml/rapidxml_utils.hpp"
#include "rapidxml/rapidxml_print.hpp"

#include <Wt/WServer.h>
#include <Wt/WApplication.h>


#include "ceres/ceres.h"

#include <Eigen/Dense>  // Cholesky of the per-peak covariance for GLS whitening

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/RapidXmlUtils.hpp"


#include "SandiaDecay/SandiaDecay.h"

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"
#include "SpecUtils/SpecUtilsAsync.h"

#include "InterSpec/PeakDef.h"
#include "InterSpec/AppUtils.h"
#include "InterSpec/SpecMeas.h"
#include "InterSpec/SumPeakUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/CeresUtils.hpp"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayBatchCalc.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/NuclideAgeSensitivity.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"
#include "InterSpec/MakeFixedGeomResponse.h"
#include "InterSpec/ShieldSourcePullTrend.h"
#include "InterSpec/ShieldingSourceFitCalc.h"
#include "InterSpec/GammaInteractionCalc_imp.hpp"


using namespace std;

namespace
{
  /** Converts the self-attenuating mass fractions of one element, from being of the whole material, to of the element.
   
   Before version 0.4 of the ShieldingInfo XML, the fractions were labeled as being of the element, but the calculation
   used them as being of the whole material.  Dividing by the elements fraction of the material keeps the activity
   the same.  But if someone entered fractions of the element, as the label asked for, there can then be more of the nuclides
   than there is of the element; since that can not be, the fractions are scaled to add up to one.
   
   @param nuclide_fracs The fractions of the source nuclides; will be modified.
   @param other_frac The fraction of the element that is not a source; may be nullptr.
   @param element_frac The mass fraction of the material that is the element.
   @returns What the source nuclides added up to before any scaling; if over one, they were scaled.
   */
  double material_to_element_fractions( const vector<double *> &nuclide_fracs, double * const other_frac,
                                       const double element_frac )
  {
    if( !(element_frac > 0.0) )
      return 0.0;
    
    double sum = 0.0;
    for( double * const frac : nuclide_fracs )
      sum += (*frac /= element_frac);
    
    if( sum > 1.0 )
    {
      for( double * const frac : nuclide_fracs )
        *frac /= sum;
    }
    
    if( other_frac )
      *other_frac = std::max( 0.0, 1.0 - sum );
    
    return sum;
  }//double material_to_element_fractions(...)
}//namespace


namespace ShieldingSourceFitCalc
{
  const int ShieldingInfo::sm_xmlSerializationMajorVersion = 0;

  /** Change log:
   - 20230705: no version changed, but converted from being member of ShieldingSelect to ShieldingInfo
   - 20241209: Depreciated <FitMassFraction> element, and made this a per-nuclide quantity by adding a <Fit> element under
     the <Nuclide> node.  Also added a "FitOtherFraction" attribute
   - 20260920, version 0.3: added <MaterialDefinition> (see Material::toXml) under <Material>, holding the full
     material definition, so a user-modified density round-trips, and materials removed from the database
     still load.  Older versions ignore it, and look <Name> up in the MaterialDB as before.
   - 20261224, version 0.4: added <ElementMassFrac> under <Nuclide>, the nuclides mass fraction of its element.  <MassFrac>
     is still written as the fraction of the whole material, which is how older versions use it, so they get the
     same activity.  If there is no <ElementMassFrac>, then <MassFrac> is converted when read.
   */
  const int ShieldingInfo::sm_xmlSerializationMinorVersion = 4;

  
  /** Change log:
   - 20230712, no version change: split this out from ShieldingSourceDisplay::sm_xmlSerializationMajorVersion
   */
  const int SourceFitDef::sm_xmlSerializationMajorVersion = 0;
  
  /** Change log:
   - 20211031, Version 1: added "SourceType" node under the <Nuclide> to say whether its a point, intrinsic, or trace source.
                    added "Geometry" node under the "ShieldingSourceFit" node
   - 20230712, no version change: split this out from ShieldingSourceDisplay::sm_xmlSerializationMinorVersion
   */
  const int SourceFitDef::sm_xmlSerializationMinorVersion = 1;

  
  
SourceFitDef::SourceFitDef()
    : nuclide( nullptr ), activity(0.0), fitActivity(false),
      age(0.0), fitAge(false), ageDefiningNuc( nullptr ),
      sourceType( ShieldingSourceFitCalc::ModelSourceType::Point )
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      , truthActivity(), truthActivityTolerance(),
      truthAge(), truthAgeTolerance()
  #endif
{
}

#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
bool close_enough( const double l, const double r )
{
  const double diff = fabs(l - r);
  return (diff < 1.0E-12) || (diff < 1.0E-6*std::max(fabs(l), fabs(r)));
};
  
bool close_enough( const boost::optional<double> &l, const boost::optional<double> &r )
{
  if( l.has_value() != r.has_value() )
    return false;
  
  if( !l.has_value() )
    return true;
  
  const double diff = fabs((*l) - (*r));
  return (diff < 1.0E-12) || (diff < 1.0E-6*std::max(fabs(*l), fabs(*r)));
};

bool close_enough( const std::optional<double> &l, const std::optional<double> &r )
{
  if( l.has_value() != r.has_value() )
    return false;
  
  if( !l.has_value() )
    return true;
  
  const double diff = fabs((*l) - (*r));
  return (diff < 1.0E-12) || (diff < 1.0E-6*std::max(fabs(*l), fabs(*r)));
};
  
  
void SourceFitDef::equalEnough( const SourceFitDef &lhs, const SourceFitDef &rhs )
{
  if( lhs.nuclide != rhs.nuclide )
    throw runtime_error( "SourceFitDef LHS nuclide != RHS nuclide" );
  
  if( !close_enough(lhs.activity, rhs.activity) )
  {
    const double diff = fabs(lhs.activity - rhs.activity);
    const double max_val = std::max(fabs(lhs.activity), fabs(rhs.activity));
    const double abs_tol = 1.0E-12;
    const double rel_tol = 1.0E-6 * max_val;
    char buffer[512];
    snprintf( buffer, sizeof(buffer),
              "SourceFitDef LHS activity (%.17g) != RHS activity (%.17g): "
              "diff=%.17g, abs_tol=%.17g, rel_tol=%.17g, max_val=%.17g, rel_diff=%.6f%%",
              lhs.activity, rhs.activity, diff, abs_tol, rel_tol, max_val,
              100.0 * diff / max_val );
    throw runtime_error( buffer );
  }
  
  if( lhs.activityUncertainty )
    assert( lhs.activityUncertainty.value() > 0.0 );
  if( rhs.activityUncertainty )
    assert( rhs.activityUncertainty.value() > 0.0 );
  
  if( lhs.fitActivity != rhs.fitActivity )
    throw runtime_error( "SourceFitDef LHS fitActivity != RHS fitActivity" );
  
  if( !close_enough(lhs.age, rhs.age) )
    throw runtime_error( "SourceFitDef LHS age != RHS age" );
  
  if( lhs.fitAge != rhs.fitAge )
    throw runtime_error( "SourceFitDef LHS fitAge != RHS fitAge" );
  
  if( lhs.ageDefiningNuc != rhs.ageDefiningNuc )
    throw runtime_error( "SourceFitDef LHS ageDefiningNuc != RHS ageDefiningNuc" );
  
  if( lhs.sourceType != rhs.sourceType )
    throw runtime_error( "SourceFitDef LHS sourceType != RHS sourceType" );
  
  if( !close_enough( lhs.activityUncertainty, rhs.activityUncertainty ) )
  {
    const bool lhs_has = lhs.activityUncertainty.has_value();
    const bool rhs_has = rhs.activityUncertainty.has_value();
    if( lhs_has != rhs_has )
    {
      throw runtime_error( "SourceFitDef LHS activityUncertainty has_value (" + std::to_string(lhs_has) + ") "
                          "!= RHS activityUncertainty has_value (" + std::to_string(rhs_has) + ")" );
    }
    if( lhs_has && rhs_has )
    {
      const double diff = fabs( lhs.activityUncertainty.value() - rhs.activityUncertainty.value() );
      const double max_val = std::max(fabs(lhs.activityUncertainty.value()), fabs(rhs.activityUncertainty.value()));
      const double abs_tol = 1.0E-12;
      const double rel_tol = 1.0E-6 * max_val;
      char buffer[512];
      snprintf( buffer, sizeof(buffer),
                "SourceFitDef LHS activityUncertainty (%.17g) != RHS activityUncertainty (%.17g): "
                "diff=%.17g, abs_tol=%.17g, rel_tol=%.17g, max_val=%.17g",
                lhs.activityUncertainty.value(), rhs.activityUncertainty.value(),
                diff, abs_tol, rel_tol, max_val );
      throw runtime_error( buffer );
    }
    throw runtime_error( "SourceFitDef LHS activityUncertainty != RHS activityUncertainty (both unset)" );
  }
  
  if( lhs.ageUncertainty )
    assert( lhs.ageUncertainty.value() > 0.0 );
  if( rhs.ageUncertainty )
    assert( rhs.ageUncertainty.value() > 0.0 );
  
  if( !close_enough( lhs.ageUncertainty, rhs.ageUncertainty ) )
    throw runtime_error( "SourceFitDef LHS ageUncertainty != RHS ageUncertainty" );

  if( !close_enough( lhs.ageLowerLimit, rhs.ageLowerLimit ) )
    throw runtime_error( "SourceFitDef LHS ageLowerLimit != RHS ageLowerLimit" );
  
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  if( !close_enough(lhs.truthActivity, rhs.truthActivity) )
    throw runtime_error( "SourceFitDef LHS truthActivity != RHS truthActivity" );
  if( !close_enough(lhs.truthActivityTolerance, rhs.truthActivityTolerance) )
    throw runtime_error( "SourceFitDef LHS truthActivityTolerance != RHS truthActivityTolerance" );
  if( !close_enough(lhs.truthAge, rhs.truthAge) )
    throw runtime_error( "SourceFitDef LHS truthAge != RHS truthAge" );
  if( !close_enough(lhs.truthAgeTolerance, rhs.truthAgeTolerance) )
    throw runtime_error( "SourceFitDef LHS truthAgeTolerance != RHS truthAgeTolerance" );
#endif //#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
}//void equalEnough( const SourceFitDef &lhs, const SourceFitDef &rhs )

#endif

  
TraceSourceInfo::TraceSourceInfo()
  : m_type( GammaInteractionCalc::TraceActivityType::NumTraceActivityType ),
    m_fitActivity( false ),
    m_nuclide( nullptr ),
    m_activity( 0.0 ),
    m_relaxationDistance( 0.0f )
{
}
   

void SourceFitDef::deSerialize( const ::rapidxml::xml_node<char> *src_node )
{
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  
  const rapidxml::xml_node<> *name_node = src_node->first_node( "Name", 4 );
  const rapidxml::xml_node<> *activity_node = src_node->first_node( "Activity", 8 );
  const rapidxml::xml_node<> *self_atten_node = src_node->first_node( "ShieldingDeterminedActivity", 27 ); //XML version 1.0
  const rapidxml::xml_node<> *src_type_node = src_node->first_node( "SourceType", 10 ); //XML version 1.1
  
  const char *self_atten_value = self_atten_node ? self_atten_node->value() : nullptr;
  const char *src_type_value = src_type_node ? src_type_node->value() : nullptr;
  
  if( !name_node || !name_node->value() || !activity_node
     || (!self_atten_value && !src_type_value)  )
    throw runtime_error( "Missing necessary element for sources XML" );
  
  const rapidxml::xml_node<> *activity_value_node = activity_node->first_node( "Value", 5 );
  
  if( !activity_value_node )
    throw runtime_error( "No activity value node" );
  const rapidxml::xml_attribute<char> *fit_activity_attr = activity_value_node->first_attribute( "Fit", 3 );
  
  const rapidxml::xml_node<> *age_node = src_node->first_node( "Age", 3 );
  if( !age_node )
    throw runtime_error( "Missing necessary age element for sources XML" );
  
  const rapidxml::xml_node<> *age_value_node = age_node->first_node( "Value", 5 );
  if( !age_value_node )
    throw runtime_error( "Missing <Value> child of <Age> in sources XML" );

  const rapidxml::xml_attribute<char> *fit_age_attr = age_value_node->first_attribute( "Fit", 3 );
  const rapidxml::xml_attribute<char> *age_defining_attr = age_value_node->first_attribute( "AgeDefiningNuclide", 18 );
  if( !age_defining_attr )
    age_defining_attr = age_value_node->first_attribute( "AgeMaster", 9 ); //sm_xmlSerializationVersion


  if( !activity_value_node->value()
      || !age_value_node->value()
      || !fit_activity_attr || !fit_activity_attr->value()
      || !fit_age_attr || !fit_age_attr->value() )
    throw runtime_error( "Missing/invalid node for sources XML" );
  
  SourceFitDef &row = *this;
  row.nuclide = db->nuclide( name_node->value() );
  if( !row.nuclide )
    throw runtime_error( "Invalid nuclide for sources XML" );
  if( !(stringstream(activity_value_node->value()) >> row.activity) )
    throw runtime_error( "Failed to read activity" );
  
  if( !(stringstream(age_value_node->value()) >> row.age) )
    throw runtime_error( "Failed to read age" );
  if( !(stringstream(fit_activity_attr->value()) >> row.fitActivity) )
    throw runtime_error( "Failed to read fit_act" );
  if( !(stringstream(fit_age_attr->value()) >> row.fitAge) )
    throw runtime_error( "Failed to read fit_age" );
  
  if( self_atten_value )
  {
    // Depreciated as of XML version 0.1
    bool selfAtten = false;
    if( !(stringstream(self_atten_value) >> selfAtten) )
      throw runtime_error( "Failed to read shieldingIsSource" );
    row.sourceType = selfAtten ? ShieldingSourceFitCalc::ModelSourceType::Intrinsic : ShieldingSourceFitCalc::ModelSourceType::Point;
  }//if( self_atten_value )
  
  if( src_type_value )
  {
    // XML version >= 0.1
    if( SpecUtils::iequals_ascii(src_type_value, "Point") )
      row.sourceType = ShieldingSourceFitCalc::ModelSourceType::Point;
    else if( SpecUtils::iequals_ascii(src_type_value, "Intrinsic") )
      row.sourceType = ShieldingSourceFitCalc::ModelSourceType::Intrinsic;
    else if( SpecUtils::iequals_ascii(src_type_value, "Trace") )
      row.sourceType = ShieldingSourceFitCalc::ModelSourceType::Trace;
    else
      throw runtime_error( "Invalid value of 'SourceType'" );
  }//if( src_type_value )

  if( !age_defining_attr || !age_defining_attr->value() )
    row.ageDefiningNuc = nullptr;
  else
    row.ageDefiningNuc = db->nuclide( age_defining_attr->value() );
  
  
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  auto getTruth = [src_node]( const char *truthName, const bool isActivity,
                              boost::optional<double> &value ){
    value.reset();
    
    auto node = src_node->first_node( truthName );
    if( !node )
      return;
    
    try
    {
      if( isActivity )
        value = PhysicalUnits::stringToActivity( node->value() );
      else
        value = PhysicalUnits::stringToTimeDuration( node->value() );
      
      //cout << "Set '" << truthName << "' to value " << *value << " from '" << node->value() <<  "' while deserializing" << endl;
    }catch(...)
    {
      cerr << "Failed to read back in " << truthName << " from " << node->value() << endl;
    }
  };//getTruth(...)
  
  getTruth( "TruthActivity", true, row.truthActivity );
  getTruth( "TruthActivityTolerance", true, row.truthActivityTolerance );
  getTruth( "TruthAge", false, row.truthAge );
  getTruth( "TruthAgeTolerance", false, row.truthAgeTolerance );
#endif
  
  row.activityUncertainty.reset();
  if( const rapidxml::xml_node<> *activity_uncert_node = activity_node->first_node( "Uncertainty", 11 ) )
  {
    double uncert = 0.0;
    if( activity_uncert_node->value() && (stringstream(activity_uncert_node->value()) >> uncert) && (uncert > 0.0) )
      row.activityUncertainty = uncert;
  }
  
  row.ageUncertainty.reset();
  if( const rapidxml::xml_node<> *age_uncert_node = age_node->first_node( "Uncertainty", 11 ) )
  {
    double uncert = 0.0;
    if( age_uncert_node->value() && (stringstream(age_uncert_node->value()) >> uncert) && (uncert > 0.0) )
      row.ageUncertainty = uncert;
  }

  row.ageLowerLimit.reset();
  if( const rapidxml::xml_node<> *lower_node = age_node->first_node( "LowerLimit", 10 ) )
  {
    double lower = 0.0;
    if( lower_node->value() && (stringstream(lower_node->value()) >> lower) && (lower > 0.0) )
      row.ageLowerLimit = lower;
  }
}//void SourceFitDef::deSerialize( const ::rapidxml::xml_node<char> *parent_node )
  
  
::rapidxml::xml_node<char> *SourceFitDef::serialize( rapidxml::xml_node<char> *isotope_nodes ) const
{
  if( !isotope_nodes )
    throw runtime_error( "SourceFitDef::serialize: invalid parent" );
  
  rapidxml::xml_document<char> *doc = isotope_nodes->document();
  if( !doc )
    throw runtime_error( "SourceFitDef::serialize: couldnt get document" );
  
  
  rapidxml::xml_node<char> *nuclide_node = doc->allocate_node( rapidxml::node_element, "Nuclide" );
  isotope_nodes->append_node( nuclide_node );
  
  const char *value = doc->allocate_string( nuclide->symbol.c_str() );
  rapidxml::xml_node<char> *name_node = doc->allocate_node( rapidxml::node_element, "Name", value );
  nuclide_node->append_node( name_node );
  
  value = "";
  const char *srctype = "";
  switch( sourceType )
  {
    case ShieldingSourceFitCalc::ModelSourceType::Point:
      srctype = "Point";
      value = "0";
      break;
      
    case ShieldingSourceFitCalc::ModelSourceType::Intrinsic:
      srctype = "Intrinsic";
      value = "1";
      break;
      
    case ShieldingSourceFitCalc::ModelSourceType::Trace:
      srctype = "Trace";
      value = "0";
      break;
  }//switch( sourceType )
  
  // <ShieldingDeterminedActivity> is depreciated as of XML version 0.1, but leaving in to be
  //   backward compatible with version 0.0 (trace sources will be treated as point sources)
  rapidxml::xml_node<char> *determined_note = doc->allocate_node( rapidxml::node_element, "ShieldingDeterminedActivity", value );
  nuclide_node->append_node( determined_note );
  
  // I dont think we actually need to note the source type here, because the ShieldingSelects
  //  already have this info, but when we deSerialize, we'll note
  //  SourceFitModel::SourceFitDef::sourceType - which is maybe not the best because it creates
  //  a condition for the XML to become inconsistent with itself
  value = srctype;
  determined_note = doc->allocate_node( rapidxml::node_element, "SourceType", value );
  nuclide_node->append_node( determined_note );
  
  rapidxml::xml_node<char> *activity_node = doc->allocate_node( rapidxml::node_element, "Activity" );
  nuclide_node->append_node( activity_node );
  
  value = doc->allocate_string( std::to_string(activity).c_str() );
  rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, "Value", value );
  activity_node->append_node( node );
  
  value = fitActivity ? "1" : "0";
  rapidxml::xml_attribute<char> *attr = doc->allocate_attribute( "Fit", value );
  node->append_attribute( attr );
  
  
  rapidxml::xml_node<char> *age_node = doc->allocate_node( rapidxml::node_element, "Age" );
  nuclide_node->append_node( age_node );
  
  value = doc->allocate_string( std::to_string(age).c_str() );
  node = doc->allocate_node( rapidxml::node_element, "Value", value );
  age_node->append_node( node );
  
  value = fitAge ? "1" : "0";
  attr = doc->allocate_attribute( "Fit", value );
  node->append_attribute( attr );
  
  if( ageDefiningNuc && (ageDefiningNuc != nuclide) )
  {
    value = ageDefiningNuc->symbol.c_str();
    
    if( SourceFitDef::sm_xmlSerializationMajorVersion == 0 )
    {
      //Depreciating tag 20201201, will remove when XML serialization is updated
      attr = doc->allocate_attribute( "AgeMaster", value );
      node->append_attribute( attr );
    }
    
    attr = doc->allocate_attribute( "AgeDefiningNuclide", value );
    node->append_attribute( attr );
  }//if( ageDefiningNuc && (ageDefiningNuc != nuclide) )
  
  
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  auto addTruth = [doc,nuclide_node]( const char *truthName, const bool isActivity,
                                     const boost::optional<double> &value ){
    if( !value )
      return;
    string strval;
    const bool useCuries = true;
    if( isActivity )
      strval = PhysicalUnits::printToBestActivityUnits( *value, 6, useCuries );
    else
      strval = PhysicalUnits::printToBestTimeUnits( *value, 6 );
    
    const char *txtvalue = doc->allocate_string( strval.c_str() );
    rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, truthName, txtvalue );
    nuclide_node->append_node( node );
  };//addTruth(...)
  
  addTruth( "TruthActivity", true, truthActivity );
  addTruth( "TruthActivityTolerance", true, truthActivityTolerance );
  addTruth( "TruthAge", false, truthAge );
  addTruth( "TruthAgeTolerance", false, truthAgeTolerance );
#endif
  
  const bool ageIsFittable = !PeakDef::ageFitNotAllowed( nuclide );
  const char *deprecated_comment = doc->allocate_string( "AgeIsFittable is deprecated; retained for backward compatibility" );
  nuclide_node->append_node( doc->allocate_node( rapidxml::node_comment, nullptr, deprecated_comment ) );

  const char *fit_value = doc->allocate_string( std::to_string(ageIsFittable ? 1 : 0).c_str() );
  rapidxml::xml_node<char> *age_fit_node = doc->allocate_node( rapidxml::node_element, "AgeIsFittable", fit_value );
  nuclide_node->append_node( age_fit_node );

  if( activityUncertainty && (*activityUncertainty > 0.0) )
  {
    const double uncert = *activityUncertainty;
    assert( uncert > 0.0 );
    rapidxml::xml_node<char> *activity_node = nuclide_node->first_node("Activity");
    if( !activity_node )
      throw runtime_error( "SourceFitDef::serialize: missing Activity node" );
    const char *uncert_str = doc->allocate_string( std::to_string(uncert).c_str() );
    rapidxml::xml_node<char> *uncert_node = doc->allocate_node( rapidxml::node_element, "Uncertainty", uncert_str );
    activity_node->append_node( uncert_node );
  }

  if( ageUncertainty && (*ageUncertainty > 0.0) )
  {
    const double uncert = *ageUncertainty;
    assert( uncert > 0.0 );
    rapidxml::xml_node<char> *age_node = nuclide_node->first_node("Age");
    if( !age_node )
      throw runtime_error( "SourceFitDef::serialize: missing Age node" );
    const char *uncert_str = doc->allocate_string( std::to_string(uncert).c_str() );
    rapidxml::xml_node<char> *uncert_node = doc->allocate_node( rapidxml::node_element, "Uncertainty", uncert_str );
    age_node->append_node( uncert_node );
  }

  if( ageLowerLimit && (*ageLowerLimit > 0.0) )
  {
    rapidxml::xml_node<char> *age_node = nuclide_node->first_node("Age");
    if( !age_node )
      throw runtime_error( "SourceFitDef::serialize: missing Age node" );
    const char *lower_str = doc->allocate_string( std::to_string(*ageLowerLimit).c_str() );
    age_node->append_node( doc->allocate_node( rapidxml::node_element, "LowerLimit", lower_str ) );
  }

  return nuclide_node;
}//::rapidxml::xml_node<char> *SourceFitDef::serialize( rapidxml::xml_node<char> *parent_node )
  
  
void TraceSourceInfo::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  rapidxml::xml_document<char> *doc = parent_node->document();
  
  rapidxml::xml_node<char> * const base_node
  = doc->allocate_node( rapidxml::node_element, "TraceSource" );
  parent_node->append_node( base_node );
  
  const char *value = m_nuclide ? m_nuclide->symbol.c_str() : "None";
  rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, "Nuclide", value );
  base_node->append_node( node );
  
  const string actstr = PhysicalUnits::printToBestActivityUnits(m_activity,12);
  value = doc->allocate_string( actstr.c_str() );
  node = doc->allocate_node( rapidxml::node_element, "DisplayActivity", value );
  base_node->append_node( node );
  
  //// Put the total activity as an attribute, just to make a little more human readable/checkable
  //const string total_act = PhysicalUnits::printToBestActivityUnits( m_currentTotalActivity );
  //value = doc->allocate_string( total_act.c_str() );
  //rapidxml::xml_attribute<char> *attr = doc->allocate_attribute( "TotalActivity", value );
  //node->append_attribute( attr );
  
  value = GammaInteractionCalc::to_str( m_type );
  node = doc->allocate_node( rapidxml::node_element, "TraceActivityType", value );
  base_node->append_node( node );
  
  value = m_fitActivity ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, "AllowFitting", value );
  base_node->append_node( node );
  
  if( m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
  {
    const string relax_dist = PhysicalUnits::printToBestLengthUnits(m_relaxationDistance,7);
    value = doc->allocate_string( relax_dist.c_str() );
    node = doc->allocate_node( rapidxml::node_element, "RelaxationDistance", value );
    base_node->append_node( node );
  }
}//void serialize( rapidxml::xml_node<char> *parent_node ) const
  
  
void TraceSourceInfo::deSerialize( const rapidxml::xml_node<char> *trace_node )
{
  using GammaInteractionCalc::TraceActivityType;
  
  if( !trace_node
     || !rapidxml::internal::compare(trace_node->name(), trace_node->name_size(),"TraceSource", 11, true) )
    throw runtime_error( "TraceSourceInfo::deSerialize: called with invalid node" );
  
  const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
  
  const rapidxml::xml_node<char> *nuc_node = trace_node->first_node( "Nuclide" );
  const rapidxml::xml_node<char> *disp_act_node = trace_node->first_node( "DisplayActivity" );
  const rapidxml::xml_node<char> *act_type_node = trace_node->first_node( "TraceActivityType" );
  const rapidxml::xml_node<char> *allow_fit_node = trace_node->first_node( "AllowFitting" );
  const rapidxml::xml_node<char> *relax_node = trace_node->first_node( "RelaxationDistance" );
  
  if( !nuc_node || !disp_act_node || !act_type_node || !allow_fit_node )
    throw runtime_error( "TraceSrcDisplay::deSerialize: missing node" );
  
  const string act_type = SpecUtils::xml_value_str(act_type_node);
  
  m_type = TraceActivityType::NumTraceActivityType;
  for( TraceActivityType t = TraceActivityType(0);
      t != TraceActivityType::NumTraceActivityType;
      t = TraceActivityType(static_cast<int>(t) + 1) )
  {
    if( act_type == GammaInteractionCalc::to_str(t) )
    {
      m_type = t;
      break;
    }
  }//for( loop over TraceActivityTypes )
  
  if( m_type == TraceActivityType::NumTraceActivityType )
    throw runtime_error( "TraceSrcDisplay::deSerialize: Trace activity type in XML"
                        " ('" + act_type + "'), is invalid." );
  
  const string nuclidestr = SpecUtils::xml_value_str(nuc_node);
  m_nuclide = db->nuclide( nuclidestr );
  
  string acttxt = SpecUtils::xml_value_str(disp_act_node);
  
  // Check activity text is actually valid, and convert to users current prefered units
  try
  {
    m_activity = PhysicalUnits::stringToActivity(acttxt);
  }catch(...)
  {
    throw runtime_error( "TraceSrcDisplay::deSerialize: invalid activity: " + acttxt );
  }
  
  if( m_type == TraceActivityType::ExponentialDistribution )
  {
    if( !relax_node || !relax_node->value_size() )
      throw runtime_error( "TraceSrcDisplay::deSerialize: relaxation distance not specified." );
    
    try
    {
      const string relaxstr = PhysicalUnits::savedDistanceText( SpecUtils::xml_value_str(relax_node) );
      m_relaxationDistance = PhysicalUnits::stringToDistance( relaxstr );
    }catch( std::exception & )
    {
      throw runtime_error( "TraceSrcDisplay::deSerialize: relaxation distance invalid distance." );
    }
  }//if( m_type == TraceActivityType::ExponentialDistribution )
  
  const string do_fit_xml = SpecUtils::xml_value_str(allow_fit_node);
  m_fitActivity = ((do_fit_xml == "1") || SpecUtils::iequals_ascii(do_fit_xml,"true"));
}//void TraceSourceInfo::deSerialize( const rapidxml::xml_node<char> *trace_node )
    
  
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
void TraceSourceInfo::equalEnough( const TraceSourceInfo &lhs, const TraceSourceInfo &rhs )
{
  if( lhs.m_type != rhs.m_type )
    throw runtime_error( "TraceSourceInfo LHS Type != RHS Type" );
  
  if( lhs.m_fitActivity != rhs.m_fitActivity )
    throw runtime_error( "TraceSourceInfo LHS FitActivity != RHS FitActivity" );
  
  if( lhs.m_nuclide != rhs.m_nuclide )
    throw runtime_error( "TraceSourceInfo LHS Nuclide != RHS Nuclide" );
  
  const double act_diff = fabs( lhs.m_activity - rhs.m_activity );
  const double max_act = max(fabs(lhs.m_activity), fabs(rhs.m_activity));
  const double rel_tolerance = 1.0E-6 * max_act;
  const double abs_tolerance = 1.0E-12;
  if( (act_diff > abs_tolerance) && (act_diff > rel_tolerance) )
  {
    char buffer[512];
    snprintf( buffer, sizeof(buffer),
              "TraceSourceInfo LHS activity (%.17g) != RHS activity (%.17g): "
              "diff=%.17g, abs_tol=%.17g, rel_tol=%.17g, max_act=%.17g",
              lhs.m_activity, rhs.m_activity, act_diff, abs_tolerance, rel_tolerance, max_act );
    throw runtime_error( buffer );
  }
  
  if( lhs.m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
  {
    const float act_diff = fabs( lhs.m_relaxationDistance - rhs.m_relaxationDistance );
    if( (act_diff > 1.0E-7) && (act_diff > 1.0E-6*max(fabs(lhs.m_activity), fabs(rhs.m_activity)) ) )
      throw runtime_error( "TraceSourceInfo LHS RelaxationDistance != RHS RelaxationDistance" );
  }
}//void TraceSourceInfo::equalEnough( const TraceSourceInfo &lhs, const TraceSourceInfo &rhs )
#endif //#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  

  
  ShieldingInfo::ShieldingInfo()
  : m_geometry( GammaInteractionCalc::GeometryType::NumGeometryType ),
    m_isGenericMaterial( false ),
    m_forFitting( false ),
    m_material( nullptr ),
    m_dimensions{ 0.0f, 0.0f, 0.0f },
    m_fitDimensions{ false, false, false },
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    m_truthDimensions{},
    m_truthDimensionsTolerances{},
#endif
    m_nuclideFractions_{},
    m_traceSources{}
  {
  }
    
  
  rapidxml::xml_node<char> *ShieldingInfo::serialize( rapidxml::xml_node<char> *parent_node ) const
  {
    rapidxml::xml_document<char> *doc = parent_node->document();
    
    const char *name, *value;
    rapidxml::xml_node<char> *base_node, *node;
    rapidxml::xml_attribute<char> *attr;
    
    name = "Shielding";
    base_node = doc->allocate_node( rapidxml::node_element, name );
    parent_node->append_node( base_node );
    
    //If you change the available options or formatting or whatever, increment the
    //  version field of the XML!
    string versionstr = std::to_string(ShieldingInfo::sm_xmlSerializationMajorVersion)
                        + "." + std::to_string(ShieldingInfo::sm_xmlSerializationMinorVersion);
    value = doc->allocate_string( versionstr.c_str() );
    attr = doc->allocate_attribute( "version", value );
    base_node->append_attribute( attr );
    
    name = "ForFitting";
    value = m_forFitting ? "1" : "0";
    node = doc->allocate_node( rapidxml::node_element, name, value );
    base_node->append_node( node );

    if( m_isGenericMaterial )
    {
      char buffer[32] = { '\0' };
      
      rapidxml::xml_node<> *generic_node;
      
      name = "Generic";
      generic_node = doc->allocate_node( rapidxml::node_element, name );
      base_node->append_node( generic_node );
      
      name = "ArealDensity";
      snprintf( buffer, sizeof(buffer), "%.9g", m_dimensions[1] );
      value = doc->allocate_string( buffer );
      node = doc->allocate_node( rapidxml::node_element, name, value );
      generic_node->append_node( node );
      if( m_forFitting )
      {
        value = m_fitDimensions[1] ? "1" : "0";
        attr = doc->allocate_attribute( "Fit", value );
        node->append_attribute( attr );
      }//if( m_fitArealDensityCB )
      
      name = "AtomicNumber";
      snprintf( buffer, sizeof(buffer), "%.9g", m_dimensions[0] );
      value = doc->allocate_string( buffer );
      node = doc->allocate_node( rapidxml::node_element, name, value );
      generic_node->append_node( node );
      if( m_forFitting )
      {
        value = m_fitDimensions[0] ? "1" : "0";
        attr = doc->allocate_attribute( "Fit", value );
        node->append_attribute( attr );
      }//if( m_fitAtomicNumberCB )
      
  #if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      auto addTruth = [doc,generic_node]( const char *truthName, const boost::optional<double> &value ){
        if( value )
        {
          const string strval = std::to_string(*value);
          const char *value = doc->allocate_string( strval.c_str() );
          rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, truthName, value );
          generic_node->append_node( node );
        }
      };//addTruth(...)
      addTruth( "TruthAD", m_truthDimensions[1] );
      addTruth( "TruthADTolerance", m_truthDimensionsTolerances[1] );
      addTruth( "TruthAN", m_truthDimensions[0] );
      addTruth( "TruthANTolerance", m_truthDimensionsTolerances[0] );
  #endif
    }else
    {
      name = "Geometry";
      value = GammaInteractionCalc::to_str(m_geometry);
      node = doc->allocate_node( rapidxml::node_element, name, value );
      base_node->append_node( node );
      
      
      rapidxml::xml_node<> *material_node, *mass_frac_node, *iso_node;
      
      name = "Material";
      material_node = doc->allocate_node( rapidxml::node_element, name );
      base_node->append_node( material_node );
      
      name = "Name";
      string mat = m_material ? m_material->name : string("");
      value = doc->allocate_string( mat.c_str(), mat.size() + 1 );
      node = doc->allocate_node( rapidxml::node_element, name, value );
      material_node->append_node( node );

      // The full definition lets the material be reconstructed even if the user changed its
      //  density, or it is no longer in the MaterialDB (older versions just ignore this node).
      if( m_material )
        m_material->toXml( material_node );

      //Lambda to add in dimension elements
      auto addDimensionNode = [this,doc,material_node]( const char *name, double val, bool fit )
                                                       -> rapidxml::xml_node<char> * {
        const string valstr = PhysicalUnits::printToBestLengthUnits( val, 9 );
                                                         
        const char *value = doc->allocate_string( valstr.c_str(), valstr.size()+1 );
        auto node = doc->allocate_node( rapidxml::node_element, name, value );
        material_node->append_node( node );
        if( m_forFitting )
        {
          value = fit ? "1" : "0";
          auto attr = doc->allocate_attribute( "Fit", value );
          node->append_attribute( attr );
        }//if( m_forFitting )
        
        return node;
      };//addDimensionNode lambda
      
      
      // For backward compatibility with XML serialization version 0.0, we will add in a <Thickness>
      //  element, corresponding to dimension along detector axis
      switch( m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          node = addDimensionNode( "Thickness", m_dimensions[0], m_fitDimensions[0] );
          node->append_attribute( doc->allocate_attribute( "Remark", "SphericalThickness" ) );
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
          node = addDimensionNode( "Thickness", m_dimensions[1], m_fitDimensions[1] );
          node->append_attribute( doc->allocate_attribute( "Remark", "CylinderLengthThickness" ) );
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          node = addDimensionNode( "Thickness", m_dimensions[0], m_fitDimensions[0] );
          node->append_attribute( doc->allocate_attribute( "Remark", "CylinderRadiusThickness" ) );
          break;
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          node = addDimensionNode( "Thickness", m_dimensions[2], m_fitDimensions[2] );
          node->append_attribute( doc->allocate_attribute( "Remark", "RectangularDepthThickness" ) );
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )
      
      // We could write dimensions from all the WLineEdits into the XML, which would kinda keep state
      //  across changing geometries, but maybe for the moment we'll just write the relevant
      //  dimensions.  TODO: think about this a little more
      switch( m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          addDimensionNode( "SphericalThickness", m_dimensions[0], m_fitDimensions[0] );
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          addDimensionNode( "CylinderRadiusThickness", m_dimensions[0], m_fitDimensions[0] );
          addDimensionNode( "CylinderLengthThickness", m_dimensions[1], m_fitDimensions[1] );
          break;
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          addDimensionNode( "RectangularWidthThickness",  m_dimensions[0], m_fitDimensions[0] );
          addDimensionNode( "RectangularHeightThickness", m_dimensions[1], m_fitDimensions[1] );
          addDimensionNode( "RectangularDepthThickness",  m_dimensions[2], m_fitDimensions[2] );
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )
      
      
      if( m_forFitting && !m_nuclideFractions_.empty() )
      {
        // For backward compatibility with version 0.1, we'
        bool vestigial_FitMassFraction = false;
        for( const auto &el_nucs : m_nuclideFractions_ )
        {
          for( const std::tuple<const SandiaDecay::Nuclide *,double,bool> &nuc : el_nucs.second )
            vestigial_FitMassFraction |= std::get<2>(nuc);
        }
        
        if( vestigial_FitMassFraction )
        {
          name = "FitMassFraction";
          value = "1";
          mass_frac_node = doc->allocate_node( rapidxml::node_element, name, value );
          material_node->append_node( mass_frac_node );
          
          auto attr = doc->allocate_attribute( "remark", "compatibility with v1.0.12 and before." );
          mass_frac_node->append_attribute( attr );
        }
      }//if( m_forFitting )
      
      for( const auto &el_nucs : m_nuclideFractions_ )
      {
        const SandiaDecay::Element *el = el_nucs.first;
        assert( el );
        assert( m_material );
        const double el_frac = m_material ? m_material->massFractionOfElementInMaterial( el ) : 1.0;
        
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_to_frac : el_nucs.second )
        {
          const SandiaDecay::Nuclide * const nuc = std::get<0>(nuc_to_frac);
          const double frac = std::get<1>(nuc_to_frac);
          const bool fit = std::get<2>(nuc_to_frac);
          
          iso_node = doc->allocate_node( rapidxml::node_element, "Nuclide" );
          material_node->append_node( iso_node );
          
          // If the "other" non-source fraction, we will rely on recognizing its a element, and not
          //  nuclide when we decode it.
          value = doc->allocate_string( nuc ? nuc->symbol.c_str() : el->symbol.c_str() );
          node = doc->allocate_node( rapidxml::node_element, "Name", value );
          iso_node->append_node( node );
          
          // The fraction of the whole material, for versions of InterSpec that dont know about <ElementMassFrac>
          const string fracstr = SpecUtils::printCompact(frac*el_frac, 12);
          value = doc->allocate_string( fracstr.c_str(), fracstr.size() + 1 );
          node = doc->allocate_node( rapidxml::node_element, "MassFrac", value );
          iso_node->append_node( node );
          
          const string el_fracstr = SpecUtils::printCompact(frac, 12);
          value = doc->allocate_string( el_fracstr.c_str(), el_fracstr.size() + 1 );
          node = doc->allocate_node( rapidxml::node_element, "ElementMassFrac", value );
          iso_node->append_node( node );
          
          value = fit ? "1" : "0";
          node = doc->allocate_node( rapidxml::node_element, "Fit", value );
          iso_node->append_node( node );
        }//for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_to_frac : el_nucs.second )
      }//for( const auto &nuc_to_frac : nuc_to_fractions )
      
      for( const TraceSourceInfo &trace : m_traceSources )
      {
        trace.serialize( material_node );
      }//for( const TraceSourceInfo &trace : m_traceSources )
      
      
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      auto addTruth = [doc,material_node]( const char *truthName, const boost::optional<double> &value ){
        if( value )
        {
          const string strval = PhysicalUnits::printToBestLengthUnits(*value,6);
          const char *value = doc->allocate_string( strval.c_str() );
          rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, truthName, value );
          material_node->append_node( node );
        }
      };//addTruth(...)
      
      addTruth( "TruthThickness", m_truthDimensions[0] );
      addTruth( "TruthThicknessTolerance", m_truthDimensionsTolerances[0] );
      addTruth( "TruthThicknessD2", m_truthDimensions[1] );
      addTruth( "TruthThicknessD2Tolerance", m_truthDimensionsTolerances[1] );
      addTruth( "TruthThicknessD3", m_truthDimensions[2] );
      addTruth( "TruthThicknessD3Tolerance", m_truthDimensionsTolerances[2] );
      
      if( !m_truthFitMassFractions.empty() )
      {
        char buffer[32] = { '\0' };
        
        name = "TruthMassFractions";
        rapidxml::xml_node<char> *mass_frac_node = doc->allocate_node( rapidxml::node_element, name );
        material_node->append_node( mass_frac_node );
        
        for( const auto &nuc_val_tol : m_truthFitMassFractions )
        {
          const SandiaDecay::Element * const el = nuc_val_tol.first;
          const map<const SandiaDecay::Nuclide *,pair<double,double>> &nucs_vals = nuc_val_tol.second;
          
          assert( el );
          if( !el )
            continue;
          
          for( const auto &nuc_val : nucs_vals )
          {
            const SandiaDecay::Nuclide * const nuc = nuc_val.first;
            const pair<double,double> &value_tolerance = nuc_val.second;
            
            name = "SelfAttenSrc";
            rapidxml::xml_node<char> *src_node = doc->allocate_node( rapidxml::node_element, name );
            mass_frac_node->append_node( src_node );
            
            name = "Nuclide";
            value = doc->allocate_string( nuc ? nuc->symbol.c_str() : el->symbol.c_str() );
            node = doc->allocate_node( rapidxml::node_element, name, value );
            src_node->append_node( node );
            
            name = "Value";
            snprintf( buffer, sizeof(buffer), "%.9g", value_tolerance.first );
            value = doc->allocate_string( buffer );
            node = doc->allocate_node( rapidxml::node_element, name, value );
            src_node->append_node( node );
            
            name = "Tolerance";
            snprintf( buffer, sizeof(buffer), "%.9g", value_tolerance.second );
            value = doc->allocate_string( buffer );
            node = doc->allocate_node( rapidxml::node_element, name, value );
            src_node->append_node( node );
          }//for( const auto &nuc_val : nucs_vals )
        }//for( const auto &nuc_val_tol : m_truthFitMassFractions )
      }//if( !m_truthFitMassFractions.empty() )
  #endif
    }//if( m_isGenericMaterial ) / else
    
    return base_node;
  }//void serialize( rapidxml::xml_node<char> *parent_node ) const
  
  
  void ShieldingInfo::deSerialize( const rapidxml::xml_node<char> *shield_node,
                                   std::map<const SandiaDecay::Nuclide *,double> *scaled_nuclides )
  {
    using GammaInteractionCalc::GeometryType;
    
    rapidxml::xml_attribute<char> *attr;
    rapidxml::xml_node<char> *node, *geom_node, *generic_node, *material_node;
    const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
   
    if( shield_node->name() != string("Shielding") )
      throw runtime_error( "ShieldingSelects XML node should be 'Shielding'" );
    
    attr = shield_node->first_attribute( "version", 7 );
    int version;
    if( !attr || !attr->value() || !(stringstream(attr->value())>>version) )
      throw runtime_error( "ShieldingSelects should be versioned" );
    
    if( version != sm_xmlSerializationMajorVersion )
      throw runtime_error( "Invalid XML version for ShieldingSelect" );
    
    // Note that version is either "0" (implied minor version 0), or "0.1" or something; we could read
    //  in the minor version to sm_xmlSerializationMinorVersion and use it, but theres really no need.
    
    // Determine if
    node = shield_node->first_node( "ForFitting", 10 );
    if( !node || !node->value() || !(stringstream(node->value()) >> m_forFitting) )
      throw runtime_error( "Missing/invalid for fitting node" );
    
    generic_node = shield_node->first_node( "Generic", 7 );
    material_node = shield_node->first_node( "Material", 8 );
    m_scaledFractionSums.clear();
    
    if( (!generic_node) == (!material_node) )
      throw runtime_error( "Shielding element must have exactly one Generic or Material node." );
      
    if( generic_node )
    {
      m_isGenericMaterial = true;
      m_geometry = GeometryType::NumGeometryType;
      m_nuclideFractions_.clear();
      m_traceSources.clear();
      
      const rapidxml::xml_node<char> *ad_node, *an_node;
      ad_node = generic_node->first_node( "ArealDensity", 12 );
      an_node = generic_node->first_node( "AtomicNumber", 12 );
      
      if( !ad_node || !ad_node->value() || !an_node || !an_node->value() )
        throw runtime_error( "Generic material must have ArealDensity and"
                             " AtomicNumber nodes" );
      
      double ad, an;
      if( !(std::stringstream(an_node->value()) >> an) )
        throw runtime_error( "Invalid atomic number specified - not a floating point" );
      
      if( !(std::stringstream(ad_node->value()) >> ad) )
        throw runtime_error( "Invalid areal density - not a floating point" );
      
      m_dimensions[0] = an;
      m_dimensions[1] = ad;
      m_dimensions[2] = 0.0;
      
      m_fitDimensions[0] = m_fitDimensions[1] = m_fitDimensions[2] = false;
      
      if( m_forFitting  )
      {
        bool fit;
        attr = an_node->first_attribute( "Fit", 3 );
        if( attr && attr->value() && (stringstream(attr->value())>>fit) )
          m_fitDimensions[0] = fit;
        
        attr = ad_node->first_attribute( "Fit", 3 );
        if( attr && attr->value() && (stringstream(attr->value())>>fit) )
          m_fitDimensions[1] = fit;
      }//if( m_fitArealDensityCB )
      
  #if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      auto getTruth = [generic_node]( const char *truthName, boost::optional<double> &value ){
        value.reset();
        auto node = generic_node->first_node( truthName );
        if( !node || !node->value() )
          return;
        
        double dblvalue;
        if( (stringstream(node->value()) >> dblvalue) )
          value = dblvalue;
        else
          cerr << "\n\nFailed to deserialize shielding " << truthName << " from " << node->value()
          << "\n\n" << endl;
      };//getTruth(...)
      
      getTruth( "TruthAN", m_truthDimensions[0] );
      getTruth( "TruthANTolerance", m_truthDimensionsTolerances[0] );
      getTruth( "TruthAD", m_truthDimensions[1] );
      getTruth( "TruthADTolerance", m_truthDimensionsTolerances[1] );
  #endif
    }//if( generic_node )
    
    if( material_node )
    {
      if( !MaterialDB::instance() )
        throw runtime_error( "De-serializing shielding requires valid Material DB" );
        
      m_isGenericMaterial = false;
      m_nuclideFractions_.clear();
      m_traceSources.clear();
      
      //To be very compatible (pre non-spherical days), if no <Geometry> node, then we
      //  will assume spherical geometry.
      m_geometry = GeometryType::Spherical;
      geom_node = shield_node->first_node( "Geometry", 8 );
      if( geom_node && geom_node->value() )
      {
        bool matched = false;
        const string geomstr( geom_node->value(), geom_node->value() + geom_node->value_size() );
        for( GeometryType type = GeometryType(0);
            !matched && (type != GeometryType::NumGeometryType);
            type = GeometryType( static_cast<int>(type) + 1 ) )
        {
          matched = (geomstr == GammaInteractionCalc::to_str(type));
          if( matched )
            m_geometry = type;
        }//for( loop over GeometryTypes )
        
        if( !matched )
          throw runtime_error( "Invalid geometry type: '" + geomstr + "'" );
      }//if( geom_node )
      
      assert( m_geometry != GeometryType::NumGeometryType );
      
      const rapidxml::xml_node<> *dim_nodes[3] = { nullptr, nullptr, nullptr };

      const rapidxml::xml_node<> *name_node = material_node->first_node( "Name", 4 );
      if( !name_node || !name_node->value() )
        throw runtime_error( "Material node didnt have name node" );
      
      const string material_name( name_node->value(), name_node->value() + name_node->value_size() );
      m_material.reset();

      // Since version 0.3 the full material definition is included, which carries a user-modified
      //  density, and lets materials no longer in the MaterialDB still load; before that we only
      //  had the name (which may also be a chemical formula).
      const rapidxml::xml_node<char> * const def_node = XML_FIRST_NODE( material_node, "MaterialDefinition" );
      if( def_node || !material_name.empty() )
      {
        m_material = MaterialDB::materialFromDefinitionOrName( def_node, material_name, db );
        if( !m_material )
          throw runtime_error( "Invalid shielding material: '" + material_name + "'" );
      }//if( def_node || !material_name.empty() )
      
      
      int required_dim = 0;
      switch( m_geometry )
      {
        case GeometryType::Spherical:
          required_dim = 1;
          dim_nodes[0] = XML_FIRST_NODE(material_node, "SphericalThickness");
          if( !dim_nodes[0] )
            dim_nodes[0] = XML_FIRST_NODE(material_node, "Thickness");
          break;
          
        case GeometryType::CylinderEndOn:
        case GeometryType::CylinderSideOn:
          required_dim = 2;
          dim_nodes[0] = XML_FIRST_NODE(material_node, "CylinderRadiusThickness");
          dim_nodes[1] = XML_FIRST_NODE(material_node, "CylinderLengthThickness");
          break;
          
        case GeometryType::Rectangular:
          required_dim = 3;
          dim_nodes[0] = XML_FIRST_NODE(material_node, "RectangularWidthThickness");
          dim_nodes[1] = XML_FIRST_NODE(material_node, "RectangularHeightThickness");
          dim_nodes[2] = XML_FIRST_NODE(material_node, "RectangularDepthThickness");
          break;
          
        case GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )
      
      
      for( size_t i = 0; i < 3; ++i )
      {
        m_dimensions[i] = 0.0;
        m_fitDimensions[i] = false;
      }//for( size_t i = 0; i < 3; ++i )
      
      
      for( int i = 0; i < required_dim; ++i )
      {
        // Check and make sure all the dimension node values are valid
        if( !dim_nodes[i] || !dim_nodes[i]->value() )
          throw runtime_error( "Missing required dimension node" );
        
        const string val( dim_nodes[i]->value(), dim_nodes[i]->value() + dim_nodes[i]->value_size() );
        try
        {
          m_dimensions[i] = PhysicalUnits::stringToDistance( PhysicalUnits::savedDistanceText(val) );
          if( m_dimensions[i] < 0.0 )
            throw runtime_error( "" );
        }catch( std::exception & )
        {
          throw runtime_error( "Invalid dimension given '" + val + "'" );
        }
        
        if( m_forFitting )
        {
          const auto attr = dim_nodes[i]->first_attribute( "Fit", 3 );
          if( !attr || !(stringstream(attr->value()) >> m_fitDimensions[i]) )
            throw runtime_error( "Material node expected thickness Fit attribute" );
        }
      }//for( int i = 0; i < required_dim; ++i )

#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      auto getTruth = [material_node]( const char *truthName, boost::optional<double> &value ){
        value.reset();
        auto node = material_node->first_node( truthName );
        if( !node || !node->value() )
          return;
      
        const string valstr = SpecUtils::xml_value_str( node );
        try
        {
          value = PhysicalUnits::stringToDistance( valstr );
        }catch( std::exception &e )
        {
          throw runtime_error( "Shielding truth-thickness is invalid distance: '" + valstr + "'" );
        }
      };//getTruth(...)
    
      getTruth( "TruthThickness", m_truthDimensions[0] );
      getTruth( "TruthThicknessTolerance", m_truthDimensionsTolerances[0] );
      getTruth( "TruthThicknessD2", m_truthDimensions[1] );
      getTruth( "TruthThicknessD2Tolerance", m_truthDimensionsTolerances[1] );
      getTruth( "TruthThicknessD3", m_truthDimensions[2] );
      getTruth( "TruthThicknessD3Tolerance", m_truthDimensionsTolerances[2] );
      
      m_truthFitMassFractions.clear();
      const rapidxml::xml_node<> *mass_frac_node = XML_FIRST_NODE(material_node, "TruthMassFractions");
      XML_FOREACH_CHILD( src_node, mass_frac_node, "SelfAttenSrc" )
      {
        const string nuc_str = SpecUtils::xml_value_str( XML_FIRST_NODE(src_node, "Nuclide") );
        const string val_str = SpecUtils::xml_value_str( XML_FIRST_NODE(src_node, "Value") );
        const string tol_str = SpecUtils::xml_value_str( XML_FIRST_NODE(src_node, "Tolerance") );
        
        assert( !nuc_str.empty() && !val_str.empty() && !tol_str.empty() );
        if( nuc_str.empty() || val_str.empty() || tol_str.empty() )
          continue;
        
        const SandiaDecay::Nuclide * const nuc = db->nuclide( nuc_str );
        const SandiaDecay::Element * el = nullptr;
        
        if( nuc )
          el = db->element( nuc->atomicNumber );
        else
          el = db->element( nuc_str );
        
        assert( el );
        if( !el )
          continue;
        
        double value, tolerance;
        if( !(stringstream(val_str) >> value) || !(stringstream(tol_str) >> tolerance)
           || (value < 0.0) || (value > 1.0) || (tolerance < 0.0) || (tolerance > 1.0) )
        {
          assert( 0 );
          continue;
        }
        
        m_truthFitMassFractions[el][nuc] = make_pair( value, tolerance );
      }//XML_FOREACH_CHILD( src_node, mass_frac_node, "SelfAttenSrc" )
#endif //#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      
      bool vestigual_FitMassFraction = false;
      if( m_forFitting )
      {
        const rapidxml::xml_node<> *fitmassfrac_node = XML_FIRST_NODE(material_node, "FitMassFraction");
        if( fitmassfrac_node && fitmassfrac_node->value() )
        {
          const string valstr = SpecUtils::xml_value_str( fitmassfrac_node );
          if( !(stringstream(valstr) >> vestigual_FitMassFraction) )
            throw runtime_error( "Invalid FitMassFraction value '" + valstr + "'" );
        }//if( m_forFitting )
      }//if( m_forFitting )

      bool fracs_are_of_element = true;
      
      for( const rapidxml::xml_node<> *iso_node = XML_FIRST_NODE(material_node, "Nuclide");
          iso_node; iso_node = XML_NEXT_TWIN(iso_node) )
      {
        name_node = XML_FIRST_NODE( iso_node, "Name");
        const rapidxml::xml_node<> *frac_node = XML_FIRST_NODE( iso_node, "ElementMassFrac" );
        const rapidxml::xml_node<> * const fit_node = XML_FIRST_NODE( iso_node, "Fit" );
        
        if( !frac_node )
        {
          fracs_are_of_element = false;
          frac_node = XML_FIRST_NODE( iso_node, "MassFrac" );
        }
        
        const string namestr = SpecUtils::xml_value_str( name_node );
        const string fractionstr = SpecUtils::xml_value_str( frac_node );
        if( namestr.empty() || fractionstr.empty() )
          throw runtime_error( "Missing invalid name/mass frac node form iso" );
        
        const SandiaDecay::Nuclide * const nuc = db->nuclide( namestr );
        const SandiaDecay::Element * const el = nuc ? db->element(nuc->atomicNumber) : db->element(namestr);
        if( !el )
          throw runtime_error( namestr + " is not a valid isotope or element" );
        
        double fraction;
        if( !(stringstream(fractionstr) >> fraction) )
          throw runtime_error( "Invalid mass fraction: '" + fractionstr + "'" );
        
        for( const auto &v : m_nuclideFractions_[el] )
        {
          if( std::get<0>(v) == nuc )
            throw runtime_error( "Nuclide '" + namestr + "' specified multiple times." );
        }
        
        bool fitFraction = vestigual_FitMassFraction;
        if( fit_node )
        {
          const string valstr = SpecUtils::xml_value_str( fit_node );
          if( !(stringstream(valstr) >> fitFraction) )
            throw runtime_error( "Invalid FitMassFraction value '" + valstr + "' for " + namestr );
        }//if( fit_node )
        
        if( !m_material )
          throw runtime_error( "Mass-fraction specified, without a valid shielding material" );
        
        bool valid_element = false;
        for( size_t i = 0; !valid_element && (i < m_material->elements.size()); ++i )
          valid_element = (m_material->elements[i].first == el);
        
        // A material may list nuclides, instead of their element.  `nuc` is nullptr for the "other", non-source,
        //  part of the element.
        for( size_t i = 0; !valid_element && (i < m_material->nuclides.size()); ++i )
        {
          const SandiaDecay::Nuclide * const mat_nuc = m_material->nuclides[i].first;
          valid_element = nuc ? (mat_nuc == nuc) : (mat_nuc && (mat_nuc->atomicNumber == el->atomicNumber));
        }
        
        if( !valid_element )
          throw runtime_error( "A mass-fraction for '" + namestr
                              + "' was specified, but material '" + m_material->name
                              + "' doesnt have that element." );
        
        m_nuclideFractions_[el].emplace_back( nuc, fraction, fitFraction );
      }//for( loop over isotope nodes )
      
      if( !fracs_are_of_element )
      {
        for( auto &el_nucs : m_nuclideFractions_ )
        {
          double *other_frac = nullptr;
          vector<double *> nuclide_fracs;
          for( tuple<const SandiaDecay::Nuclide *,double,bool> &nuc : el_nucs.second )
          {
            if( std::get<0>(nuc) )
              nuclide_fracs.push_back( &(std::get<1>(nuc)) );
            else
              other_frac = &(std::get<1>(nuc));
          }
          
          const double el_frac = m_material->massFractionOfElementInMaterial( el_nucs.first );
          const double sum = material_to_element_fractions( nuclide_fracs, other_frac, el_frac );
          if( scaled_nuclides && (sum > 1.0) )
          {
            for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc : el_nucs.second )
            {
              if( std::get<0>(nuc) )
                (*scaled_nuclides)[std::get<0>(nuc)] = 1.0 / sum;
            }
          }//if( scaled_nuclides && (sum > 1.0) )
          
          if( sum > 1.01 )
            m_scaledFractionSums[el_nucs.first] = sum;
        }//for( auto &el_nucs : m_nuclideFractions_ )
        
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
        for( auto &el_nucs : m_truthFitMassFractions )
        {
          double *other_frac = nullptr;
          vector<double *> nuclide_fracs;
          const double el_frac = m_material ? m_material->massFractionOfElementInMaterial( el_nucs.first ) : 0.0;
          for( auto &nuc_val_tol : el_nucs.second )
          {
            pair<double,double> &val_tol = nuc_val_tol.second;
            if( nuc_val_tol.first )
              nuclide_fracs.push_back( &val_tol.first );
            else
              other_frac = &val_tol.first;
            
            if( nuc_val_tol.first && (el_frac > 0.0) )
              val_tol.second = std::min( 1.0, val_tol.second / el_frac );
          }//for( auto &nuc_val_tol : el_nucs.second )
          
          material_to_element_fractions( nuclide_fracs, other_frac, el_frac );
        }//for( auto &el_nucs : m_truthFitMassFractions )
#endif
      }//if( !fracs_are_of_element )
     
        
      for( auto trace_node = XML_FIRST_NODE(material_node, "TraceSource");
            trace_node; trace_node = XML_NEXT_TWIN(trace_node) )
      {
        TraceSourceInfo trace;
        trace.deSerialize( trace_node );
        m_traceSources.push_back( std::move(trace) );
      }//for( loop over trace nodes )
    }//if( material_node )
  }//void deSerialize( const rapidxml::xml_node<char> *shield_node, MaterialDB *materialDb )
    

  std::string ShieldingInfo::encodeStateToUrl() const
  {
    // "V=1&G=S&D1=1.2cm&N=Fe&NTRACE=3&TRACEN=1&V=1&N=U238&A=1.2uCi&T=total&F=1"
    // "V": version
    // "G": geometry
    // "F": for fitting; if not specified than false
    // "D1": "D2": Thickness, depth, etc
    // "FD1": "FD2": fit the corresponding dimensions
    // "N": material name
    // "ND": material density, in g/cm3 - only present if the user changed it from the materials default
    // "AN": atomic number
    // "FAN": fit atomic number - if not specified than false
    // "AD": areal density
    // "FAD": fit areal density - if not specified than false
    // ...

    string answer = "V=1";
    
    if( m_forFitting )
      answer += "&F=1";
    
    if( m_isGenericMaterial )
    {
      const double ad_g_cm2 = m_dimensions[1] * PhysicalUnits::cm2 / PhysicalUnits::gram;
      answer += "&AD=" + SpecUtils::printCompact(ad_g_cm2, 7);
      answer += "&AN=" + SpecUtils::printCompact(m_dimensions[0], 7);
      
      if( m_forFitting && m_fitDimensions[0] )
        answer += "&FAN=1";
      if( m_forFitting && m_fitDimensions[1] )
        answer += "&FAD=1";
    }else
    {
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      const shared_ptr<const Material> base = m_material
                            ? MaterialDB::materialFromNameOrFormula( m_material->name, db ) : nullptr;

      // To keep URLs short, leave out what is in parentheses, e.g. "Fe (iron)" - but only if what is left still gives
      //  this material; "soft tissue (ICRU-4)" and "soft tissue (ICRP)" differ in just that.
      std::string material = m_material ? m_material->name : string();
      const string::size_type open_pos = material.find('(');
      const string::size_type close_pos = (open_pos == string::npos) ? open_pos : material.find(')', open_pos);
      if( close_pos != string::npos )
      {
        string short_name = material;
        short_name.erase( open_pos, close_pos - open_pos + 1 );
        SpecUtils::trim( short_name );
        const shared_ptr<const Material> from_short = MaterialDB::materialFromNameOrFormula( short_name, db );
        if( base && from_short && (from_short->name == base->name) && (from_short->density == base->density) )
          material = short_name;
      }//if( the name has something in parentheses )
      SpecUtils::ireplace_all(material, "#", "%23" );
      SpecUtils::ireplace_all(material, "&", "%26" );
      SpecUtils::trim( material );

      answer += "&N=" + material;

      // Only write the density if the user changed it from the materials default, to keep URLs short
      if( m_material )
      {
        const float base_density = base ? base->density : m_material->density;
        const float larger = std::max( fabs(base_density), fabs(m_material->density) );
        if( fabs(m_material->density - base_density) > 1.0E-6f*larger )
        {
          const double density_g_cm3 = m_material->density * PhysicalUnits::cm3 / PhysicalUnits::g;
          answer += "&ND=" + SpecUtils::printCompact( density_g_cm3, 7 );
        }
      }//if( m_material )

      using PhysicalUnits::cm;
        
      switch( m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          answer += "&G=S&D1=" + SpecUtils::printCompact(m_dimensions[0]/cm, 7) + "cm";
          if( m_forFitting && m_fitDimensions[0] )
            answer += "&FD1=1";
          break;
          
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          if( m_geometry == GammaInteractionCalc::GeometryType::CylinderEndOn )
            answer += "&G=CE";
          else
            answer += "&G=CS";
          answer += "&D1=" + SpecUtils::printCompact(m_dimensions[0]/cm, 7) + "cm";
          answer += "&D2=" + SpecUtils::printCompact(m_dimensions[1]/cm, 7) + "cm";
          if( m_forFitting && m_fitDimensions[0] )
            answer += "&FD1=1";
          if( m_forFitting && m_fitDimensions[1] )
            answer += "&FD2=1";
          break;
          
        case GammaInteractionCalc::GeometryType::Rectangular:
          answer += "&G=R";
          answer += "&D1=" + SpecUtils::printCompact(m_dimensions[0]/cm, 7) + "cm";
          answer += "&D2=" + SpecUtils::printCompact(m_dimensions[1]/cm, 7) + "cm";
          answer += "&D3=" + SpecUtils::printCompact(m_dimensions[2]/cm, 7) + "cm";
          if( m_forFitting && m_fitDimensions[0] )
            answer += "&FD1=1";
          if( m_forFitting && m_fitDimensions[1] )
            answer += "&FD2=1";
          if( m_forFitting && m_fitDimensions[2] )
            answer += "&FD3=1";
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( m_geometry )
      
      // TODO: encode self-attenuating and trace sources, and maybe "truth" value; with a string like "NTRACE=3&TRACEN=1&V=1&N=U238&A=1.2uCi&T=total&F=1"
    }//if( m_isGenericMaterial ) / else
    
    return answer;
  }//std::string encodeStateToUrl() const
    
  
  void ShieldingInfo::handleAppUrl( std::string query_str )
  {
    // "V=1&G=S&D1=1.2cm&N=Fe"
    // "V": version
    // "G": geometry
    // "F": for fitting; if not specified than false
    // "D1": "D2": Thickness, depth, etc
    // "FD1": "FD2": fit the cooresponding dimensions
    // "N": material name
    // "ND": material density, in g/cm3 - only present if the user changed it from the materials default
    // "AN": atomic number
    // "FAN": fit atomic number - if not specified than false
    // "AD": areal density
    // "FAD": fit areal density - if not specified than false
    // ...

    const map<string,string> values = AppUtils::query_str_key_values( query_str );
    
    auto iter = values.find( "V" );
    if( (iter == end(values)) || ((iter->second != "1") && !SpecUtils::istarts_with(iter->second, "1.")) )
      throw runtime_error( "ShieldingInfo URI not compatible version" );
    
    iter = values.find( "F" );
    m_forFitting = (iter == end(values)) ? false : (iter->second == "1");
    
    const bool generic = values.count( "AN" );
    m_isGenericMaterial = generic;
    
    if( generic )
    {
      m_material = nullptr;
      m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
      
      // Get all the values, and validate, before setting valus
      iter = values.find( "AN" );
      assert( iter != end(values) ); //If we are here, we know `values` cintains 'AN'
      const string an_str = iter->second;
      
      if( (iter = values.find( "AD" )) == end(values) )
        throw runtime_error( "ShieldingSelect missing AD in URI." );
      
      const string ad_str = iter->second;
      
      // Validate AN and AD are numbers, within acceptable range
      try
      {
        // `parse_float` also takes NaN, and ignores what is after the number, like in "7,2"
        float an, ad;
        if( !XmlUtils::is_number_text(an_str, false) || !SpecUtils::parse_float( an_str.c_str(), an_str.size(), an) )
          throw runtime_error( "AN '" + an_str + "' not float" );
        if( !XmlUtils::is_number_text(ad_str, false) || !SpecUtils::parse_float( ad_str.c_str(), ad_str.size(), ad) )
          throw runtime_error( "AD '" + ad_str + "' not float" );
        
        if( (an < MassAttenuation::sm_min_xs_atomic_number)
           || (an > MassAttenuation::sm_max_xs_atomic_number) )
          throw runtime_error( "AN '" + an_str + "' is out of range" );
        
        if( (ad < 0.0f)
           || (ad > static_cast<float>(GammaInteractionCalc::sm_max_areal_density_g_cm2)) )
          throw runtime_error( "AD '" + ad_str + "' is out of range" );
        
        m_dimensions[0] = an;
        m_dimensions[1] = ad * (PhysicalUnits::gram / PhysicalUnits::cm2);
        m_dimensions[2] = 0.0f;
      }catch( std::exception &e )
      {
        throw runtime_error( "ShieldingSelect invalid AN or AD in URI: " + string(e.what()) );
      }
      
      iter = values.find( "FAN" );
      const bool fitAN = (!m_forFitting || (iter == end(values))) ? false : (iter->second == "1");
      
      iter = values.find( "FAD" );
      const bool fitAD = (!m_forFitting || (iter == end(values))) ? false : (iter->second == "1");
      
      m_fitDimensions[0] = fitAN;
      m_fitDimensions[1] = fitAD;
      m_fitDimensions[2] = false;
    }else
    {
      if( (iter = values.find( "G" )) == end(values) )
        throw runtime_error( "ShieldingSelect missing geometry in URI." );
      
      const string &geom_str = iter->second;
      m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      
      if( SpecUtils::iequals_ascii(geom_str, "S") )
        m_geometry = GammaInteractionCalc::GeometryType::Spherical;
      else if( SpecUtils::iequals_ascii(geom_str, "CE") )
        m_geometry = GammaInteractionCalc::GeometryType::CylinderEndOn;
      else if( SpecUtils::iequals_ascii(geom_str, "CS") )
        m_geometry = GammaInteractionCalc::GeometryType::CylinderSideOn;
      else if( SpecUtils::iequals_ascii(geom_str, "R") )
        m_geometry = GammaInteractionCalc::GeometryType::Rectangular;
      else
        throw runtime_error( "ShieldingSelect invalid geometry '" + geom_str + "' in URI" );
      
      string d1str, d2str, d3str;
      bool fitD1 = false, fitD2 = false, fitD3 = false;
      
      auto getDim = [&]( const string &key, double &val, bool &fit ) {
        if( (iter = values.find(key)) == end(values) )
          throw runtime_error( "ShieldingSelect missing dimension '" + key + "' in URI." );

        const string &valstr = iter->second;
        if( !valstr.empty() )
        {
          try
          {
            val = static_cast<float>( PhysicalUnits::stringToDistance( PhysicalUnits::savedDistanceText(valstr) ) );
            if( val < 0.0 )
              throw runtime_error( "Distance must be positive." );
          }catch( std::exception & )
          {
            throw runtime_error( "ShieldingSelect invalid dimension '" + valstr + "' for '" + key + "'" );
          }
        }//if( !valstr.empty() )
        
        iter = values.find( "F" + key );
        fit = (!m_forFitting || (iter == end(values))) ? false : (iter->second == "1");
      };//getDim
      
      
      for( size_t i = 0; i < 3; ++i )
      {
        m_dimensions[i] = 0.0f;
        m_fitDimensions[i] = false;
      }
      
      switch( m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Rectangular:
           getDim("D3", m_dimensions[2], m_fitDimensions[2]);
          // drop-through intentional
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
           getDim("D2", m_dimensions[1], m_fitDimensions[1]);
          // drop-through intentional
        case GammaInteractionCalc::GeometryType::Spherical:
          getDim("D1", m_dimensions[0], m_fitDimensions[0]);
          break;
          
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( geometry )
      
      if( (iter = values.find( "N" )) == end(values) )
        throw runtime_error( "ShieldingSelect missing material name in URI." );
      
      string materialstr = iter->second;
      SpecUtils::ireplace_all(materialstr, "%23", "#" );
      SpecUtils::ireplace_all(materialstr, "%26", "&" );
      
      if( materialstr.empty() )
      {
        m_material = nullptr;
      }else
      {
        const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
        std::shared_ptr<const Material> mat = MaterialDB::materialFromNameOrFormula( materialstr, db );
        if( !mat )
          throw runtime_error( "Invalid material name '" + materialstr + "'" );

        // A user-modified density is carried separately from the material name
        iter = values.find( "ND" );
        if( iter != end(values) )
        {
          float density_g_cm3 = 0.0f;
          if( !XmlUtils::is_number_text( iter->second, false )
             || !SpecUtils::parse_float( iter->second.c_str(), iter->second.size(), density_g_cm3 )
             || (density_g_cm3 <= 0.0f) )
            throw runtime_error( "ShieldingInfo invalid material density '" + iter->second + "' in URI" );

          auto modified = make_shared<Material>( *mat );
          modified->density = static_cast<float>( density_g_cm3 * PhysicalUnits::g / PhysicalUnits::cm3 );
          mat = modified;
        }//if( a density was specified )

        m_material = mat;
      }//if( !materialstr.empty() ) / else
      
      
      // Self-atten source stuff
      //std::map<const SandiaDecay::Nuclide *,double> m_nuclideFractions;
      
      // Trace-source stuff
      //std::vector<TraceSourceInfo> m_traceSources;
    }//if( generic ) / else
  }//void ShieldingInfo::handleAppUrl( std::string query_str )
    
  
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
  void ShieldingInfo::equalEnough( const ShieldingInfo &lhs, const ShieldingInfo &rhs )
  {
    if( lhs.m_geometry != rhs.m_geometry )
      throw runtime_error( "ShieldingInfo LHS Geometry != RHS Geometry ("
                          + string(GammaInteractionCalc::to_str(lhs.m_geometry))
                          + " != " + string(GammaInteractionCalc::to_str(rhs.m_geometry)) + ")" ) ;
    
    if( lhs.m_isGenericMaterial != rhs.m_isGenericMaterial )
      throw runtime_error( "ShieldingInfo LHS IsGenericMaterial != RHS IsGenericMaterial" );
    
    if( lhs.m_forFitting != rhs.m_forFitting )
      throw runtime_error( "ShieldingInfo LHS ForFitting != RHS ForFitting" );

    if( (!lhs.m_material) != (!rhs.m_material) )
      throw runtime_error( "ShieldingInfo LHS material validity != RHS material validity" );

    if( lhs.m_material )
    {
      try
      {
        Material::equalEnough( *lhs.m_material, *rhs.m_material );
      }catch( std::exception &e )
      {
        throw runtime_error( "ShieldingInfo LHS material != RHS material: " + string(e.what()) );
      }
    }//if( lhs.m_material )
    
    
    
    int ndim = 0;
    switch( lhs.m_geometry )
    {
      case GammaInteractionCalc::GeometryType::Spherical:
        ndim = 1;
        break;
        
      case GammaInteractionCalc::GeometryType::CylinderEndOn:
      case GammaInteractionCalc::GeometryType::CylinderSideOn:
        ndim = 2;
        break;
      
      case GammaInteractionCalc::GeometryType::Rectangular:
        ndim = 3;
        break;
        
      case GammaInteractionCalc::GeometryType::NumGeometryType:
        if( lhs.m_isGenericMaterial )
          ndim = 2;
        break;
    }//switch( lhs.m_geometry )
    
    for( int i = 0; i < ndim; ++i )
    {
      {
        const float m = std::max( fabs(lhs.m_dimensions[i]), fabs(rhs.m_dimensions[i]) );
        const float d = fabs(lhs.m_dimensions[i] - rhs.m_dimensions[i]);
        if( (m > 1.0E-9) && (fabs(d) > 1.0E-6*m) )
        {
          throw runtime_error( "ShieldingInfo for dimension " + std::to_string(i) + " differs:"
                               + " LHS=" + std::to_string(lhs.m_dimensions[i])
                               +  ", RHS=" + std::to_string(rhs.m_dimensions[i]) );
        }
      }
      
      if( lhs.m_fitDimensions[i] != rhs.m_fitDimensions[i] )
        throw runtime_error( "ShieldingInfo LHS FitDimension " + std::to_string(i) + " differs from RHS." );
      
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      if( lhs.m_truthDimensions[i].has_value() != rhs.m_truthDimensions[i].has_value() )
        throw runtime_error( "ShieldingInfo LHS TruthDimension validity != RHS TruthDimension validity" );
      
      if( lhs.m_truthDimensions[i].has_value() )
      {
        const float lval = *lhs.m_truthDimensions[i];
        const float rval = *rhs.m_truthDimensions[i];
        const float mval = std::max( fabs(lval), fabs(rval) );
        const float dval = fabs(lval - rval);
        
        if( (mval > 1.0E-9) && (fabs(dval) > 1.0E-6*mval) )
          throw runtime_error( "ShieldingInfo LHS TruthValue != RHS TruthValue" );
      }//if( lhs.m_truthDimensions[i].has_value() )
      
      
      if( lhs.m_truthDimensionsTolerances[i].has_value() != rhs.m_truthDimensionsTolerances[i].has_value() )
        throw runtime_error( "ShieldingInfo LHS TruthDimensionTolerance validity != RHS TruthDimensionTolerance validity" );
      
      if( lhs.m_truthDimensionsTolerances[i].has_value() )
      {
        const float lval = *lhs.m_truthDimensionsTolerances[i];
        const float rval = *rhs.m_truthDimensionsTolerances[i];
        const float mval = std::max( fabs(lval), fabs(rval) );
        const float dval = fabs(lval - rval);
        
        if( (mval > 1.0E-9) && (fabs(dval) > 1.0E-6*mval) )
          throw runtime_error( "ShieldingInfo LHS TruthTolerance != RHS TruthTolerance" );
      }//if( lhs.m_truthDimensions[i].has_value() )
#endif
    }//for( int i = 0; i < ndim; ++i )
    
    
    // Self-atten source stuff
    if( lhs.m_nuclideFractions_.size() != rhs.m_nuclideFractions_.size() )
      throw runtime_error( "ShieldingInfo LHS NumSourceElements (" + std::to_string(lhs.m_nuclideFractions_.size()) + ") != RHS NumSourceElements (" + std::to_string(rhs.m_nuclideFractions_.size()) + ")" );
    
    for( const auto &elToNucFrac : lhs.m_nuclideFractions_ )
    {
      const SandiaDecay::Element * const el = elToNucFrac.first;
      assert( el );
      if( !rhs.m_nuclideFractions_.count(el) )
        throw runtime_error( "ShieldingInfo LHS has element "
                            + (el ? el->symbol : string("nullptr"))
                            + " as source, but RHS doesnt" );
      if( !el )
        throw logic_error( "Got nullptr SandiaDecay::Element in ShieldingInfo::equalEnough" );
      
      const auto lhs_el_pos = lhs.m_nuclideFractions_.find(el);
      const auto rhs_el_pos = rhs.m_nuclideFractions_.find(el);
      
      if( lhs_el_pos == end(lhs.m_nuclideFractions_) )
        throw logic_error( "Failed to find SandiaDecay::Element in lhs" );
      
      if( rhs_el_pos == end(rhs.m_nuclideFractions_) )
        throw logic_error( "RHS m_nuclideFractions_ does not have " + (el ? el->symbol : "nullptr") + " element." );
      
      const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &lhs_nucs = lhs_el_pos->second;
      const vector<tuple<const SandiaDecay::Nuclide *,double,bool>> &rhs_nucs = rhs_el_pos->second;
      
      if( lhs_nucs.size() != rhs_nucs.size() )
        throw runtime_error( "ShieldingInfo LHS number of nucs (" + std::to_string(lhs_nucs.size()) 
                            + ") != RHS number of nucs (" + std::to_string(rhs_nucs.size()) 
                            + ") for " + el->symbol );
      
      for( const tuple<const SandiaDecay::Nuclide *,double,bool> &lhs_nuc : lhs_nucs )
      {
        const SandiaDecay::Nuclide * const nuc = std::get<0>( lhs_nuc );
        const double lval = std::get<1>( lhs_nuc );
        const double lfit = std::get<2>( lhs_nuc );
        
        const tuple<const SandiaDecay::Nuclide *,double,bool> *rhs_nuc = nullptr;
        for( const tuple<const SandiaDecay::Nuclide *,double,bool> &rhs_nuc_try : rhs_nucs )
        {
          if( nuc == std::get<0>(rhs_nuc_try) )
          {
            rhs_nuc = &rhs_nuc_try;
            break;
          }
        }
        
        if( !rhs_nuc )
          throw runtime_error( "ShieldingInfo LHS has nuclide "
                              + (nuc ? nuc->symbol : string("nullptr"))
                              + " as source, but RHS doesnt" );
        
        const double rval = std::get<1>( *rhs_nuc );
        const double rfit = std::get<2>( *rhs_nuc );
        
        const float mval = std::max( fabs(lval), fabs(rval) );
        const float dval = fabs(lval - rval);
        
        if( (mval > 1.0E-9) && (fabs(dval) > 1.0E-6*mval) )
          throw runtime_error( "ShieldingInfo LHS MassFraction for "
                              + (nuc ? nuc->symbol : string("other"))
                              + " != RHS MassFraction ("
                              + std::to_string(lval) + " vs " + std::to_string(rval) + ")" );
        
        if( lfit != rfit )
          throw runtime_error( "ShieldingInfo LHS Fit MassFraction for "
                              + (nuc ? nuc->symbol : string("nullptr"))
                              + " != RHS Fit MassFraction ("
                              + std::to_string(lfit) + " vs " + std::to_string(rfit) + ")" );
      }//for( const tuple<const SandiaDecay::Nuclide *,double,bool> &rhs_nuc : lhs_nucs )
    }//for( const auto &nucFrac : lmfrac )
    
    // Trace-source stuff
    if( lhs.m_traceSources.size() != rhs.m_traceSources.size() )
      throw runtime_error( "ShieldingInfo LHS NumTraceSources != RHS NumTraceSources" );
    
    for( size_t i = 0; i < lhs.m_traceSources.size(); ++i )
      TraceSourceInfo::equalEnough( lhs.m_traceSources[i], rhs.m_traceSources[i] );
  }//void equalEnough( const ShieldingInfo &lhs, const ShieldingInfo &rhs )
#endif //PERFORM_DEVELOPER_CHECKS
  
  
FitShieldingInfo::FitShieldingInfo()
  : ShieldingInfo(),
  m_dimensionUncerts{ -1.0, -1.0, -1.0 },
  m_nuclideFractionUncerts{},
  m_traceSourceActivityUncerts{}
{
}
  
  
const char *backDecayStatusName( const BackDecayStatus status )
{
  switch( status )
  {
    case BackDecayStatus::Ok:                    return "Ok";
    case BackDecayStatus::DecayedAway:           return "DecayedAway";
    case BackDecayStatus::DependsOnUndetermined: return "DependsOnUndetermined";
  }//switch( status )

  assert( 0 );
  return "Unknown";
}//const char *backDecayStatusName( const BackDecayStatus status )


double BackDecaySpec::time_before_meas( const SpecUtils::time_point_t &meas_start ) const
{
  switch( mode )
  {
    case Mode::DurationBeforeMeas:
      if( !std::isfinite(duration) )
        throw runtime_error( "The back-decay duration is not a valid number." );
      return duration;

    case Mode::DateTime:
    {
      if( SpecUtils::is_special(date) )
        throw runtime_error( "No back-decay reference date/time has been entered." );

      if( SpecUtils::is_special(meas_start) )
        throw runtime_error( "The spectrum start time is not known, so the time to the back-decay"
                             " reference date/time can not be computed; enter a duration instead." );

      const std::chrono::duration<double> diff = meas_start - date;
      return diff.count() * PhysicalUnits::second;
    }//case Mode::DateTime:
  }//switch( mode )

  assert( 0 );
  throw std::logic_error( "Invalid BackDecaySpec::Mode" );
}//double BackDecaySpec::time_before_meas(...)


SpecUtils::time_point_t BackDecaySpec::reference_time( const SpecUtils::time_point_t &meas_start ) const
{
  switch( mode )
  {
    case Mode::DurationBeforeMeas:
    {
      const double offset_us = 1.0E6 * duration / PhysicalUnits::second;
      // Keep well inside the microsecond-count range (~292 thousand years).
      if( SpecUtils::is_special(meas_start) || !std::isfinite(offset_us) || (fabs(offset_us) > 4.0E18) )
        return SpecUtils::time_point_t{};

      const SpecUtils::time_point_t ref = meas_start - std::chrono::microseconds( static_cast<int64_t>( std::round(offset_us) ) );

      // Dates far enough from now (e.g., more than ~1500 years ago) can not be written as text that
      //  reads back, so are not usable as a date - only as a duration.
      if( SpecUtils::is_special(ref)
         || (SpecUtils::time_from_string( SpecUtils::to_extended_iso_string(ref) ) != ref) )
        return SpecUtils::time_point_t{};

      return ref;
    }//case Mode::DurationBeforeMeas:

    case Mode::DateTime:
      return date;
  }//switch( mode )

  assert( 0 );
  return SpecUtils::time_point_t{};
}//SpecUtils::time_point_t BackDecaySpec::reference_time(...)


bool BackDecaySpec::is_default() const
{
  return !enabled && (mode == Mode::DurationBeforeMeas) && (duration == 0.0) && SpecUtils::is_special(date);
}


bool BackDecaySpec::operator==( const BackDecaySpec &rhs ) const
{
  return (enabled == rhs.enabled) && (mode == rhs.mode) && (duration == rhs.duration)
         && (SpecUtils::is_special(date) ? SpecUtils::is_special(rhs.date) : (date == rhs.date));
}


bool BackDecaySpec::operator!=( const BackDecaySpec &rhs ) const
{
  return !(*this == rhs);
}


void BackDecaySpec::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  // Nothing written if never used, so setups without back-decay serialize exactly as they did
  //  before this option existed.
  if( is_default() )
    return;

  rapidxml::xml_document<char> *doc = parent_node ? parent_node->document() : nullptr;
  if( !doc )
    throw runtime_error( "BackDecaySpec::serialize: invalid parent" );

  rapidxml::xml_node<char> *base_node = doc->allocate_node( rapidxml::node_element, "BackDecay" );
  parent_node->append_node( base_node );

  base_node->append_attribute( doc->allocate_attribute( "Enabled", enabled ? "1" : "0" ) );
  const char *mode_str = (mode == Mode::DateTime) ? "DateTime" : "Duration";
  base_node->append_attribute( doc->allocate_attribute( "Mode", mode_str ) );

  // Both values are kept, so switching modes in the GUI does not lose what was entered.
  if( duration != 0.0 )
  {
    char buffer[64] = { '\0' };
    snprintf( buffer, sizeof(buffer), "%.17g", duration / PhysicalUnits::second );
    const char *value = doc->allocate_string( buffer );
    base_node->append_node( doc->allocate_node( rapidxml::node_element, "Duration", value ) );
  }//if( duration != 0.0 )

  if( !SpecUtils::is_special(date) )
  {
    const char *value = doc->allocate_string( SpecUtils::to_extended_iso_string(date).c_str() );
    base_node->append_node( doc->allocate_node( rapidxml::node_element, "DateTime", value ) );
  }//if( !SpecUtils::is_special(date) )
}//void BackDecaySpec::serialize(...)


void BackDecaySpec::deSerialize( const rapidxml::xml_node<char> *parent_node )
{
  *this = BackDecaySpec();

  const rapidxml::xml_node<char> *base_node = parent_node ? XML_FIRST_NODE(parent_node, "BackDecay") : nullptr;
  if( !base_node )
    return;

  // This option does not affect the fit, so a node this version can not read (e.g., a mode added
  //  later) is skipped - leaving back-decay off - rather than failing to load the whole model.
  try
  {
    deSerializeNode( base_node );
  }catch( std::exception &e )
  {
    cerr << "Ignoring invalid <BackDecay> node: " << e.what() << endl;
    *this = BackDecaySpec();
  }//try / catch
}//void BackDecaySpec::deSerialize(...)


void BackDecaySpec::deSerializeNode( const rapidxml::xml_node<char> *base_node )
{
  assert( base_node );

  const rapidxml::xml_attribute<char> *enabled_attrib = XML_FIRST_ATTRIB( base_node, "Enabled" );
  const string enabled_str = SpecUtils::xml_value_str( enabled_attrib );
  enabled = (enabled_str == "1") || SpecUtils::iequals_ascii(enabled_str, "true");

  const string mode_str = SpecUtils::xml_value_str( XML_FIRST_ATTRIB(base_node, "Mode") );
  if( SpecUtils::iequals_ascii(mode_str, "DateTime") )
    mode = Mode::DateTime;
  else if( mode_str.empty() || SpecUtils::iequals_ascii(mode_str, "Duration") )
    mode = Mode::DurationBeforeMeas;
  else
    throw runtime_error( "BackDecay invalid Mode: '" + mode_str + "'" );

  const rapidxml::xml_node<char> *dur_node = XML_FIRST_NODE( base_node, "Duration" );
  if( dur_node )
  {
    const string dur_str = SpecUtils::xml_value_str( dur_node );
    double seconds = 0.0;
    if( !(stringstream(dur_str) >> seconds) || !std::isfinite(seconds) )
      throw runtime_error( "BackDecay invalid Duration: '" + dur_str + "'" );
    duration = seconds * PhysicalUnits::second;
  }//if( dur_node )

  const rapidxml::xml_node<char> *date_node = XML_FIRST_NODE( base_node, "DateTime" );
  if( date_node )
  {
    const string date_str = SpecUtils::xml_value_str( date_node );
    date = SpecUtils::time_from_string( date_str );
    if( SpecUtils::is_special(date) )
      throw runtime_error( "BackDecay invalid DateTime: '" + date_str + "'" );
  }//if( date_node )
}//void BackDecaySpec::deSerializeNode(...)


bool RandomSumSpec::is_default() const
{
  return (*this == RandomSumSpec());
}


bool RandomSumSpec::operator==( const RandomSumSpec &rhs ) const
{
  return (enabled == rhs.enabled) && (fit_time == rhs.fit_time)
         && (fabs(resolving_time - rhs.resolving_time) <= 1.0E-9*std::max( fabs(resolving_time), 1.0E-6*PhysicalUnits::second ));
}


bool RandomSumSpec::operator!=( const RandomSumSpec &rhs ) const
{
  return !(*this == rhs);
}


void RandomSumSpec::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  // Nothing written if never used, so setups without the correction serialize as they did before.
  if( is_default() )
    return;

  rapidxml::xml_document<char> *doc = parent_node ? parent_node->document() : nullptr;
  if( !doc )
    throw runtime_error( "RandomSumSpec::serialize: invalid parent" );

  rapidxml::xml_node<char> *base_node = doc->allocate_node( rapidxml::node_element, "RandomSumming" );
  parent_node->append_node( base_node );

  base_node->append_attribute( doc->allocate_attribute( "Enabled", enabled ? "1" : "0" ) );
  base_node->append_attribute( doc->allocate_attribute( "FitTime", fit_time ? "1" : "0" ) );

  char buffer[64] = { '\0' };
  snprintf( buffer, sizeof(buffer), "%.17g", resolving_time / PhysicalUnits::second );
  const char *value = doc->allocate_string( buffer );
  base_node->append_node( doc->allocate_node( rapidxml::node_element, "ResolvingTime", value ) );
}//void RandomSumSpec::serialize(...)


void RandomSumSpec::deSerialize( const rapidxml::xml_node<char> *parent_node )
{
  *this = RandomSumSpec();

  const rapidxml::xml_node<char> *base_node = parent_node ? XML_FIRST_NODE(parent_node, "RandomSumming") : nullptr;
  if( !base_node )
    return;

  const auto attrib_bool = [base_node]( const char *name, const bool default_value ) -> bool {
    const rapidxml::xml_attribute<char> *attrib = base_node->first_attribute( name );
    if( !attrib )
      return default_value;
    const string val = SpecUtils::xml_value_str( attrib );
    return (val == "1") || SpecUtils::iequals_ascii( val, "true" );
  };

  enabled = attrib_bool( "Enabled", false );
  fit_time = attrib_bool( "FitTime", true );

  const rapidxml::xml_node<char> *time_node = XML_FIRST_NODE( base_node, "ResolvingTime" );
  if( time_node )
  {
    const string val = SpecUtils::xml_value_str( time_node );
    double seconds = 0.0;
    if( !(stringstream(val) >> seconds) || !std::isfinite(seconds) )
      throw runtime_error( "RandomSumming invalid ResolvingTime: '" + val + "'" );
    resolving_time = seconds * PhysicalUnits::second;
  }//if( time_node )
}//void RandomSumSpec::deSerialize(...)


const BackDecaySourceResult *BackDecayResults::source( const SandiaDecay::Nuclide *nuc ) const
{
  for( const BackDecaySourceResult &src : sources )
  {
    if( src.nuclide == nuc )
      return &src;
  }
  return nullptr;
}//const BackDecaySourceResult *BackDecayResults::source(...)


BackDecayResults compute_back_decay( const std::vector<SourceFitDef> &sources,
                                     const BackDecaySpec &spec,
                                     const SpecUtils::time_point_t &meas_start,
                                     const bool interference_correction )
{
  // Ages are only used for what a source grows into other fitted sources.  An aged SandiaDecay
  //  mixture is scaled by 2^(age/half-life), which underflows past ~1000 half-lives, so limit them
  //  (as DecayBatchCalc does) - by then the in-growth is long since settled anyway.
  const double max_age_half_lives = 500.0;

  BackDecayResults answer;
  answer.spec = spec;
  answer.meas_start = meas_start;
  answer.ref_time = spec.reference_time( meas_start );

  try
  {
    answer.time_before_meas = spec.time_before_meas( meas_start );
  }catch( std::exception &e )
  {
    answer.error = e.what();
    return answer;
  }//try / catch

  const double dt = answer.time_before_meas;
  const size_t nsrc = sources.size();
  answer.sources.resize( nsrc );

  vector<const SandiaDecay::Nuclide *> nucs( nsrc, nullptr );
  vector<double> acts( nsrc, 0.0 ), ages( nsrc, 0.0 );
  vector<vector<string>> notes( nsrc );
  for( size_t i = 0; i < nsrc; ++i )
  {
    const SandiaDecay::Nuclide * const nuc = sources[i].nuclide;
    assert( nuc );
    nucs[i] = nuc;
    const double act = sources[i].activity, age = sources[i].age;
    acts[i] = (std::isfinite(act) && (act > 0.0)) ? act : 0.0;
    ages[i] = (std::isfinite(age) && (age > 0.0)) ? age : 0.0;

    if( nuc && !nuc->isStable() && (nuc->halfLife > 0.0) && (ages[i] > max_age_half_lives*nuc->halfLife) )
    {
      char buffer[256] = { '\0' };
      snprintf( buffer, sizeof(buffer), "The age of %s (%.3G half-lives) is longer than can be"
               " evaluated; %.0f half-lives is used.", nuc->symbol.c_str(), ages[i]/nuc->halfLife,
               max_age_half_lives );
      notes[i].push_back( buffer );
      ages[i] = max_age_half_lives * nuc->halfLife;
    }//if( age too long to evaluate )
  }//for( size_t i = 0; i < nsrc; ++i )

  // ancestors[i] are the indices of the other fitted sources that are ancestors of source i.
  vector<vector<size_t>> ancestors( nsrc );
  for( size_t i = 0; i < nsrc; ++i )
  {
    if( !nucs[i] )
      continue;

    const vector<const SandiaDecay::Nuclide *> forebearers = nucs[i]->forebearers();
    for( size_t j = 0; j < nsrc; ++j )
    {
      if( nucs[j] && (nucs[j] != nucs[i])
         && (std::find( begin(forebearers), end(forebearers), nucs[j] ) != end(forebearers)) )
      {
        ancestors[i].push_back( j );
      }
    }//for( size_t j = 0; j < nsrc; ++j )
  }//for( size_t i = 0; i < nsrc; ++i )

  const auto is_ancestor_of = [&ancestors]( const size_t anc, const size_t desc ) -> bool {
    return std::find( begin(ancestors[desc]), end(ancestors[desc]), anc ) != end(ancestors[desc]);
  };

  const auto nuc_list = [&nucs]( const vector<size_t> &indices ) -> string {
    string names;
    for( const size_t j : indices )
      names += (names.empty() ? "" : ", ") + (nucs[j] ? nucs[j]->symbol : string("?"));
    return names;
  };

  // What a source's value depends on, besides its own fitted activity: with interference correction
  //  a source keeps its own in-growth, so only an ancestor taken as pure at the reference time (its
  //  age being shorter than the back-decay time) has an effect; without it, every fitted source is
  //  taken as pure at the reference time (see below), so every ancestor does.
  vector<vector<size_t>> coupled_to( nsrc );
  for( size_t i = 0; i < nsrc; ++i )
  {
    for( const size_t j : ancestors[i] )
    {
      if( (dt != 0.0) && (!interference_correction || ((dt > 0.0) && (ages[j] < dt))) )
        coupled_to[i].push_back( j );
    }
  }//for( size_t i = 0; i < nsrc; ++i )

  // Earlier than the measurement: each source's own share at the reference time, for given
  //  present activities and ages - the solution of the coupled problem.
  //
  //  With interference correction, the fit models what each source grows into the other fitted
  //  nuclides separately from their own activities: each source is seeded at the reference time
  //  with its age less the back-decay time (so it keeps the in-growth it already had then), and its
  //  in-growth is added to the present activities the past state must reproduce.  An age shorter
  //  than the back-decay time gives a seed age of zero - taken as pure at the reference time - so
  //  what it has grown in since is subtracted from the progeny, rather than being scaled up with it.
  //
  //  Without interference correction, each fit activity is all of that nuclide's activity, so every
  //  source is taken as pure at the reference time, and only in-growth since then is subtracted.
  const auto past_state = [&]( const vector<double> &a, const vector<double> &ag )
                                                          -> DecayBatchCalc::PastActivitySolution {
    vector<double> total_now = a;
    for( size_t i = 0; interference_correction && (i < nsrc); ++i )
    {
      if( !nucs[i] || nucs[i]->isStable() || (a[i] <= 0.0) || (ag[i] <= 0.0) )
        continue;

      bool feeds_another = false;
      for( size_t j = 0; !feeds_another && (j < nsrc); ++j )
        feeds_another = is_ancestor_of( i, j );
      if( !feeds_another )
        continue;

      SandiaDecay::NuclideMixture mix;
      mix.addAgedNuclideByActivity( nucs[i], a[i], ag[i] );
      for( size_t j = 0; j < nsrc; ++j )
      {
        if( is_ancestor_of( i, j ) )
          total_now[j] += static_cast<double>( mix.activity( 0.0, nucs[j] ) );
      }
    }//for( each source that may feed another )

    vector<double> seed_ages( nsrc, 0.0 );
    for( size_t i = 0; interference_correction && (i < nsrc); ++i )
      seed_ages[i] = std::max( 0.0, ag[i] - dt );

    return DecayBatchCalc::solve_past_activities( nucs, total_now, seed_ages, dt, false );
  };//past_state lambda

  // Later than (or at) the measurement, without interference correction: every fitted nuclide pure
  //  at the measurement, with all of its activity, decayed forward as one mixture - so the in-growth
  //  from the other fitted sources is added (the inverse of `past_state` for this case).  Rows of one
  //  nuclide share its activity in proportion to their present activities.
  const auto later_state = [&]( const vector<double> &a ) -> vector<double> {
    SandiaDecay::NuclideMixture mix;
    map<const SandiaDecay::Nuclide *,pair<double,size_t>> now_total;  //{activity, num rows}
    for( size_t i = 0; i < nsrc; ++i )
    {
      if( !nucs[i] || nucs[i]->isStable() )
        continue;
      if( a[i] > 0.0 )
        mix.addNuclideByActivity( nucs[i], a[i] );
      now_total[nucs[i]].first += a[i];
      now_total[nucs[i]].second += 1;
    }//for( size_t i = 0; i < nsrc; ++i )

    vector<double> then( nsrc, 0.0 );
    for( size_t i = 0; i < nsrc; ++i )
    {
      if( !nucs[i] || nucs[i]->isStable() || (mix.numInitialNuclides() == 0) )
        continue;
      const pair<double,size_t> &total = now_total[nucs[i]];
      const double share = (total.first > 0.0) ? (a[i] / total.first) : (1.0 / total.second);
      then[i] = share * static_cast<double>( mix.activity( -dt, nucs[i] ) );
    }//for( size_t i = 0; i < nsrc; ++i )

    return then;
  };//later_state lambda

  vector<double> variance( nsrc, 0.0 );

  if( dt > 0.0 )
  {
    const DecayBatchCalc::PastActivitySolution nominal = past_state( acts, ages );

    // Propagate each input uncertainty separately (no fit correlations are available).  The
    //  solution is linear in the activities, so a one-sided step is exact for them; ages enter
    //  non-linearly, so use a central difference.
    for( size_t k = 0; k < nsrc; ++k )
    {
      const std::optional<double> &act_unc = sources[k].activityUncertainty;
      if( act_unc.has_value() && std::isfinite(*act_unc) && (*act_unc > 0.0) )
      {
        vector<double> stepped = acts;
        stepped[k] += *act_unc;
        const DecayBatchCalc::PastActivitySolution sol = past_state( stepped, ages );
        for( size_t i = 0; i < nsrc; ++i )
        {
          const double diff = sol.past_activities[i] - nominal.past_activities[i];
          variance[i] += diff * diff;
        }
      }//if( activity uncertainty )

      const std::optional<double> &age_unc = sources[k].ageUncertainty;
      if( interference_correction && age_unc.has_value() && std::isfinite(*age_unc) && (*age_unc > 0.0) )
      {
        vector<double> up = ages, down = ages;
        up[k] += *age_unc;
        down[k] = std::max( 0.0, ages[k] - *age_unc );
        const double span = up[k] - down[k];
        const DecayBatchCalc::PastActivitySolution sol_up = past_state( acts, up );
        const DecayBatchCalc::PastActivitySolution sol_down = past_state( acts, down );
        for( size_t i = 0; i < nsrc; ++i )
        {
          const double diff = (sol_up.past_activities[i] - sol_down.past_activities[i]) * (*age_unc) / span;
          variance[i] += diff * diff;
        }
      }//if( age uncertainty )
    }//for( size_t k = 0; k < nsrc; ++k )

    for( size_t i = 0; i < nsrc; ++i )
    {
      BackDecaySourceResult &res = answer.sources[i];
      if( nominal.status[i] == DecayBatchCalc::PastActivityStatus::DecayedAway )
        res.status = BackDecayStatus::DecayedAway;
      else if( nominal.depends_on_decayed_away[i] )
        res.status = BackDecayStatus::DependsOnUndetermined;
      else
        res.activity = nominal.past_activities[i];
    }//for( size_t i = 0; i < nsrc; ++i )
  }else if( interference_correction )
  {
    // Later than the measurement (or at it): each source decays on its own, its in-growth into other
    //  fitted nuclides staying part of it - so nothing is coupled.
    for( size_t i = 0; i < nsrc; ++i )
    {
      const double lambda = (nucs[i] && !nucs[i]->isStable()) ? nucs[i]->decayConstant() : 0.0;
      const double factor = std::exp( lambda * dt );
      answer.sources[i].activity = acts[i] * factor;

      const std::optional<double> &act_unc = sources[i].activityUncertainty;
      if( act_unc.has_value() && std::isfinite(*act_unc) && (*act_unc > 0.0) )
        variance[i] = (*act_unc) * (*act_unc) * factor * factor;
    }//for( size_t i = 0; i < nsrc; ++i )
  }else
  {
    const vector<double> nominal = later_state( acts );
    for( size_t k = 0; k < nsrc; ++k )
    {
      const std::optional<double> &act_unc = sources[k].activityUncertainty;
      if( act_unc.has_value() && std::isfinite(*act_unc) && (*act_unc > 0.0) )
      {
        vector<double> stepped = acts;
        stepped[k] += *act_unc;
        const vector<double> then = later_state( stepped );
        for( size_t i = 0; i < nsrc; ++i )
          variance[i] += (then[i] - nominal[i]) * (then[i] - nominal[i]);
      }//if( activity uncertainty )
    }//for( size_t k = 0; k < nsrc; ++k )

    for( size_t i = 0; i < nsrc; ++i )
      answer.sources[i].activity = nominal[i];
  }//if( dt > 0.0 ) / else if( interference_correction ) / else

  vector<size_t> coupled_srcs;

  for( size_t i = 0; i < nsrc; ++i )
  {
    BackDecaySourceResult &res = answer.sources[i];
    const SandiaDecay::Nuclide * const nuc = nucs[i];
    const string symbol = nuc ? nuc->symbol : string("?");

    res.nuclide = nuc;
    res.activity_now = acts[i];
    res.has_fitted_ancestor = !ancestors[i].empty();
    res.half_lives = (nuc && (nuc->halfLife > 0.0) && std::isfinite(nuc->halfLife)) ? (dt / nuc->halfLife) : 0.0;
    // With interference correction a source keeps its age (pure at the reference time if it is not
    //  that old); without it every source is taken as pure at the earlier of the two times.
    res.age_at_ref = interference_correction ? std::max( 0.0, ages[i] - dt ) : std::max( 0.0, -dt );

    switch( res.status )
    {
      case BackDecayStatus::DecayedAway:
      {
        char buffer[512] = { '\0' };
        snprintf( buffer, sizeof(buffer), "Can not be determined: the reference time is %.0f half-lives"
                  " of %s before the measurement, so its activity then has no measurable effect now.",
                  res.half_lives, symbol.c_str() );
        notes[i].insert( begin(notes[i]), buffer );
        break;
      }//case BackDecayStatus::DecayedAway:

      case BackDecayStatus::DependsOnUndetermined:
      {
        vector<size_t> undetermined;
        for( const size_t j : ancestors[i] )
        {
          if( answer.sources[j].status == BackDecayStatus::DecayedAway )
            undetermined.push_back( j );
        }

        notes[i].insert( begin(notes[i]), "Can not be determined: it is fed by " + nuc_list(undetermined)
                                          + ", whose activity at the reference time can not be determined." );
        break;
      }//case BackDecayStatus::DependsOnUndetermined:

      case BackDecayStatus::Ok:
      {
        if( variance[i] > 0.0 )
          res.activity_uncertainty = std::sqrt( variance[i] );

        res.ratio = (res.activity_now > 0.0) ? (res.activity / res.activity_now) : 0.0;

        if( coupled_to[i].empty() )
          break;

        coupled_srcs.push_back( i );

        // With interference correction, say when an ancestor was taken as pure at the reference
        //  time (without it they all are, which the overall warning says).
        if( interference_correction )
        {
          const string anc = nuc_list( coupled_to[i] );
          notes[i].push_back( "The age of " + anc + " is shorter than the back-decay time, so " + anc
                              + (coupled_to[i].size() > 1 ? " are" : " is") + " taken as pure at the"
                              " reference time, and the " + symbol + " grown in since then is not part of "
                              + symbol + "'s activity then." );
        }//if( interference_correction )

        if( (dt > 0.0) && (res.activity < 0.0) )
        {
          string neg = "In-growth from " + nuc_list(coupled_to[i]) + " since the reference time is more"
                       " than the fitted " + symbol;
          if( res.activity_uncertainty.has_value() && (*res.activity_uncertainty > 0.0) )
          {
            const double nsigma = fabs(res.activity) / *res.activity_uncertainty;
            char buffer[128] = { '\0' };
            if( nsigma <= 2.0 )
              snprintf( buffer, sizeof(buffer), "; consistent with zero (%.1f sigma)", nsigma );
            else
              snprintf( buffer, sizeof(buffer), "; inconsistent by %.1f sigma - check the ages", nsigma );
            neg += buffer;
          }//if( we have an uncertainty )
          notes[i].push_back( neg + "." );
        }//if( res.activity < 0.0 )
        break;
      }//case BackDecayStatus::Ok:
    }//switch( res.status )

    for( const string &note : notes[i] )
      res.note += (res.note.empty() ? "" : " ") + note;
  }//for( size_t i = 0; i < nsrc; ++i )

  if( !coupled_srcs.empty() )
  {
    const string names = nuc_list( coupled_srcs );

    if( !interference_correction )
      answer.warnings.push_back( "Interference correction is off, so the fit activity of " + names
                    + " is taken as all of its activity: the other nuclides being fit are taken as pure"
                    + ((dt > 0.0) ? " at the reference time, and what they have grown into it since then"
                                    " is subtracted."
                                  : " at the measurement, and what they grow into it by the reference"
                                    " time is added.") );

    answer.warnings.push_back( "The uncertainties at the reference time of " + names + " neglect"
                               " correlations with the fit activities of the nuclides that feed them." );
  }//if( any source depends on another )

  return answer;
}//BackDecayResults compute_back_decay(...)


std::string back_decay_time_str( const SpecUtils::time_point_t &t )
{
  if( SpecUtils::is_special(t) )
    return string();

  string answer = SpecUtils::to_extended_iso_string( t );  //e.x., "2019-12-28T12:00:00"
  const size_t tpos = answer.find( 'T' );
  if( tpos != string::npos )
    answer[tpos] = ' ';
  return answer;
}//std::string back_decay_time_str( const SpecUtils::time_point_t &t )


void ShieldingSourceFitOptions::serialize( rapidxml::xml_node<char> *parent_node ) const
{
  // For backwards compatibility, we wont create a <ShieldingSourceFitOptions> node,
  //  but just put values directly under `parent_node`.
  if( !parent_node )
    throw runtime_error( "ShieldingSourceFitOptions::serialize: invalid parent" );
  
  rapidxml::xml_document<char> *doc = parent_node->document();
  if( !doc )
    throw runtime_error( "ShieldingSourceFitOptions::serialize: couldnt get document" );
  
  const char *name = "MultipleIsotopesPerPeak";
  const char *value = multiple_nucs_contribute_to_peaks ? "1" : "0";
  rapidxml::xml_node<char> *node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  name = "AttenuateForAir";
  value = attenuate_for_air ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  name = "DecayCorrect";
  value = account_for_decay_during_meas ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  name = "MultithreadComputation";
  value = multithread_self_atten ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  
  name = "BackgroundPeakSubtraction";
  value = background_peak_subtract ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  name = "SameAgeIsotopes";
  value = same_age_isotopes ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );
  
  name = "ComputeEffectiveShielding";
  value = compute_effective_shielding ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  // The efficiency-uncertainty handling used to be a single bool `account_for_drf_uncert`
  //  serialized as "AccountForDrfUncert".  It is now the 3-state `drf_uncert_method`, written as
  //  the enum int under "DrfUncertaintyMethod".  We ALSO keep writing the legacy bool node
  //  (on == not-None) so an older build reading a newer file still gets a sensible on/off.
  name = "DrfUncertaintyMethod";
  value = doc->allocate_string( std::to_string( static_cast<int>(drf_uncert_method) ).c_str() );
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  name = "AccountForDrfUncert";
  value = (drf_uncert_method != DrfUncertaintyMethod::None) ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  name = "DrfUncertIncludeAssumed";
  value = drf_uncert_include_assumed ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  name = "CorrectForCascadeSumming";
  value = correct_for_cascade_summing ? "1" : "0";
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  name = "VolumetricEffMethod";
  switch( volumetric_eff_method )
  {
    case VolumetricEffMethod::Auto:       value = "auto";     break;
    case VolumetricEffMethod::MCTransfer: value = "mc";       break;
    case VolumetricEffMethod::EffTran:    value = "efftran";  break;
    case VolumetricEffMethod::FlatDisk:   value = "flatdisk"; break;
    case VolumetricEffMethod::ImportedGrid: value = "grid";   break;
  }//switch( volumetric_eff_method )
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  name = "PhotopeakClusterSigma";
  char buffer[64] = { '\0' };
  snprintf( buffer, sizeof(buffer), "%.9g", photopeak_cluster_sigma );
  value = doc->allocate_string( buffer );
  node = doc->allocate_node( rapidxml::node_element, name, value );
  parent_node->append_node( node );

  back_decay.serialize( parent_node );  //Writes nothing unless back-decay has been used
  random_sum.serialize( parent_node );  //Writes nothing unless random summing has been used
}//void serialize( rapidxml::xml_node<char> *parent_node ) const
  
  
void ShieldingSourceFitOptions::deSerialize( const rapidxml::xml_node<char> *parent_node )
{
  if( !parent_node )
    throw runtime_error( "ShieldingSourceFitOptions::deSerialize: invalid parent" );
  
  // Reset values
  *this = ShieldingSourceFitOptions();
  
  auto boolval = []( const rapidxml::xml_node<char> *n ) -> bool {
    const string val = SpecUtils::xml_value_str( n );
    if( val.empty() )
      throw runtime_error( "ShieldingSourceFitOptions node " + SpecUtils::xml_name_str(n) + " missing value" );
    return (val == "1") || SpecUtils::iequals_ascii(val, "true")  || SpecUtils::iequals_ascii(val, "yes");
  };
  
  const rapidxml::xml_node<char> *node = XML_FIRST_NODE( parent_node, "MultipleIsotopesPerPeak" );
  if( !node )
    throw runtime_error( "ShieldingSourceFitOptions missing MultipleIsotopesPerPeak node" );
  
  multiple_nucs_contribute_to_peaks = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "AttenuateForAir" );
  if( node )
    attenuate_for_air = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "DecayCorrect" );
  if( node )
    account_for_decay_during_meas = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "MultithreadComputation" );
  if( node )
    multithread_self_atten = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "BackgroundPeakSubtraction" );
  if( node )
    background_peak_subtract = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "SameAgeIsotopes" );
  if( node )
    same_age_isotopes = boolval( node );
  
  node = XML_FIRST_NODE( parent_node, "ComputeEffectiveShielding" );
  if( node )
    compute_effective_shielding = boolval( node );

  // Efficiency-uncertainty handling: prefer the new 3-state "DrfUncertaintyMethod" enum node;
  //  fall back to the legacy bool "AccountForDrfUncert" (1 -> ErrorPropagation, 0 -> None) for
  //  files written before this became an enum.  Absent both keeps the struct default
  //  (ErrorPropagation - `deSerialize` reset the struct to defaults above).
  node = XML_FIRST_NODE( parent_node, "DrfUncertaintyMethod" );
  if( node )
  {
    const string val = SpecUtils::xml_value_str( node );
    int method = 0;
    if( !(stringstream(val) >> method)
        || (method < static_cast<int>(DrfUncertaintyMethod::None))
        || (method > static_cast<int>(DrfUncertaintyMethod::Likelihood)) )
      throw runtime_error( "ShieldingSourceFitOptions invalid DrfUncertaintyMethod: '" + val + "'" );
    drf_uncert_method = static_cast<DrfUncertaintyMethod>( method );
  }else
  {
    node = XML_FIRST_NODE( parent_node, "AccountForDrfUncert" );
    if( node )
      drf_uncert_method = boolval( node ) ? DrfUncertaintyMethod::ErrorPropagation
                                          : DrfUncertaintyMethod::None;
  }//if( new enum node ) / else ( legacy bool node )

  // Absent from state written before this option existed - those fits used the assumed part.
  node = XML_FIRST_NODE( parent_node, "DrfUncertIncludeAssumed" );
  drf_uncert_include_assumed = node ? boolval( node ) : true;

  node = XML_FIRST_NODE( parent_node, "CorrectForCascadeSumming" );
  if( node )
    correct_for_cascade_summing = boolval( node );  //absent in older XML -> keeps the default (false)

  node = XML_FIRST_NODE( parent_node, "VolumetricEffMethod" );
  if( node )
  {
    const string val = SpecUtils::xml_value_str( node );
    if( SpecUtils::iequals_ascii(val, "auto") )
      volumetric_eff_method = VolumetricEffMethod::Auto;
    else if( SpecUtils::iequals_ascii(val, "mc") )
      volumetric_eff_method = VolumetricEffMethod::MCTransfer;
    else if( SpecUtils::iequals_ascii(val, "efftran") )
      volumetric_eff_method = VolumetricEffMethod::EffTran;
    else if( SpecUtils::iequals_ascii(val, "flatdisk") )
      volumetric_eff_method = VolumetricEffMethod::FlatDisk;
    else if( SpecUtils::iequals_ascii(val, "grid") )
      volumetric_eff_method = VolumetricEffMethod::ImportedGrid;
    else
      throw runtime_error( "ShieldingSourceFitOptions invalid VolumetricEffMethod: '" + val + "'" );
  }//if( node )  //absent in older XML -> keeps the default (Auto)

  node = XML_FIRST_NODE( parent_node, "PhotopeakClusterSigma" );
  if( node )
  {
    const string clusterstr = SpecUtils::xml_value_str(node);
    if( !(stringstream(clusterstr) >> photopeak_cluster_sigma) )
      throw runtime_error( "ShieldingSourceFitOptions invalid cluster sigma: '" + clusterstr + "'" );
  }//if( node )

  back_decay.deSerialize( parent_node );  //absent in older XML -> not enabled
  random_sum.deSerialize( parent_node );  //absent in older XML -> not enabled
}//void deSerialize( const rapidxml::xml_node<char> *parent_node )
  
  
#if( PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
void ShieldingSourceFitOptions::equalEnough( const ShieldingSourceFitOptions &lhs, const ShieldingSourceFitOptions &rhs )
{
  if( lhs.multiple_nucs_contribute_to_peaks != rhs.multiple_nucs_contribute_to_peaks )
    throw runtime_error( "ShieldingSourceFitOptions LHS multiple_nucs_contribute_to_peaks != RHS multiple_nucs_contribute_to_peaks" );
  
  if( lhs.attenuate_for_air != rhs.attenuate_for_air )
    throw runtime_error( "ShieldingSourceFitOptions LHS attenuate_for_air != RHS attenuate_for_air" );
  
  if( lhs.account_for_decay_during_meas != rhs.account_for_decay_during_meas )
    throw runtime_error( "ShieldingSourceFitOptions LHS account_for_decay_during_meas != RHS account_for_decay_during_meas" );
  
  if( lhs.multithread_self_atten != rhs.multithread_self_atten )
    throw runtime_error( "ShieldingSourceFitOptions LHS multithread_self_atten != RHS multithread_self_atten" );
  
  if( fabs(lhs.photopeak_cluster_sigma - rhs.photopeak_cluster_sigma) > 1.0E-8
     && fabs(lhs.photopeak_cluster_sigma - rhs.photopeak_cluster_sigma) > 1.0E-6*std::max(lhs.photopeak_cluster_sigma,rhs.photopeak_cluster_sigma) )
    throw runtime_error( "ShieldingSourceFitOptions LHS photopeak_cluster_sigma != RHS photopeak_cluster_sigma" );
  
  if( lhs.background_peak_subtract != rhs.background_peak_subtract )
    throw runtime_error( "ShieldingSourceFitOptions LHS background_peak_subtract != RHS background_peak_subtract" );
  
  if( lhs.same_age_isotopes != rhs.same_age_isotopes )
    throw runtime_error( "ShieldingSourceFitOptions LHS same_age_isotopes != RHS same_age_isotopes" );
  
  if( lhs.compute_effective_shielding != rhs.compute_effective_shielding )
    throw runtime_error( "ShieldingSourceFitOptions LHS compute_effective_shielding != RHS compute_effective_shielding" );

  if( lhs.drf_uncert_method != rhs.drf_uncert_method )
    throw runtime_error( "ShieldingSourceFitOptions LHS drf_uncert_method != RHS drf_uncert_method" );

  if( lhs.drf_uncert_include_assumed != rhs.drf_uncert_include_assumed )
    throw runtime_error( "ShieldingSourceFitOptions LHS drf_uncert_include_assumed != RHS drf_uncert_include_assumed" );

  if( lhs.correct_for_cascade_summing != rhs.correct_for_cascade_summing )
    throw runtime_error( "ShieldingSourceFitOptions LHS correct_for_cascade_summing != RHS correct_for_cascade_summing" );

  if( lhs.volumetric_eff_method != rhs.volumetric_eff_method )
    throw runtime_error( "ShieldingSourceFitOptions LHS volumetric_eff_method != RHS volumetric_eff_method" );

  const BackDecaySpec &lbd = lhs.back_decay, &rbd = rhs.back_decay;
  if( (lbd.enabled != rbd.enabled) || (lbd.mode != rbd.mode) )
    throw runtime_error( "ShieldingSourceFitOptions LHS back_decay enabled/mode != RHS back_decay" );

  if( fabs(lbd.duration - rbd.duration) > 1.0E-6*std::max( 1.0, std::max(fabs(lbd.duration), fabs(rbd.duration)) ) )
    throw runtime_error( "ShieldingSourceFitOptions LHS back_decay.duration != RHS back_decay.duration" );

  if( SpecUtils::is_special(lbd.date) != SpecUtils::is_special(rbd.date)
     || (!SpecUtils::is_special(lbd.date)
         && (std::chrono::abs(lbd.date - rbd.date) > std::chrono::microseconds(1))) )
    throw runtime_error( "ShieldingSourceFitOptions LHS back_decay.date != RHS back_decay.date" );

  if( lhs.random_sum != rhs.random_sum )
    throw runtime_error( "ShieldingSourceFitOptions LHS random_sum != RHS random_sum" );
}//void equalEnough( const ShieldingSourceFitOptions &lhs, const ShieldingSourceFitOptions &rhs )
#endif
  
  
const char *drfUncertUsedName( const DrfUncertUsed used )
{
  switch( used )
  {
    case DrfUncertUsed::None:              return "None";
    case DrfUncertUsed::Stated:            return "Stated";
    case DrfUncertUsed::GeometryModelOnly: return "GeometryModelOnly";
    case DrfUncertUsed::IncludesAssumed:   return "IncludesAssumed";
  }//switch( used )

  assert( 0 );
  return "None";
}//drfUncertUsedName(...)


const char *drfUncertMethodName( const DrfUncertaintyMethod method )
{
  switch( method )
  {
    case DrfUncertaintyMethod::None:             return "None";
    case DrfUncertaintyMethod::ErrorPropagation: return "ErrorPropagation";
    case DrfUncertaintyMethod::Likelihood:       return "Likelihood";
  }//switch( method )

  assert( 0 );
  return "None";
}//drfUncertMethodName(...)


ModelFitProgress::ModelFitProgress()
  : m_mutex{},
  chi2( std::numeric_limits<double>::max() ),
  elapsedTime( 0.0 ),
  numFcnCalls( 0 ),
  parameters{},
  update_period_ms( sm_model_update_frequency_ms ),
  want_provisional( false ),
  provisional{}
{    
}

  
/** Assembles the background-subtracted observed counts and uncertainties for the peaks used in the
 fit, in the SAME peak-inclusion and background-subtraction order as
 #ShieldingSourceChi2Fcn::expected_observed_chis (and #expected_peak_counts_imp).  Shared by the
 Ceres driver and the results/whitening path so the ordering can never drift between them.

 A non-positive area uncertainty is clamped to a Poisson floor (and, if `results` is non-null, noted
 once) so downstream residuals cannot blow up to inf/NaN.
 */
static void assemble_included_observed( const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                                        std::vector<double> &observed,
                                        std::vector<double> &observed_uncert,
                                        ShieldingSourceFitCalc::ModelFitResults *results = nullptr )
{
  observed.clear();
  observed_uncert.clear();

  bool warned_zero_uncert = false;
  const std::vector<PeakDef> &fit_peaks = chi2Fcn.peaks();
  const std::vector<PeakDef> &back_peaks = chi2Fcn.backgroundPeaks();
  for( const PeakDef &peak : fit_peaks )
  {
    if( !GammaInteractionCalc::ShieldingSourceChi2Fcn::peakHasModelEntry( peak ) )
      continue;

    double observed_counts = peak.peakArea();
    double observed_uncertainty = peak.peakAreaUncert();

    const GammaInteractionCalc::BackgroundOverlap back_overlap
                              = GammaInteractionCalc::overlapping_background( peak, back_peaks );
    const double backCounts = back_overlap.counts, backUncert2 = back_overlap.uncert2;

    if( backCounts > 0.0 )
    {
      observed_counts -= backCounts;
      observed_uncertainty = sqrt( observed_uncertainty*observed_uncertainty + backUncert2 );
    }

    // A non-positive area uncertainty would make the residual (obs-exp)/uncert blow up to
    //  inf/NaN and the solver would fail opaquely.  Real fit peaks always have a positive
    //  Poisson area uncertainty; clamp to a Poisson floor so the fit can proceed, and note it.
    if( !(observed_uncertainty > 0.0) )
    {
      observed_uncertainty = std::sqrt( std::max( std::fabs(observed_counts), 1.0 ) );
      if( results && !warned_zero_uncert )
      {
        warned_zero_uncert = true;
        results->errormsgs.push_back( "A peak had a non-positive area uncertainty; using a"
                                      " Poisson estimate so the fit could proceed." );
      }
    }//if( non-positive area uncertainty )

    observed.push_back( observed_counts );
    observed_uncert.push_back( observed_uncertainty );
  }//for( const PeakDef &peak : fit_peaks )
}//assemble_included_observed(...)


/** Builds the GLS whitening matrix L^{-1} (row-major, n x n) from the per-peak detector-efficiency
 fractional covariance, so displayed pulls can be whitened identically to the fit objective.

 Sigma = diag(stat^2) + diag(counts_for_cov) . C_eff_frac . diag(counts_for_cov), Sigma = L L^T;
 returns L^{-1} (lower-triangular).

 `counts_for_cov` scales the (correlated) efficiency term: it must be the EXPECTED (model) counts,
 NOT the observed counts.  Scaling a correlated normalization-type uncertainty by the measured data
 is Peelle's Pertinent Puzzle - it biases the GLS fit systematically below the data.  The purely
 statistical term stays observed-based (`observed_uncert`), since that is the data point's own
 Poisson uncertainty.

 `ridge_rel`, when > 0, adds a tiny relative jitter to the diagonal on a first Cholesky failure and
 retries once: the fully-correlated band makes Sigma near rank-1, and silently discarding the whole
 efficiency term (the empty-vector fallback) would re-introduce the very underestimate we fix here.

 Returns an empty vector when there is no usable covariance or the Cholesky still fails, in which
 case callers keep the plain diagonal (statistics-only) behavior.
 */
static std::vector<double> compute_efficiency_whitening( const std::vector<double> &counts_for_cov,
                                                         const std::vector<double> &observed_uncert,
                                                         const std::vector<double> &eff_cov,
                                                         const double ridge_rel = 0.0 )
{
  const size_t n = counts_for_cov.size();
  if( (n == 0) || (observed_uncert.size() != n) || (eff_cov.size() != (n*n)) )
    return {};

  Eigen::MatrixXd Sigma( n, n );
  for( size_t i = 0; i < n; ++i )
    for( size_t j = 0; j < n; ++j )
      Sigma(i,j) = counts_for_cov[i] * eff_cov[i*n + j] * counts_for_cov[j];
  for( size_t i = 0; i < n; ++i )
    Sigma(i,i) += observed_uncert[i] * observed_uncert[i];

  Eigen::LLT<Eigen::MatrixXd> llt( Sigma );
  if( (llt.info() != Eigen::Success) && (ridge_rel > 0.0) )
  {
    for( size_t i = 0; i < n; ++i )
      Sigma(i,i) += ridge_rel * Sigma(i,i);
    llt.compute( Sigma );
  }
  if( llt.info() != Eigen::Success )
    return {};

  const Eigen::MatrixXd Linv = llt.matrixL().solve( Eigen::MatrixXd::Identity(n,n) );
  std::vector<double> whiten( n*n );
  for( size_t i = 0; i < n; ++i )
    for( size_t j = 0; j < n; ++j )
      whiten[i*n + j] = Linv(i,j);
  return whiten;
}//compute_efficiency_whitening(...)


/** The average per-peak deviation shown on the fit chart: dev = sqrt(chi2 / N), where N is the
 number of plotted peaks (`peak_comparisons`), NOT the degrees of freedom.  Single-sourced here so
 the C++ warning, the chart's "<dev>", and any report all use the identical numerator (fit chi2) and
 denominator (peak count).  Returns 0 when it cannot be computed.
 */
static double average_peak_deviation( const ShieldingSourceFitCalc::ModelFitResults &results )
{
  const size_t n = results.peak_comparisons ? results.peak_comparisons->size() : 0;
  if( (n == 0) || !(results.chi2 > 0.0) )
    return 0.0;
  return std::sqrt( results.chi2 / static_cast<double>(n) );
}//average_peak_deviation(...)


/** Detects non-fatal warning conditions for a completed (Final) fit and appends human-readable
 messages to `results->warnings`.  Centralizing this means every consumer - the desktop fit-message
 area, the phone fit bar's "issue" pill, and the text/HTML/CSV reports - picks up each warning
 automatically; add future warning conditions here rather than at call sites.

 English strings (no WString::tr), matching the `errormsgs` convention: this runs on the fit worker
 thread / in batch, where the Wt message bundles aren't necessarily available.  Avoid '<'/'>'/'&' in
 the text so it renders correctly in the HTML report and the XHTML message area without escaping.
 */
static void check_for_fit_warnings( ShieldingSourceFitCalc::ModelFitResults &results,
                                    const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                                    const std::vector<double> &params )
{
  // Zero-volume source: a trace or self-attenuating source needs a non-zero shielding volume to
  //  carry activity.  Now that zero-thickness shieldings are allowed, flag a source-bearing shell
  //  that ended the fit with zero volume - it contributes nothing and its fitted activity / mass
  //  fraction is meaningless.  Skip generic shieldings: they can't carry sources, and
  //  traceNuclidesForMaterial()/selfAttenuatingNuclides()/volumeOfMaterial() all throw on them.
  const size_t nmaterials = chi2Fcn.numMaterials();
  for( size_t i = 0; i < nmaterials; ++i )
  {
    if( chi2Fcn.isGenericMaterial(i) )
      continue;

    const bool is_source = !chi2Fcn.traceNuclidesForMaterial(i).empty()
                           || !chi2Fcn.selfAttenuatingNuclides(i).empty();
    if( is_source && (chi2Fcn.volumeOfMaterial(i,params) <= 0.0) )
    {
      results.warnings.push_back( "A shielding that carries a source has zero volume (zero"
        " thickness), so it contributes no activity and its fitted activity is meaningless." );
      break;
    }
  }//for( size_t i = 0; i < nmaterials; ++i )

  // Ages: changes made to the requested age fits, fitted ages that are only lower limits or are
  //  poorly determined, and age-dependent lines of nuclides whose age can't be fit.
  {
    const vector<string> &age_notes = chi2Fcn.ageFitNotes();
    results.warnings.insert( end(results.warnings), begin(age_notes), end(age_notes) );

    for( const ShieldingSourceFitCalc::SourceFitDef &src : results.fit_src_info )
    {
      if( !src.nuclide || !src.fitAge || (ShieldingSourceFitCalc::age_definer(src) != src.nuclide) )
        continue;

      const string &name = src.nuclide->symbol;
      const string fit_age_str = PhysicalUnits::printToBestTimeUnits( src.age, 2 );
      if( src.ageLowerLimit )
      {
        const string limit = AgeSensitivity::lower_limit_age_str( *src.ageLowerLimit, false );
        results.warnings.push_back( "The peaks used can't determine the " + name + " age past about "
                      + limit + "; the fitted " + fit_age_str + " only shows it is at least " + limit + " old." );
        continue;
      }

      const GammaInteractionCalc::ShieldingSourceChi2Fcn::AgeFitInfo * const info = chi2Fcn.ageFitInfo( src.nuclide );
      const bool large_uncert = (src.ageUncertainty && (*src.ageUncertainty > src.age));
      const bool at_bound = ((src.age <= 0.0) || (info && (src.age >= 0.99*info->max_age)));
      if( !large_uncert && !at_bound )
        continue;

      // The covariance decides the age is poorly determined; the peak-only estimate gives the reason.
      string reason = "it is correlated with the other fit parameters";
      if( info && info->constraint )
      {
        if( info->constraint->best_sigma_ln_age > 1.0 )
          reason = "the peaks whose intensity depends on age are not statistically significant enough";
        else if( info->constraint->sigma_ln_age_at( std::max( src.age, 1.0 ) ) > 1.0 )
          reason = "the ratios of the peaks used have mostly stopped changing by the fitted age";
      }
      results.warnings.push_back( "The fitted " + name + " age (" + fit_age_str + ") is not well determined"
                                  + string(at_bound ? ", and is at the limit of the allowed range" : "")
                                  + ": " + reason + "." );
    }//for( const SourceFitDef &src : results.fit_src_info )

    // A peak whose expected counts depend on an age that can't be fit
    for( const ShieldingSourceFitCalc::SourceFitDef &src : results.fit_src_info )
    {
      // (a nuclide sharing the fitted age of another isn't at a fixed age)
      const SandiaDecay::Nuclide * const definer = ShieldingSourceFitCalc::age_definer( src );
      const auto definer_pos = std::find_if( begin(results.fit_src_info), end(results.fit_src_info),
                        [definer]( const ShieldingSourceFitCalc::SourceFitDef &other ){ return other.nuclide == definer; } );
      const bool age_is_fit = ((definer_pos != end(results.fit_src_info)) && definer_pos->fitAge);
      if( !src.nuclide || !PeakDef::ageFitNotAllowed( src.nuclide ) || age_is_fit )
        continue;

      string energies;
      for( const PeakDef &peak : chi2Fcn.peaks() )
      {
        const SandiaDecay::Transition * const trans = peak.nuclearTransition();
        if( !peak.useForShieldingSourceFit() || (peak.parentNuclide() != src.nuclide)
           || !trans || !trans->parent || (trans->parent == src.nuclide)
           || !AgeSensitivity::line_depends_on_age( src.nuclide, trans->parent ) )
          continue;
        energies += (energies.empty() ? "" : ", ") + SpecUtils::printCompact( peak.gammaParticleEnergy(), 5 ) + " keV";
      }

      if( !energies.empty() )
        results.warnings.push_back( "The " + src.nuclide->symbol + " peak(s) at " + energies
                    + " are from a daughter whose intensity depends on age, but the " + src.nuclide->symbol
                    + " age can't be fit from its spectrum; their expected counts assume the entered age of "
                    + PhysicalUnits::printToBestTimeUnits( src.age, 2 ) + ", so it should be the known age." );
    }//for( const SourceFitDef &src : results.fit_src_info )
  }

  // Cascade summing with a fixed-geometry DRF computed for a volumetric scene: the DRF only has the
  //  volume-AVERAGED FEP and total efficiencies, so the correction is c_net(<eps_fep>,<eps_tot>)
  //  instead of the per-position average the non-fixed path computes, which under-corrects summing
  //  for extended sources near the detector (by roughly the squared coefficient of variation of the
  //  efficiency over the source).
  {
    const shared_ptr<const DetectorPeakResponse> &drf = chi2Fcn.detector();
    if( chi2Fcn.cascadeCalc() && drf && drf->isFixedGeometry()
        && !drf->fixedGeometrySetupXml().empty() )
    {
      bool volumetric = false;
      try
      {
        MakeFixedGeomResponse::Setup setup;
        setup.fromXmlString( drf->fixedGeometrySetupXml() );
        for( const ShieldingSourceFitCalc::ShieldingInfo &info : setup.shieldings )
          volumetric = (volumetric || !info.m_traceSources.empty() || !info.m_nuclideFractions_.empty());
      }catch( std::exception & )
      {
      }

      if( volumetric )
        results.warnings.push_back( "The fixed-geometry detector response was computed for a"
          " volumetric source, so cascade-summing corrections used its volume-averaged efficiencies;"
          " for an extended source close to the detector this under-corrects summing." );
    }
  }

  // A Monte-Carlo characterization that does not cover how this fit uses the detector - a source
  //  beside it with no side & back coverage, cascade summing with no total efficiency, close in with
  //  far-field-only tables or no near-field total, a modelled geometry with no response at all.
  //  The Modify dialog offers the run that covers it.
  {
    const shared_ptr<const DetectorPeakResponse> &drf = chi2Fcn.detector();
    if( drf && drf->isValid() && !drf->isFixedGeometry() )
    {
      try
      {
        const CeeLoUtils::McAssessment mc = CeeLoUtils::assessMcForUse( *drf, chi2Fcn.detectorUseNeeds( params ) );
        if( mc.shortfall != CeeLoUtils::McShortfall::None )
          results.warnings.push_back( CeeLoUtils::mcShortfallDescription( mc.shortfall ) );
      }catch( std::exception & )
      {
        //a geometry the clearance functions do not model; nothing to say
      }
    }
  }

  // Stale detector-efficiency-uncertainty selection: the user asked to propagate or fit with the
  //  efficiency uncertainty, but the DRF/peaks provided no efficiency covariance, so the fit ran
  //  statistics-only.  A restored session, a batch exemplar, or a DRF swapped after the choice was
  //  made can all reach here with a non-None method and an empty band - surface it rather than
  //  silently ignoring it (the GUI's status line also says the detector reports none).
  if( (chi2Fcn.options().drf_uncert_method != ShieldingSourceFitCalc::DrfUncertaintyMethod::None)
      && chi2Fcn.peakEffFracCovariance().empty() )
  {
    results.warnings.push_back( "Detector-efficiency uncertainty was requested, but the detector"
      " response carries no efficiency-uncertainty information for these peaks; the fit used the"
      " counting (statistical) uncertainty only." );
  }

  // A source behind the plane of the crystal's back face sees the detector through what the
  //  response describes there - typically an approximation: an undescribed preamplifier or
  //  cold-finger mass can change the efficiency there several-fold (2 cm of steel behind an HPGe:
  //  30x at 122 keV, CeeLo MC 2026-11).
  try
  {
    if( chi2Fcn.reachesBehindCrystal( params ) )
      results.warnings.push_back( "The source reaches behind the detector's crystal, where the"
        " efficiency depends on the housing the detector response describes behind it (Modify"
        " Detector Response, Geom and MC tab).  That description is usually approximate, and"
        " material it leaves out - a preamplifier, cold finger, or photomultiplier - can change the"
        " efficiency there several-fold, most at low energies." );
  }catch( std::exception & )
  {
  }

  // Detector-efficiency validity flags: a MC/transfer-parameterized response reports when a
  //  query fell outside its validated regime (near-field below the validity floor, refuse-grade
  //  off-axis, collimator shadowing, energy clamping).  One message per flag kind, listing the
  //  affected peak energies - never silently extrapolate.
  {
    typedef DetectorPeakResponse::EffFlag EffFlag;
    map<EffFlag,string> energies_by_flag;
    for( const pair<double,EffFlag> &eflag : chi2Fcn.peakDrfEffFlags() )
    {
      if( eflag.second == EffFlag::Ok )
        continue;
      char buf[32] = { '\0' };
      snprintf( buf, sizeof(buf), "%.1f", eflag.first );
      string &list = energies_by_flag[eflag.second];
      list += (list.empty() ? "" : ", ") + string(buf);
    }

    for( const pair<const EffFlag,string> &flag_list : energies_by_flag )
    {
      switch( flag_list.first )
      {
        case EffFlag::Ok:
          break;

        case EffFlag::GroundingExtrapolated:
          results.warnings.push_back( "The peaks at " + flag_list.second + " keV are outside the"
            " energy range of the detector response's measured efficiency points; their"
            " efficiencies follow the response's modeled shape, with its correction to the"
            " measurements held at its value at the nearest measured energy." );
          break;

        case EffFlag::OutOfRangeClamped:
          // CeeLo raises this flag for an energy OR an angle outside its nodes.
          results.warnings.push_back( "The peaks at " + flag_list.second + " keV are outside the"
            " detector response's validated energy or angle range; their efficiencies were clamped"
            " to the range edge and may be inaccurate." );
          break;

        case EffFlag::NearFieldUnmodeled:
          results.warnings.push_back( "The source is closer than the detector response's validated"
            " minimum distance for the peaks at " + flag_list.second + " keV; their efficiencies"
            " are a geometry transfer with honestly inflated uncertainty.  A full MC"
            " characterization with near-field detail would be more accurate." );
          break;

        case EffFlag::Shadowed:
          results.warnings.push_back( "Collimator shadowing dominates the detector response for the"
            " peaks at " + flag_list.second + " keV; the transferred efficiency cannot represent"
            " scatter/leakage there, so results may be unreliable." );
          break;

        case EffFlag::NeedsMc:
          results.warnings.push_back( "The detector-efficiency queries for the peaks at "
            + flag_list.second + " keV are outside the regime the detector response can represent"
            " (e.g. far off-axis, or behind a crystal the response describes nothing behind); the"
            " fitted results should not be trusted - run a full MC characterization for this"
            " geometry (for a source behind the detector, describe the housing behind the crystal"
            " and keep side & back incidence on)." );
          break;
      }//switch( flag_list.first )
    }//for( each flag kind present )
  }

  // Flat-disk model used close-in: intrinsic efficiency times point-source solid angle loses
  //  percent-level accuracy once the source is within a few detector diameters.  (1/r-squared
  //  handles LARGE distances correctly, so only closeness is flagged.)  Keyed on the model the fit
  //  actually used, not on what the DRF carries: "Auto" transfers a geometry-only DRF through its
  //  geometry, while choosing Flat-disk by name uses the flat disk even for a DRF with a response.
  //  A response-based model is covered by the flag warnings above instead.
  {
    const shared_ptr<const DetectorPeakResponse> &drf = chi2Fcn.detector();
    if( drf && drf->isValid() && !drf->isFixedGeometry()
        && (chi2Fcn.resolvedVolumetricEffMethod() == ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk)
        && (drf->detectorDiameter() > 0.0)
        && (chi2Fcn.distance() < 3.0*drf->detectorDiameter()) )
    {
      // How to get a distance-aware model - not needed when Flat-disk was chosen by name, nor when
      //  the detector has one that failed to build (the detector-efficiency-model note says why).
      string advice;
      if( chi2Fcn.options().volumetric_eff_method != ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk )
      {
        if( drf->geometryDisabled() )
          advice = "  The detector's geometry is switched off (Flat Disk): switch the detector to"
                   " \"Geometry Modeled\" to use it (Detector Response tool, \"Modify...\", \"Geom & MC\""
                   " tab; \"No MC support\" gives an instant transfer).";
        else if( !drf->geometry() )
          advice = "  Consider entering the detector's dimensions for a distance-aware efficiency"
                   " (Detector Response tool, \"Modify...\", \"Geom & MC\" tab, \"Geometry Modeled\").";
      }//if( not flat-disk by name )

      results.warnings.push_back( "The source is close to the detector relative to the detector"
        " size, but the flat-disk detector-efficiency model assumes a far-field point response, so"
        " results may be biased." + advice );
    }
  }

  // Questionable fit: the average per-peak deviation shown on the fit chart is
  //  dev = sqrt(chi2 / N) over the plotted peaks (see `average_peak_deviation` and `dev` in
  //  ShieldingSourceFitPlot.js).  A good fit is around 1 sigma, so flag dev above 3.  Uses the same
  //  helper (and hence numerator/denominator) as the chart so the warning's number matches "<dev>".
  {
    const double dev = average_peak_deviation( results );
    if( dev > 3.0 )
    {
      char devbuf[32] = { '\0' };
      snprintf( devbuf, sizeof(devbuf), "%.2f", dev );  // match the chart's dev.toFixed(2)
      results.warnings.push_back( "The fit is questionable: the average peak deviation (dev) is "
        + string(devbuf) + " sigma, well above the roughly 1 sigma expected for a good fit - the"
        " model may not describe the data well." );
    }
  }//average peak deviation block
  
  // Random summing
  if( results.random_sum )
  {
    const ShieldingSourceFitCalc::RandomSumResults &rs = *results.random_sum;
    const ShieldingSourceFitCalc::RandomSumSpec &spec = results.options.random_sum;
    const double us = 1.0E-6 * PhysicalUnits::second;
    char buffer[512];

    for( const string &msg : rs.notes )
      results.warnings.push_back( msg );

    if( !rs.time_was_fit && !(rs.resolving_time > 0.0) )
    {
      results.warnings.push_back( "Random summing is corrected for, but no resolving time is known:"
        " mark sum peaks for the fit to fit it from, or enter one." );
    }else if( spec.fit_time && !rs.time_was_fit && rs.sum_peaks.empty() )
    {
      snprintf( buffer, sizeof(buffer), "There are no usable sum peaks to fit the random-summing"
               " resolving time with, so the entered %.3g us was used.", rs.resolving_time / us );
      results.warnings.push_back( buffer );
    }

    if( rs.time_was_fit && (rs.resolving_time >= 0.99*rs.resolving_time_upper) )
    {
      snprintf( buffer, sizeof(buffer), "The random-summing resolving time was fit to its upper limit"
               " (%.3g us); a peak marked as a sum peak may instead be a real line.",
               rs.resolving_time_upper / us );
      results.warnings.push_back( buffer );
    }

    if( rs.loss_fraction > 0.05 )
    {
      snprintf( buffer, sizeof(buffer), "Random summing is estimated to take %.1f%% of every peak's"
               " counts; corrections this large depend on how well the resolving time is known.",
               100.0*rs.loss_fraction );
      results.warnings.push_back( buffer );
    }

  }//if( results.random_sum )

  // Cascade summing left a fitted peak uncorrected.  The correction is found by the peak's energy
  //  among the lines CeeLo's decay cascades emit; a peak that a fitted nuclide feeds (by InterSpec's
  //  own line list) but whose line the cascades do not have - at that energy, or often enough to be a
  //  peak - gets a factor of exactly 1, which otherwise looks just like "no summing".  A nuclide giving
  //  under 1% of a peak's expected counts is not worth a caution.  Sum peaks are corrected separately.
  if( chi2Fcn.cascadeCalc() && chi2Fcn.options().correct_for_cascade_summing && results.peak_calc_details )
  {
    const GammaInteractionCalc::CascadeSummingCalc &calc = *chi2Fcn.cascadeCalc();
    const vector<ceelo::PeakWindow> &windows = calc.peakWindows();
    const std::function<double(double)> any_eff = []( double ){ return 0.01; };  //`found` does not depend on it
    map<const SandiaDecay::Nuclide *,vector<bool>> found_by_nuc;  //per window of `calc`
    vector<string> uncorrected;

    for( const GammaInteractionCalc::PeakDetail &detail : *results.peak_calc_details )
    {
      if( detail.isSumPeak || !(detail.expectedCounts > 0.0) )
        continue;

      map<const SandiaDecay::Nuclide *,double> nuc_counts;
      for( const GammaInteractionCalc::PeakDetailSrc &src : detail.m_sources )
      {
        if( src.nuclide )
          nuc_counts[src.nuclide] += src.modelContribToPeak;
      }

      for( const pair<const SandiaDecay::Nuclide * const,double> &nc : nuc_counts )
      {
        if( nc.second < 0.01*detail.expectedCounts )
          continue;

        map<const SandiaDecay::Nuclide *,vector<bool>>::iterator pos = found_by_nuc.find( nc.first );
        if( pos == end(found_by_nuc) )
        {
          vector<bool> found( windows.size(), false );
          try
          {
            const double age = chi2Fcn.age( nc.first, params );
            const vector<ceelo::AnalyticPeakResult> res = calc.evaluate<double>( nc.first, age, any_eff, any_eff );
            for( size_t i = 0; (i < res.size()) && (i < found.size()); ++i )
              found[i] = res[i].found;
          }catch( std::exception & )
          {
            //leave it all not-found: the fit would have thrown first
          }
          pos = found_by_nuc.emplace( nc.first, std::move(found) ).first;
        }//if( this nuclide not evaluated yet )

        bool corrected = false;
        for( size_t i = 0; !corrected && (i < windows.size()); ++i )
          corrected = (fabs( windows[i].energy_keV - detail.decayParticleEnergy ) < 0.01) && pos->second[i];

        if( !corrected )
          uncorrected.push_back( SpecUtils::printCompact( detail.decayParticleEnergy, 5 ) + " keV ("
                                 + nc.first->symbol + ")" );
      }//for( each nuclide feeding this peak )
    }//for( each peak )

    if( !uncorrected.empty() )
    {
      string list;
      for( size_t i = 0; i < uncorrected.size(); ++i )
        list += (i ? ", " : "") + uncorrected[i];
      results.warnings.push_back( "Cascade summing could not be computed for the peak"
        + string(uncorrected.size() > 1 ? "s at " : " at ") + list + ": the decay cascades used for"
        " summing have no such line, so the expected counts there are not corrected for summing." );
    }
  }//if( cascade summing correction )

  // The single-scatter correction of the cascade partner totals (CascadeScatterModel) failed, so the
  //  summing correction used the scatter table alone - a few percent off on the partner totals in
  //  stacks, boxes and cylinders, which is otherwise silent.
  {
    string why = chi2Fcn.cascadeScatterError();
    if( !why.empty() )
    {
      for( char &c : why )   //keep the message free of markup characters (see above)
        c = ((c == '<') || (c == '>') || (c == '&')) ? ' ' : c;
      results.warnings.push_back( "The shielding-scatter correction to cascade summing could not be"
        " computed (" + why + "), so cascade summing used the tabulated shielding-scatter estimate,"
        " which can be a few percent off for layered or non-spherical shielding." );
    }
  }

  // Cascade summing from decay data that could not be used as is.  A decay whose levels emit more than
  //  they are fed by more than the usual few percent (an intensity or conversion coefficient is off) has
  //  its level scheme kept, rescaled to balance, up to ceelo::cascade_adapter::CascadeOptions::max_branch_feed.
  //  Past that, or when the decay data can not be assembled into a consistent level scheme at all, CeeLo
  //  uses only the pairwise coincidences tabulated with the decay data, which do not say which gammas exclude
  //  each other.
  //  Either is less certain than usual - worth saying, per line, once a nuclide's summing reaches 1% on
  //  some peak.
  if( chi2Fcn.cascadeCalc() && chi2Fcn.options().correct_for_cascade_summing && results.peak_calc_details )
  {
    const GammaInteractionCalc::CascadeSummingCalc &calc = *chi2Fcn.cascadeCalc();
    const vector<ceelo::PeakWindow> &windows = calc.peakWindows();

    // Each nuclide's peaks (giving at least 1% of a peak's expected counts), and its largest correction
    map<const SandiaDecay::Nuclide *,pair<set<double>,double>> nuc_peaks;
    for( const GammaInteractionCalc::PeakDetail &detail : *results.peak_calc_details )
    {
      if( detail.isSumPeak || !(detail.expectedCounts > 0.0) )
        continue;

      map<const SandiaDecay::Nuclide *,double> nuc_counts;
      for( const GammaInteractionCalc::PeakDetailSrc &src : detail.m_sources )
      {
        if( src.nuclide )
          nuc_counts[src.nuclide] += src.modelContribToPeak;
      }

      for( const pair<const SandiaDecay::Nuclide * const,double> &nc : nuc_counts )
      {
        if( nc.second < 0.01*detail.expectedCounts )
          continue;
        pair<set<double>,double> &np = nuc_peaks[nc.first];
        np.first.insert( detail.decayParticleEnergy );
        np.second = std::max( np.second, fabs( 1.0 - detail.cascadeNetMult ) );
      }
    }//for( each peak )

    // "the peak at 1 keV", or "the peaks at 1, 2 keV"
    const auto peak_list = []( const vector<string> &energies ) -> string {
      string answer = (energies.size() == 1) ? "the peak at " : "the peaks at ";
      for( size_t i = 0; i < energies.size(); ++i )
        answer += (i ? ", " : "") + energies[i];
      return answer + " keV";
    };

    for( const pair<const SandiaDecay::Nuclide * const,pair<set<double>,double>> &np : nuc_peaks )
    {
      const SandiaDecay::Nuclide * const nuc = np.first;
      if( np.second.second < 0.01 )
        continue;

      shared_ptr<const vector<ceelo::DecayCascade>> cascades;
      try
      {
        cascades = calc.cascades( nuc, chi2Fcn.age( nuc, params ) );
      }catch( std::exception & )
      {
        //the fit would have thrown first
      }
      if( !cascades )
        continue;

      const set<double> &peak_energies = np.second.first;
      vector<string> pairwise, rescaled;
      double max_feed = 0.0;
      for( const ceelo::PeakWindow &window : windows )
      {
        const set<double>::const_iterator pos = peak_energies.lower_bound( window.energy_keV - 0.01 );
        if( (pos == end(peak_energies)) || (fabs( *pos - window.energy_keV ) >= 0.01) )
          continue;

        const string energy = SpecUtils::printCompact( window.energy_keV, 5 );
        const double feed = ceelo::cascade_line_rescaled_feed( *cascades, window.energy_keV, window.tolerance_keV );
        if( ceelo::cascade_line_pairwise_share( *cascades, window.energy_keV, window.tolerance_keV ) >= 0.01 )
        {
          pairwise.push_back( energy );
        }else if( feed > 0.0 )
        {
          rescaled.push_back( energy );
          max_feed = std::max( max_feed, feed );
        }
      }//for( each window )

      if( !rescaled.empty() )
      {
        char pct[32] = { '\0' };
        snprintf( pct, sizeof(pct), "%.1f", 100.0*(max_feed - 1.0) );
        results.warnings.push_back( "Cascade summing for " + nuc->symbol + " (" + peak_list( rescaled )
          + ") uses a decay level scheme whose levels emit " + string(pct) + "% more than they are fed,"
          " so an intensity or conversion coefficient in the decay data is off; the scheme was rescaled to"
          " balance, and the correction is less certain than usual." );
      }

      if( !pairwise.empty() )
        results.warnings.push_back( "Cascade summing for " + nuc->symbol + " (" + peak_list( pairwise )
          + ") could not use a decay level scheme, since its decay data could not be assembled into a"
          " consistent one, so it uses only the pairwise gamma coincidences listed with the decay data; these"
          " do not say which gammas exclude each other, so its summing-out, summing-in and sum peaks are less"
          " certain than usual, especially close to the detector." );
    }//for( each nuclide )
  }//if( cascade summing correction )

  // x-ray peaks: their tabulated intensities can be misleading, so caution the user.  Kept last so
  //  higher-priority warnings above are shown first.
  {
    size_t nxray = 0;
    for( const PeakDef &peak : results.foreground_peaks )
    {
      const SandiaDecay::RadParticle * const radpart = peak.decayParticle();
      if( radpart && (radpart->type == SandiaDecay::XrayParticle) )
        ++nxray;
    }//for( const PeakDef &peak : results.foreground_peaks )

    if( nxray > 0 )
    {
      const string count = (nxray == 1) ? string("A") : std::to_string( nxray );
      const string noun = (nxray == 1) ? "X-ray is" : "X-rays are";
      results.warnings.push_back( count + " " + noun + " being used; their intensities can"
        " sometimes be misleading, please use caution." );
    }
  }
}//void check_for_fit_warnings( ModelFitResults & )


/** Fills `results->fit_src_info` and `results->final_shieldings` from the parameter values and their
 uncertainties (`errors` may be all zeros, for no uncertainties).  Cheap - it does not evaluate the
 model - so also used for the best solution so far, while a fit is running.

 `results->initial_shieldings` must already be set.  The caller must hold results->m_mutex, if
 others can see `results`.
 */
static void fill_fit_values( const std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn,
                             const std::vector<double> &params,
                             const std::vector<double> &errors,
                             ShieldingSourceFitCalc::ModelFitResults * const results )
{
  assert( results );

  {// Begin set fit source info
    results->fit_src_info.clear();
      
    const vector<ShieldingSourceFitCalc::SourceFitDef> &initialSources = chi2Fcn->initialSourceDefinitions();
      
    // Finally we'll set activities and ages
    const size_t nnucs = chi2Fcn->numNuclides();
    results->fit_src_info.resize( nnucs );
      
    assert( initialSources.size() == nnucs );
    if( initialSources.size() != nnucs )
      throw runtime_error( "Somehow different number of initial source and nuclides." );
      
      
    //Go through and set the ages and activities fit for
    for( size_t nucn = 0; nucn < nnucs; ++nucn )
    {
      const SandiaDecay::Nuclide *nuc = chi2Fcn->nuclide( nucn );
        
      size_t initial_row = nnucs;
      for( size_t row = 0; (initial_row == nnucs) && (row < nnucs); ++row )
      {
        if( initialSources[row].nuclide == nuc )
          initial_row = row;
      }//for( size_t row = 0; row < nnucs; ++row )
        
      assert( initial_row != nnucs );
      if( initial_row == nnucs )
        throw runtime_error( "Unable to finish initial source for nuclide "
                            + (nuc ? nuc->symbol : string("null")) );
        
      const ShieldingSourceFitCalc::SourceFitDef &initialdef = initialSources[initial_row];
      ShieldingSourceFitCalc::SourceFitDef &row = results->fit_src_info[initial_row];
        
        
      const double age = chi2Fcn->age( nuc, params );
      const double total_activity = chi2Fcn->totalActivity( nuc, params );
        
      row.nuclide = nuc;
      row.fitAge = initialdef.fitAge;
      row.fitActivity = initialdef.fitActivity;
        
      row.age = age;
      row.activity = total_activity;
      row.ageDefiningNuc = initialdef.ageDefiningNuc;
      row.sourceType = initialdef.sourceType;
        
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
      row.truthActivity = initialdef.truthActivity;
      row.truthActivityTolerance = initialdef.truthActivityTolerance;
      row.truthAge = initialdef.truthAge;
      row.truthAgeTolerance = initialdef.truthAgeTolerance;
#endif
        
      row.activityUncertainty.reset();
      if( row.fitActivity || chi2Fcn->isTraceSource(nuc) || chi2Fcn->isSelfAttenSource(nuc) )
      {
        try
        {
          const double activityUncert = chi2Fcn->totalActivityUncertainty( nuc, params, errors );
          if( activityUncert > FLT_EPSILON )
          {
            assert( activityUncert > 0.0 );
            row.activityUncertainty = activityUncert;
          }
        }catch( std::exception & )
        {
          //We dont seem to get here - but JUC
          assert( 0 );
        }
      }
        
      row.ageUncertainty.reset();
      if( row.fitAge )
      {
        const double ageUncert = chi2Fcn->age( nuc, errors );
        if( ageUncert > FLT_EPSILON )
        {
          assert( ageUncert > 0.0 );
          row.ageUncertainty = ageUncert;
        }
      }else if( age_definer( initialdef ) == nuc )
      {
        assert( (max(row.age, initialdef.age) < 1.0E-6)
               || (fabs(row.age - initialdef.age) < 1.0E-5*max(row.age,initialdef.age)) );
      }

      // A fitted age the peaks can't distinguish from older ages (or that ran into the bound set
      //  from where they stop distinguishing ages) is only a lower limit.
      row.ageLowerLimit.reset();
      const GammaInteractionCalc::ShieldingSourceChi2Fcn::AgeFitInfo * const age_info
                                                        = chi2Fcn->ageFitInfo( age_definer(initialdef) );
      if( age_info && age_info->constraint )
      {
        const AgeSensitivity::AgeConstraint &constraint = *age_info->constraint;
        const bool at_data_bound = (age_info->max_age_from_data && (age >= 0.99*age_info->max_age));
        if( at_data_bound || constraint.is_lower_limit( age ) )
          row.ageLowerLimit = constraint.effective_max_age ? std::min( age, *constraint.effective_max_age ) : age;
      }//if( age is fit )
    }//for( int ison = 0; ison < niso; ++ison )
  }// End set fit source info
    
    
    
  results->final_shieldings.clear();
  assert( results->initial_shieldings.size() == chi2Fcn->numMaterials() );
  if( results->initial_shieldings.size() != chi2Fcn->numMaterials() )
    throw std::logic_error( "Pre/Post fit number of shieldings not equal" );
    
  for( size_t shielding_index = 0; shielding_index < chi2Fcn->numMaterials(); ++shielding_index )
  {
    const ShieldingSourceFitCalc::ShieldingInfo &initial_shield = results->initial_shieldings[shielding_index];
      
    ShieldingSourceFitCalc::FitShieldingInfo shield;
    shield.m_forFitting = true;
    shield.m_geometry = chi2Fcn->geometry();
    shield.m_isGenericMaterial = chi2Fcn->isGenericMaterial(shielding_index);
    assert( shield.m_isGenericMaterial == initial_shield.m_isGenericMaterial );
    shield.m_material = initial_shield.m_material;
    assert( shield.m_material == chi2Fcn->material(shielding_index) );
      
#if( INCLUDE_ANALYSIS_TEST_SUITE || PERFORM_DEVELOPER_CHECKS || BUILD_AS_UNIT_TEST_SUITE )
    shield.m_truthFitMassFractions = initial_shield.m_truthFitMassFractions;
      
    for( size_t i = 0; i < 3; ++i )
    {
      shield.m_truthDimensions[i] = initial_shield.m_truthDimensions[i];
      shield.m_truthDimensionsTolerances[i] = initial_shield.m_truthDimensionsTolerances[i];
    }
#endif
      
    for( size_t i = 0; i < 3; ++i )
    {
      shield.m_dimensions[i] = 0.0;
      shield.m_fitDimensions[i] = false;
    }
      
    const int shield_start_par = static_cast<int>(2*chi2Fcn->numNuclides() + 3*shielding_index);
      
      
    if( shield.m_isGenericMaterial )
    {
      // Note: `ShieldingInfo::m_dimensions[1]` holds the areal density in InterSpec internal
      //  units - this is the convention used by `ShieldingSelect::toShieldingInfo()`,
      //  `ShieldingInfo::serialize()`/`deSerialize()`, `ShieldingInfo::encodeStateToUrl()`, and
      //  `ShieldingSourceChi2Fcn::create()` (which seeds the fit parameter from it).  So do not
      //  convert to g/cm2 here, or consumers of `final_shieldings` are off by ~62415x.
      const double an = chi2Fcn->atomicNumber( shielding_index, params );
      const double ad = chi2Fcn->arealDensity( shielding_index, params );

      shield.m_dimensions[0] = an;
      shield.m_fitDimensions[0] = initial_shield.m_fitDimensions[0];
      if( shield.m_fitDimensions[0] )
        shield.m_dimensionUncerts[0] = chi2Fcn->atomicNumber( shielding_index, errors );

      shield.m_dimensions[1] = ad;
      shield.m_fitDimensions[1] = initial_shield.m_fitDimensions[1];
      if( shield.m_fitDimensions[1] )
        shield.m_dimensionUncerts[1] = chi2Fcn->arealDensity( shielding_index, errors );

    }else
    {
      const map<const SandiaDecay::Element *,vector<tuple<const SandiaDecay::Nuclide *,double,double,bool>>>
      selfAttenSrcInfo = chi2Fcn->selfAttenSrcInfo( shielding_index, params, errors );
        
      const vector<const SandiaDecay::Nuclide *> trace_nucs = chi2Fcn->traceNuclidesForMaterial( shielding_index );
      
      
      for( const auto &el_nucs : selfAttenSrcInfo )
      {
        const SandiaDecay::Element * const el = el_nucs.first;
        assert( el );
          
        double post_fit_frac = 0.0;
        for( const tuple<const SandiaDecay::Nuclide *,double,double,bool> &nuc_info : el_nucs.second )
        {
          const SandiaDecay::Nuclide * const nuc = get<0>(nuc_info);
          const double &mass_frac = get<1>(nuc_info);
          const double &mass_frac_uncert = get<2>(nuc_info);
          const bool fit_frac = get<3>(nuc_info);
            
          assert( fit_frac || (mass_frac_uncert <= 0.0) );
            
          shield.m_nuclideFractions_[el].emplace_back( nuc, mass_frac, fit_frac );
            
          if( fit_frac && (mass_frac_uncert > 0.0) )
            shield.m_nuclideFractionUncerts[el][nuc] = mass_frac_uncert;
            
          if( fit_frac )
            post_fit_frac += mass_frac;
        }//for( loop over nuclides )
          
        double pre_fit_frac = 0.0;
        assert( initial_shield.m_nuclideFractions_.count(el) );
          
        for( const auto &el_infos : initial_shield.m_nuclideFractions_ )
        {
          if( el_infos.first != el )
            continue;
            
          for( const tuple<const SandiaDecay::Nuclide *,double,bool> &nuc_info : el_infos.second )
          {
            if( get<2>(nuc_info) )
              pre_fit_frac += get<1>(nuc_info);
          }
        }//for( loop over initial shielding self-atten elements )
          
        const double frac_diff = fabs(pre_fit_frac - post_fit_frac);
        assert( (frac_diff < 1.0E-12) || (frac_diff < 1.0E-5*std::max(pre_fit_frac,post_fit_frac)) );
          
        if( (frac_diff > 1.0E-12) && ((frac_diff/std::max(pre_fit_frac,post_fit_frac)) > 1.0E-5) ) //limits chosen arbitrarily
          throw logic_error( "Mass fraction for self-atten src element " + el->symbol
                            + " should be " + to_string(pre_fit_frac) + " but calculation yielded "
                            + to_string(post_fit_frac) );
      }//for( const auto &el_nucs : selfAttenSrcInfo )
        
      for( const SandiaDecay::Nuclide * const nuc : trace_nucs )
      {
        ShieldingSourceFitCalc::TraceSourceInfo trace;
        trace.m_nuclide = nuc;
        trace.m_type = chi2Fcn->traceSourceActivityType( nuc );
        const int ind = static_cast<int>( chi2Fcn->nuclideIndex( nuc ) );
          
        bool foundTrace = false;
        for( size_t i = 0; !foundTrace && (i < initial_shield.m_traceSources.size()); ++i )
        {
          foundTrace = (initial_shield.m_traceSources[i].m_nuclide == nuc);
          if( foundTrace )
            trace.m_fitActivity = initial_shield.m_traceSources[i].m_fitActivity;
        }//
          
        trace.m_activity = chi2Fcn->activity( nuc, params );
          
        if( trace.m_type == GammaInteractionCalc::TraceActivityType::ExponentialDistribution )
          trace.m_relaxationDistance = chi2Fcn->relaxationLength( nuc );
          
        shield.m_traceSources.push_back( trace );
          
        if( trace.m_fitActivity )
          shield.m_traceSourceActivityUncerts[nuc] = chi2Fcn->activityUncertainty( nuc, params, errors );
      }//for( const SandiaDecay::Nuclide * const nuc : trace_nucs )
        
      switch( shield.m_geometry )
      {
        case GammaInteractionCalc::GeometryType::Spherical:
          shield.m_dimensions[0] = chi2Fcn->sphericalThickness( shielding_index, params );
          //assert( shield.m_fitDimensions[0] == initial_shield.m_fitDimensions[0] );
          shield.m_fitDimensions[0] = initial_shield.m_fitDimensions[0];
            
          if( shield.m_fitDimensions[0] )
            shield.m_dimensionUncerts[0] = chi2Fcn->sphericalThickness( shielding_index, errors );
          break;
            
        case GammaInteractionCalc::GeometryType::CylinderEndOn:
        case GammaInteractionCalc::GeometryType::CylinderSideOn:
          shield.m_dimensions[0] = chi2Fcn->cylindricalRadiusThickness( shielding_index, params );
          shield.m_dimensions[1] = chi2Fcn->cylindricalLengthThickness( shielding_index, params );
          //assert( shield.m_fitDimensions[0] == initial_shield.m_fitDimensions[0] );
          //assert( shield.m_fitDimensions[1] == initial_shield.m_fitDimensions[1] );
          shield.m_fitDimensions[0] = initial_shield.m_fitDimensions[0];
          shield.m_fitDimensions[1] = initial_shield.m_fitDimensions[1];
            
          if( shield.m_fitDimensions[0] )
            shield.m_dimensionUncerts[0] = chi2Fcn->cylindricalRadiusThickness( shielding_index, errors );
          if( shield.m_fitDimensions[1] )
            shield.m_dimensionUncerts[1] = chi2Fcn->cylindricalLengthThickness( shielding_index, errors );
          break;
            
        case GammaInteractionCalc::GeometryType::Rectangular:
          shield.m_dimensions[0] = chi2Fcn->rectangularWidthThickness( shielding_index, params );
          shield.m_dimensions[1] = chi2Fcn->rectangularHeightThickness( shielding_index, params );
          shield.m_dimensions[2] = chi2Fcn->rectangularDepthThickness( shielding_index, params );
          //assert( shield.m_fitDimensions[0] == initial_shield.m_fitDimensions[0] );
          //assert( shield.m_fitDimensions[1] == initial_shield.m_fitDimensions[1] );
          //assert( shield.m_fitDimensions[2] == initial_shield.m_fitDimensions[2] );
          shield.m_fitDimensions[0] = initial_shield.m_fitDimensions[0];
          shield.m_fitDimensions[1] = initial_shield.m_fitDimensions[1];
          shield.m_fitDimensions[2] = initial_shield.m_fitDimensions[2];
            
          if( shield.m_fitDimensions[0] )
            shield.m_dimensionUncerts[0] = chi2Fcn->rectangularWidthThickness( shielding_index, errors );
          if( shield.m_fitDimensions[1] )
            shield.m_dimensionUncerts[1] = chi2Fcn->rectangularHeightThickness( shielding_index, errors );
          if( shield.m_fitDimensions[2] )
            shield.m_dimensionUncerts[2] = chi2Fcn->rectangularDepthThickness( shielding_index, errors );
          break;
            
        case GammaInteractionCalc::GeometryType::NumGeometryType:
          assert( 0 );
          break;
      }//switch( shield.m_geometry )
    }//if( shield.m_isGenericMaterial ) / else
      
    results->final_shieldings.push_back( shield );
  }//for( int i = 0; i < nshieldings; ++i )
}//void fill_fit_values(...)


/** Fills the source/shielding interpretation of the fit results (fit_src_info,
 final_shieldings, and the calculation-detail logs) from the final parameter
 values and their uncertainties.

 The caller must hold results->m_mutex.
 */
static void fill_fit_results( std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                              const std::vector<double> &params,
                              const std::vector<double> &errors,
                              std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results )
{
  // Complaints from the supplemental-peak-info pass; merged into `results->warnings` at the end
  //  of this function, after the curated fit warnings.  See the note at that call.
  vector<string> supplemental_warnings;

  fill_fit_values( chi2Fcn, params, errors, results.get() );

  {// Begin logging detailed info, we'll later use to template reports
    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mixcache;

    // Which volumetric-efficiency method the integration actually used, and why - so a request the
    //  DRF could not honor (e.g. near-field asked for, but no CeeLo response) shows up in reports.
    results->volumetric_eff_method = chi2Fcn->resolvedVolumetricEffMethod();
    results->volumetric_eff_note = chi2Fcn->volumetricEffResolveNote();
    results->point_eff_model = chi2Fcn->pointSourceEffModel();

    // Which efficiency uncertainty was used: an assumed part is in it exactly when the covariance
    //  used is more than its geometry-model part (it is that part when dropped, or when zero).
    vector<double> model_cov;
    const vector<double> used_cov = chi2Fcn->peakEffFracCovariance( &model_cov );
    if( (chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::None) || used_cov.empty() )
      results->drf_uncert_used = DrfUncertUsed::None;
    else if( chi2Fcn->detector()->statesOwnEfficiencyUncert() )
      results->drf_uncert_used = DrfUncertUsed::Stated;
    else if( used_cov == model_cov )
      results->drf_uncert_used = DrfUncertUsed::GeometryModelOnly;
    else
      results->drf_uncert_used = DrfUncertUsed::IncludesAssumed;

    // A near-field method the user asked for by name but did not get is an error, not a footnote:
    //  the answer is quietly less accurate than requested, which is exactly what should not pass
    //  unremarked.  (`Auto` fallbacks stay in the note above.)
    if( !chi2Fcn->volumetricEffResolveError().empty() )
      results->errormsgs.push_back( chi2Fcn->volumetricEffResolveError() );

    // Report the GLS whitening matrix the (correlated) fit used, so a consumer that wants the exact
    //  correlated chi2 decomposition can have it.  It is deliberately NOT used for the displayed
    //  per-peak pulls: a whitened residual mixes peaks in Cholesky order, so it is not a property of
    //  any one peak - the chart and ShieldSourcePullTrend show the marginal pull instead
    //  (see `expected_observed_chis`).
    if( chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::Likelihood )
    {
      vector<double> obs, obs_uncert;
      assemble_included_observed( *chi2Fcn, obs, obs_uncert );
      const vector<double> eff_cov = chi2Fcn->peakEffFracCovariance();

      // Scale the correlated efficiency term by the EXPECTED (model) counts at the fitted solution,
      //  matching what the converged fit actually used (see #compute_efficiency_whitening / PPP).
      //  Fall back to the observed counts only if the model cannot be evaluated here.
      vector<double> cov_counts;
      try
      {
        cov_counts = chi2Fcn->expected_peak_counts_imp<double>( params, mixcache );
      }catch( std::exception & )
      {
        cov_counts.clear();
      }
      if( cov_counts.size() != obs.size() )
        cov_counts = obs;

      results->efficiency_whitening = compute_efficiency_whitening( cov_counts, obs_uncert, eff_cov, 1.0e-10 );
    }//if( drf_uncert_method == Likelihood )

    auto peak_calc_details = make_unique<vector<GammaInteractionCalc::PeakDetail>>();
    const auto peak_comparisons = chi2Fcn->energy_chi_contributions( params, errors, mixcache,
                                                                    peak_calc_details.get() );

    results->peak_calc_details = std::move(peak_calc_details);
    results->peak_comparisons.reset( new vector<GammaInteractionCalc::PeakResultPlotInfo>(peak_comparisons) );

    // What the random-summing correction found.
    results->random_sum.reset();
    if( chi2Fcn->randomSumEnabled() )
    {
      using GammaInteractionCalc::PeakDetail;
      ShieldingSourceFitCalc::RandomSumResults rs;
      const size_t tau_index = chi2Fcn->randomSumParIndex();
      const double us = 1.0E-6 * PhysicalUnits::second;

      rs.resolving_time = chi2Fcn->randomSumTime( params );
      rs.time_was_fit = chi2Fcn->randomSumTimeIsFit();
      rs.resolving_time_uncert = (rs.time_was_fit && (tau_index < errors.size())) ? (errors[tau_index] * us) : 0.0;
      rs.resolving_time_upper = chi2Fcn->randomSumTimeUpper();
      rs.total_rate = chi2Fcn->randomSumTotalRate();
      // loss = 1 - exp(-2x), x = tau*n from tau*R (SumPeakUtils::pileup_tau_true_rate), whose
      //  derivative is dx/dtau = R exp(x)/(1-x)
      const double tau_n = SumPeakUtils::pileup_tau_true_rate( rs.resolving_time * rs.total_rate );
      const double loss_mult = std::exp( -2.0 * tau_n );
      rs.loss_fraction = 1.0 - loss_mult;
      rs.loss_fraction_uncert = 2.0 * loss_mult * rs.total_rate * std::exp( tau_n ) / (1.0 - tau_n)
                                * rs.resolving_time_uncert;
      rs.notes = chi2Fcn->randomSumNotes();

      const vector<PeakDef> &fit_peaks = chi2Fcn->peaks();
      const vector<double> &ks = chi2Fcn->randomSumK();
      const vector<PeakDetail> &details = *results->peak_calc_details;
      for( size_t i = 0; (i < fit_peaks.size()) && (i < details.size()) && (i < ks.size()); ++i )
      {
        const PeakDef &peak = fit_peaks[i];
        const PeakDetail &detail = details[i];
        if( !peak.isSumPeak() )
          continue;

        ShieldingSourceFitCalc::RandomSumResults::SumPeak sp;
        sp.mean = peak.mean();
        sp.energies[0] = detail.sumEnergies[0];
        sp.energies[1] = detail.sumEnergies[1];
        sp.label = peak.sourceName();
        sp.observed_counts = detail.observedCounts;
        sp.observed_uncert = detail.observedUncert;
        sp.expected_counts = detail.expectedCounts;
        sp.random_counts = detail.randomSumInCounts;
        sp.cascade_counts = detail.sumCascadeCounts;
        sp.line_counts = detail.sumLineCounts;
        sp.num_sigma_off = detail.numSigmaOff;
        if( ks[i] > 0.0 )
          sp.implied_resolving_time = SumPeakUtils::pileup_tau_from_first_order(
                       std::max( 0.0, sp.observed_counts - sp.cascade_counts - sp.line_counts ) / ks[i],
                       rs.total_rate );
        rs.sum_peaks.push_back( sp );
      }//for( loop over fit peaks )

      // Point out the sum peaks that disagree with the model (with several sum peaks setting the
      //  resolving time: with the others), and those that are mostly cascade summing, so set the
      //  resolving time only as well as that is modelled.
      for( const ShieldingSourceFitCalc::RandomSumResults::SumPeak &sp : rs.sum_peaks )
      {
        const double cascade_frac = (sp.expected_counts > 0.0) ? (sp.cascade_counts / sp.expected_counts) : 0.0;
        char desc[128], cascade_txt[160] = { '\0' }, buffer[640];
        snprintf( desc, sizeof(desc), "The sum peak at %.2f keV (%.2f + %.2f keV)",
                  sp.mean, sp.energies[0], sp.energies[1] );
        if( cascade_frac >= 0.1 )
          snprintf( cascade_txt, sizeof(cascade_txt), "; %.0f%% of it is modelled as cascade summing, so an"
                    " error there would also do this", 100.0*cascade_frac );

        if( fabs(sp.num_sigma_off) > 3.0 )
        {
          if( rs.time_was_fit && (rs.sum_peaks.size() > 1) && (sp.implied_resolving_time >= 0.0) )
            snprintf( buffer, sizeof(buffer), "%s is %.1f sigma from the model: on its own it would give a"
                      " resolving time of %.3g us, against the %.3g us fit to all %i sum peaks%s.  It may have"
                      " other contributions, or not be a sum peak.", desc, sp.num_sigma_off,
                      sp.implied_resolving_time / us, rs.resolving_time / us,
                      static_cast<int>(rs.sum_peaks.size()), cascade_txt );
          else
            snprintf( buffer, sizeof(buffer), "%s is %.1f sigma from the model%s.  It may have other"
                      " contributions, or not be a sum peak.", desc, sp.num_sigma_off, cascade_txt );
          rs.notes.push_back( buffer );
        }else if( rs.time_was_fit && (cascade_frac >= 0.5) )
        {
          snprintf( buffer, sizeof(buffer), "%s is %.0f%% cascade summing, as modelled, so the resolving"
                    " time it gives is only as good as the cascade-summing model.", desc, 100.0*cascade_frac );
          rs.notes.push_back( buffer );
        }
      }//for( loop over sum peaks )

      results->random_sum = rs;
    }//if( chi2Fcn->randomSumEnabled() )


    // Diagnose the per-peak pull trend vs energy (never let a diagnostic fail the fit).
    //  Uses the *fitted* shieldings and sources - the conclusions ("too much/little shielding",
    //  "wrong effective atomic number") are about the model that was arrived at, not the guess it
    //  started from.
    try
    {
      const vector<ShieldingSourceFitCalc::ShieldingInfo> shield_bases(
                      results->final_shieldings.begin(), results->final_shieldings.end() );
      ShieldSourcePullTrend::FitConfigSummary trend_config =
        ShieldSourcePullTrend::summarize_fit_config( shield_bases, results->fit_src_info );
      ShieldSourcePullTrend::set_summing_info( trend_config, chi2Fcn->distance(),
                                               chi2Fcn->options().correct_for_cascade_summing,
                                               chi2Fcn->detector(), results->fit_src_info );
      // Sum peaks are not lines of the sources, so say nothing about the shielding's energy trend.
      vector<GammaInteractionCalc::PeakResultPlotInfo> trend_comparisons;
      vector<GammaInteractionCalc::PeakDetail> trend_details;
      for( const GammaInteractionCalc::PeakResultPlotInfo &pc : *results->peak_comparisons )
      {
        if( !pc.isSumPeak )
          trend_comparisons.push_back( pc );
      }
      for( const GammaInteractionCalc::PeakDetail &pd : *results->peak_calc_details )
      {
        if( !pd.isSumPeak )
          trend_details.push_back( pd );
      }

      results->pull_trend = make_shared<const ShieldSourcePullTrend::TrendResult>(
        ShieldSourcePullTrend::fit_pull_trend( trend_comparisons, trend_details,
                                               shield_bases, trend_config ) );
    }catch( std::exception & )
    {
      results->pull_trend = nullptr;
    }

    try
    {
      auto shielding_details = make_unique<vector<GammaInteractionCalc::ShieldingDetails>>();
      chi2Fcn->log_shield_info( params, errors, results->fit_src_info, *shielding_details );
        
      // Now fill in a little info we need the results for
      assert( results->initial_shieldings.size() == shielding_details->size() );
      for( size_t i = 0; i < results->initial_shieldings.size(); ++i )
      {
        const ShieldingSourceFitCalc::ShieldingInfo &initial_shield = results->initial_shieldings[i];
        if( i >= shielding_details->size() )
          continue; //wont happen, but jic
        if( i >= results->final_shieldings.size() )
          continue; //wont happen, but jic
          
        const ShieldingSourceFitCalc::FitShieldingInfo &final_shield = results->final_shieldings[i];
          
        GammaInteractionCalc::ShieldingDetails &calc_detail = shielding_details->at( i );
        for( size_t j = 0; j < 3; ++j )
        {
          calc_detail.m_fit_dimension[j] = initial_shield.m_fitDimensions[j];
          if( calc_detail.m_fit_dimension[j] )
            calc_detail.m_dimension_uncert[j] = final_shield.m_dimensionUncerts[j];
        }//
      }//for( size_t i = 0; i < results->initial_shieldings.size(); ++i )
        
        
      results->shield_calc_details = std::move(shielding_details);
    }catch( std::exception &e )
    {
      results->errormsgs.push_back( e.what() );
    }
      
    try
    {
      auto shielding_details = make_unique<vector<GammaInteractionCalc::SourceDetails>>();
      chi2Fcn->log_source_info( params, errors, results->fit_src_info, *shielding_details );

      // The statistics-only parts of each activity uncertainty, for the reports breakdown
      const vector<double> &stat_errors = results->paramErrorsStatOnly;
      const vector<double> &stat_errors_fixed = results->paramErrorsStatFixedOthers;
      for( GammaInteractionCalc::SourceDetails &src : *shielding_details )
      {
        // Note: self-attenuating sources have `activityIsFit` false, even when their mass fraction
        //  or dimensions are fit, so we go off of there being an uncertainty instead.
        if( !src.nuclide || (src.activityUncertainty <= 0.0) || (stat_errors.size() != params.size()) )
          continue;

        try
        {
          src.activityUncertStatOnly = chi2Fcn->totalActivityUncertainty( src.nuclide, params, stat_errors );

          // With all other parameters fixed, a point or trace sources activity uncertainty comes
          //  from just its activity parameter.  A self-attenuating sources activity is a function
          //  of its mass fraction and shielding dimensions, so there is no single parameter.
          if( !src.isSelfAttenSource && (stat_errors_fixed.size() == params.size()) )
          {
            const size_t act_index = chi2Fcn->activityParameterIndex( src.nuclide );
            vector<double> own_errors( params.size(), 0.0 );
            own_errors[act_index] = stat_errors_fixed[act_index];
            src.activityUncertStatFixedOthers
                           = chi2Fcn->totalActivityUncertainty( src.nuclide, params, own_errors );
          }
        }catch( std::exception &e )
        {
          src.activityUncertStatOnly = src.activityUncertStatFixedOthers = -1.0;
          results->errormsgs.push_back( "Error computing activity uncertainty breakdown for "
                                        + src.nuclide->symbol + ": " + e.what() );
        }
      }//for( GammaInteractionCalc::SourceDetails &src : *shielding_details )

      results->source_calc_details = std::move(shielding_details);
    }catch( std::exception &e )
    {
      results->errormsgs.push_back( e.what() );
    }
      
    if( chi2Fcn->options().compute_effective_shielding )
    {
      try
      {
        GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache eff_mixcache;
        results->effective_shielding = make_unique<vector<GammaInteractionCalc::EffectiveShieldingInfo>>(
                                chi2Fcn->computeEffectiveShielding( params, eff_mixcache, &results->warnings ) );
      }catch( std::exception &e )
      {
        results->errormsgs.push_back( "Failed to compute effective shielding: " + string(e.what()) );
      }
    }//if( options().compute_effective_shielding )

    // Per-peak detection limit checks, and the activities implied by peaks that were fit but not
    //  used in the model.  Both the GUI and batch analyses get this from here.  A failure must
    //  not lose the fit, so it is caught separately.
    //  Its complaints are collected separately and appended *after* the curated fit warnings
    //  below, so that "your fit may be unreliable" always leads the warning list the GUI pill,
    //  the results sheet and the reports show - rather than a supplemental-info diagnostic.
    try
    {
      results->supplemental_peak_info = compute_supplemental_peak_info( *chi2Fcn, *results,
                                                                       supplemental_warnings );
    }catch( std::exception &e )
    {
      supplemental_warnings.push_back( "Failed to compute supplemental peak information: "
                                       + string(e.what()) );
    }//try / catch

#if( SHIELD_SOURCE_FIT_SHOW_UNUSED_SRC_PEAKS )
    // For the chi/mult chart; a failure only loses the not-used points.
    try
    {
      compute_unused_peak_comparisons( *chi2Fcn, params, errors, *results );
    }catch( std::exception &e )
    {
      cerr << "fill_fit_results: failed to evaluate peaks not used in the fit: " << e.what() << endl;
    }//try / catch
#endif

    // Check if background subtraction is enabled, but no peaks actually background subtracted
    assert( results->peak_calc_details );
    if( results->peak_calc_details && chi2Fcn->options().background_peak_subtract )
    {
      size_t num_back_sub_peaks = 0;
      for( const GammaInteractionCalc::PeakDetail &p : *results->peak_calc_details )
        num_back_sub_peaks += (p.backgroundCounts > 0.0f);

      // Only Gaussian background peaks are subtracted (see GammaInteractionCalc::scale_background_peaks), so say which
      //  others there are at the peaks that were fit
      string not_subtracted;
      const vector<PeakDef> &fit_peaks = chi2Fcn->peaks();
      const shared_ptr<const deque<shared_ptr<const PeakDef>>> back_peaks = chi2Fcn->createInput().background_peaks;
      for( size_t i = 0; back_peaks && (i < back_peaks->size()); ++i )
      {
        const PeakDef &back_peak = *(*back_peaks)[i];
        if( !back_peak.gausPeak()
           && std::any_of( begin(fit_peaks), end(fit_peaks), [&back_peak]( const PeakDef &peak ) -> bool {
                return (GammaInteractionCalc::overlapping_background( peak, {back_peak} ).counts > 0.0);
              } ) )
          not_subtracted += (not_subtracted.empty() ? "" : ", ") + SpecUtils::printCompact( back_peak.mean(), 5 ) + " keV";
      }//for( loop over background peaks )

      if( !not_subtracted.empty() )
        results->errormsgs.push_back( "Not subtracted, because only Gaussian peaks can be: the data-defined background"
                                     " peak(s) at " + not_subtracted + "." );
      else if( num_back_sub_peaks == 0 )
        results->errormsgs.push_back( "Background peak subtraction requested, but no background"
                                     " peak overlapped a foreground peak.");
    }//if( background peak subtraction selected )
  }// end logging detailed info, we'll later use to template reports

  // Surface non-fatal warnings (poor average deviation, x-ray peaks, ...) on the results so the
  //  GUI, phone fit bar, and reports can all show them.  Only reached on the Final/success path.
  check_for_fit_warnings( *results, *chi2Fcn, params );

  // ... then the supplemental-info diagnostics collected above, which are about a secondary
  //  computation rather than about the trustworthiness of the fit itself.
  results->warnings.insert( end(results->warnings),
                            begin(supplemental_warnings), end(supplemental_warnings) );

  // Activities at the optional back-decay reference time; does not throw, and does not affect the fit.
  results->back_decay.reset();
  if( results->options.back_decay.enabled )
    results->back_decay = ShieldingSourceFitCalc::compute_back_decay( results->fit_src_info,
                                     results->options.back_decay, results->foreground_start_time,
                                     results->options.multiple_nucs_contribute_to_peaks );
}//fill_fit_results(...)


namespace
{
  /** Rebuilds a `SupplementalPeakInfo::description` from its parts, keeping the caveats last. */
  void update_supplemental_description( ShieldingSourceFitCalc::SupplementalPeakInfo &info )
  {
    info.description = info.result_summary;

    if( !info.caveats.empty() )
      info.description += string(info.description.empty() ? "" : "  ") + info.caveats;
  }//void update_supplemental_description( SupplementalPeakInfo & )


  /** Appends a caveat, with the usual two-space separation. */
  void add_supplemental_caveat( ShieldingSourceFitCalc::SupplementalPeakInfo &info,
                                const string &caveat )
  {
    info.caveats += string(info.caveats.empty() ? "" : "  ") + caveat;
  }//void add_supplemental_caveat( SupplementalPeakInfo &, const string & )


  /** The model evaluated against a fit's peaks plus some it did not use; see `evaluate_with_added_peaks`. */
  struct AddedPeaksEval
  {
    enum class Status { Ok, LayoutMismatch, CountMismatch };
    Status status = Status::Ok;

    /** The peaks evaluated - the original (un-flagged) peaks, in `createInput()` order - whether the
     fit itself used each, and the models details for each; parallel vectors.
     */
    vector<shared_ptr<const PeakDef>> peaks;
    vector<bool> used_by_fit;
    vector<GammaInteractionCalc::PeakDetail> details;

    /** The chart comparisons; one per entry of `peaks` that has a model entry (normally all). */
    vector<GammaInteractionCalc::PeakResultPlotInfo> comparisons;
  };//struct AddedPeaksEval


  /** Evaluates the model, held at `params`, against the peaks `chi2Fcn` used plus `peaks_to_add` -
   entries of `chi2Fcn.createInput().foreground_peaks` whose nuclide is already one of its sources -
   by building a second function object from `chi2Fcn.createInput()` with those peaks flagged.

   Returns with a non-Ok status (and nothing evaluated, or results not usable) if the parameter
   layout or number of results is not as expected; throws if creating or evaluating the model fails.
   */
  AddedPeaksEval evaluate_with_added_peaks( const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                                            const set<shared_ptr<const PeakDef>> &peaks_to_add,
                                            const vector<double> &params,
                                            vector<double> errors )
  {
    AddedPeaksEval answer;

    const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input = chi2Fcn.createInput();
    const vector<bool> &fit_used = chi2Fcn.inputPeakUsed();

    // Build the augmented peak list: same order, with the added peaks flagged so that `create(...)`
    //  keeps them.  Everything else is passed through untouched.
    GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput aug_input = input;
    aug_input.supplemental_options.compute = false;  //dont recurse

    // Same scene, only more peaks - so re-window the fit's cascade calculator rather than paying to
    //  re-enumerate every cascade and rebuild the shield-scatter table.  (Sharing the pointer would
    //  be wrong: `evaluate()` returns one result per stored window, so the peaks we are adding here
    //  would get no correction at all.)
    aug_input.reuse_cascade_calc = chi2Fcn.cascadeCalc();
    aug_input.foreground_peaks.clear();

    for( const shared_ptr<const PeakDef> &peak : input.foreground_peaks )
    {
      if( peaks_to_add.count(peak) )
      {
        auto flagged = make_shared<PeakDef>( *peak );
        flagged->useForShieldingSourceFit( true );
        aug_input.foreground_peaks.push_back( flagged );

        // A synthetic (not fitted) peak stays synthetic, so it is not taken as a constituent of the
        //  random sums - which would change the used peaks' sum-in counts from the fit's.  (This
        //  model is only evaluated, never fit, so a synthetic peak may be flagged.)
        if( std::find( begin(aug_input.synthetic_peaks), end(aug_input.synthetic_peaks), peak )
            != end(aug_input.synthetic_peaks) )
          aug_input.synthetic_peaks.push_back( flagged );
      }else
      {
        aug_input.foreground_peaks.push_back( peak );
      }
    }//for( const shared_ptr<const PeakDef> &peak : input.foreground_peaks )

    const pair<shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn>,
               ShieldingSourceFitCalc::FitParameters> fcn_pars
            = GammaInteractionCalc::ShieldingSourceChi2Fcn::create( aug_input );

    const shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &aug_fcn = fcn_pars.first;

    // Adding peaks whose nuclides are already fitted leaves the nuclide set - and therefore the
    //  parameter layout - unchanged.  If that ever stopped being true, every parameter would
    //  silently shift, and the results would be garbage; so check before evaluating.
    const size_t num_aug_pars = fcn_pars.second.parameters().size();
    const bool layout_matches = (aug_fcn->numNuclides() == chi2Fcn.numNuclides())
                                && (num_aug_pars == params.size());
    assert( layout_matches );

    if( !layout_matches )
    {
      answer.status = AddedPeaksEval::Status::LayoutMismatch;
      return answer;
    }

    // `energy_chi_contributions` requires the uncertainties to be the same length as the values,
    //  but a fit that didnt converge clears them.
    if( errors.size() != params.size() )
      errors.resize( params.size(), 0.0 );

    // Integrate the volumetric sources on the fit's own line quadrature, not the shipped default:
    //  the polished line count and any non-default line-sample replica live on the fcn, not in
    //  ShieldSourceInput, so create() started aug_fcn on the default set.  Reusing the fit's sets
    //  keeps the used peaks' predictions matching the fit, leaving any difference due only to
    //  genuine re-clustering.
    if( chi2Fcn.hasVolumetricLineSets() )
      aug_fcn->adoptVolumetricLineSets( chi2Fcn );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mixcache;
    answer.comparisons = aug_fcn->energy_chi_contributions( params, errors, mixcache, &answer.details );

    // `details` is in the order of the peaks `create(...)` kept, which is the order they appear in
    //  `aug_input.foreground_peaks`, filtered on the fit flag.
    const vector<bool> &aug_used = aug_fcn->inputPeakUsed();
    for( size_t i = 0; i < aug_input.foreground_peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &p = aug_input.foreground_peaks[i];
      if( p && (i < aug_used.size()) && aug_used[i] )
      {
        answer.peaks.push_back( input.foreground_peaks[i] );  //the original, un-flagged peak
        answer.used_by_fit.push_back( (i < fit_used.size()) && fit_used[i] );
      }
    }

    assert( answer.peaks.size() == answer.details.size() );
    if( answer.peaks.size() != answer.details.size() )
      answer.status = AddedPeaksEval::Status::CountMismatch;

    return answer;
  }//AddedPeaksEval evaluate_with_added_peaks(...)
}//namespace


vector<SupplementalPeakInfo> compute_supplemental_peak_info(
                            const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                            const ModelFitResults &results,
                            vector<string> &warnings )
{
  vector<SupplementalPeakInfo> answer;

  const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input
                                                                = chi2Fcn.createInput();
  const GammaInteractionCalc::ShieldingSourceChi2Fcn::SupplementalInfoOptions &supp_options
                                                                = input.supplemental_options;

  if( !supp_options.compute
     || (results.successful != ModelFitResults::FitStatus::Final)
     || input.foreground_peaks.empty() )
  {
    return answer;
  }

  const vector<double> &params = results.paramValues;

  // The nuclides the fit actually has parameters for; a peak whose nuclide is not one of these
  //  cannot be added to the evaluation without shifting the whole parameter layout.
  set<const SandiaDecay::Nuclide *> fit_nuclides;
  for( size_t i = 0; i < chi2Fcn.numNuclides(); ++i )
  {
    const SandiaDecay::Nuclide * const nuc = chi2Fcn.nuclide( i );
    if( nuc )
      fit_nuclides.insert( nuc );
  }

  const set<shared_ptr<const PeakDef>> synthetic_peaks( begin(input.synthetic_peaks),
                                                        end(input.synthetic_peaks) );

  // The nuclides that are volumetric (self-attenuating or trace) sources; their attenuation and
  //  efficiency are averaged over the source, so scaling a single peak is only approximate.
  set<const SandiaDecay::Nuclide *> volumetric_nuclides;
  if( results.source_calc_details )
  {
    for( const GammaInteractionCalc::SourceDetails &src : *results.source_calc_details )
    {
      if( src.nuclide && (src.isSelfAttenSource || src.isTraceSource) )
        volumetric_nuclides.insert( src.nuclide );
    }
  }//if( results.source_calc_details )

  DetectionLimitCalc::PeakCurrieCheckOptions check_opts;
  check_opts.confidence_level = supp_options.confidence_level;
  check_opts.num_side_channels = supp_options.num_side_channels;
  check_opts.roi_num_fwhm = supp_options.roi_num_fwhm;

  // One entry per peak given to `create(...)`, in that order.  The peaks that will be added to the
  //  evaluation are collected as we go.
  vector<size_t> to_evaluate;  //indexes into `answer`

  const vector<bool> &fit_used = chi2Fcn.inputPeakUsed();
  assert( fit_used.size() == input.foreground_peaks.size() );

  for( size_t peak_index = 0; peak_index < input.foreground_peaks.size(); ++peak_index )
  {
    const shared_ptr<const PeakDef> &peak = input.foreground_peaks[peak_index];
    SupplementalPeakInfo info;
    info.peak = peak;

    if( !peak )
    {
      assert( 0 );
      info.not_evaluated_reason = "invalid peak";
      answer.push_back( info );
      continue;
    }

    // `create(...)` decides which peaks are used - a sum peak only when correcting for random summing.
    info.used_for_fit = (peak_index < fit_used.size()) ? fit_used[peak_index] : peak->useForShieldingSourceFit();
    info.synthetic = (synthetic_peaks.count(peak) > 0);

    // The detection-limit check is meaningful for every peak: for a peak that was fit it says
    //  whether the signal is actually above the level at which it can be claimed.
    info.currie = DetectionLimitCalc::currie_check_for_peak( *peak, input.foreground, check_opts,
                                                            !info.synthetic );

    const SandiaDecay::Nuclide * const nuc = peak->parentNuclide();
    if( !nuc )
      info.not_evaluated_reason = "the peak has no nuclide assigned";
    else if( !fit_nuclides.count(nuc) )
      info.not_evaluated_reason = nuc->symbol + " was not one of the fitted sources";
    else if( !peak->hasSourceGammaAssigned() )
      info.not_evaluated_reason = "the peak has no specific gamma assigned";
    else
      to_evaluate.push_back( answer.size() );

    info.nuclide_expected_counts = 0.0;
    answer.push_back( info );
  }//for( const shared_ptr<const PeakDef> &peak : input.foreground_peaks )

  if( to_evaluate.empty() )
  {
    for( SupplementalPeakInfo &info : answer )
      update_supplemental_description( info );
    return answer;
  }

  set<shared_ptr<const PeakDef>> added_peaks;
  for( const size_t index : to_evaluate )
  {
    if( !answer[index].used_for_fit )
      added_peaks.insert( answer[index].peak );
  }

  AddedPeaksEval aug_eval;
  try
  {
    aug_eval = evaluate_with_added_peaks( chi2Fcn, added_peaks, params, results.paramErrors );
  }catch( std::exception &e )
  {
    warnings.push_back( "Failed to evaluate the fitted model for the peaks not used in the fit: "
                        + string(e.what()) );
    for( SupplementalPeakInfo &info : answer )
    {
      if( info.not_evaluated_reason.empty() )
        info.not_evaluated_reason = "the model evaluation failed";
      update_supplemental_description( info );
    }
    return answer;
  }//try / catch

  if( aug_eval.status == AddedPeaksEval::Status::LayoutMismatch )
  {
    warnings.push_back( "The peaks not used in the fit could not be evaluated: adding them"
                        " changed the fit parameter layout." );
    for( SupplementalPeakInfo &info : answer )
    {
      if( info.not_evaluated_reason.empty() )
        info.not_evaluated_reason = "the fit parameter layout could not be reproduced";
      update_supplemental_description( info );
    }
    return answer;
  }//if( layout changed )

  if( aug_eval.status == AddedPeaksEval::Status::CountMismatch )
  {
    warnings.push_back( "The peaks not used in the fit could not be evaluated: the model returned"
                        " an unexpected number of results." );
    for( SupplementalPeakInfo &info : answer )
    {
      if( info.not_evaluated_reason.empty() )
        info.not_evaluated_reason = "the model returned an unexpected number of results";
      update_supplemental_description( info );
    }
    return answer;
  }//if( unexpected number of results )

  const vector<shared_ptr<const PeakDef>> &evaluated_peaks = aug_eval.peaks;
  const vector<bool> &evaluated_used = aug_eval.used_by_fit;   //parallel to `evaluated_peaks`
  const vector<GammaInteractionCalc::PeakDetail> &details = aug_eval.details;

  // Adding peaks changes which peaks the models gamma lines get clustered to, and a line can in
  //  principle be pulled away from a peak the fit used.  If that happened the numbers below are not
  //  the nominal answer any more, so check the used peaks still get what the fit gave them.
  double worst_used_peak_diff = 0.0;
  if( results.peak_calc_details )
  {
    size_t fit_index = 0;
    for( size_t i = 0; i < evaluated_peaks.size(); ++i )
    {
      const shared_ptr<const PeakDef> &p = evaluated_peaks[i];
      if( !p || !evaluated_used[i] )
        continue;

      if( fit_index >= results.peak_calc_details->size() )
        break;

      const double fit_expected = (*results.peak_calc_details)[fit_index].expectedCounts;
      const double aug_expected = details[i].expectedCounts;
      fit_index += 1;

      if( fit_expected > 0.0 )
        worst_used_peak_diff = std::max( worst_used_peak_diff,
                                         fabs(aug_expected - fit_expected) / fit_expected );
    }//for( size_t i = 0; i < evaluated_peaks.size(); ++i )
  }//if( results.peak_calc_details )

  // A tenth of a percent is far above the numerical noise of re-running the same calculation, and
  //  far below any real re-clustering, which moves a whole gamma line.
  const bool clustering_changed = (worst_used_peak_diff > 1.0E-3);
  assert( !clustering_changed );
  if( clustering_changed )
  {
    char buffer[256] = { '\0' };
    snprintf( buffer, sizeof(buffer),
             "Including the peaks not used in the fit changed the model prediction for the peaks"
             " that were used, by up to %.2g%%; the implied activities below are approximate.",
             100.0*worst_used_peak_diff );
    warnings.push_back( buffer );
  }//if( clustering_changed )

  const bool use_curie = supp_options.use_curie;

  for( size_t i = 0; i < evaluated_peaks.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = evaluated_peaks[i];
    const GammaInteractionCalc::PeakDetail &detail = details[i];

    // Find this peaks entry
    SupplementalPeakInfo *info = nullptr;
    for( SupplementalPeakInfo &candidate : answer )
    {
      if( candidate.peak == peak )
      {
        info = &candidate;
        break;
      }
    }

    assert( info );
    if( !info )
      continue;

    // A sum peak has no nuclide to imply an activity of; its comparison is in the random-sum results.
    if( peak->isSumPeak() )
    {
      update_supplemental_description( *info );
      continue;
    }

    const SandiaDecay::Nuclide * const nuc = peak->parentNuclide();
    assert( nuc );

    // Split the model prediction between this peaks nuclide and any other fitted source that also
    //  contributes to it; this is the interference correction.
    double nuclide_counts = 0.0;
    for( const GammaInteractionCalc::PeakDetailSrc &src : detail.m_sources )
    {
      if( src.nuclide == nuc )
        nuclide_counts += src.modelContribToPeak;
    }

    info->model_evaluated = true;
    info->expected_counts = detail.expectedCounts;
    info->nuclide_expected_counts = nuclide_counts;
    info->other_srcs_expected_counts = detail.expectedCounts - nuclide_counts;
    info->shared_with_other_sources = (info->other_srcs_expected_counts > 1.0E-6*detail.expectedCounts);
    info->det_efficiency = detail.detEff;
    info->shield_transmission = detail.m_totalShieldAttenFactor;
    info->air_transmission = detail.m_airAttenFactor;
    info->ratio_to_fit = detail.observedOverExpected;
    info->ratio_to_fit_uncert = detail.observedOverExpectedUncert;
    info->num_sigma_off = detail.numSigmaOff;
    info->is_volumetric_source = (volumetric_nuclides.count(nuc) > 0);

    // The fitted activity of this peaks nuclide.
    for( const SourceFitDef &src : results.fit_src_info )
    {
      if( src.nuclide == nuc )
      {
        info->fit_activity = src.activity;
        info->fit_activity_uncert = src.activityUncertainty ? *src.activityUncertainty : 0.0;
        break;
      }
    }

    if( nuclide_counts <= 0.0 )
    {
      info->not_evaluated_reason = "the model attributes no " + nuc->symbol + " counts to this peak";
      info->model_evaluated = false;
      update_supplemental_description( *info );
      continue;
    }

    if( info->fit_activity > 0.0 )
      info->counts_per_bq = nuclide_counts / info->fit_activity;

    if( info->is_volumetric_source )
      add_supplemental_caveat( *info, "Note: " + nuc->symbol + " is a volumetric (self-attenuating"
                              " or trace) source, so the attenuation and efficiency are averaged"
                              " over the source rather than a single line of sight." );

    if( clustering_changed )
      add_supplemental_caveat( *info, "Note: including this peak changed the model prediction for"
                              " the peaks that were used in the fit, so this comparison is"
                              " approximate." );

    // Only a peak that was actually observed, and that the fit did not use, has an activity to
    //  imply.  A synthetic peak has no real area, and a used peak already contributed its answer.
    if( info->used_for_fit || info->synthetic )
    {
      update_supplemental_description( *info );
      continue;
    }

    if( peak->sourceGammaType() != PeakDef::SourceGammaType::NormalGamma )
      add_supplemental_caveat( *info, "Note: this peak is assigned to a single- or double-escape"
                              " peak, x-ray, or annihilation gamma; the comparison is less"
                              " reliable for these." );

    if( info->shared_with_other_sources )
    {
      char buffer[256] = { '\0' };
      snprintf( buffer, sizeof(buffer),
               "Note: other fitted sources contribute %.0f%% of the counts expected in this peak;"
               " their contribution has been removed before scaling.",
               100.0*info->other_srcs_expected_counts/detail.expectedCounts );
      add_supplemental_caveat( *info, buffer );
    }//if( info->shared_with_other_sources )

    // Everything else is held at the nominal fitted answer, so the activity this peak implies is
    //  just the activity that would make the models prediction match what was observed.
    const double nuclide_observed = detail.observedCounts - info->other_srcs_expected_counts;

    info->implied_activity = info->fit_activity * nuclide_observed / nuclide_counts;
    info->implied_activity_uncert = info->fit_activity * detail.observedUncert / nuclide_counts;
    info->has_implied_activity = (info->fit_activity > 0.0);

    if( !info->has_implied_activity )
    {
      info->not_evaluated_reason = "the fitted activity of " + nuc->symbol + " is zero";
      update_supplemental_description( *info );
      continue;
    }

    const string act_str = string( (info->implied_activity < 0.0) ? "-" : "" )
                 + PhysicalUnits::printToBestActivityUnits( fabs(info->implied_activity), 3, use_curie );
    const string uncert_str = PhysicalUnits::printToBestActivityUnits( info->implied_activity_uncert,
                                                                       2, use_curie );

    // Not `ratio_to_fit`, which is of all the counts in the peak, including those of the other sources
    const double implied_over_fit = info->implied_activity / info->fit_activity;

    char short_buffer[64] = { '\0' };
    snprintf( short_buffer, sizeof(short_buffer), "%.2fx fitted", implied_over_fit );
    info->short_description = short_buffer;

    char summary_buffer[512] = { '\0' };
    snprintf( summary_buffer, sizeof(summary_buffer),
             "This peak alone implies a %s activity of %s +- %s, which is %.2f times the fitted"
             " activity (%.1f sigma).",
             nuc->symbol.c_str(), act_str.c_str(), uncert_str.c_str(),
             implied_over_fit, info->num_sigma_off );
    info->result_summary = summary_buffer;

    update_supplemental_description( *info );
  }//for( size_t i = 0; i < evaluated_peaks.size(); ++i )

  for( SupplementalPeakInfo &info : answer )
  {
    if( info.description.empty() )
      update_supplemental_description( info );
  }

  return answer;
}//vector<SupplementalPeakInfo> compute_supplemental_peak_info(...)


void compute_unused_peak_comparisons( const GammaInteractionCalc::ShieldingSourceChi2Fcn &chi2Fcn,
                                      const vector<double> &params,
                                      const vector<double> &errors,
                                      ModelFitResults &results )
{
  const GammaInteractionCalc::ShieldingSourceChi2Fcn::ShieldSourceInput &input = chi2Fcn.createInput();
  const vector<bool> &fit_used = chi2Fcn.inputPeakUsed();
  assert( fit_used.size() == input.foreground_peaks.size() );

  set<const SandiaDecay::Nuclide *> fit_nuclides;
  for( size_t i = 0; i < chi2Fcn.numNuclides(); ++i )
    fit_nuclides.insert( chi2Fcn.nuclide( i ) );

  // The not-used peaks `compute_supplemental_peak_info` evaluates, less sum and synthetic peaks,
  //  which are not an observed line of a source.
  set<shared_ptr<const PeakDef>> to_add;
  for( size_t i = 0; i < input.foreground_peaks.size(); ++i )
  {
    const shared_ptr<const PeakDef> &peak = input.foreground_peaks[i];
    const bool used = (i < fit_used.size()) && fit_used[i];
    if( !peak || used || peak->isSumPeak() || !peak->hasSourceGammaAssigned()
       || !fit_nuclides.count( peak->parentNuclide() ) )
      continue;

    if( std::find( begin(input.synthetic_peaks), end(input.synthetic_peaks), peak )
        != end(input.synthetic_peaks) )
      continue;

    to_add.insert( peak );
  }//for( loop over input peaks )

  auto comparisons = make_unique<vector<GammaInteractionCalc::PeakResultPlotInfo>>();
  auto details = make_unique<vector<GammaInteractionCalc::PeakDetail>>();

  if( !to_add.empty() )
  {
    const AddedPeaksEval aug_eval = evaluate_with_added_peaks( chi2Fcn, to_add, params, errors );

    if( aug_eval.status != AddedPeaksEval::Status::Ok )
      throw runtime_error( "Could not evaluate the model for the peaks not used in the fit." );

    // The comparisons skip peaks without a model entry, so they only pair up with the details
    //  (by index) when there are none of those.
    if( aug_eval.comparisons.size() != aug_eval.details.size() )
      throw runtime_error( "Unexpected number of model comparisons for the peaks not used in the fit." );

    for( size_t i = 0; i < aug_eval.peaks.size(); ++i )
    {
      if( aug_eval.used_by_fit[i] )
        continue;

      assert( to_add.count( aug_eval.peaks[i] ) );
      comparisons->push_back( aug_eval.comparisons[i] );
      details->push_back( aug_eval.details[i] );
    }//for( size_t i = 0; i < aug_eval.peaks.size(); ++i )
  }//if( !to_add.empty() )

  results.unused_peak_comparisons = std::move( comparisons );
  results.unused_peak_calc_details = std::move( details );
}//void compute_unused_peak_comparisons(...)




namespace
{
  /** True if a fit-parameter name is a physical shielding dimension
   (thickness/radius/half-length/width/height/depth), i.e. ends in
   `_thickness`/`_dr`/`_dz`/`_dx`/`_dy`.  These are the parameters whose far/degenerate
   starts trap the optimizer, and the ones the recovery multi-start perturbs.
   */
  bool is_dimension_param_name( const std::string &name )
  {
    const auto ends_with = []( const std::string &s, const std::string &suf ){
      return (s.size() >= suf.size()) && (s.compare( s.size()-suf.size(), suf.size(), suf ) == 0);
    };
    return ends_with(name,"_thickness") || ends_with(name,"_dr")
             || ends_with(name,"_dz") || ends_with(name,"_dx") || ends_with(name,"_dy");
  }//is_dimension_param_name(...)




  /** The Minuit2-style transform between the bounded "external" parameters the physics
   uses, and the unbounded "internal" parameters the optimizer sees.

   Ceres' projected trust region has a known failure mode for this problem: a parameter
   that rides into its bound far from the optimum gets pinned there (the projected steps
   go to ~zero norm, and parameter-tolerance "convergence" is declared at a terrible
   chi2).  Minuit2 does not suffer this because it optimizes unbounded internal
   parameters, with x = c + s*sin(u) for two-sided limits - so we do the same; the
   transform is smooth, so automatic differentiation just chains through it.

   Note: the alternative used by RelActCalcAuto - keeping plain Ceres bounds but
   loosening them slightly (1e-5 of the range) past the physical limits - was evaluated
   here too (20260612).  With exact bounds, the u_np_1kg analyst case reliably pins its
   mass-fraction parameters at a bound far from the optimum (chi2 ~1e12 vs the true
   ~159); the loosening does rescue it (the slightly-unphysical region past the bound
   restores a usable gradient), but took 55 residual evaluations vs 24 for this
   transform on that problem, and can return slightly-unphysical values (e.g., mass
   fraction 1+1e-5) that would need clamping on readout.  So the transform is used.
   TODO.md has a note to evaluate this transform approach for RelActCalcAuto.
   */
  struct BoundTransform
  {
    // NOTE: from_par() currently only produces Unbounded (plain Ceres bounds) or TwoSided
    //  (sin-transform) - every fit parameter is added with both limits or neither.  The
    //  LowerOnly/UpperOnly arms are retained for a future one-sided-limit parameter.
    enum class Type : int { Unbounded, TwoSided, LowerOnly, UpperOnly };

    Type type = Type::Unbounded;
    double lo = 0.0, up = 0.0;

    /** When type==Unbounded but the parameter has limits, the limits are
     enforced directly by Ceres bound constraints instead of a transform.
     */
    bool use_plain_bounds = false;

    static BoundTransform from_par( const ShieldingSourceFitCalc::FitParameter &p )
    {
      BoundTransform tf;

      if( !p.has_lower && !p.has_upper )
        return tf;

      tf.lo = p.lower;
      tf.up = p.upper;

      // The random-summing resolving time is often near zero; the sin-transform's zero derivative
      //  at the limit would trap it there.
      if( p.name == "RandomSumTime" )
      {
        tf.use_plain_bounds = true;
        return tf;
      }

      // Only "compact" parameters - whose full range is within a couple orders of
      //  magnitude of their step size (mass fractions in [0,1], atomic number in
      //  [1,98], areal density in [0,400 g/cm2]) - get the sin() transform; those are
      //  the ones the projected trust region pins at a bound far from the optimum.
      //  Parameters with sanity-check limits spanning many orders of magnitude
      //  (thicknesses up to 1 km, ages up to centuries) sit so close to their lower
      //  limit, relative to the range, that the transform is horribly conditioned
      //  there - they keep direct coordinates with plain Ceres bounds.
      const double range = (p.has_lower && p.has_upper) ? (tf.up - tf.lo) : -1.0;
      const bool compact = (range > 0.0) && (p.step > 0.0) && (range <= 100.0*p.step);

      // Physical dimension parameters (thickness/radius/half-length/width/height/depth) can legitimately
      //  start at their lower limit (e.g. a 0-thickness shell) and span a wide range; the sin-transform's
      //  zero derivative at the limits would trap them there.  Keep them on plain Ceres bounds even when a
      //  tight (e.g. distance-capped) upper bound makes their range look "compact" - only the truly
      //  compact non-dimension parameters (mass fraction, atomic number, areal density) get the transform.
      const bool is_dimension = is_dimension_param_name( p.name );

      if( compact && !is_dimension )
        tf.type = Type::TwoSided;
      else
        tf.use_plain_bounds = true;

      return tf;
    }//from_par(...)

    /** External (physical, bounded) value from internal (unbounded) value. */
    template<typename T>
    T to_external( const T &u ) const
    {
      using namespace std;
      using namespace ceres;

      switch( type )
      {
        case Type::Unbounded: return u;
        case Type::TwoSided:  return 0.5*(lo + up) + 0.5*(up - lo)*sin(u);
        case Type::LowerOnly: return lo - 1.0 + sqrt(u*u + 1.0);
        case Type::UpperOnly: return up + 1.0 - sqrt(u*u + 1.0);
      }
      assert( 0 );
      return u;
    }//to_external(...)

    /** Internal value whose to_external() is (approximately) x; for two-sided limits,
     a starting value exactly at a limit is pulled slightly inside, since the
     transform has zero derivative exactly at the limits.
     */
    double to_internal( const double x ) const
    {
      switch( type )
      {
        case Type::Unbounded:
          return x;

        case Type::TwoSided:
        {
          // Pull a value exactly at (or beyond) a limit just inside it, since the
          //  transform derivative is zero exactly at the limits.
          const double ratio = (2.0*x - lo - up) / (up - lo);
          const double max_ratio = 1.0 - 1.0E-10;
          return std::asin( std::max( -max_ratio, std::min( max_ratio, ratio ) ) );
        }

        case Type::LowerOnly:
        {
          const double shifted = std::max( x - lo + 1.0, 1.0 + 1.0E-7 );
          return std::sqrt( shifted*shifted - 1.0 );
        }

        case Type::UpperOnly:
        {
          const double shifted = std::max( up - x + 1.0, 1.0 + 1.0E-7 );
          return std::sqrt( shifted*shifted - 1.0 );
        }
      }
      assert( 0 );
      return x;
    }//to_internal(...)

    /** dx/du - for propagating internal-parameter uncertainties to external ones. */
    double derivative( const double u ) const
    {
      switch( type )
      {
        case Type::Unbounded: return 1.0;
        case Type::TwoSided:  return 0.5*(up - lo)*std::cos(u);
        case Type::LowerOnly: return u / std::sqrt(u*u + 1.0);
        case Type::UpperOnly: return -u / std::sqrt(u*u + 1.0);
      }
      assert( 0 );
      return 1.0;
    }//derivative(...)
  };//struct BoundTransform


  /** The Ceres cost functor for the activity/shielding fit: residual_i =
   (observed_i - expected_i)/uncert_i for each peak included in the fit, with the
   expected counts computed by the templated
   #GammaInteractionCalc::ShieldingSourceChi2Fcn::expected_peak_counts_imp - so with
   T = ceres::Jet<>, the Jacobian is computed by automatic differentiation (including
   through the volumetric-source integration).

   Only the *varying* parameters are exposed to Ceres (constant/fixed ones are baked
   in from their initial values), so no autodiff lanes are wasted on constants.
   */
  struct ShieldSrcCeresCostFcn
  {
    /** How many parameters get their derivatives computed in a single pass; typical
     fits vary ~3-20 parameters, so one or two passes covers everything.
     */
    static const int sm_auto_diff_stride = 16;

    std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> m_fcn;

    /** Full parameter vector (constants included), as `FitParameters` lays them out. */
    std::vector<double> m_initial_params;

    /** Index into the full parameter vector, for each parameter Ceres is varying. */
    std::vector<size_t> m_variable_indices;

    /** The internal<->external transform for each varied parameter. */
    std::vector<BoundTransform> m_transforms;

    /** Background-subtracted observed counts (and uncert) for each peak included in
     the fit - same peak set and ordering as expected_peak_counts_imp returns.
     */
    std::vector<double> m_observed;
    std::vector<double> m_observed_uncert;

    /** Optional residual-whitening matrix W = L^{-1} (row-major N x N, lower
     triangular), where L L^T = Sigma is the Cholesky of the TOTAL per-peak
     covariance (statistical + correlated detector-efficiency).  When set, the
     residual vector is W . (observed - expected) instead of the per-peak
     (observed - expected)/uncert; this is the generalized-least-squares chi2
     that propagates the (correlated) efficiency uncertainty into both the
     fit and - via the Jacobian of these residuals - the reported parameter
     covariance.  Empty => the plain diagonal residual (statistical only).
     */
    std::vector<double> m_whiten;

    /** Cache of decay mixtures; Ceres evaluates a single residual block serially, so
     no synchronization is needed (each AN-scan solve has its own functor).
     */
    mutable GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache m_mix_cache;

    template<typename T>
    bool operator()( T const *const *parameters, T *residuals ) const
    {
      using GammaInteractionCalc::ShieldingSourceChi2Fcn;

      if( m_fcn->currentCancelStatus() != ShieldingSourceChi2Fcn::CalcStatus::NotCanceled )
        return false;

      try
      {
        std::vector<T> full( m_initial_params.size() );
        for( size_t i = 0; i < m_initial_params.size(); ++i )
          full[i] = T( m_initial_params[i] );
        for( size_t i = 0; i < m_variable_indices.size(); ++i )
          full[m_variable_indices[i]] = m_transforms[i].to_external( parameters[0][i] );

        const std::vector<T> expected = m_fcn->expected_peak_counts_imp( full, m_mix_cache );

        assert( expected.size() == m_observed.size() );
        if( expected.size() != m_observed.size() )
          return false;

        const size_t n = expected.size();
        if( m_whiten.empty() )
        {
          // Statistical-only: independent per-peak residuals (historical).
          for( size_t i = 0; i < n; ++i )
            residuals[i] = (m_observed[i] - expected[i]) / m_observed_uncert[i];
        }else
        {
          // Correlated GLS: residual = L^{-1} . (observed - expected).  W is
          //  lower-triangular, so row i needs only columns j <= i.
          for( size_t i = 0; i < n; ++i )
          {
            T r( 0.0 );
            const double * const wrow = &m_whiten[i*n];
            for( size_t j = 0; j <= i; ++j )
              r += wrow[j] * (m_observed[j] - expected[j]);
            residuals[i] = r;
          }
        }//if( statistical only ) / else

        // Report progress (and track best-so-far parameters) on the value-only passes
        if constexpr ( std::is_same_v<T,double> )
        {
          double chi2 = 0.0;
          for( size_t i = 0; i < expected.size(); ++i )
            chi2 += residuals[i]*residuals[i];

          m_fcn->reportCompletedEval( chi2, full );
        }

        return true;
      }catch( std::exception &e )
      {
        if( getenv("INTERSPEC_DEBUG_CERES_FIT") )
          std::cerr << "ShieldSrcCeresCostFcn eval failed: " << e.what() << std::endl;
        return false;
      }
    }//operator()(...)
  };//struct ShieldSrcCeresCostFcn


  /** Aborts the Ceres minimization between iterations if the fit was cancelled or
   timed out (the cost function also polls, for faster response).
   */
  class CheckCancelCallback : public ceres::IterationCallback
  {
  public:
    const GammaInteractionCalc::ShieldingSourceChi2Fcn * const m_fcn;

    explicit CheckCancelCallback( const GammaInteractionCalc::ShieldingSourceChi2Fcn *fcn )
      : m_fcn( fcn )
    {
    }

    virtual ceres::CallbackReturnType operator()( const ceres::IterationSummary & ) override
    {
      typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus CalcStatus;
      return (m_fcn->currentCancelStatus() == CalcStatus::NotCanceled)
              ? ceres::SOLVER_CONTINUE : ceres::SOLVER_ABORT;
    }
  };//class CheckCancelCallback


  /** Sets up `problem` to vary the `var_indices` entries of `start_full`, with `u` (resized here,
   and which must outlive `problem`) as its single, internal-coordinate, parameter block.

   @param whiten If not empty, the GLS residual-whitening matrix - see
          #ShieldSrcCeresCostFcn::m_whiten; empty gives statistics-only residuals.
   @param[out] transforms The internal<->external transform of each varied parameter.
   */
  void setup_ceres_problem( const std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn,
                            const std::vector<ShieldingSourceFitCalc::FitParameter> &par_defs,
                            const std::vector<double> &start_full,
                            const std::vector<size_t> &var_indices,
                            const std::vector<double> &observed,
                            const std::vector<double> &observed_uncert,
                            std::vector<double> whiten,
                            ceres::Problem &problem,
                            std::vector<double> &u,
                            std::vector<BoundTransform> &transforms )
  {
    const size_t num_vars = var_indices.size();
    assert( num_vars > 0 );

    auto functor = std::make_unique<ShieldSrcCeresCostFcn>();
    functor->m_fcn = chi2Fcn;
    functor->m_initial_params = start_full;
    functor->m_variable_indices = var_indices;
    functor->m_observed = observed;
    functor->m_observed_uncert = observed_uncert;
    functor->m_whiten = std::move( whiten );

    // The optimizer works on unbounded internal parameters (Minuit2-style transforms);
    //  the functor maps them to the bounded physical values - see #BoundTransform.
    transforms.resize( num_vars );
    for( size_t i = 0; i < num_vars; ++i )
      transforms[i] = BoundTransform::from_par( par_defs[var_indices[i]] );

    functor->m_transforms = transforms;

    auto cost_function = std::make_unique<ceres::DynamicAutoDiffCostFunction<ShieldSrcCeresCostFcn,
                            ShieldSrcCeresCostFcn::sm_auto_diff_stride>>( functor.release() );
    cost_function->AddParameterBlock( static_cast<int>(num_vars) );
    cost_function->SetNumResiduals( static_cast<int>(observed.size()) );

    u.resize( num_vars );
    for( size_t i = 0; i < num_vars; ++i )
      u[i] = transforms[i].to_internal( start_full[var_indices[i]] );

    problem.AddResidualBlock( cost_function.release(), nullptr, u.data() );  //Problem takes ownership

    // Parameters that didnt get a transform keep their limits as direct bound constraints
    for( size_t i = 0; i < num_vars; ++i )
    {
      if( !transforms[i].use_plain_bounds )
        continue;

      const ShieldingSourceFitCalc::FitParameter &p = par_defs[var_indices[i]];
      if( p.has_lower )
        problem.SetParameterLowerBound( u.data(), static_cast<int>(i), p.lower );
      if( p.has_upper )
        problem.SetParameterUpperBound( u.data(), static_cast<int>(i), p.upper );
    }//for( loop over varied parameters )
  }//void setup_ceres_problem(...)


  /** Computes the 1-sigma uncertainties of the varied (external, physical) parameters at the
   current value of `u`, the single parameter block of `problem` - see #setup_ceres_problem.

   @param solution_ok If false, no computation is attempted, and the uncertainties are zero.
   @param[out] var_errors The uncertainties, from the Ceres covariance; zeros if it fails.
   @param[out] var_errors_fixed_others If non-null, each parameters uncertainty with all other
               varied parameters held fixed - i.e., 1/sqrt((J^T J)_ii); zeros on failure.
   @param[out] cov_errmsg If non-null and the covariance fails, a user-displayable note.
   @returns if the uncertainties were computed.
   */
  bool compute_param_errors( ceres::Problem &problem,
                             const std::vector<double> &u,
                             const std::vector<BoundTransform> &transforms,
                             const bool solution_ok,
                             std::vector<double> &var_errors,
                             std::vector<double> *var_errors_fixed_others,
                             std::string *cov_errmsg )
  {
    const size_t num_vars = u.size();
    assert( transforms.size() == num_vars );

    var_errors.assign( num_vars, 0.0 );
    if( var_errors_fixed_others )
      var_errors_fixed_others->assign( num_vars, 0.0 );

    try
    {
      ceres::Covariance::Options cov_opts;
      cov_opts.algorithm_type = ceres::DENSE_SVD;
      cov_opts.null_space_rank = -1;

      ceres::Covariance covariance( cov_opts );
      std::vector<std::pair<const double *, const double *>> cov_blocks;
      cov_blocks.emplace_back( u.data(), u.data() );

      // ceres::Covariance (DENSE_SVD) evaluates the Jacobian at `u` and runs Eigen's SVD, which
      //  null-derefs - a segfault, NOT catchable by the try below - on a non-finite Jacobian.  That
      //  happens when the fit failed its initial residual/Jacobian evaluation: `u` is then left at a
      //  point where the forward model is NaN/Inf (a far or degenerate starting point can cause it).
      //  So only attempt covariance for a usable solution whose residuals are finite; otherwise leave
      //  the uncertainties at the zero already assigned, exactly as on any other covariance failure.
      double cov_eval_cost = 0.0;
      std::vector<double> cov_eval_resids;
      bool solution_usable = solution_ok
            && problem.Evaluate( ceres::Problem::EvaluateOptions(), &cov_eval_cost,
                                 &cov_eval_resids, nullptr, nullptr )
            && std::isfinite( cov_eval_cost );
      for( size_t i = 0; solution_usable && (i < cov_eval_resids.size()); ++i )
        solution_usable = std::isfinite( cov_eval_resids[i] );

      if( !solution_usable || !covariance.Compute(cov_blocks, &problem) )
      {
        if( cov_errmsg )
          *cov_errmsg = "Failed to compute parameter uncertainties (a parameter may be"
                        " at a limit, or the problem nearly degenerate).";
        return false;
      }

      std::vector<double> cov_mat( num_vars*num_vars, 0.0 );
      covariance.GetCovarianceBlock( u.data(), u.data(), cov_mat.data() );

      // Propagate the internal-parameter uncertainties to the external (physical)
      //  parameters: sigma_x = |dx/du| * sigma_u  (same as Minuit2 does).
      for( size_t i = 0; i < num_vars; ++i )
      {
        const double sigma_u = std::sqrt( std::max( 0.0, cov_mat[i*num_vars + i] ) );
        var_errors[i] = std::fabs( transforms[i].derivative( u[i] ) ) * sigma_u;
      }

      if( var_errors_fixed_others )
      {
        // With the other parameters fixed, a parameters variance is 1/(J^T J)_ii (the cost being
        //  0.5*sum(r^2)), so we only need the column sums-of-squares of the Jacobian.
        ceres::CRSMatrix jacobian;
        if( problem.Evaluate( ceres::Problem::EvaluateOptions(), &cov_eval_cost,
                              nullptr, nullptr, &jacobian ) )
        {
          std::vector<double> info_diag( num_vars, 0.0 );
          for( size_t k = 0; k < jacobian.values.size(); ++k )
          {
            const size_t col = static_cast<size_t>( jacobian.cols[k] );
            if( col < num_vars )
              info_diag[col] += jacobian.values[k] * jacobian.values[k];
          }

          for( size_t i = 0; i < num_vars; ++i )
          {
            if( (info_diag[i] > 0.0) && std::isfinite(info_diag[i]) )
              (*var_errors_fixed_others)[i] = std::fabs( transforms[i].derivative( u[i] ) )
                                              / std::sqrt( info_diag[i] );
          }
        }//if( evaluated the Jacobian )
      }//if( var_errors_fixed_others )

      return true;
    }catch( std::exception &e )
    {
      if( cov_errmsg )
        *cov_errmsg = "Failed to compute parameter uncertainties: " + std::string(e.what());
    }

    return false;
  }//bool compute_param_errors(...)


  /** Computes the statistics-only (no detector efficiency uncertainty) uncertainties of the
   `var_indices` parameters at `params_full`, without fitting; see
   #ShieldingSourceFitCalc::ModelFitResults::paramErrorsStatOnly and `paramErrorsStatFixedOthers`.

   @returns if the uncertainties were computed; if not, `errmsg` (if non-null) says why.
   */
  bool stat_only_param_errors_at( const std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn,
                                  const std::vector<ShieldingSourceFitCalc::FitParameter> &par_defs,
                                  const std::vector<double> &params_full,
                                  const std::vector<size_t> &var_indices,
                                  const std::vector<double> &observed,
                                  const std::vector<double> &observed_uncert,
                                  std::vector<double> &var_errors,
                                  std::vector<double> &var_errors_fixed_others,
                                  std::string *errmsg )
  {
    ceres::Problem problem;
    std::vector<double> u;
    std::vector<BoundTransform> transforms;
    setup_ceres_problem( chi2Fcn, par_defs, params_full, var_indices, observed, observed_uncert,
                         std::vector<double>{}, problem, u, transforms );

    return compute_param_errors( problem, u, transforms, true, var_errors,
                                 &var_errors_fixed_others, errmsg );
  }//bool stat_only_param_errors_at(...)


  /** Performs a single Ceres solve of the activity/shielding problem.

   @param chi2Fcn The chi2 function (only expected_peak_counts_imp and cancel status used).
   @param par_defs Source of the parameter bounds and step sizes.
   @param start_full Full starting parameter values, constants included.
   @param var_indices Which entries of start_full to vary.
   @param observed,observed_uncert Per-included-peak observed counts.
   @param[out] final_full start_full with the varied entries updated to the solution.
   @param[out] var_errors If non-null: 1-sigma uncertainties for the varied parameters,
               from the Ceres covariance (zeros if covariance fails).
   @param[out] cov_errmsg If non-null and the covariance fails, a user-displayable note.
   @param[in,out] num_evals If non-null, incremented by the number of residual evaluations.
   @param cov_counts If non-null and sized to match, the EXPECTED (model) counts used to scale the
               correlated detector-efficiency covariance (the driver's iterated-GLS loop supplies
               these from the previous solution); null bootstraps the covariance from `observed`.
   @returns the chi2 (=2x the Ceres cost) at the solution.
   */
  double run_ceres_solve( std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                          const std::vector<ShieldingSourceFitCalc::FitParameter> &par_defs,
                          const std::vector<double> &start_full,
                          const std::vector<size_t> &var_indices,
                          const std::vector<double> &observed,
                          const std::vector<double> &observed_uncert,
                          std::vector<double> &final_full,
                          std::vector<double> *var_errors,
                          std::string *cov_errmsg,
                          size_t *num_evals,
                          std::string *convergence_msg = nullptr,
                          const std::vector<double> *cov_counts = nullptr )
  {
    const size_t num_vars = var_indices.size();
    assert( num_vars > 0 );

    // Fold detector-efficiency uncertainty into the fit (correlated GLS) when
    //  requested and the DRF supplies it.  Sigma = diag(stat^2)
    //  + diag(counts) . C_eff_frac . diag(counts); the functor whitens its
    //  residuals by L^{-1} (Sigma = L L^T).  The counts scaling the correlated
    //  efficiency term must be the EXPECTED (model) counts (see
    //  #compute_efficiency_whitening / Peelle's Pertinent Puzzle) - supplied via
    //  `cov_counts`; absent that we bootstrap from `observed`.  On numerical
    //  trouble (or no covariance) we silently keep the plain diagonal residual.
    //  Only state 3 (Likelihood) folds the correlated band into the fit; states None and
    //  ErrorPropagation solve stat-only here (ErrorPropagation's uncertainty inflation is a
    //  post-fit delta method that re-invokes this solver, relying on it being stat-only).
    std::vector<double> whiten;
    if( chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::Likelihood )
    {
      const std::vector<double> eff_cov = chi2Fcn->peakEffFracCovariance();
      const std::vector<double> &cnt = (cov_counts && (cov_counts->size() == observed.size()))
                                       ? *cov_counts : observed;
      whiten = compute_efficiency_whitening( cnt, observed_uncert, eff_cov, 1.0e-10 );
    }//if( drf_uncert_method == Likelihood )

    ceres::Problem problem;
    std::vector<double> u;
    std::vector<BoundTransform> transforms;
    setup_ceres_problem( chi2Fcn, par_defs, start_full, var_indices, observed, observed_uncert,
                         std::move(whiten), problem, u, transforms );

    CheckCancelCallback cancel_callback( chi2Fcn.get() );

    ceres::Solver::Options options;
    options.minimizer_type = ceres::TRUST_REGION;
    options.trust_region_strategy_type = ceres::LEVENBERG_MARQUARDT;
    options.linear_solver_type = ceres::DENSE_QR;
    options.use_nonmonotonic_steps = true;
    options.max_num_iterations = 1000;

    // Match the convergence tolerances to the forward model.  With volumetric (self-attenuating or
    //  trace) sources, the chi2 and its auto-diff gradient carry parameter-dependent noise at roughly
    //  the self-shielding integration accuracy (#self_shielding_integration_imp runs at epsrel=1e-4),
    //  so tolerances tighter than ~1e-6 just polish against that noise (extra iterations, no real
    //  improvement) - and those volumetric evaluations are the expensive ones.  Without volumetric
    //  sources the model is smooth (to ~machine precision) and cheap, so keep the original tight
    //  tolerances: they cost only a few extra quick iterations and guard an ill-conditioned smooth fit
    //  (e.g. an activity/shielding-thickness degeneracy) from stopping a hair short of the true minimum
    //  on a small step.  (For reference, the Ceres defaults are 1e-6 / 1e-8.)
    bool has_volumetric_source = false;
    for( size_t i = 0; (i < chi2Fcn->numNuclides()) && !has_volumetric_source; ++i )
    {
      const SandiaDecay::Nuclide * const nuc = chi2Fcn->nuclide( i );
      has_volumetric_source = nuc && (chi2Fcn->isSelfAttenSource(nuc) || chi2Fcn->isTraceSource(nuc));
    }
    options.function_tolerance  = has_volumetric_source ? 1.0E-6 : 1.0E-9;
    options.parameter_tolerance = has_volumetric_source ? 1.0E-6 : 1.0E-8;
    options.logging_type = ceres::SILENT;
    options.minimizer_progress_to_stdout = false;
    options.callbacks.push_back( &cancel_callback );

    // Even on the transformed (unbounded) parameters, a solution can stall in the
    //  asymptotically-flat region near a limit (where the transform derivative goes to
    //  zero), so if any parameter ends up essentially at a limit, nudge it inside and
    //  re-solve, keeping the best result.
    ceres::Solver::Summary summary;
    double best_chi2 = std::numeric_limits<double>::max();
    std::vector<double> best_u = u;
    ceres::TerminationType best_termination = ceres::FAILURE;

    const int max_attempts = 4;
    for( int attempt = 0; attempt < max_attempts; ++attempt )
    {
      ceres::Solve( options, &problem, &summary );

      if( num_evals )
        *num_evals += static_cast<size_t>( summary.num_residual_evaluations );

      // For development debugging of fit issues: set INTERSPEC_DEBUG_CERES_FIT=1
      if( getenv("INTERSPEC_DEBUG_CERES_FIT") )
      {
        std::cout << summary.FullReport() << std::endl;
        std::cout << "Attempt " << attempt << " solution x={";
        for( size_t i = 0; i < num_vars; ++i )
          std::cout << transforms[i].to_external( u[i] ) << ", ";
        std::cout << "}" << std::endl;
      }//if( INTERSPEC_DEBUG_CERES_FIT )

      // Not `summary.final_cost`, which can be the cost of a rejected trial step, not of `u`
      const double this_chi2 = 2.0*CeresUtils::cost_at_solution( summary );
      const bool improved = std::isfinite( this_chi2 ) && (this_chi2 < best_chi2);
      if( improved )
      {
        best_chi2 = this_chi2;
        best_u = u;
        best_termination = summary.termination_type;
      }

      if( chi2Fcn->currentCancelStatus() != GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus::NotCanceled )
        break;

      // A re-solve that didnt improve on the previous attempt wont get better by nudging again
      if( (attempt > 0) && !improved )
        break;

      bool nudged = false;
      for( size_t i = 0; i < num_vars; ++i )
      {
        const BoundTransform &tf = transforms[i];
        const ShieldingSourceFitCalc::FitParameter &p = par_defs[var_indices[i]];

        // "Pinned at a limit" is judged in external (physical) units, on the scale of
        //  the parameters step size - a thickness of 22 mm with limits
        //  [0, 1 km] is fine, but a mass fraction of 0.9999999 with limits [0,1] and
        //  a step size of ~0.1 is pinned.
        const double step_scale = (p.step > 0.0) ? p.step
                  : ((tf.type == BoundTransform::Type::TwoSided) ? 0.01*(tf.up - tf.lo) : 0.0);
        if( step_scale <= 0.0 )
          continue;

        const double x_ext = tf.to_external( u[i] );

        if( p.has_lower && ((x_ext - tf.lo) < 1.0E-3*step_scale) )
        {
          double x_new = tf.lo + step_scale;
          if( tf.type == BoundTransform::Type::TwoSided )
            x_new = std::min( x_new, 0.5*(tf.lo + tf.up) );
          u[i] = tf.to_internal( x_new );
          nudged = true;
        }else if( p.has_upper && ((tf.up - x_ext) < 1.0E-3*step_scale) )
        {
          double x_new = tf.up - step_scale;
          if( tf.type == BoundTransform::Type::TwoSided )
            x_new = std::max( x_new, 0.5*(tf.lo + tf.up) );
          u[i] = tf.to_internal( x_new );
          nudged = true;
        }
      }//for( loop over varied parameters )

      if( !nudged )
        break;

      // Nudging each parameter on its own can break a joint limit the model enforces - e.g., a
      //  source half-length at the detector-face cap, plus a shield thickness nudged off zero - and
      //  a re-solve from a start the model rejects just fails (which Ceres logs as an error).
      double nudged_cost = 0.0;
      if( !problem.Evaluate( ceres::Problem::EvaluateOptions(), &nudged_cost, nullptr, nullptr, nullptr ) )
        break;
    }//for( int attempt = 0; attempt < max_attempts; ++attempt )

    // If no solve attempt got a valid cost, the problem is unevaluatable at/near the
    //  starting parameters - report it rather than returning garbage.  A cancel or time-out
    //  before the first evaluation looks the same (the cost functor returns false), so report
    //  that as the cancel it is.
    if( best_chi2 == std::numeric_limits<double>::max() )
    {
      using GammaInteractionCalc::ShieldingSourceChi2Fcn;
      const ShieldingSourceChi2Fcn::CalcStatus cancel_status = chi2Fcn->currentCancelStatus();
      if( cancel_status != ShieldingSourceChi2Fcn::CalcStatus::NotCanceled )
        throw ShieldingSourceChi2Fcn::CancelException( cancel_status );

      throw std::runtime_error( "The optimizer could not evaluate the model"
                                " (check starting values and limits)." );
    }//if( no attempt got a valid cost )

    // Surface non-convergence (e.g. hit the iteration cap, or a numeric failure) so the
    //  user gets a "fit may not be reliable" signal.  A
    //  user-canceled solve (USER_FAILURE / USER_SUCCESS) is handled separately and not warned.
    if( convergence_msg
        && (best_termination != ceres::CONVERGENCE)
        && (best_termination != ceres::USER_SUCCESS)
        && (best_termination != ceres::USER_FAILURE) )
    {
      *convergence_msg = "The fit did not fully converge (solver: "
            + std::string( ceres::TerminationTypeToString(best_termination) )
            + ") - results may be unreliable or sit at a parameter limit.";
    }

    u = best_u;

    final_full = start_full;
    for( size_t i = 0; i < num_vars; ++i )
      final_full[var_indices[i]] = transforms[i].to_external( u[i] );

    if( var_errors )
      compute_param_errors( problem, u, transforms, (best_termination != ceres::FAILURE),
                            *var_errors, nullptr, cov_errmsg );

    return best_chi2;
  }//run_ceres_solve(...)


  /** Wraps #run_ceres_solve with a bounded multi-start "recovery" for stuck fits.

   A far or degenerate start - most often a large shielding thickness deep in the flat
   self-attenuation region, where the model is nearly insensitive to the dimension - can make
   the optimizer "converge" to a local minimum with a disastrous chi2 rather than fail
   outright.  The trap is often coupled across parameters (e.g. a far source radius together
   with a far-low shield thickness), so nudging one parameter at a time does not escape it.

   So: run the normal solve; if the average per-peak deviation dev=sqrt(chi2/npeaks) is far
   above what even a poor-but-real fit gives (statistical-only uncertainties leave good fits
   around 1-4), and shielding dimensions are being fit, re-solve from a small deterministic
   set of restart points that move the fitted dimensions across their ranges - each
   dimension's low/high end (from the primary fit), plus a few coupled log-uniform points
   (all fitted dimensions moved jointly) - keeping the best result.  Good fits short-circuit
   immediately with no extra work.  Same parameters and return value as #run_ceres_solve.
   */
  double run_ceres_solve_with_recovery( std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                          const std::vector<ShieldingSourceFitCalc::FitParameter> &par_defs,
                          const std::vector<double> &start_full,
                          const std::vector<size_t> &var_indices,
                          const std::vector<double> &observed,
                          const std::vector<double> &observed_uncert,
                          std::vector<double> &final_full,
                          std::vector<double> *var_errors,
                          std::string *cov_errmsg,
                          size_t *num_evals,
                          std::string *convergence_msg = nullptr,
                          const std::vector<double> *cov_counts = nullptr )
  {
    typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus CalcStatus;

    const double primary_chi2 = run_ceres_solve( chi2Fcn, par_defs, start_full, var_indices,
                                                 observed, observed_uncert, final_full, var_errors,
                                                 cov_errmsg, num_evals, convergence_msg, cov_counts );

    const size_t npeaks = observed.size();
    if( npeaks == 0 )
      return primary_chi2;

    // Only rescue disasters.  The fit uncertainties are statistical-only (no detector-efficiency
    //  or peak-fit systematics), so even good fits routinely sit at dev~2-4; trigger well above
    //  that.  A stuck self-atten fit gives a far larger dev.  (The dev>3 "questionable" warning in
    //  check_for_fit_warnings() is a separate, softer flag.)
    const double sm_recovery_dev = 8.0;
    const double primary_dev = std::sqrt( primary_chi2 / static_cast<double>(npeaks) );
    if( !(primary_dev > sm_recovery_dev) )
      return primary_chi2;

    // The varied parameters that are shielding dimensions with a finite range - the ones to perturb.
    std::vector<size_t> dim_indices;
    for( const size_t idx : var_indices )
    {
      const ShieldingSourceFitCalc::FitParameter &p = par_defs[idx];
      if( is_dimension_param_name( p.name ) && p.has_lower && p.has_upper && (p.upper > p.lower) )
        dim_indices.push_back( idx );
    }

    if( dim_indices.empty() )
      return primary_chi2;

    // Per-dimension perturbation range, kept off the exact bounds: Ceres' projected trust region
    //  pins a parameter at a limit (its transform derivative goes to zero there), so starting a
    //  restart exactly at a bound would just re-stall.  Offset inward by min( ~0.5 g/cm2 of the
    //  shell material, 0.5% of the range ); 0.5 g/cm2 is sub-mm for dense shields, and the 0.5%
    //  cap handles a near-void shell (tiny density) whose 0.5 g/cm2 thickness would be enormous.
    // The physical scale restarts are drawn within: the distance to the face, or - beside or behind
    //  the detector, where that can be zero or negative and the caps come from the detector's
    //  outside instead - the distance to the face centre.
    const double *offsets = chi2Fcn->createInput().config.source_offsets;
    const double distance = chi2Fcn->extendedScene()
                              ? std::sqrt( chi2Fcn->distance()*chi2Fcn->distance()
                                           + offsets[0]*offsets[0] + offsets[1]*offsets[1] )
                              : chi2Fcn->distance();
    const size_t nnuc = chi2Fcn->numNuclides();
    const double half_gcm2 = 0.5 * PhysicalUnits::g_per_cm2;

    struct DimRange{ size_t index; double lo; double hi; };
    std::vector<DimRange> ranges;
    for( const size_t idx : dim_indices )
    {
      const ShieldingSourceFitCalc::FitParameter &p = par_defs[idx];

      // Clamp the range to a sane physical scale (some non-fit dims carry a 1000 m sanity bound).
      double hi_raw = (distance > 0.0) ? std::min( p.upper, distance ) : p.upper;
      double lo_raw = std::max( p.lower, 1.0E-3*((distance > 0.0) ? distance : hi_raw) );
      if( !(hi_raw > lo_raw) ){ lo_raw = p.lower; hi_raw = p.upper; }

      const double valid_range = hi_raw - lo_raw;

      double offset = 0.005*valid_range;
      if( idx >= 2*nnuc )   // full-vector layout: 2 params per nuclide, then 3 per shielding
      {
        const size_t shield_index = (idx - 2*nnuc)/3;
        if( (shield_index < chi2Fcn->numMaterials()) && !chi2Fcn->isGenericMaterial(shield_index) )
        {
          const std::shared_ptr<const Material> mat = chi2Fcn->material( shield_index );
          if( mat && (mat->density > 0.0f) )
            offset = std::min( offset, half_gcm2 / static_cast<double>(mat->density) );
        }
      }//if( a real (non-generic) shielding material )
      offset = std::max( 0.0, std::min( offset, 0.49*valid_range ) );

      DimRange r;
      r.index = idx;
      r.lo = lo_raw + offset;
      r.hi = hi_raw - offset;
      if( !(r.hi > r.lo) ){ r.lo = lo_raw; r.hi = hi_raw; }
      ranges.push_back( r );
    }//for( const size_t idx : dim_indices )

    // Assemble restart start-vectors.  Endpoints move one dimension at a time from the primary
    //  fit (single-parameter escape); coupled samples move all fitted dimensions jointly from the
    //  original start (the coupled trap).
    const size_t sm_max_restarts = 12;
    const size_t sm_num_coupled = 6;
    std::vector<std::vector<double>> restarts;

    for( const DimRange &r : ranges )
    {
      for( const double v : { r.lo, r.hi } )
      {
        std::vector<double> s = final_full;
        s[r.index] = v;
        restarts.push_back( std::move(s) );
      }
    }//for( const DimRange &r : ranges )

    // Deterministic, portable coupled samples (fixed seed, like the tests own perturbation).
    std::mt19937 rng( 0xC0FFEEu );
    for( size_t k = 0; (k < sm_num_coupled) && (restarts.size() < sm_max_restarts); ++k )
    {
      std::vector<double> s = start_full;
      for( const DimRange &r : ranges )
      {
        std::uniform_real_distribution<double> lu( std::log(r.lo), std::log(r.hi) );
        s[r.index] = std::exp( lu(rng) );
      }
      restarts.push_back( std::move(s) );
    }//for( coupled multistart samples )

    if( restarts.size() > sm_max_restarts )
      restarts.resize( sm_max_restarts );

    // Cheap restart solves (no covariance); keep the best-improving start.  A far restart may put
    //  the model where it cant evaluate (run_ceres_solve throws) - skip it and keep going.
    double best_chi2 = primary_chi2;
    std::vector<double> best_start;  //empty => the primary fit stays best
    const double good_enough_chi2 = sm_recovery_dev*sm_recovery_dev*static_cast<double>(npeaks);

    for( const std::vector<double> &s : restarts )
    {
      if( chi2Fcn->currentCancelStatus() != CalcStatus::NotCanceled )
        break;

      try
      {
        std::vector<double> trial_full;
        const double c = run_ceres_solve( chi2Fcn, par_defs, s, var_indices, observed,
                                          observed_uncert, trial_full, nullptr, nullptr,
                                          num_evals, nullptr, cov_counts );
        if( c < best_chi2 )
        {
          best_chi2 = c;
          best_start = s;
        }
      }catch( std::exception & )
      {
        //model not evaluatable at this restart - ignore it
      }

      if( best_chi2 <= good_enough_chi2 )
        break;  //recovered - self-atten solves are expensive, so stop probing
    }//for( const std::vector<double> &s : restarts )

    if( best_start.empty() )
      return primary_chi2;  //nothing beat the primary; its outputs are already in place

    // Final covariance-bearing solve from the best restart, so the returned
    //  final_full/var_errors/messages correspond to the accepted solution.
    if( cov_errmsg )
      cov_errmsg->clear();
    if( convergence_msg )
      convergence_msg->clear();

    return run_ceres_solve( chi2Fcn, par_defs, best_start, var_indices, observed, observed_uncert,
                            final_full, var_errors, cov_errmsg, num_evals, convergence_msg,
                            cov_counts );
  }//run_ceres_solve_with_recovery(...)


  /** Iterated GLS: re-solve while rebuilding the detector-efficiency covariance from the EXPECTED
   (model) counts at each solution, until the varied parameters stop moving.

   Scaling the correlated efficiency term by expected (not observed) counts is what avoids the
   Peelle's-Pertinent-Puzzle bias that otherwise pulls every activity systematically low.  Because
   the expected counts depend on the fit, the self-consistent covariance is reached by fixed-point
   iteration; each inner solve keeps a fixed matrix of doubles, so the autodiff Jacobian stays
   correct.  The covariance is seeded from the starting parameters' expected counts, so the biased
   observed-scaled covariance is never used.

   When the efficiency-uncertainty option is off (or the DRF carries no covariance) this collapses
   to a single plain solve - bit-identical to calling run_ceres_solve[_with_recovery] directly.

   `use_recovery` selects run_ceres_solve_with_recovery (the main fit) vs. run_ceres_solve (the AN
   final solve, whose varied set excludes the scanned AN).  Same out-params/return as those.
   */
  double run_iterated_gls_solve( std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                          const std::vector<ShieldingSourceFitCalc::FitParameter> &par_defs,
                          const std::vector<double> &start_full,
                          const std::vector<size_t> &var_indices,
                          const std::vector<double> &observed,
                          const std::vector<double> &observed_uncert,
                          std::vector<double> &final_full,
                          std::vector<double> *var_errors,
                          std::string *cov_errmsg,
                          size_t *num_evals,
                          std::string *convergence_msg,
                          const bool use_recovery )
  {
    typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus CalcStatus;
    typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::CancelException CancelException;
    typedef GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache NucMixtureCache;

    auto solve_once = [&]( const std::vector<double> &start,
                           const std::vector<double> *cov_counts ) -> double {
      return use_recovery
        ? run_ceres_solve_with_recovery( chi2Fcn, par_defs, start, var_indices, observed,
                                         observed_uncert, final_full, var_errors, cov_errmsg,
                                         num_evals, convergence_msg, cov_counts )
        : run_ceres_solve( chi2Fcn, par_defs, start, var_indices, observed, observed_uncert,
                           final_full, var_errors, cov_errmsg, num_evals, convergence_msg,
                           cov_counts );
    };

    // Iterate only when the correlated efficiency covariance actually enters the fit (state 3);
    //  otherwise a single solve is bit-identical to the historical path (and avoids needless
    //  re-solves).  States None/ErrorPropagation never iterate.
    const bool do_iterate = (chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::Likelihood)
                            && !chi2Fcn->peakEffFracCovariance().empty();
    if( !do_iterate )
      return solve_once( start_full, nullptr );

    // Seed the covariance from the EXPECTED counts at the starting parameters (never the biased
    //  observed-scaled covariance); fall back to observed only if the model cannot evaluate there.
    std::vector<double> cov_counts;
    try
    {
      NucMixtureCache cache;
      cov_counts = chi2Fcn->expected_peak_counts_imp<double>( start_full, cache );
    }catch( CancelException & )
    {
      throw;
    }catch( std::exception & )
    {
      cov_counts = observed;
    }
    if( cov_counts.size() != observed.size() )
      cov_counts = observed;

    const size_t sm_max_gls_iters = chi2Fcn->hasVolumetricLineSets() ? 3 : 5;
    const double sm_gls_rtol = 1.0e-3;

    std::vector<double> cur_start = start_full;
    std::vector<double> prev_full;
    double chi2 = 0.0;

    for( size_t iter = 0; iter < sm_max_gls_iters; ++iter )
    {
      chi2 = solve_once( cur_start, &cov_counts );

      if( chi2Fcn->currentCancelStatus() != CalcStatus::NotCanceled )
        break;

      // Rebuild the covariance from the EXPECTED counts at this solution for the next round.
      std::vector<double> expected;
      try
      {
        NucMixtureCache cache;
        expected = chi2Fcn->expected_peak_counts_imp<double>( final_full, cache );
      }catch( CancelException & )
      {
        throw;
      }catch( std::exception & )
      {
        break;  //keep this iteration's result; the covariance cannot be refined further
      }
      if( expected.size() != observed.size() )
        break;

      // Converged once every varied parameter's relative move falls below tolerance.
      bool converged = !prev_full.empty();
      for( const size_t k : var_indices )
      {
        const double denom = std::max( std::fabs(prev_full.empty() ? 0.0 : prev_full[k]), 1.0e-12 );
        if( prev_full.empty() || (std::fabs(final_full[k] - prev_full[k]) > sm_gls_rtol*denom) )
        {
          converged = false;
          break;
        }
      }

      prev_full = final_full;
      cur_start = final_full;   //warm-start the next iteration from this solution
      cov_counts = expected;
      if( converged )
        break;
    }//for( fixed-point iterations )

    return chi2;
  }//run_iterated_gls_solve(...)
}//namespace


void FitParameters::add( const std::string &name, const double value )
{
  FitParameter par;
  par.name = name;
  par.value = value;
  par.is_const = true;
  m_pars.push_back( par );
}//void FitParameters::add( name, value )


void FitParameters::add( const std::string &name, const double value, const double step )
{
  FitParameter par;
  par.name = name;
  par.value = value;
  par.step = step;
  par.is_const = false;
  m_pars.push_back( par );
}//void FitParameters::add( name, value, step )


void FitParameters::add( const std::string &name, const double value, const double step,
                        const double lower, const double upper )
{
  FitParameter par;
  par.name = name;
  par.value = value;
  par.step = step;
  par.is_const = false;
  par.has_lower = par.has_upper = true;
  par.lower = lower;
  par.upper = upper;
  m_pars.push_back( par );
}//void FitParameters::add( name, value, step, lower, upper )


void FitParameters::setLowerLimit( const std::string &name, const double lower )
{
  for( FitParameter &par : m_pars )
  {
    if( par.name == name )
    {
      par.has_lower = true;
      par.lower = lower;
      return;
    }
  }//for( loop over parameters )

  throw std::runtime_error( "FitParameters::setLowerLimit: no parameter named '" + name + "'" );
}//void FitParameters::setLowerLimit(...)


const std::vector<FitParameter> &FitParameters::parameters() const
{
  return m_pars;
}//const std::vector<FitParameter> &FitParameters::parameters() const


std::vector<double> FitParameters::values() const
{
  std::vector<double> answer( m_pars.size() );
  for( size_t i = 0; i < m_pars.size(); ++i )
    answer[i] = m_pars[i].value;
  return answer;
}//std::vector<double> FitParameters::values() const


std::vector<double> FitParameters::stepSizes() const
{
  std::vector<double> answer( m_pars.size() );
  for( size_t i = 0; i < m_pars.size(); ++i )
    answer[i] = m_pars[i].step;
  return answer;
}//std::vector<double> FitParameters::stepSizes() const


size_t FitParameters::numVariable() const
{
  size_t answer = 0;
  for( const FitParameter &par : m_pars )
    answer += (par.is_const ? 0 : 1);
  return answer;
}//size_t FitParameters::numVariable() const


/** The sources, shieldings, and chart data at `params`, without uncertainties - the best solution so
 far, for showing while a fit is running.  Returns null on failure.

 Called on a fit thread, between evaluations; only uses `const` functions of `chi2Fcn` (with its own
 mixture cache), as the concurrent atomic-number scan solves do.
 */
static std::shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> make_provisional_results(
                                  const std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> &chi2Fcn,
                                  const std::vector<double> &params,
                                  const double chi2 )
{
  try
  {
    auto answer = make_shared<ShieldingSourceFitCalc::ModelFitResults>();
    answer->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::InterMediate;
    answer->chi2 = chi2;
    answer->paramValues = params;
    answer->distance = chi2Fcn->distance();
    answer->geometry = chi2Fcn->geometry();
    answer->options = chi2Fcn->options();
    answer->initial_shieldings = chi2Fcn->initialShieldings();

    const vector<double> no_errors( params.size(), 0.0 );
    fill_fit_values( chi2Fcn, params, no_errors, answer.get() );

    GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache mixcache;
    auto peak_calc_details = make_unique<vector<GammaInteractionCalc::PeakDetail>>();
    const vector<GammaInteractionCalc::PeakResultPlotInfo> peak_comparisons
                  = chi2Fcn->energy_chi_contributions( params, {}, mixcache, peak_calc_details.get() );
    answer->peak_calc_details = std::move( peak_calc_details );
    answer->peak_comparisons = make_unique<vector<GammaInteractionCalc::PeakResultPlotInfo>>( peak_comparisons );

    return answer;
  }catch( std::exception &e )
  {
    cerr << "make_provisional_results: " << e.what() << endl;
  }

  return nullptr;
}//make_provisional_results(...)


void fit_model( const std::string wtsession,
                      std::shared_ptr<GammaInteractionCalc::ShieldingSourceChi2Fcn> chi2Fcn,
                      std::shared_ptr<ShieldingSourceFitCalc::FitParameters> inputPrams,
                      std::shared_ptr<ShieldingSourceFitCalc::ModelFitProgress> progress,
                      std::function<void()> progress_fcn,
                      std::shared_ptr<ShieldingSourceFitCalc::ModelFitResults> results,
                      std::function<void()> finished_fcn )
{
  using GammaInteractionCalc::ShieldingSourceChi2Fcn;
  typedef ShieldingSourceChi2Fcn::CalcStatus CalcStatus;

  assert( results );

#if( PERFORM_DEVELOPER_CHECKS )
  // Synthetic peaks stand in for peaks that werent actually observed, so they must not be fit to.
  {
    const ShieldingSourceChi2Fcn::ShieldSourceInput &input = chi2Fcn->createInput();
    const vector<bool> &used = chi2Fcn->inputPeakUsed();
    for( size_t i = 0; i < input.foreground_peaks.size(); ++i )
    {
      const bool synthetic = (std::find( begin(input.synthetic_peaks), end(input.synthetic_peaks),
                                         input.foreground_peaks[i] ) != end(input.synthetic_peaks));
      assert( !synthetic || (i >= used.size()) || !used[i] );
    }
  }
#endif

  results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::InvalidOther;
  results->distance = chi2Fcn->distance();
  results->geometry = chi2Fcn->geometry();
  results->source_offsets[0] = chi2Fcn->sourceOffsetX();
  results->source_offsets[1] = chi2Fcn->sourceOffsetY();
  results->foreground_peaks = chi2Fcn->peaks();
  results->background_peaks = chi2Fcn->backgroundPeaks();
  results->background_normalization_factor = chi2Fcn->backgroundNormalizationFactor();

  results->options = chi2Fcn->options();
  results->initial_shieldings = chi2Fcn->initialShieldings();

  const shared_ptr<const SpecUtils::Measurement> &fit_foreground = chi2Fcn->createInput().foreground;
  results->foreground_start_time = fit_foreground ? fit_foreground->start_time() : SpecUtils::time_point_t{};

  shared_ptr<ShieldingSourceChi2Fcn::GuiProgressUpdateInfo> gui_progress_info;

  if( progress_fcn ) //if we are wanted to post updates to the GUI periodically.
  {
    // For the best-so-far results (see `ModelFitProgress::provisional`); the chi2 function is held
    //  weakly, as it holds `gui_progress_info`, which holds this lambda.
    const std::weak_ptr<ShieldingSourceChi2Fcn> weak_chi2_fcn = chi2Fcn;
    struct ProvisionalState
    {
      std::mutex m_mutex;
      double m_chi2 = std::numeric_limits<double>::quiet_NaN();
      double m_next_build_time = 0.0;
    };
    const shared_ptr<ProvisionalState> prov_state = make_shared<ProvisionalState>();
    const size_t update_period_ms = progress ? progress->update_period_ms : sm_model_update_frequency_ms;

    auto updatefcn = [progress_fcn,wtsession,progress,weak_chi2_fcn,prov_state,update_period_ms]( size_t ncalls,
                                                double elapsed_time, double chi2, std::vector<double> pars){
      shared_ptr<const ShieldingSourceFitCalc::ModelFitResults> provisional;
      const shared_ptr<ShieldingSourceChi2Fcn> fcn = weak_chi2_fcn.lock();
      if( progress && progress->want_provisional && fcn && !pars.empty()
         && (fcn->currentCancelStatus() == ShieldingSourceChi2Fcn::CalcStatus::NotCanceled) )
      {
        std::unique_lock<std::mutex> state_lock( prov_state->m_mutex, std::try_to_lock );
        const double now = SpecUtils::get_wall_time();
        if( state_lock.owns_lock() && (chi2 != prov_state->m_chi2) && (now >= prov_state->m_next_build_time) )
        {
          provisional = make_provisional_results( fcn, pars, chi2 );

          // Building costs about one model evaluation, so keep it to <~10% of the fit time.
          const double build_time = SpecUtils::get_wall_time() - now;
          prov_state->m_chi2 = chi2;
          prov_state->m_next_build_time = now + std::max( 0.001*update_period_ms, 10.0*build_time );
        }
      }//if( want provisional results )

      if( progress )
      {
        std::lock_guard<std::mutex> scoped_lock( progress->m_mutex );
        // Updates are made without a lock, so a slow one (building `provisional`) can finish after a
        //  newer one; it is then stale.
        if( ncalls < progress->numFcnCalls )
          return;
        progress->chi2 = chi2;
        progress->elapsedTime = elapsed_time;
        progress->parameters = pars;
        progress->numFcnCalls = ncalls;
        if( provisional )
          progress->provisional = provisional;
      }

      Wt::WApplication *app = Wt::WApplication::instance();
      if( wtsession.empty() || (app && (app->sessionId() == wtsession)) )
        progress_fcn();
      else
        Wt::WServer::instance()->post( wtsession, progress_fcn );
    };//updatefcn

    gui_progress_info = std::make_shared<ShieldingSourceChi2Fcn::GuiProgressUpdateInfo>(
                                                    update_period_ms, updatefcn );
    chi2Fcn->setGuiProgressUpdater( gui_progress_info );
  }//if( progress_fcn )

  // We will update the GUI with results, unless the status code is CanceledNoUpdate
  bool update_gui = true;

  try
  {
    if( !chi2Fcn )
      throw runtime_error( "Programming logic error - Chi2Function pointer is null." );

    // Decompose the parameters into constant values and varied indices; all further logic
    //  works off these.  A parameter whose name carries the "_FIXED" suffix is held constant
    //  however it was added - currently every such parameter is already added as constant, so
    //  this only enforces the naming convention documented on `FitParameters`.
    vector<ShieldingSourceFitCalc::FitParameter> par_defs = inputPrams->parameters();
    for( ShieldingSourceFitCalc::FitParameter &def : par_defs )
      def.is_const = (def.is_const || (def.name.find("_FIXED") != std::string::npos));

    vector<double> initial_full( par_defs.size(), 0.0 );
    vector<size_t> variable_indices;
    for( size_t i = 0; i < par_defs.size(); ++i )
    {
      initial_full[i] = par_defs[i].value;
      if( !par_defs[i].is_const )
        variable_indices.push_back( i );
    }//for( loop over parameters )

    const size_t num_var_params = variable_indices.size();
    if( num_var_params > chi2Fcn->peaks().size() )
    {
      const string msg = "You are asking to fit "
                         + std::to_string( num_var_params )
                         + " parameters, however there are only "
                         + std::to_string( chi2Fcn->peaks().size() )
                         + " peaks, which leads to this being an under-constrained problem";
      throw runtime_error( msg );
    }//if( num_fit_params > peaks.size() )

    if( num_var_params < 1 )
      throw runtime_error( "No parameters are selected for fitting." );

    // Cascade decay corrections can take a lot longer, so we'll arbitrarily increase the time out by a factor
    //  of 10 for the moment.
    const size_t fit_timeout_ms = ((results->options.correct_for_cascade_summing || chi2Fcn->cascadeCalc()) ? 10 : 1)
                                  * sm_max_model_fit_time_ms;

    chi2Fcn->fittingIsStarting( fit_timeout_ms );

    // The background-subtracted observed counts for each peak in the fit - same peak
    //  inclusion and background-subtraction as #ShieldingSourceChi2Fcn::expected_observed_chis
    //  (shared helper so the ordering matches the results/whitening path exactly).
    vector<double> observed, observed_uncert;
    assemble_included_observed( *chi2Fcn, observed, observed_uncert, results.get() );

    if( observed.empty() )
      throw runtime_error( "No peaks suitable for fitting." );

    // Figure out the generic-material atomic numbers being fit - if there are any (and
    //  no volumetric sources), the chi2 is multi-modal in AN, so they get a scan.
    vector<size_t> fit_generic_an_indices;
    for( size_t i = 0; i < par_defs.size(); ++i )
    {
      const ShieldingSourceFitCalc::FitParameter &p = par_defs[i];
      if( !p.is_const
          && (p.name.find("Generic_") != string::npos)
          && (p.name.find("_AN") != string::npos) )
      {
        fit_generic_an_indices.push_back( i );
      }
    }//for( loop over parameters )

    // With a self-attenuating or trace source, computation time becomes pretty large,
    //  so skip the detailed AN scan in that case.
    if( !fit_generic_an_indices.empty() )
    {
      for( size_t i = 0; i < chi2Fcn->numNuclides(); ++i )
      {
        if( chi2Fcn->isVolumetricSource( chi2Fcn->nuclide(static_cast<int>(i)) ) )
          fit_generic_an_indices.clear();
      }
    }//if( check if we also have a volumetric source )

    size_t num_evals = 0;
    string cov_errmsg, conv_msg;
    vector<double> fit_full, var_errors;

    // Per-parameter error overrides from the AN scans (full-vector index -> error)
    std::map<size_t,double> an_scan_errors;

    // The varied set used for the final (covariance-bearing) solve; scanned ANs are
    //  excluded since their value comes from the scan and their error from the
    //  chi2-vs-AN profile.
    vector<size_t> final_var_indices = variable_indices;

    if( fit_generic_an_indices.empty() )
    {
      const double chi2 = run_iterated_gls_solve( chi2Fcn, par_defs, initial_full,
                                           variable_indices, observed, observed_uncert, fit_full,
                                           &var_errors, &cov_errmsg, &num_evals, &conv_msg,
                                           /*use_recovery=*/true );
      results->chi2 = chi2;

      // POLISH: the search ran on the shipped line count; the answer and its covariance come from
      //  a finer quadrature, re-solved from the converged point.  Rebuilding the line sets here
      //  (not inside the solve) is what keeps the objective a single smooth function per solve.
      //  MEASURED (LineSetReplicaFitStability, test_ShieldingSourceFitCalc.cpp): see the case.
      const int polish = GammaInteractionCalc::ShieldingSourceChi2Fcn::sm_volumetric_polish_line_factor;
      if( (polish > 1) && chi2Fcn->hasVolumetricLineSets()
          && (chi2Fcn->currentCancelStatus() == GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus::NotCanceled) )
      {
        chi2Fcn->setVolumetricLineCount( polish * chi2Fcn->volumetricLineCount(), &fit_full );
        vector<double> polished_full, polished_errors;
        string polished_cov_errmsg, polished_conv_msg;

        // Keep the efficiency term PPP-safe: build its covariance from the EXPECTED counts at the
        //  converged point (finer quadrature).  A single solve suffices - the polish only refines
        //  quadrature, so re-iterating the covariance would not move the answer.
        vector<double> polish_cov_counts;
        if( (chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::Likelihood)
            && !chi2Fcn->peakEffFracCovariance().empty() )
        {
          try
          {
            GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
            polish_cov_counts = chi2Fcn->expected_peak_counts_imp<double>( fit_full, cache );
          }catch( std::exception & )
          {
            polish_cov_counts.clear();
          }
        }//if( efficiency covariance is in play )
        const vector<double> *polish_cov_ptr = (polish_cov_counts.size() == observed.size())
                                               ? &polish_cov_counts : nullptr;

        try
        {
          const double polished_chi2 = run_ceres_solve( chi2Fcn, par_defs, fit_full, variable_indices,
                                                        observed, observed_uncert, polished_full,
                                                        &polished_errors, &polished_cov_errmsg, &num_evals,
                                                        &polished_conv_msg, polish_cov_ptr );
          fit_full = polished_full;
          var_errors = polished_errors;
          cov_errmsg = polished_cov_errmsg;
          conv_msg = polished_conv_msg;
          results->chi2 = polished_chi2;
        }catch( std::exception & )
        {
          // The search's answer stands; the polish is a refinement, never a requirement.
        }
      }//if( polish )
    }else
    {
      // First a fit with everything (including AN) free, as the starting reference.  Iterated so the
      //  detector-efficiency covariance is expected-based (PPP-safe); the expected counts frozen
      //  below - and hence the whole AN scan - then start from an unbiased point.
      vector<double> free_fit_full;
      double best_chi2 = run_iterated_gls_solve( chi2Fcn, par_defs, initial_full, variable_indices,
                                          observed, observed_uncert, free_fit_full, nullptr,
                                          nullptr, &num_evals, nullptr, /*use_recovery=*/false );
      vector<double> best_full = free_fit_full;

      // Freeze the efficiency covariance for the AN scan: build it once from the EXPECTED counts at
      //  the free seed and hold it constant across every scan solve, so their chi2 stay comparable
      //  (choosing the AN is a chi2 comparison) while the efficiency term stays expected-based.  Off
      //  (or no DRF covariance) -> empty -> the scan solves fall back to the plain diagonal residual.
      vector<double> cov_counts_fixed;
      if( (chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::Likelihood)
          && !chi2Fcn->peakEffFracCovariance().empty() )
      {
        try
        {
          GammaInteractionCalc::ShieldingSourceChi2Fcn::NucMixtureCache cache;
          cov_counts_fixed = chi2Fcn->expected_peak_counts_imp<double>( free_fit_full, cache );
        }catch( std::exception & )
        {
          cov_counts_fixed.clear();
        }
      }//if( efficiency covariance is in play )
      const vector<double> *scan_cov_ptr = (cov_counts_fixed.size() == observed.size())
                                           ? &cov_counts_fixed : nullptr;

      for( const size_t an_index : fit_generic_an_indices )
      {
        std::mutex best_an_mutex;
        vector<double> an_chi2s( MassAttenuation::sm_max_xs_atomic_number + 1,
                                 std::numeric_limits<double>::max() );

        // The varied parameters for the scan solves: everything except this AN
        vector<size_t> scan_var_indices;
        for( const size_t index : variable_indices )
        {
          if( index != an_index )
            scan_var_indices.push_back( index );
        }

        if( scan_var_indices.empty() )
          continue;  //fitting only the AN - the scan itself is the fit, but this shouldnt really happen

        std::atomic<size_t> scan_num_evals( 0 );

        auto calc_for_an = [&]( const int an ){
          try
          {
            vector<double> start_full = initial_full;
            start_full[an_index] = static_cast<double>( an );

            vector<double> an_fit_full;
            size_t this_num_evals = 0;
            const double chi2 = run_ceres_solve( chi2Fcn, par_defs, start_full,
                                                 scan_var_indices, observed, observed_uncert,
                                                 an_fit_full, nullptr, nullptr, &this_num_evals,
                                                 nullptr, scan_cov_ptr );
            scan_num_evals += this_num_evals;

            std::lock_guard<std::mutex> lock( best_an_mutex );
            an_chi2s[an] = chi2;
            if( chi2 < best_chi2 )
            {
              best_chi2 = chi2;
              best_full = an_fit_full;
            }
          }catch( std::exception & )
          {
            cerr << "Unexpected exception scanning in AN for shielding/src fit!" << endl;
          }
        };//calc_for_an lambda

        const bool origMultithread = chi2Fcn->options().multithread_self_atten;
        chi2Fcn->setSelfAttMultiThread( false ); //shouldnt affect anything, but JIC

        SpecUtilsAsync::ThreadPool pool;

        const int initial_an_skip = 5;
        for( int an = MassAttenuation::sm_min_xs_atomic_number;
             an < MassAttenuation::sm_max_xs_atomic_number;
             an += initial_an_skip )
        {
          pool.post( [&calc_for_an,an](){ calc_for_an(an); } );
        }
        pool.join();

        int detail_scan_start, detail_scan_end, best_coarse_an;
        {// begin lock on best_an_mutex
          std::lock_guard<std::mutex> lock( best_an_mutex );

          const auto min_coarse_chi2_iter = std::min_element( begin(an_chi2s), end(an_chi2s) );
          best_coarse_an = static_cast<int>( min_coarse_chi2_iter - begin(an_chi2s) );

          detail_scan_start = best_coarse_an - (initial_an_skip - 1);
          detail_scan_end = best_coarse_an + initial_an_skip;
          detail_scan_start = std::max( detail_scan_start, MassAttenuation::sm_min_xs_atomic_number );
          detail_scan_end = std::min( detail_scan_end, MassAttenuation::sm_max_xs_atomic_number );
        }// end lock on best_an_mutex

        for( int an = detail_scan_start; an <= detail_scan_end; an += 1 )
        {
          if( an != best_coarse_an )
            pool.post( [&calc_for_an,an](){ calc_for_an(an); } );
        }
        pool.join();

        chi2Fcn->setSelfAttMultiThread( origMultithread );

        num_evals += scan_num_evals.load();

        {// begin lock on best_an_mutex
          std::lock_guard<std::mutex> lock( best_an_mutex );

          // Estimate the AN uncertainty by walking the chi2-vs-AN profile out by a
          //  one-sigma chi2 increase (extraordinarily rough)
          const double up = chi2Fcn->oneSigmaChi2Increase();
          const int best_an = static_cast<int>( std::round( best_full[an_index] ) );

          int lower_an = best_an, upper_an = best_an;
          for( ; lower_an > MassAttenuation::sm_min_xs_atomic_number; --lower_an )
          {
            if( (an_chi2s[lower_an] != std::numeric_limits<double>::max())
                && ((an_chi2s[lower_an] - best_chi2) >= up) )
              break;
          }

          for( ; upper_an < MassAttenuation::sm_max_xs_atomic_number; ++upper_an )
          {
            if( (an_chi2s[upper_an] != std::numeric_limits<double>::max())
                && ((an_chi2s[upper_an] - best_chi2) >= up) )
              break;
          }

          double error = 0.5*(upper_an - lower_an);

          if( ((best_an + error) >= MassAttenuation::sm_max_xs_atomic_number)
              || ((best_an - error) <= MassAttenuation::sm_min_xs_atomic_number) )
          {
            error = std::max( error, static_cast<double>(upper_an - best_an) );
            error = std::max( error, static_cast<double>(best_an - lower_an) );
          }

          an_scan_errors[an_index] = std::max( 1.0, error );
        }// end lock on best_an_mutex

        // The scanned AN keeps its scan value; drop it from the final varied set
        final_var_indices.erase( std::remove( begin(final_var_indices), end(final_var_indices), an_index ),
                                 end(final_var_indices) );
      }//for( const size_t an_index : fit_generic_an_indices )

      // Final solve from the best point found (cheap - already at/near the minimum),
      //  to get the covariance for the non-scanned parameters
      if( final_var_indices.empty() )
      {
        fit_full = best_full;
        var_errors.clear();
        results->chi2 = best_chi2;
      }else
      {
        const double chi2 = run_iterated_gls_solve( chi2Fcn, par_defs, best_full, final_var_indices,
                                             observed, observed_uncert, fit_full, &var_errors,
                                             &cov_errmsg, &num_evals, &conv_msg,
                                             /*use_recovery=*/false );
        // Report the cost of the parameters we are actually returning (fit_full); the final
        //  solve restarts from best_full so this is normally == best_chi2, but using it keeps
        //  results->chi2 consistent with the reported parameters and per-peak residuals.
        results->chi2 = chi2;
      }
    }//if( fit_generic_an_indices.empty() ) / else

    // CASCADE SCATTER REFRESH.  The single-scatter correction of the cascade partner totals is held
    //  constant through each solve (CascadeScatterModel.h), at the geometry it was computed for - the
    //  start.  Recompute it at the answer, and if it moved re-solve from there with it; it follows the
    //  geometry slowly, so one refresh is the norm.  (An activity-only fit leaves the geometry, so the
    //  memoised correction comes back unchanged and nothing is re-solved.)
    for( int refresh = 0; (refresh < 2) && !final_var_indices.empty()
         && (chi2Fcn->currentCancelStatus() == CalcStatus::NotCanceled); ++refresh )
    {
      // A refresh not followed by a successful re-solve puts the previous correction back, so
      //  results->chi2 and the uncertainty evaluations below use the one fit_full was solved with.
      const shared_ptr<const CascadeScatterModel::Correction> solved_with = chi2Fcn->cascadeScatterCorrection();
      const double change = chi2Fcn->refreshCascadeScatterCorrection( fit_full );
      if( !(change > 0.005) )
      {
        chi2Fcn->adoptCascadeScatterCorrection( solved_with );
        break;
      }

      vector<double> refreshed_full, refreshed_errors;
      string refreshed_cov_errmsg, refreshed_conv_msg;
      try
      {
        const double chi2 = run_iterated_gls_solve( chi2Fcn, par_defs, fit_full, final_var_indices,
                                                    observed, observed_uncert, refreshed_full,
                                                    &refreshed_errors, &refreshed_cov_errmsg, &num_evals,
                                                    &refreshed_conv_msg, /*use_recovery=*/false );
        fit_full = refreshed_full;
        var_errors = refreshed_errors;
        cov_errmsg = refreshed_cov_errmsg;
        conv_msg = refreshed_conv_msg;
        results->chi2 = chi2;
      }catch( std::exception & )
      {
        chi2Fcn->adoptCascadeScatterCorrection( solved_with );
        break;   //the answer stands, with the correction it was solved with
      }
    }//for( refresh the cascade scatter correction )

    // The parameter search is done; the evaluations below are for the uncertainties (some with
    //  perturbed observed counts), so must not become the best-so-far answer.
    if( gui_progress_info )
      gui_progress_info->freeze_best();

    // If the fit was cancelled or timed out, the solves returned early - reuse the
    //  CancelException handling for reporting.
    const CalcStatus cancel_status = chi2Fcn->currentCancelStatus();
    if( cancel_status != CalcStatus::NotCanceled )
      throw ShieldingSourceChi2Fcn::CancelException( cancel_status );

    // Assemble the full-layout error vector: covariance errors for the varied
    //  parameters, scan-profile errors for scanned ANs, zero for constants.
    vector<double> errors( initial_full.size(), 0.0 );
    if( var_errors.size() == final_var_indices.size() )
    {
      for( size_t i = 0; i < final_var_indices.size(); ++i )
        errors[final_var_indices[i]] = var_errors[i];
    }
    for( const auto &index_error : an_scan_errors )
      errors[index_error.first] = index_error.second;

    // The statistics-only parameter uncertainties at the final parameters - both marginal, and with
    //  the other parameters held fixed - so the reports can break the activity uncertainties into
    //  their parts.  Done for every DRF-uncertainty method (for Likelihood it is the only way to
    //  separate out the efficiency part); costs about one extra Jacobian evaluation.
    vector<double> stat_errors, stat_errors_fixed;
    if( !final_var_indices.empty() && (var_errors.size() == final_var_indices.size()) )
    {
      vector<double> var_stat_errors, var_stat_errors_fixed;
      if( stat_only_param_errors_at( chi2Fcn, par_defs, fit_full, final_var_indices, observed,
                                     observed_uncert, var_stat_errors, var_stat_errors_fixed, nullptr ) )
      {
        stat_errors.assign( initial_full.size(), 0.0 );
        stat_errors_fixed.assign( initial_full.size(), 0.0 );
        for( size_t i = 0; i < final_var_indices.size(); ++i )
        {
          stat_errors[final_var_indices[i]] = var_stat_errors[i];
          stat_errors_fixed[final_var_indices[i]] = var_stat_errors_fixed[i];
        }

        // Scanned ANs keep their chi2-profile errors (statistics-only, unless Likelihood)
        for( const auto &index_error : an_scan_errors )
          stat_errors[index_error.first] = index_error.second;

        // Without Likelihood, the fits own uncertainties are already statistics-only; use them
        //  exactly, so the efficiency part (or lack of one) is not muddied by numerical noise.
        if( chi2Fcn->options().drf_uncert_method != DrfUncertaintyMethod::Likelihood )
          stat_errors = errors;

#if( PERFORM_DEVELOPER_CHECKS )
        // Without Likelihood, the fits own uncertainties are statistics-only, so should agree.
        if( chi2Fcn->options().drf_uncert_method != DrfUncertaintyMethod::Likelihood )
        {
          for( size_t i = 0; i < final_var_indices.size(); ++i )
          {
            const double fit_err = var_errors[i], stat_err = var_stat_errors[i];
            if( fabs(fit_err - stat_err) > 1.0E-3*std::max(fabs(fit_err), fabs(stat_err)) )
            {
              const string msg = "Statistics-only uncertainty of parameter "
                                 + par_defs[final_var_indices[i]].name + " is "
                                 + std::to_string(stat_err) + ", but the fit gave "
                                 + std::to_string(fit_err);
              log_developer_error( __func__, msg.c_str() );
            }
          }//for( loop over varied parameters )
        }//if( not Likelihood )
#endif
      }//if( computed statistics-only uncertainties )
    }//if( there are varied parameters with uncertainties )

    // WI-4 (state 2, ErrorPropagation): inflate the reported parameter uncertainties by the
    //  detector-efficiency band WITHOUT moving the central values - results->paramValues stays
    //  fit_full, so the answer is bit-identical to the None/statistics-only fit.  Numeric eigen-mode
    //  delta (sandwich) method: decompose the peak-space fractional efficiency covariance C into its
    //  orthonormal modes, take a symmetric central difference of the parameters along each mode
    //  (+/- sqrt(lambda_m)*v_m applied to the observed counts) via the SAME statistics-only WLS
    //  (run_ceres_solve whitens only in Likelihood, so these re-solves carry no efficiency term), and
    //  accumulate the parameter scatter
    //    V_extra = sum_m (dtheta_m)(dtheta_m)^T ~= J C J^T,  dtheta_m = 0.5*(theta_+m - theta_-m)
    //  to first order.  A rank-1 fully-correlated band sigma_f therefore maps ~1:1 onto activity
    //  (extra_sigma ~ sigma_f*theta), not sigma_f/sqrt(Npeaks).  Only the diagonal (paramErrors) is
    //  touched; scanned-AN and constant entries are left as-is.
    if( (chi2Fcn->options().drf_uncert_method == DrfUncertaintyMethod::ErrorPropagation)
        && !final_var_indices.empty() )
    {
      const vector<double> eff_cov = chi2Fcn->peakEffFracCovariance();
      const size_t n = observed.size();
      if( (n > 0) && (eff_cov.size() == n*n) )
      {
        try
        {
          Eigen::MatrixXd C( n, n );
          for( size_t r = 0; r < n; ++r )
            for( size_t c = 0; c < n; ++c )
              C(static_cast<Eigen::Index>(r), static_cast<Eigen::Index>(c)) = eff_cov[r*n + c];

          Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eig( C );
          if( eig.info() == Eigen::Success )
          {
            const Eigen::VectorXd &evals = eig.eigenvalues();     //ascending
            const Eigen::MatrixXd &evecs = eig.eigenvectors();    //column m <-> evals[m]

            double total_var = 0.0;
            for( Eigen::Index m = 0; m < evals.size(); ++m )
              total_var += std::max( 0.0, evals[m] );

            vector<double> extra_var( final_var_indices.size(), 0.0 );
            const size_t sm_max_delta_modes = 8;   //cost cap; a correlated band is ~rank 1
            size_t used_modes = 0;
            double captured = 0.0;

            //Largest eigenvalue first; take the top modes covering >=99% of the trace variance.
            for( Eigen::Index m = evals.size() - 1;
                 (m >= 0) && (used_modes < sm_max_delta_modes); --m )
            {
              const double lambda = evals[m];
              if( lambda <= 1.0e-12*std::max(1.0,total_var) )
                break;   //remaining (smaller) modes are negligible / non-positive
              if( (total_var > 0.0) && (captured >= 0.99*total_var) )
                break;   //already covered enough of the variance

              // Perturb observed counts along this mode and re-solve the stat-only WLS.  A (1+delta_i)
              //  efficiency scaling at peak i maps exactly onto observed_i -> observed_i/(1+delta_i)
              //  (uncertainty scaled the same way, so both sides of the residual divide by 1+delta_i).
              //  We take a SYMMETRIC central difference (+delta and -delta): the response A(delta) is
              //  convex, so a one-sided step o/(1+delta) samples the secant and under-reports the slope
              //  by ~1/(1+sigma_f) (e.g. a 10% band would give 9.1%, anti-conservatively), whereas the
              //  centered estimate cancels that leading curvature and recovers the delta-method target
              //  extra_sigma ~ sigma_f*theta.  Each side is usable only where its per-peak scale factor
              //  stays safely positive; if one side is unusable we fall back to a one-sided difference.
              const double sqrt_lambda = std::sqrt( lambda );
              vector<double> obs_plus = observed, unc_plus = observed_uncert;
              vector<double> obs_minus = observed, unc_minus = observed_uncert;
              bool plus_ok = true, minus_ok = true;
              for( size_t i = 0; i < n; ++i )
              {
                const double di = sqrt_lambda*evecs(static_cast<Eigen::Index>(i),m);
                const double denom_plus = 1.0 + di, denom_minus = 1.0 - di;
                if( denom_plus <= 1.0e-3 )    //band wider than ~100% at this peak
                  plus_ok = false;
                else { obs_plus[i]  = observed[i]/denom_plus;   unc_plus[i]  = observed_uncert[i]/denom_plus; }
                if( denom_minus <= 1.0e-3 )
                  minus_ok = false;
                else { obs_minus[i] = observed[i]/denom_minus;  unc_minus[i] = observed_uncert[i]/denom_minus; }
              }//for( each peak )

              if( !plus_ok && !minus_ok )
                continue;

              try
              {
                vector<double> plus_full, minus_full;
                if( plus_ok )
                  run_ceres_solve( chi2Fcn, par_defs, fit_full, final_var_indices,
                                   obs_plus, unc_plus, plus_full,
                                   nullptr, nullptr, &num_evals, nullptr, nullptr );
                if( minus_ok )
                  run_ceres_solve( chi2Fcn, par_defs, fit_full, final_var_indices,
                                   obs_minus, unc_minus, minus_full,
                                   nullptr, nullptr, &num_evals, nullptr, nullptr );

                const bool have_plus = (plus_full.size() == fit_full.size());
                const bool have_minus = (minus_full.size() == fit_full.size());
                if( have_plus || have_minus )
                {
                  for( size_t i = 0; i < final_var_indices.size(); ++i )
                  {
                    const size_t idx = final_var_indices[i];
                    double d;
                    if( have_plus && have_minus )
                      d = 0.5*(plus_full[idx] - minus_full[idx]);   //centered: cancels leading curvature
                    else if( have_plus )
                      d = plus_full[idx] - fit_full[idx];           //fallback: one-sided (+)
                    else
                      d = fit_full[idx] - minus_full[idx];          //fallback: one-sided (-)
                    extra_var[i] += d*d;
                  }
                  captured += lambda;
                  ++used_modes;
                }
              }catch( std::exception & )
              {
                //A failed mode is simply skipped - it just omits that (small) contribution.
              }

              if( chi2Fcn->currentCancelStatus()
                  != GammaInteractionCalc::ShieldingSourceChi2Fcn::CalcStatus::NotCanceled )
                break;
            }//for( each eigenmode, largest first )

            for( size_t i = 0; i < final_var_indices.size(); ++i )
            {
              const size_t idx = final_var_indices[i];
              errors[idx] = std::sqrt( errors[idx]*errors[idx] + extra_var[i] );
            }
          }//if( eigensolver succeeded )
        }catch( std::exception & )
        {
          //Any failure leaves the statistics-only errors untouched (conservative).
        }
      }//if( covariance is square and non-empty )
    }//if( ErrorPropagation && have varied params )

    // The WI-4 re-solves above break out of their mode loop on cancel/timeout rather than throwing
    //  (a throw there would be swallowed by the loop's own catch(std::exception&), since
    //  CancelException derives from std::exception).  Re-check here, outside that block, so a cancel
    //  surfaces as the proper FitStatus instead of a Final result carrying half-applied widening.
    const CalcStatus post_widen_cancel = chi2Fcn->currentCancelStatus();
    if( post_widen_cancel != CalcStatus::NotCanceled )
      throw ShieldingSourceChi2Fcn::CancelException( post_widen_cancel );

    std::lock_guard<std::mutex> lock( results->m_mutex );

    if( !cov_errmsg.empty() )
      results->errormsgs.push_back( cov_errmsg );
    if( !conv_msg.empty() )
      results->errormsgs.push_back( conv_msg );

    const unsigned int num_fit_pars = static_cast<unsigned int>( num_var_params );
    const unsigned int ndof = (num_fit_pars > chi2Fcn->peaks().size())
                  ? static_cast<unsigned int>(0)
                  : static_cast<unsigned int>(chi2Fcn->peaks().size() - num_fit_pars);

    results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::Final;
    results->paramValues = fit_full;
    results->paramErrors = errors;
    results->paramErrorsStatOnly = stat_errors;
    results->paramErrorsStatFixedOthers = stat_errors_fixed;
    results->num_fcn_calls = static_cast<int>( num_evals );
    results->numDOF = ndof;
    results->numFitParameters = num_fit_pars;

    fill_fit_results( chi2Fcn, fit_full, errors, results );
  }catch( GammaInteractionCalc::ShieldingSourceChi2Fcn::CancelException &e )
  {
    std::lock_guard<std::mutex> lock( results->m_mutex );

    switch( e.m_code )
    {
      case CalcStatus::UserCanceled:
        results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::UserCancelled;
        results->errormsgs.push_back( "User canceled fit." );
        break;

      case CalcStatus::Timeout:
        results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::TimedOut;
        results->errormsgs.push_back( "Fit took to long." );

        if( gui_progress_info )
        {
          results->num_fcn_calls = static_cast<int>( gui_progress_info->numFunctionCallsSoFar() );
          results->chi2 = gui_progress_info->bestChi2SoFar();
          results->paramValues = gui_progress_info->bestParametersSoFar();
          results->paramErrors.clear();
        }//if( gui_progress_info )
        break;

      case CalcStatus::CanceledNoUpdate:
        update_gui = false;
        break;

      default:
        results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::InvalidOther;
        results->errormsgs.push_back( "Fit not performed: " + string(e.what()) );
        break;
    }//switch( e.m_code )
  }catch( exception &e )
  {
    std::lock_guard<std::mutex> lock( results->m_mutex );
    results->successful = ShieldingSourceFitCalc::ModelFitResults::FitStatus::InvalidOther;
    results->errormsgs.push_back( "Fit not performed: " + string(e.what()) );
  }// try / catch

  chi2Fcn->fittingIsFinished();

  if( finished_fcn && update_gui )
  {
    Wt::WApplication *app = Wt::WApplication::instance();
    if( wtsession.empty() || (app && (app->sessionId() == wtsession)) )
      finished_fcn();
    else
      Wt::WServer::instance()->post( wtsession, finished_fcn );
  }//if( finished_fcn )
}//void fit_model(...)




const SandiaDecay::Nuclide *age_definer( const SourceFitDef &src )
{
  return src.ageDefiningNuc ? src.ageDefiningNuc : src.nuclide;
}


void reassign_age_definers( std::vector<SourceFitDef> &sources, const std::vector<SourceFitDef> &previous )
{
  const auto find_src = []( const std::vector<SourceFitDef> &srcs, const SandiaDecay::Nuclide * const nuc ) -> const SourceFitDef * {
    for( const SourceFitDef &src : srcs )
    {
      if( src.nuclide == nuc )
        return &src;
    }
    return nullptr;
  };

  for( SourceFitDef &src : sources )
  {
    // Usually the definer defines its own age; if not, follow to the one that does (limited, in case of a loop)
    const SandiaDecay::Nuclide *definer = src.nuclide;
    const SourceFitDef *def_src = &src;
    for( size_t i = 0; def_src && (age_definer(*def_src) != def_src->nuclide) && (i < sources.size()); ++i )
    {
      definer = age_definer( *def_src );
      def_src = find_src( sources, definer );
    }

    if( def_src && (age_definer(*def_src) == def_src->nuclide) )
    {
      if( def_src != &src )
        src.ageDefiningNuc = def_src->nuclide;
      continue;
    }

    if( PeakDef::ageSetNotAllowed( src.nuclide ) )
    {
      src.ageDefiningNuc = nullptr;
      continue;
    }

    const SourceFitDef * const missing = def_src ? nullptr : find_src( previous, definer );
    if( missing )
    {
      src.age = missing->age;
      src.fitAge = missing->fitAge;
      src.ageUncertainty = missing->ageUncertainty;
      src.ageLowerLimit = missing->ageLowerLimit;
    }

    for( SourceFitDef &other : sources )
    {
      if( other.ageDefiningNuc == definer )
        other.ageDefiningNuc = src.nuclide;
    }
    src.ageDefiningNuc = nullptr;
  }//for( SourceFitDef &src : sources )
}//reassign_age_definers(...)


AgeSensitivity::AgeConstraint shared_age_constraint( const SandiaDecay::Nuclide *definer,
                                                     const std::vector<SourceFitDef> &sources,
                                                     const std::vector<const PeakDef *> &peaks,
                                                     const double cluster_sigma,
                                                     const double max_age )
{
  vector<AgeSensitivity::GroupMember> members;
  double gate_lo = std::numeric_limits<double>::infinity();

  for( const SourceFitDef &src : sources )
  {
    if( !src.nuclide || !definer || (age_definer(src) != definer) )
      continue;

    AgeSensitivity::GroupMember member;
    member.nuclide = src.nuclide;
    // Only a point source of fixed activity has its activity known independent of the peaks
    member.activity_profiled = (src.fitActivity || (src.sourceType != ModelSourceType::Point));

    for( const PeakDef *peak : peaks )
    {
      if( !peak || !peak->useForShieldingSourceFit() || (peak->parentNuclide() != src.nuclide) )
        continue;

      AgeSensitivity::PeakInput input;
      try
      {
        input.energy = peak->gammaParticleEnergy();
      }catch( std::exception & )
      {
        input.energy = peak->mean();
      }

      // Same windows `ShieldingSourceChi2Fcn::observedPeakEnergyWidths(...)` uses
      const double sigma = peak->gausPeak() ? peak->sigma() : 0.25*peak->roiWidth();
      input.half_width = (cluster_sigma > 0.0) ? cluster_sigma*sigma : 0.0;

      const double area = peak->peakArea(), area_uncert = peak->peakAreaUncert();
      input.weight = (area_uncert > 0.0) ? (area*area)/(area_uncert*area_uncert) : std::max( area, 0.0 );

      const SandiaDecay::Transition * const trans = peak->nuclearTransition();
      input.emitter = (trans && trans->parent) ? trans->parent : src.nuclide;
      member.peaks.push_back( input );
    }//for( const PeakDef *peak : peaks )

    gate_lo = std::min( gate_lo, AgeSensitivity::gate_low_age( src.nuclide, src.age ) );
    members.push_back( std::move(member) );
  }//for( const SourceFitDef &src : sources )

  const double gate_hi = (max_age > 0.0) ? max_age : std::numeric_limits<double>::infinity();

  return AgeSensitivity::age_constraint( members, gate_lo, gate_hi );
}//shared_age_constraint(...)


std::vector<std::string> sanitize_age_fits( std::vector<SourceFitDef> &sources,
                                            const std::vector<const PeakDef *> &peaks,
                                            const double cluster_sigma )
{
  vector<string> notes;

  // Nuclides whose spectrum doesn't change with age all use one fixed age, whatever was entered.  If one
  //  defines the age of others (ex., from an older saved state), those keep the age, and fit flag, it had.
  for( SourceFitDef &src : sources )
  {
    if( !src.nuclide || !PeakDef::ageSetNotAllowed( src.nuclide ) )
      continue;

    const SandiaDecay::Nuclide * const old_definer = src.nuclide;
    SourceFitDef *new_definer = nullptr;
    for( SourceFitDef &other : sources )
    {
      if( (&other == &src) || (other.ageDefiningNuc != old_definer) )
        continue;
      if( !new_definer )
      {
        new_definer = &other;
        other.ageDefiningNuc = nullptr;
        other.age = src.age;
        other.fitAge = src.fitAge;
      }else
      {
        other.ageDefiningNuc = new_definer->nuclide;
      }
    }//for( SourceFitDef &other : sources )

    src.age = AgeSensitivity::fixed_age( old_definer );
    src.fitAge = false;
    src.ageDefiningNuc = nullptr;
  }//for( SourceFitDef &src : sources )

  for( SourceFitDef &definer_src : sources )
  {
    if( !definer_src.nuclide || !definer_src.fitAge || (age_definer(definer_src) != definer_src.nuclide) )
      continue;

    const SandiaDecay::Nuclide * const old_definer = definer_src.nuclide;

    // If the defining nuclide's age can't be set, hand the group's age to a member whose age can
    if( PeakDef::ageFitNotAllowed( old_definer ) )
    {
      SourceFitDef *new_definer = nullptr;
      for( SourceFitDef &src : sources )
      {
        if( !new_definer && src.nuclide && (src.ageDefiningNuc == old_definer)
           && !PeakDef::ageFitNotAllowed( src.nuclide ) )
          new_definer = &src;
      }

      if( new_definer )
      {
        const SandiaDecay::Nuclide * const new_nuc = new_definer->nuclide;
        for( SourceFitDef &src : sources )
        {
          if( src.ageDefiningNuc == old_definer )
            src.ageDefiningNuc = new_nuc;
        }
        new_definer->ageDefiningNuc = nullptr;
        new_definer->fitAge = true;
        new_definer->age = definer_src.age;
        definer_src.ageDefiningNuc = new_nuc;
        definer_src.fitAge = false;

        notes.push_back( "The shared age of " + old_definer->symbol + " and " + new_nuc->symbol
                         + " is fit using " + new_nuc->symbol + ", as the " + old_definer->symbol
                         + " spectrum does not change with age." );
      }//if( new_definer )
    }//if( PeakDef::ageFitNotAllowed( old_definer ) )
  }//for( SourceFitDef &definer_src : sources )

  for( SourceFitDef &src : sources )
  {
    if( !src.nuclide || !src.fitAge || (age_definer(src) != src.nuclide) )
      continue;

    const AgeSensitivity::AgeConstraint constraint
                      = shared_age_constraint( src.nuclide, sources, peaks, cluster_sigma, -1.0 );

    if( constraint.no_sensitivity || constraint.structurally_degenerate )
    {
      const SandiaDecay::Nuclide * const definer = src.nuclide;
      for( SourceFitDef &other : sources )
      {
        if( age_definer(other) == definer )  //`src`, and those that share its age
          other.fitAge = false;
      }
      if( constraint.no_sensitivity )
        notes.push_back( "The age of " + src.nuclide->symbol + " was not fit: its spectrum does not"
                         " change with age." );
      else
        notes.push_back( "The age of " + src.nuclide->symbol + " was not fit: the peaks used all"
                         " change with age in the same way, so age can not be told apart from activity;"
                         " a peak from a nuclide not in equilibrium with the others is needed." );
    }else if( !constraint.constrainable )
    {
      notes.push_back( "The " + src.nuclide->symbol + " peaks whose intensity depends on age are not"
                       " statistically significant enough to determine the age well." );
    }
  }//for( SourceFitDef &src : sources )

  return notes;
}//sanitize_age_fits(...)


}//namespace ShieldingSourceFitCalc
