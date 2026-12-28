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
#include <map>
#include <set>
#include <tuple>
#include <limits>
#include <string>
#include <vector>
#include <memory>
#include <atomic>
#include <thread>
#include <algorithm>
#include <assert.h>
#include <iostream> //for cout, only for debug
#include <cstring>
#include <stdexcept>

#include <Wt/Utils.h>

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/SpecUtilsAsync.h"
#include "SpecUtils/SpecFile.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/MaterialDB.h"
#include "InterSpec/RelActCalc.h"
#include "InterSpec/PeakDef.h"
#include "InterSpec/PeakFit.h"
#include "InterSpec/XmlUtils.hpp"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/DecayDataBaseServer.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"

#include "InterSpec/RelActCalc_imp.hpp"
#include "InterSpec/PeakFit_imp.hpp"

using namespace std;

namespace 
{
  /** Make "Pu (plutonium)" into "Pu", for printing PhysicalModelShieldInput materials. */
  string cleanup_mat_name( const std::shared_ptr<const Material> &material )
  {
    assert( material );
    if( !material )
      return "null";
    
    string text = material->name;
    if( !material->description.empty() && (material->description.size() < material->name.size()) )
      text = material->description;
    
    size_t first = text.find('(');
    if( first != std::string::npos )
    {
      size_t second = text.find(')', first);
      if( second != std::string::npos )
        text.erase(first, second - first + 1);
    }
    
    SpecUtils::trim( text );
    return text;
  };//cleanup_mat_name(...)
}//namespace 

namespace RelActCalc
{
namespace
{
  /** Backing store for set_max_solve_threads(); 0 == "auto" (hardware concurrency). */
  std::atomic<unsigned> sm_max_solve_threads{ 0 };
}//namespace

void set_max_solve_threads( const unsigned num_threads )
{
  sm_max_solve_threads.store( num_threads );
}

unsigned max_solve_threads()
{
  const unsigned hw = std::max( 1u, std::thread::hardware_concurrency() );
  const unsigned cap = sm_max_solve_threads.load();
  return cap ? std::min( cap, hw ) : hw;
}

const double PhysicalModelShieldInput::sm_upper_allowed_areal_density_in_g_per_cm2 = 500.0;

const char *to_str( const RelEffEqnForm form )
{
  switch( form )
  {
    case RelEffEqnForm::LnX:    return "LnX";
    case RelEffEqnForm::LnY:    return "LnY";
    case RelEffEqnForm::LnXLnY: return "LnXLnY";
    case RelEffEqnForm::FramEmpirical: return "FRAM Empirical";
    case RelEffEqnForm::FramPhysicalModel: return "FRAM Physical";
      
  }
  
  assert( 0 );
  throw runtime_error( "to_str(RelEffEqnForm): invalid input" );
  return "";
}//to_str(...)


RelEffEqnForm rel_eff_eqn_form_from_str( const char *str )
{
  // Not sure of a good way to get a warning if we change RelEffEqnForm enum arbitrarily
  const RelEffEqnForm eqn_forms[] = {
    RelEffEqnForm::LnX,
    RelEffEqnForm::LnY,
    RelEffEqnForm::LnXLnY,
    RelEffEqnForm::FramEmpirical,
    RelEffEqnForm::FramPhysicalModel
  };
  
  for( const RelEffEqnForm eqn : eqn_forms )
  {
    const char *this_eqn_str = to_str( eqn );
    if( SpecUtils::iequals_ascii( this_eqn_str, str ) )
      return eqn;
  }
  
  throw runtime_error( "String '" + std::string(str) + "' not a valid RelEffEqnForm" );
}//rel_eff_eqn_rorm_from_str(...)


const char *to_str( const PhysModelCorrFcn corr )
{
  switch( corr )
  {
    case PhysModelCorrFcn::None:      return "None";
    case PhysModelCorrFcn::Hoerl:     return "Hoerl";
    case PhysModelCorrFcn::Chebyshev: return "Chebyshev";
  }

  assert( 0 );
  throw runtime_error( "to_str(PhysModelCorrFcn): invalid input" );
  return "";
}//to_str( PhysModelCorrFcn )


PhysModelCorrFcn phys_model_corr_fcn_from_str( const char *str )
{
  const PhysModelCorrFcn corrs[] = {
    PhysModelCorrFcn::None, PhysModelCorrFcn::Hoerl, PhysModelCorrFcn::Chebyshev
  };

  for( const PhysModelCorrFcn corr : corrs )
  {
    if( SpecUtils::iequals_ascii( to_str(corr), str ) )
      return corr;
  }

  throw runtime_error( "String '" + std::string(str) + "' not a valid PhysModelCorrFcn" );
}//phys_model_corr_fcn_from_str(...)


string rel_eff_eqn_text( const RelEffEqnForm eqn_form, const std::vector<double> &coefs )
{
  const size_t nsigfig = 5;
  string rel_eff_eqn_str;
  switch( eqn_form )
  {
    case RelActCalc::RelEffEqnForm::LnX:
    {
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        const auto val = coefs[i];
        if( i == 0 )
        {
          rel_eff_eqn_str += SpecUtils::printCompact(val,nsigfig);
        }else
        {
          rel_eff_eqn_str += (val < 0.0 ? " - " : " + " )
                             +  SpecUtils::printCompact(fabs(val),nsigfig)
                             + "*ln(x)^" + to_string(i);
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      break;
    }//case RelActCalc::RelEffEqnForm::LnX:
      
    case RelActCalc::RelEffEqnForm::LnY:
    {
      //y = exp( a + b*x + c/x + d/x^2 + e/x^3 + ... )
      rel_eff_eqn_str += "exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        const auto val = coefs[i];
        if( i == 0 )
        {
          rel_eff_eqn_str += SpecUtils::printCompact(val,nsigfig);
        }else
        {
          rel_eff_eqn_str += (val < 0.0 ? " - " : " + " )
                             + SpecUtils::printCompact(fabs(val),nsigfig);
          if( i == 1 )
            rel_eff_eqn_str += "*x";
          else if( i == 2 )
            rel_eff_eqn_str += "/x";
          else
            rel_eff_eqn_str += "/x^" +  to_string( i - 1 );
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      rel_eff_eqn_str += " )";
      
      break;
    }//case RelActCalc::RelEffEqnForm::LnY:
      
    case RelActCalc::RelEffEqnForm::LnXLnY:
    {
      rel_eff_eqn_str += "exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        const auto val = coefs[i];
        if( i == 0 )
        {
          rel_eff_eqn_str += to_string(val);
        }else
        {
          rel_eff_eqn_str += (val < 0.0 ? " - " : " + " )
                             + SpecUtils::printCompact(fabs(val),nsigfig)
                             + "*ln(x)^" + to_string(i);
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      rel_eff_eqn_str += " )";
      break;
    }//case RelActCalc::RelEffEqnForm::LnXLnY:
      
    case RelActCalc::RelEffEqnForm::FramEmpirical:
    {
      rel_eff_eqn_str += "exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        const auto val = coefs[i];
        if( i == 0 )
        {
          rel_eff_eqn_str += SpecUtils::printCompact(val,nsigfig);
        }else if( i == 1 )
        {
          rel_eff_eqn_str += (val < 0.0 ? " - " : " + " )
                             + SpecUtils::printCompact(fabs(val),nsigfig) + "/(x*x)";
        }else
        {
          rel_eff_eqn_str += (val < 0.0 ? " - " : " + " )
                             + SpecUtils::printCompact(fabs(val),nsigfig)
                             + "*ln(x)^" + to_string(i-1);
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      rel_eff_eqn_str += " )";
      
      break;
    }//case RelActCalc::RelEffEqnForm::FramEmpirical:
      
    case RelActCalc::RelEffEqnForm::FramPhysicalModel:
      throw runtime_error( "rel_eff_eqn_text: can not be called for FramPhysicalModel" );
  }//switch( answer.m_eqn_form )
  
  return rel_eff_eqn_str;
}//rel_eff_eqn_text(...)


std::string rel_eff_eqn_js_function( const RelEffEqnForm eqn_form, const std::vector<double> &coefs )
{
  string rel_eff_fcn;
  rel_eff_fcn = "function(x){ return ";
  switch( eqn_form )
  {
    case RelActCalc::RelEffEqnForm::LnX:
    {
      //y = a + b*ln(x) + c*(ln(x))^2 + d*(ln(x))^3 + ...
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        if( i == 0 )
          rel_eff_fcn += to_string(coefs[i]);
        else if( i == 1 )
          rel_eff_fcn += " + " + to_string(coefs[i]) + "*Math.log(x)";
        else
          rel_eff_fcn += " + " + to_string(coefs[i]) + "*Math.pow( Math.log(x), " + to_string(i) + " )";
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      break;
    }//case RelActCalc::RelEffEqnForm::LnX:
      
    case RelActCalc::RelEffEqnForm::LnY:
    {
      //y = exp( a + b*x + c/x + d/x^2 + e/x^3 + ... )
      rel_eff_fcn += "Math.exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        rel_eff_fcn += (i ? " + " : "") + to_string(coefs[i]);
        if( i == 1 )
          rel_eff_fcn += "*x";
        else if( i > 1 )
          rel_eff_fcn += "/Math.pow(x," + to_string(i-1) + ")";
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      rel_eff_fcn += " )";
      break;
    }//case RelActCalc::RelEffEqnForm::LnY:
      
    case RelActCalc::RelEffEqnForm::LnXLnY:
    {
      //y = exp(a  + b*(lnx) + c*(lnx)^2 + d*(lnx)^3 + ... )
      
      rel_eff_fcn += "Math.exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      rel_eff_fcn += (i ? " + " : "") + to_string(coefs[i]) + "*Math.pow( Math.log(x), " + to_string(i) + " )";
      
      rel_eff_fcn += " )";
      break;
    }//case RelActCalc::RelEffEqnForm::LnXLnY:
      
    case RelActCalc::RelEffEqnForm::FramEmpirical:
    {
      rel_eff_fcn += "Math.exp( ";
      
      for( size_t i = 0; i < coefs.size(); ++i )
      {
        rel_eff_fcn += (i ? " + " : "") + to_string(coefs[i]);
        if( i == 1 )
          rel_eff_fcn += "/(x*x)";
        else if( i > 1 )
          rel_eff_fcn += "*Math.pow( Math.log(x)," + to_string(i-1) + ")";
      }
      
      rel_eff_fcn += " )";
      break;
      
    case RelActCalc::RelEffEqnForm::FramPhysicalModel:
      throw runtime_error( "rel_eff_eqn_js_function: can not be called for FramPhysicalModel" );
    }//case RelActCalc::RelEffEqnForm::FramEmpirical:
  }//switch( answer.m_eqn_form )
  
  rel_eff_fcn += "; }";
  
  return rel_eff_fcn;
}//rel_eff_eqn_js_function(...);


double eval_eqn( const double energy, const RelEffEqnForm eqn_form, const vector<double> &coeffs )
{
  // `&(coeffs[0])` would be UB on an empty vector, and an equation with no coefficients is
  //  meaningless anyway.
  if( coeffs.empty() )
    throw runtime_error( "eval_eqn: no relative efficiency coefficients provided." );

  return eval_eqn( energy, eqn_form, &(coeffs[0]), coeffs.size() );
}


double eval_eqn( const double energy, const RelEffEqnForm eqn_form,
                const double * const coeffs, const size_t num_coefs )
{
  return RelActCalc::eval_eqn_imp<double>( energy, eqn_form, coeffs, num_coefs );
}//eval_eqn(...)


#ifndef NDEBUG
/** Rounding bound for a floating-point quadratic form sum_ij g_i C_ij g_j, given the
 absolute-value form sum_ij |g_i C_ij g_j|.

 Higham, "Accuracy and Stability of Numerical Algorithms", 2nd ed., sec. 3.5: the error scales with
 the absolute-value form, not with the result.  These sums are taken in the legacy monomial basis,
 which cancels heavily, so a sum whose true value is near zero can legitimately land slightly
 negative - most sharply when the caller evaluates near a point the fit's gauge pinned exactly (see
 RelActAutoSolution::relative_efficiency_with_uncert()).
 */
double quad_form_roundoff( const size_t num_coefficients, const double abs_form )
{
  const double n = static_cast<double>( num_coefficients );
  return (n*n + n)*0.5*std::numeric_limits<double>::epsilon()*abs_form;
}//quad_form_roundoff(...)
#endif //NDEBUG


double eval_eqn_uncertainty( const double energy, const RelEffEqnForm eqn_form,
                            const std::vector<double> &coefs,
                            const std::vector<std::vector<double>> &covariance )
{
  if( covariance.empty() )
    throw runtime_error( "eval_eqn_uncertainty: empty coefficients passed in." );
  
  switch( eqn_form )
  {
    case RelEffEqnForm::LnX:
    {
      // y = a + b*ln(x) + c*(ln(x))^2 + d*(ln(x))^3 + ...
      const double log_energy = std::log(energy);
      
      double uncert_sq = 0.0;
#ifndef NDEBUG
      double abs_form = 0.0;
#endif
      
      for( size_t i = 0; i < covariance.size(); ++i )
      {
        assert( covariance[i].size() == covariance.size() );
        if( covariance[i].size() != covariance.size() )  //JIC for release builds
          throw runtime_error( "eval_eqn_uncertainty: covariance not a square matrix." );
        
        for( size_t j = 0; j < covariance.size(); ++j )
        {
          const double term = std::pow(log_energy,1.0*i) * covariance[i][j] * std::pow(log_energy,1.0*j);
          uncert_sq += term;
#ifndef NDEBUG
          abs_form += std::fabs(term);
#endif
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      assert( uncert_sq >= -quad_form_roundoff(covariance.size(), abs_form) );

      // Clamp tiny negatives from numerical noise so we never return NaN in release builds.
      return std::sqrt( std::max(0.0, uncert_sq) );
    }//case RelEffEqnForm::LnX:
      
      
    case RelEffEqnForm::LnY:
    {
      // y = exp( a + b*x + c/x + d/x^2 + e/x^3 + ... )
      const double eval_val = eval_eqn( energy, eqn_form, coefs );
      
      const auto eval_term_log = [energy]( const size_t order ) -> double {
        switch( order )
        {
          case 0:  return 1.0;
          case 1:  return energy;
          default:
            break;
        }//switch( order )
        
        return std::pow( energy, 1.0 - order );
      };//eval_term_log
      
      double log_uncert_sq = 0.0;
#ifndef NDEBUG
      double abs_form = 0.0;
#endif
      
      for( size_t i = 0; i < covariance.size(); ++i )
      {
        assert( covariance[i].size() == covariance.size() );
        if( covariance[i].size() != covariance.size() )  //JIC for release builds
          throw runtime_error( "eval_eqn_uncertainty: covariance not a square matrix." );
        
        for( size_t j = 0; j < covariance.size(); ++j )
        {
          const double term = eval_term_log(i) * covariance[i][j] * eval_term_log(j);
          log_uncert_sq += term;
#ifndef NDEBUG
          abs_form += std::fabs(term);
#endif
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      assert( log_uncert_sq >= -quad_form_roundoff(covariance.size(), abs_form) );

      return eval_val * std::sqrt( std::max(0.0, log_uncert_sq) );
    }//case RelEffEqnForm::LnY:
      
    case RelEffEqnForm::LnXLnY:
    {
      // y = exp(a  + b*(lnx) + c*(lnx)^2 + d*(lnx)^3 + ... )
      const double log_energy = std::log(energy);
      const double eval_val = eval_eqn( energy, eqn_form, coefs );
      
      double log_uncert_sq = 0.0;
#ifndef NDEBUG
      double abs_form = 0.0;
#endif
      
      for( size_t i = 0; i < covariance.size(); ++i )
      {
        assert( covariance[i].size() == covariance.size() );
        if( covariance[i].size() != covariance.size() )  //JIC for release builds
          throw runtime_error( "eval_eqn_uncertainty: covariance not a square matrix." );
        
        for( size_t j = 0; j < covariance.size(); ++j )
        {
          const double term = std::pow(log_energy,1.0*i) * covariance[i][j] * std::pow(log_energy,1.0*j);
          log_uncert_sq += term;
#ifndef NDEBUG
          abs_form += std::fabs(term);
#endif
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      assert( log_uncert_sq >= -quad_form_roundoff(covariance.size(), abs_form) );

      return eval_val * std::sqrt( std::max(0.0, log_uncert_sq) );
    }//case RelEffEqnForm::LnXLnY:
      
    case RelEffEqnForm::FramEmpirical:
    {
      // y = exp( a + b/x^2 + c*(lnx) + d*(lnx)^2 + e*(lnx)^3 )
      const double log_energy = std::log(energy);
      const double eval_val = eval_eqn( energy, eqn_form, coefs );
      
      double log_uncert_sq = 0.0;
#ifndef NDEBUG
      double abs_form = 0.0;
#endif
      
      for( size_t i = 0; i < covariance.size(); ++i )
      {
        assert( covariance[i].size() == covariance.size() );
        if( covariance[i].size() != covariance.size() )  //JIC for release builds
          throw runtime_error( "eval_eqn_uncertainty: covariance not a square matrix." );
        
        double i_component = 0.0;
        switch( i )
        {
          case 0:  i_component = 1.0;  break;
          case 1:  i_component = 1.0 / (energy*energy); break;
          default: i_component = std::pow(log_energy, i - 1.0); break;
        }//switch( i )
        
        for( size_t j = 0; j < covariance.size(); ++j )
        {
          double j_component = 0.0;
          switch( j )
          {
            case 0:  j_component = 1.0;  break;
            case 1:  j_component = 1.0 / (energy*energy); break;
            default: j_component = std::pow(log_energy, j - 1.0); break;
          }//switch( i )
          
          const double term = i_component * covariance[i][j] * j_component;
          log_uncert_sq += term;
#ifndef NDEBUG
          abs_form += std::fabs(term);
#endif
        }
      }//for( size_t i = 0; i < coefs.size(); ++i )
      
      assert( log_uncert_sq >= -quad_form_roundoff(covariance.size(), abs_form) );

      return eval_val * std::sqrt( std::max(0.0, log_uncert_sq) );
    }//case RelEffEqnForm::FramEmpirical:
      
    case RelEffEqnForm::FramPhysicalModel:
      assert( 0 );
      throw runtime_error( "RelActCalc::eval_eqn_uncertainty() can not be called for FramPhysicalModel." );
  }//switch( eqn_form )
  
  
  assert( 0 );   //shouldnt ever get here
  return -999.9; //avoid compiler warning
}//double eval_eqn_uncertainty(...)


const std::string &to_str( const PuCorrMethod method )
{
  const static std::string s_Bignan95_PWR{ "Bignan95_PWR" };
  const static std::string s_Bignan95_BWR{ "Bignan95_BWR" };
  const static std::string s_ByPu239Only{ "ByPu239Only" };
  const static std::string s_NotApplicable{ "NotApplicable" };
  
  switch( method )
  {
    case PuCorrMethod::Bignan95_PWR:  return s_Bignan95_PWR;
    case PuCorrMethod::Bignan95_BWR:  return s_Bignan95_BWR;
    case PuCorrMethod::ByPu239Only:   return s_ByPu239Only;
    case PuCorrMethod::NotApplicable: return s_NotApplicable;
  }//switch( method )
  
  assert( 0 );
  throw std::logic_error( "invalid PuCorrMethod" );
  
  return s_NotApplicable;
}//const std::string &to_str( const PuCorrMethod method )


const std::string &to_description( const PuCorrMethod method )
{
  const static std::string s_desc_Bignan95_PWR{ "By 238,239,240 ratio PWR" };
  const static std::string s_desc_Bignan95_BWR{ "By 238,239,240 ratio BWR" };
  const static std::string s_desc_ByPu239Only{ "By Pu239 Frac." };
  const static std::string s_desc_NotApplicable{ "None" };
  
  switch( method )
  {
    case PuCorrMethod::Bignan95_PWR:  return s_desc_Bignan95_PWR;
    case PuCorrMethod::Bignan95_BWR:  return s_desc_Bignan95_BWR;
    case PuCorrMethod::ByPu239Only:   return s_desc_ByPu239Only;
    case PuCorrMethod::NotApplicable: return s_desc_NotApplicable;
  }//switch( method )
  
  assert( 0 );
  throw std::logic_error( "invalid PuCorrMethod" );
  
  return s_desc_NotApplicable;
}



double mass_ratio_to_act_ratio( const SandiaDecay::Nuclide * const numerator_nuclide, 
                                const SandiaDecay::Nuclide * const denominator_nuclide, 
                                const double mass_ratio )
{
  assert( numerator_nuclide );
  assert( denominator_nuclide );
  assert( mass_ratio > 0.0 );
/*
Nuc1: 3 bq/g
Nuc2: 2 bq/g

constraining Nuc1, controlling Nuc2

want mass ratio 1:
  mass_ratio_to_act_ratio( Nuc1, Nuc2, 1 ) --> (3/2)*1 = 3/2 (3 bq Nuc1, 2 bq Nuc2)

want mass ratio 0.5:
  mass_ratio_to_act_ratio( Nuc1, Nuc2, 0.5 ) --> (3/2)*0.5 = 3/4 (3 bq Nuc1, 4 bq Nuc2 --> 1g Nuc1, 2g Nuc2)
*/

  const double num_act_per_g = numerator_nuclide->activityPerGram();
  const double denom_act_per_g = denominator_nuclide->activityPerGram();
  const double act_ratio = mass_ratio * num_act_per_g / denom_act_per_g;

  return act_ratio;
}

void PhysicalModelShieldInput::check_valid() const
{
  const PhysicalModelShieldInput &input = *this;
    
  double ad_gcm2 = input.areal_density / PhysicalUnits::g_per_cm2;
  const double ad_ll_gcm2 = input.lower_fit_areal_density / PhysicalUnits::g_per_cm2;
  double ad_ul_gcm2 = input.upper_fit_areal_density / PhysicalUnits::g_per_cm2;
  if( ad_ul_gcm2 == 0.0 )
    ad_ul_gcm2 = sm_upper_allowed_areal_density_in_g_per_cm2;
  
  if( input.fit_areal_density )
  {
    if( ad_gcm2 == 0.0 )
      ad_gcm2 = 0.5*(ad_ll_gcm2 + ad_ul_gcm2);
    
    if( ad_ul_gcm2 <= ad_ll_gcm2 )
      throw runtime_error( "PhysicalModelShieldInput: upper AD must be greater than lower AD." );
    
    if( (ad_gcm2 < ad_ll_gcm2) || (ad_gcm2 > ad_ul_gcm2) )
      throw runtime_error( "PhysicalModelShieldInput: starting AD must be within limits." );
  }//if( input.fit_areal_density )
  
  if( (ad_gcm2 < 0.0) || (ad_gcm2 > sm_upper_allowed_areal_density_in_g_per_cm2) )
    throw runtime_error( "PhysicalModelShieldInput: AD must be in range [0,500] g/cm2." );
  
  if( input.material )
  {
    if( input.atomic_number != 0.0 )
      throw runtime_error( "PhysicalModelShieldInput: when material is specified"
                          " the atomic number must be set to zero");
    if( input.fit_atomic_number )
      throw runtime_error( "PhysicalModelShieldInput: when material is specified, must set fit"
                          " atomic number to false." );
  }else
  {
    if( input.fit_atomic_number )
    {
      if( (input.atomic_number != 0.0)
         && ((input.atomic_number < 1.0) || (input.atomic_number > 98)) )
        throw runtime_error( "PhysicalModelShieldInput: atomic number must be in [1,98], or 0 when"
                            " fitting it." );
      
      if( (input.lower_fit_atomic_number != 0.0)
         && ((input.lower_fit_atomic_number < 1.0) || (input.lower_fit_atomic_number > 98)) )
        throw runtime_error( "PhysicalModelShieldInput: lower atomic number must be in [1,98]." );
      
      if( (input.upper_fit_atomic_number != 0.0)
         && ((input.upper_fit_atomic_number < 1.0) || (input.upper_fit_atomic_number > 98)) )
        throw runtime_error( "PhysicalModelShieldInput: upper atomic number must be in [1,98]." );
      
      if( (input.upper_fit_atomic_number <= input.lower_fit_atomic_number)
         && (input.upper_fit_atomic_number != 0.0) )
        throw runtime_error( "PhysicalModelShieldInput: upper atomic number must be greater than lower." );
    }else
    {
      if( (input.atomic_number < 1.0) || (input.atomic_number > 98) )
        throw runtime_error( "PhysicalModelShieldInput: invalid atomic number; must be in [1,98]" );
    }
  }//if( input.material ) / else.
    
};//PhysicalModelShieldInput::check_valid()


bool PhysicalModelShieldInput::operator==( const PhysicalModelShieldInput &rhs ) const
{
  return (atomic_number == rhs.atomic_number)
    && ((!material) == (!rhs.material))
    && (!material || (*material == *rhs.material))
    && (areal_density == rhs.areal_density)
    && (fit_atomic_number == rhs.fit_atomic_number)
    && (lower_fit_atomic_number == rhs.lower_fit_atomic_number)
    && (upper_fit_atomic_number == rhs.upper_fit_atomic_number)
    && (fit_areal_density == rhs.fit_areal_density)
    && (lower_fit_areal_density == rhs.lower_fit_areal_density)
    && (upper_fit_areal_density == rhs.upper_fit_areal_density)
    && (ad_bias == rhs.ad_bias);
}//bool PhysicalModelShieldInput::operator==( const PhysicalModelShieldInput &rhs ) const


bool PhysicalModelShieldInput::operator!=( const PhysicalModelShieldInput &rhs ) const
{
  return !( *this == rhs );
}//bool PhysicalModelShieldInput::operator!=( const PhysicalModelShieldInput &rhs ) const


#if( PERFORM_DEVELOPER_CHECKS )
void PhysicalModelShieldInput::equalEnough( const PhysicalModelShieldInput &lhs, const PhysicalModelShieldInput &rhs )
{
  if( fabs(lhs.atomic_number - rhs.atomic_number) > 1.0E-6 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: atomic number mismatch" );
  
  if( !lhs.material != !rhs.material )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: material being present mismatch" );
  
  if( lhs.material )
  {
    try
    {
      Material::equalEnough( *lhs.material, *rhs.material );
    }catch( std::exception &e )
    {
      throw runtime_error( "PhysicalModelShieldInput::equalEnough: material mismatch: " + string(e.what()) );
    }
  }//if( lhs.material )
  
  if( fabs(lhs.areal_density - rhs.areal_density) > 1.0E-3 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: areal density mismatch" );
  
  if( lhs.fit_atomic_number != rhs.fit_atomic_number )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: fit atomic number mismatch" );
  
  if( fabs(lhs.lower_fit_atomic_number - rhs.lower_fit_atomic_number) > 1.0E-4 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: lower fit atomic number mismatch" );
  
  if( fabs(lhs.upper_fit_atomic_number - rhs.upper_fit_atomic_number) > 1.0E-4 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: upper fit atomic number mismatch" );
  
  if( lhs.fit_areal_density != rhs.fit_areal_density )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: fit areal density mismatch" );
  
  if( fabs(lhs.lower_fit_areal_density - rhs.lower_fit_areal_density) > 1.0E-6 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: lower fit areal density mismatch" );
  
  if( fabs(lhs.upper_fit_areal_density - rhs.upper_fit_areal_density) > 1.0E-3 )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: upper fit areal density mismatch" );

  if( lhs.ad_bias != rhs.ad_bias )
    throw runtime_error( "PhysicalModelShieldInput::equalEnough: areal-density bias mismatch" );
}//void PhysicalModelShieldInput::equalEnough(...)
#endif
  
rapidxml::xml_node<char> *PhysicalModelShieldInput::toXml( ::rapidxml::xml_node<char> *parent ) const
{
  using namespace rapidxml;
  
  assert( parent );
  if( !parent || !parent->document() )
    throw runtime_error( "PhysicalModelShieldInput::toXml: invalid parent." );
  
  xml_document<char> *doc = parent->document();
  xml_node<char> *base_node = doc->allocate_node( node_element, "PhysicalModelShield" );
  parent->append_node( base_node );
  
  XmlUtils::append_version_attrib( base_node, PhysicalModelShieldInput::sm_xmlSerializationVersion );
  
  XmlUtils::append_float_node( base_node, "AtomicNumber", atomic_number );
  if( material )
  {
    XmlUtils::append_string_node( base_node, "Material", material->name );
    // The full definition, so a user-modified density round-trips, and the material still loads
    //  if it is removed from the MaterialDB (older versions ignore this node)
    material->toXml( base_node );
  }
  XmlUtils::append_float_node( base_node, "ArealDensity", areal_density / PhysicalUnits::g_per_cm2 );
  XmlUtils::append_bool_node( base_node, "FitAtomicNumber", fit_atomic_number );
  XmlUtils::append_float_node( base_node, "LowerFitAtomicNumber", lower_fit_atomic_number );
  XmlUtils::append_float_node( base_node, "UpperFitAtomicNumber", upper_fit_atomic_number );
  XmlUtils::append_bool_node( base_node, "FitArealDensity", fit_areal_density );
  XmlUtils::append_float_node( base_node, "LowerFitArealDensity", lower_fit_areal_density / PhysicalUnits::g_per_cm2 );
  XmlUtils::append_float_node( base_node, "UpperFitArealDensity", upper_fit_areal_density / PhysicalUnits::g_per_cm2 );

  // Optional areal-density regularization prior (off by default).  Written only when enabled; the enclosing
  //  RelEffCurveInput is then serialized at a newer version so older builds reject the whole curve (they
  //  would otherwise silently drop the regularization).
  if( ad_bias.use )
  {
    xml_node<char> *bias_node = XmlUtils::append_string_node( base_node, "ArealDensityBias", "true" );
    if( ad_bias.value.has_value() )
    {
      char buffer[64];
      snprintf( buffer, sizeof(buffer), "%1.8e", *ad_bias.value );
      XmlUtils::append_attrib( bias_node, "value", buffer );
    }
    XmlUtils::append_attrib( bias_node, "remark", "Weak prior pulling this shield's fitted areal density"
      " toward 0 g/cm^2. true/false enables; optional 'value' attribute sets the weight (default 0.05 for a"
      " self-attenuating shield / 0.1 for an external shield; sigma ~ 1/weight in g/cm^2). Off by default." );
  }//if( ad_bias.use )

  return base_node;
}//rapidxml::xml_node<char> *toXml( ::rapidxml::xml_node<char> *parent ) const
  
  
void PhysicalModelShieldInput::fromXml( const ::rapidxml::xml_node<char> *parent )
{
  try
  {
    if( !parent )
      throw runtime_error( "invalid input" );
    
    if( !rapidxml::internal::compare( parent->name(), parent->name_size(), "PhysicalModelShield", 19, false ) )
      throw std::logic_error( "invalid input node name" );
    
    // A reminder double check these logics when changing RoiRange::sm_xmlSerializationVersion
    static_assert( PhysicalModelShieldInput::sm_xmlSerializationVersion == 0,
                  "needs to be updated for new serialization version." );
    
    XmlUtils::check_xml_version( parent, PhysicalModelShieldInput::sm_xmlSerializationVersion );
    
    const rapidxml::xml_node<char> *material_node = XML_FIRST_NODE( parent, "Material" );
    
    
    areal_density = 0.0;
    lower_fit_areal_density = 0.0;
    upper_fit_areal_density = 0.0;
    fit_areal_density = XmlUtils::get_bool_node_value( parent, "FitArealDensity" );
    
    if( fit_areal_density )
    {
      // We require AD limits if we are fitting AD
      lower_fit_areal_density = XmlUtils::get_float_node_value( parent, "LowerFitArealDensity" );
      upper_fit_areal_density = XmlUtils::get_float_node_value( parent, "UpperFitArealDensity" );
      
      // Wont require AD if we are fitting it
      if( XML_FIRST_NODE(parent, "ArealDensity") )
        areal_density = XmlUtils::get_float_node_value( parent, "ArealDensity" );
    }else
    {
      // We wont really require AD limits if we are not fitting AD
      try
      {
        lower_fit_areal_density = XmlUtils::get_float_node_value( parent, "LowerFitArealDensity" );
      }catch( std::exception & )
      {
      }
      
      try
      {
        upper_fit_areal_density = XmlUtils::get_float_node_value( parent, "UpperFitArealDensity" );
      }catch( std::exception & )
      {
      }
      
      // Require AD if we are fitting it
      areal_density = XmlUtils::get_float_node_value( parent, "ArealDensity" );
    }//if( fit_areal_density ) / else
    
    areal_density *= PhysicalUnits::g_per_cm2;
    lower_fit_areal_density *= PhysicalUnits::g_per_cm2;
    upper_fit_areal_density *= PhysicalUnits::g_per_cm2;
    
    
    fit_atomic_number = false;
    lower_fit_atomic_number = 1.0;
    upper_fit_atomic_number = 98.0;
    
    if( material_node )
    {
      // Prefer the full definition (written alongside the name), which carries a user-modified
      //  density, and works even if the material is no longer in the MaterialDB; otherwise the
      //  name may be a database material or a chemical formula.
      const string name = SpecUtils::xml_value_str(material_node);
      const SandiaDecay::SandiaDecayDataBase * const db = DecayDataBaseServer::database();
      const rapidxml::xml_node<char> * const def_node = XML_FIRST_NODE( parent, "MaterialDefinition" );
      const std::shared_ptr<const Material> mat = MaterialDB::materialFromDefinitionOrName( def_node, name, db );
      if( !mat )
        throw runtime_error( "Invalid material name '" + name + "'" );

      material = mat;
      
      try
      {
        fit_atomic_number = XmlUtils::get_bool_node_value( parent, "FitAtomicNumber" );
      }catch( std::exception & )
      {
      }
      
      try
      {
        atomic_number = XmlUtils::get_float_node_value( parent, "AtomicNumber" );
        lower_fit_atomic_number = XmlUtils::get_float_node_value( parent, "LowerFitAtomicNumber" );
        upper_fit_atomic_number = XmlUtils::get_float_node_value( parent, "UpperFitAtomicNumber" );
      }catch( std::exception & )
      {
      }
    }else
    {
      fit_atomic_number = XmlUtils::get_bool_node_value( parent, "FitAtomicNumber" );
      atomic_number = XmlUtils::get_float_node_value( parent, "AtomicNumber" );
      lower_fit_atomic_number = XmlUtils::get_float_node_value( parent, "LowerFitAtomicNumber" );
      upper_fit_atomic_number = XmlUtils::get_float_node_value( parent, "UpperFitAtomicNumber" );
      
      double lower_an = 1.0, upper_an = 98.0;
      if( fit_atomic_number && (lower_fit_atomic_number == upper_fit_atomic_number) )
      {
        lower_fit_atomic_number = 1.0;
        upper_fit_atomic_number = 98.0;
      }
      
      if( fit_atomic_number )
      {
        if( (lower_fit_atomic_number < 1.0) || (lower_fit_atomic_number > 98.0) )
          throw runtime_error( "invalid lower atomic number fit range." );
        
        if( (upper_fit_atomic_number < 1.0) || (upper_fit_atomic_number > 98.0) )
          throw runtime_error( "invalid lower atomic number fit range." );
        
        if( lower_fit_atomic_number >= upper_fit_atomic_number )
          throw runtime_error( "lower atomic number is larger than upper atomic number." );
      }//if( fit_atomic_number )
      
      // Zero is for a starting value not being given; see `check_valid()`
      if( (atomic_number == 0.0) && fit_atomic_number )
        atomic_number = 0.5*(lower_fit_atomic_number + upper_fit_atomic_number);
      
      if( (atomic_number < 1.0) || (atomic_number > 98.0) )
        throw runtime_error( "atomic number must be between 1 and 98 (or 0, to not give a starting value when it is fit)." );
    }// if( material_node ) / else

    // Optional areal-density regularization prior (absent -> off).  Mirrors the RelActCalcAuto biasing
    //  format: bool content + optional `value` weight attribute; a disabled prior may not carry a non-zero
    //  weight.
    ad_bias = RelActCalc::PriorWeightOption{};
    const rapidxml::xml_node<char> *ad_bias_node = XML_FIRST_NODE( parent, "ArealDensityBias" );
    if( ad_bias_node )
    {
      const string val = SpecUtils::xml_value_str( ad_bias_node );
      ad_bias.use = (SpecUtils::iequals_ascii(val,"true") || SpecUtils::iequals_ascii(val,"1")
                     || SpecUtils::iequals_ascii(val,"yes"));
      const rapidxml::xml_attribute<char> *val_attr = ad_bias_node->first_attribute( "value" );
      if( val_attr && val_attr->value_size() )
      {
        double v;
        const string val_str = SpecUtils::xml_value_str( val_attr );
        if( !XmlUtils::parse_number( val_str, v ) )
          throw runtime_error( "Invalid 'value' attribute, '" + val_str + "', on 'ArealDensityBias'" );
        ad_bias.value = v;
      }
      if( !ad_bias.use && ad_bias.value.has_value() && (*ad_bias.value != 0.0) )
        throw runtime_error( "Invalid config: 'ArealDensityBias' specifies a non-zero value but is disabled" );
    }//if( ad_bias_node )
  }catch( XmlUtils::FormatTooNew &e )
  {
    // Kept as is, so a caller can tell "written by a newer InterSpec" from "unreadable".
    throw XmlUtils::FormatTooNew( "PhysicalModelShieldInput::fromXml(): " + string(e.what()) );
  }catch( std::exception &e )
  {
    throw runtime_error( "PhysicalModelShieldInput::fromXml(): " + string(e.what()) );
  }
}//void fromXml( const ::rapidxml::xml_node<char> *parent )


double eval_physical_model_eqn( const double energy,
                               const std::optional<PhysModelShield<double>> &self_atten,
                               const std::vector<PhysModelShield<double>> &external_attens,
                               const DetectorPeakResponse * const drf,
                               std::optional<double> hoerl_b,
                               std::optional<double> hoerl_c,
                               const double corr_lower_energy,
                               const double corr_upper_energy,
                               const double corr_pivot_energy,
                               const PhysModelCorrFcn corr_fcn )
{
  return eval_physical_model_eqn_imp<double>( energy, self_atten, external_attens, drf, hoerl_b, hoerl_c,
                                             corr_lower_energy, corr_upper_energy, corr_pivot_energy, corr_fcn );
}//eval_physical_model_eqn(...)
  
    
std::function<double(double)> physical_model_eff_function( const std::optional<PhysModelShield<double>> &self_atten,
                                                          const std::vector<PhysModelShield<double>> &external_attens,
                                                          const std::shared_ptr<const DetectorPeakResponse> &drf,
                                                          std::optional<double> hoerl_b,
                                                          std::optional<double> hoerl_c,
                                                          const double corr_lower_energy,
                                                          const double corr_upper_energy,
                                                          const double corr_pivot_energy,
                                                          const PhysModelCorrFcn corr_fcn )
{
  const auto sanity_check_shield = []( const PhysModelShield<double> &shield ){
    double atomic_number = shield.atomic_number;
    double areal_density = shield.areal_density;
    
    assert( (areal_density >= -1.0E-6) && !IsInf(areal_density) );
    if( (areal_density <= -1.0E-6) || IsNan(areal_density) || IsInf(areal_density) )
      throw runtime_error( "physical_model_eff_function: areal density must be >= 0." );
    areal_density = std::max( 0.0, areal_density );

    if( shield.material )
    {
      assert( atomic_number == 0.0f );
      if( atomic_number != 0.0f )
        throw runtime_error( "physical_model_eff_function: atomic number must be zero if material defined." );
    }else if( atomic_number == 0.0 )
    {
      assert( areal_density == 0.0 );
      if( areal_density != 0.0 )
        throw runtime_error( "physical_model_eff_function: areal density must be zero if atomic number is zero." );
    }else
    {
      assert( !IsNan(atomic_number) && !IsInf(atomic_number) && (atomic_number > 0.9) && (atomic_number < 98.1) );
      
      if( IsNan(atomic_number) || IsInf(atomic_number) )
        throw runtime_error( "physical_model_eff_function: atomic number is inf or NaN." );

      if( (atomic_number < 0.9) || (atomic_number > 98.1) )
        throw runtime_error( "physical_model_eff_function: atomic number must in in range [1,98]" );
    }
  };//sanity_check_shield lamda
  
  if( self_atten.has_value() )
    sanity_check_shield( *self_atten );
  for( size_t i = 0; i < external_attens.size(); ++i )
    sanity_check_shield( external_attens[i] );
  
  assert( hoerl_b.has_value() == hoerl_c.has_value() );
  if( hoerl_b.has_value() != hoerl_c.has_value() )
    throw std::logic_error( "hoerl_b.has_value() != hoerl_c.has_value()" );
  
  //const function<float(float)> drffcn = drf ? drf->farFieldIntrinsicEfficiencyFcn() : []( float ){ return 1.0f; };
  
  return [drf, self_atten, external_attens, hoerl_b, hoerl_c,
          corr_lower_energy, corr_upper_energy, corr_pivot_energy, corr_fcn]( double energy ) -> double {
    return eval_physical_model_eqn_imp<double>( energy, self_atten, external_attens, drf.get(), hoerl_b, hoerl_c,
                                               corr_lower_energy, corr_upper_energy, corr_pivot_energy, corr_fcn );
  };
}//physical_model_eff_function(...)
  


string physical_model_rel_eff_eqn_text( const std::optional<PhysModelShield<double>> &self_atten,
                                       const std::vector<PhysModelShield<double>> &external_attens,
                                       const std::shared_ptr<const DetectorPeakResponse> &drf,
                                       std::optional<double> hoerl_b,
                                       std::optional<double> hoerl_c,
                                                const bool html_format,
                                       const double corr_lower_energy,
                                       const double corr_upper_energy,
                                       const double corr_pivot_energy,
                                       const PhysModelCorrFcn corr_fcn )
{
  // The name of a material may be from someone else's file, or have an "&" in it, like "Steel & Pine"
  const auto material_name = [html_format]( const shared_ptr<const Material> &material ) -> string {
    const string name = cleanup_mat_name( material );
    return html_format ? Wt::Utils::htmlEncode( name ) : name;
  };

  string eqn;
  
  if( self_atten.has_value() && (self_atten->material || ((self_atten->atomic_number > 0.9) && (self_atten->atomic_number < 98.1))) )
  {
    const double sa_an = self_atten->atomic_number;
    const double sa_ad = self_atten->areal_density / PhysicalUnits::g_per_cm2;
    const string sa_ad_str = SpecUtils::printCompact(sa_ad, 3);
    const string mu_name = self_atten->material ? material_name(self_atten->material) : SpecUtils::printCompact(sa_an, 3);
    if( html_format )
    {
      eqn +=
      "<span style=\"display: inline-block; vertical-align: middle;\">\n"
        "<span style=\"display: block; text-align: center;\">\n"
          "(1 - exp(-" + sa_ad_str + "*μ<sub>" + mu_name + "</sub>))\n"
        "</span>\n"
        "<span style=\"display: block; border-top: 1px solid black; text-align: center;\">\n"
          "(" + sa_ad_str + "*μ<sub>" + mu_name + "</sub>)\n"
        "</span>\n"
      "</span>\n";
    }else
    {
      eqn += "(1 - exp(-" + sa_ad_str + "*μ_" + mu_name + "))/(" + sa_ad_str + "*μ_" + mu_name + ")";
    }//if( html_format ) / else
  }//if( using self attenuation )
  
  // There may be no self-attenuation term before the external attenuations, and undefined external attenuations are
  //  skipped, so only add " * " separators between terms actually written.
  string ext_atten_eqn;
  for( const PhysModelShield<double> &atten : external_attens )
  {
    if( !atten.material && ((atten.atomic_number < 0.9) || (atten.atomic_number > 98.1)) )
      continue;

    ext_atten_eqn += (ext_atten_eqn.empty() ? "" : " * ");
    const shared_ptr<const Material> &mat = atten.material;
    const string mu_name = mat ? material_name(mat) : SpecUtils::printCompact(atten.atomic_number, 3);
    const string ad_str = SpecUtils::printCompact(atten.areal_density/PhysicalUnits::g_per_cm2, 3);
    if( html_format )
    {
      ext_atten_eqn += "exp(-" + ad_str + "*μ<sub>" + mu_name + "</sub>)";
    }else
    {
      ext_atten_eqn += "exp(-" + ad_str + "*μ_" + mu_name + ")";
    }//if( html_format ) / else
  }//for( const PhysModelShield<double> &atten : external_attens )

  if( !ext_atten_eqn.empty() )
    eqn += (eqn.empty() ? "[" : " * [") + ext_atten_eqn + "]";

  eqn += (eqn.empty() ? "" : " * ");
  eqn += "[Det. Eff.]";

  
  if( hoerl_b.has_value() && hoerl_c.has_value()
     && (corr_fcn == PhysModelCorrFcn::Chebyshev)
     && ((hoerl_b.value() != 0.0) || (hoerl_c.value() != 0.0)) )
  {
    // Basis-correction mode: hoerl_b/hoerl_c carry the Chebyshev coefficients a1,a2.
    const string a1 = SpecUtils::printCompact( hoerl_b.value(), 3 );
    const string a2 = SpecUtils::printCompact( hoerl_c.value(), 3 );
    const string basis = "T";
    if( html_format )
      eqn += " * exp(" + a1 + "&middot;" + basis + "<sub>1</sub>(u) + " + a2 + "&middot;" + basis + "<sub>2</sub>(u))";
    else
      eqn += " * exp(" + a1 + "*" + basis + "1(u) + " + a2 + "*" + basis + "2(u)), u=log-energy in [-1,1]";
  }else if( hoerl_b.has_value() && hoerl_c.has_value() && (corr_fcn == PhysModelCorrFcn::Hoerl)
           && ((hoerl_b.value() != 0.0) || (hoerl_c.value() != 1.0)) )
  {
    if( html_format )
    {
      eqn += " * [E<sup>" + SpecUtils::printCompact(hoerl_b.value(), 3) + "</sup> * "
        + SpecUtils::printCompact(hoerl_c.value(), 3) + "<sup>1/E</sup>]";
    }else
    {
      eqn += " * [E^" + SpecUtils::printCompact(hoerl_b.value(), 3) + " * "
         + SpecUtils::printCompact(hoerl_c.value(), 3) + "^(1/E)]";
    }//if( html_format ) / else
  }//if( basis correction ) / else if( Hoerl correction )

  return eqn;
}//string physical_model_rel_eff_eqn_text(...)


std::string physical_model_rel_eff_eqn_js_function( const std::optional<PhysModelShield<double>> &self_atten,
                                                   const std::vector<PhysModelShield<double>> &external_attens,
                                                   const DetectorPeakResponse * const drf,
                                                   std::optional<double> hoerl_b,
                                                   std::optional<double> hoerl_c,
                                                   const double corr_lower_energy,
                                                   const double corr_upper_energy,
                                                   const double corr_pivot_energy,
                                                   const PhysModelCorrFcn corr_fcn )
{
  cerr << "physical_model_rel_eff_eqn_js_function: TODO: implement better than just interpolating" << endl;
  string fcn = "function(x){\n"
  "  const points = [";
  for( int x = 20; x < 3000; )
  {
    double y = eval_physical_model_eqn( x, self_atten, external_attens, drf, hoerl_b, hoerl_c,
                                       corr_lower_energy, corr_upper_energy, corr_pivot_energy, corr_fcn );
    if( (y < 0.0) || IsNan(y) || IsInf(y) )
      y = 0.0;
    
    fcn += (x == 20) ? "" : ",";
    fcn += "[" + std::to_string(x) + "," + SpecUtils::printCompact(y, 4) + "]";
    
    if( x < 130 )
      x += 1;
    else if( x < 300 )
      x += 5;
    else
      x += 15;
  }//for( int x = 20; x < 3000; )
  fcn += "];\n"
  "  if( x <= points[0][0] )\n"
  "    return points[0][1];\n"
  "  if( x >= points[points.length - 1][0] )\n"
  "    return points[points.length - 1][1];\n"
  "  for (let i = 0; i < points.length - 1; i++) {\n"
  "    const [x1, y1] = points[i];\n"
  "    const [x2, y2] = points[i + 1];\n"
  "    if( x >= x1 && x <= x2) {\n"
  "      const t = (x - x1) / (x2 - x1);\n"
  "      return y1 + t * (y2 - y1);\n"
  "    }\n"
  "  }\n"
  "console.assert(0,'Shouldnt get here in interpolating');\n"
  "return points[points.length - 1][1];"
  "}";
  
  return fcn;
}

std::vector<PeakDef> refit_roi_continuums( const std::vector<PeakDef> &solution_peaks,
                                          std::shared_ptr<const SpecUtils::Measurement> foreground )
{
  using namespace std;
  
  // Start with a copy of all input peaks
  vector<PeakDef> result_peaks = solution_peaks;
  
  if( !foreground || solution_peaks.empty() )
    return result_peaks;
  
  const size_t num_channels = foreground->num_gamma_channels();
  if( !num_channels )
    return result_peaks;
  
  const vector<float> &channel_energies = *foreground->channel_energies();
  const vector<float> &gamma_counts = *foreground->gamma_counts();
  
  // Group peaks by their shared continuum (only polynomial-based ones)
  map<shared_ptr<const PeakContinuum>, vector<size_t>> continuum_to_peaks;
  
  for( size_t i = 0; i < result_peaks.size(); ++i )
  {
    const PeakDef &peak = result_peaks[i];
    auto continuum = peak.continuum();
    
    // Only process polynomial-based continuums (skip NoOffset and External)
    if( !continuum || continuum->type() == PeakContinuum::OffsetType::NoOffset ||
        continuum->type() == PeakContinuum::OffsetType::External )
      continue;
      
    continuum_to_peaks[continuum].push_back(i);
  }
  
  // Create a vector of ROI groups for processing
  vector<vector<size_t>> roi_groups;
  for( const auto &entry : continuum_to_peaks )
  {
    roi_groups.push_back(entry.second);
  }
  
  const size_t num_rois = roi_groups.size();
  if( num_rois == 0 )
  {
    // No polynomial continuums to refit, just sort and return
    sort( begin(result_peaks), end(result_peaks), &PeakDef::lessThanByMean );
    return result_peaks;
  }
  
  // Function to refit a single ROI's continuum
  auto refit_roi_continuum = [&](const vector<size_t> &peak_indices) {
    if( peak_indices.empty() )
      return;
      
    const PeakDef &first_peak = result_peaks[peak_indices[0]];
    auto continuum = first_peak.continuum();
    if( !continuum )
      return;
      
    // Get the energy range for this ROI
    const double lower_energy = continuum->lowerEnergy();
    const double upper_energy = continuum->upperEnergy();
    
    // Find channel range using find_gamma_channel
    const size_t lower_channel = static_cast<size_t>(floor(foreground->find_gamma_channel(lower_energy)));
    const size_t upper_channel = static_cast<size_t>(ceil(foreground->find_gamma_channel(upper_energy))) + 1;
    
    if( lower_channel >= upper_channel || upper_channel > num_channels )
      return;
      
    const size_t roi_channels = upper_channel - lower_channel;
    
    // Get ROI data
    const float *roi_energies = &channel_energies[lower_channel];
    const float *roi_data = &gamma_counts[lower_channel];
    const float *roi_uncerts = nullptr; // Use nullptr for uncertainties
    
    // Prepare peaks for this ROI
    vector<PeakDef> roi_peaks;
    for( size_t idx : peak_indices )
    {
      roi_peaks.push_back(result_peaks[idx]);
    }
    
    const int num_polynomial_terms = static_cast<int>( PeakContinuum::num_linear_fit_pars( continuum->type() ) );
    const bool is_step_continuum = PeakContinuum::is_step_continuum( continuum->type() );
    const double ref_energy = continuum->referenceEnergy();

    // fit_continuum returns the polynomial terms followed by any peak-CDF step coefficients, which
    //  together is exactly num_parameters(...) - here every peak has a fixed amplitude, so the step
    //  coefficients are linear and get solved by the LLS along with the polynomial.
    vector<double> continuum_coeffs( PeakContinuum::num_parameters( continuum->type() ) );
    vector<double> peak_counts(roi_channels);
    
    try
    {
      // Refit the continuum using PeakFit::fit_continuum
      PeakFit::fit_continuum( roi_energies, roi_data, roi_uncerts, roi_channels,
                             continuum->type(), ref_energy,
                             roi_peaks, false, continuum_coeffs.data(), peak_counts.data() );

      auto new_continuum = make_shared<PeakContinuum>(*continuum);
      new_continuum->setParameters( lower_energy, continuum_coeffs, {} );

      // Update all peaks with the new continuum coefficients
      for( size_t idx : peak_indices )
        result_peaks[idx].setContinuum(new_continuum);
    } catch( const exception &e ) {
      cerr << "refit_roi_continuums: EXCEPTION for ROI [" << lower_energy << ", " << upper_energy
           << "] keV: " << e.what() << endl;
    }
  };
  
  // Decide whether to use threading.  Only fan out when the per-solve thread
  // budget allows >1 thread; when solves run concurrently (e.g. the peak-fit GA)
  // max_solve_threads()==1, so this stays serial rather than stacking a pool on
  // top of the outer parallelism and exhausting the OS thread limit.
  if( (num_rois > 4) && (max_solve_threads() > 1) )
  {
    // Use ThreadPool for parallel processing
    SpecUtilsAsync::ThreadPool pool;

    for( const auto &roi_group : roi_groups )
    {
      pool.post( [&refit_roi_continuum, roi_group]() {
        refit_roi_continuum(roi_group);
      });
    }

    // Wait for all tasks to complete
    pool.join();
  }
  else
  {
    // Process sequentially
    for( const auto &roi_group : roi_groups )
    {
      refit_roi_continuum(roi_group);
    }
  }
  
  // Sort peaks by energy before returning
  sort( begin(result_peaks), end(result_peaks), &PeakDef::lessThanByMean );

  return result_peaks;
}


double FluorescenceDepthModel::mu_at( const double energy ) const
{
  assert( !mu_at_energy.empty() );
  const auto nearest = std::min_element( begin(mu_at_energy), end(mu_at_energy),
    [energy]( const pair<double,double> &a, const pair<double,double> &b ){
      return fabs(a.first - energy) < fabs(b.first - energy);
  } );
  return nearest->second;
}//double FluorescenceDepthModel::mu_at( const double energy ) const


std::optional<FluorescenceDepthModel> fluorescence_depth_model( const Material &material,
                                  const SandiaDecay::Element &element,
                                  const vector<double> &fit_xray_energies,
                                  const vector<vector<pair<double,double>>> &exciting_source_lines )
{
  if( !(material.density > 0.0f) || fit_xray_energies.empty() || element.xrays.empty() )
    return std::nullopt;

  bool in_material = false;
  for( const Material::ElementFractionPair &ef : material.elements )
    in_material |= (ef.first && (ef.first->atomicNumber == element.atomicNumber) && (ef.second > 0.0f));
  for( const Material::NuclideFractionPair &nf : material.nuclides )
    in_material |= (nf.first && (nf.first->atomicNumber == element.atomicNumber) && (nf.second > 0.0f));
  if( !in_material )
    return std::nullopt;

  const auto lowest_highest = std::minmax_element( begin(fit_xray_energies), end(fit_xray_energies) );
  if( !((*lowest_highest.second - *lowest_highest.first) >= ns_fluorescence_depth_min_span_kev) )
    return std::nullopt;

  const auto mu_of = [&material]( const double energy ) -> double {
    return GammaInteractionCalc::transmition_length_coefficient( &material, energy ) / material.density;
  };

  // The element's highest K line (K-P) lies within ~30 eV of its K edge.
  double highest_line = 0.0;
  for( const SandiaDecay::EnergyIntensityPair &xray : element.xrays )
    highest_line = std::max( highest_line, xray.energy );
  const double k_edge = highest_line + 0.05;

  FluorescenceDepthModel model;
  for( size_t src_index = 0; src_index < exciting_source_lines.size(); ++src_index )
  {
    vector<pair<double,double>> lines; //{mu, yield x photo-absorption / mu}
    for( const pair<double,double> &energy_yield : exciting_source_lines[src_index] )
    {
      const double energy = energy_yield.first, yield = energy_yield.second;
      if( (energy <= k_edge) || !(yield > 0.0) )
        continue;

      const double mu = mu_of( energy );
      const double photo = MassAttenuation::massAttenuationCoefficientElement( element.atomicNumber,
                                               energy, MassAttenuation::GammaEmProcces::PhotoElectric );
      if( (mu > 0.0) && (photo > 0.0) )
        lines.emplace_back( mu, yield * photo / mu );
    }//for( loop over the exciting source's lines )

    // Lines exciting < 0.1 % as much as this source's strongest only cost evaluation time, and lines with
    //  attenuation coefficients within ~3 % of each other give the same depth profile, so are merged.
    double max_weight = 0.0;
    for( const pair<double,double> &l : lines )
      max_weight = std::max( max_weight, l.second );
    std::map<long,pair<double,double>> merged; //{log-mu bin, {sum weight x mu, sum weight}}
    for( const pair<double,double> &l : lines )
    {
      if( l.second < 1.0E-3 * max_weight )
        continue;
      pair<double,double> &bin = merged[std::lround( std::log( l.first ) / 0.03 )];
      bin.first += l.second * l.first;
      bin.second += l.second;
    }

    for( const auto &bin : merged )
    {
      model.exciting_source.push_back( src_index );
      model.exciting_mu.push_back( bin.second.first / bin.second.second );
      model.exciting_base_weight.push_back( bin.second.second );
    }
  }//for( loop over candidate exciting sources )

  if( model.exciting_mu.empty() )
    return std::nullopt;

  for( const SandiaDecay::EnergyIntensityPair &xray : element.xrays )
    model.mu_at_energy.emplace_back( xray.energy, mu_of( xray.energy ) );

  return model;
}//fluorescence_depth_model(...)


void describe_broad_reaction_lines( const std::vector<BroadReactionLine> &lines,
                                    std::string &reactions, std::string &descriptions )
{
  map<tuple<string,double,double>,set<double>> roi_energies;  //{reaction, ROI lower, ROI upper} to its lines
  for( const BroadReactionLine &line : lines )
    roi_energies[make_tuple(line.reaction, line.roi_lower, line.roi_upper)].insert( line.energy );

  const auto energy_str = []( const double energy ) -> string {
    char buffer[64];
    snprintf( buffer, sizeof(buffer), "%.1f", energy );
    return buffer;
  };

  reactions.clear();
  descriptions.clear();
  string prev_reaction;
  for( const auto &roi_lines : roi_energies )
  {
    const string &reaction = get<0>( roi_lines.first );
    if( reaction != prev_reaction )
      reactions += (reactions.empty() ? "" : ", ") + reaction;
    prev_reaction = reaction;

    string energies;
    for( const double energy : roi_lines.second )
      energies += (energies.empty() ? "" : ", ") + energy_str( energy );

    descriptions += (descriptions.empty() ? "" : "; ") + reaction + " " + energies + " keV (ROI "
                    + energy_str( get<1>(roi_lines.first) ) + " to " + energy_str( get<2>(roi_lines.first) ) + " keV)";
  }//for( const auto &roi_lines : roi_energies )
}//describe_broad_reaction_lines(...)


std::string broad_reaction_lines_warning( const std::vector<BroadReactionLine> &lines )
{
  assert( !lines.empty() );

  string reactions, descriptions;
  describe_broad_reaction_lines( lines, reactions, descriptions );

  // Keep in step with "ramg-warn-broad-reaction-lines", in RelActManualGui.xml
  return "The fit uses Doppler-broadened gammas, which are wider than the peaks of a germanium detector: "
         + descriptions + ".  The activity of " + reactions + ", and of anything tied to it, is unreliable."
         "  Leaving the ROI of a broadened gamma out of the fit avoids this.";
}//broad_reaction_lines_warning(...)

}//namespace RelActCalc
