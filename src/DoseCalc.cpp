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
#include <sstream>
#include <fstream>
#include <assert.h>
#include <iostream>
#include <algorithm>

#include <boost/math/tools/roots.hpp>

#include <Wt/WString.h>

#include "InterSpec/DoseCalc.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/MassAttenuationTool.h"
#include "InterSpec/DecayDataBaseServer.h"


using namespace std;


namespace DoseCalc
{
  /** Applies coefficients in ANSI/ANS-6.1.1-1991 to calculate fluence-to-dose 
   * factor (Sv-cm2).
   *
   * \param energy Energy in MeV
   *
   */
  double dose_equiv( const float energy, const float *C )
  {
    const double X = std::log(energy);
    return 1.0E-12*exp(C[0]+X*(C[1]+X*(C[2]+X*(C[3]+X*C[4]))));  //equiv to 1.0E-12 * exp(C[0] + C[1]*X + C[2]*X*X + C[3]*X*X*X + C[4]*X*X*X*X);
  }
  
  float gamma_dose( const float energy_kev )
  {
    double dose = 0.0;
    
    const float below_cut[5] = { 2.30402f, 0.75167f, -1.04725f, -0.50091f, -0.06302f };
    const float above_cut[5] = { 1.52070f, 0.79329f, -0.07261f,  0.01228f,  0.00347f };
    
    const float energy = energy_kev / 1000.0f;

    if( energy <= 3.0 )
    {
      const float *coefs = (energy <= 0.15f) ? static_cast<const float *>(below_cut) : static_cast<const float *>(above_cut);
      dose = dose_equiv( energy, coefs );
    }else if( energy <= 6.9 )
    {
      dose = 8.760E-13 + energy*(3.988E-12 - energy*2.895E-13);
    }else
    {
      dose = 1.461E-11;
    }
    
    return static_cast<float>( dose * PhysicalUnits::cm2 * PhysicalUnits::sievert );
  }//float gamma_dose( const float energy )
  
  
  float neutron_dose( const float energy_kev )
  {
    float dose = 0.0f;
    const float below_coefs[5] = { 3.430895f, 0.7725710f,  9.834081E-2f, 4.903466E-3f, 8.149667E-5f };
    const float above_coefs[5] = { 4.952167f, 0.6644235f, -0.1017445f,  -1.496004E-3f, 3.636748E-3f };
    
    const float energy = energy_kev / 1.0E3f; //convert from keV to MeV
    
    if( energy <= 17.7)          //dose only defined to 17.7 MeV
    {
      const float *coefs = ((energy < 0.01f) ? below_coefs : above_coefs);
      dose = dose_equiv(energy,coefs);
    }else                        //extrapolate beyond 17.7 MeV
    {
      dose = 5.0966831E-10f;  //Dose per neutron
    }
    
    return dose * PhysicalUnits::cm2 * PhysicalUnits::sievert;
  }//float neutron_dose( const float energy )

  bool less_than_first( const std::pair<float,float> &lhs, const float rhs )
  {
    return lhs.first < rhs;
  }

   
  
  ShieldMaterial ShieldMaterial::generic( const float atomic_number )
  {
    ShieldMaterial answer;
    answer.atomic_number = atomic_number;
    return answer;
  }//ShieldMaterial::generic(...)


  ShieldMaterial ShieldMaterial::from_material( const Material &material )
  {
    ShieldMaterial answer;
    float total = 0.0f, protium = 0.0f;
    for( const Material::ElementFractionPair &p : material.elements )
    {
      answer.mass_fractions.emplace_back( p.first->atomicNumber, p.second );
      total += p.second;
      protium += (p.first->atomicNumber == 1) ? p.second : 0.0f;
    }
    for( const Material::NuclideFractionPair &p : material.nuclides )
    {
      answer.mass_fractions.emplace_back( p.first->atomicNumber, p.second );
      total += p.second;
      protium += ((p.first->atomicNumber == 1) && (p.first->massNumber == 1)) ? p.second : 0.0f;
    }
    answer.protium_fraction = (total > 0.0f) ? (protium / total) : 0.0f;

    // A material with no elements (e.g., "void") is left a generic shield of atomic number zero,
    //  as callers treated it before materials were passed whole.
    return answer;
  }//ShieldMaterial::from_material(...)


  bool ShieldMaterial::is_generic() const
  {
    return mass_fractions.empty();
  }


  float ShieldMaterial::effective_atomic_number() const
  {
    if( is_generic() )
      return atomic_number;

    // Same as Material::massWeightedAtomicNumber()
    float total = 0.0f, an_sum = 0.0f;
    for( const pair<int,float> &p : mass_fractions )
    {
      total += p.second;
      an_sum += p.second * p.first;
    }
    return (total > 0.0f) ? (an_sum / total) : 0.0f;
  }//float ShieldMaterial::effective_atomic_number() const


  float ShieldMaterial::hydrogen_mass_fraction() const
  {
    if( is_generic() )
      return 0.0f;

    if( protium_fraction >= 0.0f )
      return std::min( 1.0f, protium_fraction );

    float total = 0.0f, hydrogen = 0.0f;
    for( const pair<int,float> &p : mass_fractions )
    {
      total += p.second;
      hydrogen += (p.first == 1) ? p.second : 0.0f;
    }
    return (total > 0.0f) ? std::min( 1.0f, std::max( 0.0f, hydrogen / total ) ) : 0.0f;
  }//float ShieldMaterial::hydrogen_mass_fraction() const


  double ShieldMaterial::mass_attenuation_coefficient( const float energy ) const
  {
    if( is_generic() )
      return MassAttenuation::massAttenuationCoefficientFracAN( atomic_number, energy );

    // The sum GammaInteractionCalc::transmition_length_coefficient makes for the
    //  Activity/Shielding fit, without the density.
    double mu = 0.0;
    for( const pair<int,float> &p : mass_fractions )
      mu += p.second * MassAttenuation::massAttenuationCoefficientElement( p.first, energy );
    return mu;
  }//double ShieldMaterial::mass_attenuation_coefficient(...) const


  double air_transmission( const float energy, const float distance )
  {
    // The partial densities (PhysicalUnits; 0.00129 g/cm3 in all) of
    //  GammaInteractionCalc::transmission_length_coefficient_air's air, repeated here so DoseCalc
    //  does not depend on GammaInteractionCalc; test_DoseCalc.cpp checks they agree.
    static const pair<int,double> air_def[] = { {7,6.08133411407}, {8,1.86634886265}, {18,0.103864975274} };

    double mu = 0.0;
    for( const pair<int,double> &p : air_def )
      mu += p.second * MassAttenuation::massAttenuationCoefficientElement( p.first, energy );

    return std::exp( -mu * distance );
  }//double air_transmission(...)

  
  double gamma_dose_with_shielding( const vector<float> &energies,
                                    const vector<float> &intensity,
                                    const ShieldMaterial &shield,
                                    const float areal_density,
                                    const float distance,
                                    const GadrasShieldScatter &scatter )
  {
    if( energies.empty() || (intensity.size() != energies.size()) )
      throw runtime_error( "gamma_dose_with_shielding(): No gamma lines to calculate dose from." );
    
    const float maxenergy = *std::max_element( energies.begin(), energies.end() );
    
    vector<float> energy_groups( 1024 );
    for( size_t i = 0; i < energy_groups.size(); ++i )
      energy_groups[i] = (maxenergy*i) / (energy_groups.size() - 1);
    
    if( !(distance > 0.0) )  //Also catches NaN
      throw runtime_error( "gamma_dose_with_shielding(): Distance must be greater than zero." );
    
    // The upper areal-density bound comes from the scatter database itself
    // (sandia.shieldscatter.db). Values above this would be extrapolated in
    // log-scaled scatter space, so we reject them rather than returning a
    // bogus dose.
    //
    // A shield of zero areal density is no shield, so its atomic number is not checked - e.g., the
    //  "void" material, which has no elements.
    const double max_ad = scatter.maxArealDensity();
    const float atomic_number = shield.effective_atomic_number();
    const bool invalid_an = (areal_density > 0.0f) && (!(atomic_number >= 1) || (atomic_number > 98));
    if( invalid_an
        || !(areal_density >= 0.0)  //Also catches NaN
        || (areal_density*PhysicalUnits::cm2/PhysicalUnits::g) > max_ad )
      throw runtime_error( "gamma_dose_with_shielding(): Invalid shielding;"
                           " atomic number must be between 1 and 98, and areal"
                           " density between zero and " + std::to_string(max_ad)
                           + " g/cm2." );
    
    // The photons cross two layers, each handled on its own: the shield, then the air between
    //  source and point of interest.  Each layer's uncollided transmission is exact (by element
    //  for a material and for air), and the GADRAS table supplies only that layer's scatter per
    //  uncollided photon, at the layer's own atomic number and areal density.  Merging the layers
    //  into one areal-density-weighted atomic number instead (until 2026-11-30) put 60-88 keV
    //  photons behind lead on the wrong side of the W or Pb K edge, and made a fixed shield's
    //  transmission change with distance.
    const bool has_shield = (areal_density > 0.0f);
    const float shield_ad_g_cm2 = static_cast<float>( areal_density*PhysicalUnits::cm2/PhysicalUnits::g );
    
    // The scatter table takes the atomic number with the hydrogen included, and removes it using
    //  the hydrogen fraction; it keeps both within its tabulated ranges (e.g., pure hydrogen is
    //  scattered like the table's hydrogen-richest mixture), see GadrasShieldScatter.
    const float shield_hydrogen_frac = shield.hydrogen_mass_fraction();

    // Air is applied at all distances (GADRAS convention) - e.g. at 3 m, 59 keV gammas are
    //  attenuated ~6.5%, so ignoring air noticeably overestimates dose.  Its transmission is the
    //  air the Activity/Shielding fit and the Detection Limit tool use (see #air_transmission); its
    //  scatter is the table's at air's atomic number.
    const float air_an = 7.3737f;  //Gadras uses 7.2
    const double air_density_g_cm3 = 0.00129;
    const float air_ad_g_cm2 = static_cast<float>( air_density_g_cm3 * distance / PhysicalUnits::cm );
    
    // Scatter out of the shield, as it leaves the shield (the air attenuates it below), and the
    //  air's own scatter of the photons that crossed both layers uncollided.  Doubles to avoid
    //  numerical issues with repeated adding.
    vector<double> shield_continuum( energy_groups.size(), 0.0 );
    vector<double> air_continuum( energy_groups.size(), 0.0 );
    vector<float> layer_continuum;
    
    double dose_nonscatter = 0.0;
    vector< pair<float,float> > uncollided_lines;
    
    for( size_t energyInd = 0; energyInd < energies.size(); ++energyInd )
    {
      const float energy = energies[energyInd];
      double uncollided = intensity[energyInd];
      
      if( has_shield )
      {
        uncollided *= std::exp( -shield.mass_attenuation_coefficient( energy ) * areal_density );
        
        scatter.getScatterContinuum( layer_continuum, energy, static_cast<float>(uncollided),
                                     atomic_number, shield_ad_g_cm2, shield_hydrogen_frac,
                                     energy_groups );
        
        assert( layer_continuum.size() == shield_continuum.size() );
        for( size_t i = 0; i < layer_continuum.size(); ++i )
          shield_continuum[i] += layer_continuum[i];
      }//if( has_shield )
      
      uncollided *= air_transmission( energy, distance );
      
      scatter.getScatterContinuum( layer_continuum, energy, static_cast<float>(uncollided),
                                   air_an, air_ad_g_cm2, 0.0f, energy_groups );
      
      assert( layer_continuum.size() == air_continuum.size() );
      for( size_t i = 0; i < layer_continuum.size(); ++i )
        air_continuum[i] += layer_continuum[i];
      
      uncollided_lines.push_back( make_pair(energy, static_cast<float>(uncollided)) ) ;
      
      //Add in the dose from the uncoloided gamma, pre geom factor
      dose_nonscatter += uncollided * gamma_dose( energy );
    }//for( size_t energyGroup = 0; energyGroup < energies.size(); ++energyGroup )
    
    // The energy each continuum group's dose is evaluated at: its mean.
    const size_t nbin = energy_groups.size();
    auto group_energy = [&energy_groups,nbin]( const size_t i ) -> float {
      if( (i + 1) < nbin )
        return 0.5f*(energy_groups[i] + energy_groups[i+1]);
      return energy_groups[nbin-1] + 0.5f*(energy_groups[nbin-1] - energy_groups[nbin-2]);
    };
    
    // The shield's scattered photons then cross the air, at their own energies.
    vector<double> continuum( air_continuum );
    for( size_t i = 0; i < nbin; ++i )
    {
      if( shield_continuum[i] > 0.0 )
      {
        shield_continuum[i] *= air_transmission( group_energy(i), distance );
        continuum[i] += shield_continuum[i];
      }
    }//for( size_t i = 0; i < nbin; ++i )

    // The air also scatters the shield's scattered photons.  Leaving that out would put the dose
    //  low by up to ~1.5% at 1 m, ~7% at 5 m, and ~22% at 20 m (low-energy photons behind a thick,
    //  strongly scattering shield, e.g. Xe-133 behind 20 cm of concrete; air is 0.129 g/cm2 per
    //  meter).  A table evaluation per group would cost 1024 per dose, so the groups are collapsed
    //  into coarse bins, each scattered as a line at its mean energy; that differs from the
    //  group-by-group result by under 0.05% of the dose at 1 m, and 0.5% at 20 m.
    if( has_shield )
    {
      const size_t num_coarse = 32;
      const size_t per_coarse = nbin / num_coarse;
      assert( (per_coarse * num_coarse) == nbin );
      for( size_t coarse = 0; coarse < num_coarse; ++coarse )
      {
        double sum = 0.0, energy_sum = 0.0;
        for( size_t i = coarse*per_coarse; i < (coarse + 1)*per_coarse; ++i )
        {
          sum += shield_continuum[i];
          energy_sum += shield_continuum[i] * group_energy(i);
        }

        if( sum <= 0.0 )
          continue;

        scatter.getScatterContinuum( layer_continuum, static_cast<float>(energy_sum / sum),
                                     static_cast<float>(sum), air_an, air_ad_g_cm2, 0.0f,
                                     energy_groups );

        assert( layer_continuum.size() == continuum.size() );
        for( size_t i = 0; i < layer_continuum.size(); ++i )
          continuum[i] += layer_continuum[i];
      }//for( loop over coarse bins )
    }//if( has_shield )

    if( false )
    {//begin write a debug output...
      std::cerr << "\nWrtingin flux_out.csv file!\n";
      std::ofstream output( "flux_out.csv", ios::binary | ios::out );
      output << "energy,counts" << endl;
      vector<double> specoutput = continuum;
      
      for( size_t i = 0; i < uncollided_lines.size(); ++i )
      {
        const double uncollided_intensity = uncollided_lines[i].second;
        const size_t pos = std::lower_bound( energy_groups.begin(), energy_groups.end(), uncollided_lines[i].first ) - energy_groups.begin();
        specoutput[pos] += uncollided_intensity;
      }//for( size_t i = 0; i < energies.size(); ++i )
      
      for( size_t i = 0; i < energy_groups.size(); ++i )
        output << energy_groups[i] << "," << specoutput[i] << endl;
    }//end write a debug output...
    
    //Compute the dose from the continuum.
    double dose_continuum = 0.0;
    for( size_t i = 0; i < nbin; ++i )
      dose_continuum += continuum[i]*gamma_dose( group_energy(i) );
    
    const double surfacearea = (4.0*PhysicalUnits::pi*distance*distance);
    
    return (dose_nonscatter + dose_continuum) / surfacearea;
  }//double gamma_dose_with_shielding(...)


  double gamma_dose_with_shielding( const vector<float> &energies,
                                    const vector<float> &intensity,
                                    const float areal_density,
                                    const float atomic_number,
                                    const float distance,
                                    const GadrasShieldScatter &scatter )
  {
    return gamma_dose_with_shielding( energies, intensity, ShieldMaterial::generic( atomic_number ),
                                      areal_density, distance, scatter );
  }//double gamma_dose_with_shielding(...)


  double fit_areal_density( const vector<float> &energies,
                            const vector<float> &intensities,
                            const ShieldMaterial &shield,
                            const double user_entered_dose,
                            const double distance,
                            const GadrasShieldScatter &scatter )
  {
    // Dose is monotone-decreasing in areal density across all tested
    // (source, shield-Z) pairs — see DoseMonotonicityScan in
    // target/testing/test_DoseCalc.cpp. The root is bracketed by f(0) > 0
    // and f(max_ad) < 0; if either guard fails the inverse problem has no
    // physical solution and we throw.
    // gamma_dose_with_shielding does not check the shield's atomic number at zero areal density,
    //  so check it here, before the zero-shielding dose below.
    const float atomic_number = shield.effective_atomic_number();
    if( !(atomic_number >= 1.0f) || (atomic_number > 98.0f) )
      throw runtime_error( "fit_areal_density(): Invalid shielding; atomic number must be between"
                           " 1 and 98." );

    const double dose_no_shielding = gamma_dose_with_shielding(
        energies, intensities, shield, 0.0f, distance, scatter );

    if( dose_no_shielding < user_entered_dose )
      throw runtime_error( "Dose from source specified is less than"
                          " entered dose, even with out shielding." );

    // A few g/cm^2 below the table top: scatter values right at the edge
    // are unreliable, and an answer pinned there is unphysical for the
    // user's purpose.
    const double max_ad_g_cm2 = scatter.maxArealDensity() - 5.0;
    const float max_ad_internal
      = static_cast<float>( max_ad_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2 );

    const double dose_at_max_ad = gamma_dose_with_shielding(
        energies, intensities, shield, max_ad_internal, distance, scatter );

    if( dose_at_max_ad > user_entered_dose )
      throw runtime_error( "Over " + std::to_string(max_ad_g_cm2)
                          + " g/cm2 shielding is required - can not compute." );

    auto residual = [&]( const double ad_g_cm2 ) -> double {
      const float ad_internal
        = static_cast<float>( ad_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2 );
      const double dose = gamma_dose_with_shielding(
          energies, intensities, shield, ad_internal, distance, scatter );
      return dose - user_entered_dose;
    };

    // Bracket the root to within 1e-3 g/cm^2; on a 251 g/cm^2 range that
    // is ~18 bisect iterations. Cap well above for pathological cases.
    const double ad_tol_g_cm2 = 1.0e-3;
    auto term_cond = [ad_tol_g_cm2]( double lo, double hi ) -> bool {
      return std::fabs( lo - hi ) < ad_tol_g_cm2;
    };

    boost::uintmax_t num_iters = 100;
    const boost::uintmax_t max_iters = num_iters;
    const std::pair<double, double> bracket
      = boost::math::tools::bisect( residual, 0.0, max_ad_g_cm2, term_cond, num_iters );

    if( num_iters >= max_iters )
      throw runtime_error( Wt::WString::tr("dcw-err-failed-fit-AD").toUTF8() );

    const double ad_g_cm2 = 0.5 * ( bracket.first + bracket.second );
    return ad_g_cm2 * PhysicalUnits::g / PhysicalUnits::cm2;
  }//double fit_areal_density(...)


  double fit_areal_density( const vector<float> &energies,
                            const vector<float> &intensities,
                            const float atomic_number,
                            const double user_entered_dose,
                            const double distance,
                            const GadrasShieldScatter &scatter )
  {
    return fit_areal_density( energies, intensities, ShieldMaterial::generic( atomic_number ),
                              user_entered_dose, distance, scatter );
  }//double fit_areal_density(...)
}//namespace DoseCalc



