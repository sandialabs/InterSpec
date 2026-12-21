#ifndef DoseCalc_h
#define DoseCalc_h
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

#include <string>
#include <vector>
#include <utility>


struct Material;
class MaterialDB;
class DoseCalcWidget;
class InterSpec;
class ShieldingSelect;
class GadrasShieldScatter;


namespace Wt
{
  class WText;
  class WComboBox;
  class WLineEdit;
  class WPushButton;
  class WGridLayout;
  class WButtonGroup;
  class WStackedWidget;
  class WSuggestionPopup;
}//namespace Wt

/* Todo as of 20151001
     -Add g, kg for self attenuating sources
     -Continuum groups for self attenuating sources
     -Continuum normalization
     -Neutron groups for a number of sources
     -Make shield amount solver
 */


namespace DoseCalc
{
  /** Computes the fluence-to-dose for gammas at a given energy, using 
   * ANSI/ANS-6.1.1-1991.
   *
   * \param energy Gamma energy in keV
   *
   * \returns Returns dose in units of PhysicalUnits.  That is, to convert
   *          into a human readable dose at a given distance, you would divide
   *          by PhysicalUnits::sievert/PhysicalUnits::hour and divide by
   *          4*pi*r*r (where r is in dimensions of PhysicalUnits to), to give
   *          sv/hr.
   */
  float gamma_dose( const float energy );
  
  
  /** Computes the fluence-to-dose for neutrons at a given energy, using 
   * ANSI/ANS-6.1.1-1991.
   *
   * \param energy Gamma energy in keV
   *
   * \returns Returns dose in units of PhysicalUnits.  That is, to convert
   *          into a human readable dose at a given distance, you would divide
   *          by PhysicalUnits::sievert/PhysicalUnits::hour and divide by
   *          4*pi*r*r (where r is in dimensions of PhysicalUnits to), to give
   *          sv/hr.
   */
  float neutron_dose( const float energy );
  
  
  /** What a shield between the source and the point of interest is made of: a real material,
   given by its elements' mass fractions, or a generic shield known only by its atomic number.

   A real material's attenuation is exact - mass attenuation coefficients summed over its elements,
   weighted by mass fraction, as the Activity/Shielding fit does - and its hydrogen mass fraction
   goes to the scatter table.  A generic shield's attenuation is interpolated across fractional
   atomic number (MassAttenuation::massAttenuationCoefficientFracAN), with no hydrogen.  Either way
   the scatter table is evaluated at a single atomic number (the material's mass-weighted one),
   since buildup belongs to the whole layer, not to its elements one at a time.
   */
  struct ShieldMaterial
  {
    /** {atomic number, mass fraction} of each element (nuclides count as their element), which
     should sum to one; empty for a generic shield.  Attenuation uses the fractions as given (as
     GammaInteractionCalc does); the effective atomic number and hydrogen fraction normalize them.
     */
    std::vector<std::pair<int,float>> mass_fractions;

    /** Atomic number of a generic shield; not used when #mass_fractions is filled. */
    float atomic_number = 0.0f;

    /** Mass fraction that is ordinary hydrogen (protium), for the scatter table's hydrogen axis,
     which models hydrogen's one electron per nucleon.  Negative, the default, means every Z=1
     entry of #mass_fractions.  #from_material sets it from the material's hydrogen element and
     H-1 nuclides only, leaving deuterium and tritium (half or a third the electrons per nucleon)
     out of it; they still attenuate, and count toward the effective atomic number, as Z=1.
     */
    float protium_fraction = -1.0f;

    static ShieldMaterial generic( const float atomic_number );

    /** The elements and nuclides of `material`, by atomic number.  A material with no elements
     (e.g., "void") gives a generic shield of atomic number zero.
     */
    static ShieldMaterial from_material( const Material &material );

    bool is_generic() const;

    /** The atomic number the scatter table is evaluated at, and that is validated: #atomic_number,
     or the mass-weighted atomic number (hydrogen included), as Material::massWeightedAtomicNumber.
     */
    float effective_atomic_number() const;

    /** Ordinary-hydrogen mass fraction, for the scatter table; zero for a generic shield. */
    float hydrogen_mass_fraction() const;

    /** Mass attenuation coefficient, coherent scatter excluded, in PhysicalUnits (divide by
     PhysicalUnits::cm2/PhysicalUnits::g for cm2/g).  `energy` is in keV.
     */
    double mass_attenuation_coefficient( const float energy ) const;
  };//struct ShieldMaterial


  /** Fraction of photons of `energy` (keV) that cross `distance` (PhysicalUnits) of air uncollided.

   The air is 0.00129 g/cm3 of N, O and Ar (75.53%, 23.18% and 1.29% by mass), the same air as
   GammaInteractionCalc::transmission_coefficient_air.
   */
  double air_transmission( const float energy, const float distance );


  /** \brief Compute the human dose in Seiverts based on radiation leakage and
   the distance from the source.
   
   The fluence-to-dose functions were taken from ANSI/ANS-6.1.1-1991 polynomial
   fits for the most conservative case: Anterior-Posterior orientation, Table 5 
   and Table 6. In this program the average fluence-to-dose factor for an energy 
   interval is taken to be the fluence-to-dose value of the average energy of 
   the interval.
   
   Adapted from GADRAS code iGetDose.f, routine IGETDOSE.

   The photons cross two layers: the shield, then the air between source and point of interest.
   Each layer attenuates the uncollided photons exactly (see #ShieldMaterial), and adds the scatter
   continuum of the GADRAS table evaluated at that layer's own atomic number and areal density,
   scaled by that layer's exact uncollided transmission.  The shield's scattered photons are then
   attenuated by the air at their own energies, and scattered by it in turn (approximately: the
   continuum is collapsed onto 32 coarse energy bins, each scattered like a line).
   
   \param energies Energies of incomming gammas in keV.
   \param intensity Intensities of cooresponding gammas. A weight of 1 equals
          1 source gama, before shielding.
   \param shield What the shield is made of.
   \param areal_density Areal density, in units of PhysicalUnits (e.g. would
          have to divide by g/cm2 to print out g/cm2) of shielding
   \param distance Distance from center of source to location of interest
   \param scatter The GadrasShieldScatter object to use to create the continuum
   
   \returns Returns dose in units of PhysicalUnits.  That is, to convert
            into a human readable dose at a given distance, you would divide
            by PhysicalUnits::sievert/PhysicalUnits::hour to give sv/hr.
   */
  double gamma_dose_with_shielding( const std::vector<float> &energies,
                                    const std::vector<float> &intensity,
                                    const ShieldMaterial &shield,
                                    const float areal_density,
                                    const float distance,
                                    const GadrasShieldScatter &scatter );

  /** #gamma_dose_with_shielding for a generic shield of the given atomic number; see
   ShieldMaterial::generic.  Use the #ShieldMaterial overload for a real material, so its
   attenuation is exact.
   */
  double gamma_dose_with_shielding( const std::vector<float> &energies,
                                    const std::vector<float> &intensity,
                                    const float areal_density,
                                    const float atomic_number,
                                    const float distance,
                                    const GadrasShieldScatter &scatter );


  /** Inverse of gamma_dose_with_shielding: given a source photon list, what the
   shielding is made of, a viewing distance, and a target dose rate, returns the
   areal density of shielding (in PhysicalUnits; divide by
   PhysicalUnits::g/PhysicalUnits::cm2 to print in g/cm^2) that brings the
   source's dose rate down to `user_entered_dose`.

   Note on monotonicity: dose vs. areal density is not strictly monotone
   because scatter buildup at small AD can raise dose before attenuation
   drives it down. The implementation locates the post-buildup
   attenuation branch and returns the AD on that branch — the answer a
   user wants when sizing shielding.

   \throws std::runtime_error if the source's maximum (post-buildup) dose
           is at or below `user_entered_dose`.
   \throws std::runtime_error if even the maximum supported areal density
           is insufficient to reach `user_entered_dose`.
   \throws std::runtime_error if the root finder fails to converge.
   */
  double fit_areal_density( const std::vector<float> &energies,
                            const std::vector<float> &intensities,
                            const ShieldMaterial &shield,
                            const double user_entered_dose,
                            const double distance,
                            const GadrasShieldScatter &scatter );

  /** #fit_areal_density for a generic shield of the given atomic number. */
  double fit_areal_density( const std::vector<float> &energies,
                            const std::vector<float> &intensities,
                            const float atomic_number,
                            const double user_entered_dose,
                            const double distance,
                            const GadrasShieldScatter &scatter );
}//namespace DoseCalc
#endif //DoseCalc_h
