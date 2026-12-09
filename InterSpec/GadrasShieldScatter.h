#ifndef GadrasShieldScatter_h
#define GadrasShieldScatter_h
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

#include <memory>
#include <string>
#include <vector>


/** Computes the scattered continuum reaching a detector from a shielded
 point gamma source, using GADRAS's shielding-scatter table
 (`sandia.shieldscatter.db`).

 The model interpolates a 5-D log-scaled table (energy, Z, areal density,
 hydrogen mass fraction, output group) and supports geometry blending
 between point/basis/slab source-in-shield configurations.
 */
class GadrasShieldScatter
{
public:
  /** Loads `sandia.shieldscatter.db` from `datafile`.
   Throws std::runtime_error if the file cannot be opened or is malformed.
   */
  explicit GadrasShieldScatter( const std::string &datafile );

  ~GadrasShieldScatter();

  /** Drop-in replacement for GadrasScatterTable::getContinuum.

   Computes the per-uncollided-leakage-photon scatter spectrum on the
   database's native group structure, scales it by `sourceIntensity`
   times the uncollided transmission fraction, and rebins it to
   `binning`. Writes results into `answer` (resized to binning.size()).

   \param answer  Output bin counts; resized and zeroed.
   \param sourceEnergy  Incident gamma energy, in keV.
   \param sourceIntensity  Number of source gammas before shielding.
   \param atomicNumber  Effective (mass-weighted) atomic number of the shielding, hydrogen
                        included; evaluated within the table's ranges (see #minAtomicNumber,
                        #maxAtomicNumber, #maxHydrogenMassFraction).
   \param arealDensity  Areal density of shielding, g/cm^2.
   \param fractionAdHydrogen  Mass fraction of hydrogen in the shield (0..1).
   \param binning  Lower-edge energies (keV) for the output bins.
   \param shapeFactor  0 = point source in solid sphere, 1 = slab geometry.
                       Defaults to 0 to match GadrasScatterTable's geometry.
   \returns Uncollided source intensity reaching the detector
            (i.e. sourceIntensity * uncollided_transmission).
   */
  float getContinuum( std::vector<float> &answer,
                      const float sourceEnergy,
                      const float sourceIntensity,
                      const float atomicNumber,
                      const float arealDensity,
                      const float fractionAdHydrogen,
                      const std::vector<float> &binning,
                      const float shapeFactor = 0.0f ) const;

  /** The scattered continuum of a layer whose uncollided transmission the caller computed itself -
   for example exactly, from a material's elements, where #getContinuum would use the table's
   fractional-atomic-number attenuation at `atomicNumber`.

   The table supplies only the scatter per uncollided leakage photon, evaluated at `atomicNumber`,
   `arealDensity` and `fractionAdHydrogen`; the continuum is that times `uncollidedIntensity`.
   #getContinuum is this call with `uncollidedIntensity` = `sourceIntensity` times the table's own
   transmission.

   \param uncollidedIntensity  Photons at `sourceEnergy` that leave the layer uncollided.
   \param atomicNumber  Effective atomic number of the layer, including any hydrogen (it is removed
                        using `fractionAdHydrogen`), e.g. Material::massWeightedAtomicNumber().
   Other parameters are as for #getContinuum.
   */
  void getScatterContinuum( std::vector<float> &answer,
                            const float sourceEnergy,
                            const float uncollidedIntensity,
                            const float atomicNumber,
                            const float arealDensity,
                            const float fractionAdHydrogen,
                            const std::vector<float> &binning,
                            const float shapeFactor = 0.0f ) const;

  /** Direct interface mirroring the GADRAS C function. Returns scatter
   intensities PER UNCOLLIDED LEAKAGE PHOTON on the database's native group
   structure. No transmission scaling, no rebinning. `scatter` is resized
   to groupCount().
   */
  void computeShieldScatter( const double sourceEnergy,
                             const double atomicNumber,
                             const double arealDensity,
                             const double hydrogenMassFraction,
                             const double shapeFactor,
                             std::vector<double> &scatter ) const;

  /** Number of scatter output groups in the database. */
  int groupCount() const;

  /** Returns the source-energy-dependent group bin edges, sized
   groupCount()+1, equally spaced from 0 to `sourceEnergy`.
   */
  void groupBounds( const double sourceEnergy,
                    std::vector<double> &bounds ) const;

  /** Maximum tabulated areal density (g/cm^2) in the scatter database.
   Values above this are extrapolated in log-scaled scatter space and
   become unreliable; callers that validate user input should reject
   areal densities above this bound.
   Current value (sandia.shieldscatter.db, May 2026): 256.0 g/cm^2.
   */
  double maxArealDensity() const;

  /** Maximum tabulated atomic number (Z) in the scatter database.
   `computeShieldScatter`/`getContinuum` internally clamp larger Z to
   this value, so callers can use it to validate input and report the
   clamp to the user instead of silently accepting it.
   Current value (sandia.shieldscatter.db, May 2026): 94 (Pu).
   */
  double maxAtomicNumber() const;

  /** Minimum tabulated atomic number (Z) in the scatter database.
   `computeShieldScatter`/`getContinuum` evaluate a lighter (non-hydrogen)
   atomic number at this one, rather than extrapolate.
   Current value (sandia.shieldscatter.db, May 2026): 6 (C).
   */
  double minAtomicNumber() const;

  /** Maximum tabulated hydrogen mass fraction in the scatter database.
   `computeShieldScatter`/`getContinuum` evaluate a hydrogen-richer shield as
   the mixture of this hydrogen fraction with the same total (mass-weighted)
   atomic number, at the areal density holding the same electrons per cm2,
   rather than extrapolate (which, past this point, grows without bound).
   Current value (sandia.shieldscatter.db, May 2026): 0.144 (about polyethylene).
   */
  double maxHydrogenMassFraction() const;

private:
  // Internal database; defined in the .cpp file.
  struct Database;
  std::unique_ptr<Database> m_db;
};//class GadrasShieldScatter

#endif  //GadrasShieldScatter_h
