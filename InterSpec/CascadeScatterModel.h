#ifndef CascadeScatterModel_h
#define CascadeScatterModel_h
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

#include <array>
#include <memory>
#include <string>
#include <vector>
#include <functional>

struct Material;
namespace GammaInteractionCalc
{
  enum class GeometryType : int;
}


/** Single-scatter model of the shield/source scatter in the cascade-summing PARTNER total efficiency
 of the Activity/Shielding fit.

 Production's partner total is  eps_tot = eps_tot_bare * (T + A), with T the central-ray uncollided
 transmission and A the GADRAS point-in-sphere scatter table evaluated at the AD *in front of* the
 point (`GammaInteractionCalc::ShieldScatterAugment`).  That misses the material beside and behind
 an extended source, treats pencil-shaped shields as a central ray, and mixes layers by AD.

 This model computes, for a source point in the actual nested geometry:
   - the first Compton scatter along each emission direction (Klein-Nishina x incoherent scattering
     function), attenuated out at E' through the real geometry, into an equivalent-cylinder detector
     whose attenuation is set by the DRF's own intrinsic total efficiency;
   - K fluorescence of the scene's heavy elements;
   - multiple scatter, as the factor M(E, AD) = A_GADRAS(point in sphere) / A_single(same sphere),
     at the single-scatter-weighted emission chord AD through all material.  With several materials,
     a material's M mixes the tables of the materials its once-scattered photons next collide in, and
     M - 1 carries the extra exit attenuation, by the other materials, of a twice-scattered photon.
     Near the detector M - 1 is scaled up by about beta times the single scatter's own near-to-far
     gain (beta fit to a scatter-order Monte-Carlo of this model's physics, not to the goldens; an
     empirical stand-in, to be revisited);
   - T_fan, the uncollided transmission averaged over the rays to the crystal.
 Validated against CeeLo Monte-Carlo by test_CascadeScatterModel (its goldens and their README in
 target/testing/test_data/cascade_scatter/), on the detector input production builds for a CeeLo
 DRF (2026-12-16), RMS partner-total error, model vs production: layered shields 3.9 vs 29.1%,
 non-spherical shields 6.4 vs 17.6%, volume sources 5.1 vs 13.0%; but a point in a single spherical
 shell or solid sphere 5.2-6.2 vs 4.9-5.0%, where production's table geometry applies.

 It is too costly to evaluate inside the fit, so it is HELD: the result is a ratio
   R(E) = (T_fan + A_ss) / (T_production + A_production)
 per partner energy, computed at a fixed geometry and multiplied into production's own partner total,
 which keeps following the fit parameters.  A fit that moves the geometry recomputes R at its answer
 and re-solves (ShieldingSourceFitCalc::fit_model).

 Symmetry: the first-flight directions are a product grid (polar angle about the detector axis x
 azimuth) that is itself symmetric, so a point lying on a scene symmetry evaluates only the grid's
 distinct part, exactly - the answer is the full grid's to round-off.  With no source offsets a
 sphere's or end-on cylinder's axis needs one azimuth, and its mirror planes (like a box's, or a
 side-on cylinder's) half or a quarter of them.  Field nodes on one symmetry orbit (a sphere's
 centre row, a side-on cylinder's +-z pairs) are computed once.  Offsets drop the symmetries.
 */
namespace CascadeScatterModel
{
  /** One layer of the shield/source stack, innermost first - the fit's ShieldingInfo order. */
  struct Layer
  {
    /** Null for a generic (AN, AD) layer. */
    std::shared_ptr<const Material> material;

    /** Generic layers: atomic number, and areal density (PhysicalUnits mass per area).  Like the
     fit, a generic layer has no extent and every ray crossing it sees this AD whatever its angle; the
     model gives it an element mix of the same mass-weighted AN to scatter in. */
    double generic_an = 0.0;
    double generic_ad = 0.0;

    /** Thicknesses (PhysicalUnits), as the fit's dimensions: Spherical {thickness}; cylinders
     {radial thickness, half-length thickness}; Rectangular {half-width thicknesses x, y, z}.  The
     innermost layer's are its full radius / half-dimensions.  Ignored for generic layers. */
    std::array<double,3> thickness{ { 0.0, 0.0, 0.0 } };
  };//struct Layer


  struct Scene
  {
    GammaInteractionCalc::GeometryType geometry;

    std::vector<Layer> layers;

    /** Detector face to the geometry centre (PhysicalUnits). */
    double distance = 0.0;

    /** As ShieldingSourceChi2Fcn::sourceOffsetX/Y (PhysicalUnits). */
    double source_offset[2] = { 0.0, 0.0 };

    /** Compute the ratios of a point source at the geometry centre. */
    bool centre_point = true;

    /** Layers holding volumetric sources (self-attenuating or trace): each gets a ratio field. */
    std::vector<size_t> source_layers;

    /** Production's point-source total uses a ray fan, not the central ray (a source beside or behind
     the detector, `fan_tot_abs`): the ratio's denominator then uses T_fan. */
    bool production_fan_transmission = false;

    /** Where production's central ray aims, as a depth behind the detector face centre along the
     detector axis (PhysicalUnits): its T and its (AN, AD) for the scatter table are the ratio's
     denominator.  The point source aims at the face centre; the line path's response legs at the
     crystal centre. */
    double point_ray_depth = 0.0;
    double volume_ray_depth = 0.0;

    /** Whether production adds its scatter table (CascadeSummingCalc's `shields_present`), and the
     table's hydrogen fraction - the denominator mirrors production exactly. */
    bool production_scatter_table = true;
    double production_frac_h = 0.0;
  };//struct Scene


  /** The detector, as an equivalent cylinder: the crystal's modeled face radius and setback, a length
   (a response's own, else the diameter), and the intrinsic total efficiency at normal incidence,
   which sets the crystal's attenuation per energy. */
  struct Detector
  {
    double crystal_radius = 0.0;   //PhysicalUnits
    double crystal_length = 0.0;
    double crystal_setback = 0.0;  //detector face to crystal front

    /** Per photon striking the crystal face, normal incidence, vs energy (keV). */
    std::function<double(double)> intrinsic_total;
  };//struct Detector


  struct Options
  {
    /** The product grid of emission directions over the full sphere: polar nodes (graded toward the
     detector axis, a multiple of 4) by azimuths (a multiple of 4).  A point on a scene symmetry
     evaluates only the grid's distinct part (a half, a quarter, or one azimuth), exactly.

     The defaults (with those below) are within 0.6% RMS, 2.6% at worst, of a 64 x 64 x 64-ray,
     4-points-per-0.35-mfp evaluation over the MC test scenes - against ~5% RMS model-vs-MC. */
    int polar_nodes = 12;
    int azimuth_nodes = 8;

    /** Rays from each scatter point to the crystal; the source's own fan transmission uses four times
     as many. */
    int cone_rays = 16;

    /** Gauss-Legendre points per depth sub-segment, and the sub-segment length in mean free paths. */
    int depth_points = 3;
    double depth_step_mfp = 0.6;

    /** Samples of a source field's grid cell along an axis where R may change fast - the depth
     axis, and a lateral axis at the source's surface - for the fits of the nodes' R to the model,
     the line path's and the element path's (#compute's NODE FIT): a cell with two or three such axes
     takes a half or a third as many on each, two Gauss-Legendre points along any other.  0 keeps each
     node's point value.  The samples dominate compute()'s cost: 8 is ~11x that of 0. */
    int fit_samples = 8;

    bool use_symmetry = true;
    bool multithread = true;

    /** A point at the centre of a SOLID sphere with one layer of mass (a material or a generic AN/AD
     layer; layers under 1% of the AD do not count), on the detector axis in front of it, keeps
     production's own partner total (R = 1), when production has its scatter table: that is the
     geometry the GADRAS table is made for, and against the MC it reads better there (point group
     5.0 vs 6.2% RMS; the shell group's solid spheres too) - the model's multiple scatter is
     normalised to exact GADRAS, which reads low in thick shields.  Hollow shells, layered spheres,
     other shapes and volumetric sources keep the model.  The MC rows are all 10 cm from the shield. */
    bool production_for_single_sphere = true;
  };//struct Options


  class Correction;

  /** Points on the line path's depth column (sm_cascade_field_column_points in
   VolumetricLineIntegration_imp.hpp). */
  static constexpr int kFieldColumnPoints = 17;

  /** Computes the correction.  `data_directory` holds `sandia.shieldscatter.db`.  Throws
   std::runtime_error on invalid input.  A scene with no material gives ratios of 1.  Thread-safe;
   runs on the calling thread plus, when `options.multithread`, a thread pool. */
  std::shared_ptr<const Correction> compute( const Scene &scene, const Detector &detector,
                                             const std::vector<double> &partner_energies,
                                             const std::string &data_directory,
                                             const Options &options = Options() );


  /** The held correction for one scene: per partner energy, at the geometry centre and/or over each
   source layer. */
  class Correction
  {
  public:
    /** The partner energies (keV) the ratios are for, in the order given to #compute. */
    const std::vector<double> &partnerEnergies() const { return m_partner_energies; }

    bool hasCentre() const { return !m_centre_ratio.empty(); }

    /** Point source at the geometry centre: R per partner energy (all 1.0 if not computed). */
    const std::vector<double> &centreRatios() const;

    bool hasLayer( const size_t layer ) const;

    /** R per partner energy at `position` (PhysicalUnits, the fit's frame: geometry centre at the
     origin, cylinder axes along z) for a source in `layer`, trilinear on the layer's field - the
     element path's reading, so of node values fitted for it (Field::element_ratios; #compute's
     NODE FIT), not their point values.  Returns false, `out` all 1.0, when the layer has no field. */
    bool layerRatios( const size_t layer, const double position[3], std::vector<double> &out ) const;

    /** A source layer's field is on EXACTLY the line path's cascade-field nodes (CascadeFieldFrameT
     in VolumetricLineIntegration_imp.hpp: the same grid, normalised coordinates and node order), so
     the line path reads R at its own nodes with no interpolation.  Returns R per partner by node
     index (i0*n1 + i1)*n2 + i2, or null when `layer` has no field or its grid is not `n`.  The nodes
     hold the values that make the line path's interpolant of R best match the model over the source
     (#compute's NODE FIT; Options::fit_samples), not their point values. */
    const std::vector<std::vector<double>> *layerNodeRatios( const size_t layer, const int n[3] ) const;

    /** R per partner on the line path's depth column for the layer (CascadeFieldFrameT::column_p0
     and column_length: #kFieldColumnPoints points, D_k = L (k/(n-1))^2 in from the surface facing
     the detector), by point index; null when `layer` has no field or no column, or `n` differs. */
    const std::vector<std::vector<double>> *layerColumnRatios( const size_t layer, const int n ) const;

    /** Diagnostics: the layer's field node positions (PhysicalUnits, node order), and the line
     path's trilinear interpolation of any per-node values (`node_values[node][k]`) at `position`. */
    std::vector<std::array<double,3>> layerNodePositions( const size_t layer ) const;
    /** Diagnostics: the layer's depth-column points (PhysicalUnits; empty for no column). */
    std::vector<std::array<double,3>> layerColumnPositions( const size_t layer ) const;
    bool layerInterpolate( const size_t layer, const double position[3],
                           const std::vector<std::vector<double>> &node_values, std::vector<double> &out ) const;

    /** Seconds of CPU the computation took (all threads). */
    double cpuSeconds() const { return m_cpu_seconds; }

    /** The largest |R_this/R_other - 1| over every partner energy and node of both; for deciding
     whether a refreshed correction moved enough to re-solve.  Infinity if they are not alike. */
    double maxRelativeChange( const Correction &other ) const;

    /** The line path's cascade-field frame for one source layer, and R on its nodes. */
    struct Field
    {
      int geometry = 0;                //GammaInteractionCalc::GeometryType
      bool on_axis = false;
      bool periodic1 = false;          //axis 1 is a cylinder's azimuth, nodes at k/n, wrapping
      int n[3] = { 1, 1, 1 };
      double outer[3] = { 0.0, 0.0, 0.0 };   //the layer's outer dims (cm), as the fit's shells
      double inner_radius = 0.0;       //sphere: the next layer in (cm)
      double det_dir[3] = { 0.0, 0.0, 1.0 }, det_perp[3] = { 0.0, 1.0, 0.0 };
      /** The depth column: from col_p0 (cm) along the unit col_in for col_length (cm; 0 = none). */
      double col_p0[3] = { 0.0, 0.0, 0.0 }, col_in[3] = { 0.0, 0.0, -1.0 }, col_length = 0.0;
      std::vector<std::vector<double>> ratios;          //[node][partner]: the line path's fit
      std::vector<std::vector<double>> element_ratios;  //[node][partner]: the element path's fit; empty: ratios
      std::vector<std::vector<double>> column_ratios;   //[column point][partner]
    };

    /** The source layer's #Field - the frame of the geometry the correction was computed at - or null. */
    const Field *layerField( const size_t layer ) const;

  private:
    friend std::shared_ptr<const Correction> compute( const Scene &, const Detector &,
                                                      const std::vector<double> &,
                                                      const std::string &, const Options & );

    std::vector<double> m_partner_energies;
    std::vector<double> m_centre_ratio;
    std::vector<std::pair<size_t,Field>> m_fields;
    double m_cpu_seconds = 0.0;
  };//class Correction


  /** #compute, memoised on the full input (a small least-recently-used cache): the Activity/Shielding
   tool re-creates its chi2 function for the same scene often. */
  std::shared_ptr<const Correction> computeCached( const Scene &scene, const Detector &detector,
                                                   const std::vector<double> &partner_energies,
                                                   const std::string &data_directory,
                                                   const Options &options = Options() );


  /** Diagnostics and tests: the model's terms at one point (the fit's frame, PhysicalUnits) and
   energy - the numerator and denominator of the ratio, each relative to the bare total. */
  struct PointTerms
  {
    double p_bare = 0.0;        //bare detection probability of the equivalent crystal (a weight)
    double t_central = 0.0;     //uncollided transmission, central ray to the detector face centre
    double t_fan = 0.0;         //uncollided transmission, averaged over the rays to the crystal
    double a_single = 0.0;      //single-scatter Compton part (no multiple-scatter factor)
    double a_fluor = 0.0;       //K-fluorescence part
    double a_model = 0.0;       //the model's scatter: a_single x M + a_fluor
    double a_production = 0.0;  //production's table at the central ray's (AN, AD)
  };

  /** #PointTerms at each of `positions` (the fit's frame, PhysicalUnits).  `with_scatter` false
   skips the (costly) scatter integral: only the transmissions, the production term and #p_bare. */
  std::vector<PointTerms> pointTerms( const Scene &scene, const Detector &detector,
                                      const std::vector<std::array<double,3>> &positions,
                                      const double energy_keV, const std::string &data_directory,
                                      const Options &options = Options(), const bool with_scatter = true );
}//namespace CascadeScatterModel

#endif //CascadeScatterModel_h
