#ifndef GammaInteractionCalc_h
#define GammaInteractionCalc_h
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
#include <set>
#include <array>
#include <deque>
#include <tuple>
#include <memory>
#include <mutex>
#include <atomic>
#include <vector>
#include <cstdint>
#include <optional>
#include <utility>
#include <functional>

#include <boost/asio/deadline_timer.hpp>

#include <Wt/WColor.h>


#include "SandiaDecay/SandiaDecay.h"

#include "cascade/AngularCorrelation.h"   //CeeLo
#include "geometry/ConvexSeparation.h"   //CeeLo

#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/ShieldingSourceFitCalc.h"

class PeakDef;
struct Material;
class DetectorPeakResponse;
namespace CeeLoUtils{ struct McUseNeeds; }
namespace CascadeScatterModel{ class Correction; }
namespace AgeSensitivity{ struct AgeConstraint; }

namespace rapidxml
{
  template<typename Ch> class xml_node;
}

namespace SpecUtils
{
  class Measurement;
}

namespace GammaInteractionCalc
{

class CascadeSummingCalc;
struct PointSourceRays;
struct VolumetricLineCache;

/** How a volumetric LINE set's per-line unit coordinates are generated: which low-discrepancy
 sequence, and which REPLICA of it (a contiguous block starting at `index_offset`).  Part of the
 line cache's key, so a fit holds one replica for its whole duration and the objective stays
 deterministic; independent replicas are how the quadrature error is measured offline - their spread
 is an error bar the sequence itself cannot give.  See VolumetricLineIntegration_imp.hpp. */
struct LineSampleParams
{
  /** Halton: the radical-inverse sequence in bases 2,3,5 (hull) and 17,19,7,11,13 (source), a
   replica being a contiguous block at `index_offset`.  Sobol: the 8-dimensional Sobol' sequence
   (Joe-Kuo direction numbers via Boost) with a per-dimension random digital shift drawn from
   `seed`, a replica being a different seed. */
  enum class Kind : int { Halton, Sobol };
  Kind kind = Kind::Sobol;
  uint64_t index_offset = 0;
  uint64_t seed = 0;

  bool operator==( const LineSampleParams &rhs ) const
  {
    return (kind == rhs.kind) && (index_offset == rhs.index_offset) && (seed == rhs.seed);
  }
  bool operator!=( const LineSampleParams &rhs ) const { return !(*this == rhs); }
};//struct LineSampleParams

/** Maximum areal density allowed for computations, in units of g/cm2 -
 
 Not in units of PhysicalUnits; e.g., you need to multiple by PhysicalUnits::cm2 / PhysicalUnits::g before using for computation..
 
 Currently value of 500 is fairly arbitrary.
 */
static const double sm_max_areal_density_g_cm2 = 500.0;

/** We will let trace source activities be specified in a few different ways, since it makes sense from a users-perspective, and because
 we may want total activity to vary independently from physical volume and then this just makes things a little easier to track in the Minuit
 variables.
 */
enum class TraceActivityType : int
{
  TotalActivity,
  ActivityPerCm3,
  /** Activity per m^2 of the EMITTING SURFACE - the surface the exponential depth profile is
   measured from, and the one convention every part of the code must share:

       Spherical         4*pi*R^2      (the whole surface; depth is measured inward)
       CylinderEndOn       pi*R^2      (the end cap facing the detector)
       CylinderSideOn   2*pi*R*(2*H)   (the curved side; H is the HALF-length)
       Rectangular      (2*W)*(2*H)    (the face facing the detector)

   The INTEGRAND supplies that area: `integral` times the per-m^2 activity is a count rate, and no
   caller multiplies by an area (see ShieldingSourceChi2Fcn::expected_peak_counts_imp).
   #ShieldingSourceChi2Fcn::totalActivity, #ShieldingSourceChi2Fcn::activityUncertainty and
   ShieldingSelect::inSituSurfaceArea use the SAME table to report a total.

   Why these are the right areas for the two geometries no external truth case reaches: with the
   depth-integral normalisations the integrands divide by, A_surf/norm reduces to the per-area
   emission density of a shell at depth d, since
   Int_0^R exp(-d/L) (R-d)^2/R^2 dd = R*h_sph(R/L) (sphere) and
   Int_0^R exp(-d/L) (R-d)/R dd = R*h_side(R/L) (side-on) - i.e. the shell Jacobian is already
   in the normalisation, so multiplying by the full surface area is what makes the activity
   per unit of THAT area.  The rectangle and the end-on cylinder are corroborated directly by the
   analyst regression case
   analysis_tests/option_permutation_fits/misc/AEGIS_Eu152_surface_contamination_exp_surface_with_shielding.n42
   and (line path) by the in-situ Monte-Carlo truth rows in VolumetricNearFieldTruth.h. */
  ExponentialDistribution,
  ActivityPerGram, //Needs to come last as wont be available if a "void" material
  //ActivityPPM,
  NumTraceActivityType
};//enum class TraceActivityType

/** Gives string representation to a TraceActivityType value. */
const char *to_str( const TraceActivityType type );


/** Enum that lists the geometry types we can compute volumetric sources for. */
enum class GeometryType : int
{
  Spherical,
  CylinderEndOn,
  CylinderSideOn,
  Rectangular,
  NumGeometryType
};//enum class GeometryType

/** Gives string representation to a GeometryType value. */
const char *to_str( const GeometryType type );

  

//Returned in units of 1.0/[Length], so that
//  exp( -transmition_length_coefficient(...) * thickness)
//  gives you the probability a gamma of given energy will go through the
//  material of given thickness.
//Energy units should be in SandiaDecay/PhysicalUnits units.
double transmition_length_coefficient( const Material *material, double energy );


/** The FULL-ENERGY-PEAK survival-removal coefficient (plan 3.4, Rayleigh term 2026-09-04):

      mu_rem = transmition_length_coefficient(material, energy) - f_win * mu_Compton
               + h(energy, material, mu * normal_thickness) * mu_Rayleigh

 Forward Compton scatters whose energy loss stays inside the peak window are still counted in the
 peak, so plain mu_total OVER-attenuates the peak (CeeLo: -8..-16% at 60 keV for low-Z contents at
 depth); `f_win` credits them back.

 Rayleigh scattering is elastic, so it cannot move a photon out of the peak window BY ENERGY - and
 InterSpec's mu already excludes it (`massAttenuationCoefficientElement` returns
 compton+photoelectric+pair), i.e. the model treats
 a coherently scattered photon as continuing undeflected.  That is right for a THIN layer and wrong
 for a thick one: in Fe at 60 keV half the coherent scatters exceed 20 degrees, the deflection
 lengthens the photon's remaining path through the layer, and a fraction h of those photons is
 absorbed after all.  Left out, the model read +10% against Monte-Carlo truth behind 0.5 cm of Fe at
 60 keV (h = 0.25, mu_Rayleigh*h*t = 9% of the peak); with it the residual is the transfer's own
 ~1% floor, flat from 60 to 1332 keV.  h is evaluated at the layer's NORMAL non-Rayleigh optical
 depth by ceelo::rayleigh_deflection_loss_fraction, from the same form-factor angular law CeeLo
 transports.  It vanishes as the thickness does, so a thin layer is unchanged.

 `window_keV` is a HALF-width (CeeLo's +-win convention), i.e. FWHM/2 of the detector the response
 is anchored on.  Pass <= 0 to get no credit.  `normal_thickness` (PhysicalUnits length) is the
 thickness of THIS layer along the detector direction; pass <= 0 (the default) for no Rayleigh
 term.  With both off this returns mu_total unchanged.  Callers pass the thickness for layers
 OUTSIDE the emitting volume only: a self-attenuating matrix self-selects a ~1 mfp skin and its full
 extent would be the wrong depth (the skin's own term is ~1% and is not modelled).

 The in-window fraction is a quadrature over the Klein-Nishina distribution weighted by the
 material's incoherent scattering function, so this is NOT cheap: it is memoised per
 (material, energy, window) and must never be called inside a per-ray or per-element loop.  The
 thickness is NOT part of the memo key; the Rayleigh term is a cheap per-call sum.

 Headroom, so nobody expects more of this than it can give: the Compton credit is bounded by
 f_win * (mu_Compton/mu_total) - at a 0.35 keV half-window and 60 keV that is 0.30% of mu for
 steel versus 3.1% for water, under 0.3% for both above 344 keV - and the Rayleigh term by
 mu_Rayleigh/mu_total, about 10-13% in Fe from 60 to 150 keV, 4% at 344 keV.
 */
double fep_survival_removal_coefficient( const Material *material, double energy,
                                         double window_keV, double normal_thickness = 0.0 );
double transmition_coefficient_material( const Material *material, double energy,
                                double length );


/** The value of a quantity that is either a plain `double` or a `ceres::Jet` - i.e. its scalar part.
 Defined in GammaInteractionCalc_imp.hpp; declared here so the templates in this header can use it.
 */
template<typename T>
inline double scalar_of( const T &val );

/** Whether a `double`-or-`ceres::Jet` quantity carries a non-zero derivative lane.
 Defined in GammaInteractionCalc_imp.hpp; declared here so the templates in this header can use it.
 */
template<typename T>
inline bool has_active_lanes( const T &val );


/** A convenience call to #transmition_coefficient_material that uses a static (compile-time defined) definition of air.
 
 Example use of this function:
 \code {.cpp}
 double energy = 661.0*PhysicalUnits::keV;
 double distance = 3.2*PhysicalUnits::cm;
 double mu = transmission_coefficient_air( energy, distance );
 double transmission_fraction = exp( -mu );
 \endcode
 */
double transmission_coefficient_air( double energy, double length );

/** Similar to #transmission_coefficient_air, but not including length.
 
 Example use of this function:
 \code {.cpp}
 double energy = 661.0*PhysicalUnits::keV;
 double distance = 3.2*PhysicalUnits::cm;
 double mu = transmission_length_coefficient_air( energy );
 double transmission_fraction = exp( - mu * distance );
 \endcode
 */
double transmission_length_coefficient_air( double energy );


/** The factor background peak areas are multiplied by to put them on the foreground's footing.

 The user-chosen `user_scale_factor` (the background's display scale factor) is used when it is a
 positive finite number; otherwise the live-time ratio `fore_live_time / back_live_time`.
 */
double background_peak_scale( const double user_scale_factor, const double fore_live_time,
                              const double back_live_time );

/** Returns the Gaussian peaks of `peaks`, with their areas and area uncertainties multiplied by `scale`.

 Non-Gaussian peaks are left out - subtracting them isnt supported - and, if
 `skipped_non_gaus_energies` is non-null, their means are appended to it.
 */
std::vector<PeakDef> scale_background_peaks( const std::vector<PeakDef> &peaks, const double scale,
                                             std::vector<double> *skipped_non_gaus_energies );

/** The summed area (`counts`) and area variance (`uncert2`) of the background peaks that overlap a
 foreground peak.
 */
struct BackgroundOverlap
{
  double counts = 0.0;
  double uncert2 = 0.0;
};

/** How close, in units of the foreground peaks sigma, a background peak must be to count as the same
 peak, for background-peak subtraction.
 */
const double sm_background_peak_nsigma_near = 1.0;

/** Sums the background peaks whose mean is within #sm_background_peak_nsigma_near sigma of `fore`'s
 mean (for a non-Gaussian `fore`, a quarter of its ROI width is used as sigma).

 @param scaled_back_peaks Background peaks already put on the foreground's footing; see
        #scale_background_peaks.
 */
BackgroundOverlap overlapping_background( const PeakDef &fore,
                                          const std::vector<PeakDef> &scaled_back_peaks );


//Returned in units of [Length]^2/[mass], so that
//  exp( -mass_attenuation_coef * areal_density )
//  gives you the probability a gamma of given energy will go through the
//  material with given atomic number and areal_density.
//  The quantity retuned by this function is commonly labeled μ
//Energy units should be in SandiaDecay/PhysicalUnits units.
double mass_attenuation_coef( double atomic_number, double energy );
double transmition_coefficient_generic( double atomic_number, double areal_density,
                                double energy );

/** Returns the average gammas per second during a measurement, when the decay of the input nuclides is accounted for.
 @param mixture The nuclide mixture - currently may only have a single parent nuclide.
 @param intial_age The mixture nuclides age when the measurement is started.
 @param measurement_duration The duration of the measurement.
 
 @returns The average rates for each of the energies, ordered by energy.
 */
std::vector<SandiaDecay::EnergyRatePair> decay_during_meas_corrected_gammas(
                                                    const SandiaDecay::NuclideMixture &mixture,
                                                    const double initial_age,
                                                    const double measurement_duration );
    
void example_integration();

// When debugging we will grab a static mutex so we dont get jumbled stdout
#define DEBUG_RAYTRACE_CALCS 0



//exit_point_of_sphere_z(...): Makes exit_point[3]=<x1,y1,z1> be the point of
//  intersection of a sphere or radius 'sphere_rad' centered at the origin, with
//  the line pointing from source_point[3]=<x0,y0,z0> towards
//  <0,0,observation_dist>.  Returns the distance between source_point[3]
//  and exit_point[3].
//  If postiveSolution==false, then the solution at a negative z will be given
//Note: CAN be used with a 2-dimensional integral which holds phi constant
//Note: it is safe to pass the same array as source_point[3] and exit_point[3]
double exit_point_of_sphere_z( const double source_point[3],
                               double exit_point[3],
                               double sphere_rad,
                               double observation_dist,
                               bool postiveSolution = true );

/** An enum to to tell #cylinder_line_intersection which exit point from sphere you want.

 A better name would be CylinderIntersectionDirection, but thats too long.

 Defined in terms of the ray parameter: writing the ray as P(t) = source + t*(detector - source), t
 increases monotonically toward the detector, so #TowardDetector is the larger-t crossing and
 #AwayFromDetector the smaller-t one.  For a source inside the volume this means #AwayFromDetector is
 behind the source (t < 0); for a source outside it is the point the ray enters the volume.
 */
enum class CylExitDir
{
  TowardDetector,
  AwayFromDetector
};

/** For the ray from `source` toward `detector` (think center of the detector face), returns the distance from the source to where
 the ray crosses the surface of the cylinder in the direction `direction`, and sets that point.
 
 Note: the cylinder is always oriented along the z-axis, and centered at {0,0,0}.
 
 @param[in] radius The outer radius of the cylinder
 @param[in] half_length The half-length of the cylinder
 @param[in] source The {x, y, z} source location - inside, on, or outside the cylinder - transformed so that {0,0,0} is center of cylinder.
 @param[in] detector The {x, y, z} point on the detector face we care about (so center of detector, unless you are integrating over
 the detector face), in the coordinate system where cylinder is centered at {0,0,0}.
 @param[out] exit_point Where the ray crosses the surface: for #TowardDetector where it leaves the cylinder, for #AwayFromDetector
 where it enters it (source outside) or leaves it behind the source (source inside).  The source itself if the segment misses.  Can
 be the same array as `source`.
 @returns The distance from source location to exit point.  Returns 0.0 if the segment from source to detector does not pass through
 the cylinder: the line misses it, or the cylinder is behind the source or past the detector.  Note that this is not the distance in the
 cylinder, but the total distance from source to exit point, so if source is outside volume, may be larger than cylinder dimensions: from
 a source outside, #TowardDetector gives the distance to where the ray leaves the cylinder and #AwayFromDetector to where it enters, so
 the path inside is their difference.  A source on the surface whose ray leaves the cylinder at once gets 0.0 for all values of
 CylExitDir (to within rounding, for #TowardDetector); one whose ray goes in gets 0.0, to within rounding, for #AwayFromDetector.
 With the detector inside the cylinder, the #TowardDetector crossing is past it.
 \code{.cpp}
 double exit_point[3];
 const double distance_in_m = cylinder_line_intersection( 0.5*m, 100*cm, {0,0.1*m,20*cm}, {0,0,10*m},
                                                          CylExitDir::TowardDetector, exit_point );
 const double trans_fraction = exp( -trans_coef ); //trans_fraction will be between 0 and 1.
 \endcode
 
 TODO: this function should be broken into two separate functions.  One to handle finding the exit
 point when you know the source is inside the volume.  And one to find both intersection points (if any) of external points.  This would
 both increase the efficiency of the function, and also make the use cleaner/easier.
 */
double cylinder_line_intersection( const double radius, const double half_length,
                              const double source[3],
                              const double detector[3],
                              const CylExitDir direction,
                              double exit_point[3] ) noexcept;

/** Provides the distance and exit point of a ray, originating inside a rectangle, when it goes from \p source to \p detector.
 
 @param[in] half_width The half-width of the rectangle; e.g., the x-extent of the rectangle.
 @param[in] half_height The half-height of the rectangle; e.g., the y-extent of the rectangle.
 @param[in] half_depth The half-depth of the rectangle; e.g., the z-extent of the rectangle.
 @param[in] source The {x,y,z} location the ray originates from (e.g., center of source voxel when integrating over).  This point must
            be inside, or on surface of rectangle, or else results are not defined.
 @param[in] detector The {x,y,z} location the ray terminates (e.g., the center face of the detector). This point must be outside, or on
            surface of rectangle - and not equal in values to \p source, or else results are not defined.
 @param[out] exit_point The {x,y,z} location where the ray exits the rectangle.  Note that this can be same array as \p source.
 @returns The distance inside the rectangle the ray traverses.
 */
double rectangle_exit_location( const double half_width, const double half_height,
                               const double half_depth,
                               const double source[3],
                               const double detector[3],
                               double exit_point[3] ) noexcept;

/** Provides the intersection points on the rectangle when the ray originates from \p source and terminates at \p detector.
 
 @param[in] half_width The half-width of the rectangle; e.g., the x-extent of the rectangle.
 @param[in] half_height The half-height of the rectangle; e.g., the y-extent of the rectangle.
 @param[in] half_depth The half-depth of the rectangle; e.g., the z-extent of the rectangle.
 @param[in] source The {x,y,z} location the ray originates from (e.g., center of source voxel when integrating over).  This point must
 be outside, or on surface of rectangle, or else results are not defined.
 @param[in] detector The {x,y,z} location the ray terminates (e.g., the center face of the detector)
 @param[out] near_source_intersection The {x,y,z} location where the ray enters the rectangle.  If ray does not intersect the
             rectangle, the values in the array are not specified.
 @param[out] near_detector_intersection The {x,y,z} location where the ray exits the rectangle.  If ray does not intersect the
 rectangle, the values in the array are not specified.
 @returns If the ray intersects the rectangle.
 */
bool rectangle_intersections( const double half_width, const double half_height,
                               const double half_depth,
                               const double source[3],
                               const double detector[3],
                               double near_source_intersection[3],
                               double near_detector_intersection[3] ) noexcept;


//distance(...): returns distance between two points specified in terms of x, y,
//  and z.
double distance( const double point_a[3], const double point_b[3] );


/** How far the detector face's centre is from the outside of a source/shielding assembly: the
 distance to the nearest point of the assembly's outer volume, or minus the depth when the face
 centre is INSIDE it, for any geometry and source offsets.  The closest-approach estimate the
 cascade-summing gates use; whether an assembly is allowed at all is
 #detector_face_plane_clearance.

 @param geometry The assembly geometry.
 @param outer_dims The outermost shell's cumulative dimensions (PhysicalUnits), as the shieldings
        accumulate them: sphere radius; cylinder radius and half-length (along the cylinder axis);
        box half-width, half-height and half-depth.  Unused entries are ignored.
 @param distance Assembly centre to detector face, along the detector axis (PhysicalUnits).
 @param offset_x, offset_y The source offsets perpendicular to the detector axis (see
        ShieldSourceConfig::source_offsets).
 */
double detector_face_clearance( const GeometryType geometry, const double outer_dims[3],
                                const double distance, const double offset_x, const double offset_y );


/** How far a source/shielding assembly stays in front of the plane of the detector face: the
 distance along the detector axis less the assembly's outer extent along it - negative when some of
 the assembly reaches beside or behind the face, whatever the offsets.  An assembly is only modelled
 when this is not negative: the line path drops the lines that would reach the detector from behind
 its face plane and has no response there, and the flat-disk element path treats every element as
 looking straight into the face - so an assembly reaching beside the detector is not modelled, even
 when it is clear of the detector itself.

 @param geometry, outer_dims As for #detector_face_clearance.
 @param distance Assembly centre to the detector-face plane, along the detector axis (PhysicalUnits).
 */
double detector_face_plane_clearance( const GeometryType geometry, const double outer_dims[3],
                                      const double distance );


/** What a source/shielding assembly asks of the detector's Monte-Carlo characterization
 (CeeLoUtils::assessMcForUse): its nearest approach to the detector face (#detector_face_clearance,
 not below zero), whether it reaches beside or behind the face plane
 (#detector_face_plane_clearance < 0), and total efficiency when cascade summing is used.
 `outer_dims` as for #detector_face_clearance - zeros for a bare point source.
 */
CeeLoUtils::McUseNeeds detector_use_needs( const GeometryType geometry, const double outer_dims[3],
                                           const double distance, const double offset_x,
                                           const double offset_y, const bool total_efficiency );


/** The solid of a source/shielding assembly's outermost shell in the assembly frame, in cm: a
 sphere, a cylinder along z (both cylinder orientations - only the detector moves for side-on), or
 a box.  `outer_dims` as for #detector_face_clearance (PhysicalUnits). */
ceelo::ConvexSolid assembly_outer_solid( const GeometryType geometry, const double outer_dims[3] );

/** The detector's outer envelope - crystal, housing layers, collimator and any described back
 structure (ceelo::GeometryDescriptor::outer_envelope) - placed where a fit puts the detector
 (#detector_geom_from_config, crystal frame rotated as the line path rotates it), in the assembly
 frame, in cm. */
ceelo::ConvexSolid detector_enclosure_solid( const ceelo::GeometryDescriptor &gd,
                                             const GeometryType geometry, const double distance,
                                             const double offset_x, const double offset_y );

/** How far a source/shielding assembly - its outermost shell, or the bare source point when
 `outer_dims` is null - stays clear of the detector's outside (PhysicalUnits); 0 when it touches or
 overlaps.  A fit with a detector response may place a source beside or behind the detector only
 while this is positive; flat-disk fits keep #detector_face_plane_clearance. */
double detector_enclosure_clearance( const ceelo::GeometryDescriptor &gd, const GeometryType geometry,
                                     const double *outer_dims, const double distance,
                                     const double offset_x, const double offset_y );


/*
 *The following functions are depreciated, but left commented out since I will
 *likely need to refer to them later - wcjohns 20121127
//exit_point_of_sphere_x(...): similar to exit_point_of_sphere_z(...), but
//  for the detector at <observation_dist,0,0>
//Makes x0,y0,z0 be the point of intersection of a sphere or radius
//  'sphere_rad' centered at the origin, with the line pointing from <x0,y0,z0>
//  towards <observation_dist,0,0>
//  Note: can not be used with a 2-dimensional integral which holds phi or theta
//        constant
void exit_point_of_sphere_x( double &x0, double &y0, double &z0,
                            double sphere_rad, double observation_dist );

double len_in_sphere_x( double r, double theta,
                        double phi, double sphere_rad, double observation_dist );
*/

/** The volumetric (trace / self-attenuating) source calculator, over `double` for the display and
 `ceres::Jet<>` for the auto-differentiated fit - defined in GammaInteractionCalc_imp.hpp. */
template<typename T>
struct DistributedSrcCalcT;

/** Which kind of shell a #DistributedSrcCalcT layer is: an attenuating material of finite extent,
 or a zero-extent "generic" shielding given directly as an areal density.

 Namespace-scope (it used to live inside the now-deleted double-only `DistributedSrcCalc`) so the
 templated calculator, which is the single volumetric model, owns no vestigial dependency.
 */
enum class ShellType
{
  Material, Generic
};//enum class ShellType
  

/** A struct to hold enough information for each point on the pulls chart that shows comparison of
 detected vs model, for each peak
 */
struct PeakResultPlotInfo
{
  /** Energy of the gamma associated with the peak. */
  double energy;
  
  /** `(observed_counts - expected_counts) / observed_uncertainty` */
  double numSigmaOff;
  
  /** `observed_counts / expected_counts` */
  double observedOverExpected;
  double observedOverExpectedUncert;

  /** The foreground peak area (before background subtraction), and its uncertainty. */
  double foregroundCounts = 0.0;
  double foregroundUncert = 0.0;

  /** The observed counts in the peak, after subtracting background. */
  double observedCounts = 0.0;
  /** Combined uncertainty from foreground and background. */
  double observedUncert = 0.0;

  /** The expected number of counts from the model. */
  double expectedCounts = 0.0;

  /** The background counts subtracted from the observed peak area, and its uncertainty. */
  double backgroundCounts = 0.0;
  double backgroundUncert = 0.0;

  /** Of #expectedCounts, the random-summing (pile-up) counts summed into this peak from other
   peaks' photons; zero unless the fit corrects for random summing. */
  double randomSumInCounts = 0.0;

  /** If the peak is a sum peak (PeakDef::isSumPeak); then #energy is the sum of its two energies. */
  bool isSumPeak = false;

  /** `peak.lineColor()` */
  Wt::WColor peakColor;
};//struct PeakResultPlotInfo
  
  
  /**
   A struct to capture the details of each source that contributed to a peak peak.
   
   This is primarily to later turn to JSON, and allow customizing log files, through inja templating.
   */
struct PeakDetailSrc
{
  const SandiaDecay::Nuclide *nuclide = nullptr;
  
  /** Energy of the nuclides gamma, in keV */
  double energy = 0.0;
  /** The number of this energy gamma, per second, for each Bq of parent nuclide. */
  double br = 0.0;
  double cpsAtSource = 0.0;
  double age = 0.0;
  
  /** For point sources, the activity of the point source.
   For self-atten sources, the activity per volume.
   For trace sources, the activity used for calculations - activity per volume, except for exponential distributions, then its activity per m2.
   */
  double calcActivity = 0.0; //Not used - can be removed
  
  /** If decay during measurement is being accounted for, then this is the rate of this gamma
   after decay correction, divided by the rate before decay correction.
   */
  double decayCorrection = 0.0;
  
  bool isTraceSource = false;//Not used - can be removed
  TraceActivityType traceSourceType = TraceActivityType::NumTraceActivityType;//Not used
  
  bool isSelfAttenSource = false;//Not used - can be removed
  
  double countsAtSource = 0.0;
  double ageUncert = 0.0;//Not used - can be removed
  //bool ageIsFit = false;
  //bool canFitAge = false;
  
  double activity = 0.0;//Not used - can be removed
  double activityUncert = 0.0;//Not used - can be removed
  double displayActivity = 0.0;//Not used - can be removed
  double displayActivityUncert = 0.0;//Not used - can be removed
  
  double massFraction = 0.0;//Not used - can be removed
  double massFractionUncert = 0.0;//Not used - can be removed
  bool isFittingMassFraction = false;//Not used - can be removed
  
  /** The expected number of counts contributed by this source, to the peak. */
  double modelContribToPeak = 0.0;
};//struct PeakDetailSrc
  
  
/** A struct to capture the details of each peak detected vs what parts of the model contributed.
 
 This is primarily to later turn to JSON, and allow customizing log files, through inja templating.
 */
struct PeakDetail
{
  double energy, decayParticleEnergy, fwhm;
  /** counts=peak.peakArea(); countsUncert=peak.peakAreaUncert();  cps=peak.peakArea()/LiveTime*/
  double counts, countsUncert, cps, cpsUncert;

  /** Live time (seconds) of the spectrum the peak is from. */
  double liveTime = 0.0;
  double expectedCounts, observedCounts, observedUncert, numSigmaOff;
  double observedOverExpected, observedOverExpectedUncert;
  //float modelInto4Pi, modelInto4PiCps;
  double detSolidAngle, detIntrinsicEff, detEff;

  /** Fractional (1-sigma) detector-efficiency uncertainty at this peaks energy,
   from the DRFs uncertainty info; 0 when the DRF has none or the
   `drf_uncert_method` option is not `Likelihood` (states None/ErrorPropagation
   leave the pulls statistics-only).  When non-zero, #observedUncert and
   #numSigmaOff include this component (added in quadrature as
   expectedCounts*drfEffFracUncert), matching the GLS-whitened fit.
   */
  double drfEffFracUncert = 0.0;

  /** The part of #drfEffFracUncert that is the response's ad hoc model envelope (regime floor,
   transfer envelope, near-field penalty - ceelo::model_sigma) rather than what the DRF's own data
   supports; 0 for a legacy curve.  See DetectorPeakResponse::EffEval::sigmaModel.
   */
  double drfEffFracUncertModel = 0.0;

  /** Detector-efficiency validity flag at this peaks energy and the fit
   geometry (DetectorPeakResponse::EffFlag; Ok when inside the responses
   validated regime).  Non-Ok values mean the efficiency is a transfer /
   extrapolation with honestly inflated uncertainty - surfaced in the fit
   warnings and the calculation log.
   */
  DetectorPeakResponse::EffFlag drfEffFlag = DetectorPeakResponse::EffFlag::Ok;

  /** True-coincidence (cascade) summing correction applied to this peaks
   expected counts (`correct_for_cascade_summing` option).  cascadeNetMult is
   the multiplier the peaks expected counts carry from it: the mean of each
   sources multiplier, weighted by that sources uncorrected detected
   contribution to the peak (a source that was not corrected counting as 1),
   so expected counts = cascadeNetMult x what they would be uncorrected.
   It splits as cascadeSummingOut + cascadeSummingIn, per the analytic engine.
   For a volumetric (trace or self-attenuating) source the correction varies
   over the source, and its multiplier is the same weighted mean over the
   source's points (see GammaInteractionCalc::VolumetricCascadeLog).
   All 1.0/0.0 when the correction was not applied.
   */
  bool cascadeCorrApplied = false;
  double cascadeNetMult = 1.0;
  double cascadeSummingOut = 1.0;
  double cascadeSummingIn = 0.0;

  /** The ratio of the total (any-deposit) to the full-energy efficiency at this peak's energy, on
   the cascade engine's own efficiency legs (shields, shield-scatter, air and detector included):
   the point-source functors' ratio, and for a volumetric source its contribution-weighted mean over
   the source - so the any-deposit efficiency is the full-energy one times this.  0 when unknown
   (cascade summing not computed for any source of the peak, or a volumetric source whose summing is
   negligible enough to skip; see ShieldingSourceChi2Fcn::build_volumetric_calculators).
   */
  double cascadeTotalToPeak = 0.0;

  /** Random-summing (pile-up) correction (`ShieldingSourceFitOptions::random_sum`).
   #randomSumLossMult is the fraction of this peak's events not lost to summing with another pulse,
   exp(-2 tau n) (n the true pulse rate), which multiplies the expected counts of its lines;
   #randomSumInCounts the counts summed into the peak from pairs of other peaks' photons, tau*K
   times SumPeakUtils::pileup_sum_in_factor.  1.0/0.0 when off.
   */
  bool randomSumCorrApplied = false;
  double randomSumLossMult = 1.0;
  double randomSumInCounts = 0.0;

  /** For a sum peak (PeakDef::isSumPeak): its two energies, and of #expectedCounts, the counts from
   the real lines of the fit's nuclides in it, and from those nuclides' decay cascades (both after
   the random-summing loss); the rest is #randomSumInCounts.
   */
  bool isSumPeak = false;
  double sumEnergies[2] = { 0.0, 0.0 };
  double sumLineCounts = 0.0;
  double sumCascadeCounts = 0.0;
  
  float backgroundCounts, backgroundCountsUncert;
  
  std::string assignedNuclide;
  
  /** Further information about the sources that contribute to this peak.
   Please note that the `PeakDetailSrc` are not entirely filled out at creation, so do not rely on the member variables
   being accurate until the end of the calculations.
   */
  std::vector<PeakDetailSrc> m_sources;
  
  /** The fractional attenuation by this material (e.g., no attenuation is 1.0. Not valid for volumetric sources.
   The index of this vector is the same index as shielding in the model
   */
  std::vector<double> m_attenuations;
  
  /** The total attenuation factor (i.e., fraction no-interactions; 1.0 is no attenuation, 0.0 is total attentuation), that
   all the shieldings cause.
   Only valid for point sources.
   */
  double m_totalShieldAttenFactor;
  /** The attenuation, due to air, between the last shielding and the detector.
   For volumetric sources, this is only approximate
   */
  double m_airAttenFactor;
  
  /** The total attenuation of the source from all shielding and air.  For volumetric sources, this will only be approximate.
   */
  double m_totalAttenFactor;
  
  // TODO: for self-attenuating sources, could repeat the computation, put with only the source shell, then shell+1-other, then shell+different-1-other, and so on, to get the effect of each shell.
  
  struct VolumeSrc
  {
    bool trace; // Trace or intrinsic
    
    /** The integral of the efficiency to make it to the detector, over the source area.
     i.e., the shielding area times average efficiency to make it to the detector face.
     Does not include detector intrinsic efficiency.
     */
    double integral;
    
    /** The volume of the shielding. */
    double volume;
    
    /** `integral / volume` */
    double averageEfficiencyPerSourceGamma;
    
    /** The gammas per second, per unit-volume, for this source energy.
     This value times `VolumeSrc::integral` gives the expected number of gammas, at this energy, to strike the detector face.
     */
    double srcVolumetricActivity;
    
    bool inSituExponential;        //Not used - can be removed
    double inSituRelaxationLength; //Not used - can be removed
    
    double detIntrinsicEff;
    
    std::string sourceName;
  };//struct VolumeSrc
  
  std::vector<VolumeSrc> m_volumetric_srcs;
  
  PeakDetail()
  : energy( 0.0 ), decayParticleEnergy( 0.0 ), fwhm( 0.0 ), counts( 0.0 ),
  countsUncert( 0.0 ), cps( 0.0 ), cpsUncert( 0.0 ),
  expectedCounts( 0.0 ), observedCounts( 0.0 ), observedUncert( 0.0 ),
  numSigmaOff( 0.0 ), observedOverExpected( 0.0 ),
  //modelInto4Pi( 0.0f ), modelInto4PiCps( 0.0f ),
  detSolidAngle( 0.0 ), detIntrinsicEff( 0.0 ), detEff( 0.0 ),
  backgroundCounts( 0.0f ), backgroundCountsUncert( 0.0f ),
  assignedNuclide{}, m_sources{}, m_attenuations{},
  m_totalShieldAttenFactor( 1.0 ), m_airAttenFactor( 1.0 ),
  m_totalAttenFactor( 1.0 )
  {
  }
};//struct PeakDetail
  
  
/** A struct to capture the details of each shielding.
   
   This is primarily to later turn to JSON, and allow customizing log files, through inja templating.
*/
struct ShieldingDetails
{
  struct SelfAttenComponent
  {
    const SandiaDecay::Nuclide *m_nuclide;
    bool m_is_fit = false;
    /** Fraction of the nuclides element, not of the entire shielding. */
    double m_mass_frac = 0.0, m_mass_frac_uncert = 0.0;
  };
  
  struct TraceSrcDetail
  {
    const SandiaDecay::Nuclide *m_nuclide;
    GammaInteractionCalc::TraceActivityType m_trace_type = GammaInteractionCalc::TraceActivityType::NumTraceActivityType;
    bool m_is_exp_dist = false;
    double m_relaxation_length = -1.0;
  };//struct TraceSrcDetail
  
  /*
  struct PeakAttenuation
  {
    double energy;
    double attenuation;
    double incomingModelCps;
    double outgoingModelCps;
  };//struct PeakAttenuation
  */
  
  std::string m_name;
  /** The `Material::chemicalFormula()` string; elements followed by their partial densities. */
  std::string m_chemical_formula;
  /** Human-readable composition by mass fraction, ex. "N 75.53%, O 23.18%, Ar 1.29%". */
  std::string m_composition;

  bool m_is_generic = false;
  double m_an = 0.0, m_ad = 0.0;
  double m_density = 0.0;
  
  unsigned int m_num_dimensions = 0;
  GammaInteractionCalc::GeometryType m_geometry = GammaInteractionCalc::GeometryType::NumGeometryType;
  double m_thickness = 0.0;
  double m_volume = 0.0;
  double m_volume_uncert = 0.0;
  double m_inner_rad = 0.0;
  double m_inner_dimensions[3] = {0.0, 0.0, 0.0};
  double m_outer_dimensions[3] = {0.0, 0.0, 0.0};
  bool m_fit_dimension[3] = { false, false, false };
  double m_dimension_uncert[3] = { 0.0, 0.0, 0.0 };
  
  std::vector<SelfAttenComponent> m_mass_fractions;
  std::vector<TraceSrcDetail> m_trace_sources;
  //std::vector<PeakAttenuation> m_peak_attens;
};//struct ShieldingDetails
  
  
struct SourceDetails
{
  const SandiaDecay::Nuclide *nuclide = nullptr;
  
  /** The total activity of the source. */
  double activity = 0.0;
  double activityUncertainty = 0.0;

  /** Parts of `activityUncertainty`, for reporting; negative if not computed.

   `activityUncertStatOnly` is from peak counting statistics alone (no detector efficiency
   uncertainty), with the other fit parameters free; `activityUncertStatFixedOthers` additionally
   holds every other fit parameter fixed at its fit value, and is only computed for point and trace
   sources (where activity is a single fit parameter).
   See `ShieldingSourceFitCalc::ModelFitResults::paramErrorsStatOnly`.
   */
  double activityUncertStatOnly = -1.0;
  double activityUncertStatFixedOthers = -1.0;

  /** If the activity is fit for.
   
   Note: if source type is `ShieldingSourceFitCalc::ModelSourceType::Intrinsic`, then this value will be false,
   even if a shielding dimension is being fit for.
   */
  bool activityIsFit = false;
  double nuclideMass = 0.0;
  double age = 0.0;
  double ageUncertainty = 0.0;
  /** If the nuclide's age can be set at all (`!PeakDef::ageSetNotAllowed`). */
  bool ageIsSettable = false;
  /** If the nuclide's age can be fit (`!PeakDef::ageFitNotAllowed`); implies `ageIsSettable`. */
  bool ageIsFittable = false;
  bool ageIsFit = false;
  const SandiaDecay::Nuclide *ageDefiningNuc = nullptr;
  /** Set if the fitted age is only a lower limit; see `ShieldingSourceFitCalc::SourceFitDef::ageLowerLimit`. */
  std::optional<double> ageLowerLimit;
  
  bool isTraceSource;
  TraceActivityType traceActivityType = TraceActivityType::NumTraceActivityType;
  double traceSrcDisplayAct;
  double traceSrcDisplayActUncertainty;
  double traceRelaxationLength;
  
  bool isSelfAttenSource;
  size_t selfAttenShieldIndex;
  std::string selfAttenShieldName;
  bool isSelfAttenVariableMassFrac;
  /** This is the fraction of the element in the shielding, that this nuclide is for. */
  double selfAttenMassFrac;
  double selfAttenMassFracUncertainty;
  
  // We wont put peaks into this struct, but instead when we make the JSON, we'll
  //  insert peaks from `PeakDetail` as `PeakDetailSrc::nuclide` match this nuclide.
};//struct SourceDetails
  
  
/** The effective shielding seen by the gammas of one source at one energy that reach
 the detector - the inputs `GadrasShieldScatter::getContinuum` needs to estimate the
 scattered continuum (for future cascade-summing corrections).

 The averages are attenuation-weighted: each ray from the source volume is weighted by
 its `exp(-sum(mu*x))*solid_angle` contribution, so they reflect the shielding seen by
 the photons that actually reach the detector.
 */
struct EffectiveShieldingInfo
{
  const SandiaDecay::Nuclide *nuclide = nullptr;
  double energy = 0.0;

  /** Gammas of this energy emitted into 4pi over the measurement live time;
   -1 if not computed (in-situ exponentially-distributed trace sources).
   */
  double gammas_into_4pi = -1.0;

  /** Attenuation-weighted traversed areal density, in PhysicalUnits. */
  double effective_ad = 0.0;

  /** Effective atomic number, weighted by traversed mass (sum AN_l*AD_l / sum AD_l). */
  double effective_an_mass = 0.0;

  /** Effective atomic number, weighted by each materials share of the attenuation. */
  double effective_an_xs = 0.0;

  /** Hydrogen mass fraction of the traversed areal density. */
  double hydrogen_frac_of_ad = 0.0;

  bool is_point_source = false;
};//struct EffectiveShieldingInfo


/** A sample of the detector-side lines the volumetric sources are integrated along (see
 VolumetricLineIntegration_imp.hpp), for display.  Everything is in the assembly frame, in
 PhysicalUnits, as `std::array{x0, y0, z0, x1, y1, z1}` segments, each starting at its end nearer
 the source's detector side.
 */
struct VolumetricLineSample
{
  struct Line
  {
    /** The whole line: from where it leaves the outermost layer it crosses, through the detector
     to where it leaves the active crystal. */
    std::array<double,6> extent;

    /** Where 90% of the counts it carries are emitted, the most emitting part first: the
     detector-side part of the source crossing, since emission from deeper is absorbed on its way
     out, and for a hollow or in-situ source possibly also a stretch on the far side. */
    std::vector<std::array<double,6>> source_segments;

    /** Where 90% of its photons interact in the active crystal: the entry part of the chord. */
    std::vector<std::array<double,6>> crystal_segments;
  };//struct Line

  /** Gamma energy (keV) the lines were drawn in proportion to their contribution at. */
  double energy = 0.0;

  /** Every gamma energy (keV, ascending) integrated along lines; empty when none is. */
  std::vector<double> energies;

  /** Lines in the sets of the sources emitting at `energy`, and how many of them contribute. */
  size_t num_lines_in_set = 0;
  size_t num_contributing = 0;

  /** Drawn in proportion to their contribution, so where they bunch is where the counts come from;
   a line drawn twice is listed once. */
  std::vector<Line> lines;
};//struct VolumetricLineSample


/** This is the setup of the problem - distances, shielding, how to calculate. */
struct ShieldSourceConfig
{
  /** Distance to the CENTER of the item being measured.
   
   Note: If detector is fixed geometry, this value will not be used.
   */
  double distance;

  /** Lateral offsets of the source/shielding assembly from the detector axis -
   user-set, never fit.

   source_offsets[0] is the horizontal offset perpendicular to the detector axis,
   source_offsets[1] the vertical one; for Spherical geometry only the magnitude
   matters (the second component is ignored by the UI).  In assembly-centered
   coordinates the detector sits at {-dx, -dy, distance} (CylinderSideOn:
   {distance, -dx, -dy}) - see #detector_geom_from_config.

   Not used for fixed-geometry detectors.  Serialized as an optional
   <SourceOffsets dx=".." dy=".."> node (absent means zero).
   */
  double source_offsets[2] = { 0.0, 0.0 };
  
  GammaInteractionCalc::GeometryType geometry;
  std::vector<ShieldingSourceFitCalc::ShieldingInfo> shieldings;
  std::vector<ShieldingSourceFitCalc::SourceFitDef> sources;
  
  ShieldingSourceFitCalc::ShieldingSourceFitOptions options;
  
  rapidxml::xml_node<char> *serialize( rapidxml::xml_node<char> *base_node ) const;
  void deSerialize( const rapidxml::xml_node<char> *base_node );
};//struct ShieldSourceCalcInput

  
class ShieldingSourceChi2Fcn
{
//This class evaluated the chi2 of a given hypothesis, where it is assumed the
//  radioactive source is a point source located at the center of concentric
//  spherical shells consisting of non-radioactive materials, that may either
//  be defined via the 'Material' class, or be a generic material defined by
//  atomic number and areal density which is indicated by a NULL pointer.
//
//parameters:
//-Activity (in MBq) nuclide 0, (nuclides are sorted alphabetically by name)
//-Age of nuclide 0
//-Activity (in MBq) nuclide 1
//-Age of nuclide 1 (if negative, must be negative value of one plus index of
//                   defining nuclide; e.g., a negative int.  Hacky, but whatever.
//                   To get age for this case, do `age = 1 + 2*((-1*parameter) - 1)` )
// ...
//if material 0 normal material (if Material* is non-NULL pointer)
//    -Material { spherical thickness | cylindrical radius thickness | rectangular width thickness }
//    -Material { ignored | cylindrical length thickness | rectangular height thickness }
//    -Material { ignored | ignored | rectangular depth thickness }
//else if generic material (if Material* is NULL)
//    -atomic number
//    -areal density  (in units of PhysicalUnits,
//                     e.g. to print out to user divide by g/cm2)
//    - ignored
//if material 1 normal material (if Material* is non-NULL pointer)
//    -Material { spherical thickness | cylindrical radius thickness | rectangular width thickness }
// ...
//
//could add another member variable that holds pointer to source isotopes to
//  fit for mass fractions of.  Then there would be M-1 additional parameters,
//  where M is the number of isotopes to fit for in a material.
//  Mass fraction is then ...
  
public:
  /** In order to keep numbers roughly where Minuit2 can handle them, we have to work in units of
   1.0E6 becquerel.  E.g., for like plutonium problems, some of the branching rations of 1E-11 are
   still significant to the problem, so to avoid losing accuracy in decay calculations, we will
   multiply things  a bit.
   
   \sa ns_decay_act_mult in RelActCalcAuto.cpp
   */
  static const double sm_activityUnits;  //SandiaDecay::MBq


  
  /** Options controlling the supplemental per-peak information (Currie detection-limit checks,
   and nominal implied activities for peaks not used in the fit) that
   `ShieldingSourceFitCalc::fit_model(...)` computes after a successful fit.

   These are runtime-only options - they are not serialized with the model.
   */
  struct SupplementalInfoOptions
  {
    /** Whether to compute the supplemental info at all. */
    bool compute = true;

    /** Confidence level for the Currie-style limits; e.g., 0.95 for 95%. */
    double confidence_level = 0.95;

    /** Number of channels on either side of the peak region used to estimate the continuum. */
    size_t num_side_channels = 4;

    /** Width of the peak region, in multiples of the peak FWHM.
     The default of 2.5 (i.e., +-1.25 FWHM) is what ISO 11929:2010 recommends.
     */
    double roi_num_fwhm = 2.5;

    /** Whether activities in the descriptions should be written in curie, rather than becquerel. */
    bool use_curie = true;
  };//struct SupplementalInfoOptions


  struct ShieldSourceInput
  {
    ShieldSourceConfig config;

    std::shared_ptr<const DetectorPeakResponse> detector;
    std::deque<std::shared_ptr<const PeakDef>> foreground_peaks;
    std::shared_ptr<const std::deque<std::shared_ptr<const PeakDef>>> background_peaks;

    std::shared_ptr<const SpecUtils::Measurement> foreground;
    std::shared_ptr<const SpecUtils::Measurement> background;

    /** The background scale factor for the realtive peak areas.
     Normally this is the live time dormalization factor (e.g., background real time divided by foreground real time), but the user may have
     scaled the background for some bespoke reason, so we need to respect this for subtracting background peak areas.

     If zero, negative, inf, or NaN, will use live-time scaling.
     */
    double background_sf = -1.0;

    /** Options for the supplemental per-peak info computed after the fit; see the struct. */
    SupplementalInfoOptions supplemental_options;

    /** Peaks in `foreground_peaks` that do not correspond to a peak actually observed/fit in the
     spectrum (e.g., exemplar peaks a batch analysis could not fit).  Their fitted amplitude is
     meaningless, but including them lets the supplemental info computation predict the counts the
     fitted model implies for them (e.g., to convert a counts-based detection limit to activity).
     They are never taken as the constituents of a random-sum peak.
     They must not be used in a fit (`ShieldingSourceFitCalc::fit_model(...)` checks this); a model
     that is only evaluated may flag them with `useForShieldingSourceFit()`, to predict their counts.
     */
    std::vector<std::shared_ptr<const PeakDef>> synthetic_peaks;

    /** An already-built cascade calculator to take the (expensive) cascade enumeration and
     shield-scatter table from, rather than rebuilding them.

     Only the peak windows are rebuilt from this input's peaks, so it is safe to pass one built
     for a different peak list - but everything else (source nuclides and their starting ages,
     detector, shield stack) must match, since none of it is re-derived.  Used by
     `ShieldingSourceFitCalc::compute_supplemental_peak_info(...)`, which re-creates the function
     object with extra peaks right after a fit.  Ignored unless
     `config.options.correct_for_cascade_summing` is set.

     Note that when `supplemental_options.compute` is set, the cascade calculator is given a
     window for every peak in `foreground_peaks` rather than only the fitted ones - so the peaks
     the post-fit pass adds are already covered either way.
     */
    std::shared_ptr<const CascadeSummingCalc> reuse_cascade_calc;

    /** Switches of the cascade-summing model (runtime-only, not serialized).  The defaults are the
     model the Activity/Shielding tool always uses; the `--batch-cascade-factors` batch mode exposes
     them.  Ignored unless `config.options.correct_for_cascade_summing` is set.
     */
    struct CascadeModelOptions
    {
      /** Add the shield-scatter continuum to the summing partners' total efficiency
       (#ShieldScatterAugment); only matters when there are shields. */
      bool shield_scatter = true;

      /** Apply the gamma-gamma angular correlation over the detector's finite solid angle. */
      bool angular_correlation = true;
    };//struct CascadeModelOptions

    CascadeModelOptions cascade_model;

    /** Extra windows, {energy, half-width} in keV, to compute the pure cascade sums into, beside
     those of the sum peaks in `foreground_peaks` (runtime-only, not serialized).  They are not peaks:
     nothing is fit to them, and their rates are read with
     ShieldingSourceChi2Fcn::cascadeSumWindowRates.  Ignored unless
     `config.options.correct_for_cascade_summing` is set; not allowed with a fixed-geometry detector
     response.
     */
    std::vector<std::pair<double,double>> cascade_sum_windows;
  };//struct ShieldSourceInput

  static std::pair<std::shared_ptr<ShieldingSourceChi2Fcn>, ShieldingSourceFitCalc::FitParameters> create(
                                     const ShieldSourceInput &input );
  
protected:
  ShieldingSourceChi2Fcn(
                      const double distance,
                      const double liveTime,
                      const double realTime,
                      const std::vector<PeakDef> &peaks,
                      std::shared_ptr<const DetectorPeakResponse> detector,
                      const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                      const GeometryType geometry,
                      const ShieldingSourceFitCalc::ShieldingSourceFitOptions &options );

public:
  virtual ~ShieldingSourceChi2Fcn();

  /** Returns the geometry of this ShieldingSourceChi2Fcn */
  const GeometryType geometry() const;
  
  /** Causes exception to be thrown if DoEval() is called afterwards. */
  void cancelFit();
  
  /** Similar to #cancelFit, but status will be set to #CalcStatus::CanceledNoUpdate */
  void cancelFitWithNoUpdate();
  

  
  /** Information tracked during test evaluation of the Chi2.  Set this object
   using #setGuiProgressUpdater so you can properly bind things to the GUI.
   */
  struct GuiProgressUpdateInfo
  {
    GuiProgressUpdateInfo( const size_t updateFreqMs,
                          std::function<void(size_t ncalls, double elapsed_time, double chi2, std::vector<double> pars)> updater );
    
    void fitting_starting();

    /** Records an evaluation, and calls the updater if at least `updateFreqMs` has passed since it was
     last called (so after every evaluation, if evaluations take longer than that).  The updater is
     called without the lock held, from whichever thread made the evaluation.
     */
    void completed_eval( const double chi2, const std::vector<double> &pars );

    /** Stops the best chi2 and parameters from changing; called once the parameter search is done, so
     the evaluations made for uncertainties (e.g., with perturbed observed counts) are never taken as
     the best.
     */
    void freeze_best();

    size_t numFunctionCallsSoFar();
    double bestChi2SoFar();
    std::vector<double> bestParametersSoFar();
    
  private:
    /** A mutex that protects all member variables. */
    std::mutex m_mutex;
    
    /** The function called periodically to update the best chi2 found. */
    const std::function<void(size_t, double, double, std::vector<double>)> m_gui_updater;
    
    const size_t m_update_frequency_ms;
    
    size_t m_num_fcn_calls;
    
    double m_fitStartTime;
    double m_currentTime;
    double m_lastGuiUpdateTime;
    
    double m_bestChi2;
    std::vector<double> m_bestParameters;
    bool m_bestFrozen;
  };//struct GuiProgressUpdateInfo
  
  /** Call this function to have the Chi2 call the specified callback with the
      best solution found so far, at the specified intervals.  The callback will
      be posted to be executed in the specified Wt session using WServer.
   */
  void setGuiProgressUpdater( std::shared_ptr<GuiProgressUpdateInfo> updateInfo );
  
  /** Call this function *just* before starting to fit; it will set the zombie
      timer for the specified delay.  The zombie timer is how long the fit can
      go on before its considered a failure and is aborted.
      If the guiProgressUpdater() has bee set, then the best chi2 seen so far
      and, the timer, and parameters are reset.
   */
  void fittingIsStarting( const size_t deadlineMs );
  
  /** Call this function as soon as fitting is done - it cancels the zombie
      timer.
   */
  void fittingIsFinished();
  
  /** Sets whether to use a SpecUtilsAsync::ThreadPool when calculating contributions for each peak from self-attenuating and/or
   trace sources.
   If you are doing multiple parallel fits, you may want to disable multithread to better use the cpu.
   
   Default is true.
   
   \sa ShieldingSourceFitCalc::ShieldingSourceFitOptions::multithread_self_atten
   */
  void setSelfAttMultiThread( const bool do_multithread );
  
  /** Used to set initial source definitions, and add the needed fitting parameters.
   
   Returns number of fitting parameters added.
   */
  size_t setInitialSourceDefinitions( const std::vector<ShieldingSourceFitCalc::SourceFitDef> &src_definitions,
                                     const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &shieldings,
                                     ShieldingSourceFitCalc::FitParameters &inputPrams );
  
  const std::vector<ShieldingSourceFitCalc::SourceFitDef> &initialSourceDefinitions() const;
  
  /* Returns the mass-fraction of the specified nuclide, in the specified shielding.
 
   `errors` must either be empty (in which case uncert will be set to zero), or the
   same size as `pars`.
 
   Note: the returned mass fraction is mass fraction for the nuclides element - and not of the
   entire shielding.
   
   Nuclide may, or may not, have its mass-fraction being fitted for.
   
   The element is required when nuc is nullptr, which indicates the mass fraction of the "other"
   non-source nuclides.
   */
  void massFractionOfElement( double &massFrac, double &uncert,
                     const size_t material_index,
                     const SandiaDecay::Nuclide *nuc,
                     const SandiaDecay::Element *el,
                     const std::vector<double> &pars,
                     const std::vector<double> &errors ) const;
  
  double massFractionOfElement( const size_t material_index,
                          const SandiaDecay::Nuclide *nuc,
                          const std::vector<double> &pars ) const;
  double massFractionOfElementUncertainty( const size_t material_index,
                             const SandiaDecay::Nuclide *nuc,
                             const std::vector<double> &pars,
                             const std::vector<double> &error ) const;
  
  /** Returns the mass fraction, of the entire shielding, of the element `nuc` is a nuclide of; e.g., 0.88 for uranium in UO2.
   
   #massFractionOfElement must be multiplied by this to get a mass, or an activity.
   */
  double elementFractionOfShielding( const size_t material_index, const SandiaDecay::Nuclide *nuc ) const;
  
  /** Return if the passed in nuclide is having its mass-fraction fitted.
   */
  bool isVariableMassFraction( const size_t material_index,
                               const SandiaDecay::Nuclide *nuc ) const;
  /** Returns if the elements "other nuclide" fraction is being fit. */
  bool isVariableOtherMassFraction( const size_t material_index,
                               const SandiaDecay::Element *el ) const;
  
  bool hasVariableMassFraction( const size_t material_index ) const;
  
  std::vector<std::shared_ptr<const Material>> materialsFittingMassFracsFor() const;
  
  /** Returns nuclides that are self-attenuating, wether fitting the mass-fraction for them or not. */
  std::vector<const SandiaDecay::Nuclide *> selfAttenuatingNuclides( const size_t material_index ) const;
  
  /** Returns the nuclides fitting mass fraction for, grouped by element.
   
   nullptr nuclides represent the "other" non-source nuclides, if that component is being fit.
   
   The mass-fraction parameter order is dictated by this result (which is also the same as `m_initial_shieldings`), of looping
   over the Element, and then all the nuclides for that element ordered as in the vector..
   */
  std::map<const SandiaDecay::Element *,std::vector<const SandiaDecay::Nuclide *>> nuclideFittingMassFracFor(
                                                                const size_t material_index ) const;
  /** */
  std::vector<const SandiaDecay::Element *> elementsFittingOtherFracFor( const size_t material_index ) const;

  /** Returns information about all self-attenuating sources, grouped by element, wether mass-fraction for them are being fit or not.
   
   A nullptr nuclide indicates "other" non-source component, and may or may not be present if not fit for (if fit for, it will be present).
   
   Information returned about each nuclide is mass-fraction, uncertainty (valid if >0), and if it was fit for.
   */
  std::map<const SandiaDecay::Element *,std::vector<std::tuple<const SandiaDecay::Nuclide *,double,double,bool>>> selfAttenSrcInfo(
                                                            const size_t material_index,
                                                            const std::vector<double> &pars,
                                                            const std::vector<double> &error ) const;
  
  //setBackgroundPeaks(...): if you wish to correct for background counts, you
  //  can set that here.  The peaks you pass in should be the original
  //  background peaks for the background; similarly for the live time.
  //  The `scale_factor` is normally the "live time" normalization factor
  //  (e.g. foreground live time divided by background live time), but sometimes users use a custom
  //  scale factor (wrong or missing live-times usually), so we will use this instead; if this is
  //  zero, negative, inf, or NaN, we'll use live-time normalization to scale the peaks by.
  void setBackgroundPeaks( const std::vector<PeakDef> &peaks, const double liveTime, const double scale_factor );

  
  /** The calculation status for ShieldingSourceChi2Fcn. */
  enum class CalcStatus : int
  {
    NotCanceled = 0,
    UserCanceled = 1,
    Timeout = 2,
    CanceledNoUpdate = 3
  };//enum class CalcStatus : int
  
  
  /** Exception thrown from #DoEval when fitting is canceled by the user, or times-out.
   Useful for propagating reason
   
   */
  class CancelException : public std::exception
  {
  public:
    CancelException( const CalcStatus cancel_code );
    
    CalcStatus m_code;
  };//class CancelException
  
  /** Performs evaluation of Chi2, for parameters x.

   May through CancelException (if user or time limit cancelled computation), or other std::exception (on other error type).
   */
  double DoEval( const std::vector<double> &x ) const;

  /** The current cancel/timeout status - lets external optimizer drivers (e.g., the
   Ceres cost function) poll for cancellation, instead of relying on #DoEval throwing.
   */
  CalcStatus currentCancelStatus() const;

  /** Reports a completed chi2 evaluation to the GUI progress updater (if a fit is in
   progress and an updater was set) - the same reporting #DoEval does internally, for
   use by optimizer drivers that dont evaluate through #DoEval.
   */
  void reportCompletedEval( const double chi2, const std::vector<double> &params ) const;

  
  
  
  /** Gives the chi2 contributions for each peak
   
   @param params The parameters currently defining the model.
   @param error_params The errors on the parameters - only used if `log_info` is non-null; may be
          empty, in which case the logged uncertainties are left at their defaults
   @param mixturecache Used to speed up multiple calls to this function, and may be empty at first.
   @param log_info If non-null, filled out with details about the computation.
   */
  typedef std::map< const SandiaDecay::Nuclide *, SandiaDecay::NuclideMixture> NucMixtureCache;
  std::vector<PeakResultPlotInfo> energy_chi_contributions(
                                  const std::vector<double> &params,
                                  const std::vector<double> &error_params,
                                  NucMixtureCache &mixturecache,
                                  std::vector<PeakDetail> *log_info = nullptr ) const;

  /** Templated (double or ceres::Jet<>) core of the expected-counts computation,
   used by the auto-differentiated (Ceres) fit; definitions are in
   GammaInteractionCalc_imp.hpp, which callers must include (after ceres
   headers, when using Jets).

   Computes the model-expected counts for each peak that
   #expected_observed_chis would include (i.e., peaks with a decay particle or
   annihilation gamma), in that same order, with derivative information
   propagated through shielding transmission, volumetric-source integration
   (via #DistributedSrcCalcT and #self_shielding_integration_imp),
   and - by numeric differencing re-seeded into the Jet - nuclide age.

   No logging; unlike #DoEval, exceptions (including CancelException) propagate.
   */
  template<typename T>
  std::vector<T> expected_peak_counts_imp( const std::vector<T> &params,
                                           NucMixtureCache &mixturecache ) const;

  /** Which calculators #build_volumetric_calculators makes. */
  enum class VolumetricCalcSet : int
  {
    /** One per (source nuclide, clustered line energy): the line counts. */
    Lines,

    /** Those, and one per (volumetric nuclide, sum-peak window without a line of it): the pure
     cascade sums into the sum-peak windows (#m_sumPeakWindows), see
     DistributedSrcCalcT::m_cascadePureSumTol. */
    LinesAndPureSums,

    /** Only the pure cascade-sum calculators. */
    PureSums
  };//enum class VolumetricCalcSet

  /** Builds the volumetric-source (self-attenuating and trace) calculators for the
   given parameters - one per (source nuclide, clustered gamma energy) - with their
   `m_srcVolumetricActivity` set, ready to integrate.  The per-shell composition
   metadata (density, effective AN, hydrogen fraction) is also filled in.

   Used by #expected_peak_counts_imp, and by #computeEffectiveShielding; defined in
   GammaInteractionCalc_imp.hpp.
   */
  template<typename T>
  /** `log_info`, when non-null (only meaningful for the T=double instantiation), routes the
   per-source clustering through the logging #cluster_peak_activities overload so the
   `PeakDetailSrc` entries (cpsAtSource / countsAtSource) get filled.  That is the only thing the
   display path needs from this that the fit path does not - so both can share one builder rather
   than keeping a second, cascade-blind copy of the volumetric model.
   */
  std::vector<std::unique_ptr<DistributedSrcCalcT<T>>> build_volumetric_calculators(
                          const std::vector<T> &params,
                          NucMixtureCache &mixturecache,
                          const std::vector<std::pair<double,double>> &energie_widths,
                          std::vector<PeakDetail> *log_info = nullptr,
                          const VolumetricCalcSet which = VolumetricCalcSet::Lines ) const;

  /** The detected rate (per second of live time) a volumetric calculator integrated: its integral
   times its activity density, times the intrinsic efficiency for the flat-disk model (which
   integrates the solid angle only).  Shared by every place that reads a calculator's result.
   Defined in GammaInteractionCalc_imp.hpp.
   */
  template<typename T>
  T volumetricCalculatorRate( const DistributedSrcCalcT<T> &calculator ) const;

  /** The user-set lateral offsets of the source assembly from the detector axis -
   see #ShieldSourceConfig::source_offsets.
   */
  double sourceOffsetX() const;
  double sourceOffsetY() const;

  /** The true line-of-sight distance from the assembly center to the detector,
   sqrt( distance^2 + offsetX^2 + offsetY^2 ).
   */
  double trueSourceToDetectorDistance() const;

  /** Computes the effective (attenuation-weighted) shielding each sources gammas
   traverse, per gamma energy of the fit peaks - the inputs needed for GADRAS
   shield-scatter based cascade-summing corrections.

   A post-fit diagnostic; call with the final fit parameters.  Defined in
   GammaInteractionCalc_imp.hpp.
   */
  std::vector<EffectiveShieldingInfo> computeEffectiveShielding( const std::vector<double> &params,
                                                     NucMixtureCache &mixturecache,
                                                     std::vector<std::string> *warnings = nullptr ) const;

  /** For display: up to `max_lines` of the lines the volumetric sources are integrated along, drawn
   in proportion to the counts each contributes at the gamma nearest `energy` (keV), or at the one
   contributing the most counts when `energy <= 0` - pooled over every source emitting it.  No
   energies when no source is integrated on the line path (e.g. the flat-disk efficiency is used).

   A diagnostic like #computeEffectiveShielding; call with the parameters to show.
   */
  VolumetricLineSample sampleVolumetricLines( const std::vector<double> &params,
                                              const double energy,
                                              const size_t max_lines ) const;

  /** Templated equivalents of the same-named double-valued accessors below;
   defined in GammaInteractionCalc_imp.hpp.
   */
  template<typename T>
  T activity_imp( const SandiaDecay::Nuclide *nuclide, const std::vector<T> &params ) const;
  template<typename T>
  T age_imp( const SandiaDecay::Nuclide *nuclide, const std::vector<T> &params ) const;
  template<typename T>
  T activityOfSelfAttenSource_imp( const SandiaDecay::Nuclide *nuclide, const std::vector<T> &params ) const;
  template<typename T>
  T massFractionOfElement_imp( const size_t material_index, const SandiaDecay::Nuclide *nuc,
                               const std::vector<T> &params ) const;
  template<typename T>
  T volumeOfMaterial_imp( const size_t matn, const std::vector<T> &params ) const;
  template<typename T>
  T sphericalThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T cylindricalRadiusThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T cylindricalLengthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T rectangularWidthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T rectangularHeightThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T rectangularDepthThickness_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T arealDensity_imp( const size_t materialNum, const std::vector<T> &params ) const;
  template<typename T>
  T atomicNumber_imp( const size_t materialNum, const std::vector<T> &params ) const;

  /** Templated equivalent of #cluster_peak_activities (no logging).

   When T is a ceres::Jet and `age` carries derivative information, the
   derivative of each gammas yield with respect to age is computed by numeric
   differencing (the decay calculations are not templatable), and chained into
   the result - same approach as RelActCalcAuto.
   */
  template<typename T>
  static void cluster_peak_activities_imp( std::map<double,T> &energy_count_map,
                  const std::vector<std::pair<double,double>> &energie_widths,
                  SandiaDecay::NuclideMixture &mixture,
                  const T &act, const T &age,
                  const double photopeakClusterSigma,
                  const double energyToCluster,
                  const bool accountForDecayDuringMeas,
                  const double measDuration );

  void log_shield_info( const std::vector<double> &params,
                        const std::vector<double> &error_params,
                        const std::vector<ShieldingSourceFitCalc::SourceFitDef> &fit_src_info,
                        std::vector<ShieldingDetails> &info ) const;
  
  void log_source_info( const std::vector<double> &params,
                        const std::vector<double> &error_params,
                        const std::vector<ShieldingSourceFitCalc::SourceFitDef> &fit_src_info,
                        std::vector<SourceDetails> &info ) const;
  
  
  /** Not copyable: the resolved response and the detector-side ray sets are memoised against the
   `const` geometry and shielding stack, which an assignment could not carry over (and the copy
   constructor is already implicitly deleted by the mutex members).  Build a fresh object through
   #create instead. */
  ShieldingSourceChi2Fcn( const ShieldingSourceChi2Fcn & ) = delete;
  ShieldingSourceChi2Fcn &operator=( const ShieldingSourceChi2Fcn & ) = delete;

  /** The increase in chi2 that corresponds to a one-sigma parameter uncertainty.

   Always 1.0 for a chi2 (rather than log-likelihood) objective.  Used when walking a
   chi2 profile out to estimate an uncertainty.
   */
  double oneSigmaChi2Increase() const;

  size_t numExpectedFitParameters() const;

  //nuclide(...) throws std::runtime_error if an invalid number is passed in
  const SandiaDecay::Nuclide *nuclide( const size_t nuclide_index ) const;

  /** Returns activity for a given nuclide.
   
   If a self-atten source, will be calculated using `activityOfSelfAttenSource(...)`.
   If a trace source, will return activity in the units the trace source is defined (so total act, or per cm3, or m2, or per gram).
   
   Will throw `runtime_exception` if params is wrong size or invalid nuclide passed in.
   */
  double activity( const SandiaDecay::Nuclide *nuclide,
                   const std::vector<double> &params ) const;
  double activityUncertainty( const SandiaDecay::Nuclide *nuclide,
                  const std::vector<double> &params,
                  const std::vector<double> &errors ) const;
  /**
   
   Will throw `runtime_exception` if params is wrong size or invalid nuclide passed in.
   */
  double age( const SandiaDecay::Nuclide *nuclide,
                   const std::vector<double> &params ) const;
  size_t nuclideIndex( const SandiaDecay::Nuclide *nuclide ) const;

  /** Index, into the fit parameters, of the nuclides activity parameter.  Note: for
   self-attenuating sources this parameter is unused (activity comes from the mass fraction).
   */
  size_t activityParameterIndex( const SandiaDecay::Nuclide *nuclide ) const;

  /** Returns whether or not the nuclide is a self-attenuating source. */
  bool isSelfAttenSource( const SandiaDecay::Nuclide *nuc ) const;
  
  /** Returns whether or not the nuclide is a trace source. */
  bool isTraceSource( const SandiaDecay::Nuclide *nuc ) const;
  
  std::vector<const SandiaDecay::Nuclide *> traceNuclidesForMaterial( const size_t material_index ) const;
  
  /** Returns the trace source activity type for a nuc.
   
   Throws exception if nuc is not a trace source.
   */
  GammaInteractionCalc::TraceActivityType traceSourceActivityType(
                                                          const SandiaDecay::Nuclide *nuc ) const;
  
  /** Returns relaxation length for a nuclide.
   
   Throws exception if nuc is not a trace source, or not TraceActivityType::ExponentialDistribution.
   */
  double relaxationLength( const SandiaDecay::Nuclide *nuc ) const;
  
  /** Returns whether or not the nuclide is a self-attenuating OR trace source. */
  bool isVolumetricSource( const SandiaDecay::Nuclide *nuc ) const;
  
  /** Returns the volume of a material; note does not include the volume of inner shieldings. */
  double volumeOfMaterial( const size_t materialN, const std::vector<double> &params ) const;
  
  /** Returns the uncertainty on the volume, taking inner dimensions, outer dimensions, and all dimensions to be independent.  */
  double volumeUncertaintyOfMaterial( const int materialN, const std::vector<double> &params,
                                      const std::vector<double> &errors ) const;
  
  /** Returns the activity of the specified nuclide that is a self-attenuating source.
   
   Throws exception if nuclide is nullptr, or not a self-attenuating source.
   */
  double activityOfSelfAttenSource( const SandiaDecay::Nuclide *nuclide,
                                      const std::vector<double> &params ) const;
  
  /** Returns the total activity of the specified nuclide.
   
   Note: for trace sources, the #activity function returns the display activity (so either total, per cc, or per g) for the trace sources.
   
   Throws exception if nuclide is nullptr.
   */
  double totalActivity( const SandiaDecay::Nuclide *nuc, const std::vector<double> &params ) const;
  
  /** Similar to totalActivity, but returns its uncertainty. */
  double totalActivityUncertainty( const SandiaDecay::Nuclide *nuc,
                                   const std::vector<double> &params,
                                   const std::vector<double> &paramErrors ) const;
  
  
  size_t numNuclides() const;
  size_t numMaterials() const;
  
  bool isSpecificMaterial( const size_t materialNum ) const;
  bool isGenericMaterial( const size_t materialNum ) const;
  
  //material(): will throw exception if invalid materialNum, and will return
  //  nullptr if a generic material.
  std::shared_ptr<const Material> material( const size_t materialNum ) const;
  
  //sphericalThickness(...): will throw std::runtime_exception if material is a generic
  //  material
  double sphericalThickness( const size_t materialNum,
                    const std::vector<double> &params ) const;

  double cylindricalRadiusThickness( const size_t materialNum,
                            const std::vector<double> &params ) const;
  double cylindricalLengthThickness( const size_t materialNum,
                                    const std::vector<double> &params ) const;
  double rectangularWidthThickness( const size_t materialNum,
                                    const std::vector<double> &params ) const;
  double rectangularHeightThickness( const size_t materialNum,
                                   const std::vector<double> &params ) const;
  double rectangularDepthThickness( const size_t materialNum,
                                    const std::vector<double> &params ) const;
  
  
  //arealDensity(...): will throw std::runtime_exception if material is a
  //  specific material
  double arealDensity( const size_t materialNum,
                       const std::vector<double> &params ) const;

  //atomicNumber(...): will throw std::runtime_exception if material is a
  //  specific material
  double atomicNumber( const size_t materialNum,
                       const std::vector<double> &params ) const;

  const std::vector<PeakDef> &peaks() const;

  /** Note: the `setBackgroundPeaks(...)` function has scaled these peaks by the background normalization factor. */
  const std::vector<PeakDef> &backgroundPeaks() const;
  double backgroundNormalizationFactor() const;

  /** Energies (keV) of the peaks included in the fit - the same inclusion
   rule and ordering as the fit residuals, so per-peak quantities line up
   one-to-one with them.
   */
  std::vector<double> includedPeakEnergies() const;

  /** Row-major NxN fractional detector-efficiency covariance among the
   included peaks (see #includedPeakEnergies), through the same model and
   geometry #pointSourceFepEff evaluates the point sources with - so its
   diagonal is that evaluation's (sigma/value)^2 (a developer check asserts
   it).  A CeeLo response's model envelopes (regime floor, transfer envelope,
   near-field penalty) are fully correlated common modes in it, a fitted
   curve's coefficient covariance is strongly correlated between nearby
   energies; `model_part`, when given, receives the envelope-only matrix.
   When #dropsAssumedEffUncert, the returned matrix IS the envelope-only one.
   Empty if the detector has no uncertainty information, or it is all zero.

   TODO: volumetric sources use the point-source position's covariance; the per-element sigma of
   the line integral is discarded, so close-in extended sources are likely under-covered.

   Consumed by #peakEffFracUncerts (displayed marginal pulls) and by
   ShieldingSourceFitCalc's GLS whitening of the fit residuals, so a
   common-mode efficiency error maps ~1:1 onto activity rather than being
   averaged down by sqrt(num-peaks).
   */
  std::vector<double> peakEffFracCovariance( std::vector<double> *model_part = nullptr ) const;

  /** Whether #peakEffFracCovariance leaves out an assumed efficiency uncertainty: the DRF states
   none of its own (DetectorPeakResponse::statesOwnEfficiencyUncert) and
   `ShieldingSourceFitOptions::drf_uncert_include_assumed` is false, so only the geometry-model
   envelope is used.
   */
  bool dropsAssumedEffUncert() const;

  /** Square root of the diagonal of #peakEffFracCovariance - the per-peak
   1-sigma fractional efficiency uncertainty envelope; `model_uncerts`, when
   given, receives the model-envelope part of each.  Empty if the detector
   has no uncertainty information.
   */
  std::vector<double> peakEffFracUncerts( std::vector<double> *model_uncerts = nullptr ) const;


  /** Detector-efficiency validity flag for each included peak (same ordering
   as #includedPeakEnergies), evaluated at the fit geometry (distance and any
   source offset) - i.e. the DetectorPeakResponse::EffEval::flag the forward
   model sees.  Non-Ok flags mark queries outside the response's validated
   regime (near-field below the validity floor, refuse-grade off-axis,
   collimator shadowing, energy clamping) and should be surfaced as fit
   warnings.  Empty for fixed-geometry detectors or when no detector is set.
   */
  std::vector<std::pair<double,DetectorPeakResponse::EffFlag>> peakDrfEffFlags() const;

  /** The detector-efficiency model the POINT sources of this fit are evaluated with - the same
   resolution as #resolvedVolumetricEffMethod, so one model serves every emitter in the problem:
   the resolved response when there is one (#PointEffModel::Response), else the flat-disk model, or
   the intrinsic curve for a fixed-geometry DRF.  See #pointSourceFepEff.
   */
  ShieldingSourceFitCalc::PointEffModel pointSourceEffModel() const;

  /** Human-readable name of a #ShieldingSourceFitCalc::PointEffModel, for the calc log. */
  static const char *pointEffModelName( const ShieldingSourceFitCalc::PointEffModel model );

  /** Absolute full-energy-peak / total efficiency for a POINT source of this fit - at the assembly
   centre, offset by the source offsets, seen from the detector face at the fit distance - through
   the model #pointSourceEffModel names.

   THE single rule for a point source's efficiency, used by the fit path
   (#expected_peak_counts_imp), the display path (#energy_chi_contributions), the cascade-summing
   partner legs (#applyCascadeToClusterMap), #peakDrfEffFlags and #peakEffFracCovariance - so the
   numbers the user sees cannot come from a different model than the fit used.  When the resolved
   CeeLo response is in play the query goes through the ray fan #buildDetectorSideRays traced once
   for this fit, and the result is memoised per energy (the geometry is fixed for the life of the
   function object), so repeated evaluations cost a map lookup rather than a 2048-ray trace.
   Thread-safe.  Requires a valid detector (callers keep the no-detector fallback themselves).
   */
  DetectorPeakResponse::EffEval pointSourceFepEff( const double energy ) const;
  DetectorPeakResponse::EffEval pointSourceTotEff( const double energy ) const;

  /** The acceptance-weighted direction moments of photons of `energy` from the point sources -
   `fep` for full-energy detection, else any deposit - through the same model and geometry as
   #pointSourceFepEff: the resolved response's ray fan, else the flat-disk cone.  They set the
   finite-solid-angle gamma-gamma angular correlation of the cascade-summing correction
   (CascadeSummingCalc::DirectionMomentsFcn).  False for a fixed-geometry DRF, whose geometry is
   unknown (the correlation then takes its collinear limit).  Thread-safe.
   */
  bool pointSourceDirectionMoments( const double energy, const bool fep,
                                    ceelo::DirectionMoments &moments ) const;

  /** The query geometry the point-source evaluations use: polar angle from the detector axis and
   azimuth of the source offsets, and the straight-line source-to-detector-face distance. */
  void pointSourceEvalGeometry( double &theta, double &phi, double &true_dist ) const;

  /** What this fit asks of the detector's Monte-Carlo characterization at `params` (the shells'
   fitted extents): see #detector_use_needs; total efficiency whenever cascade summing is computed
   (lines or sum peaks). */
  CeeLoUtils::McUseNeeds detectorUseNeeds( const std::vector<double> &params ) const;

  /** The crystal the model #pointSourceEffModel names places behind the detector face (both
   PhysicalUnits): the resolved response's crystal disk at its endcap offset
   (#PointEffModel::Response), else the DRF's stated diameter and setback (the flat-disk model);
   zero for a fixed geometry.  The two need not agree (see
   DetectorPeakResponse::modeledCrystalSetback), so anything that splits this fit's efficiency into
   "intrinsic x solid angle" takes the crystal from here.  (The volumetric cascade-summing partner
   legs deliberately do NOT - see DistributedSrcCalcT::cascade_correction_factor.)
   */
  void modelCrystalPlacement( double &diameter, double &setback ) const;

  double distance() const;

  double liveTime() const;
  double realTime() const;

  /** The input this object was created from, kept verbatim.

   Notably `ShieldSourceInput::foreground_peaks` holds _all_ the peaks that were given, including
   the ones not used in the fit; `peaks()`, in contrast, holds only the peaks the fit uses.

   Copying this, changing which peaks are flagged `useForShieldingSourceFit()`, and calling
   `create(...)` again gives a function object with an identical parameter layout, so a fitted
   parameter vector can be applied to it directly.
   */
  const ShieldSourceInput &createInput() const;

  /** The cascade-summing calculator built for this object, or null when the correction is off.
   Hand this to `ShieldSourceInput::reuse_cascade_calc` when re-creating for the same scene.
   */
  const std::shared_ptr<const CascadeSummingCalc> &cascadeCalc() const;

  /** True if a peak has an entry in the fit's model: a nuclide's gamma or x-ray, an annihilation
   gamma, or a sum peak.  The one inclusion rule the forward models, the residuals, and the
   efficiency covariance share, so their per-peak quantities line up.
   */
  static bool peakHasModelEntry( const PeakDef &peak );

  /** Whether the fit corrects for random (pile-up) summing; see
   ShieldingSourceFitCalc::RandomSumSpec.  When it does, the last fit parameter is the resolving
   time, in microseconds (#randomSumParIndex).
   */
  bool randomSumEnabled() const;

  /** Index of the resolving-time parameter (in microseconds); throws if #randomSumEnabled is false. */
  size_t randomSumParIndex() const;

  /** The resolving time (PhysicalUnits) at `params`; zero when the correction is off. */
  double randomSumTime( const std::vector<double> &params ) const;

  /** Whether the resolving time is a fit parameter (rather than held at the entered value). */
  bool randomSumTimeIsFit() const;

  /** The recorded count rate of the foreground spectrum (counts per PhysicalUnits time). */
  double randomSumTotalRate() const;

  /** The upper limit the resolving time is fit within (PhysicalUnits). */
  double randomSumTimeUpper() const;

  /** For each of #peaks: K, such that tau*K is the number of random-sum counts summed into that
   peak from pairs of the foreground's peaks (SumPeakUtils::random_sum_k).  Empty when off. */
  const std::vector<double> &randomSumK() const;

  /** Notes on the sum peaks marked for the fit: those that could not be used, and why, and cautions
   about those used that may not be modelled well (e.g., a cascade part that is not computed). */
  const std::vector<std::string> &randomSumNotes() const;

  /** Notes on age fits that were changed to be consistent with the peaks used; see
   `ShieldingSourceFitCalc::sanitize_age_fits(...)`. */
  const std::vector<std::string> &ageFitNotes() const;

  /** How well the peaks used determine the age, for each age-defining nuclide whose age is fit. */
  struct AgeFitInfo
  {
    std::shared_ptr<const AgeSensitivity::AgeConstraint> constraint;
    /** The upper bound of the age parameter. */
    double max_age = 0.0;
    /** If `max_age` was set from where these peaks stop distinguishing ages. */
    bool max_age_from_data = false;
  };//struct AgeFitInfo

  /** Returns nullptr if the age of `definer` is not fit. */
  const AgeFitInfo *ageFitInfo( const SandiaDecay::Nuclide *definer ) const;

  /** The number of sum peaks in #peaks. */
  size_t numSumPeaks() const;

  /** For each of `createInput().foreground_peaks`: whether it is one of #peaks. */
  const std::vector<bool> &inputPeakUsed() const;

  /** Whether `peak` is a sum peak of this fit whose two lines are a decay cascade of a fit nuclide,
   so its expected counts include cascade sums. */
  bool sumPeakHasCascadePart( const PeakDef &peak ) const;

  const std::shared_ptr<const DetectorPeakResponse> &detector() const;

  const ShieldingSourceFitCalc::ShieldingSourceFitOptions &options() const;

  /** The volumetric-efficiency method actually used, after resolving
   `options().volumetric_eff_method` against the DRF - never #VolumetricEffMethod::Auto.
   Reported so a fit that silently fell back (e.g. to flat-disk) is visible in the results.
   */
  ShieldingSourceFitCalc::VolumetricEffMethod resolvedVolumetricEffMethod() const;

  /** Whether the scene, as the fit starts, reaches beside or behind the detector - past the
   detector-face plane.  Such a scene needs a detector response with a modelled geometry, and the
   detector's outside (#detector_enclosure_clearance), not the face plane, is what limits it.
   Decided once, in #create, from the starting dimensions: a fit that starts in front of the face
   keeps the face plane as its limit. */
  bool extendedScene() const;

  /** For an extended scene: throws if the assembly's outermost shell (or the bare point source),
   at `params`, touches or overlaps the detector's outside. */
  void checkExtendedSceneClearance( const std::vector<double> &params ) const;

  /** For an extended scene: whether the assembly's outermost shell (or the bare point source), at
   `params`, reaches past the plane of the crystal's back face - where the efficiency rests on the
   housing the detector response describes behind the crystal. */
  bool reachesBehindCrystal( const std::vector<double> &params ) const;

  /** Human-readable note on how #resolvedVolumetricEffMethod was arrived at (e.g.
   "Auto -> MC transfer", or a fallback reason); empty when the request was used as-is.
   */
  const std::string &volumetricEffResolveNote() const;

  /** Non-empty when an EXPLICITLY requested near-field method (MCTransfer / EffTran / ImportedGrid) could not be
   honored and the fit fell back to the best model the DRF still offers (its attached response, else
   flat-disk).  Distinct from #volumetricEffResolveNote: a note is informational (including every
   `Auto` resolution), whereas this says the user asked for something specific and did not get it,
   and is surfaced in `ModelFitResults::errormsgs`.
   */
  const std::string &volumetricEffResolveError() const;

  /** Which volumetric-efficiency method `requested` resolves to for `drf`, considering only what the
   DRF can offer - no transfer response is built, nothing is cached, and it is safe to call on every
   UI change.

   Shared by #resolveVolumetricEffMethod and by the GUI's "-> EFFTRAN transfer" status text, so the
   status cannot claim one thing while the fit does another.  The fit may still downgrade further if
   *building* the chosen response (or its detector-side ray sets) throws, which this (deliberately)
   cannot predict.

   `Auto` policy - ONE model per fit, for point and volumetric sources alike: the response the DRF
   carries (its attached MC or transfer response, whatever its profile - the user or the loader put
   it there deliberately, and it is what the DRF's own queries already use), else an EFFTRAN transfer
   through the DRF's geometry, else flat-disk.  There is no far-field step-down to flat-disk: the
   line quadrature makes the response cheap at any distance, and a far-field transfer reproduces the
   measured curve to within its anchor, so stepping down would only buy a second model in the same
   fit.  Flat-disk remains available by name, for both source kinds, as the escape hatch.  A DRF
   carrying an imported .par efficiency grid resolves to #VolumetricEffMethod::ImportedGrid.
   */
  static ShieldingSourceFitCalc::VolumetricEffMethod resolveVolumetricEffMethodForDrf(
                      const std::shared_ptr<const DetectorPeakResponse> &drf,
                      const ShieldingSourceFitCalc::VolumetricEffMethod requested );

  const std::vector<ShieldingSourceFitCalc::ShieldingInfo> &initialShieldings() const;
  

  //observedPeakEnergyWidths(): get energy sorted pairs of peak means and widths
  static std::vector< std::pair<double,double> > observedPeakEnergyWidths(
                                                              const std::vector<PeakDef> &peaks );

  /** The window a line of `energy` (keV) is clustered into: the nearest of `energie_widths`
   ({energy, sigma}, sorted by energy - #observedPeakEnergyWidths) within `cluster_sigma` of its
   sigma, measured in each candidate's own sigma; an exact energy match always wins.  With
   `cluster_sigma <= 0` only an exact match is taken.  Returns `energie_widths.end()` when there is
   none.  The rule #cluster_peak_activities and #cluster_peak_activities_imp use.
   */
  static std::vector<std::pair<double,double>>::const_iterator nearestClusterWindow( const double energy,
                                        const std::vector<std::pair<double,double>> &energie_widths,
                                        const double cluster_sigma );

  /** The full-energy-peak HALF-window (keV) the survival-removal coefficient credits at, for a
   line of `energy` (keV): the fitted peak's FWHM/2 when a fitted peak sits on the line, else the
   detector's resolution, else #sm_default_fep_window_keV.  `energie_widths` is
   #observedPeakEnergyWidths of the fit's peaks.  Shared by the volumetric and point-source paths
   so both credit the same window (see the policy note at the definition).
   */
  double fepWindowKeV( const double energy,
                       const std::vector<std::pair<double,double>> &energie_widths ) const;

  /** The optical depth of a material shielding layer, for a point source's full-energy peak at
   `energy` (keV): `chord` times the FEP survival-removal coefficient (in-window Compton credit and
   Rayleigh deflection loss; see #fep_survival_removal_coefficient), with the window from
   #fepWindowKeV.  The ONE rule the fit, the cascade functors, and the reported per-peak values
   (#energy_chi_contributions) all use, so what is reported is what was minimised.
   */
  template<typename T>
  T pointLayerOpticalDepth( const Material *material, const double energy, const T &chord,
                            const std::vector<std::pair<double,double>> &energie_widths ) const;

  /** Whether point sources take their efficiency from #pointFanFepEfficiencies: an extended scene
   (see #extendedScene) on the response model. */
  bool usePointFan() const;

  /** For an extended scene's point sources: the full-energy-peak efficiency at each of `energies`
   with the shielding and the air taken ray by ray over the response's fan - in place of the
   central-ray shield chords, the air path to the face centre, and #pointSourceFepEff, none of which
   describes a source beside or behind the detector, whose photons reach the crystal from a wide
   spread of directions.

       eff(E) = P(E) sum_i w_i(E) exp( -sum_l mu_l(E) c_l,i - tau_generic(E) - mu_air(E) a_i )

   P the response's prefactor and w_i its per-ray kernel weights at the source position (their
   sum is the unshielded kernel, so with nothing in the way this IS #pointSourceFepEff); c_l,i ray
   i's chord through shell l and a_i its air path from the outermost shell to the detector's
   outside; mu_l the shell's FEP removal coefficient (#pointLayerOpticalDepth) at its chord along
   the fan's mean direction.  Defined in GammaInteractionCalc_imp.hpp. */
  template<typename T>
  std::vector<T> pointFanFepEfficiencies( const std::vector<T> &params,
                                          const std::vector<double> &energies,
                                          const std::vector<std::pair<double,double>> &energie_widths ) const;

  /** #pointFanFepEfficiencies, or with `total` the any-deposit efficiency: the response's total
   prefactor and total-kernel weights, each ray attenuated by the plain total coefficient (a
   scattered photon still deposits). */
  template<typename T>
  std::vector<T> pointFanEfficiencies( const std::vector<T> &params,
                                       const std::vector<double> &energies,
                                       const std::vector<std::pair<double,double>> &energie_widths,
                                       const bool total ) const;

  /** Fallback FEP half-window when neither a fitted peak nor a detector resolution is available. */
  static constexpr double sm_default_fep_window_keV = 1.0;

  //cluster_peak_activities(...): clusters the number of decays per second
  //  by energies.  If photopeakClusterSigma>0.0, then all gamma lines nearby
  //  a peaks mean will be considered to contribute to that peak.  'Nearby'
  //  is defined by 'energie_widths' - the energy and sigma of fit peaks.
  //  The same 'energie_widths' must be used with all subsequent calls using
  //  the same 'energy_count_map' (this is unchecked, so dont violate it).
  //  energie_widths should consist of the true photopeak energies, and not
  //  the detected energy.
  //  It is also assumed that the Nuclides have been added to the mixture
  //  with an activity of 1.0*sm_activityUnits (this will be divided out then
  //  multiplied by 'act'), at an initial age of 0.0.
  //  There must be exactly one parent nuclide in 'mixture' or an exception will
  //  be thrown.
  //  If energyToCluster is > 0.0, then only photopeaks within
  //  photopeakClusterSigma in mixture will be clustered and added to
  //  energy_count_map.  If energyToCluster <= 0.0, then all photopeaks in
  //  mixture will be clustered and added to energy_count_map.
  // @param accountForDecayDuringMeas If true, a correction will be made for the decay
  //        of the nuclides during the measurement (i.e., for nuclides without prodginy,
  //        the total counts for each energy that are output will be lower than without
  //        this correction, causing data to fit a higher activity; if prodginy are
  //        involved, the correction could go in either direction), with the specified
  //        activity cooresponding to the begining of the measurement.
  // @param measDuration The duration of the measurement, in seconds; only used if
  //        `accountForDecayDuringMeas` is also used.
  static void cluster_peak_activities( std::map<double,double> &energy_count_map,
                  const std::vector< std::pair<double,double> > &energie_widths,
                  SandiaDecay::NuclideMixture &mixture,
                  const double act,
                  const double thisAge,
                  const double photopeakClusterSigma,
                  const double energyToCluster,
                  const bool accountForDecayDuringMeas,
                  const double measDuration,
                  std::vector<GammaInteractionCalc::PeakDetail> *log_info
              );


  //returns the chi computed from the expected verses observed counts; one
  //  chi2 for each peak energy.  Each returned entry is {energy,chi,scale,PeakColor,ScaleUncert},
  //  where scale is observed/expected
  //
  //  `eff_frac_uncerts`, when non-null, holds the per-peak fractional detector-
  //  efficiency uncertainties (same inclusion rule and order as
  //  #includedPeakEnergies, i.e. one entry per included peak); each peaks
  //  denominator is then inflated to sqrt(stat^2 + (expected*frac)^2) so the
  //  displayed chi agrees with the GLS-whitened (Ceres) fit that accounts for
  //  the DRF uncertainty.  Pass null (or when the DRF has no uncertainty info)
  //  for the historical statistics-only behavior.
  //  `eff_flags`, when non-null, holds the per-peak detector-efficiency
  //  validity flags (from #peakDrfEffFlags, same inclusion rule and order) to
  //  record on the PeakDetail log entries; `eff_frac_uncerts_model` likewise
  //  the model-envelope part of `eff_frac_uncerts` (PeakDetail::drfEffFracUncertModel).
  //  `eff_frac_uncerts` governs the displayed observed-uncertainty column, and
  //  hence `numSigmaOff`, which is the MARGINAL pull
  //  (obs - exp)/sqrt(stat^2 + exp^2*C_ii) - a genuine per-peak sigma taken from
  //  the diagonal of the same covariance the correlated fit minimizes.  A GLS
  //  whitened residual would NOT be usable here: it mixes peaks in Cholesky
  //  order, so it is not a property of any one peak and cannot be read as a
  //  pull-vs-energy trend (see ShieldSourcePullTrend).  The full whitening
  //  matrix is still reported, on `ModelFitResults::efficiency_whitening`.
  //  `random_sum_in_counts`, when non-null, holds for each of `peaks` (not just the included ones)
  //  the random-sum counts summed into it (tau*K), added to its expected counts, but not
  //  attributed to any source nuclide.
  static std::vector<PeakResultPlotInfo> expected_observed_chis(
                              const std::vector<PeakDef> &peaks,
                              const std::vector<PeakDef> &backgroundPeaks,
                              const std::map<double,double> &energy_count_map,
                              std::vector<GammaInteractionCalc::PeakDetail> *log_info = nullptr,
                              const std::vector<double> *eff_frac_uncerts = nullptr,
                              const std::vector<std::pair<double,DetectorPeakResponse::EffFlag>> *eff_flags = nullptr,
                              const std::vector<double> *eff_frac_uncerts_model = nullptr,
                              const std::vector<double> *random_sum_in_counts = nullptr );
protected:
  
  //Shared with m_zombieCheckTimer, that may set it when this object is already gone
  const std::shared_ptr<std::atomic<CalcStatus>> m_cancel;
  
  //Used to determine if m_guiUpdateInfo related stuff should be checked on
  std::atomic<bool> m_isFitting;
  
  std::shared_ptr<GuiProgressUpdateInfo> m_guiUpdateInfo;
  
  //Sometimes self attenuating fits can run-away and never end - protect against it
  std::mutex m_zombieCheckTimerMutex;
  std::shared_ptr<boost::asio::deadline_timer> m_zombieCheckTimer;
  
  double m_distance;

  /** Lateral offsets of the source assembly from the detector axis - see
   #ShieldSourceConfig::source_offsets.  Set by #create; never fit.
   */
  double m_sourceOffsets[2] = { 0.0, 0.0 };

  /** The outermost material shell's cumulative dimensions at `params` (as #detector_face_clearance
   takes them); false, with zeros, when there is no material shell. */
  bool outerShellDims( const std::vector<double> &params, double outer[3] ) const;

  /** See #extendedScene. */
  bool m_extendedScene = false;
  double m_liveTime;

  std::vector<PeakDef> m_peaks;

  /** The live time normalization factor (or user overrided value) for the background spectrum. */
  double m_backgroundPeakScale;

  /** The peak area and area uncertainty have been scaled by `m_backgroundPeakScale` (see `setBackgroundPeaks(...)` function).
   TODO: stop scaling peaks by this factor, and just use this factor during the computations.
   */
  std::vector<PeakDef> m_backgroundPeaks;


  std::shared_ptr<const DetectorPeakResponse> m_detector;

  /** The input `create(...)` was given, kept verbatim.

   The chi2 evaluation itself does not use this - it is kept so that after the fit, the per-peak
   supplemental information (detection-limit checks, and the activities implied by peaks not used in
   the fit) can be computed by building a second function object over an augmented peak list.
   Keeping the input exactly as it came in is what guarantees the second object lays its parameters
   out identically, so the fitted parameter values can be applied to it directly.
   */
  ShieldSourceInput m_create_input;

  const std::vector<ShieldingSourceFitCalc::ShieldingInfo> m_initial_shieldings;
  
  std::vector<const SandiaDecay::Nuclide *> m_nuclides; //sorted alphabetically and unique
  
  const GeometryType m_geometry;
  
  ShieldingSourceFitCalc::ShieldingSourceFitOptions m_options;

  /** Cascade (true-coincidence) summing corrections; non-null only when
   `m_options.correct_for_cascade_summing` is set (see
   ShieldingSourceChi2Fcn::create, which validates the DRF has the needed
   total-efficiency info and throws otherwise).  Immutable after creation;
   safe for the fit worker threads.
   */
  std::shared_ptr<const CascadeSummingCalc> m_cascadeCalc;

  /** What the DRF's FEP curve must be divided by for the per-decay efficiency the cascade engine
   needs: 1, except for a per-gram / per-area fixed-geometry DRF (see
   MakeFixedGeomResponse::perDecayFepScale).  Set in #create when #m_cascadeCalc is.
   */
  double m_cascadeFepScale = 1.0;

  /** The air attenuation coefficient at every #m_cascadeCalc partner energy (`allPartnerEnergies()`
   order), tabulated once in #create rather than per evaluation.  Empty when #m_cascadeCalc is null.
   */
  std::vector<double> m_cascadePartnerAirMu;

  /** The held single-scatter correction (#cascadeScatterCorrection), its ratios per
   `m_cascadeCalc->allPartnerEnergies()`.  Replaced only between solves; the mutex is for readers
   on other threads (the progress callback's provisional results). */
  std::shared_ptr<const CascadeScatterModel::Correction> m_cascadeScatter;
  mutable std::mutex m_cascadeScatterMutex;

  /** Why the latest #computeCascadeScatterCorrection could not compute the correction (the model
   threw), else empty.  Guarded by #m_cascadeScatterMutex. */
  mutable std::string m_cascadeScatterError;

  /** The single-scatter model's correction for this problem at `params`; null when not in use.  Its
   scene holds only what the cascade summing reads (#cascadeActiveForNuclide, #hasPureCascadeSums): the
   source layers of such nuclides, and the centre point for a point source of one.  A failure of the model
   is noted in #m_cascadeScatterError, and gives null (production's partner totals stand). */
  std::shared_ptr<const CascadeScatterModel::Correction>
                        computeCascadeScatterCorrection( const std::vector<double> &params ) const;

  /** Whether `src`, at `src_age`, can sum at all in this problem: the cascade engine's estimate at
   the closest the source comes to the detector, unattenuated (an upper bound), moves some peak by
   1E-4 or more.  True when the estimate fails (apply the correction, to be safe).  Requires
   #m_cascadeCalc and #m_detector; false without them.  The volumetric calculators are corrected
   for cascade summing only for such nuclides (#build_volumetric_calculators). */
  bool cascadeActiveForNuclide( const SandiaDecay::Nuclide *src, const double src_age ) const;

  /** Whether `src`, at `src_age`, has a pure cascade sum into one of #m_sumPeakWindows (a window
   holding none of its lines).  Its lines need not be able to sum for that. */
  bool hasPureCascadeSums( const SandiaDecay::Nuclide *src, const double src_age ) const;

  /** The windows ({energy, tolerance} keV, as ceelo::PeakWindow) the pure cascade sums are computed
   into (CascadeSummingCalc::evaluateWindows with `report_pure_sums`): those of the sum peaks whose
   two lines are a decay cascade of a fit nuclide (when correcting for random summing), and the
   caller's `ShieldSourceInput::cascade_sum_windows`.  Sorted by energy, one per energy.
   #m_cascadeCalc is non-null when not empty.
   */
  std::vector<std::pair<double,double>> m_sumPeakWindows;  //{energy, tolerance}, keV

  /** Random-summing state, set in #create; see the accessors of the same names. */
  bool m_randomSum = false;
  bool m_randomSumTimeFit = false;
  double m_randomSumTotalRate = 0.0;
  double m_randomSumTimeUpper = 0.0;
  std::vector<double> m_randomSumK;
  std::vector<std::string> m_randomSumNotes;
  std::vector<bool> m_inputPeakUsed;

  std::vector<std::string> m_ageFitNotes;
  std::map<const SandiaDecay::Nuclide *,AgeFitInfo> m_ageFitInfo;

  /** One nuclide's point-source cascade correction, reduced to scalars.  See #m_cascadeCorrCache. */
  struct CascadeCorrEntry
  {
    double energy_keV = 0.0;
    double c_net = 1.0, c_in = 0.0;

    /** For a sum-peak window (#m_sumPeakWindows): if it holds a line of the nuclide (then the c_
     values apply to it), else its pure cascade-sum rate, per decay of the parent at the fit age. */
    bool found = true;
    double pure_sum_rate = 0.0;
  };

  /** Cross-evaluation memo of the point-source cascade corrections.

   The correction is a RATIO of efficiencies, so it depends on the geometry, the shieldings, the age
   and the DRF - and never on the source ACTIVITIES.  In the common case of fitting activities behind
   a fixed shield it is therefore the same number on every optimizer iteration and every autodiff
   pass, yet #applyCascadeToClusterMap recomputed it each time; that was ~14x the cost of a
   cascade-rich fit (Eu-152 at 10 cm: 70 s of engine work per fit, one evaluation's worth of it
   useful).

   Keyed on the nuclide, the scalar age and `PointSrcAttenContext::signature` - the exact scalar
   values of every quantity derived from the fit parameters that the correction reads.  Everything
   else the correction depends on (the response, the peak windows, the source offsets, the distance,
   the scatter augmentation, the shielding MATERIALS) is fixed for the life of this function object.

   Consulted ONLY when `PointSrcAttenContext::constant_in_params` holds, i.e. when nothing the
   correction depends on carries a derivative lane.  That guard is what makes it sound to store
   plain `double`s and lift them back with `T(c)`: with no active lane reaching the correction its
   derivative is exactly zero, so the cached scalar IS the value a recomputation would produce, Jets
   included.  An exact-scalar key alone would NOT be enough - `DynamicAutoDiffCostFunction` evaluates
   the residual ceil(N/16) times per Jacobian, each pass carrying a different active-lane subset at
   the SAME scalar point, so a value cached in one pass and reused in another would silently zero the
   derivatives belonging to that other pass.  With the guard, such a call simply misses the cache.

   `mutable` + mutex-guarded because evaluation is `const` and may be concurrent, following
   #m_lineCaches / #m_lineCacheMutex and `CascadeSummingCalc::m_cascades`.
   */
  mutable std::mutex m_cascadeCorrMutex;
  mutable std::map<std::pair<const SandiaDecay::Nuclide *,int>,
                   std::map<std::vector<double>,std::vector<CascadeCorrEntry>>> m_cascadeCorrCache;

  /** Cross-evaluation memo of #m_sumPeakWindows' cascade results, on the same terms as
   #m_cascadeCorrCache (whose mutex it shares); `CascadeCorrEntry::pure_sum_rate` is per decay of the
   parent at the fit age.
   */
  mutable std::map<std::pair<const SandiaDecay::Nuclide *,int>,
                   std::map<std::vector<double>,std::vector<CascadeCorrEntry>>> m_sumWindowCache;

  /** The volumetric-efficiency method actually used for this problem, after resolving
   `m_options.volumetric_eff_method` (Auto -> a concrete method) against the DRF.  Never
   #VolumetricEffMethod::Auto once #create has run.  Copied into every
   #DistributedSrcCalcT built for the integration. */
  ShieldingSourceFitCalc::VolumetricEffMethod m_resolvedVolEffMethod
                                    = ShieldingSourceFitCalc::VolumetricEffMethod::FlatDisk;

  /** The resolved absolute-FEP-efficiency response for volumetric sources (null for FlatDisk); built
   once by #resolveVolumetricEffMethod and shared (const) with the fit worker threads. */
  std::shared_ptr<const ceelo::DetectorResponse> m_volEffResponse;

  /** Human-readable note describing how the volumetric-efficiency method was resolved (e.g.
   "Auto -> MC transfer", or a fallback reason); empty when the request was used as-is.
   Exposed by #volumetricEffResolveNote, and carried into the reports via
   `ModelFitResults::volumetric_eff_note`. */
  std::string m_volEffResolveNote;

  /** See #volumetricEffResolveError - set only when an explicitly requested near-field method could
   not be honored. */
  std::string m_volEffResolveError;

  /** Resolves #m_options.volumetric_eff_method against #m_detector into #m_resolvedVolEffMethod +
   #m_volEffResponse (+ #m_volEffResolveNote / #m_volEffResolveError).  Builds the EFFTRAN transfer
   response when needed - so must run once, single-threaded, at the end of #create (the EFFTRAN build
   is not safe to construct concurrently, though the const evaluation is).

   NOT gated on there being a volumetric source: an off-axis or near-field point source needs the
   same correction.  No-op (leaving flat-disk) for a missing/invalid/fixed-geometry DRF, and whenever
   #resolveVolumetricEffMethodForDrf resolves to FlatDisk - which is what keeps the cost off the
   common far-field case.  The EFFTRAN anchor comes from `DetectorPeakResponse::geometry()`, which a
   DRF can carry without ever having been Monte-Carlo characterized, so a measured curve plus a known
   detector is enough. */
  void resolveVolumetricEffMethod();

  /** Builds every detector-side ray set this fit needs, once, at creation - after
   #resolveVolumetricEffMethod, when a response was resolved: one line set per volumetric source
   shell (#m_lineCaches, from the initial source dimensions) for the LINE integration, and ONE
   aperture fan from the point sources' position (#m_pointRays) for #pointSourceFepEff.  The two are
   different quadratures of the same CeeLo kernel (a line set is parameterised on the detector side
   and is degenerate at a point; a point needs a fan from the source), and test_ShieldingSourceFitCalc's
   PointVsTinyTraceSourceIdentity pins that they agree in the vanishing-extent limit.

   A set that cannot be built is a fact about this geometry and response, and is handled exactly
   like an unbuildable transfer: the fit falls back to the far-field flat-disk model - for point AND
   volumetric sources, one model per fit - with a #volumetricEffResolveNote for an `Auto` request and
   a #volumetricEffResolveError for a method asked for by name.  (A line-set rebuild during the fit -
   the dimensions left the set's window - that fails is an error the optimizer reports instead; see
   build_volumetric_calculators.) */
  void buildDetectorSideRays( const std::vector<double> *params = nullptr );

  /** Drops every detector-side ray set and the memos built on them (#m_lineCaches, #m_pointRays,
   the #pointSourceFepEff memos) - the single place they are invalidated: whenever the resolved
   response or the geometry they were traced for changes. */
  void clearDetectorSideRays();

  /** The point sources' ray fan (see #buildDetectorSideRays); null when no response is resolved. */
  std::shared_ptr<const PointSourceRays> m_pointRays;

  /** Per-energy memo of #pointSourceFepEff / #pointSourceTotEff.  The energies a fit asks about are
   a fixed finite set (the nuclides' gamma lines and their cascade partners), so this stays small;
   #sm_point_eff_memo_max_entries bounds it regardless. */
  mutable std::mutex m_pointEffMutex;
  mutable std::map<double,DetectorPeakResponse::EffEval> m_pointFepEffMemo, m_pointTotEffMemo;
  /** Per-(energy, fep) memo of #pointSourceDirectionMoments on the response's ray fan (the
   flat-disk cone is closed-form and not memoised); guarded by #m_pointEffMutex. */
  mutable std::map<std::pair<double,bool>,ceelo::DirectionMoments> m_pointDirMomentsMemo;

public:
  /** Lines per source shell for the line path, as new chi2 functions pick it up: a cost/accuracy
   knob (see the convergence study in test_VolumetricLadder.cpp).  A non-positive count makes the
   line set unbuildable, which the tests use to exercise the fallback. */
  static inline int sm_default_volumetric_num_lines = 65536;

  /** After a fit with volumetric sources on the line path has converged, the line count is raised
   by this factor (rebuilding the sets from the converged dimensions) and one more solve is run from
   the converged point - the POLISH - so the reported value and covariance come from a finer
   quadrature than the search needed.  1 disables it.  The choice is made before that final solve,
   never inside one (a changing quadrature steps the objective). */
  static inline int sm_volumetric_polish_line_factor = 4;

  /** Padding factor of the line sets' direction proposal around the source (see
   build_volumetric_line_cache); part of #VolumetricLineCache's key. */
  static inline double sm_default_volumetric_line_pad = 1.5;

  /** Change the line count / the line-set replica for this fit: drops every detector-side ray set
   and memo (#clearDetectorSideRays) and rebuilds them, so the next evaluation integrates on the
   new set.  Never call while a solve is evaluating (it would step the objective).  Used by the tests
   to measure fit stability across replicas, and by the post-convergence polish. */
  void setVolumetricLineCount( const int num_lines, const std::vector<double> *params = nullptr );
  void setVolumetricLineSample( const LineSampleParams &sample );
  int volumetricLineCount() const { return m_volumetricNumLines; }
  const LineSampleParams &volumetricLineSample() const { return m_volumetricLineSample; }

  /** Adopt another fcn's already-built volumetric line sets - its line count, its line-sample
   replica, and the exact cached candidate lines it built (from whatever source dimensions, after any
   post-convergence polish).  The two fcns must share the same detector, geometry and source
   materials.  Used by ShieldingSourceFitCalc::compute_supplemental_peak_info so the post-fit
   re-evaluation integrates volumetric sources on the fit's own quadrature: neither the polished line
   count nor a non-default replica is carried by #ShieldSourceInput, so a freshly create()d fcn would
   otherwise integrate on the shipped default set and its used-peak predictions would drift from the
   fit's. */
  void adoptVolumetricLineSets( const ShieldingSourceChi2Fcn &other );

  /** Whether this fit integrates any source on the volumetric LINE path (a response is resolved
   and at least one line set was built). */
  bool hasVolumetricLineSets() const
  {
    std::lock_guard<std::mutex> lock( m_lineCacheMutex );
    return !m_lineCaches.empty();
  }

  /** Cascade summing: the held single-scatter correction of the partner totals (see
   CascadeScatterModel.h) - computed in #create at the starting parameters, refreshed at a converged
   fit's by #refreshCascadeScatterCorrection.  Null when not in use (no cascade-summing correction, a
   fixed-geometry DRF, no material, or #sm_cascade_single_scatter off). */
  std::shared_ptr<const CascadeScatterModel::Correction> cascadeScatterCorrection() const;

  /** Why the latest computation of the single-scatter correction failed (in #create, or a refresh),
   so the partner totals are production's own; empty when it did not fail.  For the fit's warnings. */
  std::string cascadeScatterError() const;

  /** Recomputes the held correction at `params` and adopts it, for the evaluations that follow.
   Returns the largest relative change of any of its ratios: 0 when the correction is not in use,
   infinity when there was none before.  Never call while a solve is evaluating (it would step the
   objective) - ShieldingSourceFitCalc::fit_model calls it between solves. */
  double refreshCascadeScatterCorrection( const std::vector<double> &params );

  /** Holds `correction` (may be null) for the evaluations that follow - e.g. to put back the one a
   fit's answer was solved with, when a refresh is not followed by a re-solve.  Same rule as
   #refreshCascadeScatterCorrection: never while a solve is evaluating. */
  void adoptCascadeScatterCorrection( const std::shared_ptr<const CascadeScatterModel::Correction> &correction );

  /** Test hook: false leaves every partner total as production's own scatter table makes it (no held
   single-scatter correction), as before 2026-12-15. */
  static inline bool sm_cascade_single_scatter = true;

  /** Hard ceiling on the per-energy point-efficiency memos; reaching it clears them (a cache, never
   a correctness dependency).  Far above the few hundred distinct energies a fit ever asks about. */
  static inline size_t sm_point_eff_memo_max_entries = 4096;

  /** Ceiling on the number of parameter signatures kept per nuclide in #m_cascadeCorrCache; reaching
   it clears that nuclide's entries.  An activity-only fit needs one signature; a fit with a FREE
   shielding dimension produces a new one on every plain-double cost evaluation, so without a ceiling
   the cache would grow with the iteration count. */
  static inline size_t sm_cascade_corr_cache_max_signatures = 64;

  /** Test hook: set false to bypass the point-source cascade-correction memo (#m_cascadeCorrCache),
   so a test can assert the memoised and un-memoised fits agree.  Production always leaves it true.
   */
  static inline bool sm_use_cascade_corr_memo = true;

  /** Test hook: set false to bypass the per-energy memo on the point-source cascade efficiency
   functors in #applyCascadeToClusterMap.  Both memos off is the pre-memo algorithm, which is how the
   A/B in test_CascadeSummingFit.cpp shows the memos change no fitted number.  Production always
   leaves it true - a hit returns exactly what a recompute would, the functors being pure in energy.
   */
  static inline bool sm_use_cascade_eff_memo = true;

  /** Per-material attenuation-coefficient functions (energy -> mu*chord) along
   the center->detector ray at the given parameters, plus the air path length
   and the stacks along-ray (effective-AN, areal-density) for the GADRAS
   scatter augmentation.  Replicates the point-source propagation setup of
   #expected_peak_counts_imp / #energy_chi_contributions without touching any
   counts map - used to build the cascade-correction efficiency functors.
   Empty (no attenuation, zero air) for fixed-geometry DRFs.
   Defined in GammaInteractionCalc_imp.hpp.
   */
  template <typename T>
  struct PointSrcAttenContext
  {
    std::vector<std::function<T(double)>> att_fcns;
    T air_dist = T(0.0);        //length units

    /** Extended scenes (#usePointFan): the absolute FEP and total efficiencies - shields, air and
     detector together, ray by ray - which the partner legs take instead of the central-ray chords.
     Empty otherwise. */
    std::function<T(double)> fan_fep_abs, fan_tot_abs;
    T total_ad_gcm2 = T(0.0);   //along-ray areal density, g/cm2
    T eff_an = T(0.0);          //AD-weighted effective atomic number

    /** Scalar values of every quantity derived from the fit parameters that the cascade functors
     read, in construction order - the cache key for #applyCascadeToClusterMap.  See #note_input.
     */
    std::vector<double> signature;

    /** False as soon as any of those quantities carries a derivative lane, i.e. the correction moves
     with a parameter this evaluation is differentiating.  True in the common case of fitting only
     activities behind a fixed shield, which is what makes the correction cacheable.
     */
    bool constant_in_params = true;

    /** Records one parameter-derived input: its scalar value into #signature, and whether it carries
     a derivative lane into #constant_in_params.  Every path from the fit parameters into the cascade
     correction must go through here, or the cache key would not separate two different geometries.
     */
    void note_input( const T &val )
    {
      signature.push_back( scalar_of(val) );
      if( has_active_lanes(val) )
        constant_in_params = false;
    }
  };

  template <typename T>
  PointSrcAttenContext<T> pointSourceAttenContext( const std::vector<T> &params ) const;

  /** The parent's mean activity over a measurement of `real_time`, over its activity at the start:
   (1 - exp(-lambda t)) / (lambda t).  Applied to the cascade sums when
   `account_for_decay_during_meas` is set, as the lines get the equivalent correction.
   */
  static double decayDuringMeasurementFactor( const SandiaDecay::Nuclide *nuc, const double real_time );

  /** What turns a pure cascade-sum rate of #m_cascadeCalc (per decay of a parent of unit activity at
   age zero, aged to the cascades' enumeration age - CascadeSummingCalc::enumerationAge) into one per
   unit activity of the parent at the fit age: 1/exp(-lambda * enumeration age).  Zero for a parent
   that has fully decayed. */
  double pureSumPerParent( const SandiaDecay::Nuclide *nuc, const double age ) const;

  /** Multiplies each entry of a single nuclides cluster map (keyed exactly by
   the #observedPeakEnergyWidths energies) by that nuclides cascade-summing
   net correction at the fit geometry - every entry when correcting for cascade
   summing, else only the sum-peak windows' (#m_sumPeakWindows).  No-op when
   #m_cascadeCalc is null.
   When `corrected_lines` is provided (the logging double path), it receives each entry it
   corrected, with the summing-in part of that entry's multiplier (the calculation log weights
   them over every source of the line - see #energy_chi_contributions).

   If `pure_sums` is non-null, it receives, for each sum-peak window holding no line of the
   nuclide, the rate of the nuclide's cascade sums detected in it (shielding, air, and detector
   included), per unit activity of the nuclide at `age` - so the caller multiplies by the activity.
   Defined in GammaInteractionCalc_imp.hpp.
   */
  template <typename T>
  void applyCascadeToClusterMap( std::map<double,T> &cluster_map,
                                 const SandiaDecay::Nuclide *nuclide,
                                 const T &age,
                                 const PointSrcAttenContext<T> &atten_ctx,
                                 std::map<double,double> *corrected_lines,
                                 std::map<double,T> *pure_sums = nullptr ) const;

  /** The absolute full-energy and total efficiency functors (shields, shield-scatter, air and
   detector - as #applyCascadeToClusterMap describes) and direction moments the cascade engine is
   given for the point sources, at `atten_ctx` (which must outlive them).  The efficiencies are
   memoised per energy (#sm_use_cascade_eff_memo).  Defined in GammaInteractionCalc_imp.hpp.
   */
  template <typename T>
  struct PointCascadeFunctors
  {
    std::function<T(double)> fep, tot;
    std::function<bool(double,bool,ceelo::DirectionMoments &)> moments;
  };

  template <typename T>
  PointCascadeFunctors<T> pointCascadeFunctors( const PointSrcAttenContext<T> &atten_ctx ) const;

  /** The cascade engine's result for one window of #pointSourceCascadeResults. */
  struct PointCascadeWindowResult
  {
    double energy_keV = 0.0;
    bool found = false;               //a line of the nuclide is in the window
    double c_out = 1.0, c_in = 0.0, c_net = 1.0;
    double eff_no_summing = 0.0;      //absolute full-energy efficiency at the window energy
    double summing_factor_unc = 0.0;
    bool summing_model_complete = true;

    /** When `report_pure_sums` and not #found: the detected coincidence sums per decay of the
     nuclide at the fit age (#pureSumPerParent applied), and their rate-weighted mean energy. */
    double pure_sum_rate = 0.0;
    double pure_sum_energy_keV = 0.0;

    /** The total over the full-energy efficiency functor, at the window energy. */
    double total_to_peak = 0.0;
  };//struct PointCascadeWindowResult

  /** The cascade engine's results for `nuclide` in the given windows ({energy, half-width}, keV),
   with the point-source efficiencies at the assembly centre (#pointCascadeFunctors) - exactly what
   the fit applies to a point source.  For a volumetric source it is the assembly centre's value,
   which for `summing_factor_unc` and `summing_model_complete` (properties of the cascade data) is
   what is wanted.  Throws if not correcting for cascade summing, or without a valid detector.
   */
  std::vector<PointCascadeWindowResult> pointSourceCascadeResults( const std::vector<double> &params,
                                        const SandiaDecay::Nuclide *nuclide,
                                        const std::vector<std::pair<double,double>> &windows,
                                        const bool report_pure_sums ) const;

  /** A pure cascade-sum rate into one of #m_sumPeakWindows (sum peaks, and
   `ShieldSourceInput::cascade_sum_windows`). */
  struct CascadeSumWindowRate
  {
    const SandiaDecay::Nuclide *nuclide = nullptr;
    double window_energy = 0.0;   //keV, as given
    double rate = 0.0;            //detected sums per second of live time, at the activities of `params`
  };

  /** The detected rates of each source's pure cascade sums into each window holding no line of
   it - the cascade part of a sum peak's expected counts (before live time and random-summing
   loss), point and volumetric sources alike, computed as #expected_peak_counts_imp does.  Decay
   during the measurement is included when that option is set.  Empty when there are no such
   windows.
   */
  std::vector<CascadeSumWindowRate> cascadeSumWindowRates( const std::vector<double> &params ) const;

protected:
  
  /** The real-time of the measurement; only used if decay during measurement is being accounted for. */
  double m_realTime;
  
  std::vector<ShieldingSourceFitCalc::SourceFitDef> m_initialSrcDefinitions;
  
  //A cache of nuclide mixtures to
  mutable NucMixtureCache m_mixtureCache;
  static const size_t sm_maxMixtureCacheSize = 10000;

  /** Detector-side line sets for the volumetric LINE integration path, one per source shell,
   keyed on the source material index and built once per fit: the set's aim points follow the
   fitted source dimensions at every evaluation, and the per-dimension crystal traces live inside
   the cache.  See VolumetricLineIntegration_imp.hpp.  Shared (const) with the fit threads. */
  mutable std::mutex m_lineCacheMutex;
  mutable std::map<size_t,std::shared_ptr<const VolumetricLineCache>> m_lineCaches;

  /** Lines per source shell for the line path, from #sm_default_volumetric_num_lines. */
  int m_volumetricNumLines = sm_default_volumetric_num_lines;

  /** Which sequence/replica the line sets are drawn from (see #LineSampleParams); part of the
   cache key.  Production uses the default; the tests set replicas to measure the quadrature. */
  LineSampleParams m_volumetricLineSample;

  /** The line set for the given source shell, building it if there is none yet; the SCALAR
   cumulative outer dims of the shell are the build-time hint.  Null when there is no resolved
   volumetric response. */
  std::shared_ptr<const VolumetricLineCache> volumetricLineCache( const size_t material_index,
                                                    const std::array<double,3> &source_outer_dims ) const;

  /** Emitting-surface area of shielding `matn` at the given parameters - the area a
   #TraceActivityType::ExponentialDistribution activity is per unit of, and the ONE place that
   table lives on this class.  See the contract at #TraceActivityType.  Only meaningful for a
   geometry; asserts otherwise. */
  double inSituEmittingArea( const size_t matn, const std::vector<double> &params ) const;
};//class ShieldingSourceChi2Fcn

}//namespace GammaInteractionCalc

#endif  //GammaInteractionCalc_h






