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
#include <list>
#include <array>
#include <cmath>
#include <ctime>
#include <mutex>
#include <chrono>
#include <future>
#include <limits>
#include <memory>
#include <string>
#include <vector>
#include <sstream>
#include <cassert>
#include <utility>
#include <numeric>
#include <algorithm>
#include <stdexcept>
#include <functional>

#include <Eigen/LU>
#include <Eigen/Core>
#include <Eigen/Geometry>

#include "materials/Material.h"
#include "cross_sections/CrossSectionData.h"

#include "SpecUtils/Filesystem.h"
#include "SpecUtils/SpecUtilsAsync.h"

#include "SandiaDecay/SandiaDecay.h"

#include "InterSpec/MaterialDB.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeSummingCalc.h"
#include "InterSpec/GadrasShieldScatter.h"
#include "InterSpec/CascadeScatterModel.h"
#include "InterSpec/GammaInteractionCalc.h"

using namespace std;

namespace CascadeScatterModel
{
namespace
{
using V3 = Eigen::Vector3d;

constexpr double kPi = 3.14159265358979323846;
constexpr double kFourPi = 4.0*kPi;
constexpr double kMe = 510.99895;  //electron rest energy, keV
constexpr double kHc = 12.398;     //keV*Angstrom: the scattering function's x = sin(theta/2)/lambda

/** Cosine grid of the angular kernel and the per-energy E' tables. */
constexpr int kNumCos = 1201;

/** A generic (AN, AD) layer is a thin shell of this density (g/cm3); only its AD and AN matter. */
constexpr double kGenericDensity = 1000.0;

/** Multiple-scatter table's AD grid (g/cm2): kMadLo * 2^(i/kMadPerOctave), up to the GADRAS database's
 limit.  GADRAS interpolates ln(scatter/leak) linearly in AD between nodes at 1, 2, 4, ..., 256 g/cm2, so
 its A(AD) kinks at every node; kMadLo = 2^-6 puts each of them on this grid (a chord across a kink read
 M 3-5% low there), and ms_factor interpolates ln M linearly in AD within a cell, as GADRAS does. */
constexpr double kMadLo = 1.0/64.0;
constexpr int kMadPerOctave = 4;

constexpr int kMaxLayers = 24;

/** Partners below this (keV) keep production's total (R = 1): the scatter database starts at 15 keV
 and such photons barely leave a shield anyway. */
constexpr double kMinPartnerEnergy = 20.0;

/** With several materials, M - 1 is scaled by the extra exit transmission, through the other
 materials, of a photon Compton scattered once more: at E2 = E'/(1 + kOnceMore E'/me). */
constexpr double kOnceMore = 0.5;

const double sm_gl2x[2] = { -0.5773502691896258, 0.5773502691896258 }, sm_gl2w[2] = { 1.0, 1.0 };
const double sm_gl3x[3] = { -0.7745966692414834, 0.0, 0.7745966692414834 };
const double sm_gl3w[3] = { 0.5555555555555556, 0.8888888888888888, 0.5555555555555556 };
const double sm_gl4x[4] = { -0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526 };
const double sm_gl4w[4] = { 0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538 };
const double sm_gl8x[8] = { -0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                             0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
const double sm_gl8w[8] = { 0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                            0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };


/** A log-log table of a positive function of energy (keV) on [8 keV, 4 MeV]. */
struct LogTab
{
  static constexpr double lo = 8.0, hi = 4000.0;
  static constexpr int n = 900;
  vector<double> v;

  template<class F>
  void build( const F &f )
  {
    v.resize( n );
    for( int i = 0; i < n; ++i )
      v[i] = log( std::max( 1.0E-300, f( lo*pow( hi/lo, double(i)/(n - 1) ) ) ) );
  }

  double operator()( const double e ) const
  {
    double f = log( std::max( lo, std::min( hi, e ) )/lo ) / log( hi/lo ) * (n - 1);
    int i = static_cast<int>( f );
    if( i >= n - 1 )
      i = n - 2;
    f -= i;
    return exp( (1.0 - f)*v[i] + f*v[i+1] );
  }
};//struct LogTab


/** One scene material: the fit's own attenuation (so the model's T is the fit's T), and CeeLo's
 Compton coefficient and element make-up for the scatter physics. */
struct MatModel
{
  string key;
  bool generic = false;
  double rho = 0.0;        //g/cm3
  double an = 0.0, fh = 0.0;
  double generic_t = 0.0;  //generic: shell thickness (cm), the effective length of every crossing
  LogTab mu, mu_cs;        //1/cm
  vector<pair<int,double>> atoms;   //Z, atoms per cm3
};


void mass_weighted_an_h( const Material &m, double &an, double &fh )
{
  double frac_sum = 0.0, wz = 0.0, h = 0.0;
  for( const Material::ElementFractionPair &ef : m.elements )
  {
    if( !ef.first )
      continue;
    frac_sum += ef.second;
    wz += ef.second * ef.first->atomicNumber;
    if( ef.first->atomicNumber == 1 )
      h += ef.second;
  }
  for( const Material::NuclideFractionPair &nf : m.nuclides )
  {
    if( !nf.first )
      continue;
    frac_sum += nf.second;
    wz += nf.second * nf.first->atomicNumber;
    if( nf.first->atomicNumber == 1 )
      h += nf.second;
  }
  an = (frac_sum > 0.0) ? (wz/frac_sum) : 0.0;
  fh = (frac_sum > 0.0) ? (h/frac_sum) : 0.0;
}//mass_weighted_an_h(...)


void fill_ceelo_parts( MatModel &mm, const ceelo::Material &ce )
{
  mm.mu_cs.build( [&ce]( const double e ){ return ce.macroscopic_xs( 1.0E-3*e ).mu_cs; } );
  const vector<ceelo::MaterialComponent> &comp = ce.composition();
  for( size_t i = 0; i < comp.size(); ++i )
    mm.atoms.emplace_back( static_cast<int>( comp[i].Z ), ce.number_density( i ) );
}


shared_ptr<MatModel> make_material( const Layer &layer )
{
  auto mm = make_shared<MatModel>();
  if( layer.material )
  {
    const Material &mat = *layer.material;
    mm->rho = mat.density * PhysicalUnits::cm3 / PhysicalUnits::g;
    mass_weighted_an_h( mat, mm->an, mm->fh );
    const ceelo::Material ce = CeeLoUtils::to_ceelo_material( mat ).to_material();
    mm->mu.build( [&mat]( const double e ){
      return GammaInteractionCalc::transmition_length_coefficient( &mat, e ) * PhysicalUnits::cm;
    } );
    fill_ceelo_parts( *mm, ce );

    ostringstream key;
    key.precision( 9 );
    key << "M:" << mat.name << ":" << mm->rho;
    for( const pair<int,double> &za : mm->atoms )
      key << ":" << za.first << "=" << za.second;
    mm->key = key.str();
    return mm;
  }

  // Generic: two neighbouring elements in the mass-weighted proportion that gives AN.
  const double an = std::max( 1.0, std::min( static_cast<double>(ceelo::kMaxZ), layer.generic_an ) );
  const double ad = layer.generic_ad * PhysicalUnits::cm2 / PhysicalUnits::g;
  if( !(ad > 0.0) )
    return nullptr;
  const int z_lo = std::min( ceelo::kMaxZ - 1, static_cast<int>( std::floor( an ) ) );
  const double f_hi = std::max( 0.0, std::min( 1.0, an - z_lo ) );
  vector<ceelo::MaterialComponent> comp;
  if( f_hi < 1.0 )
    comp.push_back( ceelo::MaterialComponent{ static_cast<uint8_t>( z_lo ), 1.0 - f_hi } );
  if( f_hi > 0.0 )
    comp.push_back( ceelo::MaterialComponent{ static_cast<uint8_t>( z_lo + 1 ), f_hi } );
  const ceelo::Material ce( "generic", kGenericDensity, comp );

  mm->generic = true;
  mm->rho = kGenericDensity;
  mm->an = an;
  mm->fh = 0.0;
  mm->generic_t = ad / kGenericDensity;
  mm->mu.build( [an]( const double e ){
    return GammaInteractionCalc::mass_attenuation_coef( an, e )
           * (PhysicalUnits::g / PhysicalUnits::cm2) * kGenericDensity;
  } );
  fill_ceelo_parts( *mm, ce );

  ostringstream key;
  key.precision( 9 );
  key << "G:" << an << ":" << ad;
  mm->key = key.str();
  return mm;
}//make_material(...)


/** Origin-centred solid; a cylinder's axis is z (the fit's frame, for both cylinder geometries). */
struct Shape
{
  enum Kind { Sphere, Cylinder, Box } kind = Sphere;
  double d[3] = { 0.0, 0.0, 0.0 };   //sphere {r}; cylinder {r, half-length}; box half-dims

  bool inside( const V3 &x ) const
  {
    switch( kind )
    {
      case Sphere:   return x.squaredNorm() <= d[0]*d[0];
      case Cylinder: return (std::fabs( x.z() ) <= d[1]) && ((x.x()*x.x() + x.y()*x.y()) <= d[0]*d[0]);
      case Box:      return (std::fabs( x.x() ) <= d[0]) && (std::fabs( x.y() ) <= d[1]) && (std::fabs( x.z() ) <= d[2]);
    }
    return false;
  }

  /** Entry and exit distances along unit `u` from `x`; false if the line misses or lies behind. */
  bool intersect( const V3 &x, const V3 &u, double &t0, double &t1 ) const
  {
    t0 = -1.0E30;
    t1 = 1.0E30;
    switch( kind )
    {
      case Sphere:
      {
        const double b = x.dot( u ), c = x.squaredNorm() - d[0]*d[0], disc = b*b - c;
        if( disc <= 0.0 )
          return false;
        const double q = sqrt( disc );
        t0 = -b - q;
        t1 = -b + q;
        break;
      }

      case Cylinder:
      {
        if( std::fabs( u.z() ) > 1.0E-14 )
        {
          double a = (-d[1] - x.z())/u.z(), b = (d[1] - x.z())/u.z();
          if( a > b )
            std::swap( a, b );
          t0 = a;
          t1 = b;
        }else if( std::fabs( x.z() ) > d[1] )
        {
          return false;
        }
        const double A = u.x()*u.x() + u.y()*u.y();
        const double B = 2.0*(x.x()*u.x() + x.y()*u.y());
        const double C = x.x()*x.x() + x.y()*x.y() - d[0]*d[0];
        if( A > 1.0E-14 )
        {
          const double disc = B*B - 4.0*A*C;
          if( disc <= 0.0 )
            return false;
          const double q = sqrt( disc );
          t0 = std::max( t0, (-B - q)/(2.0*A) );
          t1 = std::min( t1, (-B + q)/(2.0*A) );
        }else if( C > 0.0 )
        {
          return false;
        }
        break;
      }

      case Box:
      {
        for( int i = 0; i < 3; ++i )
        {
          if( std::fabs( u[i] ) > 1.0E-14 )
          {
            double a = (-d[i] - x[i])/u[i], b = (d[i] - x[i])/u[i];
            if( a > b )
              std::swap( a, b );
            t0 = std::max( t0, a );
            t1 = std::min( t1, b );
          }else if( std::fabs( x[i] ) > d[i] )
          {
            return false;
          }
        }
        break;
      }
    }//switch( kind )

    return (t1 > t0) && (t1 > 0.0);
  }//intersect(...)
};//struct Shape


struct Segment
{
  double a, b;   //geometric distances along the ray
  int mat;       //index into SceneModel::mats
  double len;    //effective length: b - a, or a generic layer's own thickness
};


/** The scene in cm, the fit's frame, with the equivalent-cylinder crystal. */
struct SceneModel
{
  vector<Shape> shapes;          //outer solid of each region, innermost first
  vector<int> region_mat;        //-1: void
  vector<shared_ptr<const MatModel>> mats;

  V3 det_face, det_axis;         //face centre; unit axis pointing away from the scene, into the crystal
  double crystal_r = 0.0, crystal_l = 0.0, crystal_setback = 0.0;
  V3 crystal_centre;
  double bound_r = 0.0;          //crystal's bounding-sphere radius
  LogTab crystal_mu;             //equivalent attenuation, 1/cm

  /** Material segments from `x` along `u`, up to `t_max` (which may be infinite). */
  void segments( const V3 &x, const V3 &u, const double t_max, vector<Segment> &out ) const
  {
    out.clear();
    std::array<double,2*kMaxLayers + 2> ts;
    std::array<double,kMaxLayers> in0, in1;   //each solid's span along the ray (a miss: none)
    const size_t ns = shapes.size();
    int n = 0;
    ts[n++] = 0.0;
    for( size_t i = 0; i < ns; ++i )
    {
      double t0, t1;
      if( shapes[i].intersect( x, u, t0, t1 ) )
      {
        in0[i] = t0;
        in1[i] = t1;
        if( (t0 > 1.0E-12) && (t0 < t_max) )
          ts[n++] = t0;
        if( (t1 > 1.0E-12) && (t1 < t_max) )
          ts[n++] = t1;
      }else
      {
        in0[i] = 1.0;
        in1[i] = -1.0;
      }
    }
    if( t_max < 1.0E29 )
      ts[n++] = t_max;   //a ray that stops inside a region keeps its last piece
    for( int i = 1; i < n; ++i )   //(a handful: insertion sort)
    {
      const double v = ts[i];
      int k = i;
      for( ; (k > 0) && (ts[k-1] > v); --k )
        ts[k] = ts[k-1];
      ts[k] = v;
    }
    for( int i = 0; (i + 1) < n; ++i )
    {
      const double a = ts[i], b = ts[i+1];
      if( (b - a) < 1.0E-12 )
        continue;
      // The piece's region: that of the innermost solid its middle is in, from the spans.
      const double tm = 0.5*(a + b);
      int m = -1;
      size_t region = 0;
      for( size_t k = 0; k < ns; ++k )
      {
        if( (tm >= in0[k]) && (tm <= in1[k]) )
        {
          m = region_mat[k];
          region = k;
          break;
        }
      }
      if( m < 0 )
        continue;
      const bool generic = mats[m]->generic;
      if( !generic && !out.empty() && (out.back().mat == m) && (std::fabs( out.back().b - a ) < 1.0E-12) )
      {
        out.back().b = b;
        out.back().len = b - out.back().a;
      }else
      {
        double len = (b - a);
        if( generic )
        {
          // A generic layer has no extent: a whole crossing sees its full AD whatever its angle, as the
          //  fit's own transmission does.  A piece that starts (or stops) inside the layer - the leg from
          //  a scatter point in it - is the thin shell's own geometric path instead (the layer is a
          //  shell of density kGenericDensity): counting the whole AD there attenuated every scattered
          //  photon by the full layer once more.  The crossing is the line's span through this region:
          //  out to the inner solid's surface when the line meets it, else the region's whole chord.
          const double g = mats[m]->generic_t;
          double c0 = in0[region], c1 = in1[region];
          if( (region > 0) && (in1[region-1] > in0[region-1]) )
          {
            if( tm < in0[region-1] )
              c1 = in0[region-1];
            else if( tm > in1[region-1] )
              c0 = in1[region-1];
          }else if( (region > 0) && (a < 1.0E-12) && shapes[region-1].inside( x - 1.0E-9*u ) )
          {
            // The ray starts ON the inner solid's surface, leaving it (a source layer's surface node
            //  under a generic layer): #Shape::intersect calls that solid a miss (it lies behind), but
            //  the piece is the whole crossing.
            c0 = 0.0;
          }
          const bool partial = ((a > (c0 + 1.0E-12)) || (b < (c1 - 1.0E-12)));
          len = partial ? (b - a) : g;
        }//if( generic )
        out.push_back( Segment{ a, b, m, len } );
      }
    }
  }//segments(...)

  /** The parts of #crystal_chord that depend on the start point alone. */
  struct ChordStart
  {
    V3 pr;           //the start point relative to the crystal centre, across the axis
    double pz, C;    //along the axis; |pr|^2 - r^2
  };

  ChordStart chord_start( const V3 &x ) const
  {
    ChordStart s;
    const V3 p = x - crystal_centre;
    s.pz = p.dot( det_axis );
    s.pr = p - s.pz*det_axis;
    s.C = s.pr.squaredNorm() - crystal_r*crystal_r;
    return s;
  }

  /** Chord through the crystal along `u` from the start point of `st` (outside it); false if it
   misses. */
  bool crystal_chord( const ChordStart &st, const V3 &u, double &t_entry, double &chord ) const
  {
    const V3 &pr = st.pr;
    const double pz = st.pz, uz = u.dot( det_axis ), h = 0.5*crystal_l;
    double t0 = -1.0E30, t1 = 1.0E30;
    if( std::fabs( uz ) > 1.0E-14 )
    {
      double a = (-h - pz)/uz, b = (h - pz)/uz;
      if( a > b )
        std::swap( a, b );
      t0 = a;
      t1 = b;
    }else if( std::fabs( pz ) > h )
    {
      return false;
    }
    const V3 ur = u - uz*det_axis;
    const double A = ur.squaredNorm(), B = 2.0*pr.dot( ur ), C = st.C;
    if( A > 1.0E-14 )
    {
      const double disc = B*B - 4.0*A*C;
      if( disc <= 0.0 )
        return false;
      const double q = sqrt( disc );
      t0 = std::max( t0, (-B - q)/(2.0*A) );
      t1 = std::min( t1, (-B + q)/(2.0*A) );
    }else if( C > 0.0 )
    {
      return false;
    }
    if( (t1 <= t0) || (t0 < 0.0) )
      return false;
    t_entry = t0;
    chord = t1 - t0;
    return true;
  }//crystal_chord(...)
};//struct SceneModel


/** Rays from a point toward the crystal: a Fibonacci cap around its bounding sphere. */
struct ConeSet
{
  size_t nm = 0;
  vector<V3> u;
  vector<double> w;        //solid angle (sr)
  vector<double> chord;    //cm in the crystal
  vector<double> len;      //[ray*nm + material]: effective path, cm
};


/** Rays from `x` to the crystal: a cap about the direction to the crystal centre that covers the
 crystal's bounding sphere, in rings (equal solid angle) x azimuths psi = (j + 1/2) 2pi/n_psi,
 alternate rings staggered by half a step, n_psi a multiple of 4.  The cap's frame is the detector
 axis projected perpendicular to the cap axis (a fixed fit axis when `x` is on the detector axis), so
 the ray set maps onto itself under every scene mirror and every rotation about the detector axis -
 which keeps the symmetry reductions of #product_dirs exact. */
void cone_rays( const SceneModel &sc, const V3 &x, const int nc, ConeSet &cs, vector<Segment> &segs )
{
  cs.nm = sc.mats.size();
  cs.u.clear();
  cs.w.clear();
  cs.chord.clear();
  cs.len.clear();

  const V3 to = sc.crystal_centre - x;
  const double dist = to.norm();
  const V3 ax = to / dist;
  const double cosa = (dist > sc.bound_r) ? sqrt( 1.0 - (sc.bound_r*sc.bound_r)/(dist*dist) ) : 0.0;
  const int n_psi = (nc >= 32) ? 8 : 4;
  const int n_ring = std::max( 1, nc / n_psi );
  const double capw = 2.0*kPi*(1.0 - cosa) / (n_ring*n_psi);

  V3 e1 = sc.det_axis - sc.det_axis.dot( ax )*ax;
  if( e1.norm() < 1.0E-9 )
  {
    e1 = (std::fabs( sc.det_axis.x() ) > 0.5) ? V3( 0.0, 1.0, 0.0 ) : V3( 1.0, 0.0, 0.0 );
    e1 = e1 - e1.dot( ax )*ax;
  }
  e1.normalize();
  const V3 e2 = ax.cross( e1 );

  // cos and sin of the azimuths: the same 2 n_psi values on every call (ring parity x j).
  struct Trig
  {
    double c[2][8], s[2][8];
    explicit Trig( const int n )
    {
      for( int parity = 0; parity < 2; ++parity )
        for( int j = 0; j < n; ++j )
        {
          const double psi = (j + 0.5 + 0.5*parity)*2.0*kPi/n;
          c[parity][j] = cos( psi );
          s[parity][j] = sin( psi );
        }
    }
  };
  static const Trig trig4( 4 ), trig8( 8 );
  const Trig &trig = (n_psi == 8) ? trig8 : trig4;

  const SceneModel::ChordStart start = sc.chord_start( x );
  cs.u.reserve( static_cast<size_t>( n_ring*n_psi ) );
  cs.len.assign( static_cast<size_t>( n_ring*n_psi )*cs.nm, 0.0 );
  for( int i = 0; i < n_ring; ++i )
  {
    const double cb = 1.0 - (i + 0.5)/n_ring*(1.0 - cosa);
    const double sb = sqrt( std::max( 0.0, 1.0 - cb*cb ) );
    for( int j = 0; j < n_psi; ++j )
    {
      const V3 u = cb*ax + sb*trig.c[i % 2][j]*e1 + sb*trig.s[i % 2][j]*e2;
      double t_entry, chord;
      if( !sc.crystal_chord( start, u, t_entry, chord ) )
        continue;
      double *len = &cs.len[cs.u.size()*cs.nm];
      cs.u.push_back( u );
      cs.w.push_back( capw );
      cs.chord.push_back( chord );
      sc.segments( x, u, t_entry, segs );
      for( const Segment &s : segs )
        len[s.mat] += s.len;
    }
  }
  cs.len.resize( cs.u.size()*cs.nm );
}//cone_rays(...)


/** Emission directions, weights summing to 1 over the (implicit) full sphere. */
struct DirSet
{
  vector<V3> u;
  vector<double> w;
};


/** Product rule over the sphere of first-flight directions: composite 4-point Gauss-Legendre in
 s, theta = pi s^1.5 about the detector axis (dense toward the detector, where the Klein-Nishina forward
 peak of the scatter into the crystal is), times `n_az` equally spaced azimuths (phi_j = (j + 1/2) 2pi/n_az,
 n_az a multiple of 4).  The grid is itself symmetric under phi -> -phi and phi -> pi - phi, so for a
 point on a scene mirror plane the half (or quarter) of the azimuths with cos(phi) >= 0 (sin(phi) >= 0),
 at twice (four times) the weight, reproduce the full grid's sum exactly; on the axis of an
 axisymmetric scene one azimuth at the full weight does.  `axis` 2 (z) or 0 (x, side-on); the
 azimuth is measured from fit axis `e1` toward `e2`, so a mirror of fit axis e1 is phi -> pi - phi and
 one of e2 is phi -> -phi.  Weights sum to 1 over the sphere. */
DirSet product_dirs( const int n_polar, const int n_az, const int axis, const bool half_e1,
                     const bool half_e2, const bool axisym )
{
  const int e1 = (axis == 2) ? 0 : 1, e2 = (axis == 2) ? 1 : 2;
  const int npanel = std::max( 1, n_polar/4 );
  const int naz = std::max( 4, 4*((n_az + 3)/4) );

  DirSet ds;
  for( int p = 0; p < npanel; ++p )
  {
    const double a = static_cast<double>( p )/npanel, b = static_cast<double>( p + 1 )/npanel;
    for( int k = 0; k < 4; ++k )
    {
      // Graded against uniform-in-cos(theta) and other powers vs the converged grid: at the same
      //  cost, s^1.5 halves the worst cases (points behind wide shells, rods aimed at the detector).
      const double s = 0.5*(a + b) + 0.5*(b - a)*sm_gl4x[k];
      const double theta = kPi*s*sqrt( s );
      const double ct = cos( theta ), st = sin( theta );
      const double dcos_ds = st * 1.5*kPi*sqrt( s );
      const double w_theta = 0.25*(b - a)*sm_gl4w[k]*dcos_ds;   //sums to 1 over cos(theta) in [-1,1]
      if( axisym )
      {
        V3 u( 0.0, 0.0, 0.0 );
        u[axis] = ct;
        u[e1] = st;
        ds.u.push_back( u );
        ds.w.push_back( w_theta );
        continue;
      }
      for( int j = 0; j < naz; ++j )
      {
        const double phi = (j + 0.5)*2.0*kPi/naz;
        const double cp = cos( phi ), sp = sin( phi );
        if( (half_e1 && (cp < 0.0)) || (half_e2 && (sp < 0.0)) )
          continue;
        V3 u( 0.0, 0.0, 0.0 );
        u[axis] = ct;
        u[e1] = st*cp;
        u[e2] = st*sp;
        ds.u.push_back( u );
        ds.w.push_back( w_theta * (half_e1 ? 2.0 : 1.0) * (half_e2 ? 2.0 : 1.0) / naz );
      }
    }
  }
  return ds;
}//product_dirs(...)


/** One scene material at one primary energy. */
struct MatAtEnergy
{
  double mu = 0.0, mu_back = 0.0, cs_over_mu = 0.0;
  vector<double> kernel;          //Klein-Nishina x S(x,Z), per sr, normalised over 4pi; on the cos grid

  // The K fluorescence lines (#finish_energy_tab), by line l: weight mu_K omega_K p_line / mu / 4pi,
  //  the crystal's attenuation, and each scene material j's, [l*nm + j].
  vector<double> line_w, line_mu_crystal, line_mu_scene;

  vector<double> ln_m;            //multiple-scatter factor, on the AD grid
};


struct EnergyTab
{
  double energy = 0.0;
  double mu_crystal = 0.0;
  vector<double> mu_scene;        //per scene material, at `energy`
  vector<MatAtEnergy> mats;
  vector<double> cos_tab;         //[k*(nm + 1) + j]: mu_j(E'(cos_k)), j = nm: the crystal
  vector<double> cos_tab2;        //[k*nm + j]: mu_j at E'(cos_k) scattered once more (#kOnceMore)
  double ad_lo = kMadLo, dlad = std::log( 2.0 )/kMadPerOctave;
  int n_ad = 0;

  double ms_factor( const size_t m, const double ad ) const
  {
    const vector<double> &t = mats[m].ln_m;
    if( t.size() < 2 )
      return 1.0;
    const double x = std::max( ad_lo, ad );
    const int i = std::min( static_cast<int>( (log( x ) - log( ad_lo )) / dlad ),
                            static_cast<int>( t.size() ) - 2 );
    const double a0 = ad_lo*exp( dlad*i ), a1 = ad_lo*exp( dlad*(i + 1) );
    const double f = std::max( 0.0, std::min( 1.0, (x - a0)/(a1 - a0) ) );
    return exp( (1.0 - f)*t[i] + f*t[i+1] );
  }
};//struct EnergyTab


double kernel_at( const vector<double> &k, const double c )
{
  const double x = (c + 1.0)*0.5*(kNumCos - 1);
  const int i = std::max( 0, std::min( kNumCos - 2, static_cast<int>( x ) ) );
  const double t = x - i;
  return (1.0 - t)*k[i] + t*k[i+1];
}


/** Single-scatter A of a point at the centre of a sphere of areal density `ad`, the detector far
 away along one direction (exit chords parallel), relative to the bare point: the denominator of the
 multiple-scatter factor.  Compton only. */
double sphere_single_scatter( const MatModel &m, const MatAtEnergy &me, const double energy,
                              const double ad, const function<double(double)> &eps )
{
  const double R = ad / m.rho;
  const double mu = me.mu, eps0 = eps( energy );
  if( !(mu > 0.0) || !(eps0 > 0.0) || !(R > 0.0) )
    return 0.0;
  const double q = 1.0 - exp( -mu*R );
  const int ncos = 400;
  double sum = 0.0;
  for( int ic = 0; ic < ncos; ++ic )
  {
    const double c = -1.0 + (ic + 0.5)*2.0/ncos;
    const double sn2 = std::max( 0.0, 1.0 - c*c );
    const double ep = energy / (1.0 + (energy/kMe)*(1.0 - c));
    const double mup = m.mu( ep );
    const double wcs = kFourPi * kernel_at( me.kernel, c ) * eps( ep ) / eps0;
    for( int h = 0; h < 8; ++h )
    {
      for( int k = 0; k < 8; ++k )
      {
        const double uu = 0.0625*(sm_gl8x[k] + 1.0) + 0.125*h;
        const double s = -log( 1.0 - uu*q ) / mu;
        const double L = -s*c + sqrt( std::max( 0.0, R*R - s*s*sn2 ) );
        sum += q * 0.0625 * sm_gl8w[k] / ncos * me.cs_over_mu * wcs * exp( -mup*L );
      }
    }
  }
  return sum;
}//sphere_single_scatter(...)


/** GADRAS's point-in-sphere scatter (per source photon, folded with the detector's total-efficiency
 shape) - production's table entry, at the exact (AN, AD). */
double gadras_sphere_scatter( const GadrasShieldScatter &gadras, const double energy, const double an,
                              const double ad, const double fh, const function<double(double)> &eps )
{
  const double eps0 = eps( energy );
  if( !(eps0 > 1.0E-8) )
    return 0.0;
  vector<double> bounds;
  gadras.groupBounds( energy, bounds );
  vector<float> answer, binning( bounds.size() - 1 );
  for( size_t k = 0; (k + 1) < bounds.size(); ++k )
    binning[k] = static_cast<float>( bounds[k] );
  try
  {
    gadras.getContinuum( answer, static_cast<float>(energy), 1.0f, static_cast<float>(an),
                         static_cast<float>(ad), static_cast<float>(fh), binning, 0.0f );
  }catch( std::exception & )
  {
    return 0.0;
  }
  double sum = 0.0;
  for( size_t k = 0; (k < answer.size()) && ((k + 1) < bounds.size()); ++k )
  {
    const double centre = 0.5*(bounds[k] + bounds[k+1]);
    if( centre >= 15.0 )
      sum += static_cast<double>( answer[k] ) * eps( centre ) / eps0;
  }
  return sum;
}//gadras_sphere_scatter(...)


shared_ptr<const GadrasShieldScatter> gadras_db( const string &data_directory )
{
  static std::mutex s_mutex;
  static map<string,shared_ptr<const GadrasShieldScatter>> s_dbs;
  std::lock_guard<std::mutex> lock( s_mutex );
  shared_ptr<const GadrasShieldScatter> &db = s_dbs[data_directory];
  if( !db )
    db = make_shared<GadrasShieldScatter>( SpecUtils::append_path( data_directory, "sandia.shieldscatter.db" ) );
  return db;
}


/** The per-energy material parts that do not depend on the scene's other materials. */
void build_material_at_energy( const MatModel &m, const double energy, const GadrasShieldScatter &gadras,
                               const function<double(double)> &eps, MatAtEnergy &me )
{
  const ceelo::CrossSectionData &xsd = ceelo::CrossSectionData::instance();
  me.mu = m.mu( energy );
  me.mu_back = m.mu( energy / (1.0 + 2.0*energy/kMe) );
  me.cs_over_mu = (me.mu > 0.0) ? std::min( 1.0, m.mu_cs( energy )/me.mu ) : 0.0;

  me.kernel.assign( kNumCos, 0.0 );
  for( int i = 0; i < kNumCos; ++i )
  {
    const double c = -1.0 + 2.0*i/(kNumCos - 1);
    const double k = 1.0 / (1.0 + (energy/kMe)*(1.0 - c));     //E'/E
    const double kn = 0.5*k*k*(k + 1.0/k - (1.0 - c*c));
    const double x = (energy/kHc) * sqrt( std::max( 0.0, 0.5*(1.0 - c) ) );
    double v = 0.0;
    for( const pair<int,double> &za : m.atoms )
      v += za.second * kn * xsd.scattering_function_S( za.first, x );
    me.kernel[i] = v;
  }
  double norm = 0.0;
  for( int i = 0; (i + 1) < kNumCos; ++i )
    norm += 0.5*(me.kernel[i] + me.kernel[i+1]) * (2.0/(kNumCos - 1));
  norm *= 2.0*kPi;
  if( norm > 0.0 )
    for( double &v : me.kernel )
      v /= norm;

  // Multiple scatter: M(AD) = A_GADRAS / A_single for a point in a sphere of this material.  Held once
  //  either side underflows (a fully absorbing sphere) and capped, as in the validation study.
  me.ln_m.clear();
  const double an = std::max( 1.0, std::min( gadras.maxAtomicNumber(), m.an ) );
  const double fh = std::max( 0.0, std::min( gadras.maxHydrogenMassFraction(), m.fh ) );
  for( int i = 0; ; ++i )
  {
    const double ad = kMadLo * pow( 2.0, static_cast<double>( i )/kMadPerOctave );
    if( ad > gadras.maxArealDensity()*1.0001 )
      break;
    const double ag = gadras_sphere_scatter( gadras, energy, an, ad, fh, eps );
    const double a1 = sphere_single_scatter( m, me, energy, ad, eps );
    double lm = me.ln_m.empty() ? 0.0 : me.ln_m.back();
    if( (a1 > 1.0E-9) && (ag > 1.0E-9) )
      lm = std::min( log( 20.0 ), log( ag/a1 ) );
    me.ln_m.push_back( lm );
  }
}//build_material_at_energy(...)


/** Memoised per-(material, energy, detector shape) parts: the scatter kernel and the multiple-scatter
 table dominate the setup, and a session re-fits the same materials with the same detector. */
shared_ptr<const MatAtEnergy> material_at_energy( const MatModel &m, const double energy,
                                                  const string &det_key, const GadrasShieldScatter &gadras,
                                                  const function<double(double)> &eps )
{
  static std::mutex s_mutex;
  static list<pair<string,shared_ptr<const MatAtEnergy>>> s_lru;
  const size_t max_entries = 512;

  ostringstream key_strm;
  key_strm.precision( 12 );
  key_strm << m.key << "|" << energy << "|" << det_key;
  const string key = key_strm.str();
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    for( auto it = s_lru.begin(); it != s_lru.end(); ++it )
    {
      if( it->first == key )
      {
        s_lru.splice( s_lru.begin(), s_lru, it );
        return s_lru.front().second;
      }
    }
  }

  auto me = make_shared<MatAtEnergy>();
  build_material_at_energy( m, energy, gadras, eps, *me );

  std::lock_guard<std::mutex> lock( s_mutex );
  s_lru.emplace_front( key, me );
  if( s_lru.size() > max_entries )
    s_lru.pop_back();
  return me;
}//material_at_energy(...)


/** Completes an EnergyTab from its (shared) material parts: the scene-dependent E' tables and the
 fluorescence lines' attenuations. */
void finish_energy_tab( const SceneModel &sc, EnergyTab &et )
{
  const ceelo::CrossSectionData &xsd = ceelo::CrossSectionData::instance();
  const double e = et.energy;
  const size_t nm = sc.mats.size(), stride = nm + 1;
  et.mu_crystal = sc.crystal_mu( e );
  et.mu_scene.resize( nm );
  for( size_t j = 0; j < nm; ++j )
    et.mu_scene[j] = sc.mats[j]->mu( e );

  et.cos_tab.resize( stride * kNumCos );
  et.cos_tab2.resize( (nm > 1) ? nm * kNumCos : 0 );
  for( int k = 0; k < kNumCos; ++k )
  {
    const double c = -1.0 + 2.0*k/(kNumCos - 1);
    const double ep = e / (1.0 + (e/kMe)*(1.0 - c));
    double *t = &et.cos_tab[k*stride];
    for( size_t j = 0; j < nm; ++j )
      t[j] = sc.mats[j]->mu( ep );
    t[nm] = sc.crystal_mu( ep );
    if( nm > 1 )
    {
      const double e2 = ep / (1.0 + kOnceMore*ep/kMe);
      for( size_t j = 0; j < nm; ++j )
        et.cos_tab2[k*nm + j] = sc.mats[j]->mu( e2 );
    }
  }

  // K fluorescence of the elements in each material.
  for( size_t m = 0; m < nm; ++m )
  {
    MatAtEnergy &me = et.mats[m];
    me.line_w.clear();
    me.line_mu_crystal.clear();
    me.line_mu_scene.clear();
    if( !(me.mu > 0.0) )
      continue;
    for( const pair<int,double> &za : sc.mats[m]->atoms )
    {
      const ceelo::FluorescenceData *fd = xsd.fluorescence( za.first );
      if( !fd || (fd->k_edge_keV >= e) || (fd->num_lines == 0) )
        continue;
      const double mu_k_w = za.second * 1.0E-24 * xsd.sigma_K_photoelectric( za.first, 1.0E-3*e )
                            * fd->fluorescence_yield;
      if( !(mu_k_w > 0.0) )
        continue;
      for( int l = 0; l < fd->num_lines; ++l )
      {
        const double el = fd->line_energy_keV[l];
        if( el <= 12.0 )
          continue;
        me.line_w.push_back( mu_k_w * fd->line_probability[l] / me.mu / kFourPi );
        me.line_mu_crystal.push_back( sc.crystal_mu( el ) );
        for( size_t j = 0; j < nm; ++j )
          me.line_mu_scene.push_back( sc.mats[j]->mu( el ) );
      }
    }
  }
}//finish_energy_tab(...)


struct PointOut
{
  double pbare = 0.0;     //bare detection probability (equivalent crystal)
  double t_fan = 0.0, t_cr = 0.0;
  double a_cs = 0.0, a_ms = 0.0, a_fl = 0.0;
  double ad_cr = 0.0, an_ad_cr = 0.0;   //g/cm2 along the central ray
};


/** The directions over which a once-scattered photon's next collision is sampled, for emission
 direction `om` (#evaluate_point, several materials): the 6 axes and 8 cube diagonals of om's frame
 about the detector axis - om, the detector axis's part across om, and their cross product - so they
 turn with the scene's rotations and mirrors about that axis, and a symmetric scene's reduced
 direction set gives the full set's answer. */
void collision_dirs( const V3 &om, const V3 &det_axis, vector<V3> &dirs )
{
  V3 e2 = det_axis - det_axis.dot( om )*om;
  if( e2.norm() < 1.0E-9 )
    e2 = om.cross( (std::fabs( om.x() ) < 0.9) ? V3( 1.0, 0.0, 0.0 ) : V3( 0.0, 1.0, 0.0 ) );
  e2.normalize();
  const V3 e3 = om.cross( e2 );
  dirs.clear();
  for( const double sg : { -1.0, 1.0 } )
  {
    dirs.push_back( sg*om );
    dirs.push_back( sg*e2 );
    dirs.push_back( sg*e3 );
  }
  for( const double a : { -1.0, 1.0 } )
    for( const double b : { -1.0, 1.0 } )
      for( const double c : { -1.0, 1.0 } )
        dirs.push_back( (a*om + b*e2 + c*e3).normalized() );
}//collision_dirs(...)


/** The model's terms at `p`.  `needs_scatter`, if given, sees the uncollided parts first (pbare, the
 transmissions and the central ray's g/cm2): false skips the scatter terms (left 0). */
PointOut evaluate_point( const SceneModel &sc, const EnergyTab &et, const V3 &p, const DirSet &dirs,
                         const Options &opt, const double ray_depth_cm,
                         const function<bool(const PointOut &)> &needs_scatter = nullptr )
{
  PointOut o;
  const size_t nm = sc.mats.size(), stride = nm + 1;
  const double e = et.energy;
  const auto D = []( const double mu, const double l ){ return 1.0 - exp( -mu*l ); };

  ConeSet cs;
  vector<Segment> segs, csegs;

  // Bare and fan-averaged uncollided.
  cone_rays( sc, p, 4*opt.cone_rays, cs, csegs );
  for( size_t r = 0; r < cs.u.size(); ++r )
  {
    const double d = cs.w[r] * D( et.mu_crystal, cs.chord[r] ) / kFourPi;
    double tau = 0.0;
    for( size_t j = 0; j < nm; ++j )
      tau += et.mu_scene[j] * cs.len[r*nm + j];
    o.pbare += d;
    o.t_fan += d * exp( -tau );
  }
  if( !(o.pbare > 0.0) )
    return o;
  o.t_fan /= o.pbare;

  // Production's central ray.
  {
    const V3 target = sc.det_face + ray_depth_cm*sc.det_axis;
    const V3 to = target - p;
    const double dist = to.norm();
    // A point on the ray's target (flat-disk legs, point at the face centre) has no chord to
    //  attenuate: leave the central ray unattenuated rather than normalise a zero vector.
    if( dist > 1.0E-12 )
      sc.segments( p, to/dist, dist, segs );
    else
      segs.clear();
    double tau = 0.0;
    for( const Segment &s : segs )
    {
      const MatModel &m = *sc.mats[s.mat];
      tau += et.mu_scene[s.mat] * s.len;
      o.ad_cr += m.rho * s.len;
      o.an_ad_cr += m.an * m.rho * s.len;
    }
    o.t_cr = exp( -tau );
  }
  if( needs_scatter && !needs_scatter( o ) )
    return o;

  const double *glx = (opt.depth_points <= 2) ? sm_gl2x : ((opt.depth_points == 3) ? sm_gl3x : sm_gl4x);
  const double *glw = (opt.depth_points <= 2) ? sm_gl2w : ((opt.depth_points == 3) ? sm_gl3w : sm_gl4w);
  const int ngl = std::max( 2, std::min( 4, opt.depth_points ) );

  // Per scatter material: A1 and its A1-weighted mean emission-chord AD (the "wtd" M argument).
  vector<double> a_m( nm, 0.0 ), ad_m( nm, 0.0 );

  // With several materials, per scatter material and A1-weighted: where its once-scattered photons
  //  next collide (total mu at E, over #collision_dirs: cw_m[m*nm + j]), and the exit filter of
  //  #kOnceMore (f_m).  A single-material scene needs neither.
  const bool stack = (nm > 1);
  vector<V3> cdirs;
  vector<double> f_m( nm, 0.0 ), cw_m( nm*nm, 0.0 ), cw_pt( nm, 0.0 ), cw_sub( nm, 0.0 );
  vector<Segment> col_segs;

  // Near-field multiple scatter.  M is a far-field ratio, but near the detector the multiply
  //  scattered photons gain more than the single ones (about beta times as much: they reach the
  //  crystal from a wider spread of points and directions), so each material's M is scaled by the
  //  single scatter's own near-to-far gain, a_m/a_far.  a_far is the same depth integral with each
  //  photon leaving along the line of sight u_far and striking the crystal face square on (the limit
  //  sphere_single_scatter takes).  Its exit transmission is the line of sight's, unless the cone has
  //  shorter ways out (an elongated shield end-on, a rod): then it rises toward the cone's mean, as
  //  far as the cone's geometric-mean transmission exceeds the line of sight's.  So a gain from shape
  //  is not read as nearness, while the spread of the cone's paths in a round shield (real nearness,
  //  large for lead) still is.  Nor is the scatter cones' own quadrature error (several % far from
  //  the detector at 16 rays), which far_den carries as the bare point's pb_cone/pbare.
  const V3 u_far = (sc.crystal_centre - p).normalized();
  double pb_cone = 0.0;
  cone_rays( sc, p, opt.cone_rays, cs, csegs );
  for( size_t r = 0; r < cs.u.size(); ++r )
    pb_cone += cs.w[r] * D( et.mu_crystal, cs.chord[r] ) / kFourPi;
  const double far_den = D( et.mu_crystal, sc.crystal_l ) * o.pbare / std::max( 1.0E-300, pb_cone );
  vector<double> a_far( nm, 0.0 );
  vector<Segment> fsegs;

  // At each scatter point the exponentials of all its rays - and of each fluorescence line on each,
  //  where a material's 16 K lines (uranium, lead) make them most of the model's cost - are taken
  //  together, by Eigen's vectorised exp (half std::exp's cost, within 2 ulp of it): `arg` holds,
  //  over the rays r and lines l, -tau_x(r), -mu_c(r) chord(r), then -tau_l(r), -mu_cl chord(r).  The
  //  buffers are Eigen's, aligned for its packets, so which values take the scalar exp (only a short
  //  tail) does not depend on where the heap put them.
  Eigen::ArrayXd arg, ex;
  vector<double> kern;

  for( size_t id = 0; id < dirs.u.size(); ++id )
  {
    const V3 &om = dirs.u[id];
    sc.segments( p, om, 1.0E30, segs );
    double ad_tot = 0.0;
    for( const Segment &s : segs )
      ad_tot += sc.mats[s.mat]->rho * s.len;

    if( stack )
      collision_dirs( om, sc.det_axis, cdirs );

    double tau = 0.0;
    for( const Segment &s : segs )
    {
      const MatAtEnergy &me = et.mats[s.mat];
      const double mu = me.mu, L_seg = s.len;
      if( !(mu > 0.0) || !(L_seg > 0.0) )
        continue;
      const double geo_per_len = (s.b - s.a) / L_seg;   //geometric distance per effective length
      const double mu_eff = std::max( mu, 0.5*me.mu_back );
      const int nsub = std::max( 1, std::min( 32, static_cast<int>( std::ceil( mu_eff*L_seg/opt.depth_step_mfp ) ) ) );
      const vector<double> &fk = me.kernel;

      for( int isub = 0; isub < nsub; ++isub )
      {
        const double l0 = L_seg*isub/nsub, L = L_seg/nsub;
        const double q = 1.0 - exp( -mu*L );
        const double pin = exp( -(tau + mu*l0) ) * q * dirs.w[id];
        double cs_sum = 0.0, fl_sum = 0.0, far_sum = 0.0, f_sub = 0.0;
        std::fill( cw_sub.begin(), cw_sub.end(), 0.0 );
        for( int k = 0; k < ngl; ++k )
        {
          const double uu = 0.5*(glx[k] + 1.0);
          const double lp = l0 - log( 1.0 - uu*q )/mu;
          const V3 x = p + (s.a + lp*geo_per_len)*om;

          // The far estimate's kernel, crystal and line-of-sight exit, at E'(om . u_far).
          double far_k = 0.0, far_t = 0.0;
          {
            const double c = om.dot( u_far );
            const double xg = (c + 1.0)*0.5*(kNumCos - 1);
            const int i = std::max( 0, std::min( kNumCos - 2, static_cast<int>( xg ) ) );
            const double t = xg - i, t1 = 1.0 - t;
            const double *ta = &et.cos_tab[i*stride], *tb = ta + stride;
            sc.segments( x, u_far, (sc.crystal_centre - x).norm(), fsegs );
            double tau_f = 0.0;
            for( const Segment &fs : fsegs )
              tau_f += (t1*ta[fs.mat] + t*tb[fs.mat]) * fs.len;
            far_t = exp( -tau_f );
            far_k = 0.5*glw[k] * me.cs_over_mu * kFourPi * (t1*fk[i] + t*fk[i+1])
                    * D( t1*ta[nm] + t*tb[nm], sc.crystal_l );
          }

          cone_rays( sc, x, opt.cone_rays, cs, csegs );
          const size_t nr = cs.u.size(), nl = me.line_w.size(), nexp = 2*nr*(1 + nl);
          if( static_cast<size_t>( arg.size() ) < nexp )
          {
            arg.resize( static_cast<Eigen::Index>( nexp ) );
            ex.resize( static_cast<Eigen::Index>( nexp ) );
          }
          kern.resize( nr );
          double *const av = arg.data();
          const double *const xv = ex.data();
          for( size_t r = 0; r < nr; ++r )
          {
            const double *len = &cs.len[r*nm];
            const double c = om.dot( cs.u[r] );
            const double xg = (c + 1.0)*0.5*(kNumCos - 1);
            const int i = std::max( 0, std::min( kNumCos - 2, static_cast<int>( xg ) ) );
            const double t = xg - i, t1 = 1.0 - t;
            const double *ta = &et.cos_tab[i*stride], *tb = ta + stride;
            double tau_x = 0.0;
            for( size_t j = 0; j < nm; ++j )
              tau_x += (t1*ta[j] + t*tb[j]) * len[j];
            const double mu_c = t1*ta[nm] + t*tb[nm];
            kern[r] = t1*fk[i] + t*fk[i+1];
            av[r] = -tau_x;
            av[nr + r] = -mu_c*cs.chord[r];
          }
          // The lines' arguments, line by line over the rays (runs the compiler vectorises).
          for( size_t l = 0; l < nl; ++l )
          {
            const double *mu_l = &me.line_mu_scene[l*nm], mu_cl = me.line_mu_crystal[l];
            double *a_t = av + 2*nr + l*nr, *a_c = av + 2*nr + (nl + l)*nr;
            for( size_t r = 0; r < nr; ++r )
              a_t[r] = 0.0;
            for( size_t j = 0; j < nm; ++j )
              for( size_t r = 0; r < nr; ++r )
                a_t[r] -= mu_l[j] * cs.len[r*nm + j];
            for( size_t r = 0; r < nr; ++r )
              a_c[r] = -mu_cl*cs.chord[r];
          }
          Eigen::Map<Eigen::ArrayXd>( ex.data(), static_cast<Eigen::Index>( nexp ) )
            = Eigen::Map<const Eigen::ArrayXd>( av, static_cast<Eigen::Index>( nexp ) ).exp();
          double kc = 0.0, kf = 0.0, kt = 0.0, kg = 0.0, kd = 0.0;
          for( size_t r = 0; r < nr; ++r )
          {
            kc += cs.w[r] * kern[r] * xv[r] * (1.0 - xv[nr + r]);
            const double det_r = cs.w[r] * (1.0 - xv[nr + r]);
            kt += det_r * xv[r];
            kg += det_r * av[r];
            kd += det_r;
          }
          if( kd > 0.0 )
          {
            // The cone's arithmetic and geometric-mean exit transmissions (av holds -tau).
            const double t_arith = kt/kd, t_geo = exp( kg/kd );
            const double shape = std::max( 1.0, t_geo/std::max( 1.0E-300, far_t ) );
            far_t = std::max( far_t, t_geo*std::min( t_arith/t_geo, shape ) );
          }
          far_sum += far_k * far_t;
          for( size_t l = 0; l < nl; ++l )
          {
            const double *e_t = xv + 2*nr + l*nr, *e_c = xv + 2*nr + (nl + l)*nr;
            double sum_l = 0.0;
            for( size_t r = 0; r < nr; ++r )
              sum_l += cs.w[r] * e_t[r] * (1.0 - e_c[r]);
            kf += me.line_w[l] * sum_l;
          }
          cs_sum += 0.5*glw[k] * me.cs_over_mu * kc;
          fl_sum += 0.5*glw[k] * kf;

          const double wk = 0.5*glw[k] * me.cs_over_mu * kc;
          if( !stack || !(wk > 0.0) )
            continue;

          // Where this point's once-scattered photons next collide: the first-collision probability
          //  in each material, along the collision directions.
          std::fill( cw_pt.begin(), cw_pt.end(), 0.0 );
          for( const V3 &u : cdirs )
          {
            sc.segments( x, u, 1.0E30, col_segs );
            double tau_t = 0.0;
            for( const Segment &s2 : col_segs )
            {
              const double t2 = et.mu_scene[s2.mat] * s2.len;
              cw_pt[s2.mat] += exp( -tau_t ) * (1.0 - exp( -t2 ));
              tau_t += t2;
            }
          }
          for( size_t j = 0; j < nm; ++j )
            cw_sub[j] += wk * cw_pt[j];

          // The exit filter: each ray's single-scatter weight, times the extra transmission through
          //  the other materials at the once-more-scattered energy.
          double fil = 0.0;
          for( size_t r = 0; r < nr; ++r )
          {
            const double xg = (om.dot( cs.u[r] ) + 1.0)*0.5*(kNumCos - 1);
            const int i = std::max( 0, std::min( kNumCos - 2, static_cast<int>( xg ) ) );
            const double t = xg - i, t1 = 1.0 - t;
            const double *ta = &et.cos_tab[i*stride], *tb = ta + stride;
            const double *t2a = &et.cos_tab2[i*nm], *t2b = t2a + nm;
            double dt = 0.0;
            for( size_t j = 0; j < nm; ++j )
              if( j != s.mat )
                dt += ((t1*t2a[j] + t*t2b[j]) - (t1*ta[j] + t*tb[j])) * cs.len[r*nm + j];
            fil += cs.w[r] * kern[r] * xv[r] * (1.0 - xv[nr + r]) * exp( -dt );
          }
          f_sub += 0.5*glw[k] * me.cs_over_mu * fil;
        }//for( depth points )

        const double acs = pin * cs_sum / o.pbare;
        o.a_cs += acs;
        o.a_fl += pin * fl_sum / o.pbare;
        a_m[s.mat] += acs;
        ad_m[s.mat] += acs * ad_tot;
        a_far[s.mat] += pin * far_sum / far_den;
        if( stack )
        {
          f_m[s.mat] += pin * f_sub / o.pbare;
          for( size_t j = 0; j < nm; ++j )
            cw_m[s.mat*nm + j] += pin * cw_sub[j] / o.pbare;
        }
      }//for( sub-segments )
      tau += mu * L_seg;
    }//for( segments )
  }//for( emission directions )

  // The multiple-scatter part gains beta times the single scatter's d1 = a_m/a_far - 1.  beta is fit
  //  to a scatter-order MC of this model's own physics carried to every order: water, Al, Fe, Cu, W
  //  and Pb spheres to AD 60, 344-1332 keV, 1-13 cm to the detector; 0.27% RMS in M.  Its energy and
  //  M dependence fade below iron's Z (water's beta stays near 2 as M grows).
  // TODO: revisit this mechanism (kept 2026-12-16, see TODO.md).  beta is an empirical fit, not
  //  derived physics, and the fit covers only spheres; it recovers ~30% of the order MC's near-field
  //  gain at 1 cm (~100% at 5 cm), and adds to rows that already over-read (an end-on rod, large
  //  low-Z volumes, water inside Pb).  A treatment of the multiple scatter's own spread in the
  //  geometry, at its lower energy, should replace it.
  for( size_t m = 0; m < nm; ++m )
  {
    if( !(a_m[m] > 0.0) )
      continue;
    // M from the table at the chord AD.  With several materials, the mix of the tables of the
    //  materials its once-scattered photons next collide in (water inside lead takes most of lead's M,
    //  lead inside water water's), then the exit filter: outer lead absorbs the degraded multiple
    //  scatter of inner water.  The near-field gain below then scales this far-field M.
    const double ad = ad_m[m]/a_m[m];
    double m_far = et.ms_factor( m, ad );
    if( stack )
    {
      double cw = 0.0, mix = 0.0;
      for( size_t j = 0; j < nm; ++j )
      {
        cw += cw_m[m*nm + j];
        mix += cw_m[m*nm + j] * et.ms_factor( j, ad );
      }
      if( cw > 0.0 )
        m_far = mix / cw;
      if( m_far > 1.0 )
        m_far = 1.0 + (m_far - 1.0) * std::min( 1.0, f_m[m]/a_m[m] );
    }
    double m_near = m_far;
    if( (a_far[m] > 0.0) && (m_far > 1.0) )
    {
      const double d1 = std::max( -0.5, std::min( 1.0, a_m[m]/a_far[m] - 1.0 ) );
      const double f_ms = (m_far - 1.0)/m_far;
      const double z_frac = std::min( 1.0, sc.mats[m]->an/26.0 );
      const double beta = std::max( 1.0, std::min( 3.5, 2.11 + (0.51*log( e/662.0 ) + 0.97*f_ms)*z_frac ) );
      m_near = 1.0 + (m_far - 1.0)*(1.0 + beta*d1)/(1.0 + d1);
    }
    o.a_ms += a_m[m] * m_near;
  }

  return o;
}//evaluate_point(...)


/** Scene symmetries (no offsets): rotation about the detector axis, and mirror planes p_k -> -p_k. */
struct Symmetry
{
  bool axisym = false;
  bool mirror[3] = { false, false, false };
};


Symmetry scene_symmetry( const Scene &scene, const bool use_symmetry )
{
  using GammaInteractionCalc::GeometryType;
  Symmetry s;
  if( !use_symmetry )
    return s;
  const bool no_x = (scene.source_offset[0] == 0.0), no_y = (scene.source_offset[1] == 0.0);
  switch( scene.geometry )
  {
    case GeometryType::Spherical:
    case GeometryType::CylinderEndOn:
      s.axisym = (no_x && no_y);
      s.mirror[0] = no_x;
      s.mirror[1] = no_y;
      break;
    case GeometryType::Rectangular:
      s.mirror[0] = no_x;
      s.mirror[1] = no_y;
      break;
    case GeometryType::CylinderSideOn:   //detector along +x at (d, -ox, -oy)
      s.mirror[1] = no_x;
      s.mirror[2] = no_y;
      break;
    case GeometryType::NumGeometryType:
      break;
  }
  return s;
}//scene_symmetry(...)


/** The direction set a point needs, given the scene's symmetries and where the point lies: the
 product grid, reduced by every symmetry the point is on (the reductions are exact, see
 #product_dirs). */
const DirSet &dirs_for_point( const Symmetry &sym, const V3 &p, const V3 &det_axis, const double scale,
                              const Options &opt, map<int,DirSet> &cache )
{
  const double eps = 1.0E-9 * std::max( 1.0, scale );
  const int axis = (std::fabs( det_axis[0] ) > 0.5) ? 0 : 2;
  const int e1 = (axis == 2) ? 0 : 1, e2 = (axis == 2) ? 1 : 2;
  const bool axisym = sym.axisym && (std::fabs( p[e1] ) < eps) && (std::fabs( p[e2] ) < eps);
  const bool half_e1 = !axisym && sym.mirror[e1] && (std::fabs( p[e1] ) < eps);
  const bool half_e2 = !axisym && sym.mirror[e2] && (std::fabs( p[e2] ) < eps);
  const int key = (axisym ? 4 : 0) | (half_e1 ? 1 : 0) | (half_e2 ? 2 : 0);
  const auto pos = cache.find( key );
  if( pos != cache.end() )
    return pos->second;
  return cache[key] = product_dirs( opt.polar_nodes, opt.azimuth_nodes, axis, half_e1, half_e2, axisym );
}//dirs_for_point(...)


/** The line path's cascade-field frame (CascadeFieldFrameT in VolumetricLineIntegration_imp.hpp),
 in double: same grid shapes, normalised coordinates and node order, and the same depth column.
 `det_pos` is the detector face centre, `outer` the source layer's outer dims and `core` the next
 layer in's (all zero for none), all cm. */
void init_field_frame( Correction::Field &f, const GammaInteractionCalc::GeometryType geometry,
                       const V3 &det_pos, const std::array<double,3> &outer, const std::array<double,3> &core )
{
  using GammaInteractionCalc::GeometryType;
  const bool has_core = (core[0] > 0.0);
  f.geometry = static_cast<int>( geometry );
  for( int k = 0; k < 3; ++k )
    f.outer[k] = outer[k];
  f.inner_radius = ((geometry == GeometryType::Spherical) && has_core) ? core[0] : 0.0;
  f.on_axis = (det_pos[0] == 0.0) && (det_pos[1] == 0.0);
  // A side-on cylinder keeps its azimuth whatever the detector's position (its far side is not its
  //  near side).
  if( geometry == GeometryType::CylinderSideOn )
    f.on_axis = false;

  const V3 dir = det_pos.normalized();
  const int k = (std::fabs( dir[0] ) < 0.6) ? 0 : ((std::fabs( dir[1] ) < 0.6) ? 1 : 2);
  V3 e( 0.0, 0.0, 0.0 );
  e[k] = 1.0;
  const V3 perp = dir.cross( e ).normalized();
  for( int i = 0; i < 3; ++i )
  {
    f.det_dir[i] = dir[i];
    f.det_perp[i] = perp[i];
  }

  f.periodic1 = false;
  switch( geometry )
  {
    case GeometryType::Spherical:
      f.n[0] = 4; f.n[1] = 4; f.n[2] = 1;
      break;
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
      f.n[0] = 4; f.n[1] = f.on_axis ? 1 : 4; f.n[2] = 4;
      f.periodic1 = !f.on_axis;
      break;
    case GeometryType::Rectangular:
      f.n[0] = f.on_axis ? 3 : 4; f.n[1] = f.on_axis ? 3 : 4; f.n[2] = 4;
      break;
    case GeometryType::NumGeometryType:
      f.n[0] = f.n[1] = f.n[2] = 1;
      break;
  }

  // The depth column: in from the surface facing the detector along the axis (the sphere's toward
  //  the detector), through the solid or down to the core.
  for( int i = 0; i < 3; ++i )
  {
    f.col_p0[i] = 0.0;
    f.col_in[i] = 0.0;
  }
  f.col_length = 0.0;
  const double side_x = (det_pos[0] < 0.0) ? -1.0 : 1.0, side_z = (det_pos[2] < 0.0) ? -1.0 : 1.0;
  switch( geometry )
  {
    case GeometryType::Spherical:
      for( int i = 0; i < 3; ++i )
      {
        f.col_p0[i] = outer[0]*f.det_dir[i];
        f.col_in[i] = -f.det_dir[i];
      }
      f.col_length = has_core ? (outer[0] - core[0]) : 2.0*outer[0];
      break;
    case GeometryType::CylinderEndOn:
      f.col_p0[2] = side_z*outer[1];
      f.col_in[2] = -side_z;
      f.col_length = has_core ? (outer[1] - core[1]) : 2.0*outer[1];
      break;
    case GeometryType::CylinderSideOn:
      f.col_p0[0] = side_x*outer[0];
      f.col_in[0] = -side_x;
      f.col_length = has_core ? (outer[0] - core[0]) : 2.0*outer[0];
      break;
    case GeometryType::Rectangular:
      f.col_p0[2] = side_z*outer[2];
      f.col_in[2] = -side_z;
      f.col_length = has_core ? (outer[2] - core[2]) : 2.0*outer[2];
      break;
    case GeometryType::NumGeometryType:
      break;
  }
  // As the line path: no column through a degenerate solid.
  double largest = 0.0;
  for( int i = 0; i < 3; ++i )
    largest = std::max( largest, std::fabs( outer[i] ) );
  if( !(f.col_length > 1.0E-6*largest) )
    f.col_length = 0.0;
}//init_field_frame(...)


/** Column point k of `n` (cm), as build_cascade_fields grades its D_k. */
V3 field_column_point( const Correction::Field &f, const int k, const int n )
{
  const double x = (n > 1) ? static_cast<double>( k )/(n - 1) : 0.0;
  const double D = f.col_length*x*x;
  return V3( f.col_p0[0] + D*f.col_in[0], f.col_p0[1] + D*f.col_in[1], f.col_p0[2] + D*f.col_in[2] );
}


/** Normalised coordinates of node (i0, i1, i2), as build_cascade_fields places them. */
void field_node_u( const Correction::Field &f, const int i0, const int i1, const int i2, double u[3] )
{
  u[0] = (f.n[0] > 1) ? static_cast<double>(i0)/(f.n[0] - 1) : 0.0;
  u[1] = f.periodic1 ? static_cast<double>(i1)/f.n[1] : ((f.n[1] > 1) ? static_cast<double>(i1)/(f.n[1] - 1) : 0.0);
  u[2] = (f.n[2] > 1) ? static_cast<double>(i2)/(f.n[2] - 1) : 0.0;
}


/** CascadeFieldFrameT::point. */
V3 field_point( const Correction::Field &f, const double u[3] )
{
  using GammaInteractionCalc::GeometryType;
  switch( static_cast<GeometryType>( f.geometry ) )
  {
    case GeometryType::Spherical:
    {
      const double r = f.inner_radius + u[0]*(f.outer[0] - f.inner_radius);
      const double ct = 2.0*u[1] - 1.0, st = sqrt( std::max( 0.0, 1.0 - ct*ct ) );
      return V3( r*(ct*f.det_dir[0] + st*f.det_perp[0]), r*(ct*f.det_dir[1] + st*f.det_perp[1]),
                 r*(ct*f.det_dir[2] + st*f.det_perp[2]) );
    }
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      const double r = u[0]*f.outer[0], th = f.on_axis ? 0.0 : 2.0*kPi*u[1];
      return V3( r*cos( th ), r*sin( th ), (2.0*u[2] - 1.0)*f.outer[1] );
    }
    case GeometryType::Rectangular:
      if( f.on_axis )
        return V3( u[0]*f.outer[0], u[1]*f.outer[1], (2.0*u[2] - 1.0)*f.outer[2] );
      return V3( (2.0*u[0] - 1.0)*f.outer[0], (2.0*u[1] - 1.0)*f.outer[1], (2.0*u[2] - 1.0)*f.outer[2] );
    case GeometryType::NumGeometryType:
      break;
  }
  return V3( 0.0, 0.0, 0.0 );
}//field_point(...)


/** CascadeFieldFrameT::coords. */
void field_coords( const Correction::Field &f, const V3 &p, double u[3] )
{
  using GammaInteractionCalc::GeometryType;
  u[0] = u[1] = u[2] = 0.0;
  switch( static_cast<GeometryType>( f.geometry ) )
  {
    case GeometryType::Spherical:
    {
      const double r = p.norm(), dr = f.outer[0] - f.inner_radius;
      u[0] = (dr > 0.0) ? (r - f.inner_radius)/dr : 0.0;
      const double ct = (r > 0.0) ? (p[0]*f.det_dir[0] + p[1]*f.det_dir[1] + p[2]*f.det_dir[2])/r : 0.0;
      u[1] = 0.5*(ct + 1.0);
      break;
    }
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
    {
      u[0] = (f.outer[0] > 0.0) ? sqrt( p[0]*p[0] + p[1]*p[1] )/f.outer[0] : 0.0;
      if( !f.on_axis )
      {
        double th = atan2( p[1], p[0] );
        if( th < 0.0 )
          th += 2.0*kPi;
        u[1] = th/(2.0*kPi);
      }
      u[2] = (f.outer[1] > 0.0) ? 0.5*(p[2]/f.outer[1] + 1.0) : 0.5;
      break;
    }
    case GeometryType::Rectangular:
      for( int k = 0; k < 3; ++k )
      {
        const bool folded = f.on_axis && (k < 2);
        u[k] = (f.outer[k] > 0.0) ? (folded ? (std::fabs( p[k] )/f.outer[k]) : (0.5*(p[k]/f.outer[k] + 1.0))) : 0.0;
      }
      break;
    case GeometryType::NumGeometryType:
      break;
  }
}//field_coords(...)


/** A canonical representative of `p` under the scene's symmetries: the model's R is the same at
 every point of the orbit, so field nodes that share one are computed once. */
V3 canonical_point( const Symmetry &sym, const V3 &p )
{
  V3 c = p;
  for( int k = 0; k < 3; ++k )
    if( sym.mirror[k] )
      c[k] = std::fabs( c[k] );
  if( sym.axisym )
    c = V3( sqrt( c[0]*c[0] + c[1]*c[1] ), 0.0, c[2] );
  return c;
}


/** Multilinear interpolation weights along one axis (clamped). */
void axis_weights( const vector<double> &ax, const double x, int &i0, double &t )
{
  if( ax.size() <= 1 )
  {
    i0 = 0;
    t = 0.0;
    return;
  }
  if( x <= ax.front() )
  {
    i0 = 0;
    t = 0.0;
    return;
  }
  if( x >= ax.back() )
  {
    i0 = static_cast<int>( ax.size() ) - 2;
    t = 1.0;
    return;
  }
  const size_t hi = std::upper_bound( ax.begin(), ax.end(), x ) - ax.begin();
  i0 = static_cast<int>( hi ) - 1;
  t = (x - ax[i0]) / (ax[i0+1] - ax[i0]);
}


/** The primary-energy grid the model is computed on, then interpolated to the partner energies. */
vector<double> energy_grid( const vector<double> &partners, const vector<shared_ptr<const MatModel>> &mats )
{
  vector<double> usable;
  for( const double e : partners )
    if( e >= kMinPartnerEnergy )
      usable.push_back( e );
  if( usable.empty() )
    return usable;
  std::sort( usable.begin(), usable.end() );
  usable.erase( std::unique( usable.begin(), usable.end() ), usable.end() );

  const double lo = usable.front(), hi = usable.back();
  const int n_log = std::max( 2, static_cast<int>( std::ceil( 5.0*log10( hi/lo ) ) ) + 1 );
  if( usable.size() <= static_cast<size_t>( n_log ) )
    return usable;

  vector<double> grid;
  for( int i = 0; i < n_log; ++i )
    grid.push_back( lo * pow( hi/lo, double(i)/(n_log - 1) ) );

  // Bracket the K edges of the scene's elements: T and A jump there.
  const ceelo::CrossSectionData &xsd = ceelo::CrossSectionData::instance();
  set<int> zs;
  for( const shared_ptr<const MatModel> &m : mats )
    for( const pair<int,double> &za : m->atoms )
      zs.insert( za.first );
  for( const int z : zs )
  {
    const ceelo::FluorescenceData *fd = xsd.fluorescence( z );
    if( !fd )
      continue;
    const double edge = fd->k_edge_keV;
    if( (edge*0.998 > lo) && (edge*1.002 < hi) )
    {
      grid.push_back( edge*0.998 );
      grid.push_back( edge*1.002 );
    }
  }
  std::sort( grid.begin(), grid.end() );
  return grid;
}//energy_grid(...)


/** Linear-in-log-energy interpolation from the grid to each partner energy (clamped). */
vector<double> to_partners( const vector<double> &grid, const vector<double> &r_grid,
                            const vector<double> &partners )
{
  vector<double> out( partners.size(), 1.0 );
  if( grid.empty() )
    return out;
  vector<double> lg( grid.size() );
  for( size_t i = 0; i < grid.size(); ++i )
    lg[i] = log( grid[i] );
  for( size_t j = 0; j < partners.size(); ++j )
  {
    if( partners[j] < kMinPartnerEnergy )
      continue;   //not modeled: production's own total stands
    int i0;
    double t;
    axis_weights( lg, log( std::max( 1.0, partners[j] ) ), i0, t );
    out[j] = (grid.size() == 1) ? r_grid[0] : ((1.0 - t)*r_grid[i0] + t*r_grid[i0+1]);
  }
  return out;
}


/** Everything #compute and #pointTerms share: the scene and per-energy tables. */
struct Model
{
  SceneModel sc;
  Symmetry sym;
  double scale_cm = 1.0;
  vector<double> grid;
  vector<EnergyTab> tabs;
  GammaInteractionCalc::ShieldScatterAugment production_table;
  bool use_production_table = false;
  string det_key;
};


std::array<double,3> cumulative_outer( const Scene &scene, const size_t layer )
{
  using GammaInteractionCalc::GeometryType;
  std::array<double,3> outer{ { 0.0, 0.0, 0.0 } };
  for( size_t i = 0; i <= layer; ++i )
  {
    const Layer &l = scene.layers[i];
    if( !l.material )
    {
      const double t = (l.generic_ad * PhysicalUnits::cm2 / PhysicalUnits::g) / kGenericDensity;
      for( double &o : outer )
        o += t;
      continue;
    }
    for( int k = 0; k < 3; ++k )
      outer[k] += l.thickness[k] / PhysicalUnits::cm;
  }
  return outer;
}


/** The fit's own cumulative shell dims (cm): material layers only - a generic layer has no extent
 there.  The field nodes sit where the line path puts its own. */
std::array<double,3> fit_outer_dims( const Scene &scene, const size_t layer )
{
  std::array<double,3> outer{ { 0.0, 0.0, 0.0 } };
  for( size_t i = 0; i <= layer; ++i )
    if( scene.layers[i].material )
      for( int k = 0; k < 3; ++k )
        outer[k] += scene.layers[i].thickness[k] / PhysicalUnits::cm;
  return outer;
}


void build_model( const Scene &scene, const Detector &det, const vector<double> &energies,
                  const string &data_directory, const Options &opt, const bool multithread, Model &model )
{
  using GammaInteractionCalc::GeometryType;
  if( scene.layers.size() > static_cast<size_t>( kMaxLayers ) )
    throw runtime_error( "CascadeScatterModel: too many layers" );
  if( !det.intrinsic_total || !(det.crystal_radius > 0.0) || !(det.crystal_length > 0.0) )
    throw runtime_error( "CascadeScatterModel: invalid detector" );

  SceneModel &sc = model.sc;
  const double cm = PhysicalUnits::cm;

  // Regions, innermost first; layers of one material share a model.
  map<string,int> mat_index;
  for( size_t i = 0; i < scene.layers.size(); ++i )
  {
    const Layer &l = scene.layers[i];
    const shared_ptr<MatModel> mm = make_material( l );
    Shape s;
    const std::array<double,3> outer = cumulative_outer( scene, i );
    switch( scene.geometry )
    {
      case GeometryType::Spherical:
        s.kind = Shape::Sphere;
        s.d[0] = outer[0];
        break;
      case GeometryType::CylinderEndOn:
      case GeometryType::CylinderSideOn:
        s.kind = Shape::Cylinder;
        s.d[0] = outer[0];
        s.d[1] = outer[1];
        break;
      case GeometryType::Rectangular:
        s.kind = Shape::Box;
        for( int k = 0; k < 3; ++k )
          s.d[k] = outer[k];
        break;
      case GeometryType::NumGeometryType:
        throw runtime_error( "CascadeScatterModel: invalid geometry" );
    }
    // Generic layers innermost (no material layer inside them) are a ball, whatever the geometry: a
    //  ray from the centre then crosses the same AD in every direction, as it does through a generic
    //  layer further out (it still nests, the next solid being at least that big).
    bool generic_core = true;
    for( size_t j = 0; j <= i; ++j )
      generic_core = (generic_core && !scene.layers[j].material);
    if( generic_core && (s.kind != Shape::Sphere) )
    {
      s.kind = Shape::Sphere;
      s.d[0] = outer[0];
      s.d[1] = s.d[2] = 0.0;
    }
    int mat = -1;
    if( mm && (mm->rho > 1.0E-9) )
    {
      auto pos = mat_index.find( mm->key );
      if( pos == mat_index.end() )
      {
        pos = mat_index.emplace( mm->key, static_cast<int>( sc.mats.size() ) ).first;
        sc.mats.push_back( mm );
      }
      mat = pos->second;
    }
    sc.shapes.push_back( s );
    sc.region_mat.push_back( mat );
    for( int k = 0; k < 3; ++k )
      model.scale_cm = std::max( model.scale_cm, s.d[k] );
  }//for( layers )

  // Detector, as GammaInteractionCalc::detector_geom_from_config places it.
  const double dist = scene.distance / cm, ox = scene.source_offset[0] / cm, oy = scene.source_offset[1] / cm;
  if( scene.geometry == GeometryType::CylinderSideOn )
  {
    sc.det_face = V3( dist, -ox, -oy );
    sc.det_axis = V3( 1.0, 0.0, 0.0 );
  }else
  {
    sc.det_face = V3( -ox, -oy, dist );
    sc.det_axis = V3( 0.0, 0.0, 1.0 );
  }
  sc.crystal_r = det.crystal_radius / cm;
  sc.crystal_l = det.crystal_length / cm;
  sc.crystal_setback = det.crystal_setback / cm;
  sc.crystal_centre = sc.det_face + (sc.crystal_setback + 0.5*sc.crystal_l)*sc.det_axis;
  sc.bound_r = sqrt( sc.crystal_r*sc.crystal_r + 0.25*sc.crystal_l*sc.crystal_l ) * 1.0001;
  const double L = sc.crystal_l;
  sc.crystal_mu.build( [&det,L]( const double e ){
    const double eps = std::max( 0.0, std::min( 0.999, det.intrinsic_total( e ) ) );
    return -log( 1.0 - eps ) / L;
  } );
  model.scale_cm = std::max( model.scale_cm, dist );

  model.sym = scene_symmetry( scene, opt.use_symmetry );

  // The detector shape, for the material-table memo key.
  {
    ostringstream key;
    key.precision( 8 );
    for( const double e : { 15., 30., 60., 100., 200., 400., 700., 1000., 1500., 2500. } )
      key << det.intrinsic_total( e ) << ",";
    model.det_key = key.str();
  }

  model.grid = energies;
  model.tabs.resize( energies.size() );
  for( size_t ie = 0; ie < energies.size(); ++ie )
    model.tabs[ie].energy = energies[ie];
  if( sc.mats.empty() || energies.empty() )
    return;

  const shared_ptr<const GadrasShieldScatter> gadras = gadras_db( data_directory );

  // Material-at-energy parts (the costly multiple-scatter tables), in parallel.
  vector<vector<shared_ptr<const MatAtEnergy>>> parts( energies.size(),
                                                       vector<shared_ptr<const MatAtEnergy>>( sc.mats.size() ) );
  const function<double(double)> eps = det.intrinsic_total;
  const auto build_part = [&]( const size_t ie, const size_t m ){
    parts[ie][m] = material_at_energy( *sc.mats[m], energies[ie], model.det_key, *gadras, eps );
  };
  if( multithread )
  {
    SpecUtilsAsync::ThreadPool pool;
    for( size_t ie = 0; ie < energies.size(); ++ie )
      for( size_t m = 0; m < sc.mats.size(); ++m )
        pool.post( [&build_part,ie,m](){ build_part( ie, m ); } );
    pool.join();
  }else
  {
    for( size_t ie = 0; ie < energies.size(); ++ie )
      for( size_t m = 0; m < sc.mats.size(); ++m )
        build_part( ie, m );
  }

  for( size_t ie = 0; ie < energies.size(); ++ie )
  {
    EnergyTab &et = model.tabs[ie];
    for( size_t m = 0; m < sc.mats.size(); ++m )
      et.mats.push_back( *parts[ie][m] );
    finish_energy_tab( sc, et );
  }

  model.use_production_table = scene.production_scatter_table;
  if( model.use_production_table )
    model.production_table.build( energies, det.intrinsic_total, scene.production_frac_h, data_directory );
}//build_model(...)


/** Production's scatter term at a point (relative to its bare total): the table at its central ray. */
double production_term( const Model &model, const size_t ie, const PointOut &o )
{
  if( model.use_production_table && model.production_table.valid() && (o.ad_cr > 0.0) )
    return model.production_table.evaluate( model.tabs[ie].energy, o.an_ad_cr/o.ad_cr, o.ad_cr );
  return 0.0;
}


/** R at one point and grid energy; `production`, when given, gets production's partner total there
 (the bare probability times central-ray transmission plus its scatter table - what R multiplies). */
double ratio_of( const Model &model, const size_t ie, const PointOut &o, const bool fan_denominator,
                 double *production = nullptr )
{
  if( production )
    *production = 0.0;
  if( !(o.pbare > 0.0) )
    return 1.0;
  const double num = o.t_fan + o.a_ms + o.a_fl;
  const double a_prod = production_term( model, ie, o );
  if( production )
    *production = o.pbare*(o.t_cr + a_prod);
  const double den = (fan_denominator ? o.t_fan : o.t_cr) + a_prod;
  if( !(den > 1.0E-12) || !(num > 0.0) )
    return 1.0;
  return std::max( 0.05, std::min( 20.0, num/den ) );
}


/** Whether #ratio_of depends on a point's scatter terms, from its uncollided parts alone: not when
 production's denominator is 1e-12 or less (a ratio of 1), nor when the uncollided numerator alone is
 over 20 times it (the scatter only adds to it: the cap of 20). */
bool scatter_matters( const Model &model, const size_t ie, const PointOut &o, const bool fan_denominator )
{
  if( !(o.pbare > 0.0) )
    return false;
  const double den = (fan_denominator ? o.t_fan : o.t_cr) + production_term( model, ie, o );
  if( !(den > 1.0E-12) )
    return false;
  return !(o.t_fan/den > 20.0);
}


double cpu_now()
{
  return static_cast<double>( std::clock() ) / CLOCKS_PER_SEC;
}
}//namespace


const vector<double> &Correction::centreRatios() const
{
  return m_centre_ratio;
}


bool Correction::hasLayer( const size_t layer ) const
{
  for( const pair<size_t,Field> &f : m_fields )
    if( f.first == layer )
      return true;
  return false;
}


bool Correction::layerRatios( const size_t layer, const double position[3], vector<double> &out ) const
{
  for( const pair<size_t,Field> &lf : m_fields )
    if( lf.first == layer )
      return layerInterpolate( layer, position, lf.second.element_ratios.empty() ? lf.second.ratios
                                                                                 : lf.second.element_ratios, out );
  out.assign( m_partner_energies.size(), 1.0 );
  return false;
}//layerRatios(...)


const Correction::Field *Correction::layerField( const size_t layer ) const
{
  for( const pair<size_t,Field> &lf : m_fields )
    if( lf.first == layer )
      return &lf.second;
  return nullptr;
}


vector<std::array<double,3>> Correction::layerNodePositions( const size_t layer ) const
{
  vector<std::array<double,3>> answer;
  for( const pair<size_t,Field> &lf : m_fields )
  {
    if( lf.first != layer )
      continue;
    const Field &f = lf.second;
    for( int i0 = 0; i0 < f.n[0]; ++i0 )
      for( int i1 = 0; i1 < f.n[1]; ++i1 )
        for( int i2 = 0; i2 < f.n[2]; ++i2 )
        {
          double u[3];
          field_node_u( f, i0, i1, i2, u );
          const V3 p = field_point( f, u ) * PhysicalUnits::cm;
          answer.push_back( { { p[0], p[1], p[2] } } );
        }
  }
  return answer;
}//layerNodePositions(...)


vector<std::array<double,3>> Correction::layerColumnPositions( const size_t layer ) const
{
  vector<std::array<double,3>> answer;
  for( const pair<size_t,Field> &lf : m_fields )
  {
    if( lf.first != layer )
      continue;
    const Field &f = lf.second;
    const int n = static_cast<int>( f.column_ratios.size() );
    for( int k = 0; k < n; ++k )
    {
      const V3 p = field_column_point( f, k, n ) * PhysicalUnits::cm;
      answer.push_back( { { p[0], p[1], p[2] } } );
    }
  }
  return answer;
}//layerColumnPositions(...)


bool Correction::layerInterpolate( const size_t layer, const double position[3],
                                   const vector<vector<double>> &node_values, vector<double> &out ) const
{
  out.assign( node_values.empty() ? m_partner_energies.size() : node_values.front().size(), 1.0 );
  for( const pair<size_t,Field> &lf : m_fields )
  {
    if( lf.first != layer )
      continue;
    const Field &f = lf.second;
    if( node_values.size() != static_cast<size_t>( f.n[0]*f.n[1]*f.n[2] ) )
      return false;
    const V3 p( position[0]/PhysicalUnits::cm, position[1]/PhysicalUnits::cm, position[2]/PhysicalUnits::cm );
    double u[3];
    field_coords( f, p, u );

    // CascadeFieldT::interpolate: trilinear, the periodic axis wrapping, others clamped.
    int i0[3], i1[3];
    double t[3];
    for( int ax = 0; ax < 3; ++ax )
    {
      const int na = f.n[ax];
      if( na <= 1 )
      {
        i0[ax] = i1[ax] = 0;
        t[ax] = 0.0;
        continue;
      }
      if( f.periodic1 && (ax == 1) )
      {
        const double v = u[ax]*na;
        const double wrapped = v - std::floor( v/na )*na;
        const int lo = std::min( na - 1, std::max( 0, static_cast<int>( std::floor( wrapped ) ) ) );
        i0[ax] = lo;
        i1[ax] = (lo + 1) % na;
        t[ax] = wrapped - lo;
        continue;
      }
      const double v = u[ax]*(na - 1);
      const int lo = std::max( 0, std::min( na - 2, static_cast<int>( std::floor( v ) ) ) );
      i0[ax] = lo;
      i1[ax] = lo + 1;
      t[ax] = std::max( 0.0, std::min( 1.0, v - lo ) );
    }

    std::fill( out.begin(), out.end(), 0.0 );
    for( int c = 0; c < 8; ++c )
    {
      const bool b0 = c & 1, b1 = c & 2, b2 = c & 4;
      const double w = (b0 ? t[0] : 1.0 - t[0]) * (b1 ? t[1] : 1.0 - t[1]) * (b2 ? t[2] : 1.0 - t[2]);
      if( w == 0.0 )
        continue;
      const int idx = ((b0 ? i1[0] : i0[0])*f.n[1] + (b1 ? i1[1] : i0[1]))*f.n[2] + (b2 ? i1[2] : i0[2]);
      const vector<double> &r = node_values[idx];
      for( size_t j = 0; j < out.size(); ++j )
        out[j] += w * r[j];
    }
    return true;
  }
  return false;
}//layerInterpolate(...)


const vector<vector<double>> *Correction::layerNodeRatios( const size_t layer, const int n[3] ) const
{
  for( const pair<size_t,Field> &lf : m_fields )
  {
    if( lf.first != layer )
      continue;
    const Field &f = lf.second;
    if( (f.n[0] != n[0]) || (f.n[1] != n[1]) || (f.n[2] != n[2]) )
      return nullptr;
    return &f.ratios;
  }
  return nullptr;
}//layerNodeRatios(...)


const vector<vector<double>> *Correction::layerColumnRatios( const size_t layer, const int n ) const
{
  for( const pair<size_t,Field> &lf : m_fields )
  {
    if( lf.first != layer )
      continue;
    const Field &f = lf.second;
    if( f.column_ratios.empty() || (static_cast<int>( f.column_ratios.size() ) != n) )
      return nullptr;
    return &f.column_ratios;
  }
  return nullptr;
}//layerColumnRatios(...)


double Correction::maxRelativeChange( const Correction &other ) const
{
  const double inf = std::numeric_limits<double>::infinity();
  if( (m_partner_energies != other.m_partner_energies)
      || (m_centre_ratio.size() != other.m_centre_ratio.size())
      || (m_fields.size() != other.m_fields.size()) )
    return inf;
  double change = 0.0;
  for( size_t j = 0; j < m_centre_ratio.size(); ++j )
    change = std::max( change, std::fabs( m_centre_ratio[j]/other.m_centre_ratio[j] - 1.0 ) );
  for( size_t i = 0; i < m_fields.size(); ++i )
  {
    const Field &a = m_fields[i].second, &b = other.m_fields[i].second;
    if( (m_fields[i].first != other.m_fields[i].first) || (a.ratios.size() != b.ratios.size())
        || (a.column_ratios.size() != b.column_ratios.size()) )
      return inf;
    for( size_t k = 0; k < a.ratios.size(); ++k )
      for( size_t j = 0; j < a.ratios[k].size(); ++j )
        change = std::max( change, std::fabs( a.ratios[k][j]/b.ratios[k][j] - 1.0 ) );
    for( size_t k = 0; k < a.column_ratios.size(); ++k )
      for( size_t j = 0; j < a.column_ratios[k].size(); ++j )
        change = std::max( change, std::fabs( a.column_ratios[k][j]/b.column_ratios[k][j] - 1.0 ) );
    const vector<vector<double>> &ea = a.element_ratios.empty() ? a.ratios : a.element_ratios;
    const vector<vector<double>> &eb = b.element_ratios.empty() ? b.ratios : b.element_ratios;
    for( size_t k = 0; k < ea.size(); ++k )
      for( size_t j = 0; j < ea[k].size(); ++j )
        change = std::max( change, std::fabs( ea[k][j]/eb[k][j] - 1.0 ) );
  }
  return change;
}//maxRelativeChange(...)


/** The solid of a field's frame (cm, the fit's shells - #fit_outer_dims). */
Shape field_shape( const GammaInteractionCalc::GeometryType geometry, const std::array<double,3> &dims )
{
  using GammaInteractionCalc::GeometryType;
  Shape s;
  switch( geometry )
  {
    case GeometryType::Spherical:
      s.kind = Shape::Sphere;
      s.d[0] = dims[0];
      break;
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
      s.kind = Shape::Cylinder;
      s.d[0] = dims[0];
      s.d[1] = dims[1];
      break;
    case GeometryType::Rectangular:
    case GeometryType::NumGeometryType:
      s.kind = Shape::Box;
      for( int k = 0; k < 3; ++k )
        s.d[k] = dims[k];
      break;
  }
  return s;
}//field_shape(...)


/** Path (cm) from `p` toward `target` through `outer` less any through `core` - the line path's
 D(p) (#CascadeDepthT in VolumetricLineIntegration_imp.hpp). */
double own_path( const Shape &outer, const Shape *core, const V3 &p, const V3 &target )
{
  const V3 e = target - p;
  const double dist = e.norm();
  if( !(dist > 0.0) )
    return 0.0;
  const V3 u = e/dist;
  double t0, t1, D = 0.0;
  if( outer.intersect( p, u, t0, t1 ) )
    D = t1 - std::max( t0, 0.0 );
  if( core && core->intersect( p, u, t0, t1 ) )
    D -= t1 - std::max( t0, 0.0 );
  return std::max( 0.0, D );
}//own_path(...)


/** ln R on a field's depth column at one grid energy, and its value at depth D: log-linear between
 the column's points, flat beyond them - the line path's depth shape F (#CascadeFieldT). */
struct ColumnProfile
{
  vector<double> D, ln_r;

  double at( const double d ) const
  {
    if( D.size() < 2 )
      return 1.0;
    if( d <= D.front() )
      return exp( ln_r.front() );
    if( d >= D.back() )
      return exp( ln_r.back() );
    const size_t hi = std::upper_bound( D.begin(), D.end(), d ) - D.begin();
    const double t = (d - D[hi-1])/(D[hi] - D[hi-1]);
    return exp( ln_r[hi-1] + t*(ln_r[hi] - ln_r[hi-1]) );
  }
};//struct ColumnProfile


/** A field's nodes as #compute fits them (NODE FIT): its grid nodes, and samples over its grid
 cells, each with its cell's corners and their multilinear weights. */
struct FieldFit
{
  struct Sample
  {
    size_t point = 0;                  //index into compute()'s nodes
    double weight = 0.0;               //quadrature times volume element
    double D = 0.0, q = 1.0;
    int ncorner = 0;
    std::array<int,8> corner{};        //grid node indices
    std::array<double,8> phi{};
  };

  size_t field = 0;
  int mat = -1;                        //the source layer's material (SceneModel::mats), -1 if none
  vector<size_t> node;                 //per grid node: its index into compute()'s nodes
  vector<double> node_D, node_q;
  vector<Sample> samples;
  vector<std::array<int,2>> edges;     //neighbouring grid nodes, for the smoothing
};//struct FieldFit


/** The grid ends that are the source's lateral surface: {axis, node index, step inward}.  A sphere's
 and an end-on cylinder's outer radius; a side-on cylinder's radius and its end caps (which lie
 along the detector direction); a box's x and y faces - folded to their positive halves when the
 detector is on the axis.  Not an end-on cylinder's or a box's faces toward and away from the
 detector: the depth column carries those.  (A sphere's or side-on cylinder's outer radius includes
 its points nearest and farthest from the detector; there R/rho is flat across the cell, so they
 keep about their point value.) */
vector<std::array<int,3>> wall_sides( const Correction::Field &f )
{
  using GammaInteractionCalc::GeometryType;
  vector<std::array<int,3>> sides;
  const auto add = [&]( const int axis, const bool low, const bool high ){
    if( f.n[axis] < 2 )
      return;
    if( low )
      sides.push_back( { axis, 0, 1 } );
    if( high )
      sides.push_back( { axis, f.n[axis] - 1, -1 } );
  };
  switch( static_cast<GeometryType>( f.geometry ) )
  {
    case GeometryType::Spherical:
    case GeometryType::CylinderEndOn:
      add( 0, false, true );
      break;
    case GeometryType::CylinderSideOn:
      add( 0, false, true );
      add( 2, true, true );
      break;
    case GeometryType::Rectangular:
      add( 0, !f.on_axis, true );
      add( 1, !f.on_axis, true );
      break;
    case GeometryType::NumGeometryType:
      break;
  }
  return sides;
}//wall_sides(...)


/** The grid axis along which a field's source is entered from its side facing the detector: an
 end-on cylinder's and a box's axis (z, the depth column's direction), a sphere's polar axis about the
 detector direction, a side-on cylinder's azimuth.  Per node index along it: the number of grid steps
 from the facing end.  `axis` is -1 when there is none. */
struct DepthAxis
{
  int axis = -1;
  bool periodic = false;
  vector<int> row;
};

DepthAxis depth_axis( const Correction::Field &f )
{
  using GammaInteractionCalc::GeometryType;
  DepthAxis d;
  switch( static_cast<GeometryType>( f.geometry ) )
  {
    case GeometryType::Spherical:
      d.axis = 1;   //u1 = (1 + cos theta)/2: u1 = 1 faces the detector
      break;
    case GeometryType::CylinderEndOn:
    case GeometryType::Rectangular:
      d.axis = 2;
      break;
    case GeometryType::CylinderSideOn:
      d.axis = f.periodic1 ? 1 : -1;   //(a side-on cylinder always keeps its azimuth)
      d.periodic = true;
      break;
    case GeometryType::NumGeometryType:
      break;
  }
  if( (d.axis < 0) || (f.n[d.axis] < 2) )
  {
    d.axis = -1;
    return d;
  }

  const int n = f.n[d.axis];
  d.row.assign( static_cast<size_t>( n ), 0 );
  if( d.periodic )
  {
    // The facing node is the one nearest the detector's azimuth; the others count their steps from
    //  it the short way round.
    double th = atan2( f.det_dir[1], f.det_dir[0] );
    if( th < 0.0 )
      th += 2.0*kPi;
    const int facing = static_cast<int>( std::lround( th/(2.0*kPi)*n ) ) % n;
    for( int i = 0; i < n; ++i )
    {
      int diff = ((i - facing) % n + n) % n;
      if( 2*diff > n )
        diff -= n;
      d.row[i] = std::abs( diff );
    }
  }else
  {
    // The sphere's u1 = 1 faces the detector; an end-on cylinder's or box's z end on the detector's
    //  side does (as init_field_frame's column).
    const bool high = (d.axis == 1) || !(f.det_dir[2] < 0.0);
    const int facing = high ? (n - 1) : 0;
    for( int i = 0; i < n; ++i )
    {
      d.row[i] = std::abs( facing - i );
    }
  }
  return d;
}//depth_axis(...)


/** The volume element of the frame's normalised coordinates, up to a constant. */
double field_volume_element( const Correction::Field &f, const double u[3] )
{
  using GammaInteractionCalc::GeometryType;
  switch( static_cast<GeometryType>( f.geometry ) )
  {
    case GeometryType::Spherical:
    {
      const double r = f.inner_radius + u[0]*(f.outer[0] - f.inner_radius);
      return r*r;
    }
    case GeometryType::CylinderEndOn:
    case GeometryType::CylinderSideOn:
      return u[0]*f.outer[0];
    case GeometryType::Rectangular:
    case GeometryType::NumGeometryType:
      break;
  }
  return 1.0;
}//field_volume_element(...)


/** Whether the scene's centre point sits in a solid sphere with a single layer of mass, on the detector
 axis in front of it (Options::production_for_single_sphere).  Layers under 1% of the stack's areal
 density (a little air) do not count, but the massive layer must be the first with any extent: a
 hollow shell keeps the model (its RMS ties production's, and production's worst row is worse). */
static bool single_sphere_centre( const Scene &scene )
{
  // Without its scatter table production's total is the uncollided T alone: the model's R stands.
  if( !scene.production_scatter_table
     || (scene.geometry != GammaInteractionCalc::GeometryType::Spherical) || scene.production_fan_transmission
     || (scene.source_offset[0] != 0.0) || (scene.source_offset[1] != 0.0) )
    return false;

  vector<double> ads;
  for( const Layer &l : scene.layers )
  {
    const double ad = l.material ? (static_cast<double>( l.material->density ) * l.thickness[0])
                                 : l.generic_ad;
    ads.push_back( std::max( 0.0, ad ) );
  }
  const double total = std::accumulate( begin(ads), end(ads), 0.0 );
  if( !(total > 0.0) )
    return false;

  size_t num_massive = 0;
  bool extent_inside = false;   //a layer with extent before the massive one: a cavity
  for( size_t i = 0; i < ads.size(); ++i )
  {
    if( ads[i] >= 0.01*total )
    {
      if( extent_inside )
        return false;
      ++num_massive;
    }else if( !num_massive && scene.layers[i].material && (scene.layers[i].thickness[0] > 0.0) )
    {
      extent_inside = true;
    }
  }
  return (num_massive == 1);
}//single_sphere_centre(...)


shared_ptr<const Correction> compute( const Scene &scene, const Detector &detector,
                                      const vector<double> &partner_energies,
                                      const string &data_directory, const Options &options )
{
  using GammaInteractionCalc::GeometryType;
  const double cpu_start = cpu_now();

  auto answer = make_shared<Correction>();
  answer->m_partner_energies = partner_energies;
  if( scene.centre_point )
    answer->m_centre_ratio.assign( partner_energies.size(), 1.0 );

  // A centre point that keeps production's total, and no source layer: nothing to compute.
  const bool centre_node = scene.centre_point
                           && !(options.production_for_single_sphere && single_sphere_centre( scene ));
  if( !centre_node && scene.source_layers.empty() )
  {
    answer->m_cpu_seconds = cpu_now() - cpu_start;
    return answer;
  }

  // Build the material list first, for the grid's K edges.
  vector<shared_ptr<const MatModel>> mats;
  for( const Layer &l : scene.layers )
  {
    const shared_ptr<MatModel> m = make_material( l );
    if( m )
      mats.push_back( m );
  }
  const vector<double> grid = energy_grid( partner_energies, mats );

  Model model;
  build_model( scene, detector, grid, data_directory, options, options.multithread, model );
  const SceneModel &sc = model.sc;

  // Points: the centre, then every source layer's field nodes, depth-column points and wall samples.
  struct NodeRef
  {
    V3 p;
    int field;          //-1: the centre point
    size_t node;
    bool fan_den;
    double ray_depth;
    bool column = false;   //`node` is a depth-column point
    bool sample = false;   //a node-fit sample: no value of its own
  };
  vector<NodeRef> nodes;
  vector<pair<size_t,Correction::Field>> fields;
  vector<vector<size_t>> field_columns;   //per field: index into `nodes` of each column point
  vector<FieldFit> fits;
  const double ray_depth = scene.volume_ray_depth/PhysicalUnits::cm;
  // The node fit's D(p) goes where the nodes' central rays do: the crystal centre with the response
  //  legs, the face centre with the flat-disk ones - the line path's depth target either way.  Its q
  //  is the line path's too (#CascadeDepthT): d^2 to the crystal centre, or the inverse flat-disk
  //  factor of the crystal face (the modeled crystal standing in for the detector's own disk).
  const V3 depth_target = sc.det_face + ray_depth*sc.det_axis;
  const auto leg_divisor = [&]( const V3 &p ) -> double {
    const double d2 = (depth_target - p).squaredNorm();
    if( ray_depth > 0.0 )
      return d2;
    const double d = sqrt( d2 ) + sc.crystal_setback, a = sc.crystal_r;
    const double frac = 0.5*(1.0 - d/sqrt( d*d + a*a ));
    return (frac > 0.0) ? (1.0/frac) : d2;
  };

  if( centre_node )
    nodes.push_back( NodeRef{ V3( 0.0, 0.0, 0.0 ), -1, 0, scene.production_fan_transmission,
                              scene.point_ray_depth/PhysicalUnits::cm } );

  for( const size_t layer : scene.source_layers )
  {
    if( layer >= scene.layers.size() )
      throw runtime_error( "CascadeScatterModel: invalid source layer" );
    Correction::Field f;
    const std::array<double,3> outer = fit_outer_dims( scene, layer );
    const std::array<double,3> core = (layer > 0) ? fit_outer_dims( scene, layer - 1 )
                                                  : std::array<double,3>{ { 0.0, 0.0, 0.0 } };
    init_field_frame( f, scene.geometry, sc.det_face, outer, core );
    f.ratios.assign( static_cast<size_t>( f.n[0]*f.n[1]*f.n[2] ), vector<double>() );
    const int field_index = static_cast<int>( fields.size() );
    vector<size_t> refs, col_refs;
    for( int i0 = 0; i0 < f.n[0]; ++i0 )
      for( int i1 = 0; i1 < f.n[1]; ++i1 )
        for( int i2 = 0; i2 < f.n[2]; ++i2 )
        {
          double u[3];
          field_node_u( f, i0, i1, i2, u );
          refs.push_back( nodes.size() );
          nodes.push_back( NodeRef{ field_point( f, u ), field_index,
                                    static_cast<size_t>( (i0*f.n[1] + i1)*f.n[2] + i2 ), false, ray_depth } );
        }
    // The line path's depth column, read by point index like the nodes.
    if( f.col_length > 0.0 )
    {
      f.column_ratios.assign( static_cast<size_t>( kFieldColumnPoints ), vector<double>() );
      for( int k = 0; k < kFieldColumnPoints; ++k )
      {
        col_refs.push_back( nodes.size() );
        nodes.push_back( NodeRef{ field_column_point( f, k, kFieldColumnPoints ), field_index,
                                  static_cast<size_t>( k ), false, ray_depth, true } );
      }
    }

    // The samples of the node fit (see NODE FIT below), over every cell of the field's grid.
    const int nj = std::max( 0, options.fit_samples );
    if( nj > 0 )
    {
      const vector<std::array<int,3>> sides = wall_sides( f );
      const DepthAxis depth = depth_axis( f );
      const Shape outer_shape = field_shape( scene.geometry, outer );
      const Shape core_shape = field_shape( scene.geometry, core );
      const Shape *core_ptr = ((layer > 0) && (core[0] > 0.0)) ? &core_shape : nullptr;

      FieldFit fit;
      fit.field = static_cast<size_t>( field_index );
      fit.mat = (layer < sc.region_mat.size()) ? sc.region_mat[layer] : -1;
      fit.node = refs;
      for( const size_t r : refs )
      {
        fit.node_D.push_back( own_path( outer_shape, core_ptr, nodes[r].p, depth_target ) );
        fit.node_q.push_back( leg_divisor( nodes[r].p ) );
      }

      // The cell axes, and the cells along each: between neighbouring nodes, round a periodic axis.
      vector<int> axes;
      int ncells[3] = { 1, 1, 1 };
      for( int a = 0; a < 3; ++a )
      {
        const bool periodic = (a == 1) && f.periodic1;
        if( f.n[a] < 2 )
          continue;
        axes.push_back( a );
        ncells[a] = periodic ? f.n[a] : (f.n[a] - 1);
        for( int i0 = 0; i0 < f.n[0]; ++i0 )
          for( int i1 = 0; i1 < f.n[1]; ++i1 )
            for( int i2 = 0; i2 < f.n[2]; ++i2 )
            {
              int ci[3] = { i0, i1, i2 };
              if( !periodic && (ci[a] + 1 >= f.n[a]) )
                continue;
              if( periodic && (f.n[a] == 2) && (ci[a] == 1) )
                continue;   //(one edge between two nodes)
              const int from = (i0*f.n[1] + i1)*f.n[2] + i2;
              ci[a] = (ci[a] + 1) % f.n[a];
              fit.edges.push_back( { from, (ci[0]*f.n[1] + ci[1])*f.n[2] + ci[2] } );
            }
      }
      const int naxes = static_cast<int>( axes.size() );

      for( int c0 = 0; c0 < ncells[0]; ++c0 )
        for( int c1 = 0; c1 < ncells[1]; ++c1 )
          for( int c2 = 0; c2 < ncells[2]; ++c2 )
          {
            const int cell[3] = { c0, c1, c2 };
            // Per cell axis: its two node indices, and the points along it.  Along the depth axis
            //  t = x^3 from the end nearer the detector, along a wall axis from the wall (the cell
            //  at it): there a dense source's skin is.  Elsewhere two Gauss-Legendre points.
            int lo[3] = { 0, 0, 0 }, hi[3] = { 0, 0, 0 };
            int cluster_from[3] = { -1, -1, -1 };   //0: from lo, 1: from hi, -1: not clustered
            int nclustered = 0;
            for( const int a : axes )
            {
              lo[a] = cell[a];
              hi[a] = (cell[a] + 1) % f.n[a];
              if( a == depth.axis )
                cluster_from[a] = (depth.row[static_cast<size_t>( lo[a] )] <= depth.row[static_cast<size_t>( hi[a] )]) ? 0 : 1;
              for( const std::array<int,3> &sd : sides )
                if( (sd[0] == a) && (a != depth.axis) && ((sd[1] == lo[a]) || (sd[1] == hi[a])) )
                  cluster_from[a] = (sd[1] == lo[a]) ? 0 : 1;
              nclustered += (cluster_from[a] >= 0) ? 1 : 0;
            }
            const int na = (nclustered > 0) ? std::max( 2, (nj + nclustered - 1)/nclustered ) : 2;
            vector<double> ts[3], ws[3];
            double u_lo[3] = { 0.0, 0.0, 0.0 }, u_hi[3] = { 0.0, 0.0, 0.0 };
            for( const int a : axes )
            {
              int ilo[3] = { 0, 0, 0 }, ihi[3] = { 0, 0, 0 };
              ilo[a] = lo[a];
              ihi[a] = hi[a];
              double ul[3], uh[3];
              field_node_u( f, ilo[0], ilo[1], ilo[2], ul );
              field_node_u( f, ihi[0], ihi[1], ihi[2], uh );
              u_lo[a] = ul[a];
              u_hi[a] = (hi[a] < lo[a]) ? (ul[a] + 1.0/f.n[a]) : uh[a];   //unwrapped round the seam
              if( cluster_from[a] < 0 )
              {
                const double g = 0.5/sqrt( 3.0 );
                ts[a] = { 0.5 - g, 0.5 + g };
                ws[a] = { 0.5, 0.5 };
                continue;
              }
              for( int j = 0; j < na; ++j )
              {
                const double x = (j + 0.5)/na, from_end = x*x*x;
                ts[a].push_back( (cluster_from[a] == 0) ? from_end : (1.0 - from_end) );
                ws[a].push_back( 3.0*x*x/na );
              }
            }

            int total = 1;
            for( const int a : axes )
              total *= static_cast<int>( ts[a].size() );
            for( int sidx = 0; sidx < total; ++sidx )
            {
              double u[3] = { 0.0, 0.0, 0.0 }, t[3] = { 0.0, 0.0, 0.0 }, wq = 1.0;
              for( int k = 0, rest = sidx; k < naxes; ++k )
              {
                const int a = axes[k];
                const int m = static_cast<int>( ts[a].size() ), j = rest % m;
                rest /= m;
                t[a] = ts[a][j];
                wq *= ws[a][j];
                u[a] = u_lo[a] + t[a]*(u_hi[a] - u_lo[a]);
              }
              const V3 p = field_point( f, u );
              if( core_ptr && core_ptr->inside( p ) )
                continue;
              FieldFit::Sample smp;
              smp.point = nodes.size();
              smp.weight = wq*field_volume_element( f, u );
              smp.D = own_path( outer_shape, core_ptr, p, depth_target );
              smp.q = leg_divisor( p );
              smp.ncorner = 1 << naxes;
              for( int c = 0; c < smp.ncorner; ++c )
              {
                int ci[3] = { 0, 0, 0 };
                double phi = 1.0;
                for( int k = 0; k < naxes; ++k )
                {
                  const int a = axes[k];
                  const bool at_hi = ((c >> k) & 1);
                  ci[a] = at_hi ? hi[a] : lo[a];
                  phi *= at_hi ? t[a] : (1.0 - t[a]);
                }
                smp.corner[c] = (ci[0]*f.n[1] + ci[1])*f.n[2] + ci[2];
                smp.phi[c] = phi;
              }
              fit.samples.push_back( smp );
              nodes.push_back( NodeRef{ p, field_index, 0, false, ray_depth, false, true } );
            }//for( samples )
          }//for( cells )
      fits.push_back( std::move( fit ) );
    }//if( nj > 0 )

    field_columns.push_back( std::move( col_refs ) );
    fields.emplace_back( layer, std::move( f ) );
  }//for( source layers )

  // Nodes on one symmetry orbit (a sphere's r = 0 row, a side-on cylinder's +-z pairs, coincident
  //  rho = 0 nodes) have the same R: compute one canonical representative of each.
  vector<size_t> unique_of( nodes.size() );
  vector<V3> uniques;
  vector<size_t> unique_node;   //a node using it, for its flags
  for( size_t i = 0; i < nodes.size(); ++i )
  {
    const V3 c = canonical_point( model.sym, nodes[i].p );
    unique_of[i] = uniques.size();
    for( size_t k = 0; k < uniques.size(); ++k )
    {
      const NodeRef &a = nodes[unique_node[k]], &b = nodes[i];
      if( ((uniques[k] - c).norm() < 1.0E-9*model.scale_cm) && (a.fan_den == b.fan_den) && (a.ray_depth == b.ray_depth) )
      {
        unique_of[i] = k;
        break;
      }
    }
    if( unique_of[i] == uniques.size() )
    {
      uniques.push_back( c );
      unique_node.push_back( i );
    }
  }

  vector<vector<double>> r_grid( uniques.size(), vector<double>( grid.size(), 1.0 ) );
  vector<vector<double>> s_grid( uniques.size(), vector<double>( grid.size(), 0.0 ) );   //production's total
  //  and its central ray: transmission, g/cm2 and AN-weighted g/cm2 (for the fit's depth shape)
  vector<vector<std::array<double,3>>> cr_grid( uniques.size(), vector<std::array<double,3>>( grid.size() ) );

  // A node fit's view of the line path at one grid energy, from the points with values of their own:
  //  rho, and production's depth shape F, on the column (each 1 without one), and G = S q/F(D) at the
  //  nodes.  The line path's F is S(D)/S(0) at the facing surface point with its source path set to D
  //  - the rest of its walk held, so the shape is the source's own attenuation alone, whichever way
  //  the column points - each S floored at 1e-12 (cascade_depth_shape_imp).  Production's total
  //  there is pbare (t + a): the central ray's transmission t, times e^-mu D, and the scatter table's
  //  a at the ray's g/cm2 plus rho D.  rho is R on the physical column, as the line path reads it.
  const auto fit_profiles = [&]( const FieldFit &fit, const size_t ie, ColumnProfile &rho,
                                 ColumnProfile &shape, vector<double> &G, vector<double> &rho_node ){
    const vector<size_t> &col = field_columns[fit.field];
    const Correction::Field &f = fields[fit.field].second;
    rho = shape = ColumnProfile();
    if( col.size() >= 2 )
    {
      const size_t u0 = unique_of[col[0]];
      const double s0 = s_grid[u0][ie];
      const EnergyTab &et = model.tabs[ie];
      const MatModel *mm = (fit.mat >= 0) ? sc.mats[fit.mat].get() : nullptr;
      const std::array<double,3> &cr = cr_grid[u0][ie];
      const auto table = [&]( const double ad, const double an_ad ) -> double {
        return (model.use_production_table && model.production_table.valid() && (ad > 0.0))
               ? model.production_table.evaluate( et.energy, an_ad/ad, ad ) : 0.0;
      };
      const double den0 = cr[0] + table( cr[1], cr[2] );
      const double floor = 1.0E-12;
      for( size_t k = 0; k < col.size(); ++k )
      {
        const double x = static_cast<double>( k )/(col.size() - 1), D = f.col_length*x*x;
        rho.D.push_back( D );
        rho.ln_r.push_back( log( std::max( 1.0E-30, r_grid[unique_of[col[k]]][ie] ) ) );
        if( mm && (s0 > floor) && (den0 > 0.0) )
        {
          const double ad = cr[1] + mm->rho*D, an_ad = cr[2] + mm->an*mm->rho*D;
          const double s_k = s0*(cr[0]*exp( -et.mu_scene[fit.mat]*D ) + table( ad, an_ad ))/den0;
          shape.D.push_back( D );
          shape.ln_r.push_back( log( std::max( s_k, floor )/s0 ) );
        }
      }
    }
    const size_t n = fit.node.size();
    G.assign( n, 0.0 );
    rho_node.assign( n, 1.0 );
    for( size_t d = 0; d < n; ++d )
    {
      const double S = s_grid[unique_of[fit.node[d]]][ie];
      rho_node[d] = rho.at( fit.node_D[d] );
      G[d] = (S > 0.0) ? (S*fit.node_q[d]/shape.at( fit.node_D[d] )) : 0.0;
    }
  };//fit_profiles
  if( !sc.mats.empty() && !grid.empty() )
  {
    // Direction sets per symmetry class (built here, read-only in the workers).
    map<int,DirSet> dir_cache;
    vector<const DirSet *> node_dirs( uniques.size() );
    for( size_t k = 0; k < uniques.size(); ++k )
      node_dirs[k] = &dirs_for_point( model.sym, uniques[k], sc.det_axis, model.scale_cm, options, dir_cache );

    const auto work = [&]( const size_t k, const size_t ie ){
      const NodeRef &n = nodes[unique_node[k]];
      // (The scatter terms only where the ratio depends on them: in a dense source it is often 1 or 20.)
      const PointOut o = evaluate_point( sc, model.tabs[ie], uniques[k], *node_dirs[k], options, n.ray_depth,
                                         [&]( const PointOut &u ){ return scatter_matters( model, ie, u, n.fan_den ); } );
      r_grid[k][ie] = ratio_of( model, ie, o, n.fan_den, &s_grid[k][ie] );
      cr_grid[k][ie] = { o.t_cr, o.ad_cr, o.an_ad_cr };
    };

    const auto run = [&]( const vector<pair<size_t,size_t>> &todo ){
      if( options.multithread )
      {
        SpecUtilsAsync::ThreadPool pool;
        for( const pair<size_t,size_t> &t : todo )
          pool.post( [&work,t](){ work( t.first, t.second ); } );
        pool.join();
      }else
      {
        for( const pair<size_t,size_t> &t : todo )
          work( t.first, t.second );
      }
    };

    // First every point with a value of its own (the centre, the nodes, the columns); then, per grid
    //  energy, the node-fit samples whose partner total, as production's interpolant reads it before
    //  they are evaluated (v = F(D) sum phi G/q), is 1e-7 of the field's largest or more: below that
    //  (deep in a dense source) a sample adds nothing either fit could see, R being at most 20 - and
    //  it is where they are dearest to evaluate (it took a fifth off a 5 cm uranium cylinder 10 cm off
    //  the axis at 344 keV).  A sample whose v cannot be formed is evaluated.
    vector<char> own_value( uniques.size(), 0 );
    for( size_t i = 0; i < nodes.size(); ++i )
      if( !nodes[i].sample )
        own_value[unique_of[i]] = 1;
    vector<pair<size_t,size_t>> todo;
    for( size_t k = 0; k < uniques.size(); ++k )
      for( size_t ie = 0; own_value[k] && (ie < grid.size()); ++ie )
        todo.emplace_back( k, ie );
    run( todo );

    vector<char> needed( uniques.size()*grid.size(), 0 );
    ColumnProfile rho, shape;
    vector<double> G, rho_node;
    for( const FieldFit &fit : fits )
    {
      for( size_t ie = 0; ie < grid.size(); ++ie )
      {
        double s_max = 0.0;
        for( const size_t r : fit.node )
          s_max = std::max( s_max, s_grid[unique_of[r]][ie] );
        for( const size_t r : field_columns[fit.field] )
          s_max = std::max( s_max, s_grid[unique_of[r]][ie] );
        if( !(s_max > 0.0) )
          continue;
        fit_profiles( fit, ie, rho, shape, G, rho_node );
        for( const FieldFit::Sample &smp : fit.samples )
        {
          double sum = 0.0;
          for( int c = 0; c < smp.ncorner; ++c )
            sum += smp.phi[c]*G[smp.corner[c]];
          const double v = sum*shape.at( smp.D )/smp.q;
          if( !(v < 1.0E-7*s_max) )   //(NaN included)
            needed[unique_of[smp.point]*grid.size() + ie] = 1;
        }
      }
    }
    todo.clear();
    for( size_t k = 0; k < uniques.size(); ++k )
      for( size_t ie = 0; !own_value[k] && (ie < grid.size()); ++ie )
        if( needed[k*grid.size() + ie] )
          todo.emplace_back( k, ie );
    run( todo );
  }//if( anything to compute )

  // NODE FIT.  The line path interpolates R between its nodes, and R is not smooth where its grid
  //  is coarse: across a dense source's skin, a few mean free paths at the face toward the detector
  //  and at its lateral surface - where a partner can leave sideways through no material while the
  //  central ray still crosses the source, so R is up to 100x its value a few mean free paths in (a 3
  //  cm uranium cylinder at 344 keV: 144, capped to 20, against 0.7).  A node's point value spread
  //  over its cells reads the skin wrong, and deep in a dense source a node is dead (its partner
  //  total e^-13 of the face's) while its R is not: the line path interpolates G = S q/F(D), which
  //  takes the attenuation out, so a dead node weighs as much as a live one and its R reaches up into
  //  the live skin (a 5 cm uranium cylinder 0.5 cm from the detector read +97% on a 344 keV partner
  //  with point values).
  //  So the nodes' R are fitted to the model over the whole field, as the line path will carry it:
  //  at p, production's partner total as it interpolates it, v = F(D) sum_c phi_c G_c / q (G = S q/F
  //  at the nodes, phi the multilinear weights, F the depth shape of its virtual column -
  //  fit_profiles), times rho(D(p)) sum_c psi_c x_c - x = R/rho(D) at the nodes, rho the column's R
  //  profile (the line path's depth shape is measured with R on the column, so F_model/F_production
  //  = rho), psi_c = phi_c G_c / sum phi G.  The fit is the Galerkin projection of the model's
  //  partner total S R onto that, over samples of every grid cell:
  //    sum_c A_dc x_c = b_d,   A_dc = sum w psi_d psi_c v rho,   b_d = sum w psi_d S R.
  //  The psi sum to one, so the line path's whole held-R partner total is the model's, its own
  //  interpolation of production's total included (where R and that error go together - a water
  //  cylinder in 3 mm of lead at 122 keV, R from 1 at the face to 0.005 at the back - fitting
  //  against S instead read +19%; now +1%).  The weights keep a dense source's dead interior (where
  //  R is meaningless) out of the nodes at its live surface.  F must be the line path's: taken from
  //  the physical column's S q, right on the axis, it reads a source off the axis as thicker than it
  //  is (its column points are not on the line to the target).
  //  Nodes with almost no weight of their own (dead, or in a core) follow their neighbours: a
  //  smoothing 1e-3 of the mean diagonal on every grid edge, which moves no live node (on the
  //  uranium cylinder above 1e-4 to 1e-2 give the same answer).  R is held to [0.05, 20], a node
  //  beyond it fixed at the bound and the rest re-solved; a singular or non-finite system keeps the
  //  point values.
  //  The element path (production for a DRF with no detector response) reads R plainly
  //  interpolated (#Correction::layerRatios) against each element's exact total, so it gets its own
  //  fit from the same samples - psi = phi, v = S, rho = 1 - kept apart (Field::element_ratios):
  //  on a 5 cm uranium cylinder at 344 keV its point values read +65% at contact and +168% 10 cm
  //  off the axis, the fitted ones +0.5% and +0.2%.
  vector<vector<double>> adjusted( nodes.size() ), adjusted_element( nodes.size() );
  const auto value_at = [&]( const vector<vector<double>> &fitted, const size_t i ) -> const vector<double> & {
    return fitted[i].empty() ? r_grid[unique_of[i]] : fitted[i];
  };

  // One fit's solve: A x = b plus the smoothing on the grid edges, x held to [x_lo, x_hi] - a node
  //  that leaves its bounds is fixed at the bound crossed and the rest re-solved.  Rows are scaled
  //  to 1 (a dense source's span many decades).  `x` comes in as the point values; false (x as it
  //  came) when there is no weight anywhere, or the system is singular or not finite.
  const auto solve_fit = [&]( Eigen::MatrixXd &A, Eigen::VectorXd &b, const vector<std::array<int,2>> &edges,
                              vector<double> &x, const vector<double> &x_lo, const vector<double> &x_hi ) -> bool {
    const int n = static_cast<int>( x.size() );
    double mean = 0.0;
    for( int d = 0; d < n; ++d )
      mean += A( d, d );
    mean /= n;
    if( !(mean > 0.0) || !std::isfinite( mean ) )
      return false;   //no partner total anywhere: the point values
    const double smooth = 1.0E-3*mean, pin = 1.0E-9*mean;
    for( const std::array<int,2> &e : edges )
    {
      A( e[0], e[0] ) += smooth;
      A( e[1], e[1] ) += smooth;
      A( e[0], e[1] ) -= smooth;
      A( e[1], e[0] ) -= smooth;
    }
    for( int d = 0; d < n; ++d )
    {
      A( d, d ) += pin;   //(a node cut off from every sample keeps its point value)
      b[d] += pin*x[d];
    }

    const vector<double> x0 = x;
    vector<bool> fixed( static_cast<size_t>( n ), false );
    for( int pass = 0; pass <= n; ++pass )
    {
      vector<int> free_nodes;
      for( int d = 0; d < n; ++d )
        if( !fixed[d] )
          free_nodes.push_back( d );
      if( free_nodes.empty() )
        return true;
      const int m = static_cast<int>( free_nodes.size() );
      Eigen::MatrixXd Af( m, m );
      Eigen::VectorXd bf( m );
      for( int i = 0; i < m; ++i )
      {
        const int d = free_nodes[i];
        double rhs = b[d], scale = 0.0;
        for( int e = 0; e < n; ++e )
          if( fixed[e] )
            rhs -= A( d, e )*x[e];
        for( int k = 0; k < m; ++k )
        {
          Af( i, k ) = A( d, free_nodes[k] );
          scale = std::max( scale, std::fabs( Af( i, k ) ) );
        }
        if( !(scale > 0.0) )
          scale = 1.0;
        Af.row( i ) /= scale;
        bf[i] = rhs/scale;
      }
      const Eigen::FullPivLU<Eigen::MatrixXd> lu( Af );
      if( !lu.isInvertible() )
        break;
      const Eigen::VectorXd xf = lu.solve( bf );
      bool finite = true;
      for( int i = 0; i < m; ++i )
        finite = finite && std::isfinite( xf[i] );
      if( !finite )
        break;
      bool clamped = false;
      for( int i = 0; i < m; ++i )
      {
        const int d = free_nodes[i];
        x[d] = xf[i];
        if( (xf[i] < x_lo[d]) || (xf[i] > x_hi[d]) )
        {
          x[d] = (xf[i] < x_lo[d]) ? x_lo[d] : x_hi[d];
          fixed[d] = clamped = true;
        }
      }
      if( !clamped )
        return true;
    }//for( passes )
    x = x0;
    return false;
  };//solve_fit

  for( const FieldFit &fit : fits )
  {
    const int n = static_cast<int>( fit.node.size() );
    vector<vector<double>> out( static_cast<size_t>( n ) ), out_element( static_cast<size_t>( n ) );
    for( int d = 0; d < n; ++d )
      out[d] = out_element[d] = r_grid[unique_of[fit.node[d]]];

    for( size_t ie = 0; ie < grid.size(); ++ie )
    {
      ColumnProfile rho, shape;
      vector<double> G, rho_node;
      fit_profiles( fit, ie, rho, shape, G, rho_node );

      Eigen::MatrixXd A = Eigen::MatrixXd::Zero( n, n ), Ae = Eigen::MatrixXd::Zero( n, n );
      Eigen::VectorXd b = Eigen::VectorXd::Zero( n ), be = Eigen::VectorXd::Zero( n );
      for( const FieldFit::Sample &smp : fit.samples )
      {
        const size_t k = unique_of[smp.point];
        const double S = s_grid[k][ie], R = r_grid[k][ie];
        if( !(smp.weight > 0.0) || !(S > 0.0) )
          continue;

        // The element path's: plain multilinear R against the exact total.
        for( int c = 0; c < smp.ncorner; ++c )
        {
          be[smp.corner[c]] += smp.weight*smp.phi[c]*S*R;
          for( int c2 = 0; c2 < smp.ncorner; ++c2 )
            Ae( smp.corner[c], smp.corner[c2] ) += smp.weight*smp.phi[c]*smp.phi[c2]*S;
        }

        // The line path's.
        std::array<double,8> psi{};
        double sum = 0.0;
        for( int c = 0; c < smp.ncorner; ++c )
          sum += (psi[c] = smp.phi[c]*G[smp.corner[c]]);
        // Production's partner total as the line path carries it here, v = F(D) sum phi G / q.
        double v = sum*shape.at( smp.D )/smp.q;
        if( !(sum > 0.0) || !(v > 0.0) || !std::isfinite( v ) )
        {
          sum = 0.0;
          for( int c = 0; c < smp.ncorner; ++c )
            sum += (psi[c] = smp.phi[c]);
          v = S;
        }
        if( !(sum > 0.0) )
          continue;
        const double rho_j = rho.at( smp.D );
        for( int c = 0; c < smp.ncorner; ++c )
        {
          const double pc = psi[c]/sum;
          b[smp.corner[c]] += smp.weight*pc*S*R;
          for( int c2 = 0; c2 < smp.ncorner; ++c2 )
            A( smp.corner[c], smp.corner[c2] ) += smp.weight*pc*(psi[c2]/sum)*v*rho_j;
        }
      }//for( samples )

      vector<double> x( static_cast<size_t>( n ) ), x_lo( static_cast<size_t>( n ) ), x_hi( static_cast<size_t>( n ) );
      for( int d = 0; d < n; ++d )
      {
        x[d] = out[d][ie]/rho_node[d];
        x_lo[d] = 0.05/rho_node[d];
        x_hi[d] = 20.0/rho_node[d];
      }
      if( solve_fit( A, b, fit.edges, x, x_lo, x_hi ) )
        for( int d = 0; d < n; ++d )
          out[d][ie] = x[d]*rho_node[d];

      for( int d = 0; d < n; ++d )
      {
        x[d] = out_element[d][ie];
        x_lo[d] = 0.05;
        x_hi[d] = 20.0;
      }
      if( solve_fit( Ae, be, fit.edges, x, x_lo, x_hi ) )
        for( int d = 0; d < n; ++d )
          out_element[d][ie] = x[d];
    }//for( grid energies )
    for( int d = 0; d < n; ++d )
    {
      adjusted[fit.node[d]] = std::move( out[d] );
      adjusted_element[fit.node[d]] = std::move( out_element[d] );
    }
  }//for( field fits )

  for( size_t i = 0; i < nodes.size(); ++i )
  {
    if( nodes[i].sample )
      continue;
    const vector<double> r = to_partners( grid, value_at( adjusted, i ), partner_energies );
    if( nodes[i].field < 0 )
    {
      answer->m_centre_ratio = r;
    }else if( nodes[i].column )
    {
      fields[nodes[i].field].second.column_ratios[nodes[i].node] = r;
    }else
    {
      Correction::Field &f = fields[nodes[i].field].second;
      f.ratios[nodes[i].node] = r;
      if( !adjusted_element[i].empty() )
      {
        f.element_ratios.resize( f.ratios.size() );
        f.element_ratios[nodes[i].node] = to_partners( grid, adjusted_element[i], partner_energies );
      }
    }
  }
  for( pair<size_t,Correction::Field> &lf : fields )
    for( size_t k = 0; k < lf.second.element_ratios.size(); ++k )
      if( lf.second.element_ratios[k].empty() )
        lf.second.element_ratios[k] = lf.second.ratios[k];
  answer->m_fields = std::move( fields );
  answer->m_cpu_seconds = cpu_now() - cpu_start;
  return answer;
}//compute(...)


shared_ptr<const Correction> computeCached( const Scene &scene, const Detector &detector,
                                            const vector<double> &partner_energies,
                                            const string &data_directory, const Options &options )
{
  // An entry is in the cache from when its compute starts, so a second caller for the same scene (the
  //  Activity/Shielding tool's chart and a fit, on different threads) waits for that compute, rather
  //  than doing it again.  Except where SpecUtilsAsync::ThreadPool runs its jobs on Wt's io threads -
  //  the threads those callers are on: callers waiting there could leave the compute none to run its
  //  jobs on, so a caller then computes for itself, and only a finished answer is shared.
#if( defined(ThreadPool_USING_WT) )
  const bool wait_for_compute_in_flight = false;
#else
  const bool wait_for_compute_in_flight = true;
#endif
  struct Entry
  {
    string key;
    std::shared_future<shared_ptr<const Correction>> answer;
    size_t id;  //which compute made it
  };
  static std::mutex s_mutex;
  static list<Entry> s_lru;
  static size_t s_next_id = 0;
  const size_t max_entries = 16;

  ostringstream key;
  key.precision( 12 );
  key << static_cast<int>( scene.geometry ) << "|" << scene.distance << "|" << scene.source_offset[0]
      << "," << scene.source_offset[1] << "|" << scene.centre_point << scene.production_fan_transmission
      << scene.production_scatter_table << "|" << scene.production_frac_h << "|" << scene.point_ray_depth
      << "," << scene.volume_ray_depth << "|";
  for( const size_t l : scene.source_layers )
    key << l << ",";
  for( const Layer &l : scene.layers )
  {
    if( l.material )
    {
      key << "M" << l.material->name << ":" << l.material->density;
      for( const Material::ElementFractionPair &ef : l.material->elements )
        key << ":" << (ef.first ? ef.first->atomicNumber : 0) << "=" << ef.second;
      for( const Material::NuclideFractionPair &nf : l.material->nuclides )
        key << ":" << (nf.first ? nf.first->symbol : string()) << "=" << nf.second;
      key << ":" << l.thickness[0] << "," << l.thickness[1] << "," << l.thickness[2];
    }else
    {
      key << "G" << l.generic_an << "," << l.generic_ad;
    }
    key << ";";
  }
  key << "|" << detector.crystal_radius << "," << detector.crystal_length << "," << detector.crystal_setback;
  if( detector.intrinsic_total )
    for( const double e : { 15., 30., 60., 100., 200., 400., 700., 1000., 1500., 2500. } )
      key << "," << detector.intrinsic_total( e );
  key << "|";
  for( const double e : partner_energies )
    key << e << ",";
  key << "|" << options.polar_nodes << "," << options.azimuth_nodes << "," << options.cone_rays << "," << options.depth_points << ","
      << options.depth_step_mfp << "," << options.use_symmetry << "," << options.fit_samples << ","
      << options.production_for_single_sphere << "|" << data_directory;
  const string k = key.str();

  std::promise<shared_ptr<const Correction>> promise;
  std::shared_future<shared_ptr<const Correction>> cached;
  size_t id = 0;
  {
    std::lock_guard<std::mutex> lock( s_mutex );
    for( auto it = s_lru.begin(); it != s_lru.end(); ++it )
    {
      if( it->key == k )
      {
        s_lru.splice( s_lru.begin(), s_lru, it );
        cached = s_lru.front().answer;
        break;
      }
    }

    if( !cached.valid() )
    {
      id = s_next_id++;
      s_lru.push_front( Entry{ k, promise.get_future().share(), id } );
      if( s_lru.size() > max_entries )
        s_lru.pop_back();
    }
  }

  // Computed already, or being computed by another caller; a compute that failed fails for its
  //  waiters too.
  if( cached.valid() )
  {
    if( wait_for_compute_in_flight
        || (cached.wait_for( std::chrono::seconds(0) ) == std::future_status::ready) )
      return cached.get();
    return compute( scene, detector, partner_energies, data_directory, options );
  }

  try
  {
    const shared_ptr<const Correction> answer = compute( scene, detector, partner_energies, data_directory, options );
    promise.set_value( answer );
    return answer;
  }catch( ... )
  {
    promise.set_exception( std::current_exception() );

    // Not cached: a later call computes again.
    std::lock_guard<std::mutex> lock( s_mutex );
    for( auto it = s_lru.begin(); it != s_lru.end(); ++it )
    {
      if( it->id == id )
      {
        s_lru.erase( it );
        break;
      }
    }
    throw;
  }//try / catch
}//computeCached(...)


vector<PointTerms> pointTerms( const Scene &scene, const Detector &detector,
                               const vector<std::array<double,3>> &positions, const double energy_keV,
                               const string &data_directory, const Options &options, const bool with_scatter )
{
  vector<PointTerms> answer( positions.size() );
  Model model;
  build_model( scene, detector, vector<double>{ energy_keV }, data_directory, options, options.multithread, model );
  if( model.sc.mats.empty() )
  {
    for( PointTerms &t : answer )
      t.t_central = t.t_fan = 1.0;
    return answer;
  }

  map<int,DirSet> dir_cache;
  vector<const DirSet *> dirs( positions.size() );
  vector<V3> pts( positions.size() );
  for( size_t i = 0; i < positions.size(); ++i )
  {
    pts[i] = V3( positions[i][0], positions[i][1], positions[i][2] ) / PhysicalUnits::cm;
    dirs[i] = &dirs_for_point( model.sym, pts[i], model.sc.det_axis, model.scale_cm, options, dir_cache );
  }
  const DirSet no_dirs;

  const auto work = [&]( const size_t i ){
    const bool is_centre = (pts[i].norm() < 1.0E-12);
    const double depth = (is_centre ? scene.point_ray_depth : scene.volume_ray_depth) / PhysicalUnits::cm;
    const PointOut o = evaluate_point( model.sc, model.tabs[0], pts[i], with_scatter ? *dirs[i] : no_dirs,
                                       options, depth );
    PointTerms &t = answer[i];
    t.p_bare = o.pbare;
    t.t_central = o.t_cr;
    t.t_fan = o.t_fan;
    t.a_single = o.a_cs;
    t.a_fluor = o.a_fl;
    t.a_model = o.a_ms + o.a_fl;
    if( model.use_production_table && model.production_table.valid() && (o.ad_cr > 0.0) )
      t.a_production = model.production_table.evaluate( energy_keV, o.an_ad_cr/o.ad_cr, o.ad_cr );
  };

  if( options.multithread && (positions.size() > 1) )
  {
    SpecUtilsAsync::ThreadPool pool;
    for( size_t i = 0; i < positions.size(); ++i )
      pool.post( [&work,i](){ work( i ); } );
    pool.join();
  }else
  {
    for( size_t i = 0; i < positions.size(); ++i )
      work( i );
  }
  return answer;
}//pointTerms(...)
}//namespace CascadeScatterModel
