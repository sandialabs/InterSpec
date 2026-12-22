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

/** CascadeScatterModel - the held single-scatter correction of the cascade partners' total
 efficiency - against CeeLo full-physics Monte Carlo, and its symmetry reductions and field layout.

 The goldens (test_data/cascade_scatter/, see its README) are the partner's total efficiency as a
 ratio to a bare point, for points in spheres, shells, cylinders, boxes and layered stacks, and for
 distributed sources.  Each scene is rebuilt as a CascadeScatterModel::Scene on the MC's
 Detective-X response, the model's detector built from it exactly as production builds it for a
 CeeLo-backed DRF (#detector), and the prediction is
     point:   (T + A_production) x R                       ( = T_fan + A_model )
     volume:  the bare-weighted mean of T_fan + A_model over the source.
 The gates are on the RMS and the largest error of each group, set from the 2026-12-16 scoring with
 ~10% headroom; the production partner total is scored alongside and must stay worse where it is
 known to be (cylinders, boxes, layered stacks, volumes) - which is what the model is for.
 */

#include "InterSpec_config.h"

#include <map>
#include <cmath>
#include <ctime>
#include <array>
#include <memory>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>

#define BOOST_TEST_MODULE CascadeScatterModel_suite
#include <boost/test/included/unit_test.hpp>

#include "SpecUtils/StringAlgo.h"
#include "SpecUtils/Filesystem.h"

#include "io/DetectorResponse.h"
#include "geometry/Geometry.h"

#include "InterSpec/InterSpec.h"
#include "InterSpec/CeeLoUtils.h"
#include "InterSpec/MaterialDB.h"
#include "InterSpec/PhysicalUnits.h"
#include "InterSpec/CascadeScatterModel.h"
#include "InterSpec/DetectorPeakResponse.h"
#include "InterSpec/GammaInteractionCalc.h"

using namespace std;
using GammaInteractionCalc::GeometryType;
namespace CSM = CascadeScatterModel;

namespace
{
string g_data_dir, g_test_data_dir;
const double cm = PhysicalUnits::cm;


void set_data_dir()
{
  static bool s_have_set = false;
  if( s_have_set )
    return;
  s_have_set = true;

  const int argc = boost::unit_test::framework::master_test_suite().argc;
  char ** const argv = boost::unit_test::framework::master_test_suite().argv;
  for( int i = 1; i < argc; ++i )
  {
    const string arg = argv[i];
    if( SpecUtils::istarts_with( arg, "--datadir=" ) )
      g_data_dir = arg.substr( 10 );
    if( SpecUtils::istarts_with( arg, "--testfiledir=" ) )
      g_test_data_dir = arg.substr( 14 );
  }
  SpecUtils::ireplace_all( g_data_dir, "%20", " " );
  SpecUtils::ireplace_all( g_test_data_dir, "%20", " " );

  BOOST_REQUIRE_MESSAGE( !g_data_dir.empty() && !g_test_data_dir.empty(),
                         "Need --datadir=... and --testfiledir=... after the '--'" );
  BOOST_REQUIRE_NO_THROW( InterSpec::setStaticDataDirectory( g_data_dir ) );
}//set_data_dir()


string read_file( const string &path )
{
  ifstream f( path.c_str(), ios::binary );
  BOOST_REQUIRE_MESSAGE( f.is_open(), "Can't open " + path );
  stringstream ss;
  ss << f.rdbuf();
  return ss.str();
}


shared_ptr<const Material> mat( const string &name )
{
  const shared_ptr<const MaterialDB> db = MaterialDB::instance();
  const shared_ptr<const Material> m = db ? db->material( name ) : nullptr;
  BOOST_REQUIRE_MESSAGE( m, "No material " + name );
  return m;
}


/** A layer of (almost) nothing, for a hollow shell's cavity. */
shared_ptr<const Material> void_mat()
{
  static shared_ptr<Material> v;
  if( !v )
  {
    v = make_shared<Material>( *mat( "Air" ) );
    v->name = "void";
    v->density = 1.0E-15 * PhysicalUnits::g / PhysicalUnits::cm3;
  }
  return v;
}


double rho( const string &name )
{
  return mat( name )->density * PhysicalUnits::cm3 / PhysicalUnits::g;
}


double mu_cm( const string &name, const double energy )
{
  return GammaInteractionCalc::transmition_length_coefficient( mat( name ).get(), energy ) * cm;
}


CSM::Layer layer( const shared_ptr<const Material> &m, const double t0, const double t1 = 0.0,
                  const double t2 = 0.0 )
{
  CSM::Layer l;
  l.material = m;
  l.thickness = { t0*cm, t1*cm, t2*cm };
  return l;
}


double halton( int i, const int b )
{
  double f = 1.0, r = 0.0;
  while( i > 0 )
  {
    f /= b;
    r += f*(i % b);
    i /= b;
  }
  return r;
}


/** The model's detector exactly as production builds it for a CeeLo-backed DRF (the cascade-scatter
 setup in GammaInteractionCalc): the active crystal face's radius and setback, the response's crystal
 length, and as the intrinsic total the response's on-axis total at 1E6 cm over the active face's
 solid angle there.  The response must itself be the MC's detector: its total at 10 cm is checked
 against the bare-point MC totals the goldens were made with. */
const CSM::Detector &detector()
{
  static CSM::Detector s_det;
  if( s_det.intrinsic_total )
    return s_det;

  const string xml = read_file( SpecUtils::append_path( g_test_data_dir, "ceelo_drf/detective_x_response.xml" ) );
  const shared_ptr<const ceelo::DetectorResponse> resp = ceelo::DetectorResponse::from_xml_string( xml );
  BOOST_REQUIRE( resp && resp->tot_eff.characterized() );

  const double face_r = CeeLoUtils::activeFaceRadius( resp->descriptor );
  const double face_setback = CeeLoUtils::activeFaceSetback( resp->descriptor );
  s_det.crystal_radius = face_r*cm;
  s_det.crystal_setback = face_setback*cm;
  s_det.crystal_length = resp->geometry().detector_length()*cm;

  const double far_cm = 1.0E6;
  const Eigen::Vector3d far_pos = CeeLoUtils::sourcePositionFromFace( resp->descriptor, 0.0, 0.0, far_cm );
  const auto far_quad = make_shared<const ceelo::ApertureQuadrature>( resp->make_quadrature( far_pos ) );
  const double omega = DetectorPeakResponse::fractionalSolidAngle( 2.0*face_r*cm, (far_cm + face_setback)*cm );
  BOOST_REQUIRE( omega > 0.0 );
  s_det.intrinsic_total = [resp,far_pos,far_quad,omega]( const double e ) -> double {
    return resp->eps_total_at( e, far_pos, *far_quad ).value / omega;
  };

  // The MC's bare-point totals at 10 cm from the face: the response reproduces them to 0.4% from
  //  40 keV up (2026-12-16); below that the totals fall steeply through the entrance window.
  const string csv = read_file( SpecUtils::append_path( g_test_data_dir, "cascade_scatter/detective_x_bare_total_10cm.csv" ) );
  istringstream in( csv );
  string line;
  const Eigen::Vector3d pos10 = CeeLoUtils::sourcePositionFromFace( resp->descriptor, 0.0, 0.0, 10.0 );
  const ceelo::ApertureQuadrature quad10 = resp->make_quadrature( pos10 );
  size_t num_checked = 0;
  while( getline( in, line ) )
  {
    if( line.empty() || (line[0] == '#') )
      continue;
    vector<string> f;
    SpecUtils::split( f, line, "," );
    BOOST_REQUIRE_EQUAL( f.size(), 2 );
    const double energy = stod( f[0] ), mc_total = stod( f[1] );
    if( energy < 40.0 )
      continue;
    BOOST_CHECK_CLOSE_FRACTION( resp->eps_total_at( energy, pos10, quad10 ).value, mc_total, 0.01 );
    ++num_checked;
  }
  BOOST_CHECK( num_checked > 10 );

  return s_det;
}//detector()


struct McRow
{
  string mode, cas, mat;
  double energy = 0.0, distance = 0.0, ad_front = 0.0, ratio = 0.0, unc = 0.0;
};


vector<McRow> mc_rows()
{
  vector<McRow> rows;
  const string csv = read_file( SpecUtils::append_path( g_test_data_dir, "cascade_scatter/mc_partner_totals.csv" ) );
  istringstream in( csv );
  string line;
  while( getline( in, line ) )
  {
    if( line.empty() || (line[0] == '#') )
      continue;
    vector<string> f;
    SpecUtils::split( f, line, "," );
    BOOST_REQUIRE_EQUAL( f.size(), 8 );
    McRow r;
    r.mode = f[0];
    r.cas = f[1];
    r.mat = f[2];
    r.energy = stod( f[3] );
    r.distance = stod( f[4] );
    r.ad_front = stod( f[5] );
    r.ratio = stod( f[6] );
    r.unc = stod( f[7] );
    rows.push_back( r );
  }
  BOOST_REQUIRE_EQUAL( rows.size(), 248 );
  return rows;
}//mc_rows()


/** Distance, and production's scatter-table inputs (the stack's AD-weighted hydrogen fraction). */
void finish_scene( CSM::Scene &s, const double dist_cm )
{
  s.distance = dist_cm*cm;
  s.production_scatter_table = true;
  double ad = 0.0, adh = 0.0;
  for( const CSM::Layer &l : s.layers )
  {
    if( !l.material || (l.material->name == "void") )
      continue;
    double h = 0.0, fs = 0.0;
    for( const Material::ElementFractionPair &ef : l.material->elements )
    {
      fs += ef.second;
      if( ef.first->atomicNumber == 1 )
        h += ef.second;
    }
    const double a = (l.material->density * PhysicalUnits::cm3 / PhysicalUnits::g) * l.thickness[0]/cm;
    ad += a;
    adh += a*h/fs;
  }
  s.production_frac_h = (ad > 0.0) ? (adh/ad) : 0.0;
}//finish_scene(...)


/** A point at the geometry centre (modes point, shell, geom, layers). */
CSM::Scene point_scene( const McRow &r )
{
  CSM::Scene s;
  s.geometry = GeometryType::Spherical;
  if( r.mode == "point" )
  {
    s.layers.push_back( layer( mat( r.mat ), r.ad_front/rho( r.mat ) ) );
  }else if( r.mode == "shell" )
  {
    const double rin = stod( r.cas.substr( 3 ) );
    if( rin > 0.0 )
      s.layers.push_back( layer( void_mat(), rin ) );
    s.layers.push_back( layer( mat( r.mat ), r.ad_front/rho( r.mat ) ) );
  }else if( r.mode == "layers" )
  {
    struct L { string m1; double t1; string m2; double t2; };
    const map<string,L> ls = { { "Pb_then_water", { "Pb", 0.3, "water", 6.0 } },
                               { "water_then_Pb", { "water", 6.0, "Pb", 0.3 } },
                               { "Fe_then_Pb", { "Fe", 1.0, "Pb", 0.4 } },
                               { "Pb_then_Fe", { "Pb", 0.4, "Fe", 1.0 } } };
    const L &l = ls.at( r.cas );
    s.layers.push_back( layer( mat( l.m1 ), l.t1 ) );
    s.layers.push_back( layer( mat( l.m2 ), l.t2 ) );
  }else if( r.mode == "geom" )
  {
    struct G { GeometryType g; double t1, t2, t3; };
    const map<string,G> gs = { { "cyl_endon_thickwall", { GeometryType::CylinderEndOn, 4.0, 0.5, 0 } },
                               { "cyl_endon_thickend",  { GeometryType::CylinderEndOn, 0.5, 4.0, 0 } },
                               { "cyl_sideon_thickwall",{ GeometryType::CylinderSideOn, 0.5, 4.0, 0 } },
                               { "cyl_endon_equal",     { GeometryType::CylinderEndOn, 2.0, 2.0, 0 } },
                               { "box_thinfront",       { GeometryType::Rectangular, 4.0, 4.0, 0.5 } },
                               { "box_equal",           { GeometryType::Rectangular, 2.0, 2.0, 2.0 } } };
    G g = gs.at( r.cas );
    if( (r.cas == "cyl_endon_thickwall") && (r.mat == "Pb") )
      g = G{ GeometryType::CylinderEndOn, 2.0, 0.3, 0 };
    const double cavity = 0.01;
    s.geometry = g.g;
    s.layers.push_back( layer( mat( r.mat ), g.t1 + cavity, g.t2 + cavity, g.t3 + cavity ) );
  }else
  {
    BOOST_FAIL( "Unexpected mode " + r.mode );
  }
  s.centre_point = true;
  finish_scene( s, r.distance );
  return s;
}//point_scene(...)


/** A distributed source (modes volume, volfep), and the points (fit frame, PhysicalUnits) and weights
 its average is taken over: a defensive mixture of the source's own depth density with an exponential
 at the row energy's mean free path, since a dense source's uncollided partners come from a skin a
 few mean free paths deep that uniform points barely sample. */
struct VolumeCase
{
  CSM::Scene scene;
  vector<array<double,3>> points;
  vector<double> weights;
};


VolumeCase volume_case( const McRow &r, const int num_points )
{
  struct V { GeometryType g; string mat; double r, h, d, lambda; string shield; double shield_t; };
  const map<string,V> vs = {
    { "sph_r10|water",            { GeometryType::Spherical, "water", 10.0, 0, 10.0, 0, "", 0 } },
    { "cyl_end_r10_h10|water",    { GeometryType::CylinderEndOn, "water", 10.0, 5.0, 10.0, 0, "", 0 } },
    { "cyl_end_r3_h6|water",      { GeometryType::CylinderEndOn, "water", 3.0, 3.0, 5.0, 0, "", 0 } },
    { "cyl_end_front_exp|water",  { GeometryType::CylinderEndOn, "water", 10.0, 10.0, 10.0, 0.3, "", 0 } },
    { "cyl_end_thin|water",       { GeometryType::CylinderEndOn, "water", 10.0, 0.15, 10.0, 0, "", 0 } },
    { "cyl_end_r10_h10|soil",     { GeometryType::CylinderEndOn, "soil", 10.0, 5.0, 10.0, 0, "", 0 } },
    { "sph_r3|Fe",                { GeometryType::Spherical, "Fe", 3.0, 0, 10.0, 0, "", 0 } },
    { "cyl_side_r2_h5|Fe",        { GeometryType::CylinderSideOn, "Fe", 2.0, 5.0, 10.0, 0, "", 0 } },
    { "sph_r1p5|U",               { GeometryType::Spherical, "U", 1.5, 0, 10.0, 0, "", 0 } },
    { "cyl_end_r5_h5_Fe1|water+Fe",  { GeometryType::CylinderEndOn, "water", 5.0, 2.5, 11.0, 0, "Fe", 1.0 } },
    { "cyl_end_r5_h5_Pb03|water+Pb", { GeometryType::CylinderEndOn, "water", 5.0, 2.5, 10.3, 0, "Pb", 0.3 } },
    { "sph_r1p5_Fe03|U+Fe",          { GeometryType::Spherical, "U", 1.5, 0, 10.3, 0, "Fe", 0.3 } },
    { "sph_r1p5_Pb03|U+Pb",          { GeometryType::Spherical, "U", 1.5, 0, 10.3, 0, "Pb", 0.3 } },
    { "fepw1332_cyl_r10_h10|water", { GeometryType::CylinderEndOn, "water", 10.0, 5.0, 10.0, -1332.0, "", 0 } },
    { "fepw662_cyl_r10_h10|soil",   { GeometryType::CylinderEndOn, "soil", 10.0, 5.0, 10.0, -662.0, "", 0 } },
    { "fepw1332_cyl_r3_h6|Fe",      { GeometryType::CylinderEndOn, "Fe", 3.0, 3.0, 10.0, -1332.0, "", 0 } },
    { "fepw344_cyl_r3_h6|Fe",       { GeometryType::CylinderEndOn, "Fe", 3.0, 3.0, 10.0, -344.0, "", 0 } },
    { "fepw1001_cyl_r1p5_h3|U",     { GeometryType::CylinderEndOn, "U", 1.5, 1.5, 10.0, -1001.0, "", 0 } } };
  const V &v = vs.at( r.cas + "|" + r.mat );
  // A negative `lambda` weights by a line's uncollided transmission (its full-energy efficiency).
  const double lambda = (v.lambda < 0.0) ? 1.0/mu_cm( v.mat, -v.lambda ) : v.lambda;

  VolumeCase c;
  CSM::Scene &s = c.scene;
  s.geometry = v.g;
  s.centre_point = false;
  s.layers.push_back( layer( mat( v.mat ), v.r, v.h, 0.0 ) );
  if( !v.shield.empty() )
    s.layers.push_back( layer( mat( v.shield ), v.shield_t, v.shield_t, 0.0 ) );
  s.source_layers = { 0 };
  const double extent = ((v.g == GeometryType::CylinderEndOn) ? v.h : v.r) + v.shield_t;
  finish_scene( s, v.d + extent - v.shield_t );   //v.d is the face to the SOURCE's front

  const bool side = (v.g == GeometryType::CylinderSideOn);
  const double hz = (v.g == GeometryType::CylinderEndOn) ? v.h : v.r;   //half-extent toward the detector
  const double H = 2.0*hz;
  const auto exp_pdf = [H]( const double lam, const double depth ){
    return exp( -depth/lam ) / (lam*(1.0 - exp( -H/lam )));
  };
  const auto target_pdf = [&]( const double depth ){ return (lambda > 0.0) ? exp_pdf( lambda, depth ) : 1.0/H; };
  const double lam_s = std::max( 1.0E-4, 1.0/mu_cm( v.mat, r.energy ) );
  const bool mix = (lam_s < 0.5*H) && ((lambda <= 0.0) || (lam_s < lambda));
  for( int i = 1; static_cast<int>( c.points.size() ) < num_points; ++i )
  {
    const double xs = (2*halton(i,2) - 1)*(side ? v.h : v.r);   //side-on: along the cylinder axis
    const double ys = (2*halton(i,3) - 1)*v.r;
    const double h5 = halton(i,5);
    double depth;
    if( mix && (i % 2) )
      depth = -lam_s*log( 1.0 - h5*(1.0 - exp( -H/lam_s )) );
    else if( lambda > 0.0 )
      depth = -lambda*log( 1.0 - h5*(1.0 - exp( -H/lambda )) );
    else
      depth = h5*H;
    const double zs = hz - depth;
    // Fit frame: the detector along +z (+x side-on, whose axis is z).
    const array<double,3> p = side ? array<double,3>{ { zs, ys, xs } } : array<double,3>{ { xs, ys, zs } };
    const bool inside = (v.g == GeometryType::Spherical)
                        ? ((p[0]*p[0] + p[1]*p[1] + p[2]*p[2]) <= v.r*v.r)
                        : ((std::fabs( p[2] ) <= (side ? v.h : v.h)) && ((p[0]*p[0] + p[1]*p[1]) <= v.r*v.r));
    if( !inside )
      continue;
    c.points.push_back( { { p[0]*cm, p[1]*cm, p[2]*cm } } );
    const double tp = target_pdf( depth );
    c.weights.push_back( mix ? (tp / (0.5*tp + 0.5*exp_pdf( lam_s, depth ))) : 1.0 );
  }
  return c;
}//volume_case(...)


double rms( const vector<double> &v )
{
  double s = 0.0;
  for( const double x : v )
    s += x*x;
  return v.empty() ? 0.0 : sqrt( s/v.size() );
}


double max_abs( const vector<double> &v )
{
  double m = 0.0;
  for( const double x : v )
    m = std::max( m, std::fabs( x ) );
  return m;
}


struct GroupScore
{
  vector<double> model, production;
};


/** Checks one group: the model's RMS and largest error under the gates, and (`model_wins`) its RMS
 below production's. */
void check_group( const string &name, const GroupScore &g, const double rms_gate, const double max_gate,
                  const bool model_wins )
{
  BOOST_REQUIRE( !g.model.empty() );
  const double m_rms = rms( g.model ), m_max = max_abs( g.model );
  const double p_rms = rms( g.production ), p_max = max_abs( g.production );
  BOOST_TEST_MESSAGE( name << " (" << g.model.size() << " rows): model RMS " << 100*m_rms << "% (max "
                      << 100*m_max << "%); production RMS " << 100*p_rms << "% (max " << 100*p_max << "%)" );
  BOOST_CHECK_MESSAGE( m_rms <= rms_gate, name << ": model RMS " << 100*m_rms << "% over the " << 100*rms_gate << "% gate" );
  BOOST_CHECK_MESSAGE( m_max <= max_gate, name << ": model max " << 100*m_max << "% over the " << 100*max_gate << "% gate" );
  if( model_wins )
    BOOST_CHECK_MESSAGE( m_rms < p_rms, name << ": model RMS " << 100*m_rms << "% not below production's " << 100*p_rms << "%" );
}//check_group(...)


double cpu_seconds()
{
  return static_cast<double>( std::clock() ) / CLOCKS_PER_SEC;
}

}//namespace


/** Points at the geometry centre: spheres, hollow shells, cylinders and boxes, layered stacks. */
BOOST_AUTO_TEST_CASE( PointPartnerTotalsVsMonteCarlo )
{
  set_data_dir();
  const CSM::Detector &det = detector();

  map<string,GroupScore> groups;
  for( const McRow &r : mc_rows() )
  {
    if( (r.mode == "volume") || (r.mode == "volfep") || (r.ratio < 0.05) )
      continue;

    const CSM::Scene scene = point_scene( r );
    const shared_ptr<const CSM::Correction> corr = CSM::compute( scene, det, { r.energy }, g_data_dir );
    BOOST_REQUIRE( corr && corr->hasCentre() );
    const vector<array<double,3>> origin( 1, array<double,3>{ { 0.0, 0.0, 0.0 } } );
    const CSM::PointTerms t = CSM::pointTerms( scene, det, origin, r.energy, g_data_dir ).front();
    const double production = t.t_central + t.a_production;
    const double model = production * corr->centreRatios().front();

    // The held ratio IS the model over production's own total, at the point it was computed for -
    //  except in a solid single-material sphere, which keeps production's total
    //  (Options::production_for_single_sphere).
    if( (r.mode == "point") || ((r.mode == "shell") && (r.cas == "rin0.0")) )
      BOOST_CHECK_CLOSE_FRACTION( model, production, 1.0E-12 );
    else
      BOOST_CHECK_CLOSE_FRACTION( model, t.t_fan + t.a_model, 1.0E-9 );

    groups[r.mode].model.push_back( model/r.ratio - 1.0 );
    groups[r.mode].production.push_back( production/r.ratio - 1.0 );

    // The model's own answer where production_for_single_sphere sets it aside, so its accuracy in
    //  a single sphere stays gated (it gives R for a sphere inside a stack, for a hollow sphere, and
    //  a slightly different single sphere is only one material layer away).
    if( (r.mode == "point") || (r.mode == "shell") )
    {
      CSM::Options model_itself;
      model_itself.production_for_single_sphere = false;
      const shared_ptr<const CSM::Correction> own = CSM::compute( scene, det, { r.energy }, g_data_dir, model_itself );
      BOOST_REQUIRE( own && own->hasCentre() );
      const double own_model = production * own->centreRatios().front();
      BOOST_CHECK_CLOSE_FRACTION( own_model, t.t_fan + t.a_model, 1.0E-9 );
      groups[r.mode + " (model)"].model.push_back( own_model/r.ratio - 1.0 );
      groups[r.mode + " (model)"].production.push_back( production/r.ratio - 1.0 );
    }//if( a point or shell row )
  }//for( MC rows )

  // 2026-12-16, with the near-field gain and the stack mix, model vs production
  //  RMS (mean): point 6.2 vs 5.0% (-4.5 vs -3.3%), shell 5.2 vs 4.9% (-4.3 vs +0.6%), geom 6.4 vs 17.6%
  //  (-5.2 vs -11.0%), layers 3.9 vs 29.1% (-1.7 vs +13.6%).  The model reads low on Al, Fe and Cu (-5
  //  to -6%): its multiple scatter is normalised to exact GADRAS, which is low against the MC in thick
  //  shields (~15% on the scatter at 25-60 g/cm2).  Production reads above exact GADRAS - its table
  //  interpolates linearly between AD nodes, and in AN for water, Cu and W - which offsets that where
  //  the table's own geometry applies (a point in a solid sphere or shell), so production scores
  //  better on those two groups.
  //  Before 2026-12-16 the intrinsic total was the MC's 10 cm bare total over the solid angle there,
  //  which counted rim clipping again on top of the model's cylinder and weighted the (lower-energy)
  //  scatter ~25% up against the uncollided: every group read 1.5-2.5 points higher.
  //  2026-12-19: a point in a solid single-material sphere now keeps production's partner total
  //  (Options::production_for_single_sphere), so the point group scores production's 5.0% (-3.3%),
  //  and the shell group's solid spheres (rin0.0) do too: shell 4.95% (max 9.8%), was 5.24 (11.9%).
  //                         RMS gate  max gate  model must beat production
  check_group( "point",  groups["point"],  0.068, 0.18,  false );
  check_group( "shell",  groups["shell"],  0.058, 0.13,  false );
  check_group( "point (model)", groups["point (model)"], 0.068, 0.18, false );
  check_group( "shell (model)", groups["shell (model)"], 0.058, 0.13, false );
  check_group( "geom",   groups["geom"],   0.071, 0.112, true );
  check_group( "layers", groups["layers"], 0.043, 0.095, true );
}//BOOST_AUTO_TEST_CASE( PointPartnerTotalsVsMonteCarlo )


/** Distributed sources: the bare-weighted mean of the partner total over the source. */
BOOST_AUTO_TEST_CASE( VolumePartnerTotalsVsMonteCarlo )
{
  set_data_dir();
  const CSM::Detector &det = detector();

  // Transmissions on a dense sample; the (smooth) scatter on its first points.
  const int num_dense = 1500, num_scatter = 200;

  map<string,GroupScore> groups;
  for( const McRow &r : mc_rows() )
  {
    if( ((r.mode != "volume") && (r.mode != "volfep")) || (r.ratio < 0.05) )
      continue;

    const VolumeCase c = volume_case( r, num_dense );
    const vector<CSM::PointTerms> dense = CSM::pointTerms( c.scene, det, c.points, r.energy, g_data_dir,
                                                           CSM::Options(), false );
    const vector<array<double,3>> first( c.points.begin(), c.points.begin() + num_scatter );
    const vector<CSM::PointTerms> sparse = CSM::pointTerms( c.scene, det, first, r.energy, g_data_dir );

    double w = 0.0, t_cr = 0.0, t_fan = 0.0, a_prod = 0.0;
    for( size_t i = 0; i < dense.size(); ++i )
    {
      const double wi = dense[i].p_bare * c.weights[i];
      w += wi;
      t_cr += wi*dense[i].t_central;
      t_fan += wi*dense[i].t_fan;
      a_prod += wi*dense[i].a_production;
    }
    double ws = 0.0, a_model = 0.0;
    for( size_t i = 0; i < sparse.size(); ++i )
    {
      const double wi = sparse[i].p_bare * c.weights[i];
      ws += wi;
      a_model += wi*sparse[i].a_model;
    }
    BOOST_REQUIRE( (w > 0.0) && (ws > 0.0) );

    const double production = (t_cr + a_prod)/w;
    const double model = t_fan/w + a_model/ws;
    groups[r.mode].model.push_back( model/r.ratio - 1.0 );
    groups[r.mode].production.push_back( production/r.ratio - 1.0 );
  }//for( MC rows )

  // 2026-12-16, model vs production RMS (mean): volume 5.1 vs 13.0% (-2.1 vs -8.0%), volfep 3.3 vs
  //  21.0% (-1.7 vs -17.9%).  The largest volume error is a U sphere in a 0.3 cm Fe can at 344 keV:
  //  -17%, against -15% before the stack mix and -6% for production; the bare U sphere reads -13% there.
  check_group( "volume", groups["volume"], 0.056, 0.19,  true );
  check_group( "volfep", groups["volfep"], 0.036, 0.085, true );
}//BOOST_AUTO_TEST_CASE( VolumePartnerTotalsVsMonteCarlo )


/** A generic (AN, AD) layer is a thin shell of the element at CascadeScatterModel's generic density:
 its R must be that of the same element compressed to that density.  (Before 2026-12-19 every piece of
 a ray inside a generic layer saw its whole AD, so a photon scattered in it was attenuated by the full
 layer again on its way out: R read 5-15% low at 8 g/cm2 and up to 70% low at 60 g/cm2.)  Checked
 behind a thin Pb layer, so the scene is a stack and the model, not production, gives R. */
BOOST_AUTO_TEST_CASE( GenericLayerMatchesCompressedElement )
{
  set_data_dir();
  const CSM::Detector &det = detector();
  struct Case { const char *element; int z; double ad, energy; };
  for( const Case &c : { Case{ "Fe", 26, 8.0, 662.0 }, Case{ "Fe", 26, 25.0, 344.0 },
                         Case{ "Pb", 82, 25.0, 1332.0 }, Case{ "Al", 13, 25.0, 662.0 } } )
  {
    CSM::Scene generic, dense;
    for( CSM::Scene *s : { &generic, &dense } )
    {
      s->geometry = GeometryType::Spherical;
      s->layers.push_back( layer( mat( "Pb" ), 0.05 ) );
    }
    CSM::Layer g;
    g.generic_an = c.z;
    g.generic_ad = c.ad * PhysicalUnits::g / PhysicalUnits::cm2;
    generic.layers.push_back( g );

    auto compressed = make_shared<Material>( *mat( c.element ) );
    compressed->density = 1000.0 * PhysicalUnits::g / PhysicalUnits::cm3;   //kGenericDensity
    dense.layers.push_back( layer( compressed, c.ad/1000.0 ) );

    for( CSM::Scene *s : { &generic, &dense } )
    {
      s->centre_point = true;
      finish_scene( *s, 10.0 );
    }
    // finish_scene's AD-weighted hydrogen fraction skips generic layers; neither has hydrogen.
    //  The model's own R in both: past ~56 g/cm2 the Pb core falls under 1% of the AD and the scene
    //  would count as a single sphere, which keeps production's total (R = 1 for both).
    CSM::Options model_itself;
    model_itself.production_for_single_sphere = false;
    const shared_ptr<const CSM::Correction> rg = CSM::compute( generic, det, { c.energy }, g_data_dir, model_itself );
    const shared_ptr<const CSM::Correction> rd = CSM::compute( dense, det, { c.energy }, g_data_dir, model_itself );
    BOOST_REQUIRE( rg && rd && rg->hasCentre() && rd->hasCentre() );
    BOOST_TEST_MESSAGE( c.element << " " << c.ad << " g/cm2 at " << c.energy << " keV: R generic "
                        << rg->centreRatios().front() << ", compressed element " << rd->centreRatios().front() );
    BOOST_CHECK_CLOSE_FRACTION( rg->centreRatios().front(), rd->centreRatios().front(), 0.02 );
  }
}//BOOST_AUTO_TEST_CASE( GenericLayerMatchesCompressedElement )


/** The symmetry reductions are exact: the direction grid and the cone rays are symmetric sets, so a
 point on a symmetry evaluating only the distinct part must reproduce the full evaluation to
 round-off - and cost less. */
BOOST_AUTO_TEST_CASE( SymmetryReductionsAreExact )
{
  set_data_dir();
  const CSM::Detector &det = detector();

  struct Case { string name; CSM::Scene scene; };
  vector<Case> cases;
  const auto add = [&]( const string &name, const GeometryType g, const vector<CSM::Layer> &layers,
                        const vector<size_t> &source_layers, const double ox, const double oy )
  {
    Case c;
    c.name = name;
    c.scene.geometry = g;
    c.scene.layers = layers;
    c.scene.source_layers = source_layers;
    c.scene.source_offset[0] = ox*cm;
    c.scene.source_offset[1] = oy*cm;
    finish_scene( c.scene, 10.0 );
    cases.push_back( c );
  };

  // Centre points, every geometry.
  add( "sphere Fe", GeometryType::Spherical, { layer( mat( "Fe" ), 2.0 ) }, {}, 0, 0 );
  add( "end-on cylinder Fe", GeometryType::CylinderEndOn, { layer( mat( "Fe" ), 2.0, 1.0 ) }, {}, 0, 0 );
  add( "side-on cylinder Fe", GeometryType::CylinderSideOn, { layer( mat( "Fe" ), 1.0, 3.0 ) }, {}, 0, 0 );
  add( "box Fe", GeometryType::Rectangular, { layer( mat( "Fe" ), 3.0, 2.0, 1.0 ) }, {}, 0, 0 );
  add( "box Fe, x offset", GeometryType::Rectangular, { layer( mat( "Fe" ), 3.0, 2.0, 1.0 ) }, {}, 1.0, 0 );

  // Distributed sources: their fields, on the line path's nodes.
  add( "water sphere, Pb shell", GeometryType::Spherical, { layer( mat( "water" ), 4.0 ), layer( mat( "Pb" ), 0.2 ) }, { 0 }, 0, 0 );
  add( "water end-on cylinder", GeometryType::CylinderEndOn, { layer( mat( "water" ), 4.0, 3.0 ) }, { 0 }, 0, 0 );
  add( "Fe side-on cylinder", GeometryType::CylinderSideOn, { layer( mat( "Fe" ), 1.5, 4.0 ) }, { 0 }, 0, 0 );
  add( "soil box", GeometryType::Rectangular, { layer( mat( "soil" ), 4.0, 3.0, 2.0 ) }, { 0 }, 0, 0 );
  add( "water end-on cylinder, offset", GeometryType::CylinderEndOn, { layer( mat( "water" ), 4.0, 3.0 ) }, { 0 }, 2.0, 1.0 );

  const vector<double> partners = { 80.0, 160.0, 302.0, 662.0, 1173.0, 1332.0 };
  for( const Case &c : cases )   //warm the cross-section tables, so the timings compare like with like
    CSM::compute( c.scene, det, partners, g_data_dir );
  double cpu_sym = 0.0, cpu_full = 0.0;
  for( const Case &c : cases )
  {
    CSM::Options with, without;
    with.use_symmetry = true;
    without.use_symmetry = false;
    with.multithread = without.multithread = false;
    with.production_for_single_sphere = without.production_for_single_sphere = false;  //the model itself

    double t0 = cpu_seconds();
    const shared_ptr<const CSM::Correction> a = CSM::compute( c.scene, det, partners, g_data_dir, with );
    cpu_sym += cpu_seconds() - t0;
    t0 = cpu_seconds();
    const shared_ptr<const CSM::Correction> b = CSM::compute( c.scene, det, partners, g_data_dir, without );
    cpu_full += cpu_seconds() - t0;
    BOOST_REQUIRE( a && b );

    BOOST_CHECK_MESSAGE( a->maxRelativeChange( *b ) < 1.0E-9,
                         c.name << ": symmetric vs full differ by " << a->maxRelativeChange( *b ) );

    // The ratios are not trivially 1 (the scatter is there to correct something).
    double furthest = 0.0;
    if( a->hasCentre() )
      for( const double r : a->centreRatios() )
        furthest = std::max( furthest, std::fabs( r - 1.0 ) );
    for( const size_t l : c.scene.source_layers )
    {
      const vector<array<double,3>> nodes = a->layerNodePositions( l );
      BOOST_CHECK( !nodes.empty() );
      vector<double> out;
      for( const array<double,3> &p : nodes )
      {
        BOOST_CHECK( a->layerRatios( l, p.data(), out ) );
        for( const double r : out )
          furthest = std::max( furthest, std::fabs( r - 1.0 ) );
      }
    }
    BOOST_CHECK_MESSAGE( furthest > 0.01, c.name << ": every ratio within 1% of 1" );
  }//for( cases )

  BOOST_TEST_MESSAGE( "compute() CPU: symmetric " << cpu_sym << " s, full " << cpu_full << " s" );
  BOOST_CHECK( cpu_sym < cpu_full );
}//BOOST_AUTO_TEST_CASE( SymmetryReductionsAreExact )


/** A source layer's field sits on the line path's cascade-field nodes and depth column
 (CascadeFieldFrameT in VolumetricLineIntegration_imp.hpp: grid shape, normalised coordinates, node
 order, column points), so the line path reads R at its own points; and interpolation at a node
 returns the node's value. */
BOOST_AUTO_TEST_CASE( FieldIsOnTheLinePathNodes )
{
  set_data_dir();
  const CSM::Detector &det = detector();
  const vector<double> partners = { 122.0, 662.0 };

  const auto scene_of = [&]( const GeometryType g, const vector<CSM::Layer> &layers, const double ox ) {
    CSM::Scene s;
    s.geometry = g;
    s.layers = layers;
    s.source_layers = { layers.size() - 1 };
    s.centre_point = false;
    s.source_offset[0] = ox*cm;
    finish_scene( s, 10.0 );
    return s;
  };

  // End-on cylinder, on axis: 4 x 1 x 4, r = u0 R, z = (2 u2 - 1) h.
  {
    const CSM::Scene s = scene_of( GeometryType::CylinderEndOn, { layer( mat( "water" ), 4.0, 3.0 ) }, 0.0 );
    const shared_ptr<const CSM::Correction> c = CSM::compute( s, det, partners, g_data_dir );
    const int n[3] = { 4, 1, 4 };
    BOOST_REQUIRE( c->layerNodeRatios( 0, n ) );
    const int wrong[3] = { 4, 4, 4 };
    BOOST_CHECK( !c->layerNodeRatios( 0, wrong ) );
    const vector<array<double,3>> p = c->layerNodePositions( 0 );
    BOOST_REQUIRE_EQUAL( p.size(), 16 );
    for( int i0 = 0; i0 < 4; ++i0 )
      for( int i2 = 0; i2 < 4; ++i2 )
      {
        const array<double,3> &q = p[i0*4 + i2];
        BOOST_CHECK_SMALL( q[0] - (i0/3.0)*4.0*cm, 1.0E-9*cm );
        BOOST_CHECK_SMALL( q[1], 1.0E-9*cm );
        BOOST_CHECK_SMALL( q[2] - (2.0*i2/3.0 - 1.0)*3.0*cm, 1.0E-9*cm );
      }

    // The depth column: down the axis from the face toward the detector, D_k = 2h (k/(n-1))^2; its
    //  first point is the face-centre node, so it has that node's point value (the node itself holds
    //  its fitted value: compute's NODE FIT).
    const int nc = CSM::kFieldColumnPoints;
    const vector<vector<double>> *col_r = c->layerColumnRatios( 0, nc );
    BOOST_REQUIRE( col_r );
    BOOST_CHECK( !c->layerColumnRatios( 0, nc + 1 ) );
    const vector<array<double,3>> col = c->layerColumnPositions( 0 );
    BOOST_REQUIRE_EQUAL( col.size(), static_cast<size_t>( nc ) );
    for( int k = 0; k < nc; ++k )
    {
      const double x = static_cast<double>( k )/(nc - 1);
      BOOST_CHECK_SMALL( col[k][0], 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][1], 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][2] - (3.0 - 6.0*x*x)*cm, 1.0E-9*cm );
    }
    CSM::Options point_values;
    point_values.fit_samples = 0;
    const shared_ptr<const CSM::Correction> c0 = CSM::compute( s, det, partners, g_data_dir, point_values );
    BOOST_REQUIRE( c0 && c0->layerNodeRatios( 0, n ) );
    const vector<vector<double>> &node_r0 = *c0->layerNodeRatios( 0, n ), &node_r = *c->layerNodeRatios( 0, n );
    for( size_t j = 0; j < partners.size(); ++j )
    {
      BOOST_CHECK_CLOSE_FRACTION( (*col_r)[0][j], node_r0[0*4 + 3][j], 1.0E-12 );
      // Water's R is smooth: the fit moves the node little (2026-12-15: 0.3%).
      BOOST_CHECK_CLOSE_FRACTION( node_r[0*4 + 3][j], node_r0[0*4 + 3][j], 0.02 );
    }
  }

  // Side-on cylinder, detector on its x axis: 4 x 4 x 4 with the azimuth all the same - the side
  //  facing the detector is not the far side - and the column from x = +R through the axis to -R.
  {
    const CSM::Scene s = scene_of( GeometryType::CylinderSideOn, { layer( mat( "water" ), 4.0, 3.0 ) }, 0.0 );
    const shared_ptr<const CSM::Correction> c = CSM::compute( s, det, partners, g_data_dir );
    const int n[3] = { 4, 4, 4 };
    BOOST_REQUIRE( c->layerNodeRatios( 0, n ) );
    const int no_azimuth[3] = { 4, 1, 4 };
    BOOST_CHECK( !c->layerNodeRatios( 0, no_azimuth ) );
    const vector<array<double,3>> p = c->layerNodePositions( 0 );
    BOOST_REQUIRE_EQUAL( p.size(), 64 );
    const array<double,3> &q = p[(3*4 + 2)*4 + 1];   //r = R, theta = pi, z = -h/3
    BOOST_CHECK_SMALL( q[0] + 4.0*cm, 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[1], 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[2] + 1.0*cm, 1.0E-9*cm );

    // Near and far sides differ (they did not, read off one azimuth).
    const vector<vector<double>> &r = *c->layerNodeRatios( 0, n );
    const size_t near_node = (3*4 + 0)*4 + 1, far_node = (3*4 + 2)*4 + 1;
    BOOST_CHECK( std::fabs( r[far_node][0]/r[near_node][0] - 1.0 ) > 1.0E-3 );

    const int nc = CSM::kFieldColumnPoints;
    BOOST_REQUIRE( c->layerColumnRatios( 0, nc ) );
    const vector<array<double,3>> col = c->layerColumnPositions( 0 );
    BOOST_REQUIRE_EQUAL( col.size(), static_cast<size_t>( nc ) );
    for( int k = 0; k < nc; ++k )
    {
      const double x = static_cast<double>( k )/(nc - 1);
      BOOST_CHECK_SMALL( col[k][0] - (4.0 - 8.0*x*x)*cm, 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][1], 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][2], 1.0E-9*cm );
    }
  }

  // End-on cylinder, off axis: 4 x 4 x 4 with the azimuth periodic at k/4.
  {
    const CSM::Scene s = scene_of( GeometryType::CylinderEndOn, { layer( mat( "water" ), 4.0, 3.0 ) }, 2.0 );
    const shared_ptr<const CSM::Correction> c = CSM::compute( s, det, partners, g_data_dir );
    const int n[3] = { 4, 4, 4 };
    BOOST_REQUIRE( c->layerNodeRatios( 0, n ) );
    const vector<array<double,3>> p = c->layerNodePositions( 0 );
    BOOST_REQUIRE_EQUAL( p.size(), 64 );
    const array<double,3> &q = p[(3*4 + 1)*4 + 2];   //r = R, theta = pi/2, z = h/3
    BOOST_CHECK_SMALL( q[0], 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[1] - 4.0*cm, 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[2] - 1.0*cm, 1.0E-9*cm );
  }

  // Box, on axis: 3 x 3 x 4 folded, x = u0 W.
  {
    const CSM::Scene s = scene_of( GeometryType::Rectangular, { layer( mat( "soil" ), 4.0, 3.0, 2.0 ) }, 0.0 );
    const shared_ptr<const CSM::Correction> c = CSM::compute( s, det, partners, g_data_dir );
    const int n[3] = { 3, 3, 4 };
    BOOST_REQUIRE( c->layerNodeRatios( 0, n ) );
    const array<double,3> q = c->layerNodePositions( 0 )[(2*3 + 1)*4 + 3];   //x = W, y = H/2, z = +D
    BOOST_CHECK_SMALL( q[0] - 4.0*cm, 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[1] - 1.5*cm, 1.0E-9*cm );
    BOOST_CHECK_SMALL( q[2] - 2.0*cm, 1.0E-9*cm );
  }

  // Sphere, outer shell: 4 x 4 x 1, the radius from the inner shell out, the polar cosine about the
  //  detector direction (+z): node (i0, i1) at r = r_in + i0/3 (r_out - r_in), cos = 2 i1/3 - 1.
  {
    const CSM::Scene s = scene_of( GeometryType::Spherical, { layer( mat( "Pb" ), 1.0 ), layer( mat( "water" ), 3.0 ) }, 0.0 );
    const shared_ptr<const CSM::Correction> c = CSM::compute( s, det, partners, g_data_dir );
    const int n[3] = { 4, 4, 1 };
    const vector<vector<double>> *ratios = c->layerNodeRatios( 1, n );
    BOOST_REQUIRE( ratios );
    const vector<array<double,3>> p = c->layerNodePositions( 1 );
    BOOST_REQUIRE_EQUAL( p.size(), 16 );
    for( int i0 = 0; i0 < 4; ++i0 )
      for( int i1 = 0; i1 < 4; ++i1 )
      {
        const array<double,3> &q = p[i0*4 + i1];
        const double r = sqrt( q[0]*q[0] + q[1]*q[1] + q[2]*q[2] );
        BOOST_CHECK_SMALL( r - (1.0 + i0*(3.0/3.0))*cm, 1.0E-9*cm );
        BOOST_CHECK_SMALL( q[2]/r - (2.0*i1/3.0 - 1.0), 1.0E-9 );

        // Interpolating at a node returns that node's ratios (layerRatios reads the element path's
        //  own fit of them, so not these).
        vector<double> out;
        BOOST_REQUIRE( c->layerRatios( 1, q.data(), out ) );
        BOOST_REQUIRE( c->layerInterpolate( 1, q.data(), *ratios, out ) );
        for( size_t j = 0; j < out.size(); ++j )
          BOOST_CHECK_CLOSE_FRACTION( out[j], (*ratios)[i0*4 + i1][j], 1.0E-9 );
      }
    BOOST_CHECK( !c->hasLayer( 0 ) );

    // The column stops at the core: r = 4 - 3 (k/(n-1))^2 along the detector direction.
    const int nc = CSM::kFieldColumnPoints;
    BOOST_REQUIRE( c->layerColumnRatios( 1, nc ) );
    const vector<array<double,3>> col = c->layerColumnPositions( 1 );
    BOOST_REQUIRE_EQUAL( col.size(), static_cast<size_t>( nc ) );
    for( int k = 0; k < nc; ++k )
    {
      const double x = static_cast<double>( k )/(nc - 1);
      BOOST_CHECK_SMALL( col[k][0], 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][1], 1.0E-9*cm );
      BOOST_CHECK_SMALL( col[k][2] - (4.0 - 3.0*x*x)*cm, 1.0E-9*cm );
    }
  }
}//BOOST_AUTO_TEST_CASE( FieldIsOnTheLinePathNodes )


/** The line path interpolates R between its field nodes, and R is not smooth on that grid in a
 dense source: it changes across a skin a few mean free paths thick at the faces toward the
 detector, and jumps at the lateral surface, where a partner can leave sideways through no material
 (a 3 cm uranium cylinder at 344 keV: ~144 at the wall, capped to 20, against 0.7 a radial cell in);
 and a dead node deep in the source carries its R up into the live skin.  compute() fits the nodes'
 R so that the line path's interpolant matches the model over the source, and separately for the
 element path's plain interpolation.  Checked on end-on cylinders, on the detector axis and off it,
 against an independent, denser quadrature of the model itself:
  - the line path's held-R partner total from the node values (#layerNodeRatios): rho(D) F(D)/q
    times the multilinear interpolation of G x, G = S q/F(D) production's partner total at a node,
    x its R/rho(D), F the depth shape of the virtual column (the facing point, its source path set
    to D) and rho R's profile on the column;
  - the element path's, S(p) times R interpolated plainly (#layerRatios). */
BOOST_AUTO_TEST_CASE( NodeFitCarriesTheModel )
{
  set_data_dir();
  const CSM::Detector &det = detector();
  const double ray_depth = det.crystal_setback + 0.5*det.crystal_length;

  struct Case
  {
    const char *material;
    double radius, half_height, gap, offset, energy;
    double fit_tol;        //|carried/exact - 1| with the fitted values, both paths
    double point_min_dev;  //|carried/exact - 1| on the line path with the point values is at least this
  };
  // 2026-12-15, carried/exact - 1, point values -> fitted, line path | element path:
  //  uranium 0.5 cm from the detector  +153% -> -0.16% | +65% -> +0.45%  (production's total alone
  //    on the line path -4.1%: the fit takes up its interpolation too)
  //  uranium 10 cm away                +111% -> -0.002% | +79% -> -0.06%
  //  water (R smooth)                  +0.26% -> -0.003% | -0.33% -> +0.05%
  //  uranium 10 cm away, 10 cm off the axis  +2920% -> +0.55% | +168% -> +0.21%
  const Case cases[] = {
    { "U", 2.5, 2.5, 0.5, 0.0, 344.0, 0.02, 1.0 },
    { "U", 1.5, 1.5, 10.0, 0.0, 344.0, 0.02, 0.5 },
    { "water", 2.5, 2.5, 0.5, 0.0, 662.0, 0.005, 0.0 },
    { "U", 2.5, 2.5, 10.0, 10.0, 344.0, 0.02, 1.0 }
  };

  for( const Case &cs : cases )
  {
    const double R = cs.radius, h = cs.half_height, dist = cs.gap + h, energy = cs.energy;
    const auto scene_with = [&]( const double offset ) {
      CSM::Scene s;
      s.geometry = GeometryType::CylinderEndOn;
      s.centre_point = false;
      s.layers.push_back( layer( mat( cs.material ), R, h ) );
      s.source_layers = { 0 };
      s.source_offset[0] = offset*cm;
      finish_scene( s, dist );
      s.volume_ray_depth = ray_depth;   //as the response legs walk
      return s;
    };
    const CSM::Scene s = scene_with( cs.offset );

    CSM::Options with, without;
    without.fit_samples = 0;
    const shared_ptr<const CSM::Correction> a = CSM::compute( s, det, { energy }, g_data_dir, with );
    const shared_ptr<const CSM::Correction> b = CSM::compute( s, det, { energy }, g_data_dir, without );
    BOOST_REQUIRE( a && b );
    const bool on_axis = (cs.offset == 0.0);
    const int n[3] = { 4, on_axis ? 1 : 4, 4 };
    const vector<vector<double>> *ra = a->layerNodeRatios( 0, n ), *rb = b->layerNodeRatios( 0, n );
    const vector<vector<double>> *col = a->layerColumnRatios( 0, CSM::kFieldColumnPoints );
    BOOST_REQUIRE( ra && rb && col );
    const vector<array<double,3>> node_pos = a->layerNodePositions( 0 ), col_pos = a->layerColumnPositions( 0 );
    const size_t nn = node_pos.size();
    BOOST_REQUIRE_EQUAL( nn, static_cast<size_t>( n[0]*n[1]*n[2] ) );
    BOOST_REQUIRE_EQUAL( col_pos.size(), static_cast<size_t>( CSM::kFieldColumnPoints ) );

    // D(p): the path through the cylinder toward the crystal centre (the central rays' target), and
    //  q(p) = d^2 to it, as the line path's response legs take them.
    const double tx = -cs.offset, tz = dist + ray_depth/cm;
    const auto own_path = [&]( const double x, const double y, const double z ) -> double {
      double ux = tx - x, uy = -y, uz = tz - z;
      const double l = sqrt( ux*ux + uy*uy + uz*uz );
      ux /= l; uy /= l; uz /= l;
      double t = (uz > 0.0) ? (h - z)/uz : ((uz < 0.0) ? (-h - z)/uz : 1.0E30);
      const double a2 = ux*ux + uy*uy, b2 = 2.0*(x*ux + y*uy), c2 = x*x + y*y - R*R;
      if( a2 > 1.0E-14 )
        t = std::min( t, (-b2 + sqrt( std::max( 0.0, b2*b2 - 4.0*a2*c2 ) ))/(2.0*a2) );
      return std::max( 0.0, t );
    };
    const auto q_of = [&]( const double x, const double y, const double z ) -> double {
      return (tx - x)*(tx - x) + y*y + (tz - z)*(tz - z);
    };

    // The model's terms at the column points, the nodes and dense samples of the cylinder: graded
    //  r = R (1 - x^3) toward the wall and z = h - 2h x^3 toward the face; the azimuth, off the axis,
    //  in equal steps.
    const int J = on_axis ? 20 : 10, Jt = on_axis ? 1 : 12;
    vector<array<double,3>> pts;
    vector<double> ws;
    for( const array<double,3> &c : col_pos )
      pts.push_back( c );
    for( const array<double,3> &c : node_pos )
      pts.push_back( c );
    const size_t first_sample = pts.size();
    for( int i = 0; i < J; ++i )
      for( int it = 0; it < Jt; ++it )
        for( int j = 0; j < J; ++j )
        {
          const double xr = (i + 0.5)/J, xz = (j + 0.5)/J, th = 2.0*std::acos( -1.0 )*(it + 0.5)/Jt;
          const double r = R*(1.0 - xr*xr*xr), z = h - 2.0*h*xz*xz*xz;
          pts.push_back( { { r*cos( th )*cm, r*sin( th )*cm, z*cm } } );
          ws.push_back( 3.0*xr*xr/J * 3.0*xz*xz/J * r );   //dr dz, times the cylinder's volume element
        }
    const vector<CSM::PointTerms> terms = CSM::pointTerms( s, det, pts, energy, g_data_dir );
    BOOST_REQUIRE_EQUAL( terms.size(), pts.size() );
    const auto S_of = [&]( const size_t i ) -> double { return terms[i].p_bare*(terms[i].t_central + terms[i].a_production); };
    const auto R_of = [&]( const size_t i ) -> double {
      const double den = terms[i].t_central + terms[i].a_production, num = terms[i].t_fan + terms[i].a_model;
      return ((den > 1.0E-12) && (num > 0.0)) ? std::max( 0.05, std::min( 20.0, num/den ) ) : 1.0;
    };

    // The virtual column: the facing point's partner total with its source path set to D_k.  Its own
    //  central ray leaves the source at once, so that is production's (t + a) on the axis of the same
    //  cylinder with the detector on it, D_k down from the face: no other material on the way.
    const int nk = CSM::kFieldColumnPoints;
    vector<double> Dk( nk ), ln_rho( nk ), ln_f( nk );
    vector<array<double,3>> axis_pts( nk );
    for( int k = 0; k < nk; ++k )
    {
      const double x = double(k)/(nk - 1);
      Dk[k] = 2.0*h*x*x;
      axis_pts[k] = { { 0.0, 0.0, (h - Dk[k])*cm } };
    }
    BOOST_REQUIRE_GT( terms[0].t_central, 0.999 );
    const vector<CSM::PointTerms> axis_terms = CSM::pointTerms( scene_with( 0.0 ), det, axis_pts, energy,
                                                                g_data_dir, CSM::Options(), false );
    const double s0 = S_of( 0 ), ta0 = axis_terms[0].t_central + axis_terms[0].a_production;
    for( int k = 0; k < nk; ++k )
    {
      ln_rho[k] = log( (*col)[k][0] );
      const double ta = axis_terms[k].t_central + axis_terms[k].a_production;
      ln_f[k] = log( std::max( s0*ta/ta0, 1.0E-12 )/s0 );   //floored as cascade_depth_shape_imp
    }
    const auto on_column = [&]( const vector<double> &lv, const double D ) -> double {
      if( D <= Dk.front() )
        return exp( lv.front() );
      if( D >= Dk.back() )
        return exp( lv.back() );
      size_t k = 1;
      while( Dk[k] < D )
        ++k;
      const double t = (D - Dk[k-1])/(Dk[k] - Dk[k-1]);
      return exp( lv[k-1] + t*(lv[k] - lv[k-1]) );
    };

    // Per node: its G and D, and G x for each set of node values.
    vector<vector<double>> G( nn, vector<double>( 1 ) ), Gx_fit( nn, vector<double>( 1 ) ), Gx_point( nn, vector<double>( 1 ) );
    for( size_t i = 0; i < nn; ++i )
    {
      const double x = node_pos[i][0]/cm, y = node_pos[i][1]/cm, z = node_pos[i][2]/cm;
      const double Dn = own_path( x, y, z );
      G[i][0] = S_of( nk + i )*q_of( x, y, z )/on_column( ln_f, Dn );
      Gx_fit[i][0] = G[i][0]*(*ra)[i][0]/on_column( ln_rho, Dn );
      Gx_point[i][0] = G[i][0]*(*rb)[i][0]/on_column( ln_rho, Dn );
    }

    double exact = 0.0, exact_prod = 0.0, with_fit = 0.0, with_point = 0.0, prod = 0.0;
    double elem_fit = 0.0, elem_point = 0.0;
    vector<double> v;
    for( size_t j = 0; j < ws.size(); ++j )
    {
      const size_t i = first_sample + j;
      const double x = pts[i][0]/cm, y = pts[i][1]/cm, z = pts[i][2]/cm, S = S_of( i ), w = ws[j];
      const double D = own_path( x, y, z ), fq = on_column( ln_f, D )/q_of( x, y, z ), rho = on_column( ln_rho, D );
      const double pos[3] = { pts[i][0], pts[i][1], pts[i][2] };
      exact += w*S*R_of( i );
      exact_prod += w*S;
      BOOST_REQUIRE( a->layerInterpolate( 0, pos, Gx_fit, v ) );
      with_fit += w*rho*fq*v[0];
      BOOST_REQUIRE( a->layerInterpolate( 0, pos, Gx_point, v ) );
      with_point += w*rho*fq*v[0];
      BOOST_REQUIRE( a->layerInterpolate( 0, pos, G, v ) );
      prod += w*fq*v[0];
      BOOST_REQUIRE( a->layerRatios( 0, pos, v ) );
      elem_fit += w*S*v[0];
      BOOST_REQUIRE( b->layerRatios( 0, pos, v ) );
      elem_point += w*S*v[0];
    }
    BOOST_REQUIRE( (exact > 0.0) && (exact_prod > 0.0) );
    const double dev_fit = with_fit/exact - 1.0, dev_point = with_point/exact - 1.0;
    const double dev_elem = elem_fit/exact - 1.0, dev_elem_point = elem_point/exact - 1.0;
    BOOST_TEST_MESSAGE( cs.material << " cylinder r " << R << " h " << 2*h << " at " << cs.gap << " cm, offset "
                        << cs.offset << " cm, " << energy << " keV: held-R total carried/exact - 1, line path"
                        << " point values " << dev_point << ", fitted " << dev_fit << " (production's total alone "
                        << (prod/exact_prod - 1.0) << "); element path point values " << dev_elem_point
                        << ", fitted " << dev_elem << " [compute CPU " << a->cpuSeconds() << " s, "
                        << b->cpuSeconds() << " s without the fit]" );
    BOOST_CHECK_MESSAGE( std::fabs( dev_fit ) < cs.fit_tol, cs.material << " at " << cs.gap << " cm, offset "
                         << cs.offset << ": the fitted nodes carry " << dev_fit << " of the model over the source" );
    BOOST_CHECK_MESSAGE( std::fabs( dev_point ) >= cs.point_min_dev, cs.material << " at " << cs.gap
                         << " cm: the point values carry " << dev_point );
    BOOST_CHECK_MESSAGE( std::fabs( dev_elem ) < cs.fit_tol, cs.material << " at " << cs.gap << " cm, offset "
                         << cs.offset << ": the element path's fitted nodes carry " << dev_elem );
  }//for( cases )
}//BOOST_AUTO_TEST_CASE( NodeFitCarriesTheModel )


/** Nothing to scatter in: ratios of exactly 1; and partners below the model's range keep
 production's total. */
BOOST_AUTO_TEST_CASE( NoMaterialAndLowEnergies )
{
  set_data_dir();
  const CSM::Detector &det = detector();

  CSM::Scene empty;
  empty.geometry = GeometryType::Spherical;
  finish_scene( empty, 10.0 );
  const shared_ptr<const CSM::Correction> c = CSM::compute( empty, det, { 122.0, 662.0 }, g_data_dir );
  BOOST_REQUIRE( c && c->hasCentre() );
  for( const double r : c->centreRatios() )
    BOOST_CHECK_EQUAL( r, 1.0 );

  CSM::Scene fe;
  fe.geometry = GeometryType::Spherical;
  fe.layers.push_back( layer( mat( "Fe" ), 0.5 ) );
  finish_scene( fe, 10.0 );
  CSM::Options model_itself;
  model_itself.production_for_single_sphere = false;
  const shared_ptr<const CSM::Correction> d = CSM::compute( fe, det, { 12.0, 662.0 }, g_data_dir, model_itself );
  BOOST_REQUIRE( d && (d->centreRatios().size() == 2) );
  BOOST_CHECK_EQUAL( d->centreRatios()[0], 1.0 );
  BOOST_CHECK_NE( d->centreRatios()[1], 1.0 );

  // A solid single-material sphere keeps production's total (Options::production_for_single_sphere).
  const shared_ptr<const CSM::Correction> e = CSM::compute( fe, det, { 12.0, 662.0 }, g_data_dir );
  BOOST_REQUIRE( e && (e->centreRatios().size() == 2) );
  BOOST_CHECK_EQUAL( e->centreRatios()[1], 1.0 );
}//BOOST_AUTO_TEST_CASE( NoMaterialAndLowEnergies )
